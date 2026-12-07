################################################################################
##################### SAD Visceral Bulk RNA-seq  ###############################
################################################################################

# Checked on November 3, 2026

# set working directory
setwd("~/Documents/SAD_May2026/VAT_RNA_Analysis/")

# set options
options(stringsAsFactors = FALSE)

# load libraries for analysis
library(DESeq2)
library(pheatmap)
library('pvclust')
library('bitops')
library('sva')
library('limma')
library(RColorBrewer)
library(fields)
library(dplyr)
library(ggplot2)
library(ggrepel)

# read in count matrix
my.sad1 <- read.table('SAD_visceral_counts.txt', sep = "\t", header = T) #26264 genes

# drop unused columns
my.sad.2 <- my.sad1[,-c(2:6)]

# rename columns
colnames(my.sad.2) <- c("GeneSymbol",                                          
                       "E3WT_Con_rep1",
                       "E3WT_Con_rep2",
                       "E3WT_Con_rep3",
                       "E3WT_17a_rep1",
                       "E3WT_17a_rep2",
                       "E3WT_17a_rep3",
                       "E3WT_17a_rep4",
                       "E4WT_CTL_rep1",
                       "E4WT_CTL_rep2",
                       "E4WT_CTL_rep3",
                       "E4WT_CTL_rep4",
                       "E4WT_17a_rep1",
                       "E4WT_17a_rep2",
                       "E4WT_17a_rep3",
                       "E4WT_17a_rep4")


my.geno       <- factor(c(rep("E3",7),rep("E4",8))) #tell which genotypes 
my.treatment  <- factor(c(rep("CTL",3),rep("17aE2",4),rep("CTL",4),rep("17aE2",4)))  # tell which treatment 
my.group      <- factor( paste0(my.geno,my.treatment)) # for SVA to avoid overcorrection

# get the genes with no reads out
my.good <- which(apply(my.sad.2[,-1]>0, 1, sum) >= ncol(my.sad.2)/2) # see deseq2 vignette, need to remove too low genes
my.filtered.matrix <- my.sad.2[my.good,-1] # 19207 genes
rownames(my.filtered.matrix) <- my.sad.2$GeneSymbol[my.good]

################################################################################
# 1. Run SVA to remove unwanted variation
# build design matrix
dataDesign = data.frame( row.names = colnames( my.filtered.matrix ), 
                         group     = my.group
)

# Set null and alternative models (ignore batch)
mod1 = model.matrix(~ group, data = dataDesign)
n.sv.be = num.sv(my.filtered.matrix,mod1,method="be") # 2 surrogate variables

# apply SVAseq algortihm
my.svseq = svaseq(as.matrix(my.filtered.matrix), mod1, n.sv=n.sv.be, constant = 0.1)

# remove SV, preserve genotype
my.clean <- removeBatchEffect(log2(my.filtered.matrix + 0.1), 
                              batch=NULL, 
                              covariates=cbind(my.svseq$sv),
                              design=mod1[,1:4])

# delog and round data for DEseq2 processing
my.filtered.sva <- round(2^my.clean-0.1)
write.table(my.filtered.sva, file = paste(Sys.Date(),"SAD_VAT_Cleaned_Counts.txt", sep ="_"), sep = "\t" , row.names = T, quote=F)
################################################################################
# 2. DESeq2 on cleaned data

# set export prefix
my.outprefix <- paste(Sys.Date(),"SAD_vis_DESeq2_Analysis",sep="_")

################################################################################
############# A. model genotype and treatment together  ########################
################################################################################

# design matrix
dataDesign = data.frame( row.names = colnames( my.filtered.sva ), 
                         geno      = my.geno,
                         treatment = my.treatment,
                         group = my.group)

# get matrix 
dds <- DESeqDataSetFromMatrix(countData = my.filtered.sva,
                              colData   = dataDesign,
                              design    = ~ geno + treatment)

# run DESeq normalizations and export results
dds.deseq <- DESeq(dds)

# plot dispersion
my.disp.out <- paste(my.outprefix,"dispersion_plot.pdf",sep="_")

pdf(my.disp.out)
plotDispEsts(dds.deseq)
dev.off()

# normalized expression value
tissue.cts <- getVarianceStabilizedData(dds.deseq)
write.table(tissue.cts, file = paste(Sys.Date(),"SAD_VAT_normalizedcounts.txt", sep ="_"), sep = "\t" , row.names = T, quote=F)

# color-code 
my.colors <- rep("darkgreen",15)
my.colors[grep("E3WT_17a",colnames(tissue.cts))] <- "lightgreen"
my.colors[grep("E4WT_CTL",colnames(tissue.cts))] <- "purple3"
my.colors[grep("E4WT_17a",colnames(tissue.cts))] <- "lavender"

# do MDS analysis
mds.result <- cmdscale(1-cor(tissue.cts,method="spearman"), k = 2, eig = FALSE, add = FALSE, x.ret = FALSE)
x <- mds.result[, 1]
y <- mds.result[, 2]

my.mds.out <- paste(my.outprefix,"MDS_plot.pdf",sep="_")
pdf(my.mds.out)
plot(x, y,
     xlab = "MDS dimension 1", ylab = "MDS dimension 2",
     main="Multi-dimensional Scaling/ sad VAT",
     cex=3, pch = 16, col = my.colors,
     xlim = c(-0.03,0.03),
     ylim = c(-0.03,0.03),
     cex.lab = 1.5,
     cex.axis = 1.5)
legend("topright",c("E3 CTL","E3 17aE2","E4 CTL","E4 17aE2"), col = c("darkgreen","lightgreen", "purple3","lavender"), bty = 'n', pch = 16)
dev.off()

# PCA analysis
my.pos.var <- apply(tissue.cts,1,var) > 0
my.pca <- prcomp(t(tissue.cts[my.pos.var,]),scale = TRUE)
x <- my.pca$x[,1]
y <- my.pca$x[,2]

my.summary <- summary(my.pca)

my.pca.out <- paste(my.outprefix,"PCA_plot.pdf",sep="_")
pdf(my.pca.out)
plot(x,y,
     cex=3, pch = 16, col = my.colors,
     xlab = paste('PC1 (', round(100*my.summary$importance[,1][2],1),"%)", sep=""),
     ylab = paste('PC2 (', round(100*my.summary$importance[,2][2],1),"%)", sep=""),
     cex.lab = 1.5,
     cex.axis = 1.5) 
legend("topright",c("E3 CTL","E3 17aE2","E4 CTL","E4 17aE2"), col = c("darkgreen","lightgreen", "purple3","lavender"), bty = 'n', pch = 16)
dev.off()

# expression range
pdf(paste(my.outprefix,"_Normalized_counts_boxplot.pdf"))
boxplot(tissue.cts,col=my.colors,cex=0.5,ylab="Log2 DESeq2 Normalized counts", las = 2)  
dev.off()

# set output directory
setwd("~/Documents/SAD_May2026/VAT_RNA_Analysis/DESeq2")

################################################################################
############# A1. Genotype effect with treatment as covariate  #################
################################################################################

res.geno <- results(dds.deseq, contrast = c("geno","E4","E3")) # FC in E4 over E3
res.geno <- res.geno[!is.na(res.geno$padj),]

### get the heatmap of changes at FDR5; exclude NA
genes.geno  <- rownames(res.geno)[res.geno$padj < 0.05]
my.num.geno <- length(genes.geno) # 1717 genes

my.heatmap.out <- paste(my.outprefix,"E3_vsE4_treatmentRegressed_Heatmap_FDR5.pdf", sep = "_")

pdf(my.heatmap.out, onefile = F)
my.heatmap.title <- paste("Genotype significant (FDR<5%), ", my.num.geno, " genes",sep="")
pheatmap(tissue.cts[genes.geno,],
         cluster_cols = F,
         cluster_rows = T,
         colorRampPalette(rev(c("#CC3333","#FF9999","#FFCCCC","white","#CCCCFF","#9999FF","#333399")))(50),
         show_rownames = F, scale="row",
         main = my.heatmap.title, 
         cellwidth = 15,
         border = NA)
dev.off()

################################################################################
############# A2. Treatment effect with genotype as covariate  #################
################################################################################

res.17a  <- results(dds.deseq, contrast = c("treatment","17aE2","CTL")) # FC in treat vs CTL
res.17a    <- res.17a[!is.na(res.17a$padj),]
genes.17a  <- rownames(res.17a)[res.17a$padj < 0.05]
my.num.17a <- length(genes.17a) # 59 genes

### get the heatmap of changes at FDR5; exclude N
my.heatmap.out <- paste(my.outprefix,"treatment_genoRegressed_Heatmap_FDR5.pdf", sep = "_")

pdf(my.heatmap.out, onefile = F)
my.heatmap.title <- paste("Treatment significant (FDR<5%), ", my.num.17a, " genes",sep="")
pheatmap(tissue.cts[genes.17a,], 
         cluster_cols = F,
         cluster_rows = T,
         colorRampPalette(rev(c("#CC3333","#FF9999","#FFCCCC","white","#CCCCFF","#9999FF","#333399")))(50),
         show_rownames = T, scale="row",
         main = my.heatmap.title, 
         cellwidth = 15,
         border = NA)
dev.off()

# output result tables of combined analysis to text files
my.out.stats.geno <- paste0(my.outprefix,"_APOE_Genotype_all_genes_statistics.txt")
my.out.stats.17a  <- paste0(my.outprefix,"_TREATMENT_all_genes_statistics.txt")
write.table(res.geno, file = my.out.stats.geno , sep = "\t" , row.names = T, quote=F)
write.table(res.17a, file = my.out.stats.17a , sep = "\t" , row.names = T, quote=F)

my.out.fdr5.geno <- paste0(my.outprefix,"_APOE_Genotype_FDR5_genes_statistics.txt")
my.out.fdr5.17a  <- paste0(my.outprefix,"_TREATMENT_FDR5_genes_statistics.txt")
write.table(res.geno[genes.geno,], file = my.out.fdr5.geno, sep = "\t" , row.names = T, quote=F)
write.table(res.17a[genes.17a,], file = my.out.fdr5.17a, sep = "\t" , row.names = T, quote=F)

my.rdata.geno <- paste0(my.outprefix,"_APOE_Genotype_DEseq2_object.RData")
my.rdata.17a  <- paste0(my.outprefix,"_TREATMENT_DEseq2_object.RData")
save(res.geno, file = my.rdata.geno)
save(res.17a , file = my.rdata.17a)

################################################################################
############# B. model treatment in each genotype separately  ##################
################################################################################

# get matrix using Treatment as a modeling covariate in E3
dds.E3 <- DESeqDataSetFromMatrix(countData = my.filtered.sva[,my.geno %in% 'E3'],
                                 colData    = dataDesign[my.geno %in% 'E3',],
                                 design     = ~ treatment)

# run DESeq normalizations and export results
dds.deseq.E3 <- DESeq(dds.E3)
res.E3 <- results(dds.deseq.E3, contrast = c("treatment","17aE2","CTL")) #FC in E3 17a over E3 Control

# get matrix using Treatment as a modeling covariate in E4
dds.E4 <- DESeqDataSetFromMatrix(countData = my.filtered.sva[,my.geno %in% 'E4'],
                                 colData    = dataDesign[my.geno %in% 'E4',],
                                 design     = ~ treatment)

# run DESeq normalizations and export results
dds.deseq.E4 <- DESeq(dds.E4)
res.E4 <- results(dds.deseq.E4, contrast = c("treatment","17aE2","CTL")) #FC in E4 17a over E4 Control

res.E3    <- res.E3[!is.na(res.E3$padj),]
genes.E3  <- rownames(res.E3)[res.E3$padj < 0.05]
my.num.E3<- length(genes.E3) # 217 genes

### get the heatmap of changes at FDR5; exclude N
my.heatmap.out <- paste(my.outprefix,"E3_Heatmap_FDR5.pdf", sep = "_")

pdf(my.heatmap.out, onefile = F)
my.heatmap.title <- paste("APOE3 significant (FDR<5%), ", my.num.E3, " genes",sep="")
pheatmap(tissue.cts[genes.E3,],
         cluster_cols = F,
         cluster_rows = T,
         colorRampPalette(rev(c("#CC3333","#FF9999","#FFCCCC","white","#CCCCFF","#9999FF","#333399")))(50),
         show_rownames = F, scale="row",
         main = my.heatmap.title, 
         cellwidth = 15,
         border = NA)
dev.off()

res.E4    <- res.E4[!is.na(res.E4$padj),]
genes.E4  <- rownames(res.E4)[res.E4$padj < 0.05]
my.num.E4<- length(genes.E4) # 254 genes

### get the heatmap of changes at FDR5; exclude N
my.heatmap.out <- paste(my.outprefix,"E4_Heatmap_FDR5.pdf", sep = "_")

pdf(my.heatmap.out, onefile = F)
my.heatmap.title <- paste("APOE4 significant (FDR<5%), ", my.num.E4, " genes",sep="")
pheatmap(tissue.cts[genes.E4,],
         cluster_cols = F,
         cluster_rows = T,
         colorRampPalette(rev(c("#CC3333","#FF9999","#FFCCCC","white","#CCCCFF","#9999FF","#333399")))(50),
         show_rownames = F, scale="row",
         main = my.heatmap.title, 
         cellwidth = 15,
         border = NA)
dev.off()

my.rdata.E3 <- paste0(my.outprefix,"_TREATMENT_E3_DEseq2_object.RData")
my.rdata.E4 <- paste0(my.outprefix,"_TREATMENT_E4_DEseq2_object.RData")
save(res.E3, file = my.rdata.E3)
save(res.E4, file = my.rdata.E4)

my.out.stats.E3 <- paste0(my.outprefix,"_APOE3_all_genes_statistics.txt")
my.out.stats.E4  <- paste0(my.outprefix,"_APOE4_all_genes_statistics.txt")
write.table(res.E3, file = my.out.stats.E3 , sep = "\t" , row.names = T, quote=F)
write.table(res.E4, file = my.out.stats.E4 , sep = "\t" , row.names = T, quote=F)

my.out.fdr5.E3 <- paste0(my.outprefix,"_APOE3_FDR5_genes_statistics.txt")
my.out.fdr5.E4  <- paste0(my.outprefix,"_APOE4_FDR5_genes_statistics.txt")
write.table(res.E3[genes.E3,], file = my.out.fdr5.E3, sep = "\t" , row.names = T, quote=F)
write.table(res.E4[genes.E4,], file = my.out.fdr5.E4, sep = "\t" , row.names = T, quote=F)

################################################################################
##################### C. Log fold change comparison  ###########################
################################################################################

res.E3 <- as.data.frame(res.E3)
res.E4 <- as.data.frame(res.E4)

colnames(res.E3) <- paste(colnames(res.E3),"E3",sep = "_")
colnames(res.E4) <- paste(colnames(res.E4),"E4",sep = "_")

my.Merged.E34 <- merge(res.E3,res.E4, by = 0 , all = TRUE)
my.Merged.E34 <- my.Merged.E34[!is.na(my.Merged.E34$padj_E3),]
my.Merged.E34 <- my.Merged.E34[!is.na(my.Merged.E34$padj_E4),]

my.spear.cor <- cor.test(my.Merged.E34$log2FoldChange_E3,my.Merged.E34$log2FoldChange_E4, method = 'spearman', exact=FALSE)
my.rho <- signif(my.spear.cor$estimate,3)

#### commonly regulated genes
my.E3_E4.5  <- bitAnd(my.Merged.E34$padj_E3 < 0.05, my.Merged.E34$padj_E4 < 0.05) > 0
my.E3_E4.10 <- bitAnd(my.Merged.E34$padj_E3 < 0.1 , my.Merged.E34$padj_E4 < 0.1) > 0

pdf(paste(Sys.Date(),"VAT_COMBINED_treatment_E3_vs_E4_FC_scatterplot_FDR5_10.pdf", sep = "_"))
smoothScatter(my.Merged.E34$log2FoldChange_E3,my.Merged.E34$log2FoldChange_E4,
              xlim = c(-8,8), ylim = c(-8,8),
              xlab = "log2(FC) in APOE3 with 17aE2",
              ylab = "log2(FC) in APOE4 with 17aE2",
              main = "Visceral Adipose Tissue")
abline(0,1, col = "grey", lty = "dashed")
abline(h = 0, col = "red", lty = "dashed")
abline(v = 0, col = "red", lty = "dashed")
text(-7, 8 , paste("Rho ~ ",my.rho), pos = 4)
text(-7, 7, paste("p ~ ",signif(my.spear.cor$p.value,3)), pos = 4)
points(my.Merged.E34$log2FoldChange_E3[my.E3_E4.10],my.Merged.E34$log2FoldChange_E4[my.E3_E4.10], cex = 0.5, pch = 16, col = "gold1")
points(my.Merged.E34$log2FoldChange_E3[my.E3_E4.5],my.Merged.E34$log2FoldChange_E4[my.E3_E4.5], cex = 0.5, pch = 16, col = "orange3")
dev.off()

write.table(my.Merged.E34[my.E3_E4.10,], file = paste(Sys.Date(),"VAT_COMBINED_treatment_E3_vs_E4Agreement_FDR10_genes_statistics.txt", sep ="_"), sep = "\t" , row.names = T, quote=F)


#### divergently regulated genes
my.E3_notE4 <- bitAnd(my.Merged.E34$padj_E3 < 0.05, my.Merged.E34$padj_E4 > 0.1) > 0
my.E4_notE3 <- bitAnd(my.Merged.E34$padj_E4 < 0.05, my.Merged.E34$padj_E3 > 0.1) > 0

pdf(paste(Sys.Date(),"VAT_COMBINED_treatment_E3_vs_E4_FC_scatterplot_divergent_FDR5.pdf", sep = "_"))
smoothScatter(my.Merged.E34$log2FoldChange_E3,my.Merged.E34$log2FoldChange_E4,
              xlim = c(-8,8), ylim = c(-8,8),
              xlab = "log2(FC) in APOE3 with 17aE2",
              ylab = "log2(FC) in APOE4 with 17aE2",
              main = "Visceral Adipose Tissue")
abline(0,1, col = "grey", lty = "dashed")
abline(h = 0, col = "red", lty = "dashed")
abline(v = 0, col = "red", lty = "dashed")
text(-7, 8 , paste("Rho ~ ",my.rho), pos = 4)
text(-7, 7, paste("p ~ ",signif(my.spear.cor$p.value,3)), pos = 4)
points(my.Merged.E34$log2FoldChange_E3[my.E3_notE4],my.Merged.E34$log2FoldChange_E4[my.E3_notE4], cex = 0.5, pch = 16, col = "gray44")
points(my.Merged.E34$log2FoldChange_E3[my.E4_notE3],my.Merged.E34$log2FoldChange_E4[my.E4_notE3], cex = 0.5, pch = 16, col = "dodgerblue3")
legend("topright",
       c(paste("E3_notE4,", sum(my.E3_notE4)),paste("E4_notE3,", sum(my.E4_notE3))),
       col = c("gray44","dodgerblue3"), pch = 16, pt.cex = 0.5,bty = 'n')
dev.off()

write.table(my.Merged.E34[my.E3_notE4,], file = paste(Sys.Date(),"VAT_COMBINED_treatment_E3notE4_FDR5_genes_statistics.txt", sep ="_"), sep = "\t" , row.names = T, quote=F)
write.table(my.Merged.E34[my.E4_notE3,], file = paste(Sys.Date(),"VAT_COMBINED_treatment_E4notE3_FDR5_genes_statistics.txt", sep ="_"), sep = "\t" , row.names = T, quote=F)

write.table(my.Merged.E34, file = paste(Sys.Date(),"VAT_COMBINED_treatment_Genotype_Separated_Merged_Table_ALL_genes_statistics.txt", sep ="_"), sep = "\t" , row.names = T, quote=F)
write.table(res.E3   , file = paste(Sys.Date(),"VAT_COMBINED_treatment_E3_ALL_genes_statistics.txt", sep ="_"), sep = "\t" , row.names = T, quote=F)
write.table(res.E4   , file = paste(Sys.Date(),"VAT_COMBINED_treatment_E4_ALL_genes_statistics.txt", sep ="_"), sep = "\t" , row.names = T, quote=F)

#non-linear relationship, use individual comparisons instead of combined model for analyses 

################################################################################
############# D. model control or treatment separately  ########################
################################################################################

################################################################################
############# D1. Genotype effect between control groups  ######################
################################################################################ 

# get matrix only looking at controls
dds.ctl <- DESeqDataSetFromMatrix(countData = my.filtered.sva[,my.treatment %in% 'CTL'],
                                  colData    = dataDesign[my.treatment %in% 'CTL',],
                                  design     = ~ geno)

# run DESeq normalizations and export results
dds.deseq.ctl <- DESeq(dds.ctl)
res.ctl <- results(dds.deseq.ctl, contrast = c("geno","E4","E3"))
res.ctl    <- res.ctl[!is.na(res.ctl$padj),]
genes.ctl  <- rownames(res.ctl)[res.ctl$padj < 0.05]
my.num.ctl <- length(genes.ctl) # 1445

my.heatmap.out <- paste(my.outprefix,"E3_vsE4_controlsONLY_Heatmap_FDR5.pdf", sep = "_")

pdf(my.heatmap.out, onefile = F)
my.heatmap.title <- paste("Genotype significant (FDR<5%), ", my.num.ctl, " genes",sep="")
pheatmap(tissue.cts[genes.ctl,],
         cluster_cols = F,
         cluster_rows = T,
         colorRampPalette(rev(c("#CC3333","#FF9999","#FFCCCC","white","#CCCCFF","#9999FF","#333399")))(50),
         show_rownames = F, scale="row",
         main = my.heatmap.title, 
         cellwidth = 15,
         border = NA)
dev.off()

################################################################################
############# D2. Genotype effect between treated groups  #####################
################################################################################ 

# get matrix only looking at treated groups
dds.treat <- DESeqDataSetFromMatrix(countData = my.filtered.sva[,my.treatment %in% '17aE2'],
                                    colData    = dataDesign[my.treatment %in% '17aE2',],
                                    design     = ~ geno)

# run DESeq normalizations and export results
dds.deseq.treat <- DESeq(dds.treat)
res.treat <- results(dds.deseq.treat, contrast = c("geno","E4","E3"))
res.treat    <- res.treat[!is.na(res.treat$padj),]
genes.treat  <- rownames(res.treat)[res.treat$padj < 0.05]
my.num.treat <- length(genes.treat) # 1080

my.heatmap.out <- paste(my.outprefix,"E3_vsE4_treatedONLY_Heatmap_FDR5.pdf", sep = "_")

pdf(my.heatmap.out, onefile = F)
my.heatmap.title <- paste("Treated groups significant (FDR<5%), ", my.num.treat, " genes",sep="")
pheatmap(tissue.cts[genes.treat,],
         cluster_cols = F,
         cluster_rows = T,
         colorRampPalette(rev(c("#CC3333","#FF9999","#FFCCCC","white","#CCCCFF","#9999FF","#333399")))(50),
         show_rownames = F, scale="row",
         main = my.heatmap.title, 
         cellwidth = 15,
         border = NA)
dev.off()

my.out.stats.ctl <- paste0(my.outprefix,"_APOE_Genotype_ControlsOnly_all_genes_statistics.txt")
my.out.stats.treat  <- paste0(my.outprefix,"_APOE_Genotype_TREATMENT_only_all_genes_statistics.txt")
write.table(res.ctl, file = my.out.stats.ctl , sep = "\t" , row.names = T, quote=F)
write.table(res.treat, file = my.out.stats.treat , sep = "\t" , row.names = T, quote=F)

my.out.fdr5.ctl <- paste0(my.outprefix,"_APOE_Genotype_ControlsOnly_FDR5_genes_statistics.txt")
my.out.fdr5.treat  <- paste0(my.outprefix,"_APOE_Genotype_TREATMENT_only_FDR5_genes_statistics.txt")
write.table(res.ctl[genes.ctl,], file = my.out.fdr5.ctl, sep = "\t" , row.names = T, quote=F)
write.table(res.treat[genes.treat,], file = my.out.fdr5.treat, sep = "\t" , row.names = T, quote=F)

my.rdata.ctl <- paste0(my.outprefix,"_Genotype_Effect_ControlsONLY_DEseq2_object.RData")
my.rdata.treat <- paste0(my.outprefix,"_Genotype_Effect_TREATMENTONLY_DEseq2_object.RData")
save(res.ctl, file = my.rdata.ctl)
save(res.treat, file = my.rdata.treat)

################################################################################
#################### E. APOE4 17a vs APOE3 Control  ############################
################################################################################
# get matrix looking at groups separately
dds.E4treatE3con <- DESeqDataSetFromMatrix(countData = my.filtered.sva,
                                           colData   = dataDesign,
                                           design    = ~ group)
# run DESeq normalizations and export results
dds.deseq.E4treatE3con <- DESeq(dds.E4treatE3con)
res.E4treatE3con <- results(dds.deseq.E4treatE3con, contrast = c("group","E417aE2","E3CTL"))
res.E4treatE3con    <- res.E4treatE3con[!is.na(res.E4treatE3con$padj),]
genes.E4treatE3con  <- rownames(res.E4treatE3con)[res.E4treatE3con$padj < 0.05] 
my.num.E4treatE3con <- length(genes.E4treatE3con) # 1401 genes

my.heatmap.out <- paste(my.outprefix,"APOE417avsAPOE3Control_Heatmap_FDR5.pdf", sep = "_")

pdf(my.heatmap.out, onefile = F)
my.heatmap.title <- paste("APOE4 17aE2 vs APOE3 Control significant (FDR<5%), ", my.num.E4treatE3con, " genes",sep="")
pheatmap(tissue.cts[genes.E4treatE3con,],
         cluster_cols = F,
         cluster_rows = T,
         colorRampPalette(rev(c("#CC3333","#FF9999","#FFCCCC","white","#CCCCFF","#9999FF","#333399")))(50),
         show_rownames = F, scale="row",
         main = my.heatmap.title, 
         cellwidth = 15,
         border = NA)
dev.off()

my.out.stats.E4treatE3con <- paste0(my.outprefix,"_APOE4treatvsAPOE3con_all_genes_statistics.txt")
write.table(res.E4treatE3con, file = my.out.stats.E4treatE3con , sep = "\t" , row.names = T, quote=F)

my.out.fdr5.E4treatE3con <- paste0(my.outprefix,"_APOE4treatvsAPOE3con_FDR5_genes_statistics.txt")
write.table(res.E4treatE3con[genes.E4treatE3con,], file = my.out.fdr5.E4treatE3con, sep = "\t" , row.names = T, quote=F)

my.rdata.E4treatE3con <- paste0(my.outprefix,"_APOE4treatvsAPOE3con_DEseq2_object.RData")
save(res.E4treatE3con, file = my.rdata.E4treatE3con)

################################################################################
####################### F. make volcano plots  #################################
################################################################################

res.geno <- as.data.frame(res.geno)
res.E4treatE3con <- as.data.frame(res.E4treatE3con)
res.17a <- as.data.frame(res.17a)
res.ctl <- as.data.frame(res.ctl)
res.E4 <- results(dds.deseq.E4, contrast = c("treatment","17aE2","CTL")) #FC in E4 17a over E4 Control
res.E4    <- res.E4[!is.na(res.E4$padj),]
res.E3 <- results(dds.deseq.E3, contrast = c("treatment","17aE2","CTL")) #FC in E3 17a over E3 Control
res.E3    <- res.E3[!is.na(res.E3$padj),]

my_deseq_list <- list(
  "APOE4" = res.E4,
  "APOE3" = res.E3,
  "Geno" = res.geno,
  "E4TreatE3Con" = res.E4treatE3con,
  "17a" = res.17a,
  "Geno_controls" = res.ctl
)

# folder for volcano plots
dir.create("Volcano_Plots", showWarnings = FALSE)

for (i in seq_along(my_deseq_list)) {
  
  # get current DESeq2 results object
  res.current <- my_deseq_list[[i]]
  
  # get comparison name from the list
  comparison.name <- names(my_deseq_list)[i]
  
  # convert DESeq2 results to data frame
  volcano.df <- as.data.frame(res.current)
  
  # gene symbols are the row names
  volcano.df$Label <- rownames(volcano.df)
  
  label.df <- volcano.df %>%
    filter(padj < 0.05) %>%
    arrange(padj) %>%
    slice_head(n = 20)
  
  # remove rows that cant be plotted
  volcano.df <- volcano.df %>%
    filter(
      !is.na(log2FoldChange),
      !is.na(padj),
      padj > 0
    )
  
  # assign significance direction
  volcano.df$Direction <- "NS"
  
  volcano.df$Direction[
    volcano.df$padj < 0.05 &
      volcano.df$log2FoldChange > 0
  ] <- "Positive"
  
  volcano.df$Direction[
    volcano.df$padj < 0.05 &
      volcano.df$log2FoldChange < 0
  ] <- "Negative"
  
  volcano.df$Direction <- factor(
    volcano.df$Direction,
    levels = c("Negative", "NS", "Positive")
  )
  
  # label the 20 most significant genes
  label.df <- volcano.df %>%
    filter(padj < 0.05) %>%
    arrange(padj) %>%
    slice_head(n = 20)
  
  my.volcano.out <- file.path(
    "Volcano_Plots",
    paste0(comparison.name, "_volcano_FDR5.pdf")
  )
  
  # build plot
  p <- ggplot(
    volcano.df,
    aes(
      x = log2FoldChange,
      y = -log10(padj),
      color = Direction
    )
  ) +
    geom_point(
      alpha = 0.7,
      size = 1.5
    ) +
    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      linewidth = 0.4
    ) +
    geom_hline(
      yintercept = -log10(0.05),
      linetype = "dashed",
      linewidth = 0.4
    ) +
    geom_text_repel(
      data = label.df,
      aes(label = Label),
      size = 3,
      max.overlaps = 20,
      box.padding = 0.4,
      point.padding = 0.2,
      min.segment.length = 0,
      show.legend = FALSE
    ) +
    scale_color_manual(
      values = c(
        "Positive" = "lightgreen",
        "Negative" = "darkgreen",
        "NS"       = "grey70"
      )
    ) +
    coord_cartesian(
      xlim = c(-10, 10),
      ylim = c(0, 60)
    ) +
    theme_classic() +
    labs(
      title = comparison.name,
      x = "log2 fold change",
      y = "-log10(FDR)",
      color = NULL
    )
  
  # Save PDF
  ggsave(
    filename = my.volcano.out,
    plot = p,
    width = 7,
    height = 6
  )
  
  message("Saved: ", my.volcano.out)
}

################################################################################
# Perform gene set enrichment analysis for each dataset in list 
################################################################################

# go into output folder
setwd("~/Documents/SAD_May2026/VAT_RNA_Analysis/GSEA")


for (i in names(my_deseq_list)) {
  
  df <- as.data.frame(my_deseq_list[[i]])
  my.outprefix <- paste(Sys.Date(), i, sep = "_")
  
  # Make ranked gene list
  
  gene_list <- df$stat
  names(gene_list) <- rownames(df)
  
  gene_list <- gene_list[is.finite(gene_list)]
  gene_list <- gene_list[!is.na(names(gene_list)) & names(gene_list) != ""]
  gene_list <- gene_list[!duplicated(names(gene_list))]
  gene_list <- sort(gene_list, decreasing = TRUE)
  
  if (length(gene_list) < 10) {
    message("Skipping ", i, ": too few genes in ranked list")
    next
  }
  
  # Run GSEA
  
  gse <- gseGO(
    geneList      = gene_list,
    ont           = "ALL",
    keyType       = "SYMBOL",
    minGSSize     = 10,
    maxGSSize     = 1000,
    pvalueCutoff  = 0.05,
    verbose       = TRUE,
    OrgDb         = org.Mm.eg.db,
    pAdjustMethod = "fdr"
  )
  
  # Export GSEA results
  
  saveRDS(
    gse,
    file = paste(my.outprefix, "GSEA_ALL_sva.rds", sep = "_")
  )
  
  save(
    gse,
    file = paste(my.outprefix, "GSEA_ALL_sva.RData", sep = "_")
  )
  
  x <- as.data.frame(gse)
  
  write.table(
    x,
    file = paste(my.outprefix, "GSEA_ALL_sva.txt", sep = "_"),
    sep = "\t",
    row.names = TRUE,
    quote = FALSE
  )
  
  # Dotplot
  
  if (nrow(x) > 0) {
    
    my.out <- paste(my.outprefix, "GSEA_ALL.pdf", sep = "_")
    
    pdf(my.out, width = 10, height = 10)
    print(
      dotplot(gse, showCategory = 20, split = ".sign") +
        facet_grid(. ~ .sign)
    )
    dev.off()
    
  } else {
    message("No significant GSEA terms for ", i)
  }
  
  
  
}

## Go to Bubbleplot code 

#######################
sink(file = paste(Sys.Date(),"SAD_VAT_RNAseq_analysis_session_Info.txt", sep =""))
sessionInfo()
sink()
