################################################################################
####################### APOE3 x APOE4 GSEA Bubbleplot ##########################
################################################################################

# This code takes the GSEA output and looks for similar pathways

# Checked on November 3, 2026

# load libraries
library('pheatmap') 
library(ggplot2) 
library(scales) 


# set working directory
setwd("~/Documents/SAD_May2026/VAT_RNA_Analysis/GSEA")

# set options
options(stringsAsFactors = F)

####################
##### FUNCTION #####
####################
# This function makes bubble plots from proteomics and rna-seq GSEA statistics (FDR 5)
# INPUT: my.data.name = output file name describing the gene set name and FDR
#        FDR = false discovery rate (0.05)
#        my.threshold = if threshold is 2, the bubble plot will display pathways
#                 that are present in at least 2 or more columns
#        my.colnames = names of columns for the bubble plot


get_enrich_balloons <- function(my.data.name, FDR, my.threshold = 2,
                                my.colnames = c("APOE4", "APOE3") ) {
  
  if (FDR == 5) {
    my.enrich.sets <- list.files(".", pattern = "*sva.txt")
  }
  
  # reorder files based on colnames
  my.columns <<- c() 
  
  for (i in 1:length(my.colnames)) {
    my.columns <<- c(my.columns,
                     grep(paste("_", my.colnames[i], "_", sep = ""), my.enrich.sets))
  }
  
  # get data from significant FDR
  my.tissues <- vector(length=length(my.colnames), mode="list")
  names(my.tissues) <- my.colnames
  my.pathways <- c()
  
  for ( i in 1:length(my.columns)) {
    my.file <- my.enrich.sets[my.columns[i]]
    print(my.file);
    my.tissues[[i]] <- read.csv(paste("./", my.file, sep=""), sep="\t", header=T) 
    row.names(my.tissues[[i]]) <- my.tissues[[i]]$Description
    my.pathways <- unique(c(my.pathways, rownames(my.tissues[[i]])))
    
  }
  print(my.pathways)
  
  ## prepapre output data
  # p-val matrix
  my.matrix <<- matrix(0,length(my.pathways),length(my.colnames)) # default: -log10(1) pval == 0 no enrichment
  
  # Enrichment matrix
  my.matrix2 <<- matrix(0,length(my.pathways),length(my.colnames)) # initialize with Enrichment = 0 if no enrich
  
  # matrix with record of significance
  my.matrix3 <<- matrix(0,length(my.pathways),length(my.colnames)) # to get sigificant pathways
  
  colnames(my.matrix)  <<- my.colnames
  colnames(my.matrix2) <<- my.colnames
  rownames(my.matrix)  <<- my.pathways
  rownames(my.matrix2) <<- my.pathways
  colnames(my.matrix3) <<- my.colnames
  rownames(my.matrix3) <<- my.pathways
  
  # collect data from files
  for (i in 1:length(my.pathways)) {
    #print(my.pathways[i])
    
    for (j in 1:length(my.colnames)) { # tissues 
      
      my.id <- which(rownames(my.tissues[[j]]) %in% my.pathways[i])
      #print(paste(j, length(my.id)))
      if(length(my.id) == 1) { # if was significant in this geno (and not on both tail ends, which would be 2)
        #print('IN')
        
        my.matrix[i,j] <<- -log10(my.tissues[[j]]$pvalue[my.id]+1e-10) # log(0) is undefined
        
        my.matrix2[i,j] <<- my.tissues[[j]]$NES[my.id]
        
        my.matrix3[i,j] <<- 1
        
      }
    }
  }
  
  # find pathways significant in threshold (minimum) or more tissues (2 potential from our experiments)
  my.sigs <- apply(my.matrix3[,c(1:2)],1,sum) >= my.threshold    
  my.res.enrich <<- data.frame(my.matrix2[my.sigs,])
  my.pval.enrich <- data.frame(my.matrix[my.sigs,])
  
  # sort by average change
  my.average <- apply(my.res.enrich[,c(1:2)],1,mean)
  my.sorted <- sort(my.average,index.return=T,decreasing=T)
  my.res.enrich2 <<- my.res.enrich[my.sorted$ix,]
  
  my.pval.enrich2 <- data.frame(my.pval.enrich[my.sorted$ix,])
  
  my.txtname <- paste(Sys.Date(),"SAD_VAT_RNAseq_Enrichment_table",my.data.name,"pathways_significant_in",my.threshold,"or_more_pvalenrich.txt", sep="_")
  
  write.table(my.res.enrich2,file=my.txtname,sep="\t",quote=F)
  
  my.res.enrich2$Pathnames <<- rownames(my.res.enrich2)
  
  # format for ggplot
  my.res.enrich2$Pathnames <<- rownames(my.res.enrich2)
  my.res.enrich3 <<- cbind(my.res.enrich2[,c('Pathnames',my.colnames[1])],rep(my.colnames[1],dim(my.res.enrich2)[1]),my.pval.enrich2[,my.colnames[1]])
  colnames(my.res.enrich3) <<- c('Pathnames','NES','condition','minusLog10Pval')
  for ( h in 2:length(my.colnames)) {
    my.new <- cbind(my.res.enrich2[,c('Pathnames',my.colnames[h])],rep(my.colnames[h],dim(my.res.enrich2)[1]),my.pval.enrich2[,my.colnames[h]])
    colnames(my.new) <- colnames(my.res.enrich3)
    my.res.enrich3 <<- rbind(my.res.enrich3, 
                             my.new)
  }
  
  my.max <<- max(my.res.enrich3$NES)
  my.min <<- min(my.res.enrich3$NES)
  my.values <- c(my.min,0.75*my.min,0.5*my.min,0.25*my.min,0,0.25*my.max,0.5*my.max,0.75*my.max,my.max)
  my.scaled <- rescale(my.values, to = c(0, 1))
  my.color.vector <- c("darkblue","dodgerblue4","dodgerblue3","dodgerblue1","white","lightcoral","brown1","firebrick2","firebrick4")
  
  # to preserve the wanted order
  my.res.enrich3$condition <- factor(my.res.enrich3$condition, levels = unique(my.res.enrich3$condition))
  my.res.enrich3$Pathnames <- factor(my.res.enrich3$Pathnames, levels = rev(unique(my.res.enrich3$Pathnames)))
  
  my.pdfname <- paste(Sys.Date(),"SAD_VAT_RNAseq_Enrichment_BALLOON_plot",my.data.name,"pathways_significant_in",my.threshold,"or_more.pdf", sep="_")
  
  pdf(my.pdfname, onefile=T, height = max(5, sum(my.sigs)/3), width=24)
  
  my.plot <- ggplot(my.res.enrich3,aes(x=condition,y=Pathnames,colour=NES,size=minusLog10Pval))+ theme(text = element_text(size=16))+ geom_point(shape = 16)
  
  my.plot <- my.plot + ggtitle("GSEA") + labs(x = "Condition", y = "Pathways")
  my.plot <- my.plot + scale_colour_gradientn(colours = my.color.vector,space = "Lab", na.value = "grey50", guide = "colourbar", values = my.scaled)
  print(my.plot)
  dev.off()  
}

# source code
get_enrich_balloons("GSEA_ALL_sva", 5)

### Get top 5 up and down by NES

# k = how many from top and bottom
get_top_bottom_row_indices <- function(df, k = 5) {
  # returns full row indices in df
  split_rows <- split(seq_len(nrow(df)), df$condition)
  idx <- unlist(lapply(split_rows, function(rows) {
    nes <- df$NES[rows]
    o <- order(nes)                 # ascending: lows first, highs last
    c(rows[head(o, k)], rows[tail(o, k)])
  }), use.names = FALSE)
  unique(idx)
}

top_bottom_idx <- get_top_bottom_row_indices(my.res.enrich3, k = 5)

# select the corresponding rows 
filtered_data <- my.res.enrich3[top_bottom_idx, , drop = FALSE]

# label pathways coming from APOE4 with a 1 at the end
base_paths <- unique(filtered_data$Pathnames)
suffixes <- c("", "1")
selected_with_suffix <- as.vector(outer(base_paths, suffixes, paste0))

# subset and clean
my.res.enrich4 <- my.res.enrich3[selected_with_suffix, , drop = FALSE]
my.res.enrich4 <- na.omit(my.res.enrich4)

# order top-to-bottom as they appear
my.res.enrich4$order <- rev(seq_len(nrow(my.res.enrich4)))

# plot
my.pdfname <- paste(Sys.Date(), "SAD_VAT_RNAseq_Enrichment_BALLOON_plot_TOP5updownNES_eachgeno.pdf", sep = "_")

pdf(my.pdfname, onefile = TRUE, height = 6, width = 12)

my.plot <- ggplot(
  my.res.enrich4,
  aes(x = condition, y = reorder(Pathnames, order), colour = NES, size = minusLog10Pval)
) +
  theme(text = element_text(size = 16)) +
  geom_point(shape = 16) +
  theme_bw() +
  ggtitle("GSEA") +
  labs(x = "Condition", y = "Pathways")

my.color.vector <- c("darkblue","dodgerblue4","dodgerblue3","dodgerblue1","white",
                     "lightcoral","brown1","firebrick2","firebrick4")
my.max <- max(my.res.enrich4$NES, na.rm = TRUE)
my.min <- min(my.res.enrich4$NES, na.rm = TRUE)
my.values <- c(my.min, 0.75*my.min, 0.5*my.min, 0.25*my.min, 0,
               0.25*my.max, 0.5*my.max, 0.75*my.max, my.max)
my.scaled <- rescale(my.values, to = c(0, 1))

my.plot <- my.plot +
  scale_colour_gradientn(colours = my.color.vector, space = "Lab",
                         na.value = "grey50", guide = "colourbar",
                         values = my.scaled)

print(my.plot)
dev.off()


#######################
sink(paste0(Sys.Date(),"_Bubbleplot_sessionInfo.txt"))
sessionInfo()
sink()
