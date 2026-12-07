################################################################################
############################ SAD ART ANOVA  ####################################
################################################################################

# set working directory
setwd("~/Documents/SAD_May2026")

# Exports all ANOVA + post hoc results to one .txt file

# load libraries
library(readxl)
library(ARTool)
library(emmeans)
library(dplyr)

# read in excel file containing all results
df <- read_excel("SAD_ART_test.xlsx")

# make sure grouping variables are factors
df <- df %>%
  mutate(
    Genotype  = factor(Genotype),
    Treatment = factor(Treatment)
  )

# identify dependent variables  = every column except Genotype and Treatment
dep_vars <- setdiff(names(df), c("Genotype", "Treatment"))

# make output file
out_file <- "ART_ANOVA_females_all_results_updated.txt"

sink(out_file)

cat("============================================================\n")
cat("ART ANOVA RESULTS FOR ALL DEPENDENT VARIABLES\n")
cat("============================================================\n\n")

# loop through all of the dependent variables
for (var in dep_vars) {
  
  cat("------------------------------------------------------------\n")
  cat("Dependent variable:", var, "\n")
  cat("------------------------------------------------------------\n")
  
  # keep only needed columns for this analysis
  dat_sub <- df %>%
    select(Genotype, Treatment, all_of(var)) %>%
    filter(!is.na(.data[[var]]))
  
  # rename outcome to a standard name so formulas are easier
  dat_sub <- dat_sub %>%
    rename(Y = all_of(var))
  
  # print sample sizes
  cat("Rows included:", nrow(dat_sub), "\n")
  cat("Group counts:\n")
  print(table(dat_sub$Genotype, dat_sub$Treatment))
  cat("\n")
 
   # check normality
  cat("Normality checks (Shapiro-Wilk):\n")
  
  normality_results <- dat_sub %>%
    dplyr::group_by(Genotype, Treatment) %>%
    dplyr::summarise(
      n = dplyr::n(),
      W = tryCatch(
        unname(shapiro.test(Y)$statistic),
        error = function(e) NA_real_
      ),
      p_value = tryCatch(
        shapiro.test(Y)$p.value,
        error = function(e) NA_real_
      ),
      .groups = "drop"
    )
  
  print(normality_results)
  
  cat("\n")
  
  # ART model
  tryCatch({
    
    model_art <- art(Y ~ Genotype * Treatment, data = dat_sub)
    
    cat("ANOVA:\n")
    print(anova(model_art))
    cat("\n")
    
    # Post hoc on Genotype:Treatment combinations
    cat("Post hoc pairwise comparisons (Genotype x Treatment):\n")
    
    posthoc <- art.con(
      model_art,
      "Genotype:Treatment",
      adjust = "tukey"
    )
    
    print(posthoc)
    cat("\n")
    
  }, error = function(e) {
    cat("Model failed for", var, "\n")
    cat("Error message:", conditionMessage(e), "\n\n")
  })
}

sink()

#######################
sink(file = paste(Sys.Date(),"SAD_ARTAnova_analysis_session_Info.txt", sep =""))
sessionInfo()
sink()

