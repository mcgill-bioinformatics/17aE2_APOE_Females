# Analysis overview: import preprocessed 48-hour metabolic cage recordings,
# merge animal body weights, plot time courses, fit body weight-adjusted
# linear models, and calculate pooled RER/body weight correlations.
# Input: individual tab-delimited recordings and metadata.xlsx.
# Output: PDF figures, per-outcome model reports, correlation report and session information.

################################################################################
######################### SAD Metabolic Cages  #################################
################################################################################

# input files are the last full 48 hours (12am to 12am) with outcomes in columns 
# and rows are time

# Checked November 3, 2026

# load libraries
library(tidyverse)
library(lubridate)
library(stringr)
library(readxl)
library(janitor)
library(emmeans)
library(broom)

# set working directory paths
# directory containing the preprocessed individual-animal 48-hour recordings
plot_dir <- "~/Downloads/MetabolicCages/PreProcessedFiles/Last2FullDays/"

# store plots in a subdirectory of the input directory
out_dir  <- file.path(plot_dir, "TargetMeasures_Plots")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# directory for model results
stats_dir_new <- file.path(plot_dir, "Stats_ANCOVA_TargetMeasures_dec")
dir.create(stats_dir_new, showWarnings = FALSE, recursive = TRUE)

# path to animal body weights and group metadata
meta_path <- "~/Downloads/MetabolicCages/metadata.xlsx"

# set measures of interest - must match column names
target_measures <- c("VO2(3)", "VCO2(3)", "RER", "H(3)", "DistD", "Drink", "Feed")

# set colors
group_colors <- c(
  "E3Con"  = "darkgreen",
  "E317a"  = "lightgreen",
  "E4Con"  = "purple4",
  "E417a"  = "mediumpurple1"
)

# read in metadata
meta_bw <- read_excel(meta_path) %>%
  mutate(
    # keep animal IDs as text for matching to filenames
    AnimalNumber = as.character(AnimalNumber),
    # convert body weights to numeric values for regression
    Bodyweight = as.numeric(Bodyweight),
    # standardize genotype labels to uppercase
    Genotype_meta = toupper(as.character(Genotype_meta)),
    # normalize treatment labels using case-insensitive substring matching
    Treatment_meta = case_when(
      str_detect(tolower(as.character(Treatment_meta)), "con") ~ "Con",
      str_detect(tolower(as.character(Treatment_meta)), "17")  ~ "17a",
      # Retain unmatched treatment labels as originally recorded.
      TRUE ~ as.character(Treatment_meta)
    )
  )

# list files from each animal
files <- list.files(plot_dir, pattern = "_Last2FullDays\\.txt$", full.names = TRUE)

# parse genotype/treatment from filename 
parse_meta_from_filename <- function(path) {
  # remove the directory path and file extension
  base <- tools::file_path_sans_ext(basename(path))
  
  # extract E3 or E4 regardless of capitalization
  geno <- str_extract(base, regex("E[34]", ignore_case = TRUE)) %>% toupper()
  # extract the control or 17a treatment label
  trt_raw <- str_extract(base, regex("(Con|17a)", ignore_case = TRUE))
  
  # convert recognized treatment labels to a consistent format
  trt <- case_when(
    is.na(trt_raw) ~ NA_character_,
    str_to_lower(trt_raw) == "con" ~ "Con",
    str_to_lower(trt_raw) == "17a" ~ "17a"
  )
  
  # return the filename identifier, genotype and treatment
  tibble(Animal = base, Genotype = geno, Treatment = trt)
}

# get animal number from file name
extract_animal_number <- function(animal_string) {
  # use the portion before the first underscore as the animal ID
  str_extract(animal_string, "^[^_]+")
}

# apply the import function to every file and stack the resulting rows
dat_all <- purrr::map_dfr(files, function(f) {
  # preserve instrument column names exactly
  dat <- read.delim(f, check.names = FALSE)
  
  # skip files lacking either required timestamp column
  if (!all(c("Date","Time") %in% names(dat))) {
    warning("Missing Date/Time in: ", basename(f))
    return(NULL)
  }
  
  # group information from the filename
  meta <- parse_meta_from_filename(f)
  
  # parsing timestamps
  datetime <- coalesce(
    mdy_hms(paste(dat$Date, dat$Time), quiet = TRUE),
    mdy_hm (paste(dat$Date, dat$Time), quiet = TRUE)
  )
  
  # skip a file if none of its timestamps can be parsed
  if (all(is.na(datetime))) {
    warning("Could not parse any datetimes in: ", basename(f))
    return(NULL)
  }
  
  # keep only required columns if present
  keep <- intersect(c("Date","Time", target_measures), names(dat))
  
  dat %>%
    # select the retained columns
    dplyr::select(all_of(keep)) %>%
    # add the parsed timestamp to each measurement row
    mutate(datetime = datetime) %>%
    # attach the filename-derived metadata to every row
    bind_cols(meta)
}) %>%
  # exclude rows with missing timestamps or unrecognized group labels
  filter(!is.na(datetime), !is.na(Genotype), !is.na(Treatment)) %>%
  mutate(
    # set E3 and Con as the first factor levels for downstream modeling
    Genotype = factor(Genotype, levels = c("E3", "E4")),
    Treatment = factor(Treatment, levels = c("Con", "17a")),
    # extract the clock hour (0–23) for light/dark classification
    hour_bin = hour(datetime),
    # combine genotype and treatment into a plotting group
    Group = paste0(Genotype, Treatment),
    # extract the ID used to match body weight metadata
    AnimalNumber = extract_animal_number(Animal)
  )

# grab body weight data
dat_all <- dat_all %>%
  # remove any existing body weight column before joining the metadata value
  dplyr::select(-matches("^Bodyweight$|^bodyweight$", ignore.case = TRUE)) %>%
  # keep all measurement rows and match body weight by animal ID; metadata IDs should be unique
  left_join(meta_bw %>% dplyr::select(AnimalNumber, Bodyweight), by = "AnimalNumber")

# report animals without matched body weights; retain their records for time-course plots.
if (any(is.na(dat_all$Bodyweight))) {
  missing_ids <- unique(dat_all$AnimalNumber[is.na(dat_all$Bodyweight)])
  warning("Missing Bodyweight for AnimalNumber IDs:\n", paste(missing_ids, collapse = ", "))
}

# none missing 

# make sure all measures are numeric
dat_all <- dat_all %>%
  # convert all target outcomes to numeric; nonnumeric entries become NA without conversion warnings
  mutate(across(all_of(target_measures), ~ suppressWarnings(as.numeric(.x))))

# define light/dark times
dat_all <- dat_all %>%
  mutate(
    # clock hour: dark 18:00–05:59, light 06:00–17:59
    Phase = case_when(
      hour_bin %in% c(18:23, 0:5) ~ "Dark",
      hour_bin %in% 6:17          ~ "Light",
      TRUE                        ~ NA_character_
    ),
    # set the phase ordering used in subsequent summaries
    Phase = factor(Phase, levels = c("Light", "Dark"))
  )

################################################################################
# A. function to make plots: continuous 48-hour mean ± 95% confidence interval
################################################################################

# generate and save one time-course plot for a specified instrument outcome
plot_one_measure <- function(measure_name) {
  
  # create a measure-specific dataset containing animal identifiers, group and timestamp
  df <- dat_all %>%
    select(
      AnimalNumber,
      Animal,
      Genotype,
      Treatment,
      Group,
      datetime,
      all_of(measure_name)
    ) %>%
    # use a common outcome name so the same function works for all measures
    rename(Value = all_of(measure_name)) %>%
    # remove observations with missing outcome values or timestamps
    filter(!is.na(Value), !is.na(datetime))
  
  # exit without generating a plot if no observations remain
  if (nrow(df) == 0) return(NULL)
  
  # set time zero separately for each animal
  df <- df %>%
    # perform time alignment independently for each animal
    group_by(AnimalNumber) %>%
    # sort records chronologically within each animal
    arrange(datetime, .by_group = TRUE) %>%
    mutate(
      # use the earliest nonmissing observation for this measure as time zero
      start_datetime = min(datetime, na.rm = TRUE),
      # calculate elapsed hours relative to the animal-specific starting timestamp
      Hours48 = as.numeric(
        difftime(datetime, start_datetime, units = "hours")
      ),
      
      # round to nearest 30-minute interval
      TimeBin48 = round(Hours48 * 2) / 2
    ) %>%
    # remove grouping before subsequent operations
    ungroup() %>%
    # keep bins from 0 through 48
    filter(TimeBin48 >= 0, TimeBin48 < 48)
  
  # collapse repeated measurements so each animal contributes one mean per time bin
  animal_time <- df %>%
    group_by(
      AnimalNumber,
      Animal,
      Genotype,
      Treatment,
      Group,
      TimeBin48
    ) %>%
    summarise(
      # calculate the arithmetic mean of observations within each animal and bin
      Value_time = mean(Value, na.rm = TRUE),
      # return an ungrouped summary table
      .groups = "drop"
    )
  
  # then calculate group mean, SEM, and CI
  # summarize animal-level means within each experimental group and time bin
  summ_48hr <- animal_time %>%
    group_by(
      Genotype,
      Treatment,
      Group,
      TimeBin48
    ) %>%
    summarise(
      # count unique animals contributing data to the bin
      n_animals = n_distinct(AnimalNumber),
      # calculate the mean across animals, weighting each animal equally
      mean = mean(Value_time, na.rm = TRUE),
      # calculate between-animal standard deviation
      sd = sd(Value_time, na.rm = TRUE),
      # calculate the standard error of the group mean
      sem = sd / sqrt(n_animals),
      # calculate the two-sided 95% t-based CI half-width
      ci95 = qt(0.975, df = n_animals - 1) * sem,
      .groups = "drop"
    ) %>%
    # sort the summary by genotype, treatment and time for plotting
    arrange(Genotype, Treatment, TimeBin48)
  
  # initialize the plot using the group-level summary table
  p <- ggplot(
    summ_48hr,
    aes(
      # time to x axis
      x = TimeBin48,
      # group mean to y axis
      y = mean,
      # line color.
      color = Group,
      # ribbon color.
      fill = Group,
      # draw separate trajectories for each  group
      group = Group
    )
  ) +
    # shade the first dark interval (hours 0–6)
    geom_rect(
      aes(xmin = 0, xmax = 6, ymin = -Inf, ymax = Inf),
      # prevent the shading layer from inheriting the group aesthetics
      inherit.aes = FALSE,
      # use a low-opacity background so data remain visible
      alpha = 0.08,
      fill = "gray"
    ) +
    # shade the overnight dark interval spanning hours 18–30
    geom_rect(
      aes(xmin = 18, xmax = 30, ymin = -Inf, ymax = Inf),
      inherit.aes = FALSE,
      alpha = 0.08,
      fill = "gray"
    ) +
    # shade the final dark interval spanning hours 42–48
    geom_rect(
      aes(xmin = 42, xmax = 48, ymin = -Inf, ymax = Inf),
      inherit.aes = FALSE,
      alpha = 0.08,
      fill = "gray"
    ) +
    # draw the pointwise 95% confidence interval around each group mean
    geom_ribbon(
      aes(
        ymin = mean - ci95, ymax = mean + ci95
      ),
      alpha = 0.25,
      color = NA
    ) +
    # connect the group means over time
    geom_line(linewidth = 0.9) +
    # E3 and E4 in separate panels in a single row
    facet_wrap(~ Genotype, nrow = 1) +
    # apply the predefined line colors
    scale_color_manual(
      values = group_colors,
      drop = FALSE
    ) +
    # apply the same colors to the confidence ribbons.
    scale_fill_manual(
      values = group_colors,
      drop = FALSE
    ) +
    # display a 48-hour axis with tick marks every six hours
    scale_x_continuous(
      breaks = seq(0, 48, by = 6),
      limits = c(0, 48),
      expand = expansion(mult = c(0, 0))
    ) +
    # use a white-background theme.
    theme_bw() +
    # remove minor grid lines and the legend title
    theme(
      panel.grid.minor = element_blank(),
      legend.title = element_blank()
    ) +
    # label the plot with the outcome, interval and interpretation of shading
    labs(
      title = paste0(
        measure_name,
        " across the last 48 hours"
      ),
      subtitle = "Mean ± 95% CI; shaded regions indicate dark phase",
      x = "Time from start of first full day (hours)",
      y = measure_name
    )
  
  # replace punctuation in the measurement name with underscores for safe filenames
  safe_name <- gsub(
    "[^A-Za-z0-9]+",
    "_",
    measure_name
  )
  
  # save PDF
  ggsave(
    filename = file.path(
      out_dir,
      paste0("48hr_mean_ci_", safe_name, ".pdf")
    ),
    plot = p,
    width = 11,
    height = 4.5
  )
  
  p
}

# repeat the plotting function for every target measure
purrr::walk(target_measures, plot_one_measure)


################################################################################
# B. general linear model with body weight as covariate
################################################################################

# return one mean per animal for the full recording and each light/dark phase
make_animal_phase_summary <- function(measure_name) {
  
  # phase means per animal
  phase_means <- dat_all %>%
    dplyr::select(AnimalNumber, Genotype, Treatment, Group, Bodyweight, Phase, all_of(measure_name)) %>%
    # standardize the outcome column name
    rename(Value = all_of(measure_name)) %>%
    # exclude missing values required for phase-specific model
    filter(!is.na(Value), !is.na(Bodyweight), !is.na(Phase)) %>%
    # group by animal, experimental group, body weight and phase
    group_by(AnimalNumber, Genotype, Treatment, Group, Bodyweight, Phase) %>%
    # average all available observations across both days within each phase
    summarise(Value_mean = mean(Value, na.rm = TRUE), .groups = "drop") %>%
    # create a character phase label to combine with the AllDay summary
    mutate(Phase2 = as.character(Phase)) %>%
    dplyr::select(-Phase)
  
  # calculate the full-recording mean independently of the phase-specific means
  allday_means <- dat_all %>%
    dplyr::select(AnimalNumber, Genotype, Treatment, Group, Bodyweight, all_of(measure_name)) %>%
    rename(Value = all_of(measure_name)) %>%
    # exclude missing outcomes or body weights
    filter(!is.na(Value), !is.na(Bodyweight)) %>%
    # group by animal and experimental identifiers without separating phases
    group_by(AnimalNumber, Genotype, Treatment, Group, Bodyweight) %>%
    # average all available observations across the full recording
    summarise(Value_mean = mean(Value, na.rm = TRUE), .groups = "drop") %>%
    # label the full-recording summary AllDay
    mutate(Phase2 = "AllDay")
  
  # stack the full-recording and phase-specific summaries
  bind_rows(allday_means, phase_means) %>%
    mutate(
      # set the order of the three analysis periods
      Phase2 = factor(Phase2, levels = c("AllDay", "Light", "Dark")),
      Genotype = factor(Genotype, levels = c("E3", "E4")),
      Treatment = factor(Treatment, levels = c("Con", "17a"))
    )
}

# fit and compare two nested linear models for one outcome and one analysis period
run_lm_one <- function(df_phase) {
  
  # parallel slopes 
  # fit genotype, treatment and their interaction with a common body weight slope
  fit_parallel <- lm(
    Value_mean ~ Genotype * Treatment + Bodyweight,
    data = df_phase
  )
  
  # full model allowing bodyweight slopes to differ
  # fit all main effects and interactions, allowing a separate body weight slope for each group
  fit_full <- lm(
    Value_mean ~ Genotype * Treatment * Bodyweight,
    data = df_phase
  )
  
  # compare models
  # use a nested-model F test to assess whether group-specific slopes improve fit
  comp <- stats::anova(fit_parallel, fit_full)
  # extract the p-value for the additional body weight interaction terms
  p_slope <- comp$`Pr(>F)`[2]
  
  # select the full model when the slope test is significant at the nominal 0.05 threshold
  if (!is.na(p_slope) && p_slope < 0.05) {
    chosen <- fit_full
    model_type <- "Non-parallel slopes"
  } else {
    # otherwise retain the common-slope model (including when the slope-test p-value is missing)
    chosen <- fit_parallel
    model_type <- "Parallel slopes"
  }
  
  # estimate adjusted means for each genotype-treatment combination from the selected model
  emm <- emmeans::emmeans(
    chosen,
    ~ Genotype * Treatment,
    at = list(
      # evaluate every group at the same body weight
      Bodyweight = mean(df_phase$Bodyweight, na.rm = TRUE)
    )
  )
  
  # tukey-adjusted pairwise comparisons
  pairwise <- as.data.frame(
    pairs(emm, adjust = "tukey")
  )
  
  # return model choice, slope test, ANOVA, coefficients, adjusted means and contrasts.
  list(
    model_type = model_type,
    p_slope_test = p_slope,
    # export sequential (Type I) ANOVA for the selected model
    anova = as.data.frame(broom::tidy(stats::anova(chosen))),
    # export coefficient estimates, standard errors, test statistics and p-values
    coef = as.data.frame(broom::tidy(chosen)),
    # export adjusted means and their default 95% confidence intervals
    emms = as.data.frame(emm),
    pairs = pairwise
  )
}

# export results to a txt file
dir.create(stats_dir_new, recursive = TRUE, showWarnings = FALSE)

# repeat the model analysis for each target metabolic outcome
for (m in target_measures) {
  
  # construct the animal-level summary for the current outcome
  df_m <- make_animal_phase_summary(m)
  
  # define a separate text report for each outcome using a filename-safe label
  out_file <- file.path(
    stats_dir_new,
    paste0(
      "LM_",
      gsub("[^A-Za-z0-9]+", "_", m),
      ".txt"
    )
  )
  
  # for txt file
  output <- capture.output({
    
    cat("====================================\n")
    cat("Measure:", m, "\n")
    cat("====================================\n\n")
    
    # analyze AllDay, Light and Dark separately
    for (ph in levels(df_m$Phase2)) {
      
      # one analysis period so each animal contributes one mean to the model
      df_ph <- dplyr::filter(df_m, Phase2 == ph)
      
      cat("\n------------------------------------\n")
      cat("Phase:", ph, "\n")
      # the number of unique animals included in this period
      cat("N animals:", dplyr::n_distinct(df_ph$AnimalNumber), "\n")
      cat("------------------------------------\n")
      
      # the number of summary rows in each genotype-treatment combination
      print(
        as.data.frame(
          dplyr::count(df_ph, Genotype, Treatment)
        )
      )
      
      # catch model errors so the remaining periods and outcomes can still be analyzed
      tryCatch({
        
        # fit models and retrieve the selected-model results
        res <- run_lm_one(df_ph)
        
        cat("\nModel decision:", res$model_type, "\n")
        cat("Slope-test p:", res$p_slope_test, "\n\n")
        
        # print the sequential ANOVA table
        cat("ANOVA (chosen model):\n")
        print(res$anova)
        
        # print the regression coefficient table
        cat("\nCoefficients:\n")
        print(res$coef)
        
        # print the body weight-adjusted group means
        cat("\nEstimated marginal means:\n")
        print(res$emms)
        
        # print Tukey-adjusted pairwise comparisons
        cat("\nPairwise comparisons (Tukey-adjusted):\n")
        print(res$pairs)
        
      }, error = function(e) {
        
        # record any model error in the report
        cat("\nERROR:", conditionMessage(e), "\n")
        
      })
    }
  })
  
  # write the captured report
  writeLines(output, out_file)
}



################################################################################
# C. Correlation of RER vs Bodyweight
################################################################################

# dedicated output location for RER/body weight correlation results.
cor_dir <- file.path(out_dir, "RER_Bodyweight_Correlations")
dir.create(cor_dir, showWarnings = FALSE, recursive = TRUE)

# reuse the animal-level summary function for RER.
df_rer <- make_animal_phase_summary("RER") %>%
  # three analysis periods
  filter(Phase2 %in% c("AllDay", "Light", "Dark")) %>%
  mutate(
    Phase2   = factor(Phase2, levels = c("AllDay","Light","Dark")),
    Treatment = factor(trimws(as.character(Treatment)), levels = c("Con","17a")),
    Genotype  = factor(trimws(as.character(Genotype)),  levels = c("E3","E4"))
  )

# set the order of the groups
df_rer$Group <- factor(
  paste0(df_rer$Genotype, df_rer$Treatment),
  levels = c("E3Con","E317a","E4Con","E417a")
)

# define the text file for pooled Pearson correlation results
cor_stats_file <- file.path(cor_dir, "RER_vs_Bodyweight_correlations.txt")
sink(cor_stats_file)

cat("RER vs Bodyweight correlations (Pearson)\n")
cat("======================================\n\n")

# calculate correlations separately for each analysis period
for (ph in levels(df_rer$Phase2)) {
  
  # select animal-level RER and body weight pairs for the current period
  df_ph <- df_rer %>%
    filter(Phase2 == ph) %>%
    # remove incomplete pairs
    drop_na(Bodyweight, Value_mean)
  
  # test the pooled Pearson correlation across all groups; no genotype or treatment adjustment
  ct <- cor.test(df_ph$Bodyweight, df_ph$Value_mean, method = "pearson")
  
  cat("--------------------------------------\n")
  cat("Phase:", ph, "\n")
  # the number of complete animal-level pairs
  cat("N =", nrow(df_ph), "\n")
  # Pearson correlation coefficient r
  cat("r =", unname(ct$estimate), "\n")
  # two-sided correlation-test p-value
  cat("p =", ct$p.value, "\n\n")
  
  # scatterplot of body weight versus animal-level mean RER
  p_cor <- ggplot(df_ph,
                  aes(x = Bodyweight,
                      y = Value_mean,
                      color = Group)) +
    
    # one point per animal
    geom_point(size = 2.5, alpha = 0.9) +
    
    # fit one ordinary least-squares regression across all animals
    geom_smooth(
      # all experimental groups share a single regression line
      aes(group = 1),
      method = "lm",
      color = "black",
      fill = "grey70",
      # 95% confidence band for the fitted mean regression line
      se = TRUE,
      linewidth = 1
    ) +
    
    # colors
    scale_color_manual(
      values = group_colors,
      breaks = c("E3Con","E317a","E4Con","E417a"),
      labels = c("E3 Con","E3 17a","E4 Con","E4 17a"),
      drop = FALSE
    ) +
    
    # white-background
    theme_bw() +
    theme(
      panel.grid.minor = element_blank(),
      legend.title = element_blank()
    ) +
    
    # label with the analysis period, Pearson r and p-value
    labs(
      title = paste0("RER vs Bodyweight (", ph, ")"),
      subtitle = paste0(
        "Pearson r = ", round(unname(ct$estimate), 3),
        ", p = ", signif(ct$p.value, 3)
      ),
      x = "Bodyweight (g)",
      y = "RER (animal-level mean)"
    )
  
  # save PDF 
  ggsave(
    filename = file.path(cor_dir, paste0("RER_vs_BW_", ph, "_Combined.pdf")),
    plot = p_cor,
    width = 6.8,
    height = 4.8
  )
}

sink()

#######################
sink(file = paste(Sys.Date(),"SAD_MetabolicCage_analysis_session_Info.txt", sep =""))
sessionInfo()
sink()


