  #============================================================================
  # Blood Glucose Dynamics Modeling Using Nonlinear Regression
  # Dataset: 21,919 samples with 6 predictors and 1 target variable
  # ============================================================================

# Load required libraries
library(ggplot2)
library(corrplot)
library(gridExtra)
library(MASS)


# ============================================================================
# TASK 1: PRELIMINARY DATA ANALYSIS
# ============================================================================

# Load the dataset
data <- read.csv("D:/STAT/Assgnment/dataset.csv", check.names = FALSE)

# Display basic information
cat("============================================\n")
cat("DATASET OVERVIEW\n")
cat("============================================\n")
cat("Dataset Dimensions:", nrow(data), "rows ×", ncol(data), "columns\n\n")

cat("Column Names:\n")
print(colnames(data))

cat("\nFirst 10 rows:\n")
print(head(data, 10))

cat("\nLast 10 rows:\n")
print(tail(data, 10))

cat("\n============================================\n")
cat("SUMMARY STATISTICS\n")
cat("============================================\n")
print(summary(data))

# Check for missing values
cat("\n============================================\n")
cat("MISSING VALUES CHECK\n")
cat("============================================\n")
missing_counts <- colSums(is.na(data))
missing_pct <- (missing_counts / nrow(data)) * 100
missing_df <- data.frame(
  Variable = names(missing_counts),
  Missing_Count = missing_counts,
  Missing_Percentage = round(missing_pct, 2)
)
print(missing_df)

# Check data types
cat("\n============================================\n")
cat("DATA TYPES\n")
cat("============================================\n")
print(str(data))

# --- 1.0 DETAILED DISTRIBUTION ANALYSIS ---
cat("\n============================================\n")
cat("DETAILED DISTRIBUTION CHARACTERISTICS\n")
cat("============================================\n")

# Install and load required packages for distribution analysis
if(!require(moments)) install.packages("moments")
library(moments)
if(!require(e1071)) install.packages("e1071")
library(e1071)

# Function to interpret distribution characteristics
interpret_distribution <- function(var_name, x) {
  # Clean the data
  if(!is.numeric(x)) {
    cat(sprintf("  ERROR: %s is not numeric (type: %s)\n", var_name, class(x)))
    return(NULL)
  }
  
  x_clean <- x[!is.na(x)]
  
  if(length(x_clean) == 0) {
    cat(sprintf("  ERROR: %s has no valid data\n", var_name))
    return(NULL)
  }
  
  # Calculate statistics
  mean_val <- mean(x_clean)
  median_val <- median(x_clean)
  sd_val <- sd(x_clean)
  skew_val <- skewness(x_clean)
  kurt_val <- kurtosis(x_clean)
  excess_kurt <- kurt_val - 3  # Excess kurtosis
  
  # Interpretations
  cat(sprintf("\n%s:\n", var_name))
  cat(sprintf("  Mean:              %.4f\n", mean_val))
  cat(sprintf("  Median:            %.4f\n", median_val))
  cat(sprintf("  Std Dev:           %.4f\n", sd_val))
  cat(sprintf("  Skewness:          %.4f", skew_val))
  
  # Skewness interpretation
  if(abs(skew_val) < 0.5) {
    cat(" → Approximately symmetric\n")
  } else if(skew_val >= 0.5 && skew_val < 1) {
    cat(" → Moderately right-skewed\n")
  } else if(skew_val >= 1) {
    cat(" → Highly right-skewed\n")
  } else if(skew_val <= -0.5 && skew_val > -1) {
    cat(" → Moderately left-skewed\n")
  } else {
    cat(" → Highly left-skewed\n")
  }
  
  cat(sprintf("  Kurtosis:          %.4f", kurt_val))
  cat(sprintf(" (Excess: %.4f)", excess_kurt))
  
  # Kurtosis interpretation
  if(abs(excess_kurt) < 0.5) {
    cat(" → Mesokurtic (Normal-like tails)\n")
  } else if(excess_kurt >= 0.5) {
    cat(" → Leptokurtic (Heavy-tailed)\n")
  } else {
    cat(" → Platykurtic (Light-tailed)\n")
  }
  
  # Overall distribution description
  cat("  Description:       ")
  
  if(abs(skew_val) < 0.5 && abs(excess_kurt) < 0.5) {
    cat("Approximately normally distributed")
  } else if(skew_val > 1 && excess_kurt > 1) {
    cat("Right-skewed with heavy tails - sporadic high values expected")
  } else if(skew_val < -1 && excess_kurt > 1) {
    cat("Left-skewed with heavy tails - sporadic low values expected")
  } else if(skew_val > 0.5) {
    cat("Right-skewed distribution - occasional high values")
  } else if(skew_val < -0.5) {
    cat("Left-skewed distribution - occasional low values")
  } else if(excess_kurt > 1) {
    cat("Symmetric but heavy-tailed - more extreme values than normal")
  } else if(excess_kurt < -1) {
    cat("Light-tailed - fewer extreme values than normal")
  }
  cat("\n")
  
  # Return values for later use
  return(list(mean=mean_val, median=median_val, sd=sd_val, 
              skewness=skew_val, kurtosis=kurt_val, excess_kurtosis=excess_kurt))
}

# Analyze each variable
variables <- c('bg+1:00', 'bg_mean', 'insulin_sum', 'carbs_sum', 
               'hr_mean', 'steps_sum', 'cals_sum')

# Verify column names exist
cat("\nVerifying column names in dataset:\n")
print(colnames(data))
cat("\n")

# Check if columns can be accessed
cat("Testing data access:\n")
for(var in variables) {
  if(var %in% colnames(data)) {
    test_val <- data[[var]][1]
    cat(sprintf("  %-15s: ✓ Accessible (first value: %s)\n", var, test_val))
  } else {
    cat(sprintf("  %-15s: ✗ NOT FOUND\n", var))
  }
}
cat("\n")

distribution_stats <- list()
for(var in variables) {
  if(var %in% colnames(data)) {
    distribution_stats[[var]] <- interpret_distribution(var, data[[var]])
  } else {
    cat(sprintf("WARNING: Variable '%s' not found in dataset. Skipping...\n", var))
  }
}

# Create comprehensive distribution analysis plots
cat("\n============================================\n")
cat("CREATING DETAILED DISTRIBUTION PLOTS\n")
cat("============================================\n")

png("00_detailed_distributions.png", width=2000, height=2400, res=100)
par(mfrow=c(7,4), mar=c(4,4,3,2))

for(var in variables) {
  x <- data[[var]]
  x_clean <- x[!is.na(x)]
  stats <- distribution_stats[[var]]
  
  # 1. Histogram with density and normal overlay
  hist(x_clean, probability=TRUE, col='lightblue', border='white',
       main=paste(var, '- Histogram'),
       xlab=var, breaks=50, cex.main=0.9)
  lines(density(x_clean), col='red', lwd=2.5)
  curve(dnorm(x, mean=stats$mean, sd=stats$sd), 
        add=TRUE, col='darkblue', lwd=2, lty=2)
  legend('topright', c('Actual', 'Normal'), 
         col=c('red', 'darkblue'), lty=c(1,2), lwd=2, cex=0.7)
  
  # 2. Q-Q plot
  qqnorm(x_clean, main=paste(var, '- Q-Q Plot'), 
         pch=20, cex=0.5, col=rgb(0,0,1,0.3), cex.main=0.9)
  qqline(x_clean, col='red', lwd=2.5)
  
  # 3. Boxplot with statistics
  boxplot(x_clean, main=paste(var, '- Boxplot'), 
          col='lightgreen', border='darkgreen', cex.main=0.9)
  points(1, stats$mean, pch=4, col='red', cex=2, lwd=2)
  legend('topright', c('Mean'), col='red', pch=4, cex=0.7)
  
  # 4. Text summary
  plot.new()
  text(0.5, 0.95, paste(var, "Statistics"), cex=1.2, font=2)
  text(0.1, 0.80, paste("Skewness:", round(stats$skewness, 3)), pos=4, cex=0.9)
  text(0.1, 0.70, paste("Excess Kurt:", round(stats$excess_kurtosis, 3)), pos=4, cex=0.9)
  text(0.1, 0.60, paste("Mean:", round(stats$mean, 3)), pos=4, cex=0.9)
  text(0.1, 0.50, paste("Median:", round(stats$median, 3)), pos=4, cex=0.9)
  text(0.1, 0.40, paste("SD:", round(stats$sd, 3)), pos=4, cex=0.9)
  
  # Interpretation text
  if(stats$skewness > 0.5) {
    skew_text <- "Right-skewed"
  } else if(stats$skewness < -0.5) {
    skew_text <- "Left-skewed"
  } else {
    skew_text <- "Symmetric"
  }
  
  if(stats$excess_kurtosis > 0.5) {
    kurt_text <- "Heavy-tailed"
  } else if(stats$excess_kurtosis < -0.5) {
    kurt_text <- "Light-tailed"
  } else {
    kurt_text <- "Normal tails"
  }
  
  text(0.1, 0.25, paste("Shape:", skew_text), pos=4, cex=0.9, col='blue')
  text(0.1, 0.15, paste("Tails:", kurt_text), pos=4, cex=0.9, col='blue')
}

par(mfrow=c(1,1))
dev.off()
cat("✓ Saved: 00_detailed_distributions.png\n")

# Create a summary table
cat("\n============================================\n")
cat("DISTRIBUTION SUMMARY TABLE\n")
cat("============================================\n")

summary_table <- data.frame(
  Variable = variables,
  Mean = sapply(distribution_stats, function(x) round(x$mean, 4)),
  Median = sapply(distribution_stats, function(x) round(x$median, 4)),
  SD = sapply(distribution_stats, function(x) round(x$sd, 4)),
  Skewness = sapply(distribution_stats, function(x) round(x$skewness, 4)),
  Excess_Kurtosis = sapply(distribution_stats, function(x) round(x$excess_kurtosis, 4)),
  Shape = sapply(distribution_stats, function(x) {
    if(x$skewness > 0.5) "Right-skewed"
    else if(x$skewness < -0.5) "Left-skewed"
    else "Symmetric"
  }),
  Tails = sapply(distribution_stats, function(x) {
    if(x$excess_kurtosis > 0.5) "Heavy"
    else if(x$excess_kurtosis < -0.5) "Light"
    else "Normal"
  })
)

print(summary_table)

# Export summary table to CSV for easy inclusion in report
write.csv(summary_table, "distribution_summary_table.csv", row.names=FALSE)
cat("\n✓ Saved: distribution_summary_table.csv\n")

# --- Create Beautiful Summary Visualization ---
cat("\n============================================\n")
cat("CREATING SUMMARY VISUALIZATION\n")
cat("============================================\n")

# Create a professional summary plot
png("00b_distribution_summary_visual.png", width=1800, height=1200, res=120)
par(mfrow=c(2,2), mar=c(5,5,4,2))

# 1. Skewness Comparison
skew_values <- sapply(distribution_stats, function(x) x$skewness)
skew_colors <- ifelse(skew_values > 1, "red", 
                      ifelse(skew_values > 0.5, "orange",
                             ifelse(skew_values < -0.5, "blue", "green")))

barplot(skew_values, names.arg=gsub("\\+", "+\n", names(skew_values)), 
        col=skew_colors, border="white",
        main="Skewness by Variable", 
        ylab="Skewness Coefficient", las=2, cex.names=0.9,
        ylim=c(min(skew_values)-0.5, max(skew_values)+0.5))
abline(h=0, lwd=2, lty=2, col="gray30")
abline(h=c(-0.5, 0.5), lwd=1, lty=3, col="gray50")
legend("topright", 
       c("Highly skewed (>1)", "Moderately skewed (0.5-1)", "Symmetric (<0.5)"),
       fill=c("red", "orange", "green"), cex=0.8, bg="white")
grid(ny=NULL, nx=NA)

# 2. Excess Kurtosis Comparison
kurt_values <- sapply(distribution_stats, function(x) x$excess_kurtosis)
kurt_colors <- ifelse(kurt_values > 0.5, "purple", 
                      ifelse(kurt_values < -0.5, "lightblue", "gray"))

barplot(kurt_values, names.arg=gsub("\\+", "+\n", names(kurt_values)), 
        col=kurt_colors, border="white",
        main="Excess Kurtosis by Variable", 
        ylab="Excess Kurtosis", las=2, cex.names=0.9)
abline(h=0, lwd=2, lty=2, col="gray30")
abline(h=c(-0.5, 0.5), lwd=1, lty=3, col="gray50")
legend("topright", 
       c("Heavy-tailed (>0.5)", "Normal tails", "Light-tailed (<-0.5)"),
       fill=c("purple", "gray", "lightblue"), cex=0.8, bg="white")
grid(ny=NULL, nx=NA)

# 3. Skewness vs Kurtosis Scatter
plot(skew_values, kurt_values, pch=19, cex=2.5, col=rgb(0.2,0.4,0.8,0.6),
     main="Distribution Characteristics Map",
     xlab="Skewness", ylab="Excess Kurtosis",
     xlim=c(min(skew_values)-0.5, max(skew_values)+0.5),
     ylim=c(min(kurt_values)-1, max(kurt_values)+5))
abline(h=0, v=0, lwd=2, lty=2, col="gray40")
abline(h=c(-0.5, 0.5), v=c(-0.5, 0.5), lwd=1, lty=3, col="gray60")
text(skew_values, kurt_values, names(skew_values), pos=3, cex=0.8, col="black", font=2)
grid()

# Add quadrant labels
text(max(skew_values)*0.8, max(kurt_values)*0.9, "Heavy-tailed\nRight-skewed", 
     col="red", cex=0.9, font=3)
text(0, 0, "Normal-like", col="darkgreen", cex=0.9, font=3)

# 4. Statistical Summary Table as Plot
plot.new()
plot.window(xlim=c(0,1), ylim=c(0,1))
title("Distribution Summary Statistics", font.main=2, cex.main=1.3)

# Header
y_pos <- 0.95
rect(0.02, y_pos-0.04, 0.98, y_pos, col="navy", border=NA)
text(0.15, y_pos-0.02, "Variable", col="white", font=2, cex=0.85)
text(0.35, y_pos-0.02, "Skewness", col="white", font=2, cex=0.85)
text(0.55, y_pos-0.02, "Ex. Kurt", col="white", font=2, cex=0.85)
text(0.75, y_pos-0.02, "Shape", col="white", font=2, cex=0.85)

# Data rows
y_pos <- y_pos - 0.08
for(i in 1:length(variables)) {
  var <- variables[i]
  stats <- distribution_stats[[var]]
  
  # Alternate row colors
  if(i %% 2 == 0) {
    rect(0.02, y_pos-0.04, 0.98, y_pos, col="gray95", border=NA)
  }
  
  # Variable name
  text(0.15, y_pos-0.02, gsub("\\+", "+", var), cex=0.75, font=1, pos=4)
  
  # Skewness with color
  skew_col <- ifelse(abs(stats$skewness) > 1, "red", 
                     ifelse(abs(stats$skewness) > 0.5, "orange", "darkgreen"))
  text(0.35, y_pos-0.02, sprintf("%.2f", stats$skewness), 
       cex=0.75, col=skew_col, font=2)
  
  # Excess kurtosis with color
  kurt_col <- ifelse(stats$excess_kurtosis > 0.5, "purple", 
                     ifelse(stats$excess_kurtosis < -0.5, "blue", "gray40"))
  text(0.55, y_pos-0.02, sprintf("%.2f", stats$excess_kurtosis), 
       cex=0.75, col=kurt_col, font=2)
  
  # Shape description
  if(stats$skewness > 1) shape_text <- "Highly R-skewed"
  else if(stats$skewness > 0.5) shape_text <- "Mod. R-skewed"
  else if(stats$skewness < -0.5) shape_text <- "L-skewed"
  else shape_text <- "Symmetric"
  
  if(stats$excess_kurtosis > 0.5) shape_text <- paste(shape_text, "/ Heavy")
  else if(stats$excess_kurtosis < -0.5) shape_text <- paste(shape_text, "/ Light")
  
  text(0.75, y_pos-0.02, shape_text, cex=0.65, pos=4)
  
  y_pos <- y_pos - 0.06
}

# Add legend at bottom
text(0.5, 0.08, "Color coding: Red/Orange = Skewed | Purple = Heavy-tailed | Blue = Light-tailed | Green = Symmetric",
     cex=0.7, col="gray30")

par(mfrow=c(1,1))
dev.off()
cat("✓ Saved: 00b_distribution_summary_visual.png\n")

# Create a publication-ready table plot
png("00c_distribution_table.png", width=1600, height=1000, res=150)
par(mar=c(2,2,3,2))
plot.new()
plot.window(xlim=c(0,1), ylim=c(0,1))
title("Distribution Characteristics - Summary Table", 
      font.main=2, cex.main=1.5, col.main="navy")

# Create table header
headers <- c("Variable", "Mean", "Median", "Std Dev", "Skewness", "Ex. Kurt", "Interpretation")
x_positions <- c(0.08, 0.22, 0.34, 0.46, 0.58, 0.70, 0.82)
y_start <- 0.92

# Draw header
rect(0.03, y_start-0.04, 0.97, y_start+0.02, col="navy", border="white", lwd=2)
for(i in 1:length(headers)) {
  text(x_positions[i], y_start-0.01, headers[i], 
       col="white", font=2, cex=0.9, adj=0)
}

# Draw data rows
y_pos <- y_start - 0.08
for(i in 1:length(variables)) {
  var <- variables[i]
  stats <- distribution_stats[[var]]
  
  # Alternate row background
  row_col <- ifelse(i %% 2 == 0, "gray97", "white")
  rect(0.03, y_pos-0.04, 0.97, y_pos+0.02, col=row_col, border="gray80", lwd=0.5)
  
  # Variable name
  text(x_positions[1], y_pos-0.01, var, cex=0.75, adj=0, font=1)
  
  # Statistics
  text(x_positions[2], y_pos-0.01, sprintf("%.2f", stats$mean), cex=0.75, adj=0)
  text(x_positions[3], y_pos-0.01, sprintf("%.2f", stats$median), cex=0.75, adj=0)
  text(x_positions[4], y_pos-0.01, sprintf("%.2f", stats$sd), cex=0.75, adj=0)
  
  # Skewness (colored)
  skew_col <- ifelse(abs(stats$skewness) > 1, "red", 
                     ifelse(abs(stats$skewness) > 0.5, "darkorange", "darkgreen"))
  text(x_positions[5], y_pos-0.01, sprintf("%.2f", stats$skewness), 
       cex=0.75, adj=0, col=skew_col, font=2)
  
  # Excess kurtosis (colored)
  kurt_col <- ifelse(stats$excess_kurtosis > 0.5, "purple", 
                     ifelse(stats$excess_kurtosis < -0.5, "blue", "gray30"))
  text(x_positions[6], y_pos-0.01, sprintf("%.2f", stats$excess_kurtosis), 
       cex=0.75, adj=0, col=kurt_col, font=2)
  
  # Interpretation
  if(abs(stats$skewness) < 0.5 && abs(stats$excess_kurtosis) < 0.5) {
    interp <- "Normal-like"
  } else if(stats$skewness > 1 && stats$excess_kurtosis > 1) {
    interp <- "R-skew, Heavy"
  } else if(stats$skewness > 0.5) {
    interp <- "Right-skewed"
  } else if(stats$skewness < -0.5) {
    interp <- "Left-skewed"
  } else if(stats$excess_kurtosis > 0.5) {
    interp <- "Heavy-tailed"
  } else if(stats$excess_kurtosis < -0.5) {
    interp <- "Light-tailed"
  } else {
    interp <- "Near-normal"
  }
  
  text(x_positions[7], y_pos-0.01, interp, cex=0.7, adj=0, font=3)
  
  y_pos <- y_pos - 0.08
}

# Add legend/notes
text(0.5, 0.08, 
     "Interpretation: |Skewness| > 1 = Highly skewed (red); 0.5-1 = Moderately skewed (orange); <0.5 = Symmetric (green)",
     cex=0.7, col="gray20")
text(0.5, 0.04, 
     "Excess Kurtosis > 0.5 = Heavy-tailed (purple); <-0.5 = Light-tailed (blue); otherwise Normal-like",
     cex=0.7, col="gray20")

dev.off()
cat("✓ Saved: 00c_distribution_table.png\n")

cat("\n============================================\n")
cat("HANDLING MISSING VALUES - IMPUTATION\n")
cat("============================================\n")

# Check missing values before imputation
cat("Missing values BEFORE imputation:\n")
print(colSums(is.na(data)))

# Impute missing values with MEDIAN (recommended for skewed data)
data$`bg+1:00`[is.na(data$`bg+1:00`)] <- 8.60
data$bg_mean[is.na(data$bg_mean)] <- 8.84
data$insulin_sum[is.na(data$insulin_sum)] <- 10.93
data$carbs_sum[is.na(data$carbs_sum)] <- 30.00
data$hr_mean[is.na(data$hr_mean)] <- 81.17
data$steps_sum[is.na(data$steps_sum)] <- 600.00
data$cals_sum[is.na(data$cals_sum)] <- 167.34

# Verify no missing values remain
cat("\nMissing values AFTER imputation:\n")
print(colSums(is.na(data)))
cat("\n✓ All missing values have been imputed!\n")

# --- 1.1 Time Series Plots ---
cat("\n============================================\n")
cat("CREATING TIME SERIES PLOTS\n")
cat("============================================\n")

# Plot target variable over time
png("01_time_series_target.png", width=1400, height=600, res=100)
plot(data$`bg+1:00`, type='l', col='blue', 
     main='Blood Glucose Level (bg+1:00) Over Time',
     xlab='Time Index', ylab='Blood Glucose (mmol/L)', lwd=1.5)
grid()
dev.off()
cat("✓ Saved: 01_time_series_target.png\n")

# Plot all predictors over time
png("02_time_series_predictors.png", width=1600, height=1200, res=100)
par(mfrow=c(3,2), mar=c(4,4,3,2))
plot(data$bg_mean, type='l', col='darkgreen', main='Mean Blood Glucose (bg_mean)', 
     xlab='Time Index', ylab='bg_mean (mmol/L)', lwd=1.2)
grid()

plot(data$insulin_sum, type='l', col='red', main='Total Insulin (insulin_sum)', 
     xlab='Time Index', ylab='insulin_sum', lwd=1.2)
grid()

plot(data$carbs_sum, type='l', col='orange', main='Total Carbohydrates (carbs_sum)', 
     xlab='Time Index', ylab='carbs_sum (g)', lwd=1.2)
grid()

plot(data$hr_mean, type='l', col='purple', main='Mean Heart Rate (hr_mean)', 
     xlab='Time Index', ylab='hr_mean (bpm)', lwd=1.2)
grid()

plot(data$steps_sum, type='l', col='brown', main='Total Steps (steps_sum)', 
     xlab='Time Index', ylab='steps_sum', lwd=1.2)
grid()

plot(data$cals_sum, type='l', col='darkblue', main='Total Calories (cals_sum)', 
     xlab='Time Index', ylab='cals_sum', lwd=1.2)
grid()
par(mfrow=c(1,1))
dev.off()
cat("✓ Saved: 02_time_series_predictors.png\n")


cat("\n============================================\n")
cat("CREATING INDIVIDUAL SMALL TIME SERIES PLOTS\n")
cat("============================================\n")

# Common PNG size (small)
w <- 900
h <- 400
r <- 120

# 1. Target variable
png("01_bg_plus_1.png", width = w, height = h, res = r)
plot(data$`bg+1:00`, type = "l",
     main = "Blood Glucose (bg+1:00)",
     xlab = "Time Index", ylab = "mmol/L", lwd = 1)
grid()
dev.off()
cat("✓ Saved: 01_bg_plus_1.png\n")

# 2. Mean Blood Glucose
png("02_bg_mean.png", width = w, height = h, res = r)
plot(data$bg_mean, type = "l",
     main = "Mean Blood Glucose (bg_mean)",
     xlab = "Time Index", ylab = "mmol/L", lwd = 1)
grid()
dev.off()
cat("✓ Saved: 02_bg_mean.png\n")

# 3. Total Insulin
png("03_insulin_sum.png", width = w, height = h, res = r)
plot(data$insulin_sum, type = "l",
     main = "Total Insulin (insulin_sum)",
     xlab = "Time Index", ylab = "Units", lwd = 1)
grid()
dev.off()
cat("✓ Saved: 03_insulin_sum.png\n")

# 4. Total Carbohydrates
png("04_carbs_sum.png", width = w, height = h, res = r)
plot(data$carbs_sum, type = "l",
     main = "Total Carbs (carbs_sum)",
     xlab = "Time Index", ylab = "Grams", lwd = 1)
grid()
dev.off()
cat("✓ Saved: 04_carbs_sum.png\n")

# 5. Mean Heart Rate
png("05_hr_mean.png", width = w, height = h, res = r)
plot(data$hr_mean, type = "l",
     main = "Mean Heart Rate (hr_mean)",
     xlab = "Time Index", ylab = "BPM", lwd = 1)
grid()
dev.off()
cat("✓ Saved: 05_hr_mean.png\n")

# 6. Total Steps
png("06_steps_sum.png", width = w, height = h, res = r)
plot(data$steps_sum, type = "l",
     main = "Total Steps (steps_sum)",
     xlab = "Time Index", ylab = "Steps", lwd = 1)
grid()
dev.off()
cat("✓ Saved: 06_steps_sum.png\n")

# 7. Total Steps
png("07_cals_sum.png", width = w, height = h, res = r)
plot(data$steps_sum, type = "l",
     main = "Total Calories (cals_sum)",
     xlab = "Time Index", ylab = "Calories", lwd = 1)
grid()
dev.off()
cat("✓ Saved: 07_cals_sum.png\n")


# --- 1.2 Distribution Analysis ---
cat("\n============================================\n")
cat("ANALYZING DISTRIBUTIONS\n")
cat("============================================\n")

# Prepare variable names
variables <- c('bg+1:00', 'bg_mean', 'insulin_sum', 'carbs_sum', 
               'hr_mean', 'steps_sum', 'cals_sum')

# Histograms with normal curve overlay
png("03_distributions.png", width=1600, height=1400, res=100)
par(mfrow=c(3,3), mar=c(4,4,3,2))

for(var in variables) {
  x <- data[[var]]
  x_clean <- x[!is.na(x)]
  
  hist(x_clean, probability=TRUE, col='lightblue', border='white',
       main=paste('Distribution of', var),
       xlab=var, breaks=40)
  
  if(length(x_clean) > 0) {
    lines(density(x_clean), col='red', lwd=2.5)
    curve(dnorm(x, mean=mean(x_clean), sd=sd(x_clean)), 
          add=TRUE, col='darkblue', lwd=2, lty=2)
    legend('topright', c('Density', 'Normal'), 
           col=c('red', 'darkblue'), lty=c(1,2), lwd=2, cex=0.8)
  }
}
par(mfrow=c(1,1))
dev.off()
cat("✓ Saved: 03_distributions.png\n")

# Boxplots for outlier detection
png("04_boxplots.png", width=1600, height=800, res=100)
par(mfrow=c(2,4), mar=c(4,4,3,2))
for(var in variables) {
  boxplot(data[[var]], main=var, col='lightgreen', 
          ylab=var, border='darkgreen', lwd=1.5)
  grid()
}
par(mfrow=c(1,1))
dev.off()
cat("✓ Saved: 04_boxplots.png\n")

# Statistical tests for normality
cat("\n============================================\n")
cat("NORMALITY TESTS (Shapiro-Wilk)\n")
cat("============================================\n")
for(var in variables) {
  x <- data[[var]][!is.na(data[[var]])]
  if(length(x) > 5000) {
    x_sample <- sample(x, 5000)
  } else {
    x_sample <- x
  }
  sw_test <- shapiro.test(x_sample)
  cat(sprintf("%-15s: W = %.4f, p-value = %.4e %s\n", 
              var, sw_test$statistic, sw_test$p.value,
              ifelse(sw_test$p.value > 0.05, "(Normal)", "(Not Normal)")))
}



cat("\n============================================\n")
cat("CREATING INDIVIDUAL DISTRIBUTION PLOTS\n")
cat("============================================\n")

for (var in variables) {
  
  x <- data[[var]]
  x_clean <- x[!is.na(x)]
  
  png(paste0("dist_", var, ".png"), width = 900, height = 600, res = 120)
  
  hist(x_clean, probability = TRUE,
       col = "lightblue", border = "white",
       main = paste("Distribution of", var),
       xlab = var, breaks = 40)
  
  if (length(x_clean) > 1) {
    lines(density(x_clean), col = "red", lwd = 2)
    curve(dnorm(x,
                mean = mean(x_clean),
                sd = sd(x_clean)),
          add = TRUE, col = "darkblue", lwd = 2, lty = 2)
    
    legend("topright",
           legend = c("Density", "Normal"),
           col = c("red", "darkblue"),
           lty = c(1, 2), lwd = 2, cex = 0.8)
  }
  
  grid()
  dev.off()
  
  cat("✓ Saved:", paste0("dist_", var, ".png\n"))
  

}



var <- "bg+1:00"

# Extract and force numeric
x <- as.numeric(data[[var]])
x_clean <- x[!is.na(x)]

png("dist_bg_plus_1_00.png", width = 900, height = 600, res = 120)

hist(x_clean, probability = TRUE,
     col = "lightblue", border = "white",
     main = "Distribution of Blood Glucose (bg+1:00)",
     xlab = "bg+1:00", breaks = 40)

if (length(x_clean) > 1) {
  lines(density(x_clean), col = "red", lwd = 2)
  curve(dnorm(x,
              mean = mean(x_clean),
              sd = sd(x_clean)),
        add = TRUE, col = "darkblue", lwd = 2, lty = 2)
  
  legend("topright",
         legend = c("Density", "Normal"),
         col = c("red", "darkblue"),
         lty = c(1, 2), lwd = 2, cex = 0.8)
}

grid()
dev.off()

cat("✓ Saved: dist_bg_plus_1_00.png\n")



# --- 1.3 Correlation Analysis ---
cat("\n============================================\n")
cat("CORRELATION ANALYSIS\n")
cat("============================================\n")

# Prepare data for correlation
cor_data <- data[, c('bg+1:00', 'bg_mean', 'insulin_sum', 'carbs_sum', 
                     'hr_mean', 'steps_sum', 'cals_sum')]
cor_matrix <- cor(cor_data, use="complete.obs")

cat("\nCorrelation Matrix:\n")
print(round(cor_matrix, 3))

# Correlation with target variable
cat("\nCorrelation with Target (bg+1:00):\n")
target_cor <- cor_matrix['bg+1:00', ]
target_cor_sorted <- sort(abs(target_cor[-1]), decreasing=TRUE)
for(i in 1:length(target_cor_sorted)) {
  var_name <- names(target_cor_sorted)[i]
  cat(sprintf("  %-15s: %7.4f\n", var_name, target_cor[var_name]))
}

# Correlation plot
png("05_correlation_matrix.png", width=1000, height=1000, res=120)
corrplot(cor_matrix, method='color', type='upper', 
         addCoef.col='black', number.cex=0.8,
         tl.col='black', tl.srt=45, tl.cex=1,
         title='Correlation Matrix\n', mar=c(0,0,2,0),
         col=colorRampPalette(c("blue", "white", "red"))(200))
dev.off()
cat("\n✓ Saved: 05_correlation_matrix.png\n")

# Scatter plots against target variable
png("06_scatter_plots.png", width=1600, height=1200, res=100)
par(mfrow=c(2,3), mar=c(4,4,3,2))
predictors <- c('bg_mean', 'insulin_sum', 'carbs_sum', 'hr_mean', 
                'steps_sum', 'cals_sum')
for(pred in predictors) {
  plot(data[[pred]], data$`bg+1:00`, 
       xlab=pred, ylab='bg+1:00 (Target)',
       main=paste('bg+1:00 vs', pred),
       pch=20, col=rgb(0,0,1,0.2), cex=0.8)
  abline(lm(data$`bg+1:00` ~ data[[pred]]), col='red', lwd=2.5)
  grid()
  
  # Add correlation value
  cor_val <- cor(data[[pred]], data$`bg+1:00`, use="complete.obs")
  text(x=quantile(data[[pred]], 0.95, na.rm=TRUE), 
       y=quantile(data$`bg+1:00`, 0.95, na.rm=TRUE),
       labels=paste("r =", round(cor_val, 3)), col='red', cex=1.2)
}
par(mfrow=c(1,1))
dev.off()
cat("✓ Saved: 06_scatter_plots.png\n")

# Pairwise scatter plot
png("07_pairwise_scatter.png", width=1600, height=1600, res=100)
pairs(cor_data, pch=20, col=rgb(0,0,1,0.15), 
      main='Pairwise Scatter Plots', cex=0.6)
dev.off()
cat("✓ Saved: 07_pairwise_scatter.png\n")


# List of x-variables and filenames
plots <- list(
  list(x = "bg_mean",    file = "bg_vs_bg_mean.png",    xlab = "bg_mean"),
  list(x = "insulin_sum",file = "bg_vs_insulin_sum.png",xlab = "insulin_sum"),
  list(x = "carbs_sum",  file = "bg_vs_carbs_sum.png",  xlab = "carbs_sum"),
  list(x = "hr_mean",    file = "bg_vs_hr_mean.png",    xlab = "hr_mean"),
  list(x = "steps_sum",  file = "bg_vs_steps_sum.png", xlab = "steps_sum"),
  list(x = "cals_sum",   file = "bg_vs_cals_sum.png",  xlab = "cals_sum")
)

# Loop through and create separate images
for (p in plots) {
  
  png(p$file, width = 800, height = 800, res = 120)
  
  x <- cor_data[[p$x]]
  y <- cor_data[["bg+1:00"]]   # change if your target variable name differs
  
  plot(
    x, y,
    pch = 20,
    col = rgb(0, 0, 1, 0.15),
    xlab = p$xlab,
    ylab = "bg + 1:00 (Target)",
    main = paste("bg + 1:00 vs", p$xlab)
  )
  
  # Regression line
  abline(lm(y ~ x), col = "red", lwd = 2)
  
  dev.off()
  cat("✓ Saved:", p$file, "\n")
}


# ============================================================================
# TASK 2: NONLINEAR REGRESSION MODELING
# ============================================================================

cat("\n============================================\n")
cat("TASK 2: REGRESSION MODELING\n")
cat("============================================\n")

# Prepare predictor matrix and target vector
X <- as.matrix(data[, c('bg_mean', 'insulin_sum', 'carbs_sum', 
                        'hr_mean', 'steps_sum', 'cals_sum')])
y <- data$`bg+1:00`

# Remove any rows with missing values
complete_idx <- complete.cases(cbind(X, y))
X <- X[complete_idx, ]
y <- y[complete_idx]
n <- length(y)

cat("Sample size after removing missing values:", n, "\n")
cat("Number of predictors:", ncol(X), "\n")


cat("\n============================================\n")
cat("TASK 2.1: PARAMETER ESTIMATION (LEAST SQUARES)\n")
cat("============================================\n")

# Convert data to data frame
df <- data.frame(
  y  = y,
  x1 = X[,1],
  x2 = X[,2],
  x3 = X[,3],
  x4 = X[,4],
  x5 = X[,5],
  x6 = X[,6]
)

# ---------------- Model 1 ----------------
cat("\nModel 1: y = β₁·x₁³ + β₂·x₂² + β₃·x₃² + β₄·x₄ + β₅·x₅ + β₆·x₆ + β₀\n")
model1 <- lm(y ~ I(x1^3) + I(x2^2) + I(x3^2) + x4 + x5 + x6, data = df)
print(coef(model1))

# ---------------- Model 2 ----------------
cat("\nModel 2: y = β₁·x₁² + β₂·x₂² + β₃·x₃³ + β₄·x₄ + β₅·x₅ + β₆·x₆ + β₀\n")
model2 <- lm(y ~ I(x1^2) + I(x2^2) + I(x3^3) + x4 + x5 + x6, data = df)
print(coef(model2))

# ---------------- Model 3 ----------------
cat("\nModel 3: y = β₁·x₁ + β₂·x₂ + β₃·x₃ + β₄·x₄² + β₅·x₅ + β₆·x₆² + β₀\n")
model3 <- lm(y ~ x1 + x2 + x3 + I(x4^2) + x5 + I(x6^2), data = df)
print(coef(model3))

# ---------------- Model 4 ----------------
cat("\nModel 4: y = β₁·x₁² + β₂·x₂² + β₃·x₃² + β₄·x₄² + β₅·x₅² + β₆·x₆² + β₀\n")
model4 <- lm(y ~ I(x1^2) + I(x2^2) + I(x3^2) +
               I(x4^2) + I(x5^2) + I(x6^2), data = df)
print(coef(model4))

# ---------------- Model 5 ----------------
cat("\nModel 5: Interaction model\n")
model5 <- lm(y ~ x1 + x2 + x3 + x4 + x5 + x6 +
               I(x1*x2) + I(x3*x4) + I(x2*x6), data = df)
print(coef(model5))


# --- Task 2.2: Compute RSS ---
cat("\n============================================\n")
cat("TASK 2.2: RESIDUAL SUM OF SQUARES (RSS)\n")
cat("============================================\n")

# Predicted values
y_pred1 <- predict(model1)
y_pred2 <- predict(model2)
y_pred3 <- predict(model3)
y_pred4 <- predict(model4)
y_pred5 <- predict(model5)

# Residual Sum of Squares
RSS1 <- sum((y - y_pred1)^2)
RSS2 <- sum((y - y_pred2)^2)
RSS3 <- sum((y - y_pred3)^2)
RSS4 <- sum((y - y_pred4)^2)
RSS5 <- sum((y - y_pred5)^2)

cat(sprintf("RSS Model 1: %.4f\n", RSS1))
cat(sprintf("RSS Model 2: %.4f\n", RSS2))
cat(sprintf("RSS Model 3: %.4f\n", RSS3))
cat(sprintf("RSS Model 4: %.4f\n", RSS4))
cat(sprintf("RSS Model 5: %.4f\n", RSS5))

# --- Task 2.3: Compute Log-Likelihood ---
cat("\n============================================\n")
cat("TASK 2.3: LOG-LIKELIHOOD\n")
cat("============================================\n")

loglik1 <- as.numeric(logLik(model1))
loglik2 <- as.numeric(logLik(model2))
loglik3 <- as.numeric(logLik(model3))
loglik4 <- as.numeric(logLik(model4))
loglik5 <- as.numeric(logLik(model5))

cat(sprintf("Log-Likelihood Model 1: %.4f\n", loglik1))
cat(sprintf("Log-Likelihood Model 2: %.4f\n", loglik2))
cat(sprintf("Log-Likelihood Model 3: %.4f\n", loglik3))
cat(sprintf("Log-Likelihood Model 4: %.4f\n", loglik4))
cat(sprintf("Log-Likelihood Model 5: %.4f\n", loglik5))


# --- Task 2.4: Compute AIC and BIC ---
cat("\n============================================\n")
cat("TASK 2.4: AIC AND BIC\n")
cat("============================================\n")

k1 <- length(coef(model1))
k2 <- length(coef(model2))
k3 <- length(coef(model3))
k4 <- length(coef(model4))
k5 <- length(coef(model5))

AIC1 <- AIC(model1); BIC1 <- BIC(model1)
AIC2 <- AIC(model2); BIC2 <- BIC(model2)
AIC3 <- AIC(model3); BIC3 <- BIC(model3)
AIC4 <- AIC(model4); BIC4 <- BIC(model4)
AIC5 <- AIC(model5); BIC5 <- BIC(model5)

cat(sprintf("AIC Model 1: %.4f\n", AIC1))
cat(sprintf("AIC Model 2: %.4f\n", AIC2))
cat(sprintf("AIC Model 3: %.4f\n", AIC3))
cat(sprintf("AIC Model 4: %.4f\n", AIC4))
cat(sprintf("AIC Model 5: %.4f\n", AIC5))

cat(sprintf("\nBIC Model 1: %.4f\n", BIC1))
cat(sprintf("BIC Model 2: %.4f\n", BIC2))
cat(sprintf("BIC Model 3: %.4f\n", BIC3))
cat(sprintf("BIC Model 4: %.4f\n", BIC4))
cat(sprintf("BIC Model 5: %.4f\n", BIC5))



# --- Task 2.5: Check Residual Distributions ---
cat("\n============================================\n")
cat("TASK 2.5: RESIDUAL DISTRIBUTION ANALYSIS\n")
cat("============================================\n")

residuals1 <- resid(model1)
residuals2 <- resid(model2)
residuals3 <- resid(model3)
residuals4 <- resid(model4)
residuals5 <- resid(model5)

# Q-Q plots and histograms
png("08_residual_analysis.png", width=1800, height=2000, res=100)
par(mfrow=c(5,3), mar=c(4,4,3,2))

for(i in 1:5) {
  residuals <- get(paste0("residuals", i))
  y_pred <- get(paste0("y_pred", i))
  
  # Histogram
  hist(residuals, probability=TRUE, col='lightblue', border='white',
       main=paste('Model', i, '- Residuals Histogram'),
       xlab='Residuals', breaks=50)
  lines(density(residuals), col='red', lwd=2.5)
  curve(dnorm(x, mean=mean(residuals), sd=sd(residuals)), 
        add=TRUE, col='darkblue', lwd=2, lty=2)
  legend('topright', c('Density', 'Normal'), 
         col=c('red', 'darkblue'), lty=c(1,2), lwd=2, cex=0.7)
  
  # Q-Q plot
  qqnorm(residuals, main=paste('Model', i, '- Q-Q Plot'), 
         pch=20, cex=0.5, col=rgb(0,0,1,0.3))
  qqline(residuals, col='red', lwd=2.5)
  
  # Residual vs Fitted plot
  plot(y_pred, residuals, pch=20, col=rgb(0,0,1,0.2), cex=0.6,
       main=paste('Model', i, '- Residuals vs Fitted'),
       xlab='Fitted Values', ylab='Residuals')
  abline(h=0, col='red', lwd=2.5, lty=2)
  grid()
}
par(mfrow=c(1,1))
dev.off()
cat("✓ Saved: 08_residual_analysis.png\n")

# Shapiro-Wilk normality test
cat("\n============================================\n")
cat("SHAPIRO-WILK NORMALITY TESTS\n")
cat("============================================\n")
for(i in 1:5) {
  residuals <- get(paste0("residuals", i))
  test_sample <- sample(residuals, min(5000, length(residuals)))
  sw_test <- shapiro.test(test_sample)
  cat(sprintf("Model %d: W = %.4f, p-value = %.4e %s\n", 
              i, sw_test$statistic, sw_test$p.value,
              ifelse(sw_test$p.value > 0.05, "(Normal)", "(Not Normal)")))
}


# --- Task 2.6: Select Best Model ---
cat("\n============================================\n")
cat("TASK 2.6: MODEL SELECTION\n")
cat("============================================\n")

# Collect evaluation metrics
RSS_values <- c(RSS1, RSS2, RSS3, RSS4, RSS5)
AIC_values <- c(AIC1, AIC2, AIC3, AIC4, AIC5)
BIC_values <- c(BIC1, BIC2, BIC3, BIC4, BIC5)

# Identify best models
best_rss_idx <- which.min(RSS_values)
best_aic_idx <- which.min(AIC_values)
best_bic_idx <- which.min(BIC_values)

# Print comparison results
cat("Based on RSS (lower is better): Model", best_rss_idx, "\n")
cat("Based on AIC (lower is better): Model", best_aic_idx, "\n")
cat("Based on BIC (lower is better): Model", best_bic_idx, "\n")

# Final recommendation
cat("\nFinal Recommendation:\n")
cat("Choose Model", best_aic_idx, "\n")
cat("Reason: Model", best_aic_idx,
    "achieves the lowest AIC, indicating the best trade-off between goodness-of-fit and model complexity.\n")
cat("AIC is preferred here due to the nonlinear polynomial nature of the candidate models and the focus on predictive accuracy.\n")


# --- Task 2.7: Train-Test Split ---
cat("\n============================================\n")
cat("TASK 2.7: TRAIN-TEST SPLIT ANALYSIS\n")
cat("============================================\n")

set.seed(42)
n <- length(y)

# 70–30 split
train_idx <- sample(1:n, floor(0.7 * n))
test_idx  <- setdiff(1:n, train_idx)

df_train <- df[train_idx, ]
df_test  <- df[test_idx, ]

cat("Training samples:", nrow(df_train), "\n")
cat("Testing samples:", nrow(df_test), "\n")

# Use best model selected in Task 2.6
best_model <- best_aic_idx
cat("\nUsing Model", best_model, "for train-test analysis\n")

# -------- Train model on training set --------
if (best_model == 1) {
  train_model <- lm(y ~ I(x1^3) + I(x2^2) + I(x3^2) + x4 + x5 + x6, data=df_train)
} else if (best_model == 2) {
  train_model <- lm(y ~ I(x1^2) + I(x2^2) + I(x3^3) + x4 + x5 + x6, data=df_train)
} else if (best_model == 3) {
  train_model <- lm(y ~ x1 + x2 + x3 + I(x4^2) + x5 + I(x6^2), data=df_train)
} else if (best_model == 4) {
  train_model <- lm(y ~ I(x1^2) + I(x2^2) + I(x3^2) +
                      I(x4^2) + I(x5^2) + I(x6^2), data=df_train)
} else {
  train_model <- lm(y ~ x1 + x2 + x3 + x4 + x5 + x6 +
                      I(x1*x2) + I(x3*x4) + I(x2*x6), data=df_train)
}

cat("\nTrained Parameters:\n")
print(coef(train_model))

# -------- Predict on test set with 95% PI --------
pred <- predict(train_model, newdata=df_test, interval="prediction", level=0.95)

y_test      <- df_test$y
y_test_pred <- pred[, "fit"]
CI_lower    <- pred[, "lwr"]
CI_upper    <- pred[, "upr"]

# -------- Test performance metrics --------
test_RSS  <- sum((y_test - y_test_pred)^2)
test_RMSE <- sqrt(mean((y_test - y_test_pred)^2))
test_MAE  <- mean(abs(y_test - y_test_pred))
test_R2   <- 1 - test_RSS / sum((y_test - mean(y_test))^2)
test_MAPE <- mean(abs((y_test - y_test_pred) / y_test)) * 100

cat("\n============================================\n")
cat("TEST SET PERFORMANCE METRICS\n")
cat("============================================\n")
cat(sprintf("RSS:        %.4f\n", test_RSS))
cat(sprintf("RMSE:       %.4f\n", test_RMSE))
cat(sprintf("MAE:        %.4f\n", test_MAE))
cat(sprintf("R-squared:  %.4f\n", test_R2))
cat(sprintf("MAPE:       %.2f%%\n", test_MAPE))

# -------- Plot predictions with 95% CI --------
png("09_test_predictions.png", width=1600, height=1200, res=100)
par(mfrow=c(2,2), mar=c(4,4,3,2))

# Plot 1: Predicted vs Actual
plot(y_test, y_test_pred, pch=20, col=rgb(0,0,1,0.4),
     main=paste("Model", best_model, "- Predicted vs Actual (Test Set)"),
     xlab="Actual bg+1:00", ylab="Predicted bg+1:00")
abline(0,1,col="red",lwd=2)
grid()

# Plot 2: Residuals vs Fitted
test_residuals <- y_test - y_test_pred
plot(y_test_pred, test_residuals, pch=20, col=rgb(1,0,0,0.4),
     main="Residuals vs Fitted",
     xlab="Fitted Values", ylab="Residuals")
abline(h=0,col="blue",lwd=2,lty=2)
grid()

# Plot 3: Predictions with 95% CI (sorted)
ord <- order(y_test_pred)
plot(y_test_pred[ord], pch=20, col="red",
     ylim=range(CI_lower, CI_upper),
     main="Predictions with 95% Confidence Intervals",
     xlab="Test Sample (sorted)", ylab="bg+1:00")
arrows(1:length(ord), CI_lower[ord],
       1:length(ord), CI_upper[ord],
       angle=90, code=3, length=0.02, col=rgb(0,0,1,0.3))
points(y_test[ord], pch=20, col="black")
legend("topleft", c("Predicted", "Actual", "95% CI"),
       col=c("red","black","blue"), pch=c(20,20,NA), lty=c(NA,NA,1))

# Plot 4: Error distribution
hist(test_residuals, probability=TRUE, col="lightgray", border="white",
     main="Test Residual Distribution", xlab="Residuals")
lines(density(test_residuals), col="red", lwd=2)
curve(dnorm(x, mean(test_residuals), sd(test_residuals)),
      add=TRUE, col="blue", lwd=2, lty=2)

par(mfrow=c(1,1))
dev.off()

cat("✓ Saved: 09_test_predictions.png\n")


# ============================================================================
# TASK 3: APPROXIMATE BAYESIAN COMPUTATION (ABC)
# ============================================================================

library(MASS)

cat("\n============================================\n")
cat("TASK 3: APPROXIMATE BAYESIAN COMPUTATION (ABC)\n")
cat("============================================\n")

# ---------------------------------------------------------------------------
# 1. Select two parameters with largest absolute LS estimates
# ---------------------------------------------------------------------------

beta_best <- coef(train_model)  # LS estimates from selected model
param_abs <- abs(beta_best)

top_two_idx <- order(param_abs, decreasing = TRUE)[1:2]

theta1_est <- beta_best[top_two_idx[1]]
theta2_est <- beta_best[top_two_idx[2]]

cat("\nSelected parameters:\n")
cat(sprintf("β%d = %.6f\n", top_two_idx[1] - 1, theta1_est))
cat(sprintf("β%d = %.6f\n", top_two_idx[2] - 1, theta2_est))

# ---------------------------------------------------------------------------
# 2. Define uniform priors (±50% around LS estimates)
# ---------------------------------------------------------------------------

prior_width <- 0.5

theta1_prior <- c(theta1_est * (1 - prior_width),
                  theta1_est * (1 + prior_width))

theta2_prior <- c(theta2_est * (1 - prior_width),
                  theta2_est * (1 + prior_width))

cat("\nPrior distributions:\n")
cat(sprintf("θ1 ~ U[%.6f, %.6f]\n", theta1_prior[1], theta1_prior[2]))
cat(sprintf("θ2 ~ U[%.6f, %.6f]\n", theta2_prior[1], theta2_prior[2]))

# ---------------------------------------------------------------------------
# 3. ABC Rejection Sampling
# ---------------------------------------------------------------------------

n_samples <- 50000
accept_frac <- 0.05   # accept best 5%

# Design matrix for training data
X_train <- model.matrix(train_model)
y_train <- df_train$y

distances <- numeric(n_samples)
theta_samples <- matrix(NA, n_samples, 2)

cat("\nRunning ABC rejection sampling...\n")

for (i in 1:n_samples) {
  
  # Sample from priors
  theta1 <- runif(1, theta1_prior[1], theta1_prior[2])
  theta2 <- runif(1, theta2_prior[1], theta2_prior[2])
  
  beta_prop <- beta_best
  beta_prop[top_two_idx[1]] <- theta1
  beta_prop[top_two_idx[2]] <- theta2
  
  # Simulate model output
  y_sim <- X_train %*% beta_prop
  
  # Distance metric (RMSE)
  distances[i] <- sqrt(mean((y_train - y_sim)^2))
  
  theta_samples[i, ] <- c(theta1, theta2)
}

# Rejection step
epsilon <- quantile(distances, accept_frac)
accepted <- distances <= epsilon
posterior_samples <- theta_samples[accepted, ]

cat("\nABC Results:\n")
cat("Total samples:", n_samples, "\n")
cat("Accepted samples:", nrow(posterior_samples), "\n")
cat("Acceptance rate:", round(mean(accepted) * 100, 2), "%\n")

# ---------------------------------------------------------------------------
# 4. Posterior summaries
# ---------------------------------------------------------------------------

cat("\nPosterior summaries:\n")

summary_param <- function(samples, est) {
  c(
    Mean = mean(samples),
    Median = median(samples),
    SD = sd(samples),
    CI_Lower = quantile(samples, 0.025),
    CI_Upper = quantile(samples, 0.975),
    LS_Estimate = est
  )
}

print(summary_param(posterior_samples[,1], theta1_est))
print(summary_param(posterior_samples[,2], theta2_est))

# ---------------------------------------------------------------------------
# 5. Plot joint and marginal posteriors
# ---------------------------------------------------------------------------

png("10_abc_posterior.png", width = 1600, height = 1400, res = 100)
par(mfrow = c(2,2), mar = c(4,4,3,2))

# Marginal posterior θ1
hist(posterior_samples[,1], prob = TRUE, col = "lightblue",
     main = paste("Posterior of β", top_two_idx[1]-1),
     xlab = paste("β", top_two_idx[1]-1))
lines(density(posterior_samples[,1]), col = "red", lwd = 2)
abline(v = theta1_est, col = "darkgreen", lwd = 2, lty = 2)

# Marginal posterior θ2
hist(posterior_samples[,2], prob = TRUE, col = "lightcoral",
     main = paste("Posterior of β", top_two_idx[2]-1),
     xlab = paste("β", top_two_idx[2]-1))
lines(density(posterior_samples[,2]), col = "red", lwd = 2)
abline(v = theta2_est, col = "darkgreen", lwd = 2, lty = 2)

# Joint posterior (scatter)
plot(posterior_samples[,1], posterior_samples[,2],
     pch = 20, col = rgb(0,0,1,0.3),
     xlab = paste("β", top_two_idx[1]-1),
     ylab = paste("β", top_two_idx[2]-1),
     main = "Joint Posterior Distribution")
points(theta1_est, theta2_est, col = "red", pch = 4, lwd = 3)

# Joint posterior (contour)
kde <- kde2d(posterior_samples[,1], posterior_samples[,2])
contour(kde,
        xlab = paste("β", top_two_idx[1]-1),
        ylab = paste("β", top_two_idx[2]-1),
        main = "Joint Posterior Contours")
points(theta1_est, theta2_est, col = "red", pch = 4, lwd = 3)

par(mfrow = c(1,1))
dev.off()

cat("\n✓ Saved: 10_abc_posterior.png\n")