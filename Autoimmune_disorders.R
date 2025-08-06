library(dplyr)
library(ggplot2)
library(car)
library(AID)
library(biotools)
library(ICSNP)
library(MASS)
library(stats)
library(psych)
library(corrplot)
library(Hotelling)
library(MVN)
library(heplots)
library(GGally)
library(cluster)
library(factoextra)
library(caret)

data <- read.csv('Autoimmune_Disorder_10k_with_All_Disorders.csv',header=T)

head(data)
summary(data)
str(data)

column_types <- sapply(data, class)


type_count <- table(column_types)
print(type_count)
numeric_vars <- c("Age","Sickness_Duration_Months","RBC_Count", "Hemoglobin", "Hematocrit", "MCV", "MCH", "MCHC", "RDW", 
                  "Reticulocyte_Count","WBC_Count", "Neutrophils", "Lymphocytes", "Monocytes", "Eosinophils", "Basophils", 
                  "PLT_Count", "MPV","Esbach","MBL_Level","ESR","C3","C4","CRP")
categorical_vars <- setdiff(names(data), numeric_vars)
data[categorical_vars] <- lapply(data[categorical_vars], as.factor)
class(data)

data[numeric_vars] <- lapply(data[numeric_vars], as.numeric)
length(numeric_vars)
str(data)

#Is there a significant difference in the mean vector of hemoglobin levels 
mean(data$Hemoglobin)
mean(data$Age)
muH0 <- c(15.5, 50)
normal_group <- subset(data, Diagnosis == "Normal")
other_group <- subset(data, Diagnosis != "Normal")

mean_vector_normal <- colMeans(normal_group[, c('Hemoglobin', 'Age')], na.rm = TRUE)
print("Mean Vector for 'Normal' Group:")
print(mean_vector_normal)


# Compute the mean vectors for 'other' diagnoses
mean_vector_others <- colMeans(other_group[, c('Hemoglobin', 'Age')], na.rm = TRUE)
print("Mean Vector for 'Other Diagnoses' Group:")
print(mean_vector_others)



# Apply Hotelling's T² test for the 'normal' group
t2_normal <- HotellingsT2(cbind(normal_group$Hemoglobin, normal_group$Age), mu = muH0)
print("Hotelling's T² Test for 'Normal' Group:")
print(t2_normal)

# Apply Hotelling's T² test for the 'other' group
t2_other <- HotellingsT2(cbind(other_group$Hemoglobin, other_group$Age), mu = muH0)
print("Hotelling's T² Test for 'Other Diagnoses' Group:")
print(t2_other)

# Scale numeric variables
data[numeric_vars] <- scale(data[numeric_vars])
str(data)
column_types <- sapply(data, class)
type_count <- table(column_types)
print(type_count)
#55 factor / 24 numeric


#Identify Outliers

# Function to calculate the number of outliers in each row
var <- numeric_vars[1]
print(var)
iqr <- IQR(data[[var]], na.rm = TRUE)
lower_bound <- quantile(data[[var]], 0.25, na.rm = TRUE) - 1.5 * iqr
upper_bound <- quantile(data[[var]], 0.75, na.rm = TRUE) + 1.5 * iqr
print(c(lower_bound, upper_bound))

find_outliers <- function(x) {
  iqr <- IQR(x, na.rm = TRUE)
  lower_bound <- max(quantile(x, 0.25, na.rm = TRUE) - 1.5 * iqr, min(x, na.rm = TRUE))
  upper_bound <- min(quantile(x, 0.75, na.rm = TRUE) + 1.5 * iqr, max(x, na.rm = TRUE))
  sum(x < lower_bound | x > upper_bound, na.rm = TRUE)
}
data$outlier_count <- apply(data[, numeric_vars], 1, find_outliers)
rows_with_outliers <- sum(data$outlier_count > 0)
print(paste("Number of rows with outliers:", rows_with_outliers))
# Remove rows with any outliers
data <- data[data$outlier_count == 0, ]

# Print the number of rows remaining after removing outliers
print(paste("Number of rows after removing outliers:", nrow(data)))

# Optionally, remove the 'outlier_count' column from the cleaned dataset
data$outlier_count <- NULL

# Apply the function across numeric variables for each row

# Total number of outliers by row
print(head(data$outlier_count))
# Count rows with at least one outlier
rows_with_outliers <- sum(data$outlier_count > 0)
print(paste("Number of rows with outliers:", rows_with_outliers))
dim(data)




#Exploratory Data Analysis (EDA)
# Summary statistics
summary(data)

# Correlation matrix for numeric variables
cor_matrix <- cor(data[, numeric_vars], use = "complete.obs")
print(cor_matrix)

#Visulation of Correlation Matrix
color_palette <- colorRampPalette(c("#6D9EC1", "white", "#E46726"))(200)

# Plot the correlation matrix
corrplot(cor_matrix, 
         method = "color",          # Color-based plot
         type = "lower",            # Show lower triangle of the matrix
         order = "hclust",          # Hierarchical clustering order
         addCoef.col = "black",     # Add correlation coefficients in black text
         tl.col = "darkblue",       # Text label color
         tl.cex = 0.5,              # Text label size
         number.cex = 0.7,          # Correlation coefficient size
         col = color_palette,       # Custom color palette
         diag = FALSE,              # Hide the diagonal
         title = "Correlation Matrix",  # Title
         mar = c(0, 0, 1, 0))       # Margins for title adjustment

# Pair plots for key numeric variables
pairs(data[, c("Age", "RBC_Count", "Hemoglobin", "WBC_Count")], 
      main = "Relationships Among Numeric Variables")

# Visualizations for categorical variables
ggplot(as.data.frame(table(data$Diagnosis)), aes(x = Var1, y = Freq)) +
  geom_bar(stat = "identity", fill = 'skyblue') +
  geom_text(aes(label = Freq), vjust = -0.5, color = 'black') +
  labs(title = 'Diagnosis Frequency', x = 'Diagnosis', y = 'Count')

# Normality Check
# Shapiro-Wilk test for normality of numeric variables (sample size adjusted)
normality_results <- lapply(data[numeric_vars], function(column) {
  if (length(column) > 5000) {
    sampled_data <- sample(column, 5000, replace = FALSE)
    shapiro.test(sampled_data)
  } else {
    shapiro.test(column)
  }
})
normality_summary <- sapply(normality_results, function(x) c(Statistic = x$statistic, P_Value = x$p.value))
print(normality_summary)

# Alternative: Kolmogorov-Smirnov test for large datasets
ks_results <- lapply(data[numeric_vars], function(column) {
  ks.test(column, "pnorm", mean = mean(column, na.rm = TRUE), sd = sd(column, na.rm = TRUE))
})
ks_summary <- sapply(ks_results, function(x) c(Statistic = x$statistic, P_Value = x$p.value))
print(ks_summary)

# Visual check with histograms and Q-Q plots
par(mfrow = c(2, 2))
for (var in numeric_vars) { 
  hist(data[[var]], main = paste("Histogram of", var), xlab = var, col = 'lightblue')
  qqnorm(data[[var]], main = paste("Q-Q Plot of", var))
  qqline(data[[var]])
}
par(mfrow = c(1, 1))


#Transformations for Normality
# Apply transformations to improve normality
transformed_data <- data
for (var in numeric_vars) {
  transformed_data[[paste0(var, "_log")]] <- log(data[[var]] + 1)
  transformed_data[[paste0(var, "_sqrt")]] <- sqrt(data[[var]] + 0.01)
}

# Re-check normality after transformations
log_normality_results <- lapply(numeric_vars, function(var) {
  if (nrow(data) > 5000) {
    shapiro.test(sample(transformed_data[[paste0(var, "_log")]], 5000))
  } else {
    shapiro.test(transformed_data[[paste0(var, "_log")]])
  }
})
log_normality_summary <- sapply(log_normality_results, function(x) c(Statistic = x$statistic, P_Value = x$p.value))

sqrt_normality_results <- lapply(numeric_vars, function(var) {
  if (nrow(data) > 5000) {
    shapiro.test(sample(transformed_data[[paste0(var, "_sqrt")]], 5000))
  } else {
    shapiro.test(transformed_data[[paste0(var, "_sqrt")]])
  }
})
sqrt_normality_summary <- sapply(sqrt_normality_results, function(x) c(Statistic = x$statistic, P_Value = x$p.value))

print("Log Transformation Normality Results:")
print(log_normality_summary)
print("Square Root Transformation Normality Results:")
print(sqrt_normality_summary)




summary(data)

# Inferences about a mean vector
#Mean vectors of each numeric variable
group_var <- 'Diagnosis'
numeric_vars <- c("Age","Sickness_Duration_Months","RBC_Count", "Hemoglobin", "Hematocrit", "MCV", "MCH", "MCHC", "RDW", 
                  "Reticulocyte_Count","WBC_Count", "Neutrophils", "Lymphocytes", "Monocytes", "Eosinophils", "Basophils", 
                  "PLT_Count", "MPV","Esbach","MBL_Level","ESR","C3","C4","CRP")
mean_vector_matrix <- aggregate(data[, numeric_vars], by = list(Group = data[[group_var]]), FUN = mean)
print(mean_vector_matrix)



# Step 9: Comparisons of several multivariate means
#MANOVA
group_var<-'Diagnosis'
numeric_vars <- c("Age","Sickness_Duration_Months","RBC_Count", "Hemoglobin", "Hematocrit", "MCV", "MCH", "MCHC", "RDW", 
                  "Reticulocyte_Count","WBC_Count", "Neutrophils", "Lymphocytes", "Monocytes", "Eosinophils", "Basophils", 
                  "PLT_Count", "MPV","Esbach","MBL_Level","ESR","C3","C4","CRP")

manova_data <- data[(data[[group_var]]), c(numeric_vars, group_var)]
manova_data<-na.omit(manova_data)




#Apply manova
fit <- manova(as.matrix(manova_data[, numeric_vars]) ~ Diagnosis, data = manova_data)
summary(fit, test = "Pillai")



#Principal Component Analysis (PCA)
pca_data <- scale(data[, numeric_vars])
pca_result <- prcomp(pca_data, scale. = TRUE)
summary(pca_result)

# corr
res <- cor(pca_data, method="pearson")
corrplot::corrplot(res, method= "color", order = "hclust")
#scale numaric varibale
######
# Assuming 'data' is your original dataset
# Scale the original dataset
data_scaled <- scale(pca_data)

# Perform PCA on the scaled dataset
pca_result <- prcomp(data_scaled)

# Now, if you want to scale the PCA results (e.g., the scores), use:
pca_result_scale <- scale(pca_result$x)

# Check the scaled PCA scores
head(pca_result_scale)

#####
princomp(pca_data)
pca1 <- prcomp(pca_data)
summary(pca1)
res <- cor(pca_data, method="pearson")
corrplot::corrplot(res, method= "color", order = "hclust")
# V Matrix-Eigenvectors
pca1$rotation 
##represent the proportion values
fviz_eig(pca1,addlabels=TRUE)
# 10 dim 
pca<-pca1$x[,1:10]
head(pca)
###

fviz_pca_var(pca1,axes = c(1, 2))
##
# PCA Visualization
fviz_pca_var(pca1, col.var = "contrib")+ scale_color_gradient2( low="red", mid="green",
                                                                high="blue", midpoint=96, space = "Lab")

fviz_contrib(pca1, choice = "ind", axes = 1:2) + coord_flip()
# Factor Analysis
# Perform Factor Analysis on the scaled data
factor_result <- factanal(data_scaled, factors = 3, rotation = "varimax")
cm <- cor(data_scaled, method="pearson")
corrplot::corrplot(cm, method= "number", order = "hclust")

KMO(r=cm)
cortest.bartlett(cm,nrow(data_scaled))
# Display the factor analysis results
factor_result
##
# Perform PCA to check eigenvalues for determining the number of factors
pca_result <- prcomp(data_scaled)
eigenvalues <- pca_result$sdev^2  # Square of the standard deviations (PCA eigenvalues)

# Create a scree plot
plot(eigenvalues, type = "b", main = "Scree Plot", xlab = "Factor", ylab = "Eigenvalue")

##

# Perform Factor Analysis
fa_result <- fa(data[, numeric_vars], nfactors = 3, rotate = "varimax")
print(fa_result)
print(numeric_vars)
library(psych)
parallel <- fa.parallel(data_scaled, fm = "minres", fa = "fa")
parallel
factanal(data_scaled, factors = 1, method ="mle")$PVAL
# Perform factor analysis (assuming f is the result of factanal)
f <- factanal(data_scaled, factors = 2, rotation = "varimax")

# Check the number of factors available
factors_available <- ncol(f$loadings)
print(factors_available)

# Extract the first 2 factors (adjusting for the number of available factors)
load <- f$loadings[, 1:min(2, factors_available)]  # Adjust to 1 or 2 factors based on availability

# Set up the plot
plot(load, type="n")  # Create an empty plot

# Add text labels to the plot (ensure names match the loadings dimensions)
text(load, labels=colnames(data_scaled)[1:ncol(load)], cex=.7)  # Adjust labels as needed
names(f$loadings[,1])[abs(f$loadings[,1])>0.4]
f1<-data_scaled[,names(f$loadings[,1])[abs(f$loadings[,1])>0.4]]
summary(alpha(f1, check.keys=TRUE))
##### END





# Discrimination and Classification
library(e1071)
numeric_data <- c("Age", "Sickness_Duration_Months", "RBC_Count", "Hemoglobin", 
                  "Hematocrit", "MCV", "MCH", "MCHC", "RDW", "Reticulocyte_Count", 
                  "WBC_Count", "Neutrophils", "Lymphocytes", "Monocytes", 
                  "Eosinophils", "Basophils", "PLT_Count", "MPV", "Esbach", 
                  "MBL_Level", "ESR", "C3", "C4", "CRP")

#Quadratic Discriminant Analysis (QDA) 0.28 accuracy
data$Diagnosis <- trimws(data$Diagnosis)  # Remove leading/trailing spaces
data$Diagnosis <- toupper(data$Diagnosis)  # Convert to uppercase for consistency

data_filtered <- data[data$Diagnosis != 'NORMAL', ]
qda_model <- qda(Diagnosis ~ ., data = data_filtered[, c(numeric_data, 'Diagnosis')])
print(qda_model)
# Make predictions on the training data (or use a separate test set)
qda_pred <- predict(qda_model, data_filtered[, numeric_data])

# Predicted class labels
predicted_labels <- qda_pred$class
# Calculate confusion matrix
confusion_matrix <- table(predicted_labels, data_filtered$Diagnosis)

# Print confusion matrix
print(confusion_matrix)

# Calculate accuracy
accuracy <- sum(diag(confusion_matrix)) / sum(confusion_matrix)
print(paste("Accuracy:", accuracy))



#Support Vector Machine (SVM)
data$Diagnosis <- as.factor(data$Diagnosis)

# Fit the SVM model
svm_model <- svm(Diagnosis ~ ., data = data[, c(numeric_data, 'Diagnosis')], kernel = "radial")

# Predict using the SVM model
svm_pred <- predict(svm_model, data)

# Calculate accuracy
accuracy <- sum(svm_pred == data$Diagnosis) / length(svm_pred)
print(accuracy)

# Train SVM for Diagnosis
svm_model_diag <- svm(Diagnosis ~ ., data = data[, c(numeric_data, 'Diagnosis')], kernel = "polynomial", degree = 3)
svm_pred_diag <- predict(svm_model_diag, data)
accuracy_diag <- sum(svm_pred_diag == data$Diagnosis) / length(svm_pred_diag)
print(paste("Accuracy for Diagnosis: ", accuracy_diag))
#"Accuracy for Diagnosis:  0.558158651870119"

# Train SVM for Gender
svm_model_gender <- svm(Gender ~ ., data = data[, c(numeric_data, 'Gender')], kernel = "polynomial", degree = 3)
svm_pred_gender <- predict(svm_model_gender, data)
accuracy_gender <- sum(svm_pred_gender == data$Gender) / length(svm_pred_gender)
print(paste("Accuracy for Gender: ", accuracy_gender))
#"Accuracy for Gender:  0.812371557747637"

svm_model <- svm(Diagnosis ~ ., data = data[,c(numeric_data,'Diagnosis')], kernel = "linear") #0.03
svm_pred <- predict(svm_model, data)
accuracy <- sum(svm_pred == data$Diagnosis) / length(svm_pred)
print(accuracy)

# Required Libraries

library(e1071)
library(ggplot2)
library(reshape2)
library(caret)
# Create a data frame explicitly
model_accuracies <- data.frame(
  Model = c("QDA", "SVM - Radial", "SVM - Polynomial (Diagnosis)", 
            "SVM - Polynomial (Gender)", "SVM - Linear"),
  Accuracy = c(0.289, 0.119, 0.558, 0.812, 0.037),
  stringsAsFactors = FALSE  # Ensure characters are not coerced to factors
)
ggplot(model_accuracies, aes(x = reorder(Model, -Accuracy), y = Accuracy, fill = Accuracy)) +
  geom_bar(stat = "identity", show.legend = FALSE) +
  scale_fill_gradient(low = "#A8D5BA", high = "#2D6A4F") +  # Soft greens gradient
  geom_text(aes(label = round(Accuracy, 3)), vjust = -0.3, size = 4) +  # Add accuracy labels on top of bars
  theme_minimal() +
  labs(title = "Model Accuracies (Ordered by Accuracy)", x = "Model", y = "Accuracy") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

#Clustering

library(ggplot2)
library(cluster)

#AGE ESR
scaled_data <- scale(data[, c("Age", "ESR")])

#Determine the optimal number of clusters (WSS method)
set.seed(123)  # For reproducibility
wss <- numeric(10)

# Calculate WSS for k = 1 to 10
for (i in 1:10) {
  wss[i] <- sum(kmeans(scaled_data, centers = i, nstart = 25)$tot.withinss)
}

# Plot the WSS graph
wss_plot <- ggplot(data.frame(k = 1:10, WSS = wss), aes(x = k, y = WSS)) +
  geom_line() +
  geom_point(size = 3) +
  geom_vline(xintercept = 4, linetype = "dashed", color = "red") +
  theme_minimal() +
  labs(title = "Elbow Method for Optimal k for Age and ESR", x = "Number of Clusters (k)", y = "Total WSS")

print(wss_plot)

#Perform K-means clustering with the chosen k
k <- 4  # Optimal number of clusters based on the elbow method
set.seed(123)
kmeans_result <- kmeans(scaled_data, centers = k, nstart = 25)

data$Cluster <- as.factor(kmeans_result$cluster)

# Calculate cluster centroids
centroids <- aggregate(data[, c("Age", "ESR")], by = list(Cluster = kmeans_result$cluster), mean)
print(centroids)
#Scatter plot of clusters
scatter_plot <- ggplot(data, aes(x = Age, y = ESR, color = Cluster)) +
  geom_point(size = 2, alpha = 0.7) +
  geom_point(data = centroids, aes(x = Age, y = ESR), color = "yellow", shape = 8, size = 5) +
  geom_text(data = centroids, aes(x = Age, y = ESR, label = Cluster), vjust = -1, size = 4, color = "black") +
  theme_minimal() +
  labs(title = "K-means Clustering", x = "Age", y = "ESR", color = "Cluster")

print(scatter_plot)

library(cluster)
#Evaluate clustering quality (Silhouette Score)
silhouette_score <- silhouette(kmeans_result$cluster, dist(scaled_data))

# Plot Silhouette Score
silhouette_plot <- plot(silhouette_score, main = "Silhouette Plot for K-means Clustering")


# WBC RBC
scaled_data <- scale(data[, c("WBC_Count", "RBC_Count")])

#Determine the optimal number of clusters (WSS method)
set.seed(123)  # For reproducibility
wss <- numeric(10)

# Calculate WSS for k = 1 to 10
for (i in 1:10) {
  wss[i] <- sum(kmeans(scaled_data, centers = i, nstart = 25)$tot.withinss)
}

# Plot the WSS graph
wss_plot <- ggplot(data.frame(k = 1:10, WSS = wss), aes(x = k, y = WSS)) +
  geom_line() +
  geom_point(size = 3) +
  geom_vline(xintercept = 4, linetype = "dashed", color = "red") +
  theme_minimal() +
  labs(title = "Elbow Method for Optimal k", x = "Number of Clusters (k)", y = "Total WSS")

print(wss_plot)

#Perform K-means clustering with the chosen k
k <- 4  # Optimal number of clusters based on the elbow method
set.seed(123)
kmeans_result <- kmeans(scaled_data, centers = k, nstart = 25)

data$Cluster <- as.factor(kmeans_result$cluster)

# Calculate cluster centroids
centroids <- aggregate(data[, c("WBC_Count", "RBC_Count")], by = list(Cluster = kmeans_result$cluster), mean)
print(centroids)
#Scatter plot of clusters
scatter_plot <- ggplot(data, aes(x = WBC_Count, y = RBC_Count, color = Cluster)) +
  geom_point(size = 2, alpha = 0.7) +
  geom_point(data = centroids, aes(x = WBC_Count, y = RBC_Count), color = "yellow", shape = 8, size = 5) +
  geom_text(data = centroids, aes(x = WBC_Count, y = RBC_Count, label = Cluster), vjust = -1, size = 4, color = "black") +
  theme_minimal() +
  labs(title = "K-means Clustering", x = "WBC Count", y = "RBC Count", color = "Cluster")

print(scatter_plot)


library(cluster)
# Evaluate clustering quality (Silhouette Score)
silhouette_score <- silhouette(kmeans_result$cluster, dist(scaled_data))

# Plot Silhouette Score
silhouette_plot <- plot(silhouette_score, main = "Silhouette Plot for K-means Clustering")


# HEMOGLOBIN HEMATOCRIT
scaled_data <- scale(data[, c("Hemoglobin", "Hematocrit")])

#Determine the optimal number of clusters (WSS method)
set.seed(123)  # For reproducibility
wss <- numeric(10)

# Calculate WSS for k = 1 to 10
for (i in 1:10) {
  wss[i] <- sum(kmeans(scaled_data, centers = i, nstart = 25)$tot.withinss)
}

# Plot the WSS graph
wss_plot <- ggplot(data.frame(k = 1:10, WSS = wss), aes(x = k, y = WSS)) +
  geom_line() +
  geom_point(size = 3) +
  geom_vline(xintercept = 4, linetype = "dashed", color = "red") +
  theme_minimal() +
  labs(title = "Elbow Method for Optimal k", x = "Number of Clusters (k)", y = "Total WSS")

print(wss_plot)

# Perform K-means clustering with the chosen k
k <- 4  # Optimal number of clusters based on the elbow method
set.seed(123)
kmeans_result <- kmeans(scaled_data, centers = k, nstart = 25)


data$Cluster <- as.factor(kmeans_result$cluster)

# Calculate cluster centroids
centroids <- aggregate(data[, c("Hemoglobin", "Hematocrit")], by = list(Cluster = kmeans_result$cluster), mean)
print(centroids)
# Scatter plot of clusters
scatter_plot <- ggplot(data, aes(x = Hemoglobin, y = Hematocrit, color = Cluster)) +
  geom_point(size = 2, alpha = 0.7) +
  geom_point(data = centroids, aes(x = Hemoglobin, y = Hematocrit), color = "yellow", shape = 8, size = 5) +
  geom_text(data = centroids, aes(x = Hemoglobin, y = Hematocrit, label = Cluster), vjust = -1, size = 4, color = "black") +
  theme_minimal() +
  labs(title = "K-means Clustering", x = "Hemoglobin", y = "Hematocrit", color = "Cluster")

print(scatter_plot)


library(cluster)
#Evaluate clustering quality (Silhouette Score)
silhouette_score <- silhouette(kmeans_result$cluster, dist(scaled_data))

# Plot Silhouette Score
silhouette_plot <- plot(silhouette_score, main = "Silhouette Plot for K-means Clustering")


# Canonical Correlation Analysis (Bonus)
# Calculate correlations
correlations <- cor(data[, numeric_vars],
                    as.numeric(as.factor(data$Diagnosis)), use = "complete.obs")
print(correlations)

# Splitting data into two variable sets
# Extract numeric variables from the dataset

#CC analysis
set1_vars <- numeric_vars[seq(1, length(numeric_vars), by = 2)]  # Odd-indexed variables
set2_vars <- numeric_vars[seq(2, length(numeric_vars), by = 2)]  # Even-indexed variables

# Create the two sets
set1 <- data[, set1_vars]
set2 <- data[, set2_vars]

# Perform Canonical Correlation Analysis (CCA)
cca_result <- cancor(set1, set2)

# Print canonical correlations
print(cca_result$cor)

# Print the variable names used
cat("Set1 Variables:\n", paste(set1_vars, collapse = ", "), "\n")
cat("Set2 Variables:\n", paste(set2_vars, collapse = ", "), "\n")

canonical_corr <- cca_result$cor

# Create a data frame with canonical correlations
corr_data <- data.frame(
  CanonicalPair = paste0("CC", 1:length(canonical_corr)),
  Correlation = canonical_corr
)

# Ensure CanonicalPair is ordered
corr_data$CanonicalPair <- factor(corr_data$CanonicalPair, levels = paste0("CC", 1:length(canonical_corr)))

# Plot the ordered canonical correlations
ggplot(corr_data, aes(x = CanonicalPair, y = Correlation)) +
  geom_bar(stat = "identity", fill = "steelblue") +
  geom_text(aes(label = round(Correlation, 2)), vjust = -0.5, size = 4) +
  theme_minimal() +
  labs(title = "Canonical Correlations", x = "Canonical Pair", y = "Correlation") +
  ylim(0, 1)

#CC1 loadings for each variable
# Extract CC1 loadings
x_loadings_cc1 <- cca_result$xcoef[, 1]  # Loadings for Set1 (CC1)
y_loadings_cc1 <- cca_result$ycoef[, 1]  # Loadings for Set2 (CC1)

# Create data frames for x and y loadings (ensure row names are present)
x_loadings_df <- as.data.frame(x_loadings_cc1)
y_loadings_df <- as.data.frame(y_loadings_cc1)
rownames(x_loadings_df) <- colnames(set1)  # Ensure row names match Set1 variables
rownames(y_loadings_df) <- colnames(set2)  # Ensure row names match Set2 variables

# Combine into a single data frame for plotting
loadings_cc1 <- data.frame(
  Variable = c(rownames(x_loadings_df), rownames(y_loadings_df)),
  Loading = c(x_loadings_cc1, y_loadings_cc1),
  Set = c(rep("Set1", length(x_loadings_cc1)), rep("Set2", length(y_loadings_cc1)))
)

# Plot the loadings
library(ggplot2)
ggplot(loadings_cc1, aes(x = Variable, y = Loading, fill = Set)) +
  geom_bar(stat = "identity", position = "dodge") +
  theme_minimal() +
  labs(
    title = "Canonical Loadings for CC1 (Correlation = 0.71)",
    x = "Variable",
    y = "Loading Value",
    fill = "Set"
  ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

  

canonical_x1 <- as.matrix(set1) %*% cca_result$xcoef[, 1]  # CC1 for Set1
canonical_y1 <- as.matrix(set2) %*% cca_result$ycoef[, 1]  # CC1 for Set2

biplot_data <- data.frame(
  CanonicalX1 = canonical_x1,
  CanonicalY1 = canonical_y1
)

# Plot the biplot for CC1
library(ggplot2)
ggplot(biplot_data, aes(x = CanonicalX1, y = CanonicalY1)) +
  geom_point(color = "darkred") +
  theme_minimal() +
  labs(
    title = "Biplot of First Canonical Variables (CC1)",
    x = "Canonical X1",
    y = "Canonical Y1"
  )











