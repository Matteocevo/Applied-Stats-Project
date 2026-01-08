pairs(morph_lesions)
morph_lesions <- morph_lesions[,-3]
morph_lesions <- sapply(morph_lesions,as.numeric)
morph_lesions <- scale(morph_lesions[,-1])
morph_lesions <- as.data.frame(morph_lesions)
colnames(morph_lesions) <- c("Volume",
                             "Sphericity","CenterofmassShift","Diameter",
                             "IntegratedIntensity")

pc_morph <- princomp(morph_lesions)
summary(pc_morph)
biplot(pc_morph)
summary(pc_morph$scores)

load.morph <- pc_morph$loadings
load.morph
par(mfrow = c(3,1))
for(i in 1:3) barplot(load.morph[,i], ylim = c(-1, 1))
par(mfrow = c(1,1))


layout(matrix(c(2, 3, 1, 3), 2, byrow = TRUE))

# Variance explained by the principal components
plot(pc_morph, las = 2, main = 'Principal components', ylim = c(0, 3))

# Variances of original variables
barplot(sapply(morph_lesions, sd)^2, las = 2, main = 'Original Variables', ylim = c(0, 1.5),
        ylab = 'Variances')

# Plot contribution to the total variance by number of components
plot(cumsum(pc_morph$sd^2) / sum(pc_morph$sd^2), type = 'b', axes = FALSE,
     xlab = 'Number of components', ylab = 'Contribution to the total variance', ylim = c(0, 1))
abline(h = 1, col = 'blue')
abline(h = 0.8, lty = 2, col = 'blue')
box()
axis(2, at = 0:10/10, labels = 0:10/10)
axis(1, at = 1:ncol(morph_lesions), labels = 1:ncol(morph_lesions), las = 2)


#I keep 3 principal components
morph_reduced <- pc_morph$scores[, 1:3]
morph_reduced <- as.data.frame(morph_reduced)


dist_pca <- as.matrix(dist(morph_reduced))
pca_silhouette <- compute_silhouette(dist_pca,patient_ids)

pca_silhouette_result <- data.frame(
  lesion_id = 1:nrow(mlesions),
  patient_ids,
  moi_silhouette
)

# Calculate the average silhouette value for each patient
pca_silhouette_index <- aggregate(pca_silhouette ~ patient_ids, data = pca_silhouette_result, mean)
boxplot(pca_silhouette_index[,2])

# Silhouette vs Death -----------------------------------------------------

silh_death <- cbind(pca_silhouette_index,mclinic$`Morto =1`)
silh_death <- as.matrix(sapply(silh_death, as.numeric))

boxplot(silh_death[,2]~silh_death[,3], xlab = "Morto = 1", ylab = "Silhouette", col = c("forestgreen","darkred"),main = 'Core')

# Silhouette vs Relapse ---------------------------------------------------
silh_relapse <- cbind(pca_silhouette_index,mclinic$`Recidiva (0/1)`)
silh_relapse <- as.matrix(sapply(silh_relapse, as.numeric))
plot(silh_relapse[,2] ~ mclinic$`Recidiva (0/1)`)
boxplot(silh_relapse[,2]~silh_relapse[,3], xlab = "Recidiva = 1", ylab = "Silhouette", col = c("forestgreen","darkred"),main = 'Core')

# Silhouette vs Sex ----------------------------------------------------------
silh_sex <- cbind(moi_patient_silhouette_index,mclinic$SEX)
boxplot(silh_sex[,2]~silh_sex[,3], xlab = "Sex", ylab = "Silhouette", col = c("pink","skyblue"),main = 'Core')


# Silhouette vs CHT Adjuvant ----------------------------------------------

silh_adj <- cbind(moi_patient_silhouette_index,mclinic$`CHT adiuvante (0/1)`)
boxplot(silh_adj[,2]~silh_adj[,3], xlab = "Chemioterapia adiuvante", ylab = "Silhouette", col = "gold",main = 'Core')




