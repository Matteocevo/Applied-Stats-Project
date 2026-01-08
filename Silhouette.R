setwd("/Users/matteocevolani/Desktop/Università/Magistrale/Applied Statistics - 10 -/progetto")

# Libraries ---------------------------------------------------------------
rawlesions <- read.xlsx('DB AIRC Retro Lesions 12_23.xlsx')

library(psych)
library(openxlsx)
library(stringr)
library(kableExtra)
library(webshot)
library(mvtnorm)
library(car)
library(dplyr)
library(ggplot2)
library(readxl)
library(MVN)
library(depthTools)
library(magrittr)
library(dplyr)
library(MASS)
library(matlib)
library(corpcor)
library(flexclust)
library(fmsb)



# Dataframes --------------------------------------------------------------
clinic <- read.xlsx('DB AIRC Retro Clinic 12_23ok.xlsx')
lesions <- read.xlsx('DB AIRC Retro Lesions 12_23.xlsx')
colnames(clinic) <- clinic[1,]
clinic <- clinic[-1,]

# Multi-lesion selection --------------------------------------------------
lesions <- lesions[,-which(!names(lesions) %in% c('CODE','MORPHOLOGICAL_Volume(IBSI:RNU0)',
                                   'MORPHOLOGICAL_SurfaceToVolumeRatio(IBSI:2PR5)',
                                   'MORPHOLOGICAL_Compactness1(IBSI:SKGS)',
                                   'MORPHOLOGICAL_CentreOfMassShift(IBSI:KLMA)',
                                   'MORPHOLOGICAL_IntegratedIntensity(IBSI:99N0)',
                                   'INTENSITY-BASED_Mean(HU)IBSI:Q4LE',
                                   'INTENSITY-BASED_Variance(HU)IBSI:ECT3',
                                   'INTENSITY-BASED_Skewness(HU)IBSI:KE2A',
                                   'INTENSITY-BASED_Kurtosis(HU)IBSI:IPH6',
                                   'INTENSITY-BASED_MinimumGreyLevel(HU)IBSI:1GSF',
                                   'INTENSITY-BASED_MaximumGreyLevel(HU)IBSI:84IY',
                                   'INTENSITY-BASED_InterquartileRange(HU)IBSI:SALO',
                                   'INTENSITY-BASED_Range(HU)IBSI:2OJQ',
                                   'INTENSITY-BASED_CoefficientOfVariation(HU)IBSI:7TET',
                                   'INTENSITY-BASED_Energy(HU)IBSI:N8CA',
                                   'INTENSITY-HISTOGRAM_MaximumHistogramGradient(HU)IBSI:12CE',
                                   'INTENSITY-HISTOGRAM_MinimumHistogramGradientGreyLevel(HU)IBSI:RHQZ',
                                   'GLCM_JointMaximum(IBSI:GYBY)', 'GLCM_DifferenceAverage(IBSI:TF7R)',
                                   'GLCM_NormalisedInverseDifference(IBSI:NDRX)', 'GLCM_Correlation(IBSI:NI2N)',
                                   'GLCM_ClusterShade(IBSI:7NFM)', 'GLRLM_ShortRunsEmphasis(IBSI:22OV)',
                                   'GLRLM_ShortRunLowGreyLevelEmphasis(IBSI:HTZT)',
                                   'GLRLM_ShortRunHighGreyLevelEmphasis(IBSI:GD3A)',
                                   'NGTDM_Coarseness(IBSI:QCDE)', 'NGTDM_Contrast(IBSI:65HE)',
                                   'NGTDM_Complexity(IBSI:HDEZ)', 'NGTDM_Strength(IBSI:1X9X)',
                                   'GLSZM_SmallZoneEmphasis(IBSI:5QRC)',
                                   'GLSZM_LargeZoneEmphasis(IBSI:48P8)',
                                   'GLSZM_SmallZoneHighGreyLevelEmphasis(IBSI:HW1V)',
                                   'GLSZM_NormalisedGreyLevelNonUniformity(IBSI:Y1RO)',
                                   'GLSZM_ZonePercentage(IBSI:P30P)', 'GLSZM_GreyLevelVariance(IBSI:BYLV)',
                                   'GLSZM_ZoneSizeEntropy(IBSI:GU8N)'))]
attach(lesions)
# Remove patients with one lesion #
value_counts <- lesions %>%
  group_by(CODE) %>%
  summarise(count = n()) %>%
  arrange(count)
occurrence_counts <- value_counts %>%
  group_by(count) %>%
  summarise(num_values = n())
print(occurrence_counts)
#media di lesioni per paziente: 2.5
#elimino dal dataset i pazienti con una sola lesione
codes_to_keep <- value_counts %>%
  filter(count > 1) %>%
  pull(CODE)
mlesions <- lesions %>%
  filter(CODE %in% codes_to_keep)
mclinic <- clinic %>% filter(CODE %in% codes_to_keep)
# Distance matrices ---------------------------------------------------

df_morph <- cbind(mlesions[,1],mlesions[,2:6])
df_intensity <- cbind(mlesions[,1],mlesions[,7:18])
df_grayscale <- cbind(mlesions[,1],mlesions[,19:37])

morph_dist_matrix <- as.matrix(dist(df_morph[,-1], method = "euclidean"))
#intensity_dist_matrix <- as.matrix(dist(df_intensity[,-1], method = "euclidean"))
#grayscale_dist_matrix <- as.matrix(dist(df_grayscale[,-1], method = "euclidean"))
core_all_dist_matrix <- as.matrix(dist(mlesions[,-1],method = "euclidean"))
# Cohesion and Separation -------------------------------------------------
compute_silhouette <- function(dist_matrix, patient_ids){
  n <- nrow(dist_matrix)
  silhouette_values <- numeric(n)
  
  for (i in 1:n) {
    same_patient <- which(patient_ids == patient_ids[i])
    other_patients <- which(patient_ids != patient_ids[i])
    
    # Cohesion (a(i)): Average distance to same patient lesions
    a_i <- if (length(same_patient) > 1) {
      mean(dist_matrix[i, same_patient][-match(i, same_patient)])*length(same_patient)/(length(same_patient)-1)
    } else {
      0
    }
    
    # Separation (b(i)): Minimum average distance to lesions in other patients
    b_i <- min(sapply(unique(patient_ids[other_patients]), function(patient) {
      mean(dist_matrix[i, which(patient_ids == patient)])
    }))
    
    silhouette_values[i] <- (b_i - a_i) / max(a_i, b_i)
  }
  
  return(silhouette_values)
}
 
patient_ids <- mlesions[,1]
morph_silh <- compute_silhouette(morph_dist_matrix,patient_ids)
#intensity_silh <- compute_silhouette(intensity_dist_matrix,patient_ids)
#grayscale_silh <- compute_silhouette(grayscale_dist_matrix,patient_ids)
core_all_silh <- compute_silhouette(core_all_dist_matrix,patient_ids)
#boxplot(morph_silh, intensity_silh, grayscale_silh,core_all_silh)


# Scaled silhouette -------------------------------------------------------
mlesions <- sapply(mlesions,as.numeric)
scaled_mlesions <- cbind(patient_ids,scale(mlesions[,-1]))
#scaled_df_morph <- cbind(patient_ids,scaled_mlesions[,2:6])
#scaled_df_intensity <- cbind(patient_ids,scaled_mlesions[,7:18])
#scaled_df_grayscale <- cbind(patient_ids,scaled_mlesions[,19:37])

#scaled_morph_dist_matrix <- as.matrix(mahalanobis(scaled_df_morph[,-1],0))
#scaled_intensity_dist_matrix <- as.matrix(mahalanobis(scaled_df_intensity[,-1],0 ))
#scaled_grayscale_dist_matrix <- as.matrix(mahalanobis(scaled_df_grayscale[,-1],0 ))
scaled_core_all_dist_matrix <- as.matrix(mahalanobis_dist(scaled_mlesions[,-1]))

#scaled_morph_silh <- compute_silhouette(scaled_morph_dist_matrix,patient_ids)
#scaled_intensity_silh <- compute_silhouette(scaled_intensity_dist_matrix,patient_ids)
#scaled_grayscale_silh <- compute_silhouette(scaled_grayscale_dist_matrix,patient_ids)
scaled_core_all_silh <- compute_silhouette(scaled_core_all_dist_matrix,patient_ids)
#boxplot(scaled_morph_silh, scaled_intensity_silh, scaled_grayscale_silh,scaled_core_all_silh)

core_scaled_lesion_results <- data.frame(
  lesion_id = 1:nrow(mlesions),
  patient_ids,
  scaled_core_all_silh
)

# Calculate the average silhouette value for each patient
core_scaled_patient_silhouette_index <- aggregate(scaled_core_all_silh ~ patient_ids, data = core_scaled_lesion_results, mean)
boxplot(core_scaled_patient_silhouette_index[,2])

# Silhouette vs Death -----------------------------------------------------

silh_death <- cbind(core_scaled_patient_silhouette_index,mclinic$`Morto =1`)
silh_death <- as.matrix(sapply(silh_death, as.numeric))

boxplot(silh_death[,2]~silh_death[,3], xlab = "Morto = 1", ylab = "Silhouette", col = c("forestgreen","darkred"),main = 'Core')

# Silhouette vs Relapse ---------------------------------------------------
silh_relapse <- cbind(core_scaled_patient_silhouette_index,mclinic$`Recidiva (0/1)`)
silh_relapse <- as.matrix(sapply(silh_relapse, as.numeric))

boxplot(silh_relapse[,2]~silh_relapse[,3], xlab = "Recidiva = 1", ylab = "Silhouette", col = c("forestgreen","darkred"),main = 'Core')


# Silhouette vs Sex ----------------------------------------------------------
silh_sex <- cbind(core_scaled_patient_silhouette_index,mclinic$SEX)
boxplot(silh_sex[,2]~silh_sex[,3], xlab = "Sex", ylab = "Silhouette", col = c("pink","skyblue"),main = 'Core')


# Silhouette vs CHT Adjuvant ----------------------------------------------

silh_adj <- cbind(core_scaled_patient_silhouette_index,mclinic$`CHT adiuvante (0/1)`)
boxplot(silh_adj[,2]~silh_adj[,3], xlab = "Chemioterapia adiuvante", ylab = "Silhouette", col = "gold",main = 'Core')

# Mortality vs Eccentricity ----------




# Mahalanobis function ------------------------------------------------

mahalanobis_dist <- function(data){
  m <- colMeans(data)
  cov <- cov(data)
  if(det(cov) < 0.01)
    inv_cov = pseudoinverse(cov)
  else
    inv_cov = inv(cov)
  mahalanobis_dist_matrix <- matrix(0, nrow=656, ncol=656)
  for (i in 1:656) {
    for (j in 1:656) {
      mahalanobis_dist_matrix[i, j] <- sqrt(t(data[i, ] - data[j, ]) %*% inv_cov %*% (data[i, ] - data[j, ]))
    }
  }
  return(mahalanobis_dist_matrix)
}


# Linear regression -------------------------------------------------------

age_v_silh <- cbind(scaled_patient_silhouette_index,floor(as.numeric(mclinic$AGE)))
age.reg <- lm(age_v_silh$scaled_core_all_silh ~ age_v_silh$`floor(as.numeric(mclinic$AGE))`)
par(mfrow = c(1,1))
plot(age.reg)
plot(age_v_silh$scaled_core_all_silh ~ age_v_silh$`floor(as.numeric(mclinic$AGE))`)
summary(age.reg)

OS.silh <- cbind(scaled_patient_silhouette_index,mclinic$OS)
OS.silh[,3] <- as.numeric(OS.silh[,3])
OS.silh[,3] <- floor(OS.silh[,3])
OS.silh[,3] <- scale(OS.silh[,3])
plot(OS.silh[,3] ~ OS.silh[,2])

OS_regression <- lm(OS.silh[,3]~OS.silh[,2])
summary(OS_regression)



# Experiments --------



