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
?read.xlsx
setwd("/Users/matteocevolani/Desktop/Università/Magistrale/Applied Statistics - 10 -/progetto")
clinic = read.xlsx('DB AIRC Retro Clinic 12_23ok.xlsx')
df2 = read.xlsx('DB AIRC Retro Lesions 12_23.xlsx')
dfring = read.xlsx('DB AIRC Retro Lesions 12_23.xlsx', sheet = 2 )
dfring=dfring[,-which(!names(dfring) %in% c('CODE','MORPHOLOGICAL_Volume(IBSI:RNU0)',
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
attach(dfring)

#espolarazione multi lesion: n di lesioni per paziente

table(CODE) 
value_counts <- dfring %>%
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
f_df_ring <- dfring %>%
  filter(CODE %in% codes_to_keep)

#calcolo mahalanobi's depth per i
#divido il dataset in 6 pezzi -> ognuno per un semantic group
sg1_ring=f_df_ring[,2:6]
sg2_ring=f_df_ring[,7:18] #15:33 / #34:56 (ho unito intensity e histo)
#sg3=f_df[,17:18] #34:56
sg4_ring=f_df_ring[,19:22] #57:79 #ho momentaneamente eliminato ultima colonna (23) perché aveva esponenziali
sg5_ring=f_df_ring[,24:26] #80:90
sg6_ring=f_df_ring[,27:30] #91:95
sg7_ring=f_df_ring[,31:37] #96:100


sg1<- as.data.frame(lapply(sg1,as.numeric))
sg2<- as.data.frame(lapply(sg2,as.numeric))
#sg3<- as.data.frame(lapply(sg3,as.numeric))
sg4<- as.data.frame(lapply(sg4,as.numeric))
sg5<- as.data.frame(lapply(sg5,as.numeric))
sg6<- as.data.frame(lapply(sg6,as.numeric))
sg7<- as.data.frame(lapply(sg7,as.numeric))



mahalanobis_depth <- function(dati){
dati <- scale(dati)
m <- colMeans(dati)
cov <- cov(dati)
if(det(cov) < 0.01)
  inv_cov = pseudoinverse(cov)
else
  inv_cov = inv(cov)

mdist <- apply(dati,1,function(x)sqrt(t(x-m)%*% inv_cov %*% (x-m)))
mdepth <- 1/(1+mdist^2)
}

halfspace_depth <- function(dati){}

d1 <- mahalanobis_depth(sg1)
d2 <- mahalanobis_depth(sg2)
d4 <- mahalanobis_depth(sg4)
d5 <- mahalanobis_depth(sg5)
d6 <- mahalanobis_depth(sg6)
d7 <- mahalanobis_depth(sg7)

depths <- data.frame(morfo = d1,
                     intensity = d2,
                     GLCM = d4,
                     GLRLM = d5,
                     NGTDM = d6,
                     GLSZM = d7
                     )
pairs(depths)

k <- 4

# Run k-means Algorithm
kmeans_result <- kmeans(depths, centers = k)

# Interpret Results
centers <- kmeans_result$centers
cluster_assignments <- kmeans_result$cluster

# Visualize Results
# Define colors for clusters
cluster_colors <- c( "green", "blue","#e5be01","red")


plot(depths, col = cluster_colors[cluster_assignments])
#points(centers, col = 1:k, pch = 8, cex = 2)
plot(1:5, wcss, type = "b", xlab = "Number of Clusters (k)", ylab = "Within-Cluster Sum of Squares (WCSS)")
centers <- as.data.frame(centers)
centers <- rbind(rep(1,6),rep(0,6),centers)
par(mfrow=c(2,2))
for(i in 3:6){
  radarchart(rbind(centers[1,],centers[2,],centers[i,]), title = 'Cluster')
}

### Regola gomito per scegliere k per kmeans
wcss <- numeric(length = 5)
for (i in 1:5) {
  kmeans_model <- kmeans(depths, centers = i)
  wcss[i] <- kmeans_model$tot.withinss
}

####
par(mfrow=c(1,1))
f_df <- cbind(f_df,cluster_assignments)
f_df <- data.frame(lapply(f_df, as.numeric))
temp_df <- data.frame(cbind(as.numeric(f_df[,2]),f_df$cluster_assignments))
f_df$cluster_assignments <- factor(f_df$cluster_assignments, levels = c("1", "2", "3","4") )

boxplot(log(temp_df$X1) ~ temp_df$X2, ylog=TRUE)
boxplot(f_df$MORPHOLOGICAL_Compactness1.IBSI.SKGS. ~ f_df$cluster_assignments)
boxplot(f_df$GLRLM_ShortRunsEmphasis.IBSI.22OV. ~ f_df$cluster_assignments)
boxplot(f_df$NGTDM_Contrast.IBSI.65HE. ~ f_df$cluster_assignments)
boxplot(f_df$NGTDM_Coarseness.IBSI.QCDE. ~ f_df$cluster_assignments)
boxplot(f_df$NGTDM_Strength.IBSI.1X9X. ~ f_df$cluster_assignments)
boxplot(f_df$NGTDM_Complexity.IBSI.HDEZ. ~ f_df$cluster_assignments)

boxplot(f_df$GLRLM_ShortRunLowGreyLevelEmphasis.IBSI.HTZT. ~ f_df$cluster_assignments)
boxplot(f_df$GLRLM_ShortRunHighGreyLevelEmphasis.IBSI.GD3A. ~ f_df$cluster_assignments)
boxplot(log(f_df$GLSZM_LargeZoneEmphasis.IBSI.48P8.) ~ f_df$cluster_assignments)

#indice di silhouette


