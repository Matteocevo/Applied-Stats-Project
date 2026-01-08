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
library(cluster)
install.packages("dendextend")
library(dendextend)
library(dplyr)


dfh_core = read.xlsx('DB AIRC Retro Lesions 12_23.xlsx',sep=";")
dfh_ring = read.xlsx('DB AIRC Retro Lesions 12_23.xlsx',sep=";", sheet = "Ring")

attach(dfh_core)
dfh_core=dfh_core[,-which(!names(dfh_core) %in% c('CODE', 'MORPHOLOGICAL_Volume(IBSI:RNU0)',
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
detach(dfh_core)

attach(dfh_ring)
dfh_ring=dfh_ring[,-which(!names(dfh_ring) %in% c('CODE', 'MORPHOLOGICAL_Volume(IBSI:RNU0)',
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

merged_df <- rbind(dfh_core, dfh_ring)
nomi <- unique(dfh_core$CODE)

#see how many lesions for each patient 
attach(dfh_core)
table(CODE)


#see how many patients for number of lesions
value_counts <- dfh_core %>%
  group_by(CODE) %>%
  summarise(count = n()) %>%
  arrange(count)

occurrence_counts <- value_counts %>%
  group_by(count) %>%
  summarise(num_values = n())
print(occurrence_counts)

#filter dataset core leaving only patients with more than 2 lesion
codes_to_keep <- value_counts %>%
  filter(count > 2) %>%
  pull(CODE)

dfh_core <- dfh_core %>%
  filter(CODE %in% codes_to_keep)

dfh_ring <- dfh_ring %>%
  filter(CODE %in% codes_to_keep)
#filter complete dataset leaving only patients with more than 2 lesion

merged_df <- merged_df %>%
  filter(CODE %in% codes_to_keep)


## PCA ------------------------
#morfologiche-------------
dfh_core=as.data.frame(lapply(dfh_core,as.numeric))
dfh_core=na.omit(dfh_core)

df_M=dfh_core[,2:6]
df_M <- scale(df_M)
str(df_M)
# Esegui la PCA
pca_M <- princomp(df_M)
# Visualizza i risultati
summary(pca_M)
load.M <- pca_M$loadings[, 1:2]


##INTENSITY BASED  --------------
df_IB=dfh_core[,7:16]
df_IB <- scale(df_IB)
# Esegui la PCA
pca_IB <- princomp(df_IB)
summary(pca_IB)
load.IB <- pca_IB$loadings[, 1:2]

## INTENSITY HISTOGRAM--------------
df_II=dfh_core[,17:18]
# Esegui la PCA
pca_II <- princomp(df_II)
#pca_sd_II <- prcomp(df_II, scale. = TRUE)  # scale. = TRUE per standardizzare le variabili
# Visualizza i risultati
summary(pca_II)
#summary(pca_sd_II) #Riassunto delle componenti principali
load.II <- pca_II$loadings[,1:2]

##GLCM------------
df_GLCM=dfh_core[,19:23]
df_GLCM <- scale(df_GLCM)
# Esegui la PCA
pca_GLCM <- princomp(df_GLCM)
#pca_sd_GLCM <- prcomp(df_GLCM, scale. = TRUE)  # scale. = TRUE per standardizzare le variabili
# Visualizza i risultati
summary(pca_GLCM)
#summary(pca_sd_GLCM) #Riassunto delle componenti principali
load.GLCM <- pca_GLCM$loadings[,1:2]

##GLRLM--------------
df_GLRLM=dfh_core[,24:26]
df_GLRLM <- scale(df_GLRLM)
# Esegui la PCA
pca_GLRLM <- princomp(df_GLRLM)
#pca_sd_GLRLM <- prcomp(df_GLRLM, scale. = TRUE)  # scale. = TRUE per standardizzare le variabili
# Visualizza i risultati
summary(pca_GLRLM)
#summary(pca_sd_GLRLM) #Riassunto delle componenti principali
load.GLRLM <- pca_GLRLM$loadings[,1:2]

##NGTDM----------------------
df_NGTDM=dfh_core[,27:30]
df_NGTDM <- scale(df_NGTDM)
# Esegui la PCA
pca_NGTDM <- princomp(df_NGTDM)
#pca_sd_NGTDM <- prcomp(df_NGTDM, scale. = TRUE)  # scale. = TRUE per standardizzare le variabili
# Visualizza i risultati
summary(pca_NGTDM)
#summary(pca_sd_NGTDM) #Riassunto delle componenti principali
load.NGTDM <- pca_NGTDM$loadings[,1:2]

##GLSZM-------------
df_GLSZM=dfh_core[,31:37]
df_GLSZM <- scale(df_GLSZM)
pca_GLSZM <- princomp(df_GLSZM)
summary(pca_GLSZM)
load.GLSZM <- pca_GLSZM$loadings[,1:2]


#dataframe con colonne prime due componenti pca
new_df <- data.frame(
  CODE = dfh_core$CODE,  
  PCA_M = as.matrix(dfh_core[,2:6]) %*%load.M,
  PCA_IB=as.matrix(dfh_core[,7:16]) %*%load.IB,
  PCA_II=as.matrix(dfh_core[,17:18]) %*%load.II,
  PCA_GLCM =as.matrix(dfh_core[,19:23]) %*%load.GLCM,
  pca_GLRLM=as.matrix(dfh_core[,24:26]) %*%load.GLRLM,
  pca_NGTDM=as.matrix(dfh_core[,27:30]) %*%load.NGTDM,
  pca_GLSZM=as.matrix(dfh_core[,31:37]) %*%load.GLSZM
  
)



# CLUSTERING OF PATIENTS --------------------------------------------------------------

# tra alberi già fatti  -->  prova con pruned edit distance 

##  hierarchical clustering with Euclidean distance --------------------------


cluster_results_list<- list()
attach(new_df)


unique_codes <- unique(new_df$CODE)

# Ciclo for su tutti i valori unici nella colonn a 'CODE'
for (code_value in nomi) {
  if(code_value %in% unique_codes){
  
  subset_df <- new_df[new_df$CODE == code_value, ]
  core.e <- dist(as.data.frame(subset_df), method='euclidean')
   core.ea <- hclust(core.e, method='average')

  cluster_results_list[as.character(code_value)] <- list(
  matrice_coph = as.matrix(cophenetic(as.dendrogram(core.ea)))
    
    )
  }
}




conteggio_codici <- new_df %>%
  group_by(CODE) %>%
  summarise(num_occorrenze = n())


# Filtra i codici dei pazienti che compaiono esattamente tre volte
codici_pazienti_3_occorrenze <- conteggio_codici %>%
  filter(num_occorrenze == 3) %>% select(CODE)



matrice=matrix(0,116,116)
cod_3 <- as.numeric(unlist(codici_pazienti_3_occorrenze))

for (j in cod_3) {
  if(j %in% cod_3){
  for (i in cod_3){
    if(i %in% cod_3){
    
    jc <- paste(j)
    ic <- paste(i)
    mat_coph1=cluster_results_list$jc
    mat_coph2=cluster_results_list$ic
    matrix1_numeric <- sapply(as.matrix(mat_coph1),as.numeric)
    matrix2_numeric <- sapply(as.matrix(mat_coph2),as.numeric)
    matrice[j][i]=cor(matrix1_numeric, matrix2_numeric)
    }
  }
  }
  
  cluster.result.3 <- cluster_results_list[]


#PROVO ALTERNATIVA
num_matrici <- nrow(codici_pazienti_3_occorrenze)
cor_matrix <- matrix(NA, 116, 116)

# Prendi i nomi delle matrici
nomi_matrici <- names(codici_pazienti_3_occorrenze)

# Calcola la correlazione tra tutte le coppie di matrici
for (i in 1:num_matrici) {
  if(i %in% cod_3){
  for (j in 1:num_matrici) {
    if(j %in% cod_3){
    # Accedi alle matrici tramite i nomi
    mat_i <- cluster_results_list[[codici_pazienti_3_occorrenze[i]]]
    mat_j <- cluster_results_list[[codici_pazienti_3_occorrenze(j)]]
    cor_matrix[j,i]=cor(as.vector(mat_j), as.vector(mat_i))
    }
  }
  }  
}


mat_coph1=cluster_results_list$"30"
mat_coph2=cluster_results_list$"50"
matrix1_numeric <- sapply(as.matrix(mat_coph1),as.numeric)
matrix2_numeric <- sapply(as.matrix(mat_coph2),as.numeric)
matrice[1][1]=cor(as.vector(matrix1_numeric), as.vector(matrix2_numeric))

# Estrarre le matrici dalla lista
matrix1_extracted <- matrices_list$matrix1
matrix2_extracted <- matrices_list$matrix2

# Funzione per convertire in matrice numerica
to_numeric_matrix <- function(mat) {
  return(matrix(as.numeric(mat), nrow = nrow(mat), ncol = ncol(mat)))
}

# Convertire le matrici in matrici numeriche
matrix1_numeric <- to_numeric_matrix(matrix1_extracted)
matrix2_numeric <- to_numeric_matrix(matrix2_extracted)

# Verificare che le matrici siano numeriche
is.numeric(matrix1_numeric)  # Questo dovrebbe restituire TRUE
is.numeric(matrix2_numeric)  # Questo dovrebbe restituire TRUE



subset_df <- new_df[new_df$CODE == 11, ]
core.e <- dist(as.data.frame(subset_df), method='euclidean')

core.es <- hclust(core.e, method='single')
es = core.es
dendrogram=as.dendrogram(core.es)
 matrice_coph11 = as.matrix(cophenetic(as.dendrogram(core.es)))

 
 subset_df <- new_df[new_df$CODE == 14, ]
 core.e <- dist(as.data.frame(subset_df), method='euclidean')
 
 core.es <- hclust(core.e, method='single')
 es = core.es
 dendrogram=as.dendrogram(core.es)
 matrice_coph14 = as.matrix(cophenetic(as.dendrogram(core.es)))

correlazione = cor(matrice_coph14,matrice_coph11)


#vedo i dendrogrammi dell'ultimo paziente 
#plot(core.es, main='euclidean-single', hang=-0.1, xlab='', labels=F, cex=0.6, sub='')#on single linkage picture very different form the other 2
#plot(core.ec, main='euclidean-complete', hang=-0.1, xlab='', labels=F, cex=0.6, sub='')#progressive merge from 2 parts of my data --> onbalance in the dendrogram --> clear structure with 2 clusters
#plot(core.ea, main='euclidean-average', hang=-0.1, xlab='', labels=F, cex=0.6, sub='')




  
  

# EVALUATION OF GOODNESS OF CLUSTERING WITH SILHOUETTE IDX ------------------------------


# Calcola il Silhouette Index:
#silhouette_index <- silhouette(cluster_assignments, dist(dati))

# Visualizza i valori del Silhouette Index:
#print(silhouette_index)

# Calcola la media del Silhouette Index per ottenere un valore complessivo:
#mean_silhouette <- mean(silhouette_index[, "sil_width"])
#print(mean_silhouette)

                                           #ISTOGRAMMA DEI VALORI DI SILHOUETTE 

# Estrai i valori del Silhouette Index
#silhouette_values <- silhouette_index[, "sil_width"]

# Crea un dataframe per l'istogramma
#df <- data.frame(Silhouette_Width = silhouette_values)

# Crea l'istogramma con ggplot2
#ggplot(df, aes(x = Silhouette_Width)) +
#  geom_histogram(binwidth = 0.1, fill = "skyblue", color = "black") +
# labs(x = "Silhouette Width", y = "Frequency", 
 #     title = "Histogram of Silhouette Widths") +
 # theme_minimal()


                               #ISTOGRAMMA SOVRAPPOSTO CON VALORI SILHOUETTE PER PAZIENTI CON RECIDIVA E SENZA
# Creazione del grafico
#ggplot(dati, aes(x = Silhouette_Width, fill = recidiva)) +
#  geom_histogram(binwidth = 0.1, color = "black", alpha = 0.7) +
#  labs(x = "Silhouette Width", y = "Frequency", 
#       (title = "Histogram of Silhouette Widths by Recurrence Status") +
#  scale_fill_manual(values = c("skyblue", "salmon"), 
#                    labels = c("No Recurrence", "Recurrence")) +
#  theme_minimal()



# INTRODUCE DATA ABOUT THE RING -------------------------------------------



                                  # INTRODUCIAMO ANCHE DATI SUL RING E VEDIAMO COME CAMBIA IL SILHOUETTE INDEX



#core.e <- dist(as.data.frame(subset_df), method='euclidean')
#core.m <- dist(as.data.frame(subset_df), method='manhattan')
#core.c <- dist(as.data.frame(subset_df), method='canberra')

#core.es <- hclust(core.e, method='single')
#core.ea <- hclust(core.e, method='average')
#core.ec <- hclust(core.e, method='complete')
#core.ew<- hclust(core.e, method='ward.D')


cluster_results_list[as.character(code_value)] <- list(
  es = core.es,
  ea = core.ea,
  ec = core.ec,
  ew = core.ew,
  dendrogram=as.dendrogram(core.ea),
  matrice_coph = as.matrix(cophenetic(as.dendrogram(core.ea)))
  
)
}
else{
  cluster_results_list[as.character(code_value)]= NULL
}
}



