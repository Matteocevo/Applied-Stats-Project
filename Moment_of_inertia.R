packages("proxy")
library(proxy)
library(MASS)
library(readxl)

pairs(morph_lesions)
lesions <- read.xlsx('DB AIRC Retro Lesions 12_23.xlsx')
colnames(clinic) <- clinic[1,]
clinic <- clinic[-1,]
## Filtering by multiple lesions -----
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

patient_ids <- mlesions$CODE
## silhouette ----
mlesions <- mlesions[,-2]
morph_lesions <- mlesions[,1:13]
morph_lesions <- morph_lesions[,-3]
morph_lesions <- morph_lesions[,-4]
morph_lesions <- morph_lesions[,-6]

nobs <- dim(mlesions)[1]

morph_lesions <- cbind(morph_lesions,rep(0,nobs))

colnames(morph_lesions) <- c("Code","Volume","Surface","Compactness1","Compactness2",
                            "Sphericity","Asphericity","CenterofmassShift","Diameter",
                            "IntegratedIntensity","ApproxAxis","approxMOI")
morph_lesions <- sapply(morph_lesions, as.numeric)
morph_lesions <- as.data.frame(morph_lesions)

morph_lesions$ApproxAxis <- sqrt(3*morph_lesions$Volume/(4*pi*morph_lesions$Diameter))

morph_lesions[,12] <- 2/5*morph_lesions$IntegratedIntensity*(morph_lesions$Diameter/2)^2*morph_lesions$Sphericity+
  1/5*morph_lesions$IntegratedIntensity*morph_lesions$Diameter/2*morph_lesions$ApproxAxis^2*(1-morph_lesions$Sphericity)
          
morph_lesions[,12] <- morph_lesions[,12]/10e6
morph_lesions[,12] <- scale(morph_lesions[,12])
morph_lesions$CenterofmassShift <- scale(morph_lesions$CenterofmassShift)

morph_lesions[,12] <- morph_lesions[,12] + morph_lesions$CenterofmassShift

plot(morph_lesions$approxMOI ~morph_lesions$Code)

dist_moi_angular <- distance_matrix <- as.matrix(proxy::dist(morph_lesions, method = angular_distance))
dist_moi <- as.matrix(dist(morph_lesions[,12]))
moi_silhouette <- compute_silhouette(dist_moi,morph_lesions$Code)
angular_moi_silh <- compute_silhouette(dist_moi_angular,morph_lesions$Code)

MOI_scaled_result <- data.frame(
  lesion_id = 1:nrow(mlesions),
  patient_ids,
  moi_silhouette
)

angular_MOI_scaled_result <- data.frame(
  lesion_id = 1:nrow(mlesions),
  patient_ids,
  angular_moi_silh
)
# Calculate the average silhouette value for each patient
moi_patient_silhouette_index <- aggregate(moi_silhouette ~ patient_ids, data = MOI_scaled_result, mean)
boxplot(moi_patient_silhouette_index[,2])

angular_moi_patient_silhouette_index <- aggregate(angular_moi_silh ~ patient_ids, data = angular_MOI_scaled_result, mean)
boxplot(angular_moi_patient_silhouette_index[,2])
# Silhouette vs Death -----------------------------------------------------

silh_death <- cbind(moi_patient_silhouette_index,mclinic$`Morto =1`)
silh_death <- as.matrix(sapply(silh_death, as.numeric))

boxplot(silh_death[,2]~silh_death[,3], xlab = "Morto = 1", ylab = "Silhouette", col = c("forestgreen","darkred"),main = 'Core')

# ANGULAR Silhouette vs Death -----------------------------------------------------

ang_silh_death <- cbind(angular_moi_patient_silhouette_index,mclinic$`Morto =1`)
ang_silh_death <- as.data.frame(sapply(ang_silh_death, as.numeric))

boxplot(ang_silh_death[,2]~ang_silh_death[,3], xlab = "Morto = 1", ylab = "Silhouette", col = c("forestgreen","darkred"),main = 'Core, angular')
sh_mort0 <- ang_silh_death[which(ang_silh_death$`mclinic$\`Morto =1\`` ==0),2]
sh_mort1 <- ang_silh_death[which(ang_silh_death$`mclinic$\`Morto =1\``==1),2]

ks.test(sh_mort0,sh_mort1)
# Silhouette vs Relapse ---------------------------------------------------
silh_relapse <- cbind(moi_patient_silhouette_index,mclinic$`Recidiva (0/1)`)
silh_relapse <- as.matrix(sapply(silh_relapse, as.numeric))

boxplot(silh_relapse[,2]~silh_relapse[,3], xlab = "Recidiva = 1", ylab = "Silhouette", col = c("forestgreen","darkred"),main = 'Core')


# ANGULAR Silhouette vs Relapse ---------------------------------------------------
ang_silh_relapse <- cbind(angular_moi_patient_silhouette_index,mclinic$`Recidiva (0/1)`)
ang_silh_relapse <- as.data.frame(sapply(ang_silh_relapse, as.numeric))

boxplot(ang_silh_relapse[,2]~ang_silh_relapse[,3], xlab = "Recidiva = 1", ylab = "Silhouette", col = c("forestgreen","darkred"),main = 'Core')

sh_rec0 <- ang_silh_relapse[which(ang_silh_relapse$`mclinic$\`Recidiva (0/1)\``==0),2]
sh_rec1 <- ang_silh_relapse[which(ang_silh_relapse$`mclinic$\`Recidiva (0/1)\``==1),2]

ks.test(sh_rec0,sh_rec1)



# Silhouette vs Sex ----------------------------------------------------------
silh_sex <- cbind(moi_patient_silhouette_index,mclinic$SEX)
boxplot(silh_sex[,2]~silh_sex[,3], xlab = "Sex", ylab = "Silhouette", col = c("pink","skyblue"),main = 'Core')


# Silhouette vs CHT Adjuvant ----------------------------------------------

silh_adj <- cbind(moi_patient_silhouette_index,mclinic$`CHT adiuvante (0/1)`)
boxplot(silh_adj[,2]~silh_adj[,3], xlab = "Chemioterapia adiuvante", ylab = "Silhouette", col = "gold",main = 'Core')



## angular distance ----
angular_distance <- function(vector1, vector2) {
  # Calculate the dot product of the two vectors
  dot_product <- sum(vector1 * vector2)
  
  # Calculate the magnitudes (Euclidean norms) of the vectors
  norm1 <- sqrt(sum(vector1^2))
  norm2 <- sqrt(sum(vector2^2))
  
  # Compute the cosine similarity
  cosine_similarity <- dot_product / (norm1 * norm2)
  
  # Handle numerical stability issues: ensure the cosine similarity is within the valid range [-1, 1]
  cosine_similarity <- min(max(cosine_similarity, -1), 1)
  
  # Calculate the angular distance (in radians)
  angular_distance <- acos(cosine_similarity)
  
  return(angular_distance)
}


#MORFO -> momento d'inerzia
#HISTO + INTENSITY -> 


  
  
  