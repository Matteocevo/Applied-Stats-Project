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


df1 = read.csv('DB AIRC Retro Clinic 12_23.csv',sep=";")
df2 = read.xlsx('DB AIRC Retro 1 Lesion 12_23.xlsx')
dim(df1)
dim(df2)
sum(is.na(df1)) 
sum(is.na(df2))#no variables NA

attach(df2)
df2=df2[,-which(!names(df2) %in% c('MORPHOLOGICAL_Volume(IBSI:RNU0)',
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
plot(df2[,26:36])

df1= df1[-1,]
df2= cbind(df2, df1$X.21,df1$X.16,df1$X.4, df1$X.5, df1$X.6,df1$X.23,df1$X.11)
names(df2)[names(df2) == "df1$X.21"] <- "morte"; #0: Vivo     1:morto
names(df2)[names(df2) == "df1$X.16"] <- "chemio preoperatoria";#0: No  1:si
names(df2)[names(df2) == "df1$X.4"] <- "stadio T"; #0: stadio T1-2   1: stadio T3 o T4
names(df2)[names(df2) == "df1$X.5"] <- "stadio N"; #0: stadio N0     1: stadio N+
names(df2)[names(df2) == "df1$X.6"] <- "sede primitivo"; #1: colon destro  2: colon sinistro  3: retto
names(df2)[names(df2) == "df1$X.23"] <- "recidiva";  # 0: No    1:si
names(df2)[names(df2) == "df1$X.11"] <- "numero metastasi";  #una: 1 metastasi   due_tre: 2-3 metastasi    quattro_nove: 4-9 metastasi   10+: >9 metastasi



dfalive=df2[df2$"morte"==0,] #vivi
dfdead=df2[df2$"morte"==1,] #morti 

df2$`numero metastasi`<- ifelse(df2$`numero metastasi` == 'una', 1, df2$`numero metastasi`)
df2$`numero metastasi`<- ifelse(df2$`numero metastasi` == 'due_tre', 2, df2$`numero metastasi`)
df2$`numero metastasi`<- ifelse(df2$`numero metastasi` == 'quattro_nove', 3, df2$`numero metastasi`)
df2$`numero metastasi`<- ifelse(df2$`numero metastasi` == '10+', 4, df2$`numero metastasi`)

df2 <- as.data.frame(lapply(df2,as.numeric))
str(df2)
summary(df2)

dfalive <- as.data.frame(lapply(dfalive,as.numeric))
str(dfalive)
summary(dfalive)

dfdead <- as.data.frame(lapply(dfdead,as.numeric))
str(dfdead)
summary(dfdead)

#try to see if volume is distributed normally
shapiro.test(dfalive$'MORPHOLOGICAL_Volume.IBSI.RNU0.')#no normality
shapiro.test(dfdead$'MORPHOLOGICAL_Volume.IBSI.RNU0.')#no normality 

#histograms of morphological variables
par(mfrow=c(2, 3))
for( i in 1:5){
  hist(dfalive[,i])
}

par(mfrow=c(2, 3))
for( i in 1:5){
  hist(dfdead[,i])
}

attach(df2)



# sezione fatta da alice --------------------------------------------------


# MANOVA (morphological variables) ----------------------------------------

## CHEMIOTHERAPY -----


## Variables: (p = 5)
# Groups: (g=2) --> chemio o no chemio 
n_sichemio = df2[chemio.preoperatoria==1,] #216
n_nochemio=df2[chemio.preoperatoria==0,] #90
fact <- factor(chemio.preoperatoria, labels=c('si_chemio','no_chemio'))
var_of_interest=df2[,1:5]#variables

indici_ordinati <- order(df2$chemio.preoperatoria)
# Riordino del dataframe utilizzando gli indici ordinati
df2 <- df2[indici_ordinati, ]
### Data exploration
col1 <- rep("blue", 90)
col2 <- rep("red", 216)
colore <- c(col1, col2)
pairs(var_of_interest, col = colore,pch=16)
i1 <- which(fact=='si_chemio')
i2 <- which(fact=='no_chemio')

par(mfrow=c(1,2))
boxplot(scale(var_of_interest[i1,]), main='chemio',     ylim=c(-5,5), col = rainbow(5))
boxplot(scale(var_of_interest[i2,]), main='no_chemio', ylim=c(-5,5), col = rainbow(5))

par(mfrow=c(2,3))
boxplot(scale(var_of_interest[,1])~fact, main='morpho vol', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,2])~fact, main='morfo surface to vol', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,3])~fact, main='compactness', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,4])~fact, main='centre of mass shift', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,5])~fact, main='integrated intensity', ylim=c(-5,5), col = rainbow(2))

n1 <- length(i1)
n2 <- length(i2)
n  <- n1 + n2
g  <- length(levels(fact))
p  <- 5
### Verify the assumptions:
#1)normality
Ps <- NULL
for(i in 1:g) {
  mvn.test <- mvn(data = df2[get(paste('i',i, sep='')), 1:5])
  Ps <- c(Ps, mvn.test$multivariateNormality$`p value`)
}#???????????????????????????????????????????????
Ps

#2) same covariance structure (= same covariance matrix Sigma)
S  <-  cov(var_of_interest)
S1 <-  cov(var_of_interest[i1,])
S2 <-  cov(var_of_interest[i2,])
# Qualitatively:heatmap on the covariance matrices
par(mfrow=c(1,2))
image(S1, col=heat.colors(100),main='Cov. S1', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
image(S2, col=heat.colors(100),main='Cov. S2', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
par(mfrow=c(1,1))

#manova: 
fit <- manova(as.matrix(var_of_interest) ~ fact)
summary.manova(fit)#Reject the test at level 0.01 --> stat evidence to say that 
#the factor chemio has an effect on the mean morphological features 



##RECIDIVA -----

## Variables: (p = 5)
# Groups: (g=2) --> recidiva o no recidiva
n_sirec = df2[recidiva==1,] #238
n_norec=df2[recidiva==0,] #72
fact <- factor(recidiva, labels=c('si_rec','no_rec'))
var_of_interest=df2[,1:5]#variables

### Data exploration

indici_ordinati <- order(df2$recidiva)
# Riordino del dataframe utilizzando gli indici ordinati
df2 <- df2[indici_ordinati, ]
### Data exploration
col1 <- rep("blue", 72)
col2 <- rep("red", 238)
colore <- c(col1, col2)
pairs(var_of_interest, col = colore,pch=16)
i1 <- which(fact=='si_rec')
i2 <- which(fact=='no_rec')

par(mfrow=c(1,2))
boxplot(scale(var_of_interest[i1,]), main='recidiva',     ylim=c(-5,5), col = rainbow(5))
boxplot(scale(var_of_interest[i2,]), main='no_recidiva',  ylim=c(-5,5), col = rainbow(5))

par(mfrow=c(2,3))
boxplot(scale(var_of_interest[,1])~fact, main='morpho vol', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,2])~fact, main='morfo surface to vol', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,3])~fact, main='compactness', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,4])~fact, main='centre of mass shift', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,5])~fact, main='integrated intensity', ylim=c(-5,5), col = rainbow(2))

n1 <- length(i1)
n2 <- length(i2)
n  <- n1 + n2
g  <- length(levels(fact))
p  <- 5
### Verify the assumptions:
#1)normality
Ps <- NULL
for(i in 1:g) {
  mvn.test <- mvn(data = df2[get(paste('i',i, sep='')), 1:5])
  Ps <- c(Ps, mvn.test$multivariateNormality$`p value`)
}#???????????????????????????????????????????????
Ps

#2) same covariance structure (= same covariance matrix Sigma)
S  <-  cov(var_of_interest)
S1 <-  cov(var_of_interest[i1,])
S2 <-  cov(var_of_interest[i2,])
# Qualitatively:heatmap on the covariance matrices
par(mfrow=c(1,2))
image(S1, col=heat.colors(100),main='Cov. S1', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
image(S2, col=heat.colors(100),main='Cov. S2', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
par(mfrow=c(1,1))

#manova: 
fit <- manova(as.matrix(var_of_interest) ~ fact)
summary.manova(fit)
#do not reject--> stat evidence to say that 
#the factor recidiva has an effect on the mean intensity features at a level of 0.001


##STADIO T -----

## Variables: (p = 5)
# Groups: (g=2) --> stadio T1_T2 o superiore
n_T1_T2 = df2[df2$stadio.T==1,] #267
n_sup=df2[df2$stadio.T==0,]#58
fact <- factor(stadio.T, labels=c('T1_T2','sup'))
var_of_interest=df2[,1:5]#variables

### Data exploration

indici_ordinati <- order(df2$stadio.T)
# Riordino del dataframe utilizzando gli indici ordinati
df2 <- df2[indici_ordinati, ]

col1 <- rep("blue", 58)
col2 <- rep("red", 267)
colore <- c(col1, col2)
pairs(var_of_interest, col = colore,pch=16)
i1 <- which(fact=='T1_T2')
i2 <- which(fact=='sup')

par(mfrow=c(1,2))
boxplot(scale(var_of_interest[i1,]), main='T1_T2',     ylim=c(-5,5), col = rainbow(5))
boxplot(scale(var_of_interest[i2,]), main='stadio superiore',  ylim=c(-5,5), col = rainbow(5))

par(mfrow=c(2,3))
boxplot(scale(var_of_interest[,1])~fact, main='morpho vol', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,2])~fact, main='morfo surface to vol', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,3])~fact, main='compactness', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,4])~fact, main='centre of mass shift', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,5])~fact, main='integrated intensity', ylim=c(-5,5), col = rainbow(2))

n1 <- length(i1)
n2 <- length(i2)
n  <- n1 + n2
g  <- length(levels(fact))
p  <- 5
### Verify the assumptions:
#1)normality
Ps <- NULL
for(i in 1:g) {
  mvn.test <- mvn(data = df2[get(paste('i',i, sep='')), 1:5])
  Ps <- c(Ps, mvn.test$multivariateNormality$`p value`)
}#???????????????????????????????????????????????
Ps

#2) same covariance structure (= same covariance matrix Sigma)
S  <-  cov(var_of_interest)
S1 <-  cov(var_of_interest[i1,])
S2 <-  cov(var_of_interest[i2,])
# Qualitatively:heatmap on the covariance matrices
par(mfrow=c(1,2))
image(S1, col=heat.colors(100),main='Cov. S1', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
image(S2, col=heat.colors(100),main='Cov. S2', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
par(mfrow=c(1,1))

#manova: 
fit <- manova(as.matrix(var_of_interest) ~ fact) 
summary.manova(fit)
#DON'T REJECT the test  --> no stat evidence to say that 
#the factor stadio T has an effect on the mean morphological features 


##STADIO N -----

## Variables: (p = 5)
# Groups: (g=2) --> stadio N0 o N+
n_N0 = df2[df2$stadio.N==1,] #217
n_Npiu=df2[df2$stadio.N==0,] #107
fact <- factor(stadio.N, labels=c('N0','N+'))
var_of_interest=df2[,1:5]#variables

### Data exploration
indici_ordinati <- order(df2$stadio.N)
# Riordino del dataframe utilizzando gli indici ordinati
df2 <- df2[indici_ordinati, ]

col1 <- rep("blue", 107)
col2 <- rep("red", 217)
colore <- c(col1, col2)
pairs(var_of_interest, col = colore,pch=16)
i1 <- which(fact=='N0')
i2 <- which(fact=='N+')

par(mfrow=c(1,2))
boxplot(scale(var_of_interest[i1,]), main='N0',     ylim=c(-5,5), col = rainbow(5))
boxplot(scale(var_of_interest[i2,]), main='N+',  ylim=c(-5,5), col = rainbow(5))

par(mfrow=c(2,3))
boxplot(scale(var_of_interest[,1])~fact, main='morpho vol', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,2])~fact, main='morfo surface to vol', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,3])~fact, main='compactness', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,4])~fact, main='centre of mass shift', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,5])~fact, main='integrated intensity', ylim=c(-5,5), col = rainbow(2))

n1 <- length(i1)
n2 <- length(i2)
n  <- n1 + n2
g  <- length(levels(fact))
p  <- 5
### Verify the assumptions:
#1)normality
Ps <- NULL
for(i in 1:g) {
  mvn.test <- mvn(data = df2[get(paste('i',i, sep='')), 1:5])
  Ps <- c(Ps, mvn.test$multivariateNormality$`p value`)
}#???????????????????????????????????????????????
Ps

#2) same covariance structure (= same covariance matrix Sigma)
S  <-  cov(var_of_interest)
S1 <-  cov(var_of_interest[i1,])
S2 <-  cov(var_of_interest[i2,])
# Qualitatively:heatmap on the covariance matrices
par(mfrow=c(1,2))
image(S1, col=heat.colors(100),main='Cov. S1', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
image(S2, col=heat.colors(100),main='Cov. S2', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
par(mfrow=c(1,1))

#manova: 
fit <- manova(as.matrix(var_of_interest) ~ fact)
summary.manova(fit)
#DON'T REJECT the test --> no stat evidence to say that 
#the factor stadio N has an effect on the mean morphological features 



##SEDE INIZIALE ------

## Variables: (p = 5)
# Groups: (g=3) 
n_sede1 = df2[df2$sede.primitivo==1,] #75
n_sede2=df2[df2$sede.primitivo==2,] #154
n_sede3=df2[df2$sede.primitivo==3,] #89
fact <- factor(sede.primitivo, labels=c('sede1','sede2', 'sede3'))
var_of_interest=df2[,1:5]#variables

### Data exploration

indici_ordinati <- order(df2$sede.primitivo)
# Riordino del dataframe utilizzando gli indici ordinati
df2 <- df2[indici_ordinati, ]

col1 <- rep("blue", 75)
col2 <- rep("red", 154)
col3 <- rep("green", 89)

colore <- c(col1, col2,col3)
pairs(var_of_interest, col = colore,pch=16)
i1 <- which(fact=='sede1')
i2 <- which(fact=='sede2')
i3 <- which(fact=='sede3')

par(mfrow=c(1,3))
boxplot(scale(var_of_interest[i1,]), main='sede1',     ylim=c(-5,5), col = rainbow(5))
boxplot(scale(var_of_interest[i2,]), main='sede2',  ylim=c(-5,5), col = rainbow(5))
boxplot(scale(var_of_interest[i3,]), main='sede3',  ylim=c(-5,5), col = rainbow(5))

par(mfrow=c(2,3))
boxplot(scale(var_of_interest[,1])~fact, main='morpho vol', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,2])~fact, main='morfo surface to vol', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,3])~fact, main='compactness', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,4])~fact, main='centre of mass shift', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,5])~fact, main='integrated intensity', ylim=c(-5,5), col = rainbow(2))

n1 <- length(i1)
n2 <- length(i2)
n3 <- length(i3)
n  <- n1 + n2 + n3
g  <- length(levels(fact))
p  <- 5
### Verify the assumptions:
#1)normality
Ps <- NULL
for(i in 1:g) {
  mvn.test <- mvn(data = df2[get(paste('i',i, sep='')), 1:5])
  Ps <- c(Ps, mvn.test$multivariateNormality$`p value`)
}#???????????????????????????????????????????????
Ps

#2) same covariance structure (= same covariance matrix Sigma)
S  <-  cov(var_of_interest)
S1 <-  cov(var_of_interest[i1,])
S2 <-  cov(var_of_interest[i2,])
S3 <-  cov(var_of_interest[i3,])

# Qualitatively:heatmap on the covariance matrices
par(mfrow=c(1,3))
image(S1, col=heat.colors(100),main='Cov. S1', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
image(S2, col=heat.colors(100),main='Cov. S2', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
image(S3, col=heat.colors(100),main='Cov. S3', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))

par(mfrow=c(1,1))

#manova: 
fit <- manova(as.matrix(var_of_interest) ~ fact)
summary.manova(fit)
#DON'T REJECT the test  --> no stat evidence to say that 
#the factor inital position has an effect on the mean morphological features 


##NUM MET ------

## Variables: (p = 5)
# Groups: (g=4) 
n_1 = df2[df2$numero.metastasi==1,] #68
n_2_3=df2[df2$numero.metastasi==2,] #86
n_4_9=df2[df2$numero.metastasi==3,] #101
n_10_opiu=df2[df2$numero.metastasi==4,] #51
fact <- factor(df2$numero.metastasi, labels=c('una','due_tre', 'quattro_nove','dieci+'))
var_of_interest=df2[,1:5]#variables

### Data exploration
indici_ordinati <- order(df2$numero.metastasi)
# Riordino del dataframe utilizzando gli indici ordinati
df2 <- df2[indici_ordinati, ]

col1 <- rep("blue", 68)
col2 <- rep("red", 86)
col3 <- rep("green", 101)
col4 <- rep("orange", 51)

i1 <- which(fact=='una')
i2 <- which(fact=='due_tre')
i3 <- which(fact=='quattro_nove')
i4 <- which(fact=='dieci+')

par(mfrow=c(1,4))
boxplot(scale(var_of_interest[i1,]), main='una met',     ylim=c(-5,5), col = rainbow(5))
boxplot(scale(var_of_interest[i2,]), main='2-3 met',  ylim=c(-5,5), col = rainbow(5))
boxplot(scale(var_of_interest[i3,]), main='4-9 met',  ylim=c(-5,5), col = rainbow(5))
boxplot(scale(var_of_interest[i4,]), main='10+ met',     ylim=c(-5,5), col = rainbow(5))

par(mfrow=c(2,3))
boxplot(scale(var_of_interest[,1])~fact, main='morpho vol', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,2])~fact, main='morfo surface to vol', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,3])~fact, main='compactness', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,4])~fact, main='centre of mass shift', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,5])~fact, main='integrated intensity', ylim=c(-5,5), col = rainbow(2))

n1 <- length(i1)
n2 <- length(i2)
n3 <- length(i3)
n4 <- length(i4)
n  <- n1 + n2 + n3 +n4
g  <- length(levels(fact))
p  <- 5
### Verify the assumptions:
#1)normality
Ps <- NULL
for(i in 1:g) {
  mvn.test <- mvn(data = df2[get(paste('i',i, sep='')), 1:5])
  Ps <- c(Ps, mvn.test$multivariateNormality$`p value`)
}#???????????????????????????????????????????????
Ps

#2) same covariance structure (= same covariance matrix Sigma)
S  <-  cov(var_of_interest)
S1 <-  cov(var_of_interest[i1,])
S2 <-  cov(var_of_interest[i2,])
S3 <-  cov(var_of_interest[i3,])
S4 <-  cov(var_of_interest[i4,])

# Qualitatively:heatmap on the covariance matrices
par(mfrow=c(1,4))
image(S1, col=heat.colors(100),main='Cov. S1', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
image(S2, col=heat.colors(100),main='Cov. S2', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
image(S3, col=heat.colors(100),main='Cov. S3', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
image(S4, col=heat.colors(100),main='Cov. S3', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))

par(mfrow=c(1,1))

#manova: 
fit <- manova(as.matrix(var_of_interest) ~ fact)
summary.manova(fit)
#DON'T REJECT the test  --> no stat evidence to say that 
#the factor num met has an effect on the mean morphological features 




# MANOVA (intensity variables) --------------------------------------------

##CHEMIO ----
## Variables: (p = 12)
# Groups: (g=2) --> chemio o no chemio 
n_sichemio = df2[chemio.preoperatoria==1,] #216
n_nochemio=df2[chemio.preoperatoria==0,] #90
fact <- factor(chemio.preoperatoria, labels=c('si_chemio','no_chemio'))
var_of_interest=df2[,6:17]#variables

indici_ordinati <- order(df2$chemio.preoperatoria)
df2 <- df2[indici_ordinati, ]

### Data exploration
col1 <- rep("blue", 90)
col2 <- rep("red", 216)
colore <- c(col1, col2)
pairs(var_of_interest, col = colore,pch=16)
i1 <- which(fact=='si_chemio')
i2 <- which(fact=='no_chemio')

par(mfrow=c(1,2))
boxplot(scale(var_of_interest[i1,]), main='chemio',     ylim=c(-5,5), col = rainbow(5))
boxplot(scale(var_of_interest[i2,]), main='no_chemio', ylim=c(-5,5), col = rainbow(5))


n1 <- length(i1)
n2 <- length(i2)
n  <- n1 + n2
g  <- length(levels(fact))
p  <- 12
### Verify the assumptions:
#1)normality
Ps <- NULL
for(i in 1:g) {
  mvn.test <- mvn(data = df2[get(paste('i',i, sep='')), 1:5])
  Ps <- c(Ps, mvn.test$multivariateNormality$`p value`)
}#???????????????????????????????????????????????
Ps

#2) same covariance structure (= same covariance matrix Sigma)
S  <-  cov(var_of_interest)
S1 <-  cov(var_of_interest[i1,])
S2 <-  cov(var_of_interest[i2,])
# Qualitatively:heatmap on the covariance matrices
par(mfrow=c(1,2))
image(S1, col=heat.colors(100),main='Cov. S1', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
image(S2, col=heat.colors(100),main='Cov. S2', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
par(mfrow=c(1,1))

#manova: 
fit <- manova(as.matrix(var_of_interest[1:7]) ~ fact)
summary.manova(fit)

fit <- manova(as.matrix(var_of_interest[8:12]) ~ fact)
summary.manova(fit)
#do not reject--> stat evidence to say that 
#the factor chemio has an effect on the mean intensity features at a level of 0.1


##RECIDIVA ----

## Variables: (p = 12)
# Groups: (g=2) --> recidiva o no recidiva
n_sirec = df2[recidiva==1,] #238
n_norec=df2[recidiva==0,] #72
fact <- factor(recidiva, labels=c('si_rec','no_rec'))
var_of_interest=df2[,6:17]#variables

### Data exploration

indici_ordinati <- order(df2$recidiva)
# Riordino del dataframe utilizzando gli indici ordinati
df2 <- df2[indici_ordinati, ]
### Data exploration
col1 <- rep("blue", 72)
col2 <- rep("red", 238)
colore <- c(col1, col2)
pairs(var_of_interest, col = colore,pch=16)
i1 <- which(fact=='si_rec')
i2 <- which(fact=='no_rec')

par(mfrow=c(1,2))
boxplot(scale(var_of_interest[i1,]), main='recidiva',     ylim=c(-5,5), col = rainbow(5))
boxplot(scale(var_of_interest[i2,]), main='no_recidiva',  ylim=c(-5,5), col = rainbow(5))


n1 <- length(i1)
n2 <- length(i2)
n  <- n1 + n2
g  <- length(levels(fact))
p  <- 12
### Verify the assumptions:
#1)normality
Ps <- NULL
for(i in 1:g) {
  mvn.test <- mvn(data = df2[get(paste('i',i, sep='')), 1:5])
  Ps <- c(Ps, mvn.test$multivariateNormality$`p value`)
}#???????????????????????????????????????????????
Ps

#2) same covariance structure (= same covariance matrix Sigma)
S  <-  cov(var_of_interest)
S1 <-  cov(var_of_interest[i1,])
S2 <-  cov(var_of_interest[i2,])
# Qualitatively:heatmap on the covariance matrices
par(mfrow=c(1,2))
image(S1, col=heat.colors(100),main='Cov. S1', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
image(S2, col=heat.colors(100),main='Cov. S2', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
par(mfrow=c(1,1))

#manova: 
fit <- manova(as.matrix(var_of_interest[1:7]) ~ fact)
summary.manova(fit)
fit <- manova(as.matrix(var_of_interest[8:12]) ~ fact)
summary.manova(fit)
#Reject--> no stat evidence to say that 
#the factor recidiva has an effect on the mean intensity features 


##STADIO T -----

## Variables: (p = 12)
# Groups: (g=2) --> stadio T1_T2 o superiore
n_T1_T2 = df2[df2$stadio.T==1,] #267
n_sup=df2[df2$stadio.T==0,]#58
fact <- factor(stadio.T, labels=c('T1_T2','sup'))
var_of_interest=df2[,6:17]#variables

### Data exploration

indici_ordinati <- order(df2$stadio.T)
# Riordino del dataframe utilizzando gli indici ordinati
df2 <- df2[indici_ordinati, ]

col1 <- rep("blue", 58)
col2 <- rep("red", 267)
colore <- c(col1, col2)
pairs(var_of_interest, col = colore,pch=16)
i1 <- which(fact=='T1_T2')
i2 <- which(fact=='sup')

par(mfrow=c(1,2))
boxplot(scale(var_of_interest[i1,]), main='T1_T2',     ylim=c(-5,5), col = rainbow(5))
boxplot(scale(var_of_interest[i2,]), main='stadio superiore',  ylim=c(-5,5), col = rainbow(5))

par(mfrow=c(2,3))
boxplot(scale(var_of_interest[,1])~fact, main='morpho vol', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,2])~fact, main='morfo surface to vol', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,3])~fact, main='compactness', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,4])~fact, main='centre of mass shift', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,5])~fact, main='integrated intensity', ylim=c(-5,5), col = rainbow(2))

n1 <- length(i1)
n2 <- length(i2)
n  <- n1 + n2
g  <- length(levels(fact))
p  <- 12
### Verify the assumptions:
#1)normality
Ps <- NULL
for(i in 1:g) {
  mvn.test <- mvn(data = df2[get(paste('i',i, sep='')), 1:5])
  Ps <- c(Ps, mvn.test$multivariateNormality$`p value`)
}#???????????????????????????????????????????????
Ps

#2) same covariance structure (= same covariance matrix Sigma)
S  <-  cov(var_of_interest)
S1 <-  cov(var_of_interest[i1,])
S2 <-  cov(var_of_interest[i2,])
# Qualitatively:heatmap on the covariance matrices
par(mfrow=c(1,2))
image(S1, col=heat.colors(100),main='Cov. S1', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
image(S2, col=heat.colors(100),main='Cov. S2', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
par(mfrow=c(1,1))

#manova: 
fit <- manova(as.matrix(var_of_interest[1:7]) ~ fact)
summary.manova(fit)
fit <- manova(as.matrix(var_of_interest[8:12]) ~ fact)
summary.manova(fit)
#DON'T REJECT the test  --> no stat evidence to say that 
#the factor stadio T has an effect on the mean intensity features 


##STADIO N -----

## Variables: (p = 5)
# Groups: (g=2) --> stadio N0 o N+
n_N0 = df2[df2$stadio.N==1,] #217
n_Npiu=df2[df2$stadio.N==0,] #107
fact <- factor(stadio.N, labels=c('N0','N+'))
var_of_interest=df2[,6:17]#variables

### Data exploration
indici_ordinati <- order(df2$stadio.N)
# Riordino del dataframe utilizzando gli indici ordinati
df2 <- df2[indici_ordinati, ]

col1 <- rep("blue", 107)
col2 <- rep("red", 217)
colore <- c(col1, col2)
pairs(var_of_interest, col = colore,pch=16)
i1 <- which(fact=='N0')
i2 <- which(fact=='N+')

par(mfrow=c(1,2))
boxplot(scale(var_of_interest[i1,]), main='N0',     ylim=c(-5,5), col = rainbow(5))
boxplot(scale(var_of_interest[i2,]), main='N+',  ylim=c(-5,5), col = rainbow(5))

par(mfrow=c(2,3))
boxplot(scale(var_of_interest[,1])~fact, main='morpho vol', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,2])~fact, main='morfo surface to vol', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,3])~fact, main='compactness', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,4])~fact, main='centre of mass shift', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,5])~fact, main='integrated intensity', ylim=c(-5,5), col = rainbow(2))

n1 <- length(i1)
n2 <- length(i2)
n  <- n1 + n2
g  <- length(levels(fact))
p  <- 12
### Verify the assumptions:
#1)normality
Ps <- NULL
for(i in 1:g) {
  mvn.test <- mvn(data = df2[get(paste('i',i, sep='')), 1:5])
  Ps <- c(Ps, mvn.test$multivariateNormality$`p value`)
}#???????????????????????????????????????????????
Ps

#2) same covariance structure (= same covariance matrix Sigma)
S  <-  cov(var_of_interest)
S1 <-  cov(var_of_interest[i1,])
S2 <-  cov(var_of_interest[i2,])
# Qualitatively:heatmap on the covariance matrices
par(mfrow=c(1,2))
image(S1, col=heat.colors(100),main='Cov. S1', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
image(S2, col=heat.colors(100),main='Cov. S2', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
par(mfrow=c(1,1))

#manova: 
fit <- manova(as.matrix(var_of_interest[1:7]) ~ fact)
summary.manova(fit)
fit <- manova(as.matrix(var_of_interest[8:12]) ~ fact)
summary.manova(fit)
#DON'T REJECT the test  --> no stat evidence to say that 
#the factor stadio N has an effect on the mean intensity features 


##SEDE INIZIALE ------

## Variables: (p = 12)
# Groups: (g=3) 
n_sede1 = df2[df2$sede.primitivo==1,] #75
n_sede2=df2[df2$sede.primitivo==2,] #154
n_sede3=df2[df2$sede.primitivo==3,] #89
fact <- factor(sede.primitivo, labels=c('sede1','sede2', 'sede3'))
var_of_interest=df2[,6:17]#variables

### Data exploration

indici_ordinati <- order(df2$sede.primitivo)
# Riordino del dataframe utilizzando gli indici ordinati
df2 <- df2[indici_ordinati, ]

col1 <- rep("blue", 75)
col2 <- rep("red", 154)
col3 <- rep("green", 89)

colore <- c(col1, col2,col3)
pairs(var_of_interest, col = colore,pch=16)
i1 <- which(fact=='sede1')
i2 <- which(fact=='sede2')
i3 <- which(fact=='sede3')

par(mfrow=c(1,3))
boxplot(scale(var_of_interest[i1,]), main='sede1',     ylim=c(-5,5), col = rainbow(5))
boxplot(scale(var_of_interest[i2,]), main='sede2',  ylim=c(-5,5), col = rainbow(5))
boxplot(scale(var_of_interest[i3,]), main='sede3',  ylim=c(-5,5), col = rainbow(5))

par(mfrow=c(2,3))
boxplot(scale(var_of_interest[,1])~fact, main='morpho vol', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,2])~fact, main='morfo surface to vol', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,3])~fact, main='compactness', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,4])~fact, main='centre of mass shift', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,5])~fact, main='integrated intensity', ylim=c(-5,5), col = rainbow(2))

n1 <- length(i1)
n2 <- length(i2)
n3 <- length(i3)
n  <- n1 + n2 + n3
g  <- length(levels(fact))
p  <- 12
### Verify the assumptions:
#1)normality
Ps <- NULL
for(i in 1:g) {
  mvn.test <- mvn(data = df2[get(paste('i',i, sep='')), 1:5])
  Ps <- c(Ps, mvn.test$multivariateNormality$`p value`)
}#???????????????????????????????????????????????
Ps

#2) same covariance structure (= same covariance matrix Sigma)
S  <-  cov(var_of_interest)
S1 <-  cov(var_of_interest[i1,])
S2 <-  cov(var_of_interest[i2,])
S3 <-  cov(var_of_interest[i3,])

# Qualitatively:heatmap on the covariance matrices
par(mfrow=c(1,3))
image(S1, col=heat.colors(100),main='Cov. S1', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
image(S2, col=heat.colors(100),main='Cov. S2', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
image(S3, col=heat.colors(100),main='Cov. S3', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))

par(mfrow=c(1,1))

#manova: 
fit <- manova(as.matrix(var_of_interest[1:7]) ~ fact)
summary.manova(fit)
fit <- manova(as.matrix(var_of_interest[8:12]) ~ fact)
summary.manova(fit)
# REJECT the test  --> no stat evidence to say that 
#the factor sede iniziale has an effect on the mean intensity features at level 0.001



##NUM MET ------

## Variables: (p = 12)
# Groups: (g=4) 
n_1 = df2[df2$numero.metastasi==1,] #68
n_2_3=df2[df2$numero.metastasi==2,] #86
n_4_9=df2[df2$numero.metastasi==3,] #101
n_10_opiu=df2[df2$numero.metastasi==4,] #51
fact <- factor(df2$numero.metastasi, labels=c('una','due_tre', 'quattro_nove','dieci+'))
var_of_interest=df2[,6:17]#variables

### Data exploration
indici_ordinati <- order(df2$numero.metastasi)
# Riordino del dataframe utilizzando gli indici ordinati
df2 <- df2[indici_ordinati, ]

col1 <- rep("blue", 68)
col2 <- rep("red", 86)
col3 <- rep("green", 101)
col4 <- rep("orange", 51)

i1 <- which(fact=='una')
i2 <- which(fact=='due_tre')
i3 <- which(fact=='quattro_nove')
i4 <- which(fact=='dieci+')

par(mfrow=c(1,4))
boxplot(scale(var_of_interest[i1,]), main='una met',     ylim=c(-5,5), col = rainbow(5))
boxplot(scale(var_of_interest[i2,]), main='2-3 met',  ylim=c(-5,5), col = rainbow(5))
boxplot(scale(var_of_interest[i3,]), main='4-9 met',  ylim=c(-5,5), col = rainbow(5))
boxplot(scale(var_of_interest[i4,]), main='10+ met',     ylim=c(-5,5), col = rainbow(5))

par(mfrow=c(2,3))
boxplot(scale(var_of_interest[,1])~fact, main='morpho vol', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,2])~fact, main='morfo surface to vol', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,3])~fact, main='compactness', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,4])~fact, main='centre of mass shift', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,5])~fact, main='integrated intensity', ylim=c(-5,5), col = rainbow(2))

n1 <- length(i1)
n2 <- length(i2)
n3 <- length(i3)
n4 <- length(i4)
n  <- n1 + n2 + n3 +n4
g  <- length(levels(fact))
p  <- 5
### Verify the assumptions:
#1)normality
Ps <- NULL
for(i in 1:g) {
  mvn.test <- mvn(data = df2[get(paste('i',i, sep='')), 1:5])
  Ps <- c(Ps, mvn.test$multivariateNormality$`p value`)
}#???????????????????????????????????????????????
Ps

#2) same covariance structure (= same covariance matrix Sigma)
S  <-  cov(var_of_interest)
S1 <-  cov(var_of_interest[i1,])
S2 <-  cov(var_of_interest[i2,])
S3 <-  cov(var_of_interest[i3,])
S4 <-  cov(var_of_interest[i4,])

# Qualitatively:heatmap on the covariance matrices
par(mfrow=c(1,4))
image(S1, col=heat.colors(100),main='Cov. S1', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
image(S2, col=heat.colors(100),main='Cov. S2', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
image(S3, col=heat.colors(100),main='Cov. S3', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
image(S4, col=heat.colors(100),main='Cov. S3', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))

par(mfrow=c(1,1))

#manova: 
fit <- manova(as.matrix(var_of_interest[1:7]) ~ fact)
summary.manova(fit)
fit <- manova(as.matrix(var_of_interest[8:12]) ~ fact)
summary.manova(fit)
#DON'T REJECT the test  --> no stat evidence to say that 
#the factor numero metastasi has an effect on the mean intensity features 


# sezione fatta da sara ---------------------------------------------------


# MANOVA (GLCM variables) ----
## CHEMIO -----------------------------------------------------------------------------
#ELIMINO DAL MIO DATASET LE OSSERVAZIONI IN  CUI CHEMIO è NA
df_chemio <- df2[complete.cases(df2$chemio.preoperatoria), ]
## Variables: (p = 5)
# Groups: (g=2) --> chemio o no chemio 
n_sichemio = df_chemio[chemio.preoperatoria ==1,] #11
n_nochemio=df_chemio[chemio.preoperatoria==0,] #181
attach (df_chemio)
fact <- factor(chemio.preoperatoria, labels=c("si_chemio","no_chemio"))

### Data exploration

# Ordinare il dataset in base alla variabile di interesse
df_chemio <- df_chemio[order(df_chemio$chemio.preoperatoria), ]
var_of_interest=df_chemio[,18:22]#variables

col1<- rep("blue",181)
col2<-rep("red",11)
colore <-c(col1,col2)

pairs(var_of_interest, col= colore, pch=16)
i1 <- which(fact=='si_chemio')
i2 <- which(fact=='no_chemio')

par(mfrow=c(1,2))
boxplot(scale(var_of_interest[i1,]), main='chemio',     ylim=c(-5,5), col = rainbow(5))
boxplot(scale(var_of_interest[i2,]), main='no_chemio', ylim=c(-5,5), col = rainbow(5))

par(mfrow=c(2,3))
boxplot(scale(var_of_interest[,1])~fact, main='joint maximum glcm', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,2])~fact, main='difference average glcm', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,3])~fact, main='normalised inverse difference glcm', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,4])~fact, main='correlation glcm', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,5])~fact, main='cluster shade glcm', ylim=c(-5,5), col = rainbow(2))

n1 <- length(i1)
n2 <- length(i2)
n  <- n1 + n2
g  <- length(levels(fact))
p  <- 5
### Verify the assumptions:
#1)normality
Ps <- NULL
for(i in 1:g) {
  mvn.test <- mvn(data = df_chemio[get(paste('i',i, sep='')), 18:22])
  Ps <- c(Ps, mvn.test$multivariateNormality$p value)
}#???????????????????????????????????????????????
Ps
#2) same covariance structure (= same covariance matrix Sigma)
S  <-  cov(var_of_interest)
S1 <-  cov(var_of_interest[i1,])
S2 <-  cov(var_of_interest[i2,])
# Qualitatively:heatmap on the covariance matrices
par(mfrow=c(1,2))
image(S1, col=heat.colors(100),main='Cov. S1', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
image(S2, col=heat.colors(100),main='Cov. S2', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
par(mfrow=c(1,1))
#REALLY DIFFERENT!!!!!!!!!
#manova: 
fit <- manova(as.matrix(var_of_interest) ~ fact)
summary.manova(fit)



## RECIDIVA -----------------------------------------------------------------
# Groups: (g=2) --> recidiva o no recidiva
#ELIMINO DAL MIO DATASET LE OSSERVAZIONI IN  CUI CHEMIO è NA
df_recidiva <- df2[complete.cases(df2$recidiva), ]
n_sirec = df_recidiva[df_recidiva$recidiva==1,] #234
n_norec=df_recidiva[df_recidiva$recidiva==0,] #68
fact <- factor(df_recidiva$recidiva, labels=c('si_rec','no_rec'))
var_of_interest=df_recidiva[,18:22]#variables
### Data exploration
indici_ordinati <- order(df_recidiva$recidiva)
# Riordino del dataframe utilizzando gli indici ordinati
df_recidiva <- df_recidiva[indici_ordinati, ]
### Data exploration
col1 <- rep("blue", 270)
col2 <- rep("red", 36)
colore <- c(col1, col2)
pairs(var_of_interest, col = colore,pch=16)
i1 <- which(fact=='si_rec')
i2 <- which(fact=='no_rec')

par(mfrow=c(1,2))
boxplot(scale(var_of_interest[i1,]), main='recidiva',     ylim=c(-5,5), col = rainbow(5))
boxplot(scale(var_of_interest[i2,]), main='no_recidiva',  ylim=c(-5,5), col = rainbow(5))
par(mfrow=c(2,3))
boxplot(scale(var_of_interest[,1])~fact, main='joint maximum glcm', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,2])~fact, main='difference average glcm', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,3])~fact, main='normalised inverse difference glcm', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,4])~fact, main='correlation glcm', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,5])~fact, main='cluster shade glcm', ylim=c(-5,5), col = rainbow(2))

n1 <- length(i1)
n2 <- length(i2)
n  <- n1 + n2
g  <- length(levels(fact))
p  <- 5
### Verify the assumptions:
#1)normality
Ps <- NULL
for(i in 1:g) {
  mvn.test <- mvn(data = df2[get(paste('i',i, sep='')), 1:5])
  Ps <- c(Ps, mvn.test$multivariateNormality$`p value`)
}#???????????????????????????????????????????????
Ps

#2) same covariance structure (= same covariance matrix Sigma)
S  <-  cov(var_of_interest)
S1 <-  cov(var_of_interest[i1,])
S2 <-  cov(var_of_interest[i2,])
# Qualitatively:heatmap on the covariance matrices
par(mfrow=c(1,2))
image(S1, col=heat.colors(100),main='Cov. S1', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
image(S2, col=heat.colors(100),main='Cov. S2', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
par(mfrow=c(1,1))
#QUESTE DUE MATRICI SONO UGUALI 
#manova: 
fit <- manova(as.matrix(var_of_interest) ~ fact)
summary.manova(fit) 
#do not reject--> stat evidence to say that 
#the factor recidiva has an effect on the mean intensity features at a level of 0.1


## STADIO T ------------------------------------------
## Variables: (p = 5)
# Groups: (g=2) --> stadio T1_T2 o superiore
#ELIMINO DAL MIO DATASET LE OSSERVAZIONI IN  CUI CHEMIO è NA
dft <- df2[complete.cases(df2$stadio.T), ]
n_T1_T2 = dft[dft$stadio.T==1,] #248
n_sup=dft[dft$stadio.T==0,]#39
fact <- factor(dft$stadio.T, labels=c('T1_T2','sup'))
var_of_interest=dft[,18:22]#variables
### Data exploration
indici_ordinati <- order(dft$stadio.T)
# Riordino del dataframe utilizzando gli indici ordinati
dft <- dft[indici_ordinati, ]
col1 <- rep("blue", 39)
col2 <- rep("red", 248)
colore <- c(col1, col2)
pairs(var_of_interest, col = colore,pch=16)
i1 <- which(fact=='T1_T2')
i2 <- which(fact=='sup')
par(mfrow=c(1,2))
boxplot(scale(var_of_interest[i1,]), main='T1_T2',     ylim=c(-5,5), col = rainbow(5))
boxplot(scale(var_of_interest[i2,]), main='stadio superiore',  ylim=c(-5,5), col = rainbow(5))
par(mfrow=c(2,3))
boxplot(scale(var_of_interest[,1])~fact, main='joint maximum glcm', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,2])~fact, main='difference average glcm', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,3])~fact, main='normalised inverse difference glcm', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,4])~fact, main='correlation glcm', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,5])~fact, main='cluster shade glcm', ylim=c(-5,5), col = rainbow(2))
n1 <- length(i1)
n2 <- length(i2)
n  <- n1 + n2
g  <- length(levels(fact))
p  <- 5
### Verify the assumptions:
#1)normality
Ps <- NULL
for(i in 1:g) {
  mvn.test <- mvn(data = df2[get(paste('i',i, sep='')), 1:5])
  Ps <- c(Ps, mvn.test$multivariateNormality$`p value`)
}#???????????????????????????????????????????????
Ps
#2) same covariance structure (= same covariance matrix Sigma)
S  <-  cov(var_of_interest)
S1 <-  cov(var_of_interest[i1,])
S2 <-  cov(var_of_interest[i2,])
# Qualitatively:heatmap on the covariance matrices
par(mfrow=c(1,2))
image(S1, col=heat.colors(100),main='Cov. S1', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
image(S2, col=heat.colors(100),main='Cov. S2', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
par(mfrow=c(1,1))
#SIMILI MA COMUNQUE DIVERSE
#manova: 
fit <- manova(as.matrix(var_of_interest) ~ fact) 
summary.manova(fit)

## STADIO N ---------------------------------
## Variables: (p = 5)
# Groups: (g=2) --> stadio N0 o N+
#ELIMINO DAL MIO DATASET LE OSSERVAZIONI IN  CUI CHEMIO è NA
dfn <- df2[complete.cases(df2$stadio.N), ]

n_N0 = dfn[dfn$stadio.N==1,] #198
n_Npiu=dfn[dfn$stadio.N==0,] #86
fact <- factor(dfn$stadio.N, labels=c('N0','N+'))
var_of_interest=dfn[,18:22]#variables

### Data exploration
indici_ordinati <- order(dfn$stadio.N)
# Riordino del dataframe utilizzando gli indici ordinati
dfn <- dfn[indici_ordinati, ]
col1 <- rep("blue", 86)
col2 <- rep("red", 198)
colore <- c(col1, col2)
pairs(var_of_interest, col = colore,pch=16)
i1 <- which(fact=='N0')
i2 <- which(fact=='N+')

par(mfrow=c(1,2))
boxplot(scale(var_of_interest[i1,]), main='N0',     ylim=c(-5,5), col = rainbow(5))
boxplot(scale(var_of_interest[i2,]), main='N+',  ylim=c(-5,5), col = rainbow(5))

par(mfrow=c(2,3))
boxplot(scale(var_of_interest[,1])~fact, main='joint maximum glcm', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,2])~fact, main='difference average glcm', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,3])~fact, main='normalised inverse difference glcm', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,4])~fact, main='correlation glcm', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,5])~fact, main='cluster shade glcm', ylim=c(-5,5), col = rainbow(2))

n1 <- length(i1)
n2 <- length(i2)
n  <- n1 + n2
g  <- length(levels(fact))
p  <- 5
### Verify the assumptions:
#1)normality
Ps <- NULL
for(i in 1:g) {
  mvn.test <- mvn(data = df2[get(paste('i',i, sep='')), 1:5])
  Ps <- c(Ps, mvn.test$multivariateNormality$`p value`)
}#???????????????????????????????????????????????
Ps
#2) same covariance structure (= same covariance matrix Sigma)
S  <-  cov(var_of_interest)
S1 <-  cov(var_of_interest[i1,])
S2 <-  cov(var_of_interest[i2,])
# Qualitatively:heatmap on the covariance matrices
par(mfrow=c(1,2))
image(S1, col=heat.colors(100),main='Cov. S1', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
image(S2, col=heat.colors(100),main='Cov. S2', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
par(mfrow=c(1,1))
#manova: 
fit <- manova(as.matrix(var_of_interest) ~ fact)
summary.manova(fit)


## SEDE INIZIALE -------------------------------------
## Variables: (p = 5)
# Groups: (g=3) 
#ELIMINO DAL MIO DATASET LE OSSERVAZIONI IN  CUI CHEMIO è NA
dfsp <- df2[complete.cases(df2$sede.primitivo), ]
n_sede1 = dfsp[dfsp$sede.primitivo==1,] #69
n_sede2=dfsp[dfsp$sede.primitivo==2,] #148
n_sede3=dfsp[dfsp$sede.primitivo==3,] #83
fact <- factor(dfsp$sede.primitivo, labels=c('sede1','sede2', 'sede3'))
var_of_interest=dfsp[,18:22]#variables
### Data exploration
indici_ordinati <- order(dfsp$sede.primitivo)
# Riordino del dataframe utilizzando gli indici ordinati
dfsp <- dfsp[indici_ordinati, ]

col1 <- rep("blue", 69)
col2 <- rep("red", 148)
col3 <- rep("green", 83)
colore <- c(col1, col2,col3)
pairs(var_of_interest, col = colore,pch=16)
i1 <- which(fact=='sede1')
i2 <- which(fact=='sede2')
i3 <- which(fact=='sede3')

par(mfrow=c(1,3))
boxplot(scale(var_of_interest[i1,]), main='sede1',     ylim=c(-5,5), col = rainbow(5))
boxplot(scale(var_of_interest[i2,]), main='sede2',  ylim=c(-5,5), col = rainbow(5))
boxplot(scale(var_of_interest[i3,]), main='sede3',  ylim=c(-5,5), col = rainbow(5))

par(mfrow=c(2,3))
boxplot(scale(var_of_interest[,1])~fact, main='joint maximum glcm', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,2])~fact, main='difference average glcm', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,3])~fact, main='normalised inverse difference glcm', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,4])~fact, main='correlation glcm', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,5])~fact, main='cluster shade glcm', ylim=c(-5,5), col = rainbow(2))

n1 <- length(i1)
n2 <- length(i2)
n3 <- length(i3)
n  <- n1 + n2 + n3
g  <- length(levels(fact))
p  <- 5
### Verify the assumptions:
#1)normality
Ps <- NULL
for(i in 1:g) {
  mvn.test <- mvn(data = df2[get(paste('i',i, sep='')), 1:5])
  Ps <- c(Ps, mvn.test$multivariateNormality$`p value`)
}#???????????????????????????????????????????????
Ps

#2) same covariance structure (= same covariance matrix Sigma)
S  <-  cov(var_of_interest)
S1 <-  cov(var_of_interest[i1,])
S2 <-  cov(var_of_interest[i2,])
S3 <-  cov(var_of_interest[i3,])
# Qualitatively:heatmap on the covariance matrices
par(mfrow=c(1,3))
image(S1, col=heat.colors(100),main='Cov. S1', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
image(S2, col=heat.colors(100),main='Cov. S2', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
image(S3, col=heat.colors(100),main='Cov. S3', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
par(mfrow=c(1,1))
#manova: 
fit <- manova(as.matrix(var_of_interest) ~ fact)
summary.manova(fit)


## NUM METASTASI ----------------
## Variables: (p = 5)
# Groups: (g=4) 
#ELIMINO DAL MIO DATASET LE OSSERVAZIONI IN  CUI CHEMIO è NA
dfnm <- df2[complete.cases(df2$numero.metastasi), ]
n_1 = dfnm[dfnm$numero.metastasi==1,] #68
n_2_3=dfnm[dfnm$numero.metastasi==2,] #86
n_4_9=dfnm[dfnm$numero.metastasi==3,] #101
n_10_opiu=dfnm[dfnm$numero.metastasi==4,] #51
fact <- factor(dfnm$numero.metastasi, labels=c('una','due_tre', 'quattro_nove','dieci+'))
var_of_interest=dfnm[,18:22]#variables

### Data exploration
indici_ordinati <- order(dfnm$numero.metastasi)
# Riordino del dataframe utilizzando gli indici ordinati
dfnm <- dfnm[indici_ordinati, ]

col1 <- rep("blue", 68)
col2 <- rep("red", 86)
col3 <- rep("green", 101)
col4 <- rep("orange", 51)

i1 <- which(fact=='una')
i2 <- which(fact=='due_tre')
i3 <- which(fact=='quattro_nove')
i4 <- which(fact=='dieci+')

par(mfrow=c(1,4))
boxplot(scale(var_of_interest[i1,]), main='una met',     ylim=c(-5,5), col = rainbow(5))
boxplot(scale(var_of_interest[i2,]), main='2-3 met',  ylim=c(-5,5), col = rainbow(5))
boxplot(scale(var_of_interest[i3,]), main='4-9 met',  ylim=c(-5,5), col = rainbow(5))
boxplot(scale(var_of_interest[i4,]), main='10+ met',     ylim=c(-5,5), col = rainbow(5))

par(mfrow=c(2,3))
boxplot(scale(var_of_interest[,1])~fact, main='joint maximum glcm', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,2])~fact, main='difference average glcm', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,3])~fact, main='normalised inverse difference glcm', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,4])~fact, main='correlation glcm', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,5])~fact, main='cluster shade glcm', ylim=c(-5,5), col = rainbow(2))

n1 <- length(i1)
n2 <- length(i2)
n3 <- length(i3)
n4 <- length(i4)
n  <- n1 + n2 + n3 +n4
g  <- length(levels(fact))
p  <- 5
### Verify the assumptions:
#1)normality
Ps <- NULL
for(i in 1:g) {
  mvn.test <- mvn(data = df2[get(paste('i',i, sep='')), 1:5])
  Ps <- c(Ps, mvn.test$multivariateNormality$`p value`)
}#???????????????????????????????????????????????
Ps

#2) same covariance structure (= same covariance matrix Sigma)
S  <-  cov(var_of_interest)
S1 <-  cov(var_of_interest[i1,])
S2 <-  cov(var_of_interest[i2,])
S3 <-  cov(var_of_interest[i3,])
S4 <-  cov(var_of_interest[i4,])

# Qualitatively:heatmap on the covariance matrices
par(mfrow=c(1,4))
image(S1, col=heat.colors(100),main='Cov. S1', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
image(S2, col=heat.colors(100),main='Cov. S2', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
image(S3, col=heat.colors(100),main='Cov. S3', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
image(S4, col=heat.colors(100),main='Cov. S3', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
par(mfrow=c(1,1))
#PRIMA IMMAGINE DIVERSA DALLE ALTRE
#manova: 
fit <- manova(as.matrix(var_of_interest) ~ fact)
summary.manova(fit)

# sezione fatta da Matteo ---------------------------------------------------


# MANOVA (NGTDM variables) ----
## CHEMIO -----------------------------------------------------------------------------
#ELIMINO DAL MIO DATASET LE OSSERVAZIONI IN  CUI CHEMIO è NA
df_chemio <- df2[complete.cases(df2$chemio.preoperatoria), ]
## Variables: (p = 4)
# Groups: (g=2) --> chemio o no chemio 
n_sichemio = df_chemio[chemio.preoperatoria ==1,] #11
n_nochemio=df_chemio[chemio.preoperatoria==0,] #181
attach (df_chemio)
fact <- factor(chemio.preoperatoria, labels=c("si_chemio","no_chemio"))

### Data exploration

# Ordinare il dataset in base alla variabile di interesse
df_chemio <- df_chemio[order(df_chemio$chemio.preoperatoria), ]
var_of_interest=df_chemio[,26:29]#variables

col1<- rep("blue",181)
col2<-rep("red",11)
colore <-c(col1,col2)

pairs(var_of_interest, col= colore, pch=16)
i1 <- which(fact=='si_chemio')
i2 <- which(fact=='no_chemio')

par(mfrow=c(1,2))
boxplot(scale(var_of_interest[i1,]), main='chemio',     ylim=c(-5,5), col = rainbow(5))
boxplot(scale(var_of_interest[i2,]), main='no_chemio', ylim=c(-5,5), col = rainbow(5))

par(mfrow=c(2,2))
boxplot(scale(var_of_interest[,1])~fact, main='Coarseness', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,2])~fact, main='Contrast', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,3])~fact, main='Complexity', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,4])~fact, main='Strength', ylim=c(-5,5), col = rainbow(2))

n1 <- length(i1)
n2 <- length(i2)
n  <- n1 + n2
g  <- length(levels(fact))
p  <- 4
### Verify the assumptions:
#1)normality
Ps <- NULL
for(i in 1:g) {
  mvn.test <- mvn(data = df_chemio[get(paste('i',i, sep='')), 26:29])
  Ps <- c(Ps, mvn.test$multivariateNormality$pvalue)}
#???????????????????????????????????????????????
Ps
#2) same covariance structure (= same covariance matrix Sigma)
S  <-  cov(var_of_interest)
S1 <-  cov(var_of_interest[i1,])
S2 <-  cov(var_of_interest[i2,])
# Qualitatively:heatmap on the covariance matrices
par(mfrow=c(1,2))
image(S1, col=heat.colors(100),main='Cov. S1', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
image(S2, col=heat.colors(100),main='Cov. S2', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
par(mfrow=c(1,1))
#very similar
#manova: 
fit <- manova(as.matrix(var_of_interest) ~ fact)
summary.manova(fit)



## RECIDIVA -----------------------------------------------------------------
# Groups: (g=2) --> recidiva o no recidiva
#ELIMINO DAL MIO DATASET LE OSSERVAZIONI IN  CUI recidiva è NA
df_recidiva <- df2[complete.cases(df2$recidiva), ]
n_sirec = df_recidiva[df_recidiva$recidiva==1,] #234
n_norec=df_recidiva[df_recidiva$recidiva==0,] #68
fact <- factor(df_recidiva$recidiva, labels=c('si_rec','no_rec'))
var_of_interest=df_recidiva[, 26:29]#variables
### Data exploration
indici_ordinati <- order(df_recidiva$recidiva)
# Riordino del dataframe utilizzando gli indici ordinati
df_recidiva <- df_recidiva[indici_ordinati, ]
### Data exploration
col1 <- rep("blue", 270)
col2 <- rep("red", 36)
colore <- c(col1, col2)
pairs(var_of_interest, col = colore,pch=16)
i1 <- which(fact=='si_rec')
i2 <- which(fact=='no_rec')

par(mfrow=c(1,2))
boxplot(scale(var_of_interest[i1,]), main='recidiva',     ylim=c(-5,5), col = rainbow(5))
boxplot(scale(var_of_interest[i2,]), main='no_recidiva',  ylim=c(-5,5), col = rainbow(5))
par(mfrow=c(2,2))
boxplot(scale(var_of_interest[,1])~fact, main='Coarseness', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,2])~fact, main='Contrast', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,3])~fact, main='Complexity', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,4])~fact, main='Strength', ylim=c(-5,5), col = rainbow(2))

n1 <- length(i1)
n2 <- length(i2)
n  <- n1 + n2
g  <- length(levels(fact))
p  <- 4
### Verify the assumptions:
#1)normality
Ps <- NULL
for(i in 1:g) {
  mvn.test <- mvn(data = df2[get(paste('i',i, sep='')), 1:4])
  Ps <- c(Ps, mvn.test$multivariateNormality$`p value`)
}#???????????????????????????????????????????????
Ps

#2) same covariance structure (= same covariance matrix Sigma)
S  <-  cov(var_of_interest)
S1 <-  cov(var_of_interest[i1,])
S2 <-  cov(var_of_interest[i2,])
# Qualitatively:heatmap on the covariance matrices
par(mfrow=c(1,2))
image(S1, col=heat.colors(100),main='Cov. S1', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
image(S2, col=heat.colors(100),main='Cov. S2', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
par(mfrow=c(1,1))
#simili ma non uguali
#manova: 
fit <- manova(as.matrix(var_of_interest) ~ fact)
summary.manova(fit) 
#do not reject--> stat evidence to say that 
#the factor recidiva has an effect on the mean intensity features at a level of 0.1


## STADIO T ------------------------------------------
## Variables: (p = 4)
# Groups: (g=2) --> stadio T1_T2 o superiore
#ELIMINO DAL MIO DATASET LE OSSERVAZIONI IN  CUI stadio t1-t2 è NA
dft <- df2[complete.cases(df2$stadio.T), ]
n_T1_T2 = dft[dft$stadio.T==1,] #248
n_sup=dft[dft$stadio.T==0,]#39
fact <- factor(dft$stadio.T, labels=c('T1_T2','sup'))
var_of_interest=dft[,26:29]#variables
### Data exploration
indici_ordinati <- order(dft$stadio.T)
# Riordino del dataframe utilizzando gli indici ordinati
dft <- dft[indici_ordinati, ]

col1 <- rep("blue", 39)
col2 <- rep("red", 248)
colore <- c(col1, col2)

pairs(var_of_interest, col = colore,pch=16)
i1 <- which(fact=='T1_T2')
i2 <- which(fact=='sup')

par(mfrow=c(1,2))
boxplot(scale(var_of_interest[i1,]), main='T1_T2',     ylim=c(-5,5), col = rainbow(5))
boxplot(scale(var_of_interest[i2,]), main='stadio superiore',  ylim=c(-5,5), col = rainbow(5))

par(mfrow=c(2,2))
boxplot(scale(var_of_interest[,1])~fact, main='Coarseness', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,2])~fact, main='Contrast', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,3])~fact, main='Complexity', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,4])~fact, main='Strength', ylim=c(-5,5), col = rainbow(2))
n1 <- length(i1)
n2 <- length(i2)
n  <- n1 + n2
g  <- length(levels(fact))
p  <- 4
### Verify the assumptions:
#1)normality
Ps <- NULL
for(i in 1:g) {
  mvn.test <- mvn(data = df2[get(paste('i',i, sep='')), 1:4])
  Ps <- c(Ps, mvn.test$multivariateNormality$`p value`)
}#???????????????????????????????????????????????
Ps
#2) same covariance structure (= same covariance matrix Sigma)
S  <-  cov(var_of_interest)
S1 <-  cov(var_of_interest[i1,])
S2 <-  cov(var_of_interest[i2,])
# Qualitatively:heatmap on the covariance matrices
par(mfrow=c(1,2))
image(S1, col=heat.colors(100),main='Cov. S1', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
image(S2, col=heat.colors(100),main='Cov. S2', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
par(mfrow=c(1,1))
#SIMILI MA COMUNQUE DIVERSE
#manova: 
fit <- manova(as.matrix(var_of_interest) ~ fact) 
summary.manova(fit)

## STADIO N ---------------------------------
## Variables: (p = 5)
# Groups: (g=2) --> stadio N0 o N+
#ELIMINO DAL MIO DATASET LE OSSERVAZIONI IN  CUI CHEMIO è NA
dfn <- df2[complete.cases(df2$stadio.N), ]

n_N0 = dfn[dfn$stadio.N==1,] #198
n_Npiu=dfn[dfn$stadio.N==0,] #86
fact <- factor(dfn$stadio.N, labels=c('N0','N+'))
var_of_interest=dfn[,18:22]#variables

### Data exploration
indici_ordinati <- order(dfn$stadio.N)
# Riordino del dataframe utilizzando gli indici ordinati
dfn <- dfn[indici_ordinati, ]
col1 <- rep("blue", 86)
col2 <- rep("red", 198)
colore <- c(col1, col2)
pairs(var_of_interest, col = colore,pch=16)
i1 <- which(fact=='N0')
i2 <- which(fact=='N+')

par(mfrow=c(1,2))
boxplot(scale(var_of_interest[i1,]), main='N0',     ylim=c(-5,5), col = rainbow(5))
boxplot(scale(var_of_interest[i2,]), main='N+',  ylim=c(-5,5), col = rainbow(5))

par(mfrow=c(2,3))
boxplot(scale(var_of_interest[,1])~fact, main='joint maximum glcm', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,2])~fact, main='difference average glcm', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,3])~fact, main='normalised inverse difference glcm', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,4])~fact, main='correlation glcm', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,5])~fact, main='cluster shade glcm', ylim=c(-5,5), col = rainbow(2))

n1 <- length(i1)
n2 <- length(i2)
n  <- n1 + n2
g  <- length(levels(fact))
p  <- 5
### Verify the assumptions:
#1)normality
Ps <- NULL
for(i in 1:g) {
  mvn.test <- mvn(data = df2[get(paste('i',i, sep='')), 1:4])
  Ps <- c(Ps, mvn.test$multivariateNormality$`p value`)
}#???????????????????????????????????????????????
Ps
#2) same covariance structure (= same covariance matrix Sigma)
S  <-  cov(var_of_interest)
S1 <-  cov(var_of_interest[i1,])
S2 <-  cov(var_of_interest[i2,])
# Qualitatively:heatmap on the covariance matrices
par(mfrow=c(1,2))
image(S1, col=heat.colors(100),main='Cov. S1', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
image(S2, col=heat.colors(100),main='Cov. S2', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
par(mfrow=c(1,1))
#manova: 
fit <- manova(as.matrix(var_of_interest) ~ fact)
summary.manova(fit)


## SEDE INIZIALE -------------------------------------
## Variables: (p = 5)
# Groups: (g=3) 
#ELIMINO DAL MIO DATASET LE OSSERVAZIONI IN  CUI CHEMIO è NA
dfsp <- df2[complete.cases(df2$sede.primitivo), ]
n_sede1 = dfsp[dfsp$sede.primitivo==1,] #69
n_sede2=dfsp[dfsp$sede.primitivo==2,] #148
n_sede3=dfsp[dfsp$sede.primitivo==3,] #83
fact <- factor(dfsp$sede.primitivo, labels=c('sede1','sede2', 'sede3'))
var_of_interest=dfsp[,26:29] #variables
### Data exploration
indici_ordinati <- order(dfsp$sede.primitivo)
# Riordino del dataframe utilizzando gli indici ordinati
dfsp <- dfsp[indici_ordinati, ]

col1 <- rep("blue", 69)
col2 <- rep("red", 148)
col3 <- rep("green", 83)
colore <- c(col1, col2,col3)
pairs(var_of_interest, col = colore,pch=16)
i1 <- which(fact=='sede1')
i2 <- which(fact=='sede2')
i3 <- which(fact=='sede3')

par(mfrow=c(1,3))
boxplot(scale(var_of_interest[i1,]), main='sede1',     ylim=c(-5,5), col = rainbow(5))
boxplot(scale(var_of_interest[i2,]), main='sede2',  ylim=c(-5,5), col = rainbow(5))
boxplot(scale(var_of_interest[i3,]), main='sede3',  ylim=c(-5,5), col = rainbow(5))

par(mfrow=c(2,2))
boxplot(scale(var_of_interest[,1])~fact, main='Coarseness', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,2])~fact, main='Contrast', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,3])~fact, main='Complexity', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,4])~fact, main='Strength', ylim=c(-5,5), col = rainbow(2))

n1 <- length(i1)
n2 <- length(i2)
n3 <- length(i3)
n  <- n1 + n2 + n3
g  <- length(levels(fact))
p  <- 4
### Verify the assumptions:
#1)normality
Ps <- NULL
for(i in 1:g) {
  mvn.test <- mvn(data = df2[get(paste('i',i, sep='')), 1:4])
  Ps <- c(Ps, mvn.test$multivariateNormality$`p value`)
}#???????????????????????????????????????????????
Ps

#2) same covariance structure (= same covariance matrix Sigma)
S  <-  cov(var_of_interest)
S1 <-  cov(var_of_interest[i1,])
S2 <-  cov(var_of_interest[i2,])
S3 <-  cov(var_of_interest[i3,])
# Qualitatively:heatmap on the covariance matrices
par(mfrow=c(1,3))
image(S1, col=heat.colors(100),main='Cov. S1', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
image(S2, col=heat.colors(100),main='Cov. S2', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
image(S3, col=heat.colors(100),main='Cov. S3', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
par(mfrow=c(1,1))
#manova: 
fit <- manova(as.matrix(var_of_interest) ~ fact)
summary.manova(fit)


## NUM METASTASI ----------------
## Variables: (p = 5)
# Groups: (g=4) 
#ELIMINO DAL MIO DATASET LE OSSERVAZIONI IN  CUI CHEMIO è NA
dfnm <- df2[complete.cases(df2$numero.metastasi), ]
n_1 = dfnm[dfnm$numero.metastasi==1,] #68
n_2_3=dfnm[dfnm$numero.metastasi==2,] #86
n_4_9=dfnm[dfnm$numero.metastasi==3,] #101
n_10_opiu=dfnm[dfnm$numero.metastasi==4,] #51
fact <- factor(dfnm$numero.metastasi, labels=c('una','due_tre', 'quattro_nove','dieci+'))
var_of_interest=dfnm[,26:29]#variables

### Data exploration
indici_ordinati <- order(dfnm$numero.metastasi)
# Riordino del dataframe utilizzando gli indici ordinati
dfnm <- dfnm[indici_ordinati, ]

col1 <- rep("blue", 68)
col2 <- rep("red", 86)
col3 <- rep("green", 101)
col4 <- rep("orange", 51)

i1 <- which(fact=='una')
i2 <- which(fact=='due_tre')
i3 <- which(fact=='quattro_nove')
i4 <- which(fact=='dieci+')

par(mfrow=c(1,4))
boxplot(scale(var_of_interest[i1,]), main='una met',     ylim=c(-5,5), col = rainbow(5))
boxplot(scale(var_of_interest[i2,]), main='2-3 met',  ylim=c(-5,5), col = rainbow(5))
boxplot(scale(var_of_interest[i3,]), main='4-9 met',  ylim=c(-5,5), col = rainbow(5))
boxplot(scale(var_of_interest[i4,]), main='10+ met',     ylim=c(-5,5), col = rainbow(5))

par(mfrow=c(2,2))
boxplot(scale(var_of_interest[,1])~fact, main='Coarseness', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,2])~fact, main='Contrast', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,3])~fact, main='Complexity', ylim=c(-5,5), col = rainbow(2))
boxplot(scale(var_of_interest[,4])~fact, main='Strength', ylim=c(-5,5), col = rainbow(2))

n1 <- length(i1)
n2 <- length(i2)
n3 <- length(i3)
n4 <- length(i4)
n  <- n1 + n2 + n3 +n4
g  <- length(levels(fact))
p  <- 4
### Verify the assumptions:
#1)normality
Ps <- NULL
for(i in 1:g) {
  mvn.test <- mvn(data = df2[get(paste('i',i, sep='')), 1:4])
  Ps <- c(Ps, mvn.test$multivariateNormality$`p value`)
}#???????????????????????????????????????????????
Ps

#2) same covariance structure (= same covariance matrix Sigma)
S  <-  cov(var_of_interest)
S1 <-  cov(var_of_interest[i1,])
S2 <-  cov(var_of_interest[i2,])
S3 <-  cov(var_of_interest[i3,])
S4 <-  cov(var_of_interest[i4,])

# Qualitatively:heatmap on the covariance matrices
par(mfrow=c(2,2))
image(S1, col=heat.colors(100),main='Cov. S1', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
image(S2, col=heat.colors(100),main='Cov. S2', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
image(S3, col=heat.colors(100),main='Cov. S3', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
image(S4, col=heat.colors(100),main='Cov. S4', asp=1, axes = FALSE, breaks = quantile(rbind(S1,S2), (0:100)/100, na.rm=TRUE))
par(mfrow=c(1,1))
#PRIME DUE IMMAGINI DIVERSE, SECONDE DUE MOLTO SIMILI
#manova: 
fit <- manova(as.matrix(var_of_interest) ~ fact)
summary.manova(fit)

