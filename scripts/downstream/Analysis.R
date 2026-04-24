#R
#Analyze Dmel tissue-specific transcription over cold stress time series

######## Initialize ####################

library(stringr)
library(edgeR)
library(tidyr)
library(dplyr)
library(ggplot2)

################################################################################
########################RUN ADULT ANALYSIS######################################
################################################################################

setwd('/media/raglandlab/ExtraDrive2/DmelTissueColdRNAseq/AdultTissues/ReadsPerGene-Greg')

######## Import transcript count data ####################

file_list<-list.files(pattern='*.out.tab')
file_list
countData<-c()
for (file in file_list) {
  # Extract sample ID from filename using regex
  sampleID<-str_match(file,'^.+?_.+?_.+?_')
  data<-read.table(file,
                   header=F,
                   stringsAsFactors=F,
                   skip=4,
                   row.names=NULL)
  # RNA-star outputs: col1=geneID, col2=unstranded, col3=forward, col4=reverse
  #3rd column of RNAstar genecounts output is forward read count, correct for the library prep for this experiment
  data<-data[,-c(2,4)]
  names(data)<-c("geneID",paste(sampleID,"exp_count",sep=""))
  # Merge with master count matrix
  if (length(countData) ==0) {countData<-data} else 
  { countData<-merge(countData,data,by=c(1)) }
  
}

#filter transcripts not represented by at least one count in 50% of samples
filterMinCount<- function(x) {
  pres<-x >=1
  out=F
  if ((sum(pres)/length(pres)) >= 0.5) {out=T}
  return(out)
}
filterInd<-apply(countData[,-1],1,filterMinCount)
countData<-countData[filterInd,]
nrow(countData) #leaves 13763 genes

######## create DGElist object, check MDS for outliers, remove one sample #######
##table.dge is the edgeR object for DE analysis##
table.dge<-DGEList(counts=countData[,-1],genes=countData[,1])
table.dge<- calcNormFactors(table.dge) ##this is TMM normalized
table.dge$samples
#group lib.size norm.factors
# 1_Gut_7C__exp_count          1 21528362    1.0576251
# 10_Ovary_21C__exp_count      1 22935930    1.1943162
# 11_Ovary_0C__exp_count       1 23863797    1.1871605
# 12_Ovary_0C__exp_count       1 22153263    1.2513834
# 13_Ovary_7C__exp_count       1 26725068    1.0500069
# 14_Ovary_7C__exp_count       1 28033746    2.1722680 ###very large norm factor
# 15_Ovary_21AC__exp_count     1 33186018    1.2087669
# 16_Ovary_21AC__exp_count     1 21689914    1.1272459
# 17_Brain_21C__exp_count      1 26505217    1.2053763
# 18_Brain_21C__exp_count      1 36108484    0.9288546
# 19_Brain_7C__exp_count       1 33418574    0.9739206
# 2_Gut_0C__exp_count          1 29392637    1.3062011
# 20_Brain_7C__exp_count       1 24272833    0.9669640
# 21_Brain_0C__exp_count       1 33916763    0.9325561
# 22_Brain_0C__exp_count       1 30944172    1.0393953
# 23_Brain_21AC__exp_count     1 35827069    0.9597720
# 24_Brain_21AC__exp_count     1 27477949    0.9963381
# 25_Gut_0C__exp_count         1 25395352    0.6952871
# 26_Gut_0C__exp_count         1 27974717    1.2263409
# 27_Gut_7C__exp_count         1 17716818    0.7223337
# 28_Gut_7C__exp_count         1 32259868    0.6570304
# 29_Gut_21C__exp_count        1 27319452    0.7001202
# 3_Gut_7C__exp_count          1 29052863    0.6709393
# 30_Gut_21C__exp_count        1 29163535    0.6235661
# 31_Gut_21AC__exp_count       1 43203645    0.7269663
# 32_Gut_21AC__exp_count       1 25452841    0.6979250
# 33_Ovary_0C__exp_count       1 26411882    1.1230549
# 34_Ovary_0C__exp_count       1 34384033    1.1279420
# 35_Ovary_21C__exp_count      1 25999506    1.0038162
# 36_Ovary_21C__exp_count      1 24541553    1.2503948
# 37_Ovary_7C__exp_count       1 41679457    1.0854885
# 38_Ovary_7C__exp_count       1 33163125    1.1005798
# 39_Ovary_21AC__exp_count     1 34752073    1.1381957
# 4_Gut_21C__exp_count         1 29375914    1.5409261
# 40_Ovary_21AC__exp_count     1 38360837    1.1374103
# 41_Brain_21C__exp_count      1 32699378    0.9687154
# 42_Brain_21C__exp_count      1 31697861    0.9359333
# 43_Brain_0C__exp_count       1 35221152    0.9331096
# 44_Brain_0C__exp_count       1 30098516    1.1397452
# 45_Brain_21AC__exp_count     1 36135571    0.8757497
# 46_Brain_21AC__exp_count     1 29414874    0.8531507
# 47_Brain_7C__exp_count       1 38457348    1.0490100
# 48_Brain_7C__exp_count       1 30532869    0.9538018
# 5_Gut_21C__exp_count         1 26039667    0.8400901
# 6_Gut_0C__exp_count          1 26257274    1.3672116
# 7_Gut_21AC__exp_count        1 28988849    0.9104529
# 8_Gut_21AC__exp_count        1 25543051    0.7190853
# 9_Ovary_21C__exp_count       1 20053904    1.0874296

# NOTE: 14_Ovary_7C_exp_count has very large norm factor (2.17) so likely outlier

plotMDS(table.dge)
# Same sample sits way off in MDS plot, more easily seen with plot below...

cols<-names(countData)[-1]
syms<-names(countData)[-1]
# Color code by temperature treatment
cols[grepl("0C",cols)]<-'blue'      # 0°C = blue
cols[grepl("7C",cols)]<-'green'     # 7°C = green  
cols[grepl("21C",cols)]<-'black'    # 21°C = black
cols[grepl("21AC",cols)]<-'red'     # 21°C recovery = red
# Shape code by tissue type
syms[grepl("Gut",syms)]<-0      # Gut = square
syms[grepl("Ovary",syms)]<-1    # Ovary = circle
syms[grepl("Brain",syms)]<-2    # Brain = triangle
syms<-as.numeric(syms)
#pdf('/media/raglandlab/ExtraDrive2/mheilig/cold_ramp_exp/AdultMDSwBadSample.pdf') #change save path
plotMDS(table.dge, col=cols,pch=syms)
legend(2, 4, legend=c("Gut", "Ovary","Brain"),
       pch=c(0,1,2), cex=0.8)
#legend(2, -1, legend=c("21C", "7C","0C","21RC"),
legend(2, -1, legend = c("21\u00B0C", "7\u00B0C", "0\u00B0C", "21\u00B0C R"),
       col=c("black","green","blue","red"),lty=1, cex=0.8)
#dev.off()
#reasonable clustering by tissue, but one ovary sample @7oC (14) looks to be clear outlier
#no obvious clustering by temperature, to be expected given previous experiments


########## Read in mapping of samples to tissue/temperature combinations ###############
########## AND remove 'bad' sample (14_Ovary_7C__exp_count) from the dataframe ##################

##get sample info (saved as DataFrameInput.csv)
sampleInfo <- read.csv("/media/raglandlab/ExtraDrive2/DmelTissueColdRNAseq/AdultTissues/DataFrameInput.csv")
#'21A' is the recovery treatment at 21C, as in '21C After'

#remove row for bad sample identified above
sampleInfo<-sampleInfo[!sampleInfo$Sample=="14_O7",]

#reorder the temperature levels for logic (start at 21, down to 7, then 0 then recovery back to 21)
sampleInfo$Temperature<-factor(sampleInfo$Temperature, levels = c("21", "7", "0","21A"))

###### create new dge object minus the 'bad' sample
badSample<-which(names(countData)=='14_Ovary_7C_exp_count')
dge<-DGEList(counts=countData[,-c(1,badSample)],genes=countData[,1])
# Calculate log-transformed CPM (counts per million) values
logCPM <- cpm(dge, log=TRUE, prior.count=3) #prior.count=3 suggested by limma user guide to 'to damp down the variances of logarithms of low counts'
rownames(logCPM)<-countData$geneID

# Link sample metadata to count data columns (MDS was doing this using sample names)
sampleInfo$sampleID<-rownames(dge$samples)
#check to be sure count columns match with sample attributes
sampleInfo

# Sample Tissue Temperature                sampleID
# 1     1_G7    Gut           7      1_Gut_7C_exp_count
# 2   10_O21  Ovary          21  10_Ovary_21C_exp_count
# 3    11_O0  Ovary           0   11_Ovary_0C_exp_count
# 4    12_O0  Ovary           0   12_Ovary_0C_exp_count
# 5    13_O7  Ovary           7   13_Ovary_7C_exp_count
# 7  15_O21A  Ovary         21A 15_Ovary_21AC_exp_count
# 8  16_O21A  Ovary         21A 16_Ovary_21AC_exp_count
# 9   17_B21  Brain          21  17_Brain_21C_exp_count
# 10  18_B21  Brain          21  18_Brain_21C_exp_count
# 11   19_B7  Brain           7   19_Brain_7C_exp_count
# 12    2_G0    Gut           0      2_Gut_0C_exp_count
# 13   20_B7  Brain           7   20_Brain_7C_exp_count
# 14   21_B0  Brain           0   21_Brain_0C_exp_count
# 15   22_B0  Brain           0   22_Brain_0C_exp_count
# 16 23_B21A  Brain         21A 23_Brain_21AC_exp_count
# 17 24_B21A  Brain         21A 24_Brain_21AC_exp_count
# 18   25_G0    Gut           0     25_Gut_0C_exp_count
# 19   26_G0    Gut           0     26_Gut_0C_exp_count
# 20   27_G7    Gut           7     27_Gut_7C_exp_count
# 21   28_G7    Gut           7     28_Gut_7C_exp_count
# 22  29_G21    Gut          21    29_Gut_21C_exp_count
# 23    3_G7    Gut           7      3_Gut_7C_exp_count
# 24  30_G21    Gut          21    30_Gut_21C_exp_count
# 25 31_G21A    Gut         21A   31_Gut_21AC_exp_count
# 26 32_G21A    Gut         21A   32_Gut_21AC_exp_count
# 27   33_O0  Ovary           0   33_Ovary_0C_exp_count
# 28   34_O0  Ovary           0   34_Ovary_0C_exp_count
# 29  35_O21  Ovary          21  35_Ovary_21C_exp_count
# 30  36_O21  Ovary          21  36_Ovary_21C_exp_count
# 31   37_O7  Ovary           7   37_Ovary_7C_exp_count
# 32   38_O7  Ovary           7   38_Ovary_7C_exp_count
# 33 39_O21A  Ovary         21A 39_Ovary_21AC_exp_count
# 34   4_G21    Gut          21     4_Gut_21C_exp_count
# 35 40_O21A  Ovary         21A 40_Ovary_21AC_exp_count
# 36  41_B21  Brain          21  41_Brain_21C_exp_count
# 37  42_B21  Brain          21  42_Brain_21C_exp_count
# 38   43_B0  Brain           0   43_Brain_0C_exp_count
# 39   44_B0  Brain           0   44_Brain_0C_exp_count
# 40 45_B21A  Brain         21A 45_Brain_21AC_exp_count
# 41 46_B21A  Brain         21A 46_Brain_21AC_exp_count
# 42   47_B7  Brain           7   47_Brain_7C_exp_count
# 43   48_B7  Brain           7   48_Brain_7C_exp_count
# 44   5_G21    Gut          21     5_Gut_21C_exp_count
# 45    6_G0    Gut           0      6_Gut_0C_exp_count
# 46 7 _G21A    Gut         21A    7_Gut_21AC_exp_count
# 47  8_G21A    Gut         21A    8_Gut_21AC_exp_count
# 48  9 _O21  Ovary          21   9_Ovary_21C_exp_count

############# Generate qsmooth normalization within tissues of logCPM values ############
############# AND diagnostics to confirm qsmooth normalization preserves variance among tissues #################
library(qsmooth)
library(quantro)

matboxplot(logCPM, groupFactor = sampleInfo$Tissue,
           main = "Raw data", xaxt="n", 
           ylab = "Expression (log2 scale)")

matdensity(logCPM, groupFactor = sampleInfo$Tissue, 
           main = "Raw data", ylab= "density",
           xlab = "Expression (log2 scale)")
legend('topright', levels(factor(sampleInfo$Tissue)), 
       col = 1:2, lty = 1)

# Apply qsmooth normalization within tissue groups
# This normalizes technical variation within tissues while preserving biological differences between tissues
qs_norm_cpm <- qsmooth(object = logCPM, group_factor = sampleInfo$Tissue)

matboxplot(qsmoothData(qs_norm_cpm), 
           groupFactor = sampleInfo$Tissue, xaxt="n",
           main = "qsmooth normalized data", 
           ylab = "Expression (log2 scale)")
axis(1, at=seq_len(length(sampleInfo$Tissue)), labels=FALSE)
#text(seq_len(length(sampleInfo$Tissue)), par("usr")[3] -2, 
#     labels = sampleInfo$Tissue, srt = 90, pos = 1, xpd = TRUE)

matdensity(qsmoothData(qs_norm_cpm), groupFactor = sampleInfo$Tissue,
           main = "qsmooth normalized data",
           xlab = "Expression (log2 scale)", ylab = "density")
legend('topright', levels(factor(sampleInfo$Tissue)), col = 1:2, lty = 1)


#############################################################################################
#### Check that analyses of individual tissues yield similar results to combined analysis ###
#############################################################################################
# Results are qualitatively similar, shapes of trajectories and number of DE genes
# Permissive threshold on contrast b/t 7 and 0 to confirm the repeated down/up or up/down pattern
# models with limma trend and TMM normalization within tissues

dge<-DGEList(counts=countData[,-c(1,badSample)],genes=countData[,1])
# Normalize using edgeR's normalization factors as above
dge <- calcNormFactors(dge)
# Calculate log-transformed CPM (counts per million) values
logCPM <- cpm(dge, log=TRUE, prior.count=3) #prior.count=3 suggested by limma user guide to 'to damp down the variances of logarithms of low counts'
rownames(logCPM)<-countData$geneID

#Add averages to logCPM for exporting. FIRST Define the tissue-temperature combinations
tissues <- c("Gut", "Ovary", "Brain")
temperatures <- c("21C", "7C", "0C", "21AC")

# Convert to dataframe if it's a matrix
if (is.matrix(logCPM)) {
  logCPM <- as.data.frame(logCPM)
}

# Create average columns for each combination
for (tissue in tissues) {
  for (temp in temperatures) {
    # Create the pattern to match columns
    pattern <- paste0(tissue, "_", temp, "_exp_count")
    
    # Find all columns matching this pattern
    matching_cols <- grep(pattern, colnames(logCPM), value = TRUE)
    
    # Create new column name
    new_col_name <- paste0(tissue, "_", temp, "_avg")
    
    # Calculate row-wise mean for matching columns
    if (length(matching_cols) > 0) {
      logCPM[[new_col_name]] <- rowMeans(logCPM[, matching_cols, drop = FALSE], na.rm = TRUE)
    }
  }
}


logCPM_adults<-logCPM ##to look at logCPM
#write.csv(logCPM, '/media/raglandlab/ExtraDrive2/mheilig/cold_ramp_exp/logCPM_adult_gut.csv', row.names = TRUE)

#Example shown with Gut but can change to "Brain" or "Ovary
tissue="Gut" #or "Brain" or "Ovary"
ind<-grepl(tissue,names(countData)) & names(countData)!='14_Ovary_7C_exp_count' #index for tissue and removing bad sample
dge<-DGEList(counts=countData[,ind],genes=countData[,1])

dge <- calcNormFactors(dge)
logCPM <- cpm(dge, log=TRUE, prior.count=3)

# Fit linear model for temperature effects within single tissue
design<-model.matrix(~Temperature,data=sampleInfo[grepl(tissue,sampleInfo$Tissue),])
data.frame(colnames(logCPM),design)
fit <- lmFit(logCPM, design)
fit <- eBayes(fit, trend=TRUE)
# Extract results for different temperature contrasts
a<-topTable(fit, coef=2,number=nrow(logCPM),sort="none")  # 7°C vs 21°C
sum(a$adj.P.Val < 0.05)#42 for gut, 0 for ovary, 1 for brain
b<-topTable(fit, coef=3,number=nrow(logCPM),sort="none")  # 0°C vs 21°C  
sum(b$adj.P.Val < 0.05)#1 for gut, 98 for ovary, 1 for brain
c<-topTable(fit, coef=4,number=nrow(logCPM),sort="none")  # 21A°C vs 21°
sum(c$adj.P.Val < 0.05)#22 for gut, 22 for ovary, 2 for brain
# Test 0°C vs 7°C contrast
con<-c(0,-1,1,0)  # Contrast vector
fit2 <- contrasts.fit(fit, con)
fit2 <- eBayes(fit2)
d<-topTable(fit2, number=nrow(logCPM),sort="none")
sum(d$adj.P.Val < 0.05)#0 for gut, 0 for ovary, 0 for brain


# Take a look at trajectory data with different significance thresholds 
traj<-data.frame(t7V21=a$logFC,t0V21=b$logFC,t21AV21=c$logFC)
sigTraj<-a$adj.P.Val < 0.1 | b$adj.P.Val < 0.1 | c$adj.P.Val < 0.1 | d$adj.P.Val < 0.2

plotdat<-data.frame(traj,sigTraj)
plotdat$gene<-rownames(d)
plotdat$t21V21<-0
plotdat<-data.frame( plotdat %>%
                       pivot_longer(cols=c(1:3,6),values_to='LFCv21',names_to='temperature') )
plotdat$x=0
plotdat$x[plotdat$temperature=='t7V21']<-14
plotdat$x[plotdat$temperature=='t0V21']<-21
plotdat$x[plotdat$temperature=='t21AV21']<-42

#plot trajectory of changing genes
ggplot(plotdat[plotdat$sigTraj
               ,], aes(x=x,y=LFCv21,color=gene)) +  
  geom_line(show.legend = FALSE) +  scale_x_continuous(breaks = c(0,14,21,42),labels=c(21,7,0,21)) +
  labs(x="Temperature",y="log fold change versus 21C") + theme_classic()


##############################################################
#### fit limma (trend) models to qsmoothed cpm data (MAIN analysis) Tissue*Temperature interaction ##########
##############################################################

library(limma)
logCPMnorm<-qsmoothData(qs_norm_cpm)
design<-model.matrix(~Tissue*Temperature,data=sampleInfo) # This creates main effects for Tissue, Temperature, and their interactions
#check correspondence b/t design and data columns
data.frame(colnames(logCPMnorm),design)

fit <- lmFit(logCPMnorm, design)
fit <- eBayes(fit, trend=TRUE)

#First pass analysis

# 300+ transcripts DE across temperatures in tissue-specific way
interactionTable<-topTable(fit, coef=7:12,number=nrow(logCPMnorm),sort="none")
sum(interactionTable$adj.P.Val < 0.05) #313

# > 10k transcripts DE b/t some pairwise combo of tissue
tissueTable<-topTable(fit, coef=2:3,number=nrow(logCPMnorm),sort="none")
sum(tissueTable$adj.P.Val < 0.05) #10532

# almost no (only 3) transcripts DE across temperature independent of tissue
temperatureTable<-topTable(fit, coef=4:6,number=nrow(logCPMnorm),sort="none")
sum(temperatureTable$adj.P.Val < 0.05 & interactionTable$adj.P.Val > 0.05) #3

################## Estimate contrasts within tissues across temperatures to form tissue-specific trajectories ########
######### Brain trajectories

#       int gut  ovary  7   0  21A  gut:7  ovary:7  gut:0  ovary:0  gut:21A  ovary:21A
con1<-c( 1,  0,   0,    1,  0,  0,    0,      0,      0,     0,        0,        0) #brain 7
con2<-c( 1,  0,   0,    0,  0,  0,    0,      0,      0,     0,        0,        0) #brain 21
con<-con1-con2 #brain 7 v brain 21
fit2 <- contrasts.fit(fit, con)
fit2 <- eBayes(fit2)
a<-topTable(fit2, number=nrow(logCPMnorm),sort="none")
sum(a$adj.P.Val < 0.05) #2
summary(decideTests(fit2)) #2 up, 0 down

#       int gut  ovary  7   0  21A  gut:7  ovary:7  gut:0  ovary:0  gut:21A  ovary:21A
con1<-c( 1,  0,   0,    0,  1,  0,    0,      0,      0,     0,        0,        0) #brain 0
con2<-c( 1,  0,   0,    0,  0,  0,    0,      0,      0,     0,        0,        0) #brain 21
con<-con1-con2 #brain 0 v brain 21
fit2 <- contrasts.fit(fit, con)
fit2 <- eBayes(fit2)
b<-topTable(fit2, number=nrow(logCPMnorm),sort="none")
sum(b$adj.P.Val < 0.05) #2
summary(decideTests(fit2)) #2 up, 0 down

#       int gut  ovary  7   0  21A  gut:7  ovary:7  gut:0  ovary:0  gut:21A  ovary:21A
con1<-c( 1,  0,   0,    0,  0,  1,    0,      0,      0,     0,        0,        0) #brain 21A
con2<-c( 1,  0,   0,    0,  0,  0,    0,      0,      0,     0,        0,        0) #brain 21
con<-con1-con2 #brain 21A v brain 21
fit2 <- contrasts.fit(fit, con)
fit2 <- eBayes(fit2)
c<-topTable(fit2, number=nrow(logCPMnorm),sort="none")
sum(c$adj.P.Val < 0.05) #7
summary(decideTests(fit2)) #4 up, 3 down

#       int gut  ovary  7   0  21A  gut:7  ovary:7  gut:0  ovary:0  gut:21A  ovary:21A
con1<-c( 1,  0,   0,    0,  1,  0,    0,      0,      0,     0,        0,        0) #brain 0
con2<-c( 1,  0,   0,    1,  0,  0,    0,      0,      0,     0,        0,        0) #brain 7
con<-con1-con2 #brain 0 v brain 7
fit2 <- contrasts.fit(fit, con)
fit2 <- eBayes(fit2)
d<-topTable(fit2, number=nrow(logCPMnorm),sort="none")
sum(d$adj.P.Val < 0.05) #0
summary(decideTests(fit2)) #0 up, 0 down

#       int gut  ovary  7   0  21A  gut:7  ovary:7  gut:0  ovary:0  gut:21A  ovary:21A
con1<-c( 1,  0,   0,    0,  1,  0,    0,      0,      0,     0,        0,        0) #brain 0
con2<-c( 1,  0,   0,    0,  0,  1,    0,      0,      0,     0,        0,        0) #brain 21A
con<-con1-con2 #brain 0 v brain 21A
fit2 <- contrasts.fit(fit, con)
fit2 <- eBayes(fit2)
e<-topTable(fit2, number=nrow(logCPMnorm),sort="none")
sum(e$adj.P.Val < 0.05) #3
summary(decideTests(fit2)) #1 up, 2 down

#       int gut  ovary  7   0  21A  gut:7  ovary:7  gut:0  ovary:0  gut:21A  ovary:21A
con1<-c( 1,  0,   0,    1,  0,  0,    0,      0,      0,     0,        0,        0) #brain 7
con2<-c( 1,  0,   0,    0,  0,  1,    0,      0,      0,     0,        0,        0) #brain 21A
con<-con1-con2 #brain 7 v brain 21
fit2 <- contrasts.fit(fit, con)
fit2 <- eBayes(fit2)
f<-topTable(fit2, number=nrow(logCPMnorm),sort="none")
sum(f$adj.P.Val < 0.05) #0
summary(decideTests(fit2)) #0 up, 0 down

sigBrain<-a$adj.P.Val < 0.05 |
  b$adj.P.Val < 0.05 |
  c$adj.P.Val < 0.05 |
  d$adj.P.Val < 0.05 |
  e$adj.P.Val < 0.05 |
  f$adj.P.Val < 0.05 

AdultBrainByContrast<-data.frame(bt7v21=a$adj.P.Val,
                                    bt0v21=b$adj.P.Val,
                                    bt21Av21=c$adj.P.Val,
                                    bt0v7=d$adj.P.Val,
                                    bt0v21A=e$adj.P.Val,
                                    bt21Av7=f$adj.P.Val
)
dirBrainByContrast<-data.frame(UPbt7v21=a$logFC > 0,
                                    UPbt0v21=b$logFC > 0,
                                    UPbt21Av21=c$logFC > 0,
                                    UPbt0v7=d$logFC > 0,
                                    UPbt0v21A=e$logFC < 0, #contrast is reversed
                                    UPbt21Av7=f$logFC < 0  #contrast is reversed
)


AdultBrainByContrast_name<-data.frame(geneID = rownames(a),
                                    bt7v21=a$adj.P.Val,
                                    bt0v21=b$adj.P.Val,
                                    bt21Av21=c$adj.P.Val,
                                    bt0v7=d$adj.P.Val,
                                    bt0v21A=e$adj.P.Val,
                                    bt21Av7=f$adj.P.Val
)
dirBrainByContrast_name<-data.frame(geneID = rownames(a),
                                    UPbt7v21=a$logFC > 0,
                                    UPbt0v21=b$logFC > 0,
                                    UPbt21Av21=c$logFC > 0,
                                    UPbt0v7=d$logFC > 0,
                                    UPbt0v21A=e$logFC < 0, #contrast is reversed
                                    UPbt21Av7=f$logFC < 0  #contrast is reversed
)

brainTraj<-data.frame(t7V21=a$logFC,t0V21=b$logFC,t21AV21=c$logFC)
brainTrajConsecutive<-data.frame(t7V21=a$logFC,t0v7=d$logFC,t21Av0=-(e$logFC)) #invert last one as the contrast is in the other direction
brainTrajFULL<-data.frame(bt7V21=a$logFC,t0V21=b$logFC,bt21AV21=c$logFC,bt0v7=d$logFC,bt21Av0=-(e$logFC),bt21Av7=-(e$logFC))

######### gut trajectories

#       int gut  ovary  7   0  21A  gut:7  ovary:7  gut:0  ovary:0  gut:21A  ovary:21A
con1<-c( 1,  1,   0,    1,  0,  0,    1,      0,      0,     0,        0,        0) #gut 7
con2<-c( 1,  1,   0,    0,  0,  0,    0,      0,      0,     0,        0,        0) #gut 21
con<-con1-con2 #gut 7 v gut 21
fit2 <- contrasts.fit(fit, con)
fit2 <- eBayes(fit2)
a<-topTable(fit2, number=nrow(logCPMnorm),sort="none")
sum(a$adj.P.Val < 0.05)#604
summary(decideTests(fit2)) #297 up, 307 down

#       int gut  ovary  7   0  21A  gut:7  ovary:7  gut:0  ovary:0  gut:21A  ovary:21A
con1<-c( 1,  1,   0,    0,  1,  0,    0,      0,      1,     0,        0,        0) #gut 0
con2<-c( 1,  1,   0,    0,  0,  0,    0,      0,      0,     0,        0,        0) #gut 21
con<-con1-con2 #gut 0 v gut 21
fit2 <- contrasts.fit(fit, con)
fit2 <- eBayes(fit2)
b<-topTable(fit2, number=nrow(logCPMnorm),sort="none")
sum(b$adj.P.Val < 0.05) #859
summary(decideTests(fit2)) #505 up, 354 down

#       int gut  ovary  7   0  21A  gut:7  ovary:7  gut:0  ovary:0  gut:21A  ovary:21A
con1<-c( 1,  1,   0,    0,  0,  1,    0,      0,      0,     0,        1,        0) #gut 21A
con2<-c( 1,  1,   0,    0,  0,  0,    0,      0,      0,     0,        0,        0) #gut 21
con<-con1-con2 #gut 21A v gut 21
fit2 <- contrasts.fit(fit, con)
fit2 <- eBayes(fit2)
c<-topTable(fit2, number=nrow(logCPMnorm),sort="none")
sum(c$adj.P.Val < 0.05) #97
summary(decideTests(fit2)) #66 up, 31 down

#       int gut  ovary  7   0  21A  gut:7  ovary:7  gut:0  ovary:0  gut:21A  ovary:21A
con1<-c( 1,  1,   0,    0,  1,  0,    0,      0,      1,     0,        0,        0) #gut 0
con2<-c( 1,  1,   0,    1,  0,  0,    1,      0,      0,     0,        0,        0) #gut 7
con<-con1-con2 #gut 0 v gut 7
fit2 <- contrasts.fit(fit, con)
fit2 <- eBayes(fit2)
d<-topTable(fit2, number=nrow(logCPMnorm),sort="none")
sum(d$adj.P.Val < 0.05) #1974
summary(decideTests(fit2)) #1241 up, 733 down

#       int gut  ovary  7   0  21A  gut:7  ovary:7  gut:0  ovary:0  gut:21A  ovary:21A
con1<-c( 1,  1,   0,    0,  1,  0,    0,      0,      1,     0,        0,        0) #gut 0
con2<-c( 1,  1,   0,    0,  0,  1,    0,      0,      0,     0,        1,        0) #gut 21A
con<-con1-con2 #gut 0 v gut 21A
fit2 <- contrasts.fit(fit, con)
fit2 <- eBayes(fit2)
e<-topTable(fit2, number=nrow(logCPMnorm),sort="none")
sum(e$adj.P.Val < 0.05) #1091
summary(decideTests(fit2)) #416 up, 675 down ##but need to invert so 675 UP, 416 DOWN PLOT

#       int gut  ovary  7   0  21A  gut:7  ovary:7  gut:0  ovary:0  gut:21A  ovary:21A
con1<-c( 1,  1,   0,    1,  0,  0,    1,      0,      0,     0,        0,        0) #gut 7
con2<-c( 1,  1,   0,    0,  0,  1,    0,      0,      0,     0,        1,        0) #gut 21A
con<-con1-con2 #gut 7 v gut 21A
fit2 <- contrasts.fit(fit, con)
fit2 <- eBayes(fit2)
f<-topTable(fit2, number=nrow(logCPMnorm),sort="none")
sum(f$adj.P.Val < 0.05) #222
summary(decideTests(fit2)) #63 up, 159 down

sigGut<-a$adj.P.Val < 0.05 |
  b$adj.P.Val < 0.05 |
  c$adj.P.Val < 0.05 |
  d$adj.P.Val < 0.05 |
  e$adj.P.Val < 0.05 |
  f$adj.P.Val < 0.05
AdultGutByContrast<-data.frame(gt7v21=a$adj.P.Val,
                                  gt0v21=b$adj.P.Val,
                                  gt21Av21=c$adj.P.Val,
                                  gt0v7=d$adj.P.Val,
                                  gt0v21A=e$adj.P.Val,
                                  gt21Av7=f$adj.P.Val
)
dirGutByContrast<-data.frame(UPgt7v21=a$logFC > 0,
                                  UPgt0v21=b$logFC > 0,
                                  UPgt21Av21=c$logFC > 0,
                                  UPgt0v7=d$logFC > 0,
                                  UPgt0v21A=e$logFC < 0, #contrast is reversed
                                  UPgt21Av7=f$logFC < 0  #contrast is reversed
)

AdultGutByContrast_name<-data.frame(geneID = rownames(a),
                                  gt7v21=a$adj.P.Val,
                                  gt0v21=b$adj.P.Val,
                                  gt21Av21=c$adj.P.Val,
                                  gt0v7=d$adj.P.Val,
                                  gt0v21A=e$adj.P.Val,
                                  gt21Av7=f$adj.P.Val
)
dirGutByContrast_name<-data.frame(geneID = rownames(a),
                                  UPgt7v21=a$logFC > 0,
                                  UPgt0v21=b$logFC > 0,
                                  UPgt21Av21=c$logFC > 0,
                                  UPgt0v7=d$logFC > 0,
                                  UPgt0v21A=e$logFC < 0, #contrast is reversed
                                  UPgt21Av7=f$logFC < 0  #contrast is reversed
)

#sigGut <- d$adj.P.Val < 0.05

gutTraj<-data.frame(t7V21=a$logFC,t0V21=b$logFC,t21AV21=c$logFC)

gutTrajConsecutive<-data.frame(t7V21=a$logFC,t0v7=d$logFC,t21Av0=-(e$logFC)) #invert last one as the contrast is in the other direction

gutTrajFULL<-data.frame(gt7V21=a$logFC,gt0V21=b$logFC,gt21AV21=c$logFC,gt0v7=d$logFC,gt21Av0=-(e$logFC),gt21Av7=-(e$logFC))


######### ovary trajectories

#       int gut  ovary  7   0  21A  gut:7  ovary:7  gut:0  ovary:0  gut:21A  ovary:21A
con1<-c( 1,  0,   1,    1,  0,  0,    0,      1,      0,     0,        0,        0) #ovary 7
con2<-c( 1,  0,   1,    0,  0,  0,    0,      0,      0,     0,        0,        0) #ovary 21
con<-con1-con2 #ovary 7 v ovary 21
fit2 <- contrasts.fit(fit, con)
fit2 <- eBayes(fit2)
a<-topTable(fit2, number=nrow(logCPMnorm),sort="none")
sum(a$adj.P.Val < 0.05) #0
summary(decideTests(fit2)) #0 up, 0 down

#       int gut  ovary  7   0  21A  gut:7  ovary:7  gut:0  ovary:0  gut:21A  ovary:21A
con1<-c( 1,  0,   1,    0,  1,  0,    0,      0,      0,     1,        0,        0) #ovary 0
con2<-c( 1,  0,   1,    0,  0,  0,    0,      0,      0,     0,        0,        0) #ovary 21
con<-con1-con2 #ovary 0 v ovary 21
fit2 <- contrasts.fit(fit, con)
fit2 <- eBayes(fit2)
b<-topTable(fit2, number=nrow(logCPMnorm),sort="none")
sum(b$adj.P.Val < 0.05) #147
summary(decideTests(fit2)) #30 up, 117 down ##PLOT

#       int gut  ovary  7   0  21A  gut:7  ovary:7  gut:0  ovary:0  gut:21A  ovary:21A
con1<-c( 1,  0,   1,    0,  0,  1,    0,      0,      0,     0,        0,        1) #ovary 21A
con2<-c( 1,  0,   1,    0,  0,  0,    0,      0,      0,     0,        0,        0) #ovary 21
con<-con1-con2 #ovary 21A v ovary 21
fit2 <- contrasts.fit(fit, con)
fit2 <- eBayes(fit2)
c<-topTable(fit2, number=nrow(logCPMnorm),sort="none")
sum(c$adj.P.Val < 0.05) #16
summary(decideTests(fit2)) #11 up, 5 down

#       int gut  ovary  7   0  21A  gut:7  ovary:7  gut:0  ovary:0  gut:21A  ovary:21A
con1<-c( 1,  0,   1,    0,  1,  0,    0,      0,      0,     1,        0,        0) #ovary 0
con2<-c( 1,  0,   1,    1,  0,  0,    0,      1,      0,     0,        0,        0) #ovary 7
con<-con1-con2 #ovary 0 v ovary 7
fit2 <- contrasts.fit(fit, con)
fit2 <- eBayes(fit2)
d<-topTable(fit2, number=nrow(logCPMnorm),sort="none")
sum(d$adj.P.Val < 0.05) #16
summary(decideTests(fit2)) #6 up, 10 down

#       int gut  ovary  7   0  21A  gut:7  ovary:7  gut:0  ovary:0  gut:21A  ovary:21A
con1<-c( 1,  0,   1,    0,  1,  0,    0,      0,      0,     1,        0,        0) #ovary 0
con2<-c( 1,  0,   1,    0,  0,  1,    0,      0,      0,     0,        0,        1) #ovary 21A
con<-con1-con2 #ovary 0 v ovary 21A
fit2 <- contrasts.fit(fit, con)
fit2 <- eBayes(fit2)
e<-topTable(fit2, number=nrow(logCPMnorm),sort="none")
sum(e$adj.P.Val < 0.05) #53
summary(decideTests(fit2)) #8 up, 45 down ##BUT NEED INVERSE SO 45 UP, 8 DOWN: PLOT

#       int gut  ovary  7   0  21A  gut:7  ovary:7  gut:0  ovary:0  gut:21A  ovary:21A
con1<-c( 1,  0,   1,    1,  0,  0,    0,      1,      0,     0,        0,        0) #ovary 7
con2<-c( 1,  0,   1,    0,  0,  1,    0,      0,      0,     0,        0,        1) #ovary 21A
con<-con1-con2 #ovary 7 v ovary 21A
fit2 <- contrasts.fit(fit, con)
fit2 <- eBayes(fit2)
f<-topTable(fit2, number=nrow(logCPMnorm),sort="none")
sum(f$adj.P.Val < 0.05) #1
summary(decideTests(fit2)) #1 up, 0 down

sigOvary<-a$adj.P.Val < 0.05 |
  b$adj.P.Val < 0.05 |
  c$adj.P.Val < 0.05 |
  d$adj.P.Val < 0.05 |
  e$adj.P.Val < 0.05 |
  f$adj.P.Val < 0.05 

AdultOvaryByContrast<-data.frame(ot7v21=a$adj.P.Val,
                                    ot0v21=b$adj.P.Val,
                                    ot21Av21=c$adj.P.Val,
                                    ot0v7=d$adj.P.Val,
                                    ot0v21A=e$adj.P.Val,
                                    ot21Av7=f$adj.P.Val
)
dirOvaryByContrast<-data.frame(UPot7v21=a$logFC > 0,
                                    UPot0v21=b$logFC > 0,
                                    UPot21Av21=c$logFC > 0,
                                    UPot0v7=d$logFC > 0,
                                    UPot0v21A=e$logFC < 0, #contrast is reversed
                                    UPot21Av7=f$logFC < 0  #contrast is reversed
)

AdultOvaryByContrast_name<-data.frame(geneID = rownames(a),
                                    ot7v21=a$adj.P.Val,
                                    ot0v21=b$adj.P.Val,
                                    ot21Av21=c$adj.P.Val,
                                    ot0v7=d$adj.P.Val,
                                    ot0v21A=e$adj.P.Val,
                                    ot21Av7=f$adj.P.Val
)
dirOvaryByContrast_name<-data.frame(geneID = rownames(a),
                                    UPot7v21=a$logFC > 0,
                                    UPot0v21=b$logFC > 0,
                                    UPot21Av21=c$logFC > 0,
                                    UPot0v7=d$logFC > 0,
                                    UPot0v21A=e$logFC < 0, #contrast is reversed
                                    UPot21Av7=f$logFC < 0  #contrast is reversed
)
ovaryTraj<-data.frame(t7V21=a$logFC,t0V21=b$logFC,t21AV21=c$logFC)

ovaryTrajConsecutive<-data.frame(t7V21=a$logFC,t0v7=d$logFC,t21Av0=-(e$logFC)) #invert last one as the contrast is in the other direction

ovaryTrajFULL<-data.frame(ot7V21=a$logFC,ot0V21=b$logFC,ot21AV21=c$logFC,ot0v7=d$logFC,ot21Av0=-(e$logFC),ot21Av7=-(e$logFC))

####Save all tissue contrasts into single df.
AdultContrasts_pval<-cbind(AdultGutByContrast, AdultOvaryByContrast,AdultBrainByContrast)
AdultContrasts_LFC<-cbind(gutTrajFULL,ovaryTrajFULL,brainTrajFULL)
colnames(AdultContrasts_LFC) <- c("gt7V21LFC",   "gt0V21LFC" ,  "gt21AV21LFC", "gt0v7LFC",    "gt21Av0LFC" , "gt21Av7LFC",  "ot7V21LFC", "ot0V21LFC" , 
                                   "ot21AV21LFC", "ot0v7LFC" ,   "ot21Av0LFC",  "ot21Av7LFC" , "bt7V21LFC"  , "bt0V21LFC"  ,  "bt21AV21LFC" ,"bt0v7LFC" ,  
                                   "bt21Av0LFC" , "bt21Av7LFC")
AdultContrasts_pval_LFC<-cbind(AdultContrasts_pval,AdultContrasts_LFC)
rownames(AdultContrasts_pval_LFC)<-rownames(a)

#to save contrasts 
#write.csv(AdultContrasts_pval_LFC, '/media/raglandlab/ExtraDrive2/mheilig/cold_ramp_exp/AdultContrasts_pval_LFC.csv')

############## aggregate trajectory data into data frame for plotting

plotdat<-data.frame(brainTraj,tissue='brain')
plotdat<-rbind(plotdat,data.frame( gutTraj,tissue='gut' ))
plotdat<-rbind(plotdat,data.frame( ovaryTraj,tissue='ovary' ))
plotdat<-data.frame(plotdat,sigBrain=rep(sigBrain,3))
plotdat<-data.frame(plotdat,sigGut=rep(sigGut,3))
plotdat<-data.frame(plotdat,sigOvary=rep(sigOvary,3))
plotdat$t21V21<-0
plotdat$gene<-rep( rownames(f),3 )
plotdat<-data.frame(plotdat,
                    do.call("rbind", replicate(3, AdultBrainByContrast, simplify = FALSE)))
plotdat<-data.frame(plotdat,
                    do.call("rbind", replicate(3, AdultGutByContrast, simplify = FALSE)))
plotdat<-data.frame(plotdat,
                    do.call("rbind", replicate(3, AdultOvaryByContrast, simplify = FALSE)))
plotdat<-data.frame(plotdat,
                    do.call("rbind", replicate(3, dirGutByContrast, simplify = FALSE)))
plotdat<-data.frame(plotdat,
                    do.call("rbind", replicate(3, dirBrainByContrast, simplify = FALSE)))
plotdat<-data.frame(plotdat,
                    do.call("rbind", replicate(3, dirOvaryByContrast, simplify = FALSE)))

plotdat<-data.frame( plotdat %>%
                       pivot_longer(cols=c(1:3,8),values_to='LFCv21',names_to='temperature') )
plotdat$x=0
plotdat$x[plotdat$temperature=='t7V21']<-14
plotdat$x[plotdat$temperature=='t0V21']<-21
plotdat$x[plotdat$temperature=='t21AV21']<-42

plotdat<-plotdat %>% 
  mutate(consecSigGut=if_any(
    .cols = c(gt7v21, gt0v7, gt0v21A),
    .fns=~.x < 0.05
  ))

plotdat<-plotdat %>% 
  mutate(consecSigOvary=if_any(
    .cols = c(ot7v21, ot0v7, ot0v21A),
    .fns=~.x < 0.05
  ))

plotdat<-plotdat %>% 
  mutate(consecSigBrain=if_any(
    .cols = c(bt7v21, bt0v7, bt0v21A),
    .fns=~.x < 0.05
  ))

plotdat_adults<-plotdat ###use for trajectory plot starting on line 1649
#write.csv(plotdat_adults, '/media/raglandlab/ExtraDrive2/mheilig/cold_ramp_exp/plotdat_adults', row.names = FALSE)


################################################################################
########################NOW RUN LARVAL GUT ANALYSIS#############################
################################################################################

setwd('/media/raglandlab/ExtraDrive2/DmelTissueColdRNAseq/LarvalTissues/larv_counts')

#get sample information
metadata <- read.delim("/media/raglandlab/ExtraDrive2/mheilig/cold_ramp_exp/MappingSeqIdsToSampleIds.txt", stringsAsFactors = FALSE, skip = 1)
metadata# Format temperature to match adult format for countData 
metadata$temperature <- gsub("21A", "21AC", metadata$temperature)
metadata$temperature <- gsub("0", "0C", metadata$temperature)
metadata$temperature <- gsub("7", "7C", metadata$temperature)

######## Import transcript count data ####################

file_list<-list.files(pattern='*.out.tab')
file_list


# Create a named vector of new labels for use in R only

# Extract RNA number from filenames to match to metadata
rna_numbers <- sub("RNA_(\\d+)_.*", "\\1", file_list)
sequence_labels <- paste("RNA", rna_numbers)

# Match metadata rows (matches order with file_list)
matched_metadata <- metadata[match(sequence_labels, metadata$Sequence_results_label), ]
matched_metadata

countData <- c()
for (i in seq_along(file_list)) {
  file <- file_list[i]
  
  # Read STAR count file
  data <- read.table(file,
                     header = FALSE,
                     stringsAsFactors = FALSE,
                     skip = 4,
                     row.names = NULL)
  
  # 3rd column of RNAstar genecounts output is forward read count, correct for the library prep for this experiment
  # Keeping only geneID and forward read count
  data <- data[, -c(2, 4)]
  
  # Extract RNA_#_S# from filename
  rna_sample <- sub("(RNA_\\d+_S\\d+)_.*", "\\1", file)
  
  # Rename columns based on metadata and match adult naming
  col_name <- sprintf(
    "%d_Gut_%s_%s_Larva_%s_exp_count", # add Gut and Larva to name
    48 + as.numeric(rna_numbers[i]),   # Numerical ID starting at 49 since there were 48 adult samples
    matched_metadata$temperature[i],   # Temperature
    sub(".*-(R\\d)$", "\\1", matched_metadata$Sample_id[i]), # Replicate (R#)
    rna_sample                         # RNA_#_S# from filename
  )
  
  names(data) <- c("geneID", col_name)
  
  # Merge into countData
  if (length(countData) == 0) {
    countData <- data
  } else {
    countData <- merge(countData, data, by = "geneID")
  }
}
head(countData)

#filter transcripts not represented by at least one count in 50% of samples
filterMinCount<- function(x) {
  pres<-x >=1
  out=F
  if ((sum(pres)/length(pres)) >= 0.5) {out=T}
  return(out)
}
filterInd<-apply(countData[,-1],1,filterMinCount)
countData<-countData[filterInd,]
nrow(countData) #leaves 11866 genes

######## create DGElist object, check MDS for outliers, remove one sample #######

table.dge<-DGEList(counts=countData[,-1],genes=countData[,1])
table.dge<- calcNormFactors(table.dge)
table.dge$samples
#                                        group lib.size norm.factors
#49_Gut_21C_R1_Larva_RNA_1_S1_exp_count        1 27051565    1.0885224
#58_Gut_7C_R2_Larva_RNA_10_S10_exp_count       1 30145517    1.0381331
#59_Gut_7C_R3_Larva_RNA_11_S11_exp_count       1 27970051    1.2038910
#60_Gut_7C_R4_Larva_RNA_12_S12_exp_count       1 26123824    0.8444627
#61_Gut_21AC_R1_Larva_RNA_13_S13_exp_count     1 30123529    0.9056070
#62_Gut_21AC_R2_Larva_RNA_14_S14_exp_count     1 13601310    0.7918736
#63_Gut_21AC_R3_Larva_RNA_15_S15_exp_count     1 28077179    1.0090016
#64_Gut_21AC_R4_Larva_RNA_16_S16_exp_count     1 32014366    1.1269563
#50_Gut_21C_R2_Larva_RNA_2_S2_exp_count        1 26902450    1.2900648
#51_Gut_21C_R3_Larva_RNA_3_S3_exp_count        1 31511656    1.1766249
#52_Gut_21C_R4_Larva_RNA_4_S4_exp_count        1 31219777    1.4682752
#53_Gut_0C_R1_Larva_RNA_5_S5_exp_count         1 27603076    1.0211347
#54_Gut_0C_R2_Larva_RNA_6_S6_exp_count         1 24669448    0.8823523
#55_Gut_0C_R3_Larva_RNA_7_S7_exp_count         1  5737139    0.6625371 # low raw read counts, outlier on MDS plot
#56_Gut_0C_R4_Larva_RNA_8_S8_exp_count         1 23518577    0.8802647
#57_Gut_7C_R1_Larva_RNA_9_S9_exp_count         1 22613968    0.9114687

##55_Gut_0C_R3_Larva_RNA_7_S7_exp_count has low normalization factor and low raw read counts, outlier on MDS below

plotMDS(table.dge)

# Match temperature from renamed_files (same order as sample_cols)
cols<-names(countData)[-1]
syms <- names(countData)[-1]

cols[grepl("_0C_", cols)]    <- 'blue'
cols[grepl("_7C_", cols)]    <- 'green'
cols[grepl("_21C_", cols)]  <- 'black'
cols[grepl("_21AC_", cols)]  <- 'red'

# All samples are Gut, so all get the same symbol
syms[grepl("Gut", syms)] <- 0
syms <- as.numeric(syms)


# Extract sample info from renamed_files
labels <- sub(".*_(S\\d{1,2})_.*", "\\1", names(countData)[-1])
labels
#temperatures <- sub(".*_Gut_(\\d+|21A|0|7)_.*", "\\1", renamed_files)
#pdf('/media/raglandlab/ExtraDrive2/mheilig/cold_ramp_exp/LarvalGutMDSwBadSample.pdf')

# Plot MDS
plotMDS(table.dge, col=cols, pch=syms)

# Add text labels to each point
mds_coords <- plotMDS(table.dge, plot=FALSE)
text(mds_coords$x + 0.2, mds_coords$y, labels, cex=0.7)

# Add legend for temperature colors only (no tissue legend needed)
legend("topright", legend=c("21C", "7C", "0C", "21A"),
       col=c("black", "green", "blue", "red"), lty=1, cex=0.8)

dev.off()
#no obvious clustering by temperature


########## Read in mapping of samples to tissue/temperature combinations ###############
########## AND remove 'bad' sample from the dataframe ##################

# read in sampleInfo which is the same as metadata
sampleInfo <- read.delim("/media/raglandlab/ExtraDrive2/mheilig/cold_ramp_exp/MappingSeqIdsToSampleIds.txt", stringsAsFactors = FALSE, skip = 1)
sampleInfo

# Rename columns to match old format
names(sampleInfo) <- c("Sequence_results_label", "Sample_id", "Tissue", "stage", "Temperature")

# Capitalize Tissue to match old format
sampleInfo$Tissue <- "Gut"

# Format Sample_id to underscores 
sampleInfo$Sample_id <- gsub("-", "_", sampleInfo$Sample_id)

#Format Sample_id so temp in Sample_id has C after to match countData
sampleInfo$Sample_id <- gsub("21_", "21C_", sampleInfo$Sample_id)
sampleInfo$Sample_id <- gsub("0_", "0C_", sampleInfo$Sample_id)
sampleInfo$Sample_id <- gsub("7_", "7C_", sampleInfo$Sample_id)
sampleInfo$Sample_id <- gsub("21A_", "21AC_", sampleInfo$Sample_id)

sampleInfo

#'21A' is the recovery treatment at 21C, as in '21C After'

######Reorder sampleInfo to match columns in countData

# Extract column names from countData, excluding the first column
colnames_to_match <- colnames(countData)[-1]
# Extract the Sample_id-like substring from each column name
# This gets the part between the first and fourth underscore
extract_id <- function(x) {
  parts <- unlist(strsplit(x, "_"))
  paste(parts[2:4], collapse = "_")
}
matched_ids <- sapply(colnames_to_match, extract_id)

# Reorder sampleInfo based on matched_ids
sampleInfo <- sampleInfo[match(matched_ids, sampleInfo$Sample_id), ]
sampleInfo

#remove row for bad sample identified above
sampleInfo<-sampleInfo[!sampleInfo$Sample_id=="Gut_0C_R3",]

#reorder the temperature levels
sampleInfo$Temperature<-factor(sampleInfo$Temperature, levels = c("21C", "7", "0","21A"))
sampleInfo

###### create new dge object minus the 'bad' sample
badSample<-which(names(countData)=='55_Gut_0C_R3_Larva_RNA_7_S7_exp_count')
badSample
dge<-DGEList(counts=countData[,-c(1,badSample)],genes=countData[,1])
#extract cpm values for the normalizaiton step below
logCPM <- cpm(dge, log=TRUE, prior.count=3) #prior.count=3 suggested by limma user guide to 'to damp down the variances of logarithms of low counts'
rownames(logCPM)<-countData$geneID

# Convert to dataframe for output
if (is.matrix(logCPM)) {
  logCPM <- as.data.frame(logCPM)
}

#write.csv(logCPM, '/media/raglandlab/ExtraDrive2/mheilig/cold_ramp_exp/logCPM_larval_gut.csv', row.names = TRUE)


##############################################################
#### fit limma (trend) model ##########
##############################################################

library(limma)

dge<-DGEList(counts=countData[,-c(1,badSample)],genes=countData[,1])
# Normalize using edgeR's normalization factors as above
dge <- calcNormFactors(dge)
# Calculate log-transformed CPM (counts per million) values
logCPM <- cpm(dge, log=TRUE, prior.count=3) #prior.count=3 suggested by limma user guide to 'to damp down the variances of logarithms of low counts'
rownames(logCPM)<-countData$geneID
# Link sample metadata to count data columns (MDS was doing this using sample names)
sampleInfo$sampleID<-rownames(dge$samples)
#check to be sure count columns match with sample attributes 
sampleInfo
design<-model.matrix(~Temperature,data=sampleInfo)

#check correspondence b/t design and data columns
data.frame(colnames(logCPM),design)
fit <- lmFit(logCPM, design)
fit <- eBayes(fit, trend=TRUE)

# Each temperature vs 21C
results_7vs21C <- topTable(fit, coef="Temperature7", number=Inf) #coef=2
sum(results_7vs21C$adj.P.Val < 0.05)#25 

results_0vs21C <- topTable(fit, coef="Temperature0", number=Inf) #coef=3
sum(results_0vs21C$adj.P.Val < 0.05)#19 

results_21Avs21C <- topTable(fit, coef="Temperature21A", number=Inf) #coef=4
sum(results_21Avs21C$adj.P.Val < 0.05)#223 

# Count significant genes up/down for each comparison
summary(decideTests(fit))  
# 7°C vs 21°C 4 down, 21 up = 25 total as above
# 0°C vs 21°C  3 down, 16 up = 19 total as above
# 21A vs 21°C 65 down, 158 up = 223 total as above


### 7 v 21
#       int  7    0   21A   
con1<-c( 1,  1,   0,    0) # 7
con2<-c( 1,  0,   0,    0)# 21
con<-con1-con2 # 7 v  21
#same as con<-c(0,1,0,0) 
fit2 <- contrasts.fit(fit, con)
fit2 <- eBayes(fit2, trend = TRUE)
a<-topTable(fit2, number=nrow(logCPM),sort="none")
sum(a$adj.P.Val < 0.05)#25 matches above
summary(decideTests(fit2)) #21 up, 4 down

#       int  7    0   21A   
con1<-c( 1,  0,   1,    0) # 0
con2<-c( 1,  0,   0,    0) #21A
con<-con1-con2 # 0 v  21A
#same as con<-c(0,0,1,0)
fit2 <- contrasts.fit(fit, con)
fit2 <- eBayes(fit2, trend = TRUE)
b<-topTable(fit2, number=nrow(logCPM),sort="none")
sum(b$adj.P.Val < 0.05)#19 matches above
summary(decideTests(fit2)) #16 up, 3 down

#       int  7    0   21A   
con1<-c( 1,  0,   0,    1) # 21A
con2<-c( 1,  0,   0,    0) # 21
con<-con1-con2 # 21A v  21
fit2 <- contrasts.fit(fit, con)
fit2 <- eBayes(fit2, trend = TRUE)
c<-topTable(fit2, number=nrow(logCPMnorm),sort="none")
sum(c$adj.P.Val < 0.05)#223 as above
summary(decideTests(fit2)) #158 up, 65 down

#       int  7    0   21A   
con1<-c( 1,  0,   1,    0) # 0
con2<-c( 1,  1,   0,    0) # 7
con<-con1-con2 # 0 v  7
#same as con<-c(0,-1,1,0)  
fit2 <- contrasts.fit(fit, con)
fit2 <- eBayes(fit2, trend = TRUE)
d<-topTable(fit2, number=nrow(logCPMnorm),sort="none")
sum(d$adj.P.Val < 0.05)#0 
summary(decideTests(fit2)) #0up 0down

#       int  7    0   21A   
con1<-c( 1,  0,   1,    0) # 0
con2<-c( 1,  0,   0,    1) # 21A
con<-con1-con2 # 0 v  21A
fit2 <- contrasts.fit(fit, con)
fit2 <- eBayes(fit2, trend = TRUE)
e<-topTable(fit2, number=nrow(logCPMnorm),sort="none")
sum(e$adj.P.Val < 0.05)#414
summary(decideTests(fit2)) #175 up, 239 down but need to switch so 239 up, 175 down

#       int  7    0   21A   
con1<-c( 1,  1,   0,    0) # 7
con2<-c( 1,  0,   0,    1) # 21A
con<-con1-con2 # 7 v  21A
fit2 <- contrasts.fit(fit, con)
fit2 <- eBayes(fit2, trend = TRUE)
f<-topTable(fit2, number=nrow(logCPMnorm),sort="none")
sum(f$adj.P.Val < 0.05)#797
summary(decideTests(fit2)) # 401 up, 396 down but need to switch so 396 up 401 down
sigLarvGut_trend<-a$adj.P.Val < 0.05 |
  b$adj.P.Val < 0.05 |
  c$adj.P.Val < 0.05 |
  d$adj.P.Val < 0.05 |
  e$adj.P.Val < 0.05 |
  f$adj.P.Val < 0.05 
LarvGutByContrast_trend<-data.frame(lgt7v21=a$adj.P.Val,
                                       lgt0v21=b$adj.P.Val,
                                       lgt21Av21=c$adj.P.Val,
                                       lgt0v7=d$adj.P.Val,
                                       lgt0v21A=e$adj.P.Val,
                                       lgt21Av7=f$adj.P.Val
)
dirLarvGutByContrast_trend<-data.frame(UPlgt7v21=a$logFC > 0,
                                       UPlgt0v21=b$logFC > 0,
                                       UPlgt21Av21=c$logFC > 0,
                                       UPlgt0v7=d$logFC > 0,
                                       UPlgt0v21A=e$logFC < 0, #contrast is reversed
                                       UPlgt21Av7=f$logFC < 0  #contrast is reversed
)

LarvGutTraj_trend<-data.frame(t7V21=a$logFC,t0V21=b$logFC,t21AV21=c$logFC)

LarvGutTrajConsecutive_trend<-data.frame(t7V21=a$logFC,t0v7=d$logFC,t21Av0=-(e$logFC)) #invert last one as the contrast is in the other direction

LarvContrasts_pval<-data.frame(lgt7v21=a$adj.P.Val,
                               lgt0v21=b$adj.P.Val,
                               lgt21Av21=c$adj.P.Val,
                               lgt0v7=d$adj.P.Val,
                               lgt0v21A=e$adj.P.Val,
                               lgt21Av7=f$adj.P.Val
)
LarvContrasts_LFC<-data.frame(lgt7V21LFC=a$logFC,lgt0V21LFC=b$logFC,lgt21AV21LFC=c$logFC,lgt0v7LFC=d$logFC,lgt21Av0LFC=-(e$logFC),lgt21Av7LFC=-(e$logFC))

LarvContrasts_pval_LFC<-cbind(LarvContrasts_pval,LarvContrasts_LFC)
rownames(LarvContrasts_pval_LFC)<-rownames(a)

LarvGutByContrast_trend_NAMED<-data.frame(geneID = rownames(a),
                                             lgt7v21=a$adj.P.Val,
                                             lgt0v21=b$adj.P.Val,
                                             lgt21Av21=c$adj.P.Val,
                                             lgt0v7=d$adj.P.Val,
                                             lgt0v21A=e$adj.P.Val,
                                             lgt21Av7=f$adj.P.Val
)

#write.csv(LarvGutByContrast_trend_NAMED, '/media/raglandlab/ExtraDrive2/mheilig/cold_ramp_exp/LarvGutByContrast_trend_NAMED')

############## aggregate trajectory data into data frame for plotting

# Start with the larval gut trajectory data
plotdat <- data.frame(LarvGutTraj_trend, tissue='gut') #dont really need to indicate tissue since only gut

# Add the significance indicator
plotdat <- data.frame(plotdat, sigLarvGut_trend=sigLarvGut_trend)

# Add a column for the reference point (21°C baseline)
plotdat$t21V21 <- 0

# Add gene identifiers
plotdat$gene <- LarvGutByContrast_trend_NAMED$geneID

# Add the p-value data for each contrast (without geneID)
plotdat <- data.frame(plotdat, LarvGutByContrast_trend)

# Add the direction data for each contrast (without geneID)
plotdat <- data.frame(plotdat, dirLarvGutByContrast_trend)

# Pivot to long format for plotting
plotdat <- data.frame(plotdat %>%
                        pivot_longer(cols=c(t7V21, t0V21, t21AV21, t21V21),
                                     values_to='LFCv21', 
                                     names_to='temperature'))

# Create x-axis positions for time points
plotdat$x <- 0
plotdat$x[plotdat$temperature=='t7V21'] <- 14
plotdat$x[plotdat$temperature=='t0V21'] <- 21
plotdat$x[plotdat$temperature=='t21AV21'] <- 42

colnames(plotdat)

plotdat_larvGut<-plotdat ###use this for trajectories, see line 

######## (COUNTS FOR FIGURE 2) ###############

#### count numbers for sig DE (FDR < 0.05) across temperature transcripts in each tissue
countAll<-function(data) {
  # Skip the first column (geneID) if it exists
  if("geneID" %in% colnames(data)) {
    pval_cols <- data[, -1]  # Remove first column
  } else {
    pval_cols <- data
  }
  sig<-apply(pval_cols, 1, function(x) any(x < 0.05))
  sum(sig)
}

countAll(AdultGutByContrast_name) # 3359 in adult gut
countAll(AdultOvaryByContrast_name) #191 in adult ovary
countAll(AdultBrainByContrast_name) #9 in adult brain
countAll(LarvGutByContrast_trend_NAMED) #1043 in larval gut
#make df with sig genes only

filterSigGenes <- function(data) {
  # Assume first column is geneID, rest are p-values
  if("geneID" %in% colnames(data)) {
    pval_cols <- data[, -1]
  } else {
    pval_cols <- data
  }
  
  sig_genes <- apply(pval_cols, 1, function(x) any(x < 0.05))
  return(data[sig_genes, ])
}

# Use it on any tissue, should match above counts
AdultGutByContrast_filtered <- filterSigGenes(AdultGutByContrast_name)#3359
AdultOvaryByContrast_filtered <- filterSigGenes(AdultOvaryByContrast_name)#191
AdultBrainByContrast_filtered <- filterSigGenes(AdultBrainByContrast_name)#9
LarvGutByContrast_trend_NAMED_filtered <- filterSigGenes(LarvGutByContrast_trend_NAMED)#1043 UNIQUE DE genes in larval gut (1331 with qssmooth)


#get just geneIDs
sigGut_IDS<-AdultGutByContrast_filtered$geneID
sigOvary_IDS<-AdultOvaryByContrast_filtered$geneID
sigBrain_IDS<-AdultBrainByContrast_filtered$geneID
sigLarvGut_IDs<-LarvGutByContrast_trend_NAMED_filtered$geneID

# Calculate overlaps by geneIDs
gut_ovary <- intersect(sigGut_IDS, sigOvary_IDS) #62
gut_brain <- intersect(sigGut_IDS, sigBrain_IDS) #3
ovary_brain <- intersect(sigOvary_IDS, sigBrain_IDS) #1
all_three <- intersect(intersect(sigGut_IDS, sigOvary_IDS), sigBrain_IDS) #0

adult_larval_gut <- intersect(sigGut_IDS, sigLarvGut_IDs) #331

cat("Gut (3359), Ovary (191), Brain (9)\n")
cat("Gut & Ovary:", length(gut_ovary), "\n") #62
cat("Gut & Brain:", length(gut_brain), "\n") #3
cat("Ovary & Brain:", length(ovary_brain), "\n") #1
cat("All three tissues:", length(all_three), "\n") #0

cat("Adult and Larval Gut:", length(adult_larval_gut), "\n") #331

######## Count overlap in transcripts DE in both tissues in pair-wise comparisons 
######## AND test with Fisher Exact Test

countOverlap<-function(data1,data2) {
  sig1<-apply(data1,1,function (x) any(x<0.05))
  sig2<-apply(data2,1,function (x) any(x<0.05))
  sum(sig1 & sig2)
}

### Gut vs. Ovary
countOverlap(AdultGutByContrast,AdultOvaryByContrast) # 62 DE in gut and ovary

#              sig gut.    nsig gut
#sig ovary        a          b
#nsig ovary       c          d

a<-countOverlap(AdultGutByContrast,AdultOvaryByContrast)
b<-countAll(AdultOvaryByContrast) - a
c<-countAll(AdultGutByContrast) - a
d<-nrow(AdultGutByContrast) - a - b - c


# Create contingency table
contingency_table <- rbind(c(a, b), c(c, d))
rownames(contingency_table) <- c("sig ov", "nsig ov")
colnames(contingency_table) <- c("sig gut", "nsig gut")

print(contingency_table)


fisher.test(rbind(c(a,b),c(c,d)))


# Fisher's Exact Test for Count Data gut v ovary
# 
# data:  rbind(c(a, b), c(c, d))
# p-value = 0.01084
# alternative hypothesis: true odds ratio is not equal to 1
# 95 percent confidence interval:
#  1.085181 2.048638
# sample estimates:
# odds ratio 
#   1.497789 
#log2(1.497789)

### Gut vs. Brain
countOverlap(AdultGutByContrast,AdultBrainByContrast) #3 DE in gut and brain

#              sig gut.    nsig gut
#sig brain        a          b
#nsig brain       c          d

a<-countOverlap(AdultGutByContrast,AdultBrainByContrast)
b<-countAll(AdultBrainByContrast) - a
c<-countAll(AdultGutByContrast) - a
d<-nrow(AdultGutByContrast) - a - b - c

fisher.test(rbind(c(a,b),c(c,d)))
#Fisher's Exact Test for Count Data gut v brain

#data:  rbind(c(a, b), c(c, d))
#p-value = 0.4632
#alternative hypothesis: true odds ratio is not equal to 1
#95 percent confidence interval:
# 0.2505441 7.2581688
#sample estimates:
#odds ratio 
#   1.54911 
#log2(1.54911)

### Ovary vs.Brain

countOverlap(AdultOvaryByContrast,AdultBrainByContrast) #1 DE in gut and ovary

#              sig ovary     nsig ovary
#sig brain        a          b
#nsig brain       c          d

a<-countOverlap(AdultOvaryByContrast,AdultBrainByContrast)
b<-countAll(AdultBrainByContrast) - a
c<-countAll(AdultOvaryByContrast) - a
d<-nrow(AdultGutByContrast) - a - b - c

fisher.test(rbind(c(a,b),c(c,d)))
# Fisher's Exact Test for Count Data ovary vs brain
# 
# data:  rbind(c(a, b), c(c, d))
# p-value = 0.1182
# alternative hypothesis: true odds ratio is not equal to 1
# 95 percent confidence interval:
#   0.2000667 67.1390164
# sample estimates:
# odds ratio 
#   8.918919 

###Adult v Larval Gut

### Count overlap using all genes
countOverlap_all <- function(data1, data2, gene_col = "geneID") {
  # Get all unique genes from both datasets
  all_genes <- union(data1[[gene_col]], data2[[gene_col]])
  
  # Identify p-value columns
  pval_cols1 <- setdiff(names(data1), gene_col)
  pval_cols2 <- setdiff(names(data2), gene_col)
  
  # Check significance in data1
  sig1 <- data1[[gene_col]] %in% data1[[gene_col]][
    apply(data1[, pval_cols1, drop = FALSE], 1, function(x) any(x < 0.05, na.rm = TRUE))
  ]
  
  # Check significance in data2
  sig2 <- data2[[gene_col]] %in% data2[[gene_col]][
    apply(data2[, pval_cols2, drop = FALSE], 1, function(x) any(x < 0.05, na.rm = TRUE))
  ]
  
  # Create a data frame with all genes
  results <- data.frame(
    geneID = all_genes,
    sig_data1 = all_genes %in% data1[[gene_col]][sig1],
    sig_data2 = all_genes %in% data2[[gene_col]][sig2],
    in_data1 = all_genes %in% data1[[gene_col]],
    in_data2 = all_genes %in% data2[[gene_col]]
  )
  
  # Count overlap (both significant)
  sum(results$sig_data1 & results$sig_data2)
}

# Using all genes
all_genes <- union(AdultGutByContrast_name$geneID, LarvGutByContrast_trend_NAMED$geneID)
length(all_genes)

# Count significant in each
pval_cols_gut <- setdiff(names(AdultGutByContrast_name), "geneID")
pval_cols_larv <- setdiff(names(LarvGutByContrast_trend_NAMED), "geneID")

sig_gut_genes <- AdultGutByContrast_name$geneID[
  apply(AdultGutByContrast_name[, pval_cols_gut, drop = FALSE], 1, function(x) any(x < 0.05, na.rm = TRUE))
]

sig_larv_genes <- LarvGutByContrast_trend_NAMED$geneID[
  apply(LarvGutByContrast_trend_NAMED[, pval_cols_larv, drop = FALSE], 1, function(x) any(x < 0.05, na.rm = TRUE))
]

# Build contingency table with all genes
a <- length(intersect(sig_gut_genes, sig_larv_genes))  # sig in both
b <- length(setdiff(sig_larv_genes, sig_gut_genes))    # sig in larv only
c <- length(setdiff(sig_gut_genes, sig_larv_genes))    # sig in gut only
d <- length(all_genes) - a - b - c                      # not sig in either

contingency_table_all <- rbind(c(a, b), c(c, d))
rownames(contingency_table_all) <- c("sig Adult", "nsig Adult")
colnames(contingency_table_all) <- c("sig Larv", "nsig Larv")

print("All genes approach:")
print(contingency_table_all)

#sig Larv nsig Larv
#sig Adult       331       712
#nsig Adult     3028     10551

#Fisher's Exact Test for Count Data larv vs adult gut

fisher.test(contingency_table_all)

#data:  contingency_table_all
#p-value = 1.495e-11
#alternative hypothesis: true odds ratio is not equal to 1
#95 percent confidence interval:
# 1.408691 1.859842
#sample estimates:
#odds ratio 
#  1.619831


#Larv 0.9254169 1.2236005; all genes: 1.408691 1.859842
#ORplotdat<-data.frame(
#  comparison=c("GutToOvary","GutToBrain","OvaryToBrain", "AdultToLarvalGut"),
#  lower=log10(c(1.085181,0.2505441,0.2000667, 1.408691)),
#  upper=log10(c(2.048638,7.2581688,67.1390164, 1.859842))##7.2581688
#)

##plot with odds ratio
ORplotdat <- data.frame(
  comparison = c("GutToOvary", "GutToBrain", "OvaryToBrain", "AdultToLarvalGut"),
  OR = log10(c(1.497789, 1.54911, 8.918919, 1.619831)),  # Corrected odds ratios
  lower = log10(c(1.085181, 0.2505441, 0.2000667, 1.408691)),
  upper = log10(c(2.048638, 7.2581688, 67.1390164, 1.859842)))

ORplotdat$comparison<-factor(ORplotdat$comparison,levels=c("GutToOvary","GutToBrain","OvaryToBrain", "AdultToLarvalGut"))
#pdf("../plots/log10OR_DEgenes.pdf")
ggplot(ORplotdat) +
  geom_errorbar(aes(x=comparison,ymin=lower,ymax=upper), width=0.5) +
  scale_y_continuous(breaks = seq(-0.5, 2, by = .5))+
  theme_classic()+
  theme(axis.text.y = element_text(size = 18))


###add dot and dashed line for formatting
ggplot(ORplotdat, aes(x = comparison, y = OR)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.8) +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.3, linewidth = 0.8) +
  geom_point(size = 4, color = "black") +
  scale_y_continuous(breaks = seq(-1, 2, by = 0.5)) +
  labs(y = "log₁₀(Odds Ratio)", 
       x = "",
       title = "Enrichment of DE Gene Overlap") +
  theme_classic() +
  theme(axis.text.y = element_text(size = 18),
        axis.text.x = element_text(size = 14, angle = 45, hjust = 1, vjust = 1),
        axis.title.y = element_text(size = 16))
#dev.off()

########Look at contrasts

# Merge adult and larval pval_LFC dataframes by row names (full outer join)
merged_contrasts_pval_LFC <- merge(LarvContrasts_pval_LFC, AdultContrasts_pval_LFC, 
                                   by = "row.names", all = TRUE)

# Set the row names (merge creates a "Row.names" column)
rownames(merged_contrasts_pval_LFC) <- merged_contrasts_pval_LFC$Row.names
merged_contrasts_pval_LFC$Row.names <- NULL

#make pval and LFC temperature comparisons match in number order and make all v lowercase
colnames(merged_contrasts_pval_LFC) <- colnames(merged_contrasts_pval_LFC) %>%
  gsub("7V21LFC", "7v21LFC", .) %>%
  gsub("0V21LFC", "0v21LFC", .) %>%
  gsub("21AV21LFC", "21Av21LFC", .) %>%
  gsub("21Av0LFC", "0v21ALFC", .)

#make long format
merged_contrasts_pval_LFC_long <- merged_contrasts_pval_LFC %>%
  rownames_to_column("gene") %>%
  pivot_longer(
    cols = -gene,
    names_to = "column",
    values_to = "value"
  ) %>%
  mutate(source = case_when(
    str_detect(column, "^lgt") ~ "larval gut",
    str_detect(column, "^gt") ~ "adult gut",
    str_detect(column, "^ot") ~ "adult ovary",
    str_detect(column, "^bt") ~ "adult brain"),
    metric = ifelse(str_detect(column, "LFC"), "LFC", "pval"),
    temperature = str_remove(column, "^lgt|^gt|ot|bt") %>% str_remove("LFC$")
  ) %>%
  select(-column) %>%
  pivot_wider(
    names_from = metric,
    values_from = value
  ) %>%
  select(gene, pval, LFC, temperature, source)

merged_contrasts_LFC_long<- subset(merged_contrasts_pval_LFC_long, select = -pval)
merged_contrasts_pval_long<- subset(merged_contrasts_pval_LFC_long, select = -LFC)


lfc_wide <- merged_contrasts_LFC_long %>%
  pivot_wider(names_from = source, values_from = LFC) 

pval_wide <- merged_contrasts_pval_long %>%
  pivot_wider(names_from = source, values_from = pval) 


# Reshape to long format for comparison
lfc_long <- lfc_wide %>%
  pivot_longer(
    cols = c("larval gut", "adult ovary", "adult brain"),
    names_to = "tissue",
    values_to = "lfc"
  )

# Apply quadrant logic relative to adult gut
lfc_long <- lfc_long %>%
  mutate(
    Quadrant = case_when(
      lfc > 0 & `adult gut` > 0 ~ "Q1 (+,+)",
      lfc < 0 & `adult gut` > 0 ~ "Q2 (-,+)",
      lfc < 0 & `adult gut` < 0 ~ "Q3 (-,-)",
      lfc > 0 & `adult gut` < 0 ~ "Q4 (+,-)",
      TRUE ~ "Other"
    )
  )



# Join LFC and p-value data
lfc_wide <- lfc_wide %>%
  left_join(pval_wide, by = c("gene", "temperature"), suffix = c("", "_pval"))

assign_significance <- function(gut_pval, tissue_pval, tissue_name) {
  gut_sig <- !is.na(gut_pval) && gut_pval < 0.05
  tissue_sig <- !is.na(tissue_pval) && tissue_pval < 0.05
  
  if (gut_sig && tissue_sig) {
    return("both")
  } else if (gut_sig && !tissue_sig) {
    return("adult gut")
  } else if (!gut_sig && tissue_sig) {
    return(tissue_name)
  } else {
    return("none")
  }
}

# Apply the logic across tissues
lfc_wide <- lfc_wide %>%
  rowwise() %>%
  mutate(
    sig_vs_larval_gut = assign_significance(`adult gut_pval`, `larval gut_pval`, "larval gut"),
    sig_vs_adult_ovary = assign_significance(`adult gut_pval`, `adult ovary_pval`, "adult ovary"),
    sig_vs_adult_brain = assign_significance(`adult gut_pval`, `adult brain_pval`, "adult brain")
  ) %>%
  ungroup()


library(gridExtra)
library(dplyr)
library(ggplot2)


# Function to create correlation plot


create_correlation_plot <- function(data, temp, x_col, y_col, title_suffix) {
  # Filter for temperature
  plot_data <- data %>% filter(temperature == temp)
  
  # Calculate Pearson correlation
  cor_result <- tryCatch({
    cor.test(plot_data[[x_col]], plot_data[[y_col]], method = "pearson")
  }, error = function(e) NULL)
  
  # Correlation text
  if (!is.null(cor_result) && nrow(plot_data) >= 3) {
    pearson_r <- round(cor_result$estimate, 3)
    pearson_p <- format.pval(cor_result$p.value, digits = 3)
    cor_text <- paste0("Pearson r = ", pearson_r, ", p = ", pearson_p)
    show_line <- TRUE
  } else {
    cor_text <- paste0("N = ", nrow(plot_data), " (insufficient data)")
    show_line <- FALSE
  }
  
  # Assign quadrants
  plot_data <- plot_data %>%
    mutate(Quadrant = case_when(
      .data[[x_col]] > 0 & .data[[y_col]] > 0 ~ "Q1 (+,+)",
      .data[[x_col]] < 0 & .data[[y_col]] > 0 ~ "Q2 (-,+)",
      .data[[x_col]] < 0 & .data[[y_col]] < 0 ~ "Q3 (-,-)",
      .data[[x_col]] > 0 & .data[[y_col]] < 0 ~ "Q4 (+,-)",
      TRUE ~ "Other"
    ))
  
  # Count per quadrant
  quadrant_counts <- plot_data %>% dplyr::count(Quadrant)
  
  # Label positions
  label_df <- data.frame(
    Quadrant = c("Q1 (+,+)", "Q2 (-,+)", "Q3 (-,-)", "Q4 (+,-)"),
    x = c(Inf, -Inf, -Inf, Inf),
    y = c(Inf, Inf, -Inf, -Inf),
    hjust = c(1.1, -0.1, -0.1, 1.1),
    vjust = c(1.5, 1.5, -0.5, -0.5)
  ) %>%
    left_join(quadrant_counts, by = "Quadrant") %>%
    replace_na(list(n = 0)) %>%
    mutate(label = paste0("n=", n))
  
  # Base plot
  p <- ggplot(plot_data, aes(x = .data[[x_col]], y = .data[[y_col]])) +
    geom_point(alpha = 0.5) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray50")+
    xlim(-4, 4) +    # Set x-axis limits
    ylim(-7.5, 7.5)  # Set y-axis limits
  
  
  if (show_line) {
    p <- p + geom_smooth(method = "lm", se = TRUE, color = "blue", linewidth = 1)
  }
  
  # Add quadrant counts
  p <- p +
    geom_text(data = label_df, aes(x = x, y = y, label = label, hjust = hjust, vjust = vjust),
              inherit.aes = FALSE, size = 3.5, fontface = "bold") +
    labs(title = NULL,  # No temp in individual plot title #title = paste0(temp, " - ", title_suffix),
         subtitle = cor_text,
         x = paste(x_col, "LFC"),
         y = paste(y_col, "LFC")) +
    theme_minimal()
  
  return(p)
}

temps <- c("7v21", "0v7", "0v21A")

### Plot any gene DE in adult gut and/or the other tissue 
#### This was used for Figure 3
either_larval <- lfc_wide %>% filter(sig_vs_larval_gut %in% c("adult gut", "larval gut", "both"))
either_ovary  <- lfc_wide %>% filter(sig_vs_adult_ovary %in% c("adult gut", "adult ovary", "both"))
either_brain  <- lfc_wide %>% filter(sig_vs_adult_brain %in% c("adult gut", "adult brain", "both"))

plots_either <- c(
  lapply(temps, function(temp) create_correlation_plot(either_larval, temp, "larval gut", "adult gut", "All DE")),
  lapply(temps, function(temp) create_correlation_plot(either_ovary, temp, "adult ovary", "adult gut", "All DE")),
  lapply(temps, function(temp) create_correlation_plot(either_brain, temp, "adult brain", "adult gut", "All DE"))
)
correl_either <- grid.arrange(grobs = plots_either, ncol = 3, top = "All DE genes")
#ggsave(filename="/media/raglandlab/ExtraDrive2/mheilig/cold_ramp_exp/plots/CompositeConsecQuadDEinclusive.pdf", plot=correl_either, width=8, height=8, dpi=300)

### Look at additional correlations 
# Look at genes DE in other tissue (could also be DE in adult gut)
other_larval <- lfc_wide %>% filter(sig_vs_larval_gut %in% c("larval gut", "both"))
other_ovary  <- lfc_wide %>% filter(sig_vs_adult_ovary %in% c("adult ovary", "both"))
other_brain  <- lfc_wide %>% filter(sig_vs_adult_brain %in% c("adult brain", "both"))

plots_other <- c(
  lapply(temps, function(temp) create_correlation_plot(other_larval, temp, "larval gut", "adult gut", "Other DE")),
  lapply(temps, function(temp) create_correlation_plot(other_ovary, temp, "adult ovary", "adult gut", "Other DE")),
  lapply(temps, function(temp) create_correlation_plot(other_brain, temp, "adult brain", "adult gut", "Other DE"))
)
correl_other <- grid.arrange(grobs = plots_other, ncol = 3, top = "Other DE")

# Look at genes DE in BOTH tissues (must be shared)
both_larval <- lfc_wide %>% filter(sig_vs_larval_gut == "both")
both_ovary  <- lfc_wide %>% filter(sig_vs_adult_ovary == "both")
both_brain  <- lfc_wide %>% filter(sig_vs_adult_brain == "both")

plots_both <- c(
  lapply(temps, function(temp) create_correlation_plot(both_larval, temp, "larval gut", "adult gut", "Shared DE")),
  lapply(temps, function(temp) create_correlation_plot(both_ovary, temp, "adult ovary", "adult gut", "Shared DE")),
  lapply(temps, function(temp) create_correlation_plot(both_brain, temp, "adult brain", "adult gut", "Shared DE"))
)
correl_both <- grid.arrange(grobs = plots_both, ncol = 3, top = "Shared DE genes")

# Look at ALL genes
plots_all <- c(
  lapply(temps, function(temp) create_correlation_plot(lfc_wide, temp, "larval gut", "adult gut", "All Genes")),
  lapply(temps, function(temp) create_correlation_plot(lfc_wide, temp, "adult ovary", "adult gut", "All Genes")),
  lapply(temps, function(temp) create_correlation_plot(lfc_wide, temp, "adult brain", "adult gut", "All Genes"))
)
correl_all <- grid.arrange(grobs = plots_all, ncol = 3, top = "All Genes")

################Plot for trajectories for Fig. 4################################

##To save for larvae
plotTraj<-function(dat) {
  ggplot(dat, aes(x=x,y=LFCv21,group=gene)) +
    geom_line(show.legend = FALSE,alpha=0.03,color='black') + #previously black
    scale_x_continuous(breaks = c(0,14,21,42),labels=c(21,7,0,21)) +
    geom_vline(xintercept =c(14, 21, 42), linetype = "dashed", color = "grey")+
    labs(x=NULL,y="LFC versus 21C") + theme_classic() + ylim(-8,8)+ #got rid of x="Temperature" for combined plot
    theme(axis.text = element_text(size=18), #increasing font from orig
          axis.title=element_text(size=20))
}
plot_larv_gut_TRAJ<-plotTraj( plotdat_larvGut[plotdat_larvGut$tissue=='gut'  & plotdat_larvGut$sigLarvGut_trend,])+ ##changing plotdat_larvGut$lgt21Av7<0.05,
  ggplot2::annotate("text",
                    x = 3,
                    y = 6.5,
                    label = "# DE \n genes \n up:",
                    col = '#018571',
                    size = 14 / .pt)+
  annotate("text",
           x = 11,
           y = 6.5,
           label = "21",
           col = '#018571',
           size = 14 / .pt)+
  annotate("text",
           x = 3,
           y = -6.5,
           label = "# DE \n genes \n down:",
           col = '#a6611a',
           size = 14 / .pt)+
  annotate("text",
           x = 11,
           y = -6.5,
           label = "4",
           col = '#a6611a',
           size = 14 / .pt)+
  annotate("text",
           x = 17.5,
           y = 6.5,
           label = "0",
           col = '#018571',
           size = 14 / .pt)+
  annotate("text",
           x = 17.5,
           y = -6.5,
           label = "0",
           col = '#a6611a',
           size = 14 / .pt)+
  annotate("text",
           x = 30,
           y = 6.5,
           label = "239",
           col = '#018571',
           size = 14 / .pt)+
  annotate("text",
           x = 30,
           y = -6.5,
           label = "175",
           col = '#a6611a',
           size = 14 / .pt)+
  ggtitle("a. Larval Gut")+ theme(plot.title = element_text(size = 20, face = "bold", hjust = 0.5))

plot_larv_gut_TRAJ

##To save for adult gut ; 
plotTraj<-function(dat) {
  ggplot(dat, aes(x=x,y=LFCv21,group=gene)) +
    geom_line(show.legend = FALSE,alpha=0.03,color='black') + #previously black
    scale_x_continuous(breaks = c(0,14,21,42),labels=c(21,7,0,21)) +
    geom_vline(xintercept =c(14, 21, 42), linetype = "dashed", color = "grey")+
    labs(x=NULL,y=NULL) + theme_classic() + ylim(-8,8)+ #got rid of x="Temperature" for combined plot and LFC
    theme(axis.text.y = element_blank(), #get rid of y-axis numbers
          axis.text = element_text(size=18), #increasing font from orig
          axis.title=element_text(size=20))
}
plot_adult_gut_TRAJ<-plotTraj( plotdat_adults[plotdat_adults$tissue=='gut'  & plotdat_adults$sigGut,] )+ #want alpha=0.3 as above; want to get rid of y-axis title and y-axis numbers (ticks ok) 
  ggplot2::annotate("text",
                    x = 6,
                    y = 6.5,
                    label = "297",
                    col = '#018571',
                    size = 14 / .pt)+
  annotate("text",
           x = 6,
           y = -6.5,
           label = "307",
           col = '#a6611a',
           size = 14 / .pt)+
  annotate("text",
           x = 17.5,
           y = 6.5,
           label = "1241",
           col = '#018571',
           size = 14 / .pt)+
  annotate("text",
           x = 17.5,
           y = -6.5,
           label = "733",
           col = '#a6611a',
           size = 14 / .pt)+
  annotate("text",
           x = 30,
           y = 6.5,
           label = "675",
           col = '#018571',
           size = 14 / .pt)+
  annotate("text",
           x = 30,
           y = -6.5,
           label = "416",
           col = '#a6611a',
           size = 14 / .pt)+
  ggtitle("b. Adult Gut")+ theme(plot.title = element_text(size = 20, face = "bold", hjust = 0.5))
plot_adult_gut_TRAJ

##To save for adult ovary 
plotTraj<-function(dat) {
  ggplot(dat, aes(x=x,y=LFCv21,group=gene)) +
    geom_line(show.legend = FALSE,alpha=0.1,color='black') + #previously black
    scale_x_continuous(breaks = c(0,14,21,42),labels=c(21,7,0,21)) +
    geom_vline(xintercept =c(14, 21, 42), linetype = "dashed", color = "grey")+
    labs(x=NULL,y=NULL) + theme_classic() + ylim(-8,8)+ #got rid of x="Temperature" for combined plot and LFC
    theme(axis.text.y = element_blank(), #get rid of y-axis numbers
          axis.text = element_text(size=18), #increasing font from orig
          axis.title=element_text(size=20))
}

plot_adult_ovary_TRAJ<-plotTraj( plotdat_adults[plotdat_adults$tissue=='ovary'  & plotdat_adults$sigOvary,] )+ 
  ggplot2::annotate("text",
                    x = 6,
                    y = 6.5,
                    label = "0",
                    col = '#018571',
                    size = 14 / .pt)+
  annotate("text",
           x = 6,
           y = -6.5,
           label = "0",
           col = '#a6611a',
           size = 14 / .pt)+
  annotate("text",
           x = 17.5,
           y = 6.5,
           label = "6",
           col = '#018571',
           size = 14 / .pt)+
  annotate("text",
           x = 17.5,
           y = -6.5,
           label = "10",
           col = '#a6611a',
           size = 14 / .pt)+
  annotate("text",
           x = 30,
           y = 6.5,
           label = "45",
           col = '#018571',
           size = 14 / .pt)+
  annotate("text",
           x = 30,
           y = -6.5,
           label = "8",
           col = '#a6611a',
           size = 14 / .pt)+
  ggtitle("c. Adult Ovary")+ theme(plot.title = element_text(size = 20, face = "bold", hjust = 0.5))
plot_adult_ovary_TRAJ


##To save for adult brain ; 
plotTraj<-function(dat) {
  ggplot(dat, aes(x=x,y=LFCv21,group=gene)) +
    geom_line(show.legend = FALSE,alpha=0.1,color='black') + #previously black
    scale_x_continuous(breaks = c(0,14,21,42),labels=c(21,7,0,21)) +
    geom_vline(xintercept =c(14, 21, 42), linetype = "dashed", color = "grey")+
    labs(x=NULL,y=NULL) + theme_classic() + ylim(-8,8)+ #got rid of x="Temperature" for combined plot and LFC
    theme(axis.text.y = element_blank(), #get rid of y-axis numbers
          axis.text = element_text(size=18), #increasing font from orig
          axis.title=element_text(size=20))
}
plot_adult_brain_TRAJ<-plotTraj( plotdat_adults[plotdat_adults$tissue=='brain'  & plotdat_adults$sigBrain,] )+ #want alpha=0.1; want to get rid of y-axis title and y-axis numbers (ticks ok) 
  annotate("text",
           x = 6,
           y = 6.5,
           label = "2",
           col = '#018571',
           size = 14 / .pt)+
  annotate("text",
           x = 6,
           y = -6.5,
           label = "0",
           col = '#a6611a',
           size = 14 / .pt)+
  annotate("text",
           x = 17.5,
           y = 6.5,
           label = "0",
           col = '#018571',
           size = 14 / .pt)+
  annotate("text",
           x = 17.5,
           y = -6.5,
           label = "0",
           col = '#a6611a',
           size = 14 / .pt)+
  annotate("text",
           x = 30,
           y = 6.5,
           label = "2",
           col = '#018571',
           size = 14 / .pt)+
  annotate("text",
           x = 30,
           y = -6.5,
           label = "1",
           col = '#a6611a',
           size = 14 / .pt)+
  ggtitle("d. Adult Brain")+ theme(plot.title = element_text(size = 20, face = "bold", hjust = 0.5))

plot_adult_brain_TRAJ

library(cowplot)

combined_TRAJ_plot<-plot_grid(plot_larv_gut_TRAJ, plot_adult_gut_TRAJ, plot_adult_ovary_TRAJ, plot_adult_brain_TRAJ, nrow=1, ncol=4, rel_widths=c(1.2, 1, 1, 1))

combined_TRAJ_plot

#ggsave(filename="/media/raglandlab/ExtraDrive2/mheilig/cold_ramp_exp/plots/combined_TRAJ_ALL_VERT.pdf", plot=combined_TRAJ_plot, width=4916, height=1525, unit="px", dpi=300)

aligned_traj<-align_plots(plot_larv_gut_TRAJ, plot_adult_gut_TRAJ, plot_adult_ovary_TRAJ, plot_adult_brain_TRAJ, align = "h", axis = "l")

# Combine the aligned plots using plotlist
combined_TRAJ_plot <- plot_grid(
  plotlist = aligned_traj,
  ncol = 4,
  rel_widths = c(1, 1, 1, 1),
  panel_spacing = unit(0, "cm")
)

combined_TRAJ_plot<-plot_grid(
  aligned_traj[[1]], aligned_traj[[2]], aligned_traj[[3]], aligned_traj[[4]],
  ncol = 4,
  rel_widths = c(1.1, .93, .93, .93), # Optional: ensure equal widths
  panel_spacing = unit(0, "cm")
)
combined_TRAJ_plot


##########Supplemental Figure 2 -- within tissue correlations##################

get_within_tissue_DE_any <- function(
    df,
    lfc_plot_x, lfc_plot_y,
    pval_cols,
    alpha = 0.05
) {
  
  df %>%
    dplyr::filter(
      !is.na(.data[[lfc_plot_x]]),
      !is.na(.data[[lfc_plot_y]]),
      if_any(all_of(pval_cols), ~ .x < alpha)
    )
}

gut_anyDE <- get_within_tissue_DE_any(
  merged_contrasts_pval_LFC,
  lfc_plot_x = "gt7v21LFC",
  lfc_plot_y = "gt0v7LFC",
  pval_cols = c(
    "gt7v21",
    "gt0v7",
    "gt0v21",
    "gt21Av21",
    "gt0v21A",
    "gt21Av7"
  )
)

ovary_anyDE <- get_within_tissue_DE_any(
  merged_contrasts_pval_LFC,
  lfc_plot_x = "ot7v21LFC",
  lfc_plot_y = "ot0v7LFC",
  pval_cols = c(
    "ot7v21",
    "ot0v7",
    "ot0v21",
    "ot21Av21",
    "ot0v21A",
    "ot21Av7"
  )
)

larval_anyDE <- get_within_tissue_DE_any(
  merged_contrasts_pval_LFC,
  lfc_plot_x = "lgt7v21LFC",
  lfc_plot_y = "lgt0v7LFC",
  pval_cols = c(
    "lgt7v21",
    "lgt0v7",
    "lgt0v21",
    "lgt21Av21",
    "lgt0v21A",
    "lgt21Av7"
  )
)

p_gut_anyDE <- plot_within_tissue(
  gut_anyDE,
  lfc_7v21 = "gt7v21LFC",
  lfc_0v7  = "gt0v7LFC",
  title = expression(bold("b)") ~  "Adult gut")) #: within-tissue LFC correlation (any gene DE)"))

p_gut_anyDE

p_larval_anyDE <- plot_within_tissue(
  larval_anyDE,
  lfc_7v21 = "lgt7v21LFC",
  lfc_0v7  = "lgt0v7LFC",
  title = expression(bold("a)") ~ "Larval gut")) #: within-tissue LFC correlation (any gene DE)"))
p_larval_anyDE

p_ovary_anyDE <- plot_within_tissue(
  ovary_anyDE,
  lfc_7v21 = "ot7v21LFC",
  lfc_0v7  = "ot0v7LFC",
  title = expression(bold("c)") ~ "Adult ovary")) #: within-tissue LFC correlation (any gene DE)"))

p_ovary_anyDE

combined_correlation <-
  (p_larval_anyDE + p_gut_anyDE + p_ovary_anyDE) +
  plot_annotation(
    title = "Within-tissue LFC correlations (pre- vs post- CTmin)",
    theme = theme(
      plot.title = element_text(size = 18, hjust = 0.5)
    )
  ) +
  plot_layout(axis_titles = "collect") &
  labs(
    x = expression("Pre-CTmin LFC (7" * degree * "C vs 21" * degree * "C)"),
    y = expression("Post-CTmin LFC (0" * degree * "C vs 7" * degree * "C)")
  )

combined_correlation


##################### generate heat maps for trajectories of 'significant' genes for gut and ovary ######################
# no need for brain, too few transcripts

#chopping function for heatmap display
chop<-function(x,thresh=2) {
  elchop<-function(y) {
    if (is.na(y)==FALSE & abs(y) > thresh) {
      if (y > thresh) {y<-thresh}
      if (y < -thresh) {y<--thresh}
    }
    return(y)
  }
  sapply(x,elchop)
}

library(RColorBrewer)
library(gplots)
library(R.devices)

pcolors<-brewer.pal(10,"BrBG")

#function for plotting heatmaps using the row dendrogram of the supplied data
# plotHeatmap<-function(mat,thresh=2) {
#   mat<-as.matrix(mat)
#   choppedData<-apply(mat,2,chop,thresh=thresh)
#   suppressGraphics( clus<-heatmap.2(mat,Colv=F) )
#   heatmap.2(choppedData,col=pcolors,trace="none",Colv=F,Rowv=clus$rowDendrogram,density.info='density')
# }

#function for plotting heatmaps using a row dendogram from a specified list output from clustering with heatmap.2
plotHeatmap<-function(mat,clus,thresh=2) {
  mat<-as.matrix(mat)
  choppedData<-apply(mat,2,chop,thresh=thresh)
  heatmap.2(choppedData,col=pcolors,trace="none",Colv=F,Rowv=clus$rowDendrogram,density.info='density')
}

#plot heatmaps for all tissues for transcripts DE in guts
mat<-as.matrix(gutTraj[sigGut,])
clus<-heatmap.2(mat,Colv=F)
#pdf('../plots/HeatmapSigGutInGut.pdf')
plotHeatmap(gutTraj[sigGut,],clus)
#dev.off()

#pdf('../plots/HeatmapSigGutInOvary.pdf')
plotHeatmap(ovaryTraj[sigGut,],clus)
#dev.off()

#pdf('../plots/HeatmapSigGutInBrain.pdf')
plotHeatmap(brainTraj[sigGut,],clus)
#dev.off()

#plot heatmaps for all tissues for transcripts DE in ovary
mat<-as.matrix(ovaryTraj[sigOvary,])
clus<-heatmap.2(mat,Colv=F)
#pdf('../plots/HeatmapSigOvaryInOvary.pdf')
plotHeatmap(ovaryTraj[sigOvary,],clus)
#dev.off()

#pdf('../plots/HeatmapSigOvaryInGut.pdf')
plotHeatmap(gutTraj[sigOvary,],clus)
#dev.off()

#pdf('../plots/HeatmapSigOvaryInBrain.pdf')
plotHeatmap(brainTraj[sigOvary,],clus)
#dev.off()

#####################################################################

##Combined heatmap plotting relative to 21oC
datarel21<-data.frame(gutTraj$t7V21,ovaryTraj$t7V21,brainTraj$t7V21, gutTraj$t0V21, ovaryTraj$t0V21, brainTraj$t0V21, gutTraj$t21AV21, ovaryTraj$t21AV21, brainTraj$t21AV21)
head(datarel21,1)

##p<0.01 for any contrast in any tissue for background visualization 
mat <- as.matrix(datarel21[
  AdultGutByContrast$gt7v21 < 0.01 | AdultGutByContrast$gt0v21 < 0.01 | 
    AdultGutByContrast$gt21Av21 < 0.01 | AdultGutByContrast$gt0v7 < 0.01 | 
    AdultGutByContrast$gt0v21A < 0.01 | AdultGutByContrast$gt21Av7 < 0.01 |
    AdultOvaryByContrast$ot7v21 < 0.01 | AdultOvaryByContrast$ot0v21 < 0.01 | 
    AdultOvaryByContrast$ot21Av21 < 0.01 | AdultOvaryByContrast$ot0v7 < 0.01 | 
    AdultOvaryByContrast$ot0v21A < 0.01 | AdultOvaryByContrast$ot21Av7 < 0.01 |
    AdultBrainByContrast$bt7v21 < 0.01 | AdultBrainByContrast$bt0v21 < 0.01 | 
    AdultBrainByContrast$bt21Av21 < 0.01 | AdultBrainByContrast$bt0v7 < 0.01 | 
    AdultBrainByContrast$bt0v21A < 0.01 | AdultBrainByContrast$bt21Av7 < 0.01,
])

head(mat,1)
dev.off()
##if p<.05
#mat<-as.matrix(data21v7v0v21A[AdultGutByContrast$gt7v21 < 0.05|AdultGutByContrast$gt0v7 < 0.05|AdultGutByContrast$gt0v21A < 0.05|AdultOvaryByContrast$ot7v21 < 0.05|AdultOvaryByContrast$ot0v7 < 0.05|AdultOvaryByContrast$ot0v21A < 0.05|AdultBrainByContrast$bt7v21 < 0.05|AdultBrainByContrast$bt0v7 < 0.05|AdultBrainByContrast$bt0v21A < 0.05,])
# Clean up column names -  order is:
# Columns 1-3: 7v21 (Gut, Ovary, Brain)
# Columns 4-6: 0v7 (Gut, Ovary, Brain) 
# Columns 7-9: 21Av0 (Gut, Ovary, Brain)
colnames(mat) <- c(
  "Gut", "Ovary", "Brain",
  "Gut", "Ovary", "Brain", 
  "Gut", "Ovary", "Brain"
)

# The rownames of mat are actually row indices from the original data
row_indices <- as.numeric(rownames(mat))

#can get the corresponding gene names from group_means
#corresponding_genes <- rownames(group_means)[row_indices]

# Add the actual gene names to mat
#rownames(mat) <- corresponding_genes

# Check dimensions
cat("Matrix dimensions after cleaning:", dim(mat), "\n")

# Plot the combined heatmap with correct dendrogram settings
clus <- heatmap.2(mat, Colv=FALSE, dendrogram="row")

plotHeatmap(mat, clus, thresh=2)

# Enhanced version with better visualization
library(gplots)
library(RColorBrewer)

####add labels
plotCombinedHeatmapWithMtext <- function(mat, thresh=2) {
  # Apply chopping
  choppedData <- apply(mat, 2, chop, thresh=thresh)
  
  # Create color breaks for better contrast
  pcolors<-brewer.pal(10,"BrBG")
  
  # Add column separation lines to visually group temperatures
  colsep <- c(3, 6)  # Separate after columns 3 and 6
  
  # Create the heatmap with extra top margin
  par(oma=c(0,0,2,0))  # Add outer margin at top
  #heatmap.2(choppedData,col=pcolors,trace="none",Colv=F,Rowv=clus$rowDendrogram,density.info='density')
  heatmap.2(choppedData, 
            col=(pcolors),  #rev(pcolors) Reverse so red=up, blue=down
            trace="none", 
            Colv=FALSE,
            Rowv=clus$rowDendrogram,
           # dendrogram="row",  # Only cluster rows
            density.info='none',
            colsep=colsep,
            sepcolor="white",
            sepwidth=c(0.05, 0.05),
            margins=c(8, 8),  
            cexCol=1.0,
            key.title="Log2 FC")
  
  # Add temperature labels in the outer margin
  # Calculate relative positions (0 to 1 scale)
  mtext("7°C vs 21°C", side=3, outer=TRUE, at=0.37, line=-5, cex=.8, font=2)  # 1/6 across
  mtext("0°C vs 21°C", side=3, outer=TRUE, at=0.56, line=-5, cex=.8, font=2)    # 3/6 across  
  mtext("21A°C vs 21°C", side=3, outer=TRUE, at=0.75, line=-5, cex=.8, font=2) # 5/6 across
  
  par(oma=c(0,0,0,0))  # Reset outer margins
}

plotCombinedHeatmapWithMtext(mat)


##########################################################################################################################################
######################## Plots of full set of trajectories for 'significant' genes for all tissues (see Figure 4)#######################
##########################################################################################################################################
plotTraj<-function(dat) {
  ggplot(dat, aes(x=x,y=LFCv21,group=gene)) +
    geom_line(show.legend = FALSE,alpha=0.1,color='darkgrey') + #previously black
    scale_x_continuous(breaks = c(0,14,21,42),labels=c(21,7,0,21)) +
    geom_vline(xintercept =c(14, 21, 42), linetype = "dashed", color = "grey")+
    labs(x="Temperature",y="log fold change versus 21C") + theme_classic() + ylim(-6.2,6.2)+
    theme(axis.text = element_text(size=18), #increasing font from orig
          axis.title=element_text(size=20))
}

#sum(sigGut) #n=3359
#pdf("../plots/TrajSigGutInGut.pdf")
plotTraj( plotdat[plotdat$tissue=='gut'  & plotdat$sigGut,] )
dev.off()

##plot based on consecutive sig genes only
plotTraj( plotdat[plotdat$tissue=='gut'  & plotdat$consecSigGut,] )
plotTraj( plotdat[plotdat$tissue=='ovary'  & plotdat$consecSigOvary,] )
plotTraj( plotdat[plotdat$tissue=='brain'  & plotdat$consecSigBrain,] )

###try with color

plotTrajColor <- function(dat) {
  dat$color <- ifelse(dat$consecSigGut & dat$LFCv21 > 0, "#003C30",  # significantly up
                      ifelse(dat$consecSigGut & dat$LFCv21 < 0, "#543005",  # significantly down
                             "grey"))  # not significant
  
  ggplot(dat, aes(x = x, y = LFCv21, group = gene, color = color)) +
    geom_line(show.legend = FALSE, alpha = 0.1) +
    scale_x_continuous(breaks = c(0, 14, 21, 42), labels = c(21, 7, 0, 21)) +
    scale_color_identity() +
    labs(x = "Temperature", y = "log fold change versus 21C") +
    theme_classic() +
    ylim(-6.2, 6.2)
}

plotTrajColor(plotdat[plotdat$tissue == 'gut' & plotdat$consecSigGut, ])
#try adding temperature specificity
# Step 1: Get the genes that are significant in gut at t7V21
gt7V21_sig <- plotdat[plotdat$tissue=='gut' & plotdat$temperature=='t7V21' & plotdat$gt7v21 <= 0.05, 'gene']

# Step 2: Count positive and negative LFC at t7V21 time point
ref_data <- plotdat[plotdat$tissue=='gut' & plotdat$gene %in% gt7V21_sig & plotdat$temperature=='t7V21', ]
pos_count <- sum(ref_data$LFCv21 > 0, na.rm = TRUE)
neg_count <- sum(ref_data$LFCv21 < 0, na.rm = TRUE)

# Step 3: Plot all time points for those genes (but only gut tissue)
plotTraj(plotdat[plotdat$tissue=='gut' & plotdat$gene %in% gt7V21_sig, ])

#pdf("../plots/TrajSigGutInOvary.pdf")
plotTraj( plotdat[plotdat$tissue=='ovary'  & plotdat$sigGut,] )
#dev.off()

#pdf("../plots/TrajSigGutInBrain.pdf")
plotTraj( plotdat[plotdat$tissue=='brain'  & plotdat$sigGut,] )
#dev.off()

#sum(sigOvary) #n=191
#pdf("../plots/TrajSigOvaryInOvary.pdf")
plotTraj( plotdat[plotdat$tissue=='ovary'  & plotdat$sigOvary,] )
dev.off()

#pdf("../plots/TrajSigOvaryInGut.pdf")
plotTraj( plotdat[plotdat$tissue=='gut'  & plotdat$sigOvary,] )
#dev.off()

#pdf("../plots/TrajSigOvaryInBrain.pdf")
plotTraj( plotdat[plotdat$tissue=='brain'  & plotdat$sigOvary,] )
#dev.off()

#sig in brain plotted with colors b/c there are few enough to track similar transcripts
#sum(sigBrain) #n=9
#pdf("../plots/TrajSigBrainInBrain.pdf")
ggplot(plotdat[plotdat$tissue=='brain'  & plotdat$sigBrain
               ,], aes(x=x,y=LFCv21,color=gene)) +
  geom_line(show.legend = FALSE) +  scale_x_continuous(breaks = c(0,14,21,42),labels=c(21,7,0,21)) +
  labs(x="Temperature",y="log fold change versus 21C") + theme_classic() + ylim(-6.2,6.2)
#dev.off()
plotdat_all<-plotdat
plotdat_all$all<-TRUE
##remove plotdat$sigBrai
ggplot(plotdat[plotdat_all$tissue=='gut'  & plotdat_all$all
               ,], aes(x=x,y=LFCv21,color=gene)) +
  geom_line(show.legend = FALSE) +  scale_x_continuous(breaks = c(0,14,21,42),labels=c(21,7,0,21)) +
  labs(x="Temperature",y="log fold change versus 21C") + theme_classic() + ylim(-6.2,6.2)
###try with dplyr
library(dplyr)
plotdat_brain <- plotdat_all %>%
  filter(tissue == 'brain', all == TRUE) %>%
  mutate(color_var = ifelse(sigBrain, gene, "non_significant"))

ggplot(plotdat_brain, aes(x = x, y = LFCv21, color = color_var, group = gene)) +
  geom_line(show.legend = FALSE) +
  scale_color_manual(values = c("non_significant" = "grey70", 
                                # Add colors for each significant gene
                                setNames(rainbow(length(unique(plotdat_brain$gene[plotdat_brain$sigBrain]))), 
                                         unique(plotdat_brain$gene[plotdat_brain$sigBrain])))) +
  scale_x_continuous(breaks = c(0, 14, 21, 42), labels = c(21, 7, 0, 21)) +
  labs(x = "Temperature", y = "log fold change versus 21C") +
  theme_classic() +
  ylim(-6.2, 6.2)

# #plot with legend
#XXX - need to figure out which gene is which, maybe bold the ones that are consistent
#pdf("../plots/TrajSigBrainInBrainWLegend.pdf")
ggplot(plotdat[plotdat$tissue=='brain'  & plotdat$sigBrain
               ,], aes(x=x,y=LFCv21,color=gene)) +
  geom_line(show.legend = T) +  scale_x_continuous(breaks = c(0,14,21,42),labels=c(21,7,0,21)) +
  labs(x="Temperature",y="log fold change versus 21C") + theme_classic() + ylim(-6.2,6.2)
#dev.off()
# 
# pdf("../plots/TrajSigBrainInGut.pdf")
ggplot(plotdat[plotdat$tissue=='gut'  & plotdat$sigBrain
               ,], aes(x=x,y=LFCv21,color=gene)) +  
  geom_line(show.legend = FALSE) +  scale_x_continuous(breaks = c(0,14,21,42),labels=c(21,7,0,21)) +
  labs(x="Temperature",y="log fold change versus 21C") + theme_classic() + ylim(-6.2,6.2)
# dev.off()
# 
# pdf("../plots/TrajSigBrainInOvary.pdf")
ggplot(plotdat[plotdat$tissue=='ovary'  & plotdat$sigBrain
               ,], aes(x=x,y=LFCv21,color=gene)) +  
  geom_line(show.legend = FALSE) +  scale_x_continuous(breaks = c(0,14,21,42),labels=c(21,7,0,21)) +
  labs(x="Temperature",y="log fold change versus 21C") + theme_classic() + ylim(-6.2,6.2)
# dev.off()


######FIGURES COMBINED WITH LARVAL DATA#######
