library(GenomicFeatures)
library(AnnotationDbi)
library(tximport)
library(edgeR)



txdb <- makeTxDbFromGFF(
  "genome/dmel-all-r6.49.gtf"
)

k <- keys(txdb, keytype = "TXNAME")

tx2gene <- select(
  txdb,
  keys = k,
  keytype = "TXNAME",
  columns = "GENEID"
)

tx2gene <- tx2gene[
  tx2gene$GENEID != "" &
    !is.na(tx2gene$GENEID),
]
head(tx2gene)
dim(tx2gene) #35449     2


quant_dir <- "CountsSalmon"

sample_dirs <- list.dirs(
  quant_dir,
  recursive = TRUE,
  full.names = TRUE
)

sample_dirs <- sample_dirs[
  file.exists(file.path(sample_dirs, "quant.sf"))
]

length(sample_dirs) #64

adult_dirs <- list.dirs(
  "CountsSalmon/adults",
  recursive = FALSE,
  full.names = TRUE
)

##remove outliers based on STAR run
adult_dirs <- adult_dirs[!grepl(
  "14_Ovary_7C", 
  basename(adult_dirs)
)]

##larval libraries
larv_dirs <- list.dirs(
  "CountsSalmon/larvae",
  recursive = FALSE,
  full.names = TRUE
)

##remove outliers based on STAR run
larv_dirs <- larv_dirs[!grepl(
  "RNA_7_S7", #55_Gut_0C_RNA_7_S7
  basename(larv_dirs)
)]

adult_files <- file.path(adult_dirs, "quant.sf")
names(adult_files) <- basename(adult_dirs)

larv_files <- file.path(larv_dirs, "quant.sf")
names(larv_files) <- basename(larv_dirs)

txi_adult <- tximport(
  adult_files,
  type = "salmon",
  tx2gene = tx2gene,
  countsFromAbundance = "no"
)

txi_larv <- tximport(
  larv_files,
  type = "salmon",
  tx2gene = tx2gene,
  countsFromAbundance = "no"
)
dim(txi_adult$counts)
# 13767 x   47 
dim(txi_larv$counts)
# 13767 x 15


###now trying to recreate STAR analysis framework
countData_adult <- data.frame(
  geneID = rownames(txi_adult$counts),
  txi_adult$counts,
  check.names = FALSE
)
countDataSalmon_adultRAW<-countData_adult
#write.csv(countDataSalmon_adultRAW, "countData_AdultRaw_SALMON.csv")

filterMinCount <- function(x){
  pres <- x >= 1
  (sum(pres)/length(pres)) >= 0.5
}

filterInd <- apply(
  countData_adult[,-1],
  1,
  filterMinCount
)

countData_adult <- countData_adult[filterInd,]

table.dge.adults <- DGEList(
  counts = countData_adult[,-1],
  genes = countData_adult[,1]
)

table.dge.adults <- calcNormFactors(table.dge.adults)

table.dge.adults$samples[, c("lib.size","norm.factors")]
#> table.dge.adults$samples[, c("lib.size","norm.factors")]
#lib.size norm.factors
#1_Gut_7C_B1_R1_S21_L004             20946544    1.0357305
#10_Ovary_21C_B1_R2_S30_L004         22654641    1.2231424
#11_Ovary_0C_B1_R1_S31_L004          23498630    1.2090571
#12_Ovary_0C_B1_R2_S32_L004          22221630    1.2809599
#13_Ovary_7C_B1_R1_S33_L004          25385725    1.0483102
#15_Ovary_21AC_B1_R1_S35_L004        32983621    1.2509506
#16_Ovary_21AC_B1_R2_S36_L004        20408024    1.1645385
#17_Brain_21C_B3_R1_4_1_21_S37_L004  25313751    1.1034761
#18_Brain_21C_B1_R2_S38_L004         35921724    0.9219984
#19_Brain_7C_B1_R1_S39_L004          32075070    0.9892072
#2_Gut_0C_B3_R1_4_1_21_S22_L004      27858668    1.1880658
#20_Brain_7C_B3_R2_4_1_21_S40_L004   23734546    0.9996139
#21_Brain_0C_B1_R1_S41_L004          33051661    0.9447465
#22_Brain_0C_B1_R2_S42_L004          30842868    1.1443947
#23_Brain_21AC_B1_R1_S43_L004        34445434    0.9552496
#24_Brain_21AC_B1_R2_S44_L004        26353636    0.9992222
#25_Gut_0C_B2_R1_S45_L004            23934723    0.7610329
#26_Gut_0C_B3_R2_4_1_21_S46_L004     26718198    1.0872534
#27_Gut_7C_B2_R1_S47_L004            17059645    0.8016996
#28_Gut_7C_B2_R2_S48_L004            30385579    0.7307345
#29_Gut_21C_B2_R1_S49_L004           26862839    0.7416536
#3_Gut_7C_B1_R2_S23_L004             27777542    0.7151437
#30_Gut_21C_B2_R2_S50_L004           28818267    0.6339336
#31_Gut_21AC_B2_R1_S51_L004          42893350    0.7738472
#32_Gut_21AC_B2_R2_S52_L004          24994648    0.7083910
#33_Ovary_0C_B2_R1_S53_L004          25884690    1.1956316
#34_Ovary_0C_B2_R2_S54_L004          34385768    1.2123632
#35_Ovary_21C_B2_R1_S55_L004         24094408    1.0454845
#36_Ovary_21C_B2_R2_S56_L004         24699844    1.3086872
#37_Ovary_7C_B2_R1_S57_L004          39907963    1.2107336
#38_Ovary_7C_B2_R2_S58_L004          31624912    1.1423995
#39_Ovary_21AC_B2_R1_S59_L004        34712881    1.2174467
#4_Gut_21C_B3_R1_4_1_21_S24_L004     27777914    1.3576500
#40_Ovary_21AC_B2_R1_S60_L004        38229042    1.2153789
#41_Brain_21C_B2_R1_S61_L004         31261015    1.0009307
#42_Brain_21C_B2_R2_S62_L004         30713532    0.9604241
#43_Brain_0C_B3_R1_4_1_21_S63_L004   33637304    0.9569301
#44_Brain_0C_B3_R2_4_1_21_S64_L004   28421339    1.0502933
#45_Brain_21AC_B3_R1_4_1_21_S65_L004 34620776    0.9139683
#46_Brain_21AC_B2_R2_S66_L004        28407916    0.8705711
#47_Brain_7C_B3_R1_4_1_21_S67_L004   36235288    1.0660375
#48_Brain_7C_B3_R2_4_1_21_S68_L004   29033147    0.9608249
#5_Gut_21C_B1_R2_S25_L004            25249448    0.8508623
#6_Gut_0C_B3_R2_4_1_21_S26_L004      25287053    1.2434300
#7_Gut_21AC_B3_R1_4_1_21_S27_L004    28708944    0.7571734
#8_Gut_21AC_B1_R2_S28_L004           24744965    0.7871769
#9_Ovary_21C_B1_R1_S29_L004          18962948    1.1067690


#larvae
countData_larv <- data.frame(
  geneID = rownames(txi_larv$counts),
  txi_larv$counts,
  check.names = FALSE
)

countDataSalmon_larvRAW<-countData_larv
#write.csv(countDataSalmon_larvRAW, "countData_LarvRaw_SALMON.csv")

filterInd <- apply(
  countData_larv[,-1],
  1,
  filterMinCount
)

countData_larv <- countData_larv[filterInd,]

table.dge.larv <- DGEList(
  counts = countData_larv[,-1],
  genes = countData_larv[,1]
)

table.dge.larv <- calcNormFactors(table.dge.larv)
table.dge.larv$samples[, c("lib.size","norm.factors")]
#lib.size norm.factors
#RNA_1_S1_L001   21052426    1.1981028
#RNA_10_S10_L001 30266509    0.9643936
#RNA_11_S11_L001 26229624    1.0571289
#RNA_12_S12_L001 27165566    0.7663564
#RNA_13_S13_L001 30149712    0.7566630
#RNA_14_S14_L001 14388142    0.6325803
#RNA_15_S15_L001 27227134    0.9684392
#RNA_16_S16_L001 27762059    1.2231647
#RNA_2_S2_L001   24586038    1.3589484
#RNA_3_S3_L001   31978795    1.0991046
#RNA_4_S4_L001   30179832    1.4749830
#RNA_5_S5_L001   25814821    1.0063391
#RNA_6_S6_L001   20347999    0.9739847
#RNA_8_S8_L001   19378459    1.0471903
#RNA_9_S9_L001   22069079    0.8332327
plotMDS(table.dge.adults)
plotMDS(table.dge.larv)
nrow(countData_adult)
nrow(countData_larv)
head(txi_adult$counts[,1])

adult_logCPM <- cpm(
  table.dge.adults,
  log = TRUE,
  prior.count = 3
)

adult_CPM <- cpm(
  table.dge.adults,
  log = FALSE
)


###Adult DE

##get sample info (saved as DataFrameInput.csv)
sampleInfo <- read.csv("DataFrameInput.csv")
#'21A' is the recovery treatment at 21C, as in '21C After'

#remove row for bad sample identified above
sampleInfo<-sampleInfo[!sampleInfo$Sample=="14_O7",]

#reorder the temperature levels for logic (start at 21, down to 7, then 0 then recovery back to 21)
sampleInfo$Temperature<-factor(sampleInfo$Temperature, levels = c("21", "7", "0","21A"))


# Link sample metadata to count data columns (MDS was doing this using sample names)
sampleInfo$sampleID<-rownames(table.dge.adults$samples)
#check to be sure count columns match with sample attributes
sampleInfo

#############################################################
#### Generate qsmooth normalization within tissues ##########
#############################################################

library(qsmooth)
library(quantro)


matboxplot(
  adult_logCPM,
  groupFactor = sampleInfo$Tissue,
  main = "Raw data",
  xaxt = "n",
  ylab = "Expression (log2 scale)"
)

matdensity(
  adult_logCPM,
  groupFactor = sampleInfo$Tissue,
  main = "Raw data",
  ylab = "Density",
  xlab = "Expression (log2 scale)"
)

legend(
  "topright",
  levels(factor(sampleInfo$Tissue)),
  col = 1:2,
  lty = 1
)

# Apply qsmooth normalization within tissue groups
adult_qs_norm_cpm <- qsmooth(
  object = adult_logCPM,
  group_factor = sampleInfo$Tissue
)

matboxplot(
  qsmoothData(adult_qs_norm_cpm),
  groupFactor = sampleInfo$Tissue,
  xaxt = "n",
  main = "qsmooth normalized data",
  ylab = "Expression (log2 scale)"
)

axis(
  1,
  at = seq_len(length(sampleInfo$Tissue)),
  labels = FALSE
)

matdensity(
  qsmoothData(adult_qs_norm_cpm),
  groupFactor = sampleInfo$Tissue,
  main = "qsmooth normalized data",
  xlab = "Expression (log2 scale)",
  ylab = "Density"
)

legend(
  "topright",
  levels(factor(sampleInfo$Tissue)),
  col = 1:2,
  lty = 1
)

##############################################################
#### fit limma (trend) models to qsmoothed cpm data (MAIN analysis) Tissue*Temperature interaction ##########
##############################################################

library(limma)

# adult_qs_norm_cpm was generated above using:
# adult_qs_norm_cpm <- qsmooth(
#   object = adult_logCPM,
#   group_factor = sampleInfo$Tissue
# )

adult_logCPMnorm <- qsmoothData(adult_qs_norm_cpm)

adult_design <- model.matrix(
  ~Tissue*Temperature,
  data = sampleInfo
)

#check correspondence b/t design and data columns
data.frame(
  colnames(adult_logCPMnorm),
  adult_design
)

adult_fit <- lmFit(
  adult_logCPMnorm,
  adult_design
)

adult_fit <- eBayes(
  adult_fit,
  trend = TRUE
)

# First pass analysis

# genes DE across temperatures in tissue-specific way
interactionTable <- topTable(
  adult_fit,
  coef = 7:12,
  number = nrow(adult_logCPMnorm),
  sort = "none"
)

sum(interactionTable$adj.P.Val < 0.05) #330

# genes DE between tissues
tissueTable <- topTable(
  adult_fit,
  coef = 2:3,
  number = nrow(adult_logCPMnorm),
  sort = "none"
)

sum(tissueTable$adj.P.Val < 0.05) #9657

# genes DE across temperature independent of tissue
temperatureTable <- topTable(
  adult_fit,
  coef = 4:6,
  number = nrow(adult_logCPMnorm),
  sort = "none"
)

sum(
  temperatureTable$adj.P.Val < 0.05 &
    interactionTable$adj.P.Val > 0.05
) #3

################## Estimate contrasts within tissues across temperatures to form tissue-specific trajectories ########
######### Brain trajectories

#       int gut  ovary  7   0  21A  gut:7  ovary:7  gut:0  ovary:0  gut:21A  ovary:21A
con1<-c( 1,  0,   0,    1,  0,  0,    0,      0,      0,     0,        0,        0) #brain 7
con2<-c( 1,  0,   0,    0,  0,  0,    0,      0,      0,     0,        0,        0) #brain 21
con<-con1-con2 #brain 7 v brain 21
fit2 <- contrasts.fit(adult_fit, con)
fit2 <- eBayes(fit2)
a<-topTable(fit2, number=nrow(adult_logCPMnorm),sort="none")
sum(a$adj.P.Val < 0.05) #5
summary(decideTests(fit2)) #5 up, 0 down

#       int gut  ovary  7   0  21A  gut:7  ovary:7  gut:0  ovary:0  gut:21A  ovary:21A
con1<-c( 1,  0,   0,    0,  1,  0,    0,      0,      0,     0,        0,        0) #brain 0
con2<-c( 1,  0,   0,    0,  0,  0,    0,      0,      0,     0,        0,        0) #brain 21
con<-con1-con2 #brain 0 v brain 21
fit2 <- contrasts.fit(adult_fit, con)
fit2 <- eBayes(fit2)
b<-topTable(fit2, number=nrow(adult_logCPMnorm),sort="none")
sum(b$adj.P.Val < 0.05) #5
summary(decideTests(fit2)) #5 up, 0 down

#       int gut  ovary  7   0  21A  gut:7  ovary:7  gut:0  ovary:0  gut:21A  ovary:21A
con1<-c( 1,  0,   0,    0,  0,  1,    0,      0,      0,     0,        0,        0) #brain 21A
con2<-c( 1,  0,   0,    0,  0,  0,    0,      0,      0,     0,        0,        0) #brain 21
con<-con1-con2 #brain 21A v brain 21
fit2 <- contrasts.fit(adult_fit, con)
fit2 <- eBayes(fit2)
c<-topTable(fit2, number=nrow(adult_logCPMnorm),sort="none")
sum(c$adj.P.Val < 0.05) #7
summary(decideTests(fit2)) #3 up, 4 down

#       int gut  ovary  7   0  21A  gut:7  ovary:7  gut:0  ovary:0  gut:21A  ovary:21A
con1<-c( 1,  0,   0,    0,  1,  0,    0,      0,      0,     0,        0,        0) #brain 0
con2<-c( 1,  0,   0,    1,  0,  0,    0,      0,      0,     0,        0,        0) #brain 7
con<-con1-con2 #brain 0 v brain 7
fit2 <- contrasts.fit(adult_fit, con)
fit2 <- eBayes(fit2)
d<-topTable(fit2, number=nrow(adult_logCPMnorm),sort="none")
sum(d$adj.P.Val < 0.05) #0
summary(decideTests(fit2)) #0 up, 0 down

#       int gut  ovary  7   0  21A  gut:7  ovary:7  gut:0  ovary:0  gut:21A  ovary:21A
con1<-c( 1,  0,   0,    0,  1,  0,    0,      0,      0,     0,        0,        0) #brain 0
con2<-c( 1,  0,   0,    0,  0,  1,    0,      0,      0,     0,        0,        0) #brain 21A
con<-con1-con2 #brain 0 v brain 21A
fit2 <- contrasts.fit(adult_fit, con)
fit2 <- eBayes(fit2)
e<-topTable(fit2, number=nrow(adult_logCPMnorm),sort="none")
sum(e$adj.P.Val < 0.05) #1
summary(decideTests(fit2)) #1 up, 0 down

#       int gut  ovary  7   0  21A  gut:7  ovary:7  gut:0  ovary:0  gut:21A  ovary:21A
con1<-c( 1,  0,   0,    1,  0,  0,    0,      0,      0,     0,        0,        0) #brain 7
con2<-c( 1,  0,   0,    0,  0,  1,    0,      0,      0,     0,        0,        0) #brain 21A
con<-con1-con2 #brain 7 v brain 21
fit2 <- contrasts.fit(adult_fit, con)
fit2 <- eBayes(fit2)
f<-topTable(fit2, number=nrow(adult_logCPMnorm),sort="none")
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
brainTrajFULL<-data.frame(bt7V21=a$logFC,t0V21=b$logFC,bt21AV21=c$logFC,bt0v7=d$logFC,bt21Av0=-(e$logFC),bt21Av7=-(f$logFC))

######### gut trajectories

#       int gut  ovary  7   0  21A  gut:7  ovary:7  gut:0  ovary:0  gut:21A  ovary:21A
con1<-c( 1,  1,   0,    1,  0,  0,    1,      0,      0,     0,        0,        0) #gut 7
con2<-c( 1,  1,   0,    0,  0,  0,    0,      0,      0,     0,        0,        0) #gut 21
con<-con1-con2 #gut 7 v gut 21
fit2 <- contrasts.fit(adult_fit, con)
fit2 <- eBayes(fit2)
a<-topTable(fit2, number=nrow(adult_logCPMnorm),sort="none")
sum(a$adj.P.Val < 0.05)#806
summary(decideTests(fit2)) #384 up, 422 down

#       int gut  ovary  7   0  21A  gut:7  ovary:7  gut:0  ovary:0  gut:21A  ovary:21A
con1<-c( 1,  1,   0,    0,  1,  0,    0,      0,      1,     0,        0,        0) #gut 0
con2<-c( 1,  1,   0,    0,  0,  0,    0,      0,      0,     0,        0,        0) #gut 21
con<-con1-con2 #gut 0 v gut 21
fit2 <- contrasts.fit(adult_fit, con)
fit2 <- eBayes(fit2)
b<-topTable(fit2, number=nrow(adult_logCPMnorm),sort="none")
sum(b$adj.P.Val < 0.05) #1032
summary(decideTests(fit2)) #566 up, 466 down

# int gut  ovary  7   0  21A  gut:7  ovary:7  gut:0  ovary:0  gut:21A  ovary:21A
con1<-c( 1,  1,   0,    0,  0,  1,    0,      0,      0,     0,        1,        0) #gut 21A
con2<-c( 1,  1,   0,    0,  0,  0,    0,      0,      0,     0,        0,        0) #gut 21
con<-con1-con2 #gut 21A v gut 21
fit2 <- contrasts.fit(adult_fit, con)
fit2 <- eBayes(fit2)
c<-topTable(fit2, number=nrow(adult_logCPMnorm),sort="none")
sum(c$adj.P.Val < 0.05) #129
summary(decideTests(fit2)) #84 up, 45 down

#       int gut  ovary  7   0  21A  gut:7  ovary:7  gut:0  ovary:0  gut:21A  ovary:21A
con1<-c( 1,  1,   0,    0,  1,  0,    0,      0,      1,     0,        0,        0) #gut 0
con2<-c( 1,  1,   0,    1,  0,  0,    1,      0,      0,     0,        0,        0) #gut 7
con<-con1-con2 #gut 0 v gut 7
fit2 <- contrasts.fit(adult_fit, con)
fit2 <- eBayes(fit2)
d<-topTable(fit2, number=nrow(adult_logCPMnorm),sort="none")
sum(d$adj.P.Val < 0.05) #1839
summary(decideTests(fit2)) #1076 up, 763 down

#       int gut  ovary  7   0  21A  gut:7  ovary:7  gut:0  ovary:0  gut:21A  ovary:21A
con1<-c( 1,  1,   0,    0,  1,  0,    0,      0,      1,     0,        0,        0) #gut 0
con2<-c( 1,  1,   0,    0,  0,  1,    0,      0,      0,     0,        1,        0) #gut 21A
con<-con1-con2 #gut 0 v gut 21A
fit2 <- contrasts.fit(adult_fit, con)
fit2 <- eBayes(fit2)
e<-topTable(fit2, number=nrow(adult_logCPMnorm),sort="none")
sum(e$adj.P.Val < 0.05) #1119
summary(decideTests(fit2)) #443 up, 676 down ##but need to invert so 676 UP, 443 DOWN PLOT

#       int gut  ovary  7   0  21A  gut:7  ovary:7  gut:0  ovary:0  gut:21A  ovary:21A
con1<-c( 1,  1,   0,    1,  0,  0,    1,      0,      0,     0,        0,        0) #gut 7
con2<-c( 1,  1,   0,    0,  0,  1,    0,      0,      0,     0,        1,        0) #gut 21A
con<-con1-con2 #gut 7 v gut 21A
fit2 <- contrasts.fit(adult_fit, con)
fit2 <- eBayes(fit2)
f<-topTable(fit2, number=nrow(adult_logCPMnorm),sort="none")
sum(f$adj.P.Val < 0.05) #343
summary(decideTests(fit2)) #116 up, 227 down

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

gutTrajFULL<-data.frame(gt7V21=a$logFC,gt0V21=b$logFC,gt21AV21=c$logFC,gt0v7=d$logFC,gt21Av0=-(e$logFC),gt21Av7=-(f$logFC))


######### ovary trajectories

#       int gut  ovary  7   0  21A  gut:7  ovary:7  gut:0  ovary:0  gut:21A  ovary:21A
con1<-c( 1,  0,   1,    1,  0,  0,    0,      1,      0,     0,        0,        0) #ovary 7
con2<-c( 1,  0,   1,    0,  0,  0,    0,      0,      0,     0,        0,        0) #ovary 21
con<-con1-con2 #ovary 7 v ovary 21
fit2 <- contrasts.fit(adult_fit, con)
fit2 <- eBayes(fit2)
a<-topTable(fit2, number=nrow(adult_logCPMnorm),sort="none")
sum(a$adj.P.Val < 0.05) #0
summary(decideTests(fit2)) #0 up, 0 down

#       int gut  ovary  7   0  21A  gut:7  ovary:7  gut:0  ovary:0  gut:21A  ovary:21A
con1<-c( 1,  0,   1,    0,  1,  0,    0,      0,      0,     1,        0,        0) #ovary 0
con2<-c( 1,  0,   1,    0,  0,  0,    0,      0,      0,     0,        0,        0) #ovary 21
con<-con1-con2 #ovary 0 v ovary 21
fit2 <- contrasts.fit(adult_fit, con)
fit2 <- eBayes(fit2)
b<-topTable(fit2, number=nrow(adult_logCPMnorm),sort="none")
sum(b$adj.P.Val < 0.05) #113
summary(decideTests(fit2)) #22 up, 91 down ##PLOT

#       int gut  ovary  7   0  21A  gut:7  ovary:7  gut:0  ovary:0  gut:21A  ovary:21A
con1<-c( 1,  0,   1,    0,  0,  1,    0,      0,      0,     0,        0,        1) #ovary 21A
con2<-c( 1,  0,   1,    0,  0,  0,    0,      0,      0,     0,        0,        0) #ovary 21
con<-con1-con2 #ovary 21A v ovary 21
fit2 <- contrasts.fit(adult_fit, con)
fit2 <- eBayes(fit2)
c<-topTable(fit2, number=nrow(adult_logCPMnorm),sort="none")
sum(c$adj.P.Val < 0.05) #17
summary(decideTests(fit2)) #11 up, 6 down

#int gut  ovary  7   0  21A  gut:7  ovary:7  gut:0  ovary:0  gut:21A  ovary:21A
con1<-c( 1,  0,   1,    0,  1,  0,    0,      0,      0,     1,        0,        0) #ovary 0
con2<-c( 1,  0,   1,    1,  0,  0,    0,      1,      0,     0,        0,        0) #ovary 7
con<-con1-con2 #ovary 0 v ovary 7
fit2 <- contrasts.fit(adult_fit, con)
fit2 <- eBayes(fit2)
d<-topTable(fit2, number=nrow(adult_logCPMnorm),sort="none")
sum(d$adj.P.Val < 0.05) #20
summary(decideTests(fit2)) #8 up, 12 down

#       int gut  ovary  7   0  21A  gut:7  ovary:7  gut:0  ovary:0  gut:21A  ovary:21A
con1<-c( 1,  0,   1,    0,  1,  0,    0,      0,      0,     1,        0,        0) #ovary 0
con2<-c( 1,  0,   1,    0,  0,  1,    0,      0,      0,     0,        0,        1) #ovary 21A
con<-con1-con2 #ovary 0 v ovary 21A
fit2 <- contrasts.fit(adult_fit, con)
fit2 <- eBayes(fit2)
e<-topTable(fit2, number=nrow(adult_logCPMnorm),sort="none")
sum(e$adj.P.Val < 0.05) #54
summary(decideTests(fit2)) #5 up, 49 down ##BUT NEED INVERSE SO 49 UP, 5 DOWN: PLOT

#       int gut  ovary  7   0  21A  gut:7  ovary:7  gut:0  ovary:0  gut:21A  ovary:21A
con1<-c( 1,  0,   1,    1,  0,  0,    0,      1,      0,     0,        0,        0) #ovary 7
con2<-c( 1,  0,   1,    0,  0,  1,    0,      0,      0,     0,        0,        1) #ovary 21A
con<-con1-con2 #ovary 7 v ovary 21A
fit2 <- contrasts.fit(adult_fit, con)
fit2 <- eBayes(fit2)
f<-topTable(fit2, number=nrow(adult_logCPMnorm),sort="none")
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

ovaryTrajFULL<-data.frame(ot7V21=a$logFC,ot0V21=b$logFC,ot21AV21=c$logFC,ot0v7=d$logFC,ot21Av0=-(e$logFC),ot21Av7=-(f$logFC))

####Save all tissue contrasts into single df.
AdultContrasts_pval<-cbind(AdultGutByContrast, AdultOvaryByContrast,AdultBrainByContrast)
AdultContrasts_LFC<-cbind(gutTrajFULL,ovaryTrajFULL,brainTrajFULL)
colnames(AdultContrasts_LFC) <- c("gt7V21LFC",   "gt0V21LFC" ,  "gt21AV21LFC", "gt0v7LFC",    "gt21Av0LFC" , "gt21Av7LFC",  "ot7V21LFC", "ot0V21LFC" , 
                                  "ot21AV21LFC", "ot0v7LFC" ,   "ot21Av0LFC",  "ot21Av7LFC" , "bt7V21LFC"  , "bt0V21LFC"  ,  "bt21AV21LFC" ,"bt0v7LFC" ,  
                                  "bt21Av0LFC" , "bt21Av7LFC")
AdultContrasts_pval_LFC<-cbind(AdultContrasts_pval,AdultContrasts_LFC)
rownames(AdultContrasts_pval_LFC)<-rownames(a)

#to save contrasts 
#write.csv(AdultContrasts_pval_LFC, 'AdultContrastsSALMON_pval_LFC.csv')

####################
##Now run larval analysis##
####################

#as above for adults getting raw HSP70 counts for larv
countData_larv_raw <- data.frame(
  geneID = rownames(txi_larv$counts),
  txi_larv$counts,
  check.names = FALSE
)

larval_logCPM <- cpm(
  table.dge.larv,
  log = TRUE,
  prior.count = 3
)

# read in sampleInfo which is the same as metadata
sampleInfo <- read.delim("MappingSeqIdsToSampleIds.txt", stringsAsFactors = FALSE, skip = 1)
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

# Extract column names from countData, 
colnames_to_match <- colnames(larval_logCPM) 
# Extract the Sample_id-like substring from each column name
# This gets the part between the first and fourth underscore
extract_id <- function(x) {
  parts <- strsplit(x, "_")
  sapply(parts, function(p) paste(p[1], p[2]))
}
matched_ids <- sapply(colnames_to_match, extract_id)
matched_ids
# Reorder sampleInfo based on matched_ids
sampleInfo <- sampleInfo[match(matched_ids, sampleInfo$Sequence_results_label), ]
sampleInfo

#remove row for bad sample identified above
#i did this from the get go when bringing files in
sampleInfo<-sampleInfo[!sampleInfo$Sample_id=="Gut_0C_R3",]

#reorder the temperature levels
sampleInfo$Temperature<-factor(sampleInfo$Temperature, levels = c("21C", "7", "0","21A"))
sampleInfo

# Convert to dataframe for output
#if (is.matrix(larval_logCPM)) {
 # larval_logCPM <- as.data.frame(larval_logCPM)
#}

#write.csv(logCPM, 'logCPM_larval_gut.csv', row.names = TRUE)


##############################################################
#### fit limma (trend) model for LARVAE ##########
##############################################################

library(limma)

# Link sample metadata to count data columns (MDS was doing this using sample names)
#rownames(table.dge.adults$samples)
sampleInfo
sampleInfo$sampleID<-rownames(table.dge.larv$samples)
#check to be sure count columns match with sample attributes 
sampleInfo
colnames(larval_logCPM) <- sampleInfo$Sample_id
design<-model.matrix(~Temperature,data=sampleInfo)

#check correspondence b/t design and data columns
data.frame(colnames(larval_logCPM),design)
fit <- lmFit(larval_logCPM, design)
fit <- eBayes(fit, trend=TRUE)

# Each temperature vs 21C
results_7vs21C <- topTable(fit, coef="Temperature7", number=Inf) #coef=2
sum(results_7vs21C$adj.P.Val < 0.05)#18

results_0vs21C <- topTable(fit, coef="Temperature0", number=Inf) #coef=3
sum(results_0vs21C$adj.P.Val < 0.05)#12

results_21Avs21C <- topTable(fit, coef="Temperature21A", number=Inf) #coef=4
sum(results_21Avs21C$adj.P.Val < 0.05)#257

# Count significant genes up/down for each comparison
summary(decideTests(fit))  
# 7°C vs 21°C 2 down, 16 up = 18 total as above
# 0°C vs 21°C  3 down, 9 up = 12 total as above
# 21A vs 21°C 66 down, 191 up = 257 total as above


### 7 v 21
#       int  7    0   21A   
con1<-c( 1,  1,   0,    0) # 7
con2<-c( 1,  0,   0,    0)# 21
con<-con1-con2 # 7 v  21
#same as con<-c(0,1,0,0) 
fit2 <- contrasts.fit(fit, con)
fit2 <- eBayes(fit2, trend = TRUE)
a<-topTable(fit2, number=nrow(larval_logCPM),sort="none")
sum(a$adj.P.Val < 0.05)#18 matches above
summary(decideTests(fit2)) #16 up, 2 down

#       int  7    0   21A   
con1<-c( 1,  0,   1,    0) # 0
con2<-c( 1,  0,   0,    0) #21A
con<-con1-con2 # 0 v  21A
#same as con<-c(0,0,1,0)
fit2 <- contrasts.fit(fit, con)
fit2 <- eBayes(fit2, trend = TRUE)
b<-topTable(fit2, number=nrow(larval_logCPM),sort="none")
sum(b$adj.P.Val < 0.05)#12 matches above
summary(decideTests(fit2)) #9 up, 3 down

#       int  7    0   21A   
con1<-c( 1,  0,   0,    1) # 21A
con2<-c( 1,  0,   0,    0) # 21
con<-con1-con2 # 21A v  21
fit2 <- contrasts.fit(fit, con)
fit2 <- eBayes(fit2, trend = TRUE)
c<-topTable(fit2, number=nrow(larval_logCPM),sort="none")
sum(c$adj.P.Val < 0.05)#257 as above
summary(decideTests(fit2)) #191 up, 66 down

#       int  7    0   21A   
con1<-c( 1,  0,   1,    0) # 0
con2<-c( 1,  1,   0,    0) # 7
con<-con1-con2 # 0 v  7
#same as con<-c(0,-1,1,0)  
fit2 <- contrasts.fit(fit, con)
fit2 <- eBayes(fit2, trend = TRUE)
d<-topTable(fit2, number=nrow(larval_logCPM),sort="none")
sum(d$adj.P.Val < 0.05)#0 
summary(decideTests(fit2)) #0up 0down

#       int  7    0   21A   
con1<-c( 1,  0,   1,    0) # 0
con2<-c( 1,  0,   0,    1) # 21A
con<-con1-con2 # 0 v  21A
fit2 <- contrasts.fit(fit, con)
fit2 <- eBayes(fit2, trend = TRUE)
e<-topTable(fit2, number=nrow(larval_logCPM),sort="none")
sum(e$adj.P.Val < 0.05)#441
summary(decideTests(fit2)) #169 up, 272 down but need to switch so 272 up, 169 down

#       int  7    0   21A   
con1<-c( 1,  1,   0,    0) # 7
con2<-c( 1,  0,   0,    1) # 21A
con<-con1-con2 # 7 v  21A
fit2 <- contrasts.fit(fit, con)
fit2 <- eBayes(fit2, trend = TRUE)
f<-topTable(fit2, number=nrow(larval_logCPM),sort="none")
sum(f$adj.P.Val < 0.05)#795
summary(decideTests(fit2)) # 388 up, 407 down but need to switch so 407 up 388 down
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
LarvContrasts_LFC<-data.frame(lgt7V21LFC=a$logFC,lgt0V21LFC=b$logFC,lgt21AV21LFC=c$logFC,lgt0v7LFC=d$logFC,lgt21Av0LFC=-(e$logFC),lgt21Av7LFC=-(f$logFC))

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

#write.csv(LarvContrasts_pval_LFC, 'LarvContrastsSALMON_pval_LFC.csv')

#######COMPARE HSP results with Salmon vs STAR#######

hspALL <- data.frame(
  geneID = c("FBgn0015245", "FBgn0001230", "FBgn0011244", "FBgn0031728",
             "FBgn0032525", "FBgn0001233", "FBgn0001229", "FBgn0001223",
             "FBgn0001225", "FBgn0001227", "FBgn0001224", "FBgn0001226", #FBgn0001226 replaced Fbgn0289994
             "FBgn0026418", "FBgn0013275", "FBgn0013276", "FBgn0013277",
             "FBgn0051354", "FBgn0013278", "FBgn0013279"),
  sym = c("Hsp60A", "Hsp68", "Hsp60B", "Hsp60C", "Hsp60D", "Hsp83",
          "Hsp67Bc", "Hsp22", "Hsp26", "Hsp67Ba", "Hsp23", "Hsp27",
          "Hsp110", "Hsp70Aa", "Hsp70Ab", "Hsp70Ba", "Hsp70Bbb",
          "Hsp70Bb", "Hsp70Bc")
) #Hsp27 annotated on ncbi and flybase as FBgn0289994 but actually FBgn0001226 in GFF

AdultContrastsSTAR_pval_LFC<-read.csv('AdultContrastsSTAR_pval_LFC.csv', header = TRUE, row.names = 1 )
#AdultContrasts_pval_LFC$geneID<-rownames(AdultContrasts_pval_LFC)
AdultContrastsSTAR_pval_LFC$geneID<-rownames(AdultContrastsSTAR_pval_LFC)

AdultContrastsSALMON_pval_LFC<-read.csv('AdultContrastsSALMON_pval_LFC.csv', header = TRUE, row.names = 1 )
AdultContrastsSALMON_pval_LFC$geneID<-rownames(AdultContrastsSALMON_pval_LFC)

LarvContrastsSTAR_pval_LFC<-read.csv('LarvContrasts_pval_LFC.csv', header = TRUE, row.names = 1 )
LarvContrastsSTAR_pval_LFC$geneID<-rownames(LarvContrastsSTAR_pval_LFC)

LarvContrastsSALMON_pval_LFC<-read.csv('LarvContrastsSALMON_pval_LFC', header = TRUE, row.names = 1 )
LarvContrastsSALMON_pval_LFC$geneID<-rownames(LarvContrastsSALMON_pval_LFC)


HSPALL_Adult_STAR_pval_LFC <- left_join(
  hspALL,
  AdultContrastsSTAR_pval_LFC,
  by = "geneID"
)

HSPALL_Adult_Salmon_pval_LFC <- left_join(
  hspALL,
  AdultContrastsSALMON_pval_LFC,
  by = "geneID"
)

HSPALL_Larv_STAR_pval_LFC <- left_join(
  hspALL,
  LarvContrastsSTAR_pval_LFC,
  by = "geneID"
)

HSPALL_Larv_Salmon_pval_LFC <- left_join(
  hspALL,
  LarvContrastsSALMON_pval_LFC,
  by = "geneID"
)
nrow(HSPALL_Adult_STAR_pval_LFC)
nrow(HSPALL_Adult_Salmon_pval_LFC)
nrow(HSPALL_Larv_STAR_pval_LFC)
nrow(HSPALL_Larv_Salmon_pval_LFC)


HSPALL_SalmonAdults_RawCounts <- left_join(
  hspALL,
  countDataSalmon_adultRAW,
  by = "geneID"
)

HSPALL_SalmonLarv_RawCounts <- left_join(
  hspALL,
  countDataSalmon_larvRAW,
  by = "geneID"
)

###get raw counts for STAR##
countData_AdultRaw_STAR <-read.csv('countData_AdultRaw_STAR.csv', header =TRUE, row.names = 1,check.names = FALSE)
countData_LarvRaw_STAR <-read.csv('countData_LarvRaw_STAR.csv', header =TRUE, row.names = 1,check.names = FALSE)
####

HSPALL_STARAdults_RawCounts <- left_join(
  hspALL,
  countData_AdultRaw_STAR,
  by = "geneID"
)

HSPALL_STARLarv_RawCounts <- left_join(
  hspALL,
  countData_LarvRaw_STAR,
  by = "geneID"
)

#####
library(openxlsx)

###########################################################
# RECREATE ADULT + LARVAL HSP TABLES
###########################################################

HSPALL_Adult_STAR_pval_LFC <- left_join(
  hspALL,
  AdultContrastsSTAR_pval_LFC,
  by = "geneID"
)

HSPALL_Adult_Salmon_pval_LFC <- left_join(
  hspALL,
  AdultContrastsSALMON_pval_LFC,
  by = "geneID"
)

HSPALL_Larv_STAR_pval_LFC <- left_join(
  hspALL,
  LarvContrastsSTAR_pval_LFC,
  by = "geneID"
)

HSPALL_Larv_Salmon_pval_LFC <- left_join(
  hspALL,
  LarvContrastsSALMON_pval_LFC,
  by = "geneID"
)

###########################################################
# WORKBOOK
###########################################################

wb <- createWorkbook()

#####################################################################
# SHEET 1
#####################################################################

addWorksheet(wb, "LFC.pval.combined.ALL")

r <- 1

#############
# STAR ADULT
#############

writeData(wb, 1, "STAR", startRow = r)

r <- r + 2

star_p <- HSPALL_Adult_STAR_pval_LFC[, c(
  "geneID","sym",
  "gt7v21","gt0v21","gt21Av21","gt0v7","gt0v21A","gt21Av7",
  "ot7v21","ot0v21","ot21Av21","ot0v7","ot0v21A","ot21Av7",
  "bt7v21","bt0v21","bt21Av21","bt0v7","bt0v21A","bt21Av7"
)]

writeData(wb, 1, star_p, startRow = r)

r <- r + nrow(star_p) + 3

star_lfc <- HSPALL_Adult_STAR_pval_LFC[, c(
  "geneID","sym",
  "gt7V21LFC","gt0V21LFC","gt21AV21LFC","gt0v7LFC","gt21Av0LFC","gt21Av7LFC",
  "ot7V21LFC","ot0V21LFC","ot21AV21LFC","ot0v7LFC","ot21Av0LFC","ot21Av7LFC",
  "bt7V21LFC","bt0V21LFC","bt21AV21LFC","bt0v7LFC","bt21Av0LFC","bt21Av7LFC"
)]

colnames(star_lfc) <- colnames(star_p)

writeData(wb, 1, star_lfc, startRow = r)

r <- r + nrow(star_lfc) + 4

###############
# SALMON ADULT
###############

writeData(wb, 1, "SALMON", startRow = r)

r <- r + 2

salmon_p <- HSPALL_Adult_Salmon_pval_LFC[, c(
  "geneID","sym",
  "gt7v21","gt0v21","gt21Av21","gt0v7","gt0v21A","gt21Av7",
  "ot7v21","ot0v21","ot21Av21","ot0v7","ot0v21A","ot21Av7",
  "bt7v21","bt0v21","bt21Av21","bt0v7","bt0v21A","bt21Av7"
)]

writeData(wb, 1, salmon_p, startRow = r)

r <- r + nrow(salmon_p) + 3

salmon_lfc <- HSPALL_Adult_Salmon_pval_LFC[, c(
  "geneID","sym",
  "gt7V21LFC","gt0V21LFC","gt21AV21LFC","gt0v7LFC","gt21Av0LFC","gt21Av7LFC",
  "ot7V21LFC","ot0V21LFC","ot21AV21LFC","ot0v7LFC","ot21Av0LFC","ot21Av7LFC",
  "bt7V21LFC","bt0V21LFC","bt21AV21LFC","bt0v7LFC","bt21Av0LFC","bt21Av7LFC"
)]

colnames(salmon_lfc) <- colnames(salmon_p)

writeData(wb, 1, salmon_lfc, startRow = r)

r <- r + nrow(salmon_lfc) + 4

#############
# STAR LARV
#############

writeData(wb, 1, "STAR (Larv)", startRow = r)

r <- r + 2

larv_star_p <- HSPALL_Larv_STAR_pval_LFC[, c(
  "geneID","sym",
  "lgt7v21","lgt0v21","lgt21Av21",
  "lgt0v7","lgt0v21A","lgt21Av7"
)]

writeData(wb, 1, larv_star_p, startRow = r)

r <- r + nrow(larv_star_p) + 3

larv_star_lfc <- HSPALL_Larv_STAR_pval_LFC[, c(
  "geneID","sym",
  "lgt7V21LFC","lgt0V21LFC","lgt21AV21LFC",
  "lgt0v7LFC","lgt21Av0LFC","lgt21Av7LFC"
)]

colnames(larv_star_lfc) <- colnames(larv_star_p)

writeData(wb, 1, larv_star_lfc, startRow = r)

r <- r + nrow(larv_star_lfc) + 4

###############
# SALMON LARV
###############

writeData(wb, 1, "SALMON (Larv)", startRow = r)

r <- r + 2

larv_salmon_p <- HSPALL_Larv_Salmon_pval_LFC[, c(
  "geneID","sym",
  "lgt7v21","lgt0v21","lgt21Av21",
  "lgt0v7","lgt0v21A","lgt21Av7"
)]

writeData(wb, 1, larv_salmon_p, startRow = r)

r <- r + nrow(larv_salmon_p) + 3

larv_salmon_lfc <- HSPALL_Larv_Salmon_pval_LFC[, c(
  "geneID","sym",
  "lgt7V21LFC","lgt0V21LFC","lgt21AV21LFC",
  "lgt0v7LFC","lgt21Av0LFC","lgt21Av7LFC"
)]

colnames(larv_salmon_lfc) <- colnames(larv_salmon_p)

writeData(wb, 1, larv_salmon_lfc, startRow = r)

#####################################################################
# SHEET 2
#####################################################################

addWorksheet(wb, "Adults.Raw.combined")

writeData(wb, 2, "STAR", startRow = 1)
writeData(wb, 2, HSPALL_STARAdults_RawCounts, startRow = 3)

adult_start <- nrow(HSPALL_STARAdults_RawCounts) + 6

writeData(wb, 2, "SALMON", startRow = adult_start)
writeData(
  wb,
  2,
  HSPALL_SalmonAdults_RawCounts,
  startRow = adult_start + 2
)

#####################################################################
# SHEET 3
#####################################################################

addWorksheet(wb, "Larv.Raw.Combined")

writeData(wb, 3, "STAR", startRow = 1)
writeData(wb, 3, HSPALL_STARLarv_RawCounts, startRow = 3)

larv_start <- nrow(HSPALL_STARLarv_RawCounts) + 6

writeData(wb, 3, "SALMON", startRow = larv_start)
writeData(
  wb,
  3,
  HSPALL_SalmonLarv_RawCounts,
  startRow = larv_start + 2
)

#####################################################################
# SAVE
#####################################################################

saveWorkbook(
  wb,
  "HSPALL_LarvAdultsCombinedCORRECTED.xlsx",
  overwrite = FALSE
)

