
################################################################################
# SETUP
################################################################################

# LOAD LIBRARIES
library(DBI, lib.loc = "Z:/Bioconductorpackages/319")
library(tidyselect, lib.loc = "Z:/Bioconductorpackages/319")
library(shiny, lib.loc = "Z:/Bioconductorpackages/319")
library(readxl)
library(qqman)
library(ggplot2)
library(Matrix)
library(tictoc)
library(writexl)
library(dplyr)
library(tidyverse)
library(sva)
library(car)
library(limma)
library(ENmix)
library(patchwork)
library(IlluminaHumanMethylationEPICv2anno.20a1.hg38)
library(Gviz)
library(magick)
library(microbenchmark)
library(COMBAT)
library(pscl)

# SET PATHS
dir_gen <- "S://Project/WP-epigenetics/11_BaselineSeverity/" #working directory
beta_path <- "S://Project/WP-epigenetics/04_Pipeline_combinedPhases/output/RData/beta_final_autosomes.RData"
Mvalues_path <- "S://Project/WP-epigenetics/04_Pipeline_combinedPhases/output/RData/Mvalues_final_autosomes.RData"
anno_path <- "S://Project/WP-epigenetics/02_Import/Updated_annotation/UPDATED_ANNOTATION.RData"
ctrl_path <- "S://Project/WP-epigenetics/04_Pipeline_combinedPhases/output/RData/Positive_ctrlprobe_intensities.RData"
SNP_path <- "S://Project/WP-epigenetics/04_Pipeline_combinedPhases/output/RData/comb_SNPs.RData"
samplesheet_path <- "S://Project/WP-epigenetics/04_Pipeline_combinedPhases/samplesheet_clinic.xlsx"

################################################################################
# IMPORT
################################################################################

# SET WORKING DIRECTORY
setwd(dir_gen)

# LOAD SAMPLESHEET & EUROPEAN INFO
samplesheet <- as.data.frame(read_excel(samplesheet_path))

# LOAD M VALUES
load(Mvalues_path)
Mvalues <- Mvalues[row.names(Mvalues) != "cg05575921", ] # remove cpg that is used to adjust for smoking

# CTRL PROBES
load(ctrl_path) 

# SNP PROBES
load(SNP_path) 

# BETA VALUES
load(beta_path)

# anno_updTATION
load(anno_path)

# GGPLOT2 THEME
load("output_CrossPhase/RData/theme.RData")
load("output_CrossPhase/RData/theme_transparent.Rdata")

# IMPORT FUNCTIONS
source(file = "../05_Response/0_General/Functions/DMR_functions.R")
source(file = "../05_Response/0_General/Functions/PCAs_for_model.R")
source(file = "../05_Response/0_General/Functions/lambda.R")

# MAKE FOLDERS
if (!dir.exists("output_CrossPhase/Figures")) dir.create("output_CrossPhase/Figures")
if (!dir.exists("output_CrossPhase/Figures/DMRs")) dir.create("output_CrossPhase/Figures/DMRs")
if (!dir.exists("output_CrossPhase/Figures/DMRs/raw")) dir.create("output_CrossPhase/Figures/DMRs/raw")
if (!dir.exists("output_CrossPhase/Figures/DMRs/combined")) dir.create("output_CrossPhase/Figures/DMRs/combined")
if (!dir.exists("output_CrossPhase/Figures/DMRs/Comorbidities")) dir.create("output_CrossPhase/Figures/DMRs/Comorbidities")
if (!dir.exists("output_CrossPhase/Figures/DMRs/Medicine")) dir.create("output_CrossPhase/Figures/DMRs/Medicine")
if (!dir.exists("output_CrossPhase/Figures/DMRs/Controls")) dir.create("output_CrossPhase/Figures/DMRs/Controls")
if (!dir.exists("output_CrossPhase/Figures/DMRs/mQTL")) dir.create("output_CrossPhase/Figures/DMRs/mQTL")
if (!dir.exists("output_CrossPhase/Figures/DMRs/mQTL/raw")) dir.create("output_CrossPhase/Figures/DMRs/mQTL/raw")
if (!dir.exists("output_CrossPhase/Figures/DMRs/mQTL/combined")) dir.create("output_CrossPhase/Figures/DMRs/mQTL/combined")
if (!dir.exists("output_CrossPhase/Figures/DMRs/mQTL_DNAm")) dir.create("output_CrossPhase/Figures/DMRs/mQTL_DNAm")
if (!dir.exists("output_CrossPhase/Tables")) dir.create("output_CrossPhase/Tables")
if (!dir.exists("output_CrossPhase/RData")) dir.create("output_CrossPhase/RData")

################################################################################
# GENERAL
################################################################################

# EXCLUDE THOSE THAT DO NOT HAVE A severity SCORE AT 3 MONTHS
samples_resp <- samplesheet[which(samplesheet$Time_point == "D1" & !is.na(samplesheet$Pre_YB_Sum)), ]
nrow(samples_resp) #898
write_xlsx(samples_resp, path = "output_CrossPhase/Tables/Samplesheet_severity.xlsx")

# FILTER M VALUES ON DAY1 SAMPLES WITH severity
Mvalues_filt <- Mvalues[, samples_resp$Basename]


################################################################################
# MODEL PREPARATION
################################################################################

# PCs FOR MODEL
ctrlprobe_PCAscores <- ctrl_probe_PCA(ctrl, samples_resp)
Ctrl_PC1 = ctrlprobe_PCAscores$PC1
Ctrl_PC2 = ctrlprobe_PCAscores$PC2
Ctrl_PC3 = ctrlprobe_PCAscores$PC3
Ctrl_PC4 = ctrlprobe_PCAscores$PC4
Ctrl_PC5 = ctrlprobe_PCAscores$PC5
Ctrl_PC6 = ctrlprobe_PCAscores$PC6
Ctrl_PC7 = ctrlprobe_PCAscores$PC7
Ctrl_PC8 = ctrlprobe_PCAscores$PC8
Ctrl_PC9 = ctrlprobe_PCAscores$PC9
Ctrl_PC10 = ctrlprobe_PCAscores$PC10
Ctrl_PC11 = ctrlprobe_PCAscores$PC11
Ctrl_PC12 = ctrlprobe_PCAscores$PC12
Ctrl_PC13 = ctrlprobe_PCAscores$PC13
Ctrl_PC14 = ctrlprobe_PCAscores$PC14
Ctrl_PC15 = ctrlprobe_PCAscores$PC15

cellcounts_PCAscores <- cell_type_PCA(samples_resp, c("Epi", "Fib", "comb_ICs"))
cell_PC1 = cellcounts_PCAscores$PC1
cell_PC2 = cellcounts_PCAscores$PC2

snpsprobe_PCAscores <- ancestry_PCA(comb_SNPs, samples_resp)
snps_PC1 = snpsprobe_PCAscores$PC1
snps_PC2 = snpsprobe_PCAscores$PC2
snps_PC3 = snpsprobe_PCAscores$PC3
snps_PC4 = snpsprobe_PCAscores$PC4
snps_PC5 = snpsprobe_PCAscores$PC5
snps_PC6 = snpsprobe_PCAscores$PC6
snps_PC7 = snpsprobe_PCAscores$PC7
snps_PC8 = snpsprobe_PCAscores$PC8
snps_PC9 = snpsprobe_PCAscores$PC9
snps_PC10 = snpsprobe_PCAscores$PC10


rm(ctrlprobe_PCAscores, cellcounts_PCAscores, snpsprobe_PCAscores)

# VARIABLES FOR MODEL
severity = scale(as.numeric(samples_resp$Pre_YB_Sum))
Age = scale(as.numeric(samples_resp$Age))
smoking = scale(as.numeric(samples_resp$smoking))
Sex <- as.factor(samples_resp$Sex)
Phase <- as.factor(samples_resp$Phase)
Collection_Year <- as.factor(samples_resp$Collection_year)

# Check for multi-colinearity
vif_obj <- as.data.frame(vif(lm(Mvalues_filt[1, ] ~ severity + Sex + Age + smoking + Phase + Collection_Year + 
                                  Ctrl_PC1 + Ctrl_PC2 + Ctrl_PC3 + Ctrl_PC4 + Ctrl_PC5 + Ctrl_PC6 + Ctrl_PC7 + Ctrl_PC8 + Ctrl_PC9 + Ctrl_PC10 +
                                  Ctrl_PC11 +  Ctrl_PC12 +  Ctrl_PC13 +  Ctrl_PC14 +  Ctrl_PC15 +
                                  cell_PC1 + cell_PC2 +
                                  snps_PC1 + snps_PC2 + snps_PC3 + snps_PC4 + snps_PC5 + snps_PC6 + snps_PC7 + snps_PC8 + snps_PC9 + snps_PC10)))
vif_obj$Factor <- rownames(vif_obj)
colnames(vif_obj) <- c("vif", "factor")
vif_obj
write_xlsx(vif_obj, path = "output_CrossPhase/Tables/VIF.xlsx")


#after excluding ctrl_pc4 because of multi-colinearity
vif_obj <- as.data.frame(vif(lm(Mvalues_filt[1, ] ~ severity + Sex + Age + smoking + Collection_Year + 
                                  Ctrl_PC1 + Ctrl_PC2 + Ctrl_PC3 + Ctrl_PC5 + Ctrl_PC6 + Ctrl_PC7 + Ctrl_PC8 + Ctrl_PC9 + Ctrl_PC10 +
                                  Ctrl_PC11 +  Ctrl_PC12 +  Ctrl_PC13 +  Ctrl_PC14 +  Ctrl_PC15 +
                                  cell_PC1 + cell_PC2 +
                                  snps_PC1 + snps_PC2 + snps_PC3 + snps_PC4 + snps_PC5 + snps_PC6 + snps_PC7 + snps_PC8 + snps_PC9 + snps_PC10)))
vif_obj$Factor <- rownames(vif_obj)
colnames(vif_obj) <- c("vif", "factor")
vif_obj
write_xlsx(vif_obj, path = "output_CrossPhase/Tables/VIF2.xlsx")


################################################################################
# RUN DIFFERENT MODELS
################################################################################

# TABLE TO SAVE ALL LAMBDA VALUES
lambda_table <- data.frame(Model = c("2Ctrl_2Anc", "5Ctrl_2Anc", "10Ctrl_2Anc", "15Ctrl_2Anc",
                                     "2Ctrl_5Anc", "5Ctrl_5Anc", "10Ctrl_5Anc", "15Ctrl_5Anc",
                                     "2Ctrl_10Anc", "5Ctrl_10Anc", "10Ctrl_10Anc", "15Ctrl_10Anc",
                                     "2Ctrl_1Anc", "5Ctrl_1Anc", "10Ctrl_1Anc", "15Ctrl_1Anc"), lambda = NA)


### 2 Ctrl PCs, 2 Anc PCs ###
design <- model.matrix(Mvalues_filt[1, ] ~ severity + Sex + Age + smoking + Collection_Year + cell_PC1 + cell_PC2 + 
                         Ctrl_PC1 + Ctrl_PC2 +
                         snps_PC1 + snps_PC2)
fit <- lmFit(Mvalues_filt, design)
fit <- eBayes(fit)

DMPs <- topTable(fit, num=Inf, coef=2, confint = TRUE)

pdf(file = "output_CrossPhase/Figures/QQplot_Baselineseverity_2CtrlPCs_2AncPCs_limma.pdf", width = 5, height = 5)
qq(DMPs$P.Value)
dev.off()

png(file = "output_CrossPhase/Figures/QQplot_Baselineseverity_2CtrlPCs_2AncPCs_limma.png", width = 5, height = 5, units = "in", res = 300)
qq(DMPs$P.Value)
dev.off()

lambda_table[1,2] <- lambda(DMPs$P.Value)


### 5 Ctrl PCs, 2 Anc PCs ###
design <- model.matrix(Mvalues_filt[1, ] ~ severity + Sex + Age + smoking + Collection_Year + cell_PC1 + cell_PC2 +
                         Ctrl_PC1 + Ctrl_PC2 + Ctrl_PC3 + Ctrl_PC5 +
                         snps_PC1 + snps_PC2)
fit <- lmFit(Mvalues_filt, design)
fit <- eBayes(fit)

DMPs <- topTable(fit, num=Inf, coef=2, confint = TRUE)

pdf(file = "output_CrossPhase/Figures/QQplot_Baselineseverity_5CtrlPCs_2AncPCs_limma.pdf", width = 5, height = 5)
qq(DMPs$P.Value)
dev.off()

png(file = "output_CrossPhase/Figures/QQplot_Baselineseverity_5CtrlPCs_2AncPCs_limma.png", width = 5, height = 5, units = "in", res = 300)
qq(DMPs$P.Value)
dev.off()

lambda_table[2,2] <- lambda(DMPs$P.Value)


### 10 Ctrl PCs, 2 Anc PCs ###
design <- model.matrix(Mvalues_filt[1, ] ~ severity + Sex + Age + smoking + Collection_Year + cell_PC1 + cell_PC2 +
                         Ctrl_PC1 + Ctrl_PC2 + Ctrl_PC3 + Ctrl_PC5 + Ctrl_PC6 + Ctrl_PC7 + Ctrl_PC8 + Ctrl_PC9 + Ctrl_PC10 +
                         snps_PC1 + snps_PC2)
fit <- lmFit(Mvalues_filt, design)
fit <- eBayes(fit)

DMPs <- topTable(fit, num=Inf, coef=2, confint = TRUE)

pdf(file = "output_CrossPhase/Figures/QQplot_Baselineseverity_10CtrlPCs_2AncPCs_limma.pdf", width = 5, height = 5)
qq(DMPs$P.Value)
dev.off()

png(file = "output_CrossPhase/Figures/QQplot_Baselineseverity_10CtrlPCs_2AncPCs_limma.png", width = 5, height = 5, units = "in", res = 300)
qq(DMPs$P.Value)
dev.off()

lambda_table[3,2] <- lambda(DMPs$P.Value)


### 15 Ctrl PCs, 2 Anc PCs ###
design <- model.matrix(Mvalues_filt[1, ] ~ severity + Sex + Age + smoking + Collection_Year + cell_PC1 + cell_PC2 + 
                         Ctrl_PC1 + Ctrl_PC2 + Ctrl_PC3 + Ctrl_PC5 + Ctrl_PC6 + Ctrl_PC7 + Ctrl_PC8 + Ctrl_PC9 + Ctrl_PC10 +
                         Ctrl_PC11 + Ctrl_PC12 + Ctrl_PC13 + Ctrl_PC14 + Ctrl_PC15 +
                         snps_PC1 + snps_PC2)
fit <- lmFit(Mvalues_filt, design)
fit <- eBayes(fit)

DMPs <- topTable(fit, num=Inf, coef=2, confint = TRUE)

pdf(file = "output_CrossPhase/Figures/QQplot_Baselineseverity_15CtrlPCs_2AncPCs_limma.pdf", width = 5, height = 5)
qq(DMPs$P.Value)
dev.off()

png(file = "output_CrossPhase/Figures/QQplot_Baselineseverity_15CtrlPCs_2AncPCs_limma.png", width = 5, height = 5, units = "in", res = 300)
qq(DMPs$P.Value)
dev.off()

lambda_table[4,2] <- lambda(DMPs$P.Value)



### 2 Ctrl PCs, 5 Anc PCs ###
design <- model.matrix(Mvalues_filt[1, ] ~ severity + Sex + Age + smoking + Collection_Year + cell_PC1 + cell_PC2 + 
                         Ctrl_PC1 + Ctrl_PC2 + 
                         snps_PC1 + snps_PC2 + snps_PC3 + snps_PC4 + snps_PC5)
fit <- lmFit(Mvalues_filt, design)
fit <- eBayes(fit)

DMPs <- topTable(fit, num=Inf, coef=2, confint = TRUE)

pdf(file = "output_CrossPhase/Figures/QQplot_Baselineseverity_2CtrlPCs_5AncPCs_limma.pdf", width = 5, height = 5)
qq(DMPs$P.Value)
dev.off()

png(file = "output_CrossPhase/Figures/QQplot_Baselineseverity_2CtrlPCs_5AncPCs_limma.png", width = 5, height = 5, units = "in", res = 300)
qq(DMPs$P.Value)
dev.off()

lambda_table[5,2] <- lambda(DMPs$P.Value)


### 5 Ctrl PCs, 5 Anc PCs ###
design <- model.matrix(Mvalues_filt[1, ] ~ severity + Sex + Age + smoking + Collection_Year + cell_PC1 + cell_PC2 + 
                         Ctrl_PC1 + Ctrl_PC2 + Ctrl_PC3 + Ctrl_PC5 +
                         snps_PC1 + snps_PC2 + snps_PC3 + snps_PC4 + snps_PC5)
fit <- lmFit(Mvalues_filt, design)
fit <- eBayes(fit)

DMPs <- topTable(fit, num=Inf, coef=2, confint = TRUE)

pdf(file = "output_CrossPhase/Figures/QQplot_Baselineseverity_5CtrlPCs_5AncPCs_limma.pdf", width = 5, height = 5)
qq(DMPs$P.Value)
dev.off()

png(file = "output_CrossPhase/Figures/QQplot_Baselineseverity_5CtrlPCs_5AncPCs_limma.png", width = 5, height = 5, units = "in", res = 300)
qq(DMPs$P.Value)
dev.off()

lambda_table[6,2] <- lambda(DMPs$P.Value)


### 10 Ctrl PCs, 5 Anc PCs ###
design <- model.matrix(Mvalues_filt[1, ] ~ severity + Sex + Age + smoking + Collection_Year + cell_PC1 + cell_PC2 + 
                         Ctrl_PC1 + Ctrl_PC2 + Ctrl_PC3 + Ctrl_PC5 + Ctrl_PC6 + Ctrl_PC7 + Ctrl_PC8 + Ctrl_PC9 + Ctrl_PC10 +
                         snps_PC1 + snps_PC2 + snps_PC3 + snps_PC4 + snps_PC5)
fit <- lmFit(Mvalues_filt, design)
fit <- eBayes(fit)

DMPs <- topTable(fit, num=Inf, coef=2, confint = TRUE)

pdf(file = "output_CrossPhase/Figures/QQplot_Baselineseverity_10CtrlPCs_5AncPCs_limma.pdf", width = 5, height = 5)
qq(DMPs$P.Value)
dev.off()

png(file = "output_CrossPhase/Figures/QQplot_Baselineseverity_10CtrlPCs_5AncPCs_limma.png", width = 5, height = 5, units = "in", res = 300)
qq(DMPs$P.Value)
dev.off()

lambda_table[7,2] <- lambda(DMPs$P.Value)

### 15 Ctrl PCs, 5 Anc PCs ###
design <- model.matrix(Mvalues_filt[1, ] ~ severity + Sex + Age + smoking + Collection_Year + cell_PC1 + cell_PC2 +
                         Ctrl_PC1 + Ctrl_PC2 + Ctrl_PC3 + Ctrl_PC5 + Ctrl_PC6 + Ctrl_PC7 + Ctrl_PC8 + Ctrl_PC9 + Ctrl_PC10 +
                         Ctrl_PC11 + Ctrl_PC12 + Ctrl_PC13 + Ctrl_PC14 + Ctrl_PC15 +
                         snps_PC1 + snps_PC2 + snps_PC3 + snps_PC4 + snps_PC5)
fit <- lmFit(Mvalues_filt, design)
fit <- eBayes(fit)

DMPs <- topTable(fit, num=Inf, coef=2, confint = TRUE)

pdf(file = "output_CrossPhase/Figures/QQplot_Baselineseverity_15CtrlPCs_5AncPCs_limma.pdf", width = 5, height = 5)
qq(DMPs$P.Value)
dev.off()

png(file = "output_CrossPhase/Figures/QQplot_Baselineseverity_15CtrlPCs_5AncPCs_limma.png", width = 5, height = 5, units = "in", res = 300)
qq(DMPs$P.Value)
dev.off()

lambda_table[8,2] <- lambda(DMPs$P.Value)






### 2 Ctrl PCs, 10 Anc PCs ###
design <- model.matrix(Mvalues_filt[1, ] ~ severity + Sex + Age + smoking + Collection_Year + cell_PC1 + cell_PC2 + 
                         Ctrl_PC1 + Ctrl_PC2 + 
                         snps_PC1 + snps_PC2 + snps_PC3 + snps_PC4 + snps_PC5 + snps_PC6 + snps_PC7 + snps_PC8 + snps_PC9 + snps_PC10)
fit <- lmFit(Mvalues_filt, design)
fit <- eBayes(fit)

DMPs <- topTable(fit, num=Inf, coef=2, confint = TRUE)

pdf(file = "output_CrossPhase/Figures/QQplot_Baselineseverity_2CtrlPCs_10AncPCs_limma.pdf", width = 5, height = 5)
qq(DMPs$P.Value)
dev.off()

png(file = "output_CrossPhase/Figures/QQplot_Baselineseverity_2CtrlPCs_10AncPCs_limma.png", width = 5, height = 5, units = "in", res = 300)
qq(DMPs$P.Value)
dev.off()

lambda_table[9,2] <- lambda(DMPs$P.Value)


### 5 Ctrl PCs, 10 Anc PCs ###
design <- model.matrix(Mvalues_filt[1, ] ~ severity + Sex + Age + smoking + Collection_Year + cell_PC1 + cell_PC2 + 
                         Ctrl_PC1 + Ctrl_PC2 + Ctrl_PC3 + Ctrl_PC5 +
                         snps_PC1 + snps_PC2 + snps_PC3 + snps_PC4 + snps_PC5 + snps_PC6 + snps_PC7 + snps_PC8 + snps_PC9 + snps_PC10)
fit <- lmFit(Mvalues_filt, design)
fit <- eBayes(fit)

DMPs <- topTable(fit, num=Inf, coef=2, confint = TRUE)

pdf(file = "output_CrossPhase/Figures/QQplot_Baselineseverity_5CtrlPCs_10AncPCs_limma.pdf", width = 5, height = 5)
qq(DMPs$P.Value)
dev.off()

png(file = "output_CrossPhase/Figures/QQplot_Baselineseverity_5CtrlPCs_10AncPCs_limma.png", width = 5, height = 5, units = "in", res = 300)
qq(DMPs$P.Value)
dev.off()

lambda_table[10,2] <- lambda(DMPs$P.Value)


### 10 Ctrl PCs, 10 Anc PCs ###
design <- model.matrix(Mvalues_filt[1, ] ~ severity + Sex + Age + smoking + Collection_Year + cell_PC1 + cell_PC2 + 
                         Ctrl_PC1 + Ctrl_PC2 + Ctrl_PC3 + Ctrl_PC5 + Ctrl_PC6 + Ctrl_PC7 + Ctrl_PC8 + Ctrl_PC9 + Ctrl_PC10 +
                         snps_PC1 + snps_PC2 + snps_PC3 + snps_PC4 + snps_PC5 + snps_PC6 + snps_PC7 + snps_PC8 + snps_PC9 + snps_PC10)
fit <- lmFit(Mvalues_filt, design)
fit <- eBayes(fit)

DMPs <- topTable(fit, num=Inf, coef=2, confint = TRUE)

pdf(file = "output_CrossPhase/Figures/QQplot_Baselineseverity_10CtrlPCs_10AncPCs_limma.pdf", width = 5, height = 5)
qq(DMPs$P.Value)
dev.off()

png(file = "output_CrossPhase/Figures/QQplot_Baselineseverity_10CtrlPCs_10AncPCs_limma.png", width = 5, height = 5, units = "in", res = 300)
qq(DMPs$P.Value)
dev.off()

lambda_table[11,2] <- lambda(DMPs$P.Value)

### 15 Ctrl PCs, 10 Anc PCs ###
design <- model.matrix(Mvalues_filt[1, ] ~ severity + Sex + Age + smoking + Collection_Year + cell_PC1 + cell_PC2 + 
                         Ctrl_PC1 + Ctrl_PC2 + Ctrl_PC3 + Ctrl_PC5 + Ctrl_PC6 + Ctrl_PC7 + Ctrl_PC8 + Ctrl_PC9 + Ctrl_PC10 +
                         Ctrl_PC11 + Ctrl_PC12 + Ctrl_PC13 + Ctrl_PC14 + Ctrl_PC15 +
                         snps_PC1 + snps_PC2 + snps_PC3 + snps_PC4 + snps_PC5 + snps_PC6 + snps_PC7 + snps_PC8 + snps_PC9 + snps_PC10)
fit <- lmFit(Mvalues_filt, design)
fit <- eBayes(fit)

DMPs <- topTable(fit, num=Inf, coef=2, confint = TRUE)

pdf(file = "output_CrossPhase/Figures/QQplot_Baselineseverity_15CtrlPCs_10AncPCs_limma.pdf", width = 5, height = 5)
qq(DMPs$P.Value)
dev.off()

png(file = "output_CrossPhase/Figures/QQplot_Baselineseverity_15CtrlPCs_10AncPCs_limma.png", width = 5, height = 5, units = "in", res = 300)
qq(DMPs$P.Value)
dev.off()

lambda_table[12,2] <- lambda(DMPs$P.Value)




### 2 Ctrl PCs, 1 Anc PCs ###
design <- model.matrix(Mvalues_filt[1, ] ~ severity + Sex + Age + smoking + Collection_Year + cell_PC1 + cell_PC2 + 
                         Ctrl_PC1 + Ctrl_PC2 +
                         snps_PC1)
fit <- lmFit(Mvalues_filt, design)
fit <- eBayes(fit)

DMPs <- topTable(fit, num=Inf, coef=2, confint = TRUE)

pdf(file = "output_CrossPhase/Figures/QQplot_Baselineseverity_2CtrlPCs_1AncPCs_limma.pdf", width = 5, height = 5)
qq(DMPs$P.Value)
dev.off()

png(file = "output_CrossPhase/Figures/QQplot_Baselineseverity_2CtrlPCs_1AncPCs_limma.png", width = 5, height = 5, units = "in", res = 300)
qq(DMPs$P.Value)
dev.off()

lambda_table[13,2] <- lambda(DMPs$P.Value)


### 5 Ctrl PCs, 1 Anc PCs ###
design <- model.matrix(Mvalues_filt[1, ] ~ severity + Sex + Age + smoking + Collection_Year + cell_PC1 + cell_PC2 +
                         Ctrl_PC1 + Ctrl_PC2 + Ctrl_PC3 + Ctrl_PC5 +
                         snps_PC1)
fit <- lmFit(Mvalues_filt, design)
fit <- eBayes(fit)

DMPs <- topTable(fit, num=Inf, coef=2, confint = TRUE)

pdf(file = "output_CrossPhase/Figures/QQplot_Baselineseverity_5CtrlPCs_1AncPCs_limma.pdf", width = 5, height = 5)
qq(DMPs$P.Value)
dev.off()

png(file = "output_CrossPhase/Figures/QQplot_Baselineseverity_5CtrlPCs_1AncPCs_limma.png", width = 5, height = 5, units = "in", res = 300)
qq(DMPs$P.Value)
dev.off()

lambda_table[14,2] <- lambda(DMPs$P.Value)


### 10 Ctrl PCs, 1 Anc PCs ###
design <- model.matrix(Mvalues_filt[1, ] ~ severity + Sex + Age + smoking + Collection_Year + cell_PC1 + cell_PC2 +
                         Ctrl_PC1 + Ctrl_PC2 + Ctrl_PC3 + Ctrl_PC5 + Ctrl_PC6 + Ctrl_PC7 + Ctrl_PC8 + Ctrl_PC9 + Ctrl_PC10 +
                         snps_PC1)
fit <- lmFit(Mvalues_filt, design)
fit <- eBayes(fit)

DMPs <- topTable(fit, num=Inf, coef=2, confint = TRUE)

pdf(file = "output_CrossPhase/Figures/QQplot_Baselineseverity_10CtrlPCs_1AncPCs_limma.pdf", width = 5, height = 5)
qq(DMPs$P.Value)
dev.off()

png(file = "output_CrossPhase/Figures/QQplot_Baselineseverity_10CtrlPCs_1AncPCs_limma.png", width = 5, height = 5, units = "in", res = 300)
qq(DMPs$P.Value)
dev.off()

lambda_table[15,2] <- lambda(DMPs$P.Value)


### 15 Ctrl PCs, 1 Anc PCs ###
design <- model.matrix(Mvalues_filt[1, ] ~ severity + Sex + Age + smoking + Collection_Year + cell_PC1 + cell_PC2 + 
                         Ctrl_PC1 + Ctrl_PC2 + Ctrl_PC3 + Ctrl_PC5 + Ctrl_PC6 + Ctrl_PC7 + Ctrl_PC8 + Ctrl_PC9 + Ctrl_PC10 +
                         Ctrl_PC11 + Ctrl_PC12 + Ctrl_PC13 + Ctrl_PC14 + Ctrl_PC15 +
                         snps_PC1)
fit <- lmFit(Mvalues_filt, design)
fit <- eBayes(fit)

DMPs <- topTable(fit, num=Inf, coef=2, confint = TRUE)

pdf(file = "output_CrossPhase/Figures/QQplot_Baselineseverity_15CtrlPCs_1AncPCs_limma.pdf", width = 5, height = 5)
qq(DMPs$P.Value)
dev.off()

png(file = "output_CrossPhase/Figures/QQplot_Baselineseverity_15CtrlPCs_1AncPCs_limma.png", width = 5, height = 5, units = "in", res = 300)
qq(DMPs$P.Value)
dev.off()

lambda_table[16,2] <- lambda(DMPs$P.Value)



# EXPORT LAMBDA TABLE
write_xlsx(lambda_table, path = "output_CrossPhase/Tables/Lambda_Baselineseverity_limma.xlsx")



################################################################################
# annotate FINAL MODEL
################################################################################

### 5 Ctrl PCs, 1 Anc PC ###
design <- model.matrix(Mvalues_filt[1, ] ~ severity + Sex + Age + smoking + Collection_Year + 
                         cell_PC1 + cell_PC2 + Ctrl_PC1 + Ctrl_PC2 + Ctrl_PC3 + Ctrl_PC5 + snps_PC1)
fit <- lmFit(Mvalues_filt, design)
fit <- eBayes(fit)

DMPs <- topTable(fit, num=Inf, coef=2, confint = TRUE)
DMPs$cgID <- rownames(DMPs)
lambda(DMPs$P.Value) #0.9486756

# standard error
DMPs <- DMPs[order(rownames(DMPs)), ]
SE <- as.data.frame(sqrt(fit$s2.post) * fit$stdev.unscaled)
SE <- SE[order(rownames(SE)), ]
DMPs$SE <- SE$severity
DMPs <- DMPs[, c("cgID", "logFC", "CI.L", "CI.R", "AveExpr", "t", "P.Value", "adj.P.Val", "B", "SE")]

# CORRECT FOR MULTIPLE TESTING
DMPs$adj_p_BH <- p.adjust(DMPs$P.Value, method = "BH")
DMPs$adj_p_Bonferroni <- p.adjust(DMPs$P.Value, method = "bonferroni")

# EXPORT
save(DMPs, file = "output_CrossPhase/RData/DMPs_Baselineseverity_5CtrlPCs_1AncPC_limma.RData")

# annotate RESULTS AND SAVE
DMPs_anno <- merge(DMPs, anno_upd, by.x = "cgID", by.y = "Name", all.x = TRUE)
save(DMPs_anno, file = "output_CrossPhase/RData/DMPs_Baselineseverity_5CtrlPCs_1AncPC_limma_anno.RData")
rm(DMPs)

# EXPORT SIGNIFICANT RESULTS
signif_DMPs_Bonferroni <- DMPs_anno[which(DMPs_anno$adj_p_Bonferroni <= 0.05),]
nrow(signif_DMPs_Bonferroni) #0
signif_DMPs_BH <- DMPs_anno[which(DMPs_anno$adj_p_BH <= 0.05),]
nrow(signif_DMPs_BH) #0
write_xlsx(signif_DMPs_Bonferroni, path = "output_CrossPhase/Tables/DMPs_Baselineseverity_5CtrlPCs_1AncPC_limma_signif_Bonferroni.xlsx")
save(signif_DMPs_Bonferroni, file = "output_CrossPhase/RData/DMPs_Baselineseverity_5CtrlPCs_1AncPC_limma_signif_Bonferroni.RData")
write_xlsx(signif_DMPs_BH, path = "output_CrossPhase/Tables/DMPs_Baselineseverity_5CtrlPCs_1AncPC_limma_signif_BH.xlsx")
save(signif_DMPs_BH, file = "output_CrossPhase/RData/DMPs_Baselineseverity_5CtrlPCs_1AncPC_limma_signif_BH.RData")




################################################################################
# DMRs
################################################################################

####################### PREPARE ################################################


stop("export summary statistics on Mac computer to run combp with ENmix package and import again")
# run:
# combp_input <- data.frame(chr = DMPs_anno$CHR, start = DMPs_anno$MAPINFO, end = DMPs_anno$MAPINFO + 1, p = DMPs_annp$P.Value, probe = DMPs_anno$cgID)
# combp_result <- combp(combp_input, dist.cutoff = 750, seed = 0.001, region_plot = F, mht_plot = F)


combp_result <- as.data.frame(read_xlsx("output_CrossPhase/Tables/combp_Severity_CrossPhase.xlsx"))

combp_sign <- adapt_combp(combp_result, DMPs_anno, anno_upd, nr_CpGs = 3, nr_signif_CpGs = 3, signif_proportion = 0.5)
#"significant DMRs before filtering step: 16"
#"significant DMRs after filtering: 5"

write_xlsx(combp_sign, "output_CrossPhase/Tables/DMRs_combp_CaseCtrl_5CtrlPCs_1AncPC_filtered.xlsx")


################################################################################
# MANHATTAN PLOT
################################################################################

# MANHATTAN PLOT
Manhattan_plot <- Manhattan(DMPs_anno, sex = "FM_auto", correction= "BH", combp_sign) #ignore warning messages

ggsave("output_CrossPhase/Figures/Manhattan_Baselineseverity_5CtrlPCs_1AncPC.svg", Manhattan_plot, units = "cm", width = 13, height = 9, dpi = 300)
ggsave("output_CrossPhase/Figures/Manhattan_Baselineseverity_5CtrlPCs_1AncPC.pdf", Manhattan_plot, units = "cm", width = 13, height = 9, dpi = 300)
ggsave("output_CrossPhase/Figures/Manhattan_Baselineseverity_5CtrlPCs_1AncPC.png", Manhattan_plot, units = "cm", width = 13, height = 9, dpi = 400)



################################################################################
# MQTL ANALYSIS
################################################################################

##### GENERAL THINGS ###########################################################

load("S:/Project/WP-genetics/05_Kira_mQTL/4_Final_SNP_files/Matt_samplesheet.RData")
load("S:/Project/WP-genetics/05_Kira_mQTL/4_Final_SNP_files/Matt_SNPmatrix.RData")
load("S:/Project/WP-genetics/05_Kira_mQTL/4_Final_SNP_files/Matt_map.RData")


##### Sample filtering #########################################################
samples_filt <- samplesheet[which(samplesheet$Time_point == "D1" & samplesheet$Resp_nr %in% samplesheet_Matt$Resp_nr), ]
nrow(samples_filt) #371
length(unique(samples_filt$Resp_nr)) #371
table(is.na(samples_filt$Pre_YB_Sum)) #FALSE: 371


# Genotyping SNPs
Matt_translation_filtered <- samplesheet_Matt[which(samplesheet_Matt$Resp_nr %in% samples_filt$Resp_nr), ]
write.table(Matt_translation_filtered[, c("Resp_nr", "Resp_nr")], file = "S:/Project/WP-genetics/05_Kira_mQTL/X_SEVERITY//Baseline_sampleIDs.txt",
            row.names = FALSE, col.names = FALSE, quote = FALSE)

stop("PERFORM PCA IN PLINK. This is not an error.")


snpsprobe_PCAscores <- read.table("S:/Project/WP-genetics/05_Kira_mQTL/X_SEVERITY/PCA_results.eigenvec", header = FALSE)
colnames(snpsprobe_PCAscores) <- c("FID", "IID", paste0("PC", 1:20))

# filter based on successful genotyping PCs & order
samples_filt2 <- samples_filt[which(samples_filt$Resp_nr %in% snpsprobe_PCAscores$FID), ]
rownames(samples_filt2) <- samples_filt2$Resp_nr
samples_filt  <- samples_filt[sort(rownames(samples_filt)), ]

# extract genotyping PCs
rownames(snpsprobe_PCAscores) <- snpsprobe_PCAscores$FID
snpsprobe_PCAscores <- snpsprobe_PCAscores[sort(rownames(snpsprobe_PCAscores)), ]

snps_PC1 = snpsprobe_PCAscores$PC1
snps_PC2 = snpsprobe_PCAscores$PC2
snps_PC3 = snpsprobe_PCAscores$PC3
snps_PC4 = snpsprobe_PCAscores$PC4
snps_PC5 = snpsprobe_PCAscores$PC5
snps_PC6 = snpsprobe_PCAscores$PC6
snps_PC7 = snpsprobe_PCAscores$PC7
snps_PC8 = snpsprobe_PCAscores$PC8
snps_PC9 = snpsprobe_PCAscores$PC9
snps_PC10 = snpsprobe_PCAscores$PC10


# filter
rownames(samples_filt2) <- samples_filt2$Resp_nr
samples_filt2 <- samples_filt2[sort(rownames(samples_filt2)), ]

beta_filt <- beta[, samples_filt$Basename]
Mvalues_filt <- Mvalues[, samples_filt$Basename]


# covariables
age <- scale(as.numeric(samples_filt2$Age))
smoking = scale(as.numeric(samples_filt2$smoking))
sex <- as.factor(samples_filt2$Sex)
Collection_year <- as.factor(samples_filt2$Collection_year)

# PCA
ctrl_sorted <- ctrl[, samples_filt2$Basename]
ctrlprobe_PCAscores <- ctrl_probe_PCA(ctrl, samples_filt2)
Ctrl_PC1 = ctrlprobe_PCAscores$PC1
Ctrl_PC2 = ctrlprobe_PCAscores$PC2
Ctrl_PC3 = ctrlprobe_PCAscores$PC3
Ctrl_PC5 = ctrlprobe_PCAscores$PC5

cellcounts_PCAscores <- cell_type_PCA(samples_filt2, c("Epi", "Fib", "comb_ICs"))
cell_PC1 = cellcounts_PCAscores$PC1
cell_PC2 = cellcounts_PCAscores$PC2


# ADAPT DNAm
# adjust beta values
covar_matrix <- as.matrix(data.frame(Age = age, 
                                     cell_PC1 = cell_PC1,
                                     cell_PC2 = cell_PC2, 
                                     smoking = smoking,
                                     Ctrl_PC1=Ctrl_PC1, 
                                     Ctrl_PC2=Ctrl_PC2, 
                                     Ctrl_PC3=Ctrl_PC3,
                                     Ctrl_PC5=Ctrl_PC5,
                                     snps_PC1=snps_PC1, 
                                     snps_PC2=snps_PC2,
                                     snps_PC3=snps_PC3,
                                     snps_PC4=snps_PC4,
                                     snps_PC5=snps_PC5,
                                     snps_PC6=snps_PC6,
                                     snps_PC7=snps_PC7,
                                     snps_PC8=snps_PC8,
                                     snps_PC9=snps_PC9,
                                     snps_PC10=snps_PC10))

Mvalues_wobatch_genotypes <- removeBatchEffect(Mvalues_filt, covariates = covar_matrix, batch = sex, batch2 = Collection_year)
rm(covar_matrix)

beta_wobatch_genotypes <- M2B(Mvalues_wobatch_genotypes)
rm(Mvalues_wobatch_genotypes)

map_Matt$chr <- paste0("chr", map_Matt$chr_numeric)

#### MQTL ANALYSIS #############################################################

# NEW TABLE FOR RESULTS
mQTL_results_comb <- as.data.frame(matrix(data = NA, nrow =0, ncol = 10))
colnames(mQTL_results_comb) <- c("DMR", "SNP", 
                                 "Estimate_DNAm", "SE_DNAm", "t_value_DNAm", "p_value_DNAm",
                                 "Estimate_severity", "SE_severity", "t_value_severity", "p_value_severity")



for (j in c(1:nrow(combp_sign))){
  
  # EXTRACT INFOS FROM DMR
  chr <- combp_sign$chr[j]
  
  if (chr != "chrX" & chr != "chrY"){
    
    start <- as.numeric(combp_sign$start[j])
    end <- as.numeric(combp_sign$end[j])
    GeneString <- combp_sign$GeneString[j]
    GeneString2 <- gsub(";", "_", GeneString)
    DMR_cpgs <- unique(anno_upd$Name[which(anno_upd$CHR == chr & anno_upd$MAPINFO >= start & anno_upd$MAPINFO <= end)])
    beta_DMR <- beta_filt[rownames(beta_filt) %in% DMR_cpgs, ]
    
    # COMBINE DMR AVERAGE DNAm WITH SAMPLESHEET INFO
    DMR_DNAm <- add_avgDNAm(samples_filt2, beta_DMR, "Basename", c("Resp_nr", "Diagnosis"))
    DMR_DNAm$Avg_Mvalues <-  B2M(DMR_DNAm[, "AvgDMRmethylation"])
    
    DMR_DNAm$Pre_YB_Sum <- NA
    for (m in c(1:nrow(DMR_DNAm))){
      Basename <- DMR_DNAm$Basename[m]
      Severity <- samples_filt2$Pre_YB_Sum[which(samples_filt2$Basename == Basename)]
      DMR_DNAm$Pre_YB_Sum[m] <- Severity
    }
    DMR_DNAm$Pre_YB_Sum <- as.numeric(DMR_DNAm$Pre_YB_Sum)
    
    # SNPs FOR DMR
    SNPs <- map_Matt$SNP[which(map_Matt$chr == chr & 
                                             map_Matt$pos >= (start - 1000000) &
                                             map_Matt$pos <= (end + 1000000))]
    
    
    if(length(SNPs) > 0){
      
      # new results df
      mQTL_results <- as.data.frame(matrix(data = NA, nrow = length(SNPs), ncol = 10))
      rownames(mQTL_results) <- SNPs
      colnames(mQTL_results) <- c("DMR", "SNP", 
                                  "Estimate_DNAm", "SE_DNAm", "t_value_DNAm", "p_value_DNAm",
                                  "Estimate_severity", "SE_severity", "t_value_severity", "p_value_severity")
      mQTL_results$DMR <- GeneString
      
      
      
      # for each SNP
      for (k in c(1: length(SNPs))){
        SNP <- SNPs[k]
        SNP_genotypes <- as.vector(snp_matrix_Matt[as.character(DMR_DNAm$Resp_nr), SNP])
        DMR_DNAm$SNP <- SNP_genotypes
        DMR_DNAm$SNP <- as.numeric(DMR_DNAm$SNP)
        DMR_DNAm$SNP[which(DMR_DNAm$SNP == 0)] <- NA
        SNP_data <- DMR_DNAm$SNP
        SNP_data_frequency <- as.data.frame(table(SNP_data))
        severity <- DMR_DNAm$Pre_YB_Sum
        
        
        # run linear model (no allele can be >95% of frequency!)
        if(nrow(SNP_data_frequency) > 1 & !any(SNP_data_frequency$Freq > 0.95*sum(SNP_data_frequency$Freq))){
          
          mQTL_results$SNP[k] <- SNP
          
          # DNAm ~ genotype
          lm_result <- summary(lm(DMR_DNAm$Avg_Mvalues ~ SNP_data + sex + age + smoking + Collection_year + 
                                    cell_PC1 + cell_PC2 + 
                                    Ctrl_PC1 + Ctrl_PC2 + Ctrl_PC3 + Ctrl_PC5 +
                                    snps_PC1 + snps_PC2 + snps_PC3 + snps_PC4 + snps_PC5 + snps_PC6 + snps_PC7 + snps_PC8 + snps_PC9  + snps_PC10))
          
          lm_result2 <- summary(lm(severity ~ SNP_data + sex + age +
                                         snps_PC1 + snps_PC2 + snps_PC3 + snps_PC4 + snps_PC5 + snps_PC6 + snps_PC7 + snps_PC8 + snps_PC9  + snps_PC10))
          
          
          if ("SNP_data" %in% rownames(lm_result$coefficients)){
            mQTL_results$Estimate_DNAm[k] <- lm_result$coefficients["SNP_data", "Estimate"]
            mQTL_results$SE_DNAm[k] <- lm_result$coefficients["SNP_data", "Std. Error"]
            mQTL_results$t_value_DNAm[k] <- lm_result$coefficients["SNP_data", "t value"]
            mQTL_results$p_value_DNAm[k] <- lm_result$coefficients["SNP_data", "Pr(>|t|)"]
            
            mQTL_results$Estimate_severity[k] <- lm_result2$coefficients["SNP_data", "Estimate"]
            mQTL_results$SE_severity[k] <- lm_result2$coefficients["SNP_data", "Std. Error"]
            mQTL_results$t_value_severity[k] <- lm_result2$coefficients["SNP_data", "t value"]
            mQTL_results$p_value_severity[k] <- lm_result2$coefficients["SNP_data", "Pr(>|t|)"]
          }
        }
        rm(SNP_data)
      }
      mQTL_results_comb <- rbind(mQTL_results_comb, mQTL_results)
    }
  }
}

# CORRECTION FOR MULTIPLE TESTING
mQTL_results_comb <- mQTL_results_comb[which(!is.na(mQTL_results_comb$SNP)), ]
mQTL_results_comb$Bonferroni_all_DNAm <- p.adjust(p = mQTL_results_comb$p_value_DNAm, method = "bonferroni")
mQTL_results_comb$BH_all_DNAm <- p.adjust(p = mQTL_results_comb$p_value_DNAm, method = "BH")
rownames(mQTL_results_comb) <- 1:nrow(mQTL_results_comb)

# EXTRACT SIGNIFICANT mQTLS AND ADJUST P VALUES
mQTL_results_comb_sign <- mQTL_results_comb[which(mQTL_results_comb$BH_all_DNAm <= 0.05), ]

rm(mQTL_results)

write_xlsx(mQTL_results_comb_sign, path = "output_CrossPhase/Tables/mQTL_sign.xlsx")
save(mQTL_results_comb_sign, file = "output_CrossPhase/RData/mQTL_sign.RData")

write_xlsx(mQTL_results_comb, path = "output_CrossPhase/Tables/mQTL.xlsx")
save(mQTL_results_comb, file = "output_CrossPhase/RData/mQTL.RData")



###################

# Clumping

summary_stats_plink <- data.frame(SNP = mQTL_results_comb_sign$SNP, CHR = NA, BP = NA, P = mQTL_results_comb_sign$p_value_DNAm)

for (i in c(1:nrow(summary_stats_plink))){
  SNP <- summary_stats_plink$SNP[i]
  chr <- as.numeric(map_Matt$chr_numeric[which(map_Matt$SNP == SNP)])
  pos <- as.numeric(map_Matt$pos[which(map_Matt$SNP == SNP)])
  summary_stats_plink$CHR[i] <- chr
  summary_stats_plink$BP[i] <- pos
}


write.table(summary_stats_plink, "S:/Project/WP-genetics/05_Kira_mQTL/X_SEVERITY/BaselineSeverity_association_results_DNAm.assoc",
            quote = FALSE, row.names = FALSE, sep = "\t")

stop("Clumping - not an error")
# 33 clumps formed from 499 top variants

clumped_snps_DNAm <- read.table("S:/Project/WP-genetics/05_Kira_mQTL/X_SEVERITY/clumped_snps_final_DNAm.clumped", 
                           header = TRUE, stringsAsFactors = FALSE)

mQTL_results_comb_clumped_DNAm <- mQTL_results_comb_sign[which(mQTL_results_comb_sign$SNP %in% clumped_snps_DNAm$SNP), ]


mQTL_results_comb_clumped_DNAm$adj_p_severity_BH <- p.adjust(mQTL_results_comb_clumped_DNAm$p_value_severity, method = "BH")
mQTL_results_comb_clumped_DNAm$adj_p_severity_Bonferroni <- p.adjust(mQTL_results_comb_clumped_DNAm$p_value_severity, method = "bonferroni")

write_xlsx(mQTL_results_comb_clumped_DNAm, path = "output_CrossPhase/Tables/mQTL_sign_clumped_DNAm.xlsx")
save(mQTL_results_comb_clumped_DNAm, file = "output_CrossPhase/RData/mQTL_sign_clumped_DNAm.RData")






