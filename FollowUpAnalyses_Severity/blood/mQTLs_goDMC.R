
setwd("/Users/kirahoeffler/OneDrive - University of Bergen/PhD/19_Meta-Analyses/Meta_Follow_Up/Severity_Blood/")

################################################################################
# LIBRARIES #
################################################################################

library(readxl)
library(writexl)

################################################################################
# LOAD
################################################################################

# GoDMC mQTL dataset
load("../../../14_Downloads/GoDMC/GoDMC_cis.RData") #fixed effects

#blood results
DMRs_DMPs <- as.data.frame(read_xlsx("DMRs_DMPs.xlsx"))

#sumstats
load("MetaResult_Blood_ProbesRemoved_Anno_compr.RData")

# annotation
load("../UPDATED_ANNOTATION_v1v2.RData")
annov1v2 <- annov1v2[which(annov1v2$Name %in% res.meta.anno$cgID), ]
annov1v2$chr[which(annov1v2$chr == "chr14_GL000009v2_random")] <- "chr14"
annov1v2$chr[which(annov1v2$chr == "chr14_KI270846v1_alt")] <- "chr14"
annov1v2$chr[which(annov1v2$chr == "chr17_KI270857v1_alt")] <- "chr17"
annov1v2$chr[which(annov1v2$chr == "chr17_KI270909v1_alt")] <- "chr17"
annov1v2$chr[which(annov1v2$chr == "chr19_KI270938v1_alt")] <- "chr19"
annov1v2$chr[which(annov1v2$chr == "chr22_KI270879v1_alt")] <- "chr22"
annov1v2$chr[which(annov1v2$chr == "chr4_GL000008v2_random")] <- "chr4"
annov1v2$chr[which(annov1v2$chr == "chr8_KI270821v1_alt")] <- "chr8"

################################################################################
# extraxct mQTLs
################################################################################

mQTLs_all <- as.data.frame(matrix(data = NA, nrow=0, ncol = 8))
colnames(mQTLs_all) <- c("cpg", "snp", "beta_a1", "se", "pval", "freq_a1", "clumped", "Name")

mQTLs_clumped_all <- as.data.frame(matrix(data = NA, nrow=0, ncol = 8))
colnames(mQTLs_clumped_all) <- c("cpg", "snp", "beta_a1", "se", "pval", "freq_a1", "clumped", "Name")

DMRs_DMPs$probe[which(DMRs_DMPs$GeneString == "LTBP3")] <- "cg00846799"

for (i in 1:nrow(DMRs_DMPs)){
  probe <- DMRs_DMPs$probe[i]
  Name <- DMRs_DMPs$GeneString[i]
  
  probes <- strsplit(probe, ";")[[1]]
  
  dmr_mQTLs <- goDMC[which(goDMC$cpg %in% probes), ]
  if (nrow(dmr_mQTLs >0)){
    dmr_mQTLs$Name <- Name
  }
  
  
  mQTLs_all <- rbind(mQTLs_all, dmr_mQTLs)
  
  dmr_mQTLs_clumped <- dmr_mQTLs[which(dmr_mQTLs$clumped == TRUE), ]
  if (nrow(dmr_mQTLs_clumped >0)){
    dmr_mQTLs_clumped$Name <- Name
  }
  mQTLs_clumped_all <- rbind(mQTLs_clumped_all, dmr_mQTLs_clumped)
}

save(mQTLs_all, file = "mQTLs_all.RData")
write_xlsx(mQTLs_all, path = "mQTLs_all.xlsx")

save(mQTLs_clumped_all, file = "mQTLs_clumped_all.RData")
write_xlsx(mQTLs_clumped_all, path = "mQTLs_clumped_all.xlsx")

table(mQTLs_clumped_all$Name)

for (name in unique(mQTLs_clumped_all$Name)){
     mQTL_filt <- mQTLs_clumped_all[which(mQTLs_clumped_all$Name == name), ]
     print(name)
     print(table(mQTL_filt$cpg))
}
