#GTEx pretreatment

# downloaded from GTEx v11 website on Apr 2026.
tpm <- fread("~/New_Example/GTEx_Analysis_2025-08-22_v11_RNASeQCv2.4.3_gene_median_tpm.gct",skip=1)

tpm <- as.data.frame(tpm)

# remove in vitro samples
ivt <- c(
  "Cells_Cultured_fibroblasts",
  "Cells_EBV-transformed_lymphocytes"
)


tpm_clean <- tpm[, !(colnames(tpm) %in% ivt)]

# remove "mixed cells"

tpm_clean <- tpm_clean[, !grepl("Mixed_Cell", colnames(tpm_clean))]

rownames(tpm_clean) <- gsub("\\..*$","",tpm_clean$Name)

tpm_clean <- tpm_clean[,-(1:2)]

#Assigning tissues into group

tissue_groups <- list(
  
  Brain = grep("^Brain_", colnames(tpm_clean), value = TRUE),
  
  Adipose = grep("^Adipose_", colnames(tpm_clean), value = TRUE),
  
  Artery = grep("^Artery_", colnames(tpm_clean), value = TRUE),
  
  Heart = c("Heart_Atrial_Appendage", "Heart_Left_Ventricle"),
  
  Kidney = c("Kidney_Cortex", "Kidney_Medulla"),
  
  Liver = grep("^Liver", colnames(tpm_clean), value = TRUE),
  
  Pancreas = grep("^Pancreas", colnames(tpm_clean), value = TRUE),
  
  Colon = grep("^Colon_", colnames(tpm_clean), value = TRUE),
  
  Stomach = grep("^Stomach", colnames(tpm_clean), value = TRUE),
  
  Small_intestine = grep("^Small_Intestine", colnames(tpm_clean), value = TRUE),
  
  Esophagus = grep("^Esophagus", colnames(tpm_clean), value = TRUE),
  
  Skin = grep("^Skin_", colnames(tpm_clean), value = TRUE),
  
  Reproductive_female = c(
    "Ovary", "Uterus", "Vagina", "Cervix_Ectocervix", "Cervix_Endocervix", "Fallopian_Tube"
  ),
  
  Reproductive_male = c("Testis", "Prostate"),
  
  Endocrine = c("Adrenal_Gland", "Pituitary", "Thyroid"),
  
  Spleen = c("Spleen"),
  
  Whole_blood = c("Whole_Blood"),
  
  Nervous_peripheral = c("Nerve_Tibial"),
  
  Muscle = c("Muscle_Skeletal"),
  
  Lung = c("Lung"),
  
  Breast = c("Breast_Mammary_Tissue"),
  
  Salivary = c("Minor_Salivary_Gland"),
  
  Bladder = c("Bladder")
)

tissue_map <- stack(tissue_groups)

# Rename columns
colnames(tissue_map) <- c("Tissue", "Group")


write.csv(tissue_map,"~/New_Example/tissue_map_input.csv",row.names=F)

write.csv(tpm_clean,"~/New_Example/GTEx_Processed_RNASeQCv2.4.3_gene_median_tpm_clean.csv")

save(tissue_map,file="~/New_Example/tissue_map.rda")

tissue_tpm_gtex <- tpm_clean

save(tissue_tpm_gtex,file="~/New_Example/tissue_tpm_gtex.rda")
