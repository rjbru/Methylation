### Script to run methylation ages using dnaMEthyAge package
### https://github.com/yiluyucheng/dnaMethyAge

#devtools::install_github("yiluyucheng/dnaMethyAge")
#### Load libraries ####
#setwd("~path/to/Methylation")

#library(data.table)
#library(dnaMethyAge)
#library(tibble)
#library(dplyr)
#library(nlme)
#library(datawizard)
#library(ggplot2)
#library(ggpubr)
#library(corrplot)
#library(rstatix)
#library(tidyverse)
#library(haven)

### Read in beta file ####
Betas <- fread("BetasFile.csv") %>%
  column_to_rownames(var = "CpG")
head(Betas)
colnames(Betas)
rownames(Betas)
#Drop first column created by R - V1
Betas <- Betas[, -1]
head(Betas)

#Drop cPg site column now that row names are set
Betas2 <- Betas[!grepl("^ch\\.", rownames(Betas)[-1]), ]
colnames(Betas2)
rownames(Betas2)
head(Betas2)

### Read in phenotype/demographics file ####
Demographics <- read.csv("PhenotypeFile.csv")
#Pull Sample, Age, Sex values for info file
info <- Demographics[, c("Sample", "Age", "Sex", "FamilyID", "DNASource")]
#Add X before sample name in order for it to match to samples in Beta file
info$Sample <- paste("X", info$Sample, sep = "")
# Remove duplicates
values_to_exclude <- c("Duplicates_IDs", "Duplicates_IDs", "Duplicates_IDs")
info2 <- info %>%
  filter(!(Sample %in% values_to_exclude))

### Run methylation age functions ####
Horvath_age <- methyAge(Betas, age_info = info2, clock="HorvathS2013")
#Warning messages:1: In horvathPreprocess(betas, normalizeData = TRUE, use_cores = use_cores) :1270 CpG probes cannot be matched in horvath's ref probes, will set to NA2: In knnimp(x, k, maxmiss = rowmax, maxp = maxp) :1270 rows with more than 50 % entries missing; mean imputation used for these rows

# Example of running % weight missing
HorvathCpGs <- read.csv("HorvathCpGsFile.csv") #From each individual published weight file
horvath_cpgs <- HorvathCpGs$CpGmarker
horvath_weights <- HorvathCpGs$CoefficientTraining
names(horvath_weights) <- horvath_cpgs
missing_cpgs <- setdiff(horvath_cpgs, rownames(BetasFile))
missing_cpgs #18
missing_weights <- horvath_weights[missing_cpgs]
sum(missing_weights)
#-0.01918569
fraction_missing <- sum(abs(missing_weights)) / sum(abs(horvath_weights))
#0.038719318

Horvath2_age <- methyAge(Betas, age_info = info2, clock="HorvathS2018")
#Warning message: In methyAge(Betas, age_info = info2, clock = "HorvathS2018") : Found  9 out of 392 probes missing! They will be assigned with mean values from reference dataset, missing probes are: cg14614643 cg12869659 cg06737494 cg20755989 cg06448705 cg26843711 cg17266282 cg07172885 cg04858164
Hannum_age <- methyAge(Betas, age_info = info2, clock="HannumG2013")
#Warning message: In methyAge(Betas, age_info = info2, clock = "HannumG2013") : Found  6 out of 71 probes missing! They will be assigned with mean values from reference dataset, missing probes are: cg24079702 cg14361627 cg07927379 cg18473521 cg09651136 cg21139312
ZhangQ_age <- methyAge(Betas, age_info = info2, clock="ZhangQ2019")
#Warning message: In methyAge(Betas, age_info = info2, clock = "ZhangQ2019") : Found  6 out of 515 probes missing! They will be assigned with mean values from reference dataset, missing probes are: cg26147845 cg03633574 cg07172885 cg25450819 cg04092800 cg08468401
Dunedin_Pace <- methyAge(Betas, age_info = info2, clock="DunedinPACE")
#No warnings
PhenoAge_age <- methyAge(Betas, age_info = info2, clock="LevineM2018")
#In methyAge(Betas, age_info = info2, clock = "LevineM2018") :Found  5 out of 514 probes missing! They will be assigned with mean values from reference dataset, missing probes are: cg26665419 cg13654195 cg04359302 cg04616566 cg08212685
epiTOC_age <- methyAge(Betas, age_info = info2, clock="YangZ2016")
#Number of represented epiTOC CpGs = 352/385 Age acceleration is calculated as the residual resulting from a linear regression model which DNAm age is regressed on chronological age.
epiTOC2_age <- methyAge(Betas, age_info = info2, clock="epiTOC2")
#Number of represented epiTOC2 CpGs (max=163)=149 Age acceleration is calculated as the residual resulting from a linear regression model which DNAm age is regressed on chronological age.
PCGrimAge_age <- methyAge(Betas, age_info = info2, clock="PCGrimAge")
#In methyAge(Betas, age_info = info2, clock = "PCGrimAge") : Found  297 out of 78465 probes missing! They will be assigned with mean values from reference dataset, missing probes are:  cg00055529 cg00303335 cg00309204 cg00428598 cg00782690 cg00922857 cg00927294 cg01025434 cg01029637 cg01048107 cg01235387 cg01407477 cg01418153 cg01470356 cg01483824 cg01554625 cg01659459 cg01735191 cg01962758 cg01975672 cg02074780 cg02078558 cg02190353 cg02286968 cg02389949 cg02717117 cg02790260 cg02935305 cg02973263 cg02982160 cg03129645 cg03227037 cg03325522 cg03334213 cg03395898 cg03455765 cg03578331 cg03600687 cg03627881 cg03639929 cg03707502 cg03738329 cg03741862 cg03807314 cg04175872 cg04338890 cg04439862 cg04484789 cg04573872 cg04661674 cg04720713 cg04906886 cg04931090 cg05467458 cg05478809 cg05529097 cg05591701 cg05593667 cg05735659 cg05754641 cg06127801 cg06354975 cg06495961 cg06511049 cg06680863 cg06807993 cg06816161 cg07207858 cg07214954 cg07236114 cg07284339 cg07398350 cg07423571 cg07451641 cg07522661 cg07731620 cg08200691 cg08219700 cg08393317 cg0845 [... truncated]
ZhangY_age <- methyAge(Betas, age_info = info2, clock="ZhangY2017")
#Warning message: In methyAge(Betas, age_info = info2, clock = "ZhangY2017") : Found  2 out of 10 probes missing! They will be assigned with mean values from reference dataset, missing probes are: cg06126421 cg23665802
LuA_age <- methyAge(Betas, age_info = info2, clock="LuA2019")
#Warning message: In methyAge(Betas, age_info = info2, clock = "LuA2019") : Found  4 out of 141 probes missing! They will be assigned with mean values from reference dataset, missing probes are: cg13357922 cg10550416 cg12133423 cg16708895
cAge_age <- methyAge(Betas, age_info = info2, clock="BernabeuE2023c")
#Warning, non-conformable arguments - does not run
ShirebyG2020_age <- methyAge(Betas, age_info = info2, clock="ShirebyG2020")
#Warning message: In methyAge(Betas, age_info = info2, clock = "ShirebyG2020") : Found  3 out of 348 probes missing! They will be assigned with mean values from reference dataset, missing probes are: cg02795151 cg22131013 cg24346776
PedBE_age <- methyAge(Betas, age_info = info2, clock="McEwenL2019")
#Warning message: In methyAge(Betas, age_info = info2, clock = "McEwenL2019") : Found  2 out of 95 probes missing! They will be assigned with mean values from reference dataset, missing probes are: cg07809484 cg20755989
PanM2_age <- methyAge(Betas, age_info = info2, clock="LuA2023p2")
#No warnings:  Age acceleration is calculated as the residual resulting from a linear regression model which DNAm age is regressed on chronological age.
PanM3_age <- methyAge(Betas, age_info = info2, clock="LuA2023p3")
#No warnings:  Age acceleration is calculated as the residual resulting from a linear regression model which DNAm age is regressed on chronological age.

### Rename columns, extract, and then match into Phenotype (info) file ####
Hannum_age_new <- Hannum_age %>%
  rename(
    Hannum_mAge = mAge,
    Hannum_Age_Acceleration = Age_Acceleration
  ) %>%
  select(Sample, Hannum_mAge, Hannum_Age_Acceleration)

Horvath_age_new <- Horvath_age %>%
  rename(
    Horvath_mAge = mAge,
    Horvath_Age_Acceleration = Age_Acceleration
  ) %>%
  select(Sample, Horvath_mAge, Horvath_Age_Acceleration)

Horvath2_age_new <- Horvath2_age %>%
  rename(
    Horvath2_mAge = mAge,
    Horvath2_Age_Acceleration = Age_Acceleration
  ) %>%
  select(Sample, Horvath2_mAge, Horvath2_Age_Acceleration)

ZhangQ_age_new <- ZhangQ_age %>%
  rename(
    ZhangQ_mAge = mAge,
    ZhangQ_Age_Acceleration = Age_Acceleration
  ) %>%
  select(Sample, ZhangQ_mAge, ZhangQ_Age_Acceleration)

Dunedin_Pace_new <- Dunedin_Pace %>%
  rename(
    Dunedin_Pace = mAge,
    Dunedin_Pace_Acceleration = Age_Acceleration
  ) %>%
  select(Sample, Dunedin_Pace, Dunedin_Pace_Acceleration)

PhenoAge_age_new <- PhenoAge_age %>%
  rename(
    PhenoAge_mAge = mAge,
    PhenoAge_Acceleration = Age_Acceleration
  ) %>%
  select(Sample, PhenoAge_mAge, PhenoAge_Acceleration)

epiTOC_age_new <- epiTOC_age %>%
  rename(
    epiTOC_mitoticdivisions = mAge,
    epiTOC_Acceleration = Age_Acceleration
  ) %>%
  select(Sample, epiTOC_mitoticdivisions, epiTOC_Acceleration)

epiTOC2_age_new <- epiTOC2_age %>%
  rename(
    epiTOC2_mitoticdivisions = mAge,
    epiTOC2_Acceleration = Age_Acceleration
  ) %>%
  select(Sample, epiTOC2_mitoticdivisions, epiTOC2_Acceleration)

PCGrimAge_age_new <- PCGrimAge_age %>%
  rename(
    PCGrimAge_mAge = mAge,
    PCGrimAge_Acceleration = Age_Acceleration
  ) %>%
  select(Sample, PCGrimAge_mAge, PCGrimAge_Acceleration)

ZhangY_age_new <- ZhangY_age %>%
  rename(
    ZhangY_mAge = mAge,
    ZhangY_Acceleration = Age_Acceleration
  ) %>%
  select(Sample, ZhangY_mAge, ZhangY_Acceleration)

LuA_age_new <- LuA_age %>%
  rename(
    LuA_mAge = mAge,
    LuA_Acceleration = Age_Acceleration
  ) %>%
  select(Sample, LuA_mAge, LuA_Acceleration)

ShirebyG2020_age_new <- ShirebyG2020_age %>%
  rename(
    ShirebyG2020_mAge = mAge,
    ShirebyG2020_Acceleration = Age_Acceleration
  ) %>%
  select(Sample, ShirebyG2020_mAge, ShirebyG2020_Acceleration)

PedBE_age_new <- PedBE_age %>%
  rename(
    PedBE_mAge = mAge,
    PedBE_Acceleration = Age_Acceleration
  ) %>%
  select(Sample, PedBE_mAge, PedBE_Acceleration)

PanM2_age_new <- PanM2_age %>%
  rename(
    PanM2_mAge = mAge,
    PanM2_Acceleration = Age_Acceleration
  ) %>%
  select(Sample, PanM2_mAge, PanM2_Acceleration)

PanM3_age_new <- PanM3_age %>%
  rename(
    PanM3_mAge = mAge,
    PanM3_Acceleration = Age_Acceleration
  ) %>%
  select(Sample, PanM3_mAge, PanM3_Acceleration)

# Join all clocks into same file #
merged_info_mAge_clocks <- info %>%
  left_join(Hannum_age_new, by = "Sample") %>%
  left_join(Horvath_age_new, by = "Sample") %>%
  left_join(Horvath2_age_new, by = "Sample") %>%
  left_join(ZhangQ_age_new, by = "Sample") %>%
  left_join(Dunedin_Pace_new, by = "Sample") %>%
  left_join(PhenoAge_age_new, by = "Sample") %>%
  left_join(epiTOC_age_new, by = "Sample") %>%
  left_join(epiTOC2_age_new, by = "Sample") %>%
  left_join(PCGrimAge_age_new, by = "Sample") %>%
  left_join(ZhangY_age_new, by = "Sample") %>%
  left_join(LuA_age_new, by = "Sample") %>%
  left_join(ShirebyG2020_age_new, by = "Sample") %>%
  left_join(PedBE_age_new, by = "Sample") %>%
  left_join(PanM2_age_new, by = "Sample") %>%
  left_join(PanM3_age_new, by = "Sample")

#### Setting up and running LME models ####
merged_info_mAge_clocks$Sample <- gsub("^X", "",merged_info_mAge_clocks$Sample)
AgeSCALE <- center(merged_info_mAge_clocks$Age)
FamilyID <- as.factor(merged_info_mAge_clocks$FamilyID)
Data_Type <- merged_info_mAge_clocks$DNA_Source

Dunedin_model <- lme(Dunedin_Pace ~ Data_Type, random = ~ 1 | FamilyID, data = merged_info_mAge_clocks)
summary(Dunedin_model)

Dunedin_model_age <- lme(Dunedin_Pace ~ Data_Type + AgeSCALE, random = ~ 1 | FamilyID, data = merged_info_mAge_clocks)
summary(Dunedin_model_age)

DP_mod_sum <- summary(Dunedin_model_age)
p_values <- DP_mod_sum$tTable[, "p-value"]
print(p_values, digits = 22)

Hannum_model <- lme(Hannum_mAge ~ Data_Type, random = ~ 1 | FamilyID, data = merged_info_mAge_clocks)
summary(Hannum_model)

Hannum_model_age <- lme(Hannum_mAge ~ Data_Type + AgeSCALE, random = ~ 1 | FamilyID, data = merged_info_mAge_clocks)
summary(Hannum_model_age)

Han_mod_sum <- summary(Hannum_model_age)
p_values <- Han_mod_sum$tTable[, "p-value"]
print(p_values, digits = 22)

Horvath_model <- lme(Horvath_mAge ~ Data_Type, random = ~ 1 | FamilyID, data = merged_info_mAge_clocks)
summary(Horvath_model)

Horvath_model_age <- lme(Horvath_mAge ~ Data_Type + AgeSCALE, random = ~ 1 | FamilyID, data = merged_info_mAge_clocks)
summary(Horvath_model_age)

Hor_mod_sum <- summary(Horvath_model_age)
p_values <- Hor_mod_sum$tTable[, "p-value"]
print(p_values, digits = 22)

Horvath2_model <- lme(Horvath2_mAge ~ Data_Type, random = ~ 1 | FamilyID, data = merged_info_mAge_clocks)
summary(Horvath2_model)

Horvath2_model_age <- lme(Horvath2_mAge ~ Data_Type + AgeSCALE, random = ~ 1 | FamilyID, data = merged_info_mAge_clocks)
summary(Horvath2_model_age)

Hor2_mod_sum <- summary(Horvath2_model_age)
p_values <- Hor2_mod_sum$tTable[, "p-value"]
print(p_values, digits = 22)

ZhangQ_model <- lme(ZhangQ_mAge ~ Data_Type, random = ~ 1 | FamilyID, data = merged_info_mAge_clocks)
summary(ZhangQ_model)

ZhangQ_model_age <- lme(ZhangQ_mAge ~ Data_Type + AgeSCALE, random = ~ 1 | FamilyID, data = merged_info_mAge_clocks)
summary(ZhangQ_model_age)

ZhaQ_mod_sum <- summary(ZhangQ_model_age)
p_values <- ZhaQ_mod_sum$tTable[, "p-value"]
print(p_values, digits = 22)

PhenoAge_model <- lme(PhenoAge_mAge ~ Data_Type, random = ~ 1 | FamilyID, data = merged_info_mAge_clocks)
summary(PhenoAge_model)

PhenoAge_model_age <- lme(PhenoAge_mAge ~ Data_Type + AgeSCALE, random = ~ 1 | FamilyID, data = merged_info_mAge_clocks)
summary(PhenoAge_model_age)

Phen_mod_sum <- summary(PhenoAge_model_age)
p_values <- Phen_mod_sum$tTable[, "p-value"]
print(p_values, digits = 22)

epiTOC_model <- lme(epiTOC_mitoticdivisions ~ Data_Type, random = ~ 1 | FamilyID, data = merged_info_mAge_clocks)
summary(epiTOC_model)

epiTOC_model_age <- lme(epiTOC_mitoticdivisions ~ Data_Type + AgeSCALE, random = ~ 1 | FamilyID, data = merged_info_mAge_clocks)
summary(epiTOC_model_age)

epiT_mod_sum <- summary(epiTOC_model_age)
p_values <- epiT_mod_sum$tTable[, "p-value"]
print(p_values, digits = 22)

epiTOC2_model <- lme(epiTOC2_mitoticdivisions ~ Data_Type, random = ~ 1 | FamilyID, data = merged_info_mAge_clocks)
summary(epiTOC2_model)

epiTOC2_model_age <- lme(epiTOC2_mitoticdivisions ~ Data_Type + AgeSCALE, random = ~ 1 | FamilyID, data = merged_info_mAge_clocks)
summary(epiTOC2_model_age)

epiT2_mod_sum <- summary(epiTOC2_model_age)
p_values <- epiT2_mod_sum$tTable[, "p-value"]
print(p_values, digits = 22)

PCGrimAge_model <- lme(PCGrimAge_mAge ~ Data_Type, random = ~ 1 | FamilyID, data = merged_info_mAge_clocks)
summary(PCGrimAge_model)

PCGrimAge_model_age <- lme(PCGrimAge_mAge ~ Data_Type + AgeSCALE, random = ~ 1 | FamilyID, data = merged_info_mAge_clocks)
summary(PCGrimAge_model_age)

PCGr_mod_sum <- summary(PCGrimAge_model_age)
p_values <- PCGr_mod_sum$tTable[, "p-value"]
print(p_values, digits = 22)

ZhangY_model <- lme(ZhangY_mAge ~ Data_Type, random = ~ 1 | FamilyID, data = merged_info_mAge_clocks)
summary(ZhangY_model)

ZhangY_model_age <- lme(ZhangY_mAge ~ Data_Type + AgeSCALE, random = ~ 1 | FamilyID, data = merged_info_mAge_clocks)
summary(ZhangY_model_age)

ZhaY_mod_sum <- summary(ZhangY_model_age)
p_values <- ZhaY_mod_sum$tTable[, "p-value"]
print(p_values, digits = 22)

LuA_model <- lme(LuA_mAge ~ Data_Type, random = ~ 1 | FamilyID, data = merged_info_mAge_clocks)
summary(LuA_model)

LuA_model_age <- lme(LuA_mAge ~ Data_Type + AgeSCALE, random = ~ 1 | FamilyID, data = merged_info_mAge_clocks)
summary(LuA_model_age)

LuA_mod_sum <- summary(LuA_model_age)
p_values <- LuA_mod_sum$tTable[, "p-value"]
print(p_values, digits = 22)

ShirebyG_model <- lme(ShirebyG2020_mAge ~ Data_Type, random = ~ 1 | FamilyID, data = merged_info_mAge_clocks)
summary(ShirebyG_model)

ShirebyG_model_age <- lme(ShirebyG2020_mAge ~ Data_Type + AgeSCALE, random = ~ 1 | FamilyID, data = merged_info_mAge_clocks)
summary(ShirebyG_model_age)

Shir_mod_sum <- summary(ShirebyG_model_age)
p_values <- Shir_mod_sum$tTable[, "p-value"]
print(p_values, digits = 22)

PedBE_model <- lme(PedBE_mAge ~ Data_Type, random = ~ 1 | FamilyID, data = merged_info_mAge_clocks)
summary(PedBE_model)

PedBE_model_age <- lme(PedBE_mAge ~ Data_Type + AgeSCALE, random = ~ 1 | FamilyID, data = merged_info_mAge_clocks)
summary(PedBE_model_age)

PedBE_mod_sum <- summary(PedBE_model_age)
p_values <- PedBE_mod_sum$tTable[, "p-value"]
print(p_values, digits = 22)

PanM2_model <- lme(PanM2_mAge ~ Data_Type, random = ~ 1 | FamilyID, data = merged_info_mAge_clocks)
summary(PanM2_model)

PanM2_model_age <- lme(PanM2_mAge ~ Data_Type + AgeSCALE, random = ~ 1 | FamilyID, data = merged_info_mAge_clocks)
summary(PanM2_model_age)

PanM2_mod_sum <- summary(PanM2_model_age)
p_values <- PanM2_mod_sum$tTable[, "p-value"]
print(p_values, digits = 22)

PanM3_model <- lme(PanM3_mAge ~ Data_Type, random = ~ 1 | FamilyID, data = merged_info_mAge_clocks)
summary(PanM3_model)

PanM3_model_age <- lme(PanM3_mAge ~ Data_Type + AgeSCALE, random = ~ 1 | FamilyID, data = merged_info_mAge_clocks)
summary(PanM3_model_age)

PanM3_mod_sum <- summary(PanM3_model_age)
p_values <- PanM3_mod_sum$tTable[, "p-value"]
print(p_values, digits = 22)

# Hommel Correction #
pvalues <- c(2.447e-79, 1.099e-32, 7.243e-93, 3.130e-20, 7.259e-60, 4.094e-51, 3.707e-38, 7.398e-121, 8.081e-103, 3.950e-73, 1.470e-78, 8.356e-124, 9.684e-86, 1.587e-39)
fdr_HM4<-p.adjust(pvalues, method = "hommel")
print(fdr_HM4)
# 2.202e-78, 2.198e-32, 7.967e-92, 3.130e-20, 4.355e-59, 2.047e-50, 1.112e-37, 9.617e-120, 9.697e-102, 2.765e-72, 1.176e-77, 1.170e-122, 9.684e-85, 6.348e-39

#### Rank Analysis Test - using only one member per family - 100 iterations ####
###Hannum
# 1. Setup variables
set.seed(123)
n_iterations <- 100
cor_results <- list()

# 2. Run the loop
for (i in 1:n_iterations) {
  
  # One member per family - random
  family_member <- merged_info_mAge_clocks %>%
    group_by(FamilyID) %>%
    slice_sample(n = 1) %>%
    select(FamilyID, IndividualID) %>%  
    ungroup()
  
  # Filter the main dataset
  Methylation_family <- merged_info_mAge_clocks %>%
    semi_join(family_member, by = c("FamilyID", "IndividualID"))
  
  # Split by DNA Source
  Saliva_1fam <- subset(Methylation_family, DNA_Source == "Saliva")
  BC_1fam    <- subset(Methylation_family, DNA_Source == "Buffy_Coat")
  PBMC_1fam  <- subset(Methylation_family, DNA_Source == "PBMC")
  
  # Calculate Ranks (Ties average)
  Saliva_1fam$Rank_Hannum <- rank(Saliva_1fam$Hannum_mAge, ties.method = "average")
  BC_1fam$Rank_Hannum     <- rank(BC_1fam$Hannum_mAge, ties.method = "average")
  PBMC_1fam$Rank_Hannum   <- rank(PBMC_1fam$Hannum_mAge, ties.method = "average")
  PBMC_1fam$Rank_PhenoAge <- rank(PBMC_1fam$Age, ties.method = "average")
  
  # Merge datasets
  RankedData <- merge(Saliva_1fam[, c("IndividualID", "Rank_Hannum")], 
                      BC_1fam[, c("IndividualID", "Rank_Hannum")], by = "IndividualID", suffixes = c("_Saliva", "_BC"))
  RankedData <- merge(RankedData, 
                      PBMC_1fam[, c("IndividualID", "Rank_Hannum", "Rank_PhenoAge")], by = "IndividualID")
  
  colnames(RankedData)[4] <- "Rank_Hannum_PBMC"
  
  # Compute Spearman Correlation Matrix for this iteration
  RankedMatrix <- RankedData[, 2:5]
  cor_results[[i]] <- cor(RankedMatrix, method = "spearman")
}

# 3. Aggregate results
all_cor_arrays <- simplify2array(cor_results)

# Fisher's z transformation
z_matrix <- z_fisher(all_cor_arrays)
view(z_matrix)

# Calculate Mean Matrix
mean_cor_matrix <- apply(all_cor_arrays, 1:2, mean)
median_cor_matrix <- apply(all_cor_arrays, 1:2, median)
mean_z_matrix <- apply(z_matrix, 1:2, mean)
final_r <- tanh(mean_z_matrix)

# Calculate Range (Min and Max) Matrices
min_cor_matrix <- apply(all_cor_arrays, 1:2, min)
max_cor_matrix <- apply(all_cor_arrays, 1:2, max)

# 4. View Results
print(mean_cor_matrix)

# Plot the average results
corrplot(mean_cor_matrix, method = "circle", type = "upper",
         tl.col = "black", addCoef.col = "black", number.cex = 0.8,
         title = "Average Correlation over 100 Iterations", mar=c(0,0,1,0))

###Horvath1
# 1. Setup variables
n_iterations <- 100
cor_results <- list()

# 2. Run the loop
for (i in 1:n_iterations) {
  
  # One member per family - random
  family_member <- merged_info_mAge_clocks %>%
    group_by(FamilyID) %>%
    slice_sample(n = 1) %>%
    select(FamilyID, IndividualID) %>%  
    ungroup()
  
  # Filter the main dataset
  Methylation_family <- merged_info_mAge_clocks %>%
    semi_join(family_member, by = c("FamilyID", "IndividualID"))
  
  # Split by DNA Source
  Saliva_1fam <- subset(Methylation_family, DNA_Source == "Saliva")
  BC_1fam    <- subset(Methylation_family, DNA_Source == "Buffy_Coat")
  PBMC_1fam  <- subset(Methylation_family, DNA_Source == "PBMC")
  
  # Calculate Ranks (Ties average)
  Saliva_1fam$Rank_Horvath <- rank(Saliva_1fam$Horvath_mAge, ties.method = "average")
  BC_1fam$Rank_Horvath     <- rank(BC_1fam$Horvath_mAge, ties.method = "average")
  PBMC_1fam$Rank_Horvath   <- rank(PBMC_1fam$Horvath_mAge, ties.method = "average")
  PBMC_1fam$Rank_PhenoAge <- rank(PBMC_1fam$Age, ties.method = "average")
  
  # Merge datasets
  RankedData <- merge(Saliva_1fam[, c("IndividualID", "Rank_Horvath")], 
                      BC_1fam[, c("IndividualID", "Rank_Horvath")], by = "IndividualID", suffixes = c("_Saliva", "_BC"))
  RankedData <- merge(RankedData, 
                      PBMC_1fam[, c("IndividualID", "Rank_Horvath", "Rank_PhenoAge")], by = "IndividualID")
  
  colnames(RankedData)[4] <- "Rank_Horvath_PBMC"
  
  # Compute Spearman Correlation Matrix for this iteration
  RankedMatrix <- RankedData[, 2:5]
  cor_results[[i]] <- cor(RankedMatrix, method = "spearman")
}

# 3. Aggregate results
all_cor_arrays <- simplify2array(cor_results)

# Fisher's z transformation
z_matrix <- z_fisher(all_cor_arrays)

# Calculate Mean Matrix
mean_cor_matrix <- apply(all_cor_arrays, 1:2, mean)
median_cor_matrix <- apply(all_cor_arrays, 1:2, median)
mean_z_matrix <- apply(z_matrix, 1:2, mean)
final_r <- tanh(mean_z_matrix)

# Calculate Range (Min and Max) Matrices
min_cor_matrix <- apply(all_cor_arrays, 1:2, min)
max_cor_matrix <- apply(all_cor_arrays, 1:2, max)

# 4. View Results
print(mean_cor_matrix)

# Plot the average results
corrplot(mean_cor_matrix, method = "circle", type = "upper",
         tl.col = "black", addCoef.col = "black", number.cex = 0.8,
         title = "Average Correlation over 100 Iterations", mar=c(0,0,1,0))

###Horvath2
# 1. Setup variables
n_iterations <- 100
cor_results <- list()

# 2. Run the loop
for (i in 1:n_iterations) {
  
  # One member per family - random
  family_member <- merged_info_mAge_clocks %>%
    group_by(FamilyID) %>%
    slice_sample(n = 1) %>%
    select(FamilyID, IndividualID) %>%  
    ungroup()
  
  # Filter the main dataset
  Methylation_family <- merged_info_mAge_clocks %>%
    semi_join(family_member, by = c("FamilyID", "IndividualID"))
  
  # Split by DNA Source
  Saliva_1fam <- subset(Methylation_family, DNA_Source == "Saliva")
  BC_1fam    <- subset(Methylation_family, DNA_Source == "Buffy_Coat")
  PBMC_1fam  <- subset(Methylation_family, DNA_Source == "PBMC")
  
  # Calculate Ranks (Ties average)
  Saliva_1fam$Rank_Horvath2 <- rank(Saliva_1fam$Horvath2_mAge, ties.method = "average")
  BC_1fam$Rank_Horvath2     <- rank(BC_1fam$Horvath2_mAge, ties.method = "average")
  PBMC_1fam$Rank_Horvath2   <- rank(PBMC_1fam$Horvath2_mAge, ties.method = "average")
  PBMC_1fam$Rank_PhenoAge <- rank(PBMC_1fam$Age, ties.method = "average")
  
  # Merge datasets
  RankedData <- merge(Saliva_1fam[, c("IndividualID", "Rank_Horvath2")], 
                      BC_1fam[, c("IndividualID", "Rank_Horvath2")], by = "IndividualID", suffixes = c("_Saliva", "_BC"))
  RankedData <- merge(RankedData, 
                      PBMC_1fam[, c("IndividualID", "Rank_Horvath2", "Rank_PhenoAge")], by = "IndividualID")
  
  colnames(RankedData)[4] <- "Rank_Horvath2_PBMC"
  
  # Compute Spearman Correlation Matrix for this iteration
  RankedMatrix <- RankedData[, 2:5]
  cor_results[[i]] <- cor(RankedMatrix, method = "spearman")
}

# 3. Aggregate results
all_cor_arrays <- simplify2array(cor_results)

# Fisher's z transformation
z_matrix <- z_fisher(all_cor_arrays)

# Calculate Mean Matrix
mean_cor_matrix <- apply(all_cor_arrays, 1:2, mean)
median_cor_matrix <- apply(all_cor_arrays, 1:2, median)
mean_z_matrix <- apply(z_matrix, 1:2, mean)
final_r <- tanh(mean_z_matrix)

# Calculate Range (Min and Max) Matrices
min_cor_matrix <- apply(all_cor_arrays, 1:2, min)
max_cor_matrix <- apply(all_cor_arrays, 1:2, max)

# 4. View Results
print(mean_cor_matrix)

# Plot the average results
corrplot(mean_cor_matrix, method = "circle", type = "upper",
         tl.col = "black", addCoef.col = "black", number.cex = 0.8,
         title = "Average Correlation over 100 Iterations", mar=c(0,0,1,0))

###Cortical Clock
# 1. Setup variables
n_iterations <- 100
cor_results <- list()

# 2. Run the loop
for (i in 1:n_iterations) {
  
  # One member per family - random
  family_member <- merged_info_mAge_clocks %>%
    group_by(FamilyID) %>%
    slice_sample(n = 1) %>%
    select(FamilyID, IndividualID) %>%  
    ungroup()
  
  # Filter the main dataset
  Methylation_family <- merged_info_mAge_clocks %>%
    semi_join(family_member, by = c("FamilyID", "IndividualID"))
  
  # Split by DNA Source
  Saliva_1fam <- subset(Methylation_family, DNA_Source == "Saliva")
  BC_1fam    <- subset(Methylation_family, DNA_Source == "Buffy_Coat")
  PBMC_1fam  <- subset(Methylation_family, DNA_Source == "PBMC")
  
  # Calculate Ranks (Ties average)
  Saliva_1fam$Rank_ShirebyG2020 <- rank(Saliva_1fam$ShirebyG2020_mAge, ties.method = "average")
  BC_1fam$Rank_ShirebyG2020     <- rank(BC_1fam$ShirebyG2020_mAge, ties.method = "average")
  PBMC_1fam$Rank_ShirebyG2020   <- rank(PBMC_1fam$ShirebyG2020_mAge, ties.method = "average")
  PBMC_1fam$Rank_PhenoAge <- rank(PBMC_1fam$Age, ties.method = "average")
  
  # Merge datasets
  RankedData <- merge(Saliva_1fam[, c("IndividualID", "Rank_ShirebyG2020")], 
                      BC_1fam[, c("IndividualID", "Rank_ShirebyG2020")], by = "IndividualID", suffixes = c("_Saliva", "_BC"))
  RankedData <- merge(RankedData, 
                      PBMC_1fam[, c("IndividualID", "Rank_ShirebyG2020", "Rank_PhenoAge")], by = "IndividualID")
  
  colnames(RankedData)[4] <- "Rank_ShirebyG2020_PBMC"
  
  # Compute Spearman Correlation Matrix for this iteration
  RankedMatrix <- RankedData[, 2:5]
  cor_results[[i]] <- cor(RankedMatrix, method = "spearman")
}

# 3. Aggregate results
all_cor_arrays <- simplify2array(cor_results)

# Fisher's z transformation
z_matrix <- z_fisher(all_cor_arrays)

# Calculate Mean Matrix
mean_cor_matrix <- apply(all_cor_arrays, 1:2, mean)
median_cor_matrix <- apply(all_cor_arrays, 1:2, median)
mean_z_matrix <- apply(z_matrix, 1:2, mean)
final_r <- tanh(mean_z_matrix)

# Calculate Range (Min and Max) Matrices
min_cor_matrix <- apply(all_cor_arrays, 1:2, min)
max_cor_matrix <- apply(all_cor_arrays, 1:2, max)

# 4. View Results
print(mean_cor_matrix)

# Plot the average results
corrplot(mean_cor_matrix, method = "circle", type = "upper",
         tl.col = "black", addCoef.col = "black", number.cex = 0.8,
         title = "Average Correlation over 100 Iterations", mar=c(0,0,1,0))

###DunedinPACE
# 1. Setup variables
n_iterations <- 100
cor_results <- list()

# 2. Run the loop
for (i in 1:n_iterations) {
  
  # One member per family - random
  family_member <- merged_info_mAge_clocks %>%
    group_by(FamilyID) %>%
    slice_sample(n = 1) %>%
    select(FamilyID, IndividualID) %>%  
    ungroup()
  
  # Filter the main dataset
  Methylation_family <- merged_info_mAge_clocks %>%
    semi_join(family_member, by = c("FamilyID", "IndividualID"))
  
  # Split by DNA Source
  Saliva_1fam <- subset(Methylation_family, DNA_Source == "Saliva")
  BC_1fam    <- subset(Methylation_family, DNA_Source == "Buffy_Coat")
  PBMC_1fam  <- subset(Methylation_family, DNA_Source == "PBMC")
  
  # Calculate Ranks (Ties average)
  Saliva_1fam$Rank_Dunedin_Pace <- rank(Saliva_1fam$Dunedin_Pace, ties.method = "average")
  BC_1fam$Rank_Dunedin_Pace     <- rank(BC_1fam$Dunedin_Pace, ties.method = "average")
  PBMC_1fam$Rank_Dunedin_Pace   <- rank(PBMC_1fam$Dunedin_Pace, ties.method = "average")
  PBMC_1fam$Rank_PhenoAge <- rank(PBMC_1fam$Age, ties.method = "average")
  
  # Merge datasets
  RankedData <- merge(Saliva_1fam[, c("IndividualID", "Rank_Dunedin_Pace")], 
                      BC_1fam[, c("IndividualID", "Rank_Dunedin_Pace")], by = "IndividualID", suffixes = c("_Saliva", "_BC"))
  RankedData <- merge(RankedData, 
                      PBMC_1fam[, c("IndividualID", "Rank_Dunedin_Pace", "Rank_PhenoAge")], by = "IndividualID")
  
  colnames(RankedData)[4] <- "Rank_Dunedin_Pace_PBMC"
  
  # Compute Spearman Correlation Matrix for this iteration
  RankedMatrix <- RankedData[, 2:5]
  cor_results[[i]] <- cor(RankedMatrix, method = "spearman")
}

# 3. Aggregate results
all_cor_arrays <- simplify2array(cor_results)

# Fisher's z transformation
z_matrix <- z_fisher(all_cor_arrays)

# Calculate Mean Matrix
mean_cor_matrix <- apply(all_cor_arrays, 1:2, mean)
median_cor_matrix <- apply(all_cor_arrays, 1:2, median)
mean_z_matrix <- apply(z_matrix, 1:2, mean)
final_r <- tanh(mean_z_matrix)

# Calculate Range (Min and Max) Matrices
min_cor_matrix <- apply(all_cor_arrays, 1:2, min)
max_cor_matrix <- apply(all_cor_arrays, 1:2, max)

# 4. View Results
print(mean_cor_matrix)

# Plot the average results
corrplot(mean_cor_matrix, method = "circle", type = "upper",
         tl.col = "black", addCoef.col = "black", number.cex = 0.8,
         title = "Average Correlation over 100 Iterations", mar=c(0,0,1,0))

###PCGrimAge
# 1. Setup variables
n_iterations <- 100
cor_results <- list()

# 2. Run the loop
for (i in 1:n_iterations) {
  
  # One member per family - random
  family_member <- merged_info_mAge_clocks %>%
    group_by(FamilyID) %>%
    slice_sample(n = 1) %>%
    select(FamilyID, IndividualID) %>%  
    ungroup()
  
  # Filter the main dataset
  Methylation_family <- merged_info_mAge_clocks %>%
    semi_join(family_member, by = c("FamilyID", "IndividualID"))
  
  # Split by DNA Source
  Saliva_1fam <- subset(Methylation_family, DNA_Source == "Saliva")
  BC_1fam    <- subset(Methylation_family, DNA_Source == "Buffy_Coat")
  PBMC_1fam  <- subset(Methylation_family, DNA_Source == "PBMC")
  
  # Calculate Ranks (Ties average)
  Saliva_1fam$Rank_PCGrimAge <- rank(Saliva_1fam$PCGrimAge_mAge, ties.method = "average")
  BC_1fam$Rank_PCGrimAge     <- rank(BC_1fam$PCGrimAge_mAge, ties.method = "average")
  PBMC_1fam$Rank_PCGrimAge   <- rank(PBMC_1fam$PCGrimAge_mAge, ties.method = "average")
  PBMC_1fam$Rank_PhenoAge <- rank(PBMC_1fam$Age, ties.method = "average")
  
  # Merge datasets
  RankedData <- merge(Saliva_1fam[, c("IndividualID", "Rank_PCGrimAge")], 
                      BC_1fam[, c("IndividualID", "Rank_PCGrimAge")], by = "IndividualID", suffixes = c("_Saliva", "_BC"))
  RankedData <- merge(RankedData, 
                      PBMC_1fam[, c("IndividualID", "Rank_PCGrimAge", "Rank_PhenoAge")], by = "IndividualID")
  
  colnames(RankedData)[4] <- "Rank_PCGrimAge_PBMC"
  
  # Compute Spearman Correlation Matrix for this iteration
  RankedMatrix <- RankedData[, 2:5]
  cor_results[[i]] <- cor(RankedMatrix, method = "spearman")
}

# 3. Aggregate results
all_cor_arrays <- simplify2array(cor_results)

# Fisher's z transformation
z_matrix <- z_fisher(all_cor_arrays)

# Calculate Mean Matrix
mean_cor_matrix <- apply(all_cor_arrays, 1:2, mean)
median_cor_matrix <- apply(all_cor_arrays, 1:2, median)
mean_z_matrix <- apply(z_matrix, 1:2, mean)
final_r <- tanh(mean_z_matrix)

# Calculate Range (Min and Max) Matrices
min_cor_matrix <- apply(all_cor_arrays, 1:2, min)
max_cor_matrix <- apply(all_cor_arrays, 1:2, max)

# 4. View Results
print(mean_cor_matrix)

# Plot the average results
corrplot(mean_cor_matrix, method = "circle", type = "upper",
         tl.col = "black", addCoef.col = "black", number.cex = 0.8,
         title = "Average Correlation over 100 Iterations", mar=c(0,0,1,0))

###PhenoAge
# 1. Setup variables
n_iterations <- 100
cor_results <- list()

# 2. Run the loop
for (i in 1:n_iterations) {
  
  # One member per family - random
  family_member <- merged_info_mAge_clocks %>%
    group_by(FamilyID) %>%
    slice_sample(n = 1) %>%
    select(FamilyID, IndividualID) %>%  
    ungroup()
  
  # Filter the main dataset
  Methylation_family <- merged_info_mAge_clocks %>%
    semi_join(family_member, by = c("FamilyID", "IndividualID"))
  
  # Split by DNA Source
  Saliva_1fam <- subset(Methylation_family, DNA_Source == "Saliva")
  BC_1fam    <- subset(Methylation_family, DNA_Source == "Buffy_Coat")
  PBMC_1fam  <- subset(Methylation_family, DNA_Source == "PBMC")
  
  # Calculate Ranks (Ties average)
  Saliva_1fam$Rank_PhenoAgem <- rank(Saliva_1fam$PhenoAge_mAge, ties.method = "average")
  BC_1fam$Rank_PhenoAgem     <- rank(BC_1fam$PhenoAge_mAge, ties.method = "average")
  PBMC_1fam$Rank_PhenoAgem   <- rank(PBMC_1fam$PhenoAge_mAge, ties.method = "average")
  PBMC_1fam$Rank_PhenoAge <- rank(PBMC_1fam$Age, ties.method = "average")
  
  # Merge datasets
  RankedData <- merge(Saliva_1fam[, c("IndividualID", "Rank_PhenoAgem")], 
                      BC_1fam[, c("IndividualID", "Rank_PhenoAgem")], by = "IndividualID", suffixes = c("_Saliva", "_BC"))
  RankedData <- merge(RankedData, 
                      PBMC_1fam[, c("IndividualID", "Rank_PhenoAgem", "Rank_PhenoAge")], by = "IndividualID")
  
  colnames(RankedData)[4] <- "Rank_PhenoAgem_PBMC"
  
  # Compute Spearman Correlation Matrix for this iteration
  RankedMatrix <- RankedData[, 2:5]
  cor_results[[i]] <- cor(RankedMatrix, method = "spearman")
}

# 3. Aggregate results
all_cor_arrays <- simplify2array(cor_results)

# Fisher's z transformation
z_matrix <- z_fisher(all_cor_arrays)

# Calculate Mean Matrix
mean_cor_matrix <- apply(all_cor_arrays, 1:2, mean)
median_cor_matrix <- apply(all_cor_arrays, 1:2, median)
mean_z_matrix <- apply(z_matrix, 1:2, mean)
final_r <- tanh(mean_z_matrix)

# Calculate Range (Min and Max) Matrices
min_cor_matrix <- apply(all_cor_arrays, 1:2, min)
max_cor_matrix <- apply(all_cor_arrays, 1:2, max)

# 4. View Results
print(mean_cor_matrix)

# Plot the average results
corrplot(mean_cor_matrix, method = "circle", type = "upper",
         tl.col = "black", addCoef.col = "black", number.cex = 0.8,
         title = "Average Correlation over 100 Iterations", mar=c(0,0,1,0))

###ZhangQ
# 1. Setup variables
n_iterations <- 100
cor_results <- list()

# 2. Run the loop
for (i in 1:n_iterations) {
  
  # One member per family - random
  family_member <- merged_info_mAge_clocks %>%
    group_by(FamilyID) %>%
    slice_sample(n = 1) %>%
    select(FamilyID, IndividualID) %>%  
    ungroup()
  
  # Filter the main dataset
  Methylation_family <- merged_info_mAge_clocks %>%
    semi_join(family_member, by = c("FamilyID", "IndividualID"))
  
  # Split by DNA Source
  Saliva_1fam <- subset(Methylation_family, DNA_Source == "Saliva")
  BC_1fam    <- subset(Methylation_family, DNA_Source == "Buffy_Coat")
  PBMC_1fam  <- subset(Methylation_family, DNA_Source == "PBMC")
  
  # Calculate Ranks (Ties average)
  Saliva_1fam$Rank_ZhangAge <- rank(Saliva_1fam$ZhangQ_mAge, ties.method = "average")
  BC_1fam$Rank_ZhangAge     <- rank(BC_1fam$ZhangQ_mAge, ties.method = "average")
  PBMC_1fam$Rank_ZhangAge   <- rank(PBMC_1fam$ZhangQ_mAge, ties.method = "average")
  PBMC_1fam$Rank_PhenoAge <- rank(PBMC_1fam$Age, ties.method = "average")
  
  # Merge datasets
  RankedData <- merge(Saliva_1fam[, c("IndividualID", "Rank_ZhangAge")], 
                      BC_1fam[, c("IndividualID", "Rank_ZhangAge")], by = "IndividualID", suffixes = c("_Saliva", "_BC"))
  RankedData <- merge(RankedData, 
                      PBMC_1fam[, c("IndividualID", "Rank_ZhangAge", "Rank_PhenoAge")], by = "IndividualID")
  
  colnames(RankedData)[4] <- "Rank_ZhangAge_PBMC"
  
  # Compute Spearman Correlation Matrix for this iteration
  RankedMatrix <- RankedData[, 2:5]
  cor_results[[i]] <- cor(RankedMatrix, method = "spearman")
}

# 3. Aggregate results
all_cor_arrays <- simplify2array(cor_results)

# Fisher's z transformation
z_matrix <- z_fisher(all_cor_arrays)

# Calculate Mean Matrix
mean_cor_matrix <- apply(all_cor_arrays, 1:2, mean)
median_cor_matrix <- apply(all_cor_arrays, 1:2, median)
mean_z_matrix <- apply(z_matrix, 1:2, mean)
final_r <- tanh(mean_z_matrix)

# Calculate Range (Min and Max) Matrices
min_cor_matrix <- apply(all_cor_arrays, 1:2, min)
max_cor_matrix <- apply(all_cor_arrays, 1:2, max)

# 4. View Results
print(mean_cor_matrix)

# Plot the average results
corrplot(mean_cor_matrix, method = "circle", type = "upper",
         tl.col = "black", addCoef.col = "black", number.cex = 0.8,
         title = "Average Correlation over 100 Iterations", mar=c(0,0,1,0))

###DNAmTL
# 1. Setup variables
n_iterations <- 100
cor_results <- list()

# 2. Run the loop
for (i in 1:n_iterations) {
  
  # One member per family - random
  family_member <- merged_info_mAge_clocks %>%
    group_by(FamilyID) %>%
    slice_sample(n = 1) %>%
    select(FamilyID, IndividualID) %>%  
    ungroup()
  
  # Filter the main dataset
  Methylation_family <- merged_info_mAge_clocks %>%
    semi_join(family_member, by = c("FamilyID", "IndividualID"))
  
  # Split by DNA Source
  Saliva_1fam <- subset(Methylation_family, DNA_Source == "Saliva")
  BC_1fam    <- subset(Methylation_family, DNA_Source == "Buffy_Coat")
  PBMC_1fam  <- subset(Methylation_family, DNA_Source == "PBMC")
  
  # Calculate Ranks (Ties average)
  Saliva_1fam$Rank_LuAAge <- rank(Saliva_1fam$LuA_mAge, ties.method = "average")
  BC_1fam$Rank_LuAAge     <- rank(BC_1fam$LuA_mAge, ties.method = "average")
  PBMC_1fam$Rank_LuAAge   <- rank(PBMC_1fam$LuA_mAge, ties.method = "average")
  PBMC_1fam$Rank_PhenoAge <- rank(PBMC_1fam$Age, ties.method = "average")
  
  # Merge datasets
  RankedData <- merge(Saliva_1fam[, c("IndividualID", "Rank_LuAAge")], 
                      BC_1fam[, c("IndividualID", "Rank_LuAAge")], by = "IndividualID", suffixes = c("_Saliva", "_BC"))
  RankedData <- merge(RankedData, 
                      PBMC_1fam[, c("IndividualID", "Rank_LuAAge", "Rank_PhenoAge")], by = "IndividualID")
  
  colnames(RankedData)[4] <- "Rank_Rank_LuAAge_PBMC"
  
  # Compute Spearman Correlation Matrix for this iteration
  RankedMatrix <- RankedData[, 2:5]
  cor_results[[i]] <- cor(RankedMatrix, method = "spearman")
}

# 3. Aggregate results
all_cor_arrays <- simplify2array(cor_results)

# Fisher's z transformation
z_matrix <- z_fisher(all_cor_arrays)

# Calculate Mean Matrix
mean_cor_matrix <- apply(all_cor_arrays, 1:2, mean)
median_cor_matrix <- apply(all_cor_arrays, 1:2, median)
mean_z_matrix <- apply(z_matrix, 1:2, mean)
final_r <- tanh(mean_z_matrix)

# Calculate Range (Min and Max) Matrices
min_cor_matrix <- apply(all_cor_arrays, 1:2, min)
max_cor_matrix <- apply(all_cor_arrays, 1:2, max)

# 4. View Results
print(mean_cor_matrix)

# Plot the average results
corrplot(mean_cor_matrix, method = "circle", type = "upper",
         tl.col = "black", addCoef.col = "black", number.cex = 0.8,
         title = "Average Correlation over 100 Iterations", mar=c(0,0,1,0))


###epiTOC
# 1. Setup variables
n_iterations <- 100
cor_results <- list()

# 2. Run the loop
for (i in 1:n_iterations) {
  
  # One member per family - random
  family_member <- merged_info_mAge_clocks %>%
    group_by(FamilyID) %>%
    slice_sample(n = 1) %>%
    select(FamilyID, IndividualID) %>%  
    ungroup()
  
  # Filter the main dataset
  Methylation_family <- merged_info_mAge_clocks %>%
    semi_join(family_member, by = c("FamilyID", "IndividualID"))
  
  # Split by DNA Source
  Saliva_1fam <- subset(Methylation_family, DNA_Source == "Saliva")
  BC_1fam    <- subset(Methylation_family, DNA_Source == "Buffy_Coat")
  PBMC_1fam  <- subset(Methylation_family, DNA_Source == "PBMC")
  
  # Calculate Ranks (Ties average)
  Saliva_1fam$Rank_epiTOC <- rank(Saliva_1fam$epiTOC_mitoticdivisions, ties.method = "average")
  BC_1fam$Rank_epiTOC     <- rank(BC_1fam$epiTOC_mitoticdivisions, ties.method = "average")
  PBMC_1fam$Rank_epiTOC   <- rank(PBMC_1fam$epiTOC_mitoticdivisions, ties.method = "average")
  PBMC_1fam$Rank_PhenoAge <- rank(PBMC_1fam$Age, ties.method = "average")
  
  # Merge datasets
  RankedData <- merge(Saliva_1fam[, c("IndividualID", "Rank_epiTOC")], 
                      BC_1fam[, c("IndividualID", "Rank_epiTOC")], by = "IndividualID", suffixes = c("_Saliva", "_BC"))
  RankedData <- merge(RankedData, 
                      PBMC_1fam[, c("IndividualID", "Rank_epiTOC", "Rank_PhenoAge")], by = "IndividualID")
  
  colnames(RankedData)[4] <- "Rank_Rank_epiTOC_PBMC"
  
  # Compute Spearman Correlation Matrix for this iteration
  RankedMatrix <- RankedData[, 2:5]
  cor_results[[i]] <- cor(RankedMatrix, method = "spearman")
}

# 3. Aggregate results
all_cor_arrays <- simplify2array(cor_results)

# Fisher's z transformation
z_matrix <- z_fisher(all_cor_arrays)

# Calculate Mean Matrix
mean_cor_matrix <- apply(all_cor_arrays, 1:2, mean)
median_cor_matrix <- apply(all_cor_arrays, 1:2, median)
mean_z_matrix <- apply(z_matrix, 1:2, mean)
final_r <- tanh(mean_z_matrix)

# Calculate Range (Min and Max) Matrices
min_cor_matrix <- apply(all_cor_arrays, 1:2, min)
max_cor_matrix <- apply(all_cor_arrays, 1:2, max)

# 4. View Results
print(mean_cor_matrix)

# Plot the average results
corrplot(mean_cor_matrix, method = "circle", type = "upper",
         tl.col = "black", addCoef.col = "black", number.cex = 0.8,
         title = "Average Correlation over 100 Iterations", mar=c(0,0,1,0))


###epiTOC2
# 1. Setup variables
n_iterations <- 100
cor_results <- list()

# 2. Run the loop
for (i in 1:n_iterations) {
  
  # One member per family - random
  family_member <- merged_info_mAge_clocks %>%
    group_by(FamilyID) %>%
    slice_sample(n = 1) %>%
    select(FamilyID, IndividualID) %>%  
    ungroup()
  
  # Filter the main dataset
  Methylation_family <- merged_info_mAge_clocks %>%
    semi_join(family_member, by = c("FamilyID", "IndividualID"))
  
  # Split by DNA Source
  Saliva_1fam <- subset(Methylation_family, DNA_Source == "Saliva")
  BC_1fam    <- subset(Methylation_family, DNA_Source == "Buffy_Coat")
  PBMC_1fam  <- subset(Methylation_family, DNA_Source == "PBMC")
  
  # Calculate Ranks (Ties average)
  Saliva_1fam$Rank_epiTOC2 <- rank(Saliva_1fam$epiTOC2_mitoticdivisions, ties.method = "average")
  BC_1fam$Rank_epiTOC2     <- rank(BC_1fam$epiTOC2_mitoticdivisions, ties.method = "average")
  PBMC_1fam$Rank_epiTOC2   <- rank(PBMC_1fam$epiTOC2_mitoticdivisions, ties.method = "average")
  PBMC_1fam$Rank_PhenoAge <- rank(PBMC_1fam$Age, ties.method = "average")
  
  # Merge datasets
  RankedData <- merge(Saliva_1fam[, c("IndividualID", "Rank_epiTOC2")], 
                      BC_1fam[, c("IndividualID", "Rank_epiTOC2")], by = "IndividualID", suffixes = c("_Saliva", "_BC"))
  RankedData <- merge(RankedData, 
                      PBMC_1fam[, c("IndividualID", "Rank_epiTOC2", "Rank_PhenoAge")], by = "IndividualID")
  
  colnames(RankedData)[4] <- "Rank_epiTOC2_PBMC"
  
  # Compute Spearman Correlation Matrix for this iteration
  RankedMatrix <- RankedData[, 2:5]
  cor_results[[i]] <- cor(RankedMatrix, method = "spearman")
}

# 3. Aggregate results
all_cor_arrays <- simplify2array(cor_results)

# Fisher's z transformation
z_matrix <- z_fisher(all_cor_arrays)

# Calculate Mean Matrix
mean_cor_matrix <- apply(all_cor_arrays, 1:2, mean)
median_cor_matrix <- apply(all_cor_arrays, 1:2, median)
mean_z_matrix <- apply(z_matrix, 1:2, mean)
final_r <- tanh(mean_z_matrix)

# Calculate Range (Min and Max) Matrices
min_cor_matrix <- apply(all_cor_arrays, 1:2, min)
max_cor_matrix <- apply(all_cor_arrays, 1:2, max)

# 4. View Results
print(mean_cor_matrix)

# Plot the average results
corrplot(mean_cor_matrix, method = "circle", type = "upper",
         tl.col = "black", addCoef.col = "black", number.cex = 0.8,
         title = "Average Correlation over 100 Iterations", mar=c(0,0,1,0))

###PanMam2
# 1. Setup variables
n_iterations <- 100
cor_results <- list()

# 2. Run the loop
for (i in 1:n_iterations) {
  
  # One member per family - random
  family_member <- merged_info_mAge_clocks %>%
    group_by(FamilyID) %>%
    slice_sample(n = 1) %>%
    select(FamilyID, IndividualID) %>%  
    ungroup()
  
  # Filter the main dataset
  Methylation_family <- merged_info_mAge_clocks %>%
    semi_join(family_member, by = c("FamilyID", "IndividualID"))
  
  # Split by DNA Source
  Saliva_1fam <- subset(Methylation_family, DNA_Source == "Saliva")
  BC_1fam    <- subset(Methylation_family, DNA_Source == "Buffy_Coat")
  PBMC_1fam  <- subset(Methylation_family, DNA_Source == "PBMC")
  
  # Calculate Ranks (Ties average)
  Saliva_1fam$Rank_PanM2 <- rank(Saliva_1fam$PanM2_mAge, ties.method = "average")
  BC_1fam$Rank_PanM2     <- rank(BC_1fam$PanM2_mAge, ties.method = "average")
  PBMC_1fam$Rank_PanM2   <- rank(PBMC_1fam$PanM2_mAge, ties.method = "average")
  PBMC_1fam$Rank_PhenoAge <- rank(PBMC_1fam$Age, ties.method = "average")
  
  # Merge datasets
  RankedData <- merge(Saliva_1fam[, c("IndividualID", "Rank_PanM2")], 
                      BC_1fam[, c("IndividualID", "Rank_PanM2")], by = "IndividualID", suffixes = c("_Saliva", "_BC"))
  RankedData <- merge(RankedData, 
                      PBMC_1fam[, c("IndividualID", "Rank_PanM2", "Rank_PhenoAge")], by = "IndividualID")
  
  colnames(RankedData)[4] <- "Rank_PanM2_PBMC"
  
  # Compute Spearman Correlation Matrix for this iteration
  RankedMatrix <- RankedData[, 2:5]
  cor_results[[i]] <- cor(RankedMatrix, method = "spearman")
}

# 3. Aggregate results
all_cor_arrays <- simplify2array(cor_results)

# Fisher's z transformation
z_matrix <- z_fisher(all_cor_arrays)

# Calculate Mean Matrix
mean_cor_matrix <- apply(all_cor_arrays, 1:2, mean)
median_cor_matrix <- apply(all_cor_arrays, 1:2, median)
mean_z_matrix <- apply(z_matrix, 1:2, mean)
final_r <- tanh(mean_z_matrix)

# Calculate Range (Min and Max) Matrices
min_cor_matrix <- apply(all_cor_arrays, 1:2, min)
max_cor_matrix <- apply(all_cor_arrays, 1:2, max)

# 4. View Results
print(mean_cor_matrix)

# Plot the average results
corrplot(mean_cor_matrix, method = "circle", type = "upper",
         tl.col = "black", addCoef.col = "black", number.cex = 0.8,
         title = "Average Correlation over 100 Iterations", mar=c(0,0,1,0))

###PanMam3
# 1. Setup variables
n_iterations <- 100
cor_results <- list()

# 2. Run the loop
for (i in 1:n_iterations) {
  
  # One member per family - random
  family_member <- merged_info_mAge_clocks %>%
    group_by(FamilyID) %>%
    slice_sample(n = 1) %>%
    select(FamilyID, IndividualID) %>%  
    ungroup()
  
  # Filter the main dataset
  Methylation_family <- merged_info_mAge_clocks %>%
    semi_join(family_member, by = c("FamilyID", "IndividualID"))
  
  # Split by DNA Source
  Saliva_1fam <- subset(Methylation_family, DNA_Source == "Saliva")
  BC_1fam    <- subset(Methylation_family, DNA_Source == "Buffy_Coat")
  PBMC_1fam  <- subset(Methylation_family, DNA_Source == "PBMC")
  
  # Calculate Ranks (Ties average)
  Saliva_1fam$Rank_PanM3 <- rank(Saliva_1fam$PanM3_mAge, ties.method = "average")
  BC_1fam$Rank_PanM3     <- rank(BC_1fam$PanM3_mAge, ties.method = "average")
  PBMC_1fam$Rank_PanM3   <- rank(PBMC_1fam$PanM3_mAge, ties.method = "average")
  PBMC_1fam$Rank_PhenoAge <- rank(PBMC_1fam$Age, ties.method = "average")
  
  # Merge datasets
  RankedData <- merge(Saliva_1fam[, c("IndividualID", "Rank_PanM3")], 
                      BC_1fam[, c("IndividualID", "Rank_PanM3")], by = "IndividualID", suffixes = c("_Saliva", "_BC"))
  RankedData <- merge(RankedData, 
                      PBMC_1fam[, c("IndividualID", "Rank_PanM3", "Rank_PhenoAge")], by = "IndividualID")
  
  colnames(RankedData)[4] <- "Rank_PanM3_PBMC"
  
  # Compute Spearman Correlation Matrix for this iteration
  RankedMatrix <- RankedData[, 2:5]
  cor_results[[i]] <- cor(RankedMatrix, method = "spearman")
}

# 3. Aggregate results
all_cor_arrays <- simplify2array(cor_results)

# Fisher's z transformation
z_matrix <- z_fisher(all_cor_arrays)

# Calculate Mean Matrix
mean_cor_matrix <- apply(all_cor_arrays, 1:2, mean)
median_cor_matrix <- apply(all_cor_arrays, 1:2, median)
mean_z_matrix <- apply(z_matrix, 1:2, mean)
final_r <- tanh(mean_z_matrix)

# Calculate Range (Min and Max) Matrices
min_cor_matrix <- apply(all_cor_arrays, 1:2, min)
max_cor_matrix <- apply(all_cor_arrays, 1:2, max)

# 4. View Results
print(mean_cor_matrix)

# Plot the average results
corrplot(mean_cor_matrix, method = "circle", type = "upper",
         tl.col = "black", addCoef.col = "black", number.cex = 0.8,
         title = "Average Correlation over 100 Iterations", mar=c(0,0,1,0))


###PedBE
# 1. Setup variables
n_iterations <- 100
cor_results <- list()

# 2. Run the loop
for (i in 1:n_iterations) {
  
  # One member per family - random
  family_member <- merged_info_mAge_clocks %>%
    group_by(FamilyID) %>%
    slice_sample(n = 1) %>%
    select(FamilyID, IndividualID) %>%  
    ungroup()
  
  # Filter the main dataset
  Methylation_family <- merged_info_mAge_clocks %>%
    semi_join(family_member, by = c("FamilyID", "IndividualID"))
  
  # Split by DNA Source
  Saliva_1fam <- subset(Methylation_family, DNA_Source == "Saliva")
  BC_1fam    <- subset(Methylation_family, DNA_Source == "Buffy_Coat")
  PBMC_1fam  <- subset(Methylation_family, DNA_Source == "PBMC")
  
  # Calculate Ranks (Ties average)
  Saliva_1fam$Rank_PedBE <- rank(Saliva_1fam$PedBE_mAge, ties.method = "average")
  BC_1fam$Rank_PedBE     <- rank(BC_1fam$PedBE_mAge, ties.method = "average")
  PBMC_1fam$Rank_PedBE   <- rank(PBMC_1fam$PedBE_mAge, ties.method = "average")
  PBMC_1fam$Rank_PhenoAge <- rank(PBMC_1fam$Age, ties.method = "average")
  
  # Merge datasets
  RankedData <- merge(Saliva_1fam[, c("IndividualID", "Rank_PedBE")], 
                      BC_1fam[, c("IndividualID", "Rank_PedBE")], by = "IndividualID", suffixes = c("_Saliva", "_BC"))
  RankedData <- merge(RankedData, 
                      PBMC_1fam[, c("IndividualID", "Rank_PedBE", "Rank_PhenoAge")], by = "IndividualID")
  
  colnames(RankedData)[4] <- "Rank_PedBE_PBMC"
  
  # Compute Spearman Correlation Matrix for this iteration
  RankedMatrix <- RankedData[, 2:5]
  cor_results[[i]] <- cor(RankedMatrix, method = "spearman")
}

# 3. Aggregate results
all_cor_arrays <- simplify2array(cor_results)

# Fisher's z transformation
z_matrix <- z_fisher(all_cor_arrays)

# Calculate Mean Matrix
mean_cor_matrix <- apply(all_cor_arrays, 1:2, mean)
median_cor_matrix <- apply(all_cor_arrays, 1:2, median)
mean_z_matrix <- apply(z_matrix, 1:2, mean)
final_r <- tanh(mean_z_matrix)

# Calculate Range (Min and Max) Matrices
min_cor_matrix <- apply(all_cor_arrays, 1:2, min)
max_cor_matrix <- apply(all_cor_arrays, 1:2, max)

# 4. View Results
print(mean_cor_matrix)

# Plot the average results
corrplot(mean_cor_matrix, method = "circle", type = "upper",
         tl.col = "black", addCoef.col = "black", number.cex = 0.8,
         title = "Average Correlation over 100 Iterations", mar=c(0,0,1,0))


###ZhangY
# 1. Setup variables
n_iterations <- 100
cor_results <- list()

# 2. Run the loop
for (i in 1:n_iterations) {
  
  # One member per family - random
  family_member <- merged_info_mAge_clocks %>%
    group_by(FamilyID) %>%
    slice_sample(n = 1) %>%
    select(FamilyID, IndividualID) %>%  
    ungroup()
  
  # Filter the main dataset
  Methylation_family <- merged_info_mAge_clocks %>%
    semi_join(family_member, by = c("FamilyID", "IndividualID"))
  
  # Split by DNA Source
  Saliva_1fam <- subset(Methylation_family, DNA_Source == "Saliva")
  BC_1fam    <- subset(Methylation_family, DNA_Source == "Buffy_Coat")
  PBMC_1fam  <- subset(Methylation_family, DNA_Source == "PBMC")
  
  # Calculate Ranks (Ties average)
  Saliva_1fam$Rank_ZhangY <- rank(Saliva_1fam$ZhangY_mAge, ties.method = "average")
  BC_1fam$Rank_ZhangY     <- rank(BC_1fam$ZhangY_mAge, ties.method = "average")
  PBMC_1fam$Rank_ZhangY   <- rank(PBMC_1fam$ZhangY_mAge, ties.method = "average")
  PBMC_1fam$Rank_PhenoAge <- rank(PBMC_1fam$Age, ties.method = "average")
  
  # Merge datasets
  RankedData <- merge(Saliva_1fam[, c("IndividualID", "Rank_ZhangY")], 
                      BC_1fam[, c("IndividualID", "Rank_ZhangY")], by = "IndividualID", suffixes = c("_Saliva", "_BC"))
  RankedData <- merge(RankedData, 
                      PBMC_1fam[, c("IndividualID", "Rank_ZhangY", "Rank_PhenoAge")], by = "IndividualID")
  
  colnames(RankedData)[4] <- "Rank_ZhangY_PBMC"
  
  # Compute Spearman Correlation Matrix for this iteration
  RankedMatrix <- RankedData[, 2:5]
  cor_results[[i]] <- cor(RankedMatrix, method = "spearman")
}

# 3. Aggregate results
all_cor_arrays <- simplify2array(cor_results)

# Fisher's z transformation
z_matrix <- z_fisher(all_cor_arrays)

# Calculate Mean Matrix
mean_cor_matrix <- apply(all_cor_arrays, 1:2, mean)
median_cor_matrix <- apply(all_cor_arrays, 1:2, median)
mean_z_matrix <- apply(z_matrix, 1:2, mean)
final_r <- tanh(mean_z_matrix)

# Calculate Range (Min and Max) Matrices
min_cor_matrix <- apply(all_cor_arrays, 1:2, min)
max_cor_matrix <- apply(all_cor_arrays, 1:2, max)

# 4. View Results
print(mean_cor_matrix)

# Plot the average results
corrplot(mean_cor_matrix, method = "circle", type = "upper",
         tl.col = "black", addCoef.col = "black", number.cex = 0.8,
         title = "Average Correlation over 100 Iterations", mar=c(0,0,1,0))


#### Violin Plots #####
# one family member per sample type
family_member <- merged_info_mAge_clocks %>%
  group_by(FamilyID) %>%
  slice_sample(n = 1) %>%
  select(FamilyID, IndividualID) %>%  
  ungroup()

Methylation_family <- merged_info_mAge_clocks %>%
  semi_join(family_member, by = c("FamilyID", "IndividualID"))


ggplot(Methylation_family, aes(x = DNA_Source, y = Age, fill = DNA_Source)) +
  geom_violin(trim = FALSE, alpha = 0.6) +
  geom_boxplot(width = 0.12, outlier.shape = NA, alpha = 0.8) +
  scale_x_discrete(labels = c(
    "Saliva" = "Saliva",
    "PBMC"   = "PBMC",
    "Buffy_Coat"     = "BC"
  )) +
  scale_fill_manual(values = c(
    "Saliva" = "#009E73",
    "PBMC"   = "#E69F00",
    "Buffy_Coat"     = "#0072B2"
  )) +
  theme_classic() +
  guides(fill = "none") +
  ylab("Chronological Age") +
  labs(x = NULL) +
  coord_cartesian(ylim = c(0, 75)) +
  theme(
    axis.text.x  = element_text(size = 14),
    axis.text.y  = element_text(size = 14),
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16)
  )

ggplot(Methylation_family, aes(x = DNA_Source, y = ShirebyG2020_mAge, fill = DNA_Source)) +
  geom_violin(trim = FALSE, alpha = 0.6) +
  geom_boxplot(width = 0.12, outlier.shape = NA, alpha = 0.8) +
  scale_x_discrete(labels = c(
    "Saliva" = "Saliva",
    "PBMC"   = "PBMC",
    "Buffy_Coat"     = "BC"
  )) +
  scale_fill_manual(values = c(
    "Saliva" = "#009E73",
    "PBMC"   = "#E69F00",
    "Buffy_Coat"     = "#0072B2"
  )) +
  theme_classic() +
  guides(fill = "none") +
  ylab("Cortical Clock Methylation Age") +
  labs(x = NULL) +
  coord_cartesian(ylim = c(0, 75)) +
  theme(
    axis.text.x  = element_text(size = 14),
    axis.text.y  = element_text(size = 14),
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16)
  )

ggplot(Methylation_family, aes(x = DNA_Source, y = Dunedin_Pace, fill = DNA_Source)) +
  geom_violin(trim = FALSE, alpha = 0.6) +
  geom_boxplot(width = 0.12, outlier.shape = NA, alpha = 0.8) +
  scale_x_discrete(labels = c(
    "Saliva" = "Saliva",
    "PBMC"   = "PBMC",
    "Buffy_Coat"     = "BC"
  )) +
  scale_fill_manual(values = c(
    "Saliva" = "#009E73",
    "PBMC"   = "#E69F00",
    "Buffy_Coat"     = "#0072B2"
  )) +
  theme_classic() +
  guides(fill = "none") +
  ylab("DunedinPACE") +
  labs(x = NULL) +
  theme(
    axis.text.x  = element_text(size = 14),
    axis.text.y  = element_text(size = 14),
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16)
  )

ggplot(Methylation_family, aes(x = DNA_Source, y = Hannum_mAge, fill = DNA_Source)) +
  geom_violin(trim = FALSE, alpha = 0.6) +
  geom_boxplot(width = 0.12, outlier.shape = NA, alpha = 0.8) +
  scale_x_discrete(labels = c(
    "Saliva" = "Saliva",
    "PBMC"   = "PBMC",
    "Buffy_Coat"     = "BC"
  )) +
  scale_fill_manual(values = c(
    "Saliva" = "#009E73",
    "PBMC"   = "#E69F00",
    "Buffy_Coat"     = "#0072B2"
  )) +
  theme_classic() +
  guides(fill = "none") +
  ylab("Hannum Methylation Age") +
  labs(x = NULL) +
  coord_cartesian(ylim = c(0, 75)) +
  theme(
    axis.text.x  = element_text(size = 14),
    axis.text.y  = element_text(size = 14),
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16)
  )

ggplot(Methylation_family, aes(x = DNA_Source, y = Horvath_mAge, fill = DNA_Source)) +
  geom_violin(trim = FALSE, alpha = 0.6) +
  geom_boxplot(width = 0.12, outlier.shape = NA, alpha = 0.8) +
  scale_x_discrete(labels = c(
    "Saliva" = "Saliva",
    "PBMC"   = "PBMC",
    "Buffy_Coat"     = "BC"
  )) +
  scale_fill_manual(values = c(
    "Saliva" = "#009E73",
    "PBMC"   = "#E69F00",
    "Buffy_Coat"     = "#0072B2"
  )) +
  theme_classic() +
  guides(fill = "none") +
  ylab("Horvath Methylation Age") +
  labs(x = NULL) +
  coord_cartesian(ylim = c(0, 75)) +
  theme(
    axis.text.x  = element_text(size = 14),
    axis.text.y  = element_text(size = 14),
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16)
  )

ggplot(Methylation_family, aes(x = DNA_Source, y = Horvath2_mAge, fill = DNA_Source)) +
  geom_violin(trim = FALSE, alpha = 0.6) +
  geom_boxplot(width = 0.12, outlier.shape = NA, alpha = 0.8) +
  scale_x_discrete(labels = c(
    "Saliva" = "Saliva",
    "PBMC"   = "PBMC",
    "Buffy_Coat"     = "BC"
  )) +
  scale_fill_manual(values = c(
    "Saliva" = "#009E73",
    "PBMC"   = "#E69F00",
    "Buffy_Coat"     = "#0072B2"
  )) +
  theme_classic() +
  guides(fill = "none") +
  ylab("Horvath2 Methylation Age") +
  labs(x = NULL) +
  coord_cartesian(ylim = c(0, 75)) +
  theme(
    axis.text.x  = element_text(size = 14),
    axis.text.y  = element_text(size = 14),
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16)
  )

ggplot(Methylation_family, aes(x = DNA_Source, y = PCGrimAge_mAge, fill = DNA_Source)) +
  geom_violin(trim = FALSE, alpha = 0.6) +
  geom_boxplot(width = 0.12, outlier.shape = NA, alpha = 0.8) +
  scale_x_discrete(labels = c(
    "Saliva" = "Saliva",
    "PBMC"   = "PBMC",
    "Buffy_Coat"     = "BC"
  )) +
  scale_fill_manual(values = c(
    "Saliva" = "#009E73",
    "PBMC"   = "#E69F00",
    "Buffy_Coat"     = "#0072B2"
  )) +
  theme_classic() +
  guides(fill = "none") +
  ylab("PCGrimAge") +
  labs(x = NULL) +
  coord_cartesian(ylim = c(0, 75)) +
  theme(
    axis.text.x  = element_text(size = 14),
    axis.text.y  = element_text(size = 14),
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16)
  )

ggplot(Methylation_family, aes(x = DNA_Source, y = PhenoAge_mAge, fill = DNA_Source)) +
  geom_violin(trim = FALSE, alpha = 0.6) +
  geom_boxplot(width = 0.12, outlier.shape = NA, alpha = 0.8) +
  scale_x_discrete(labels = c(
    "Saliva" = "Saliva",
    "PBMC"   = "PBMC",
    "Buffy_Coat"     = "BC"
  )) +
  scale_fill_manual(values = c(
    "Saliva" = "#009E73",
    "PBMC"   = "#E69F00",
    "Buffy_Coat"     = "#0072B2"
  )) +
  theme_classic() +
  guides(fill = "none") +
  ylab("PhenoAge") +
  labs(x = NULL) +
  coord_cartesian(ylim = c(0, 75)) +
  theme(
    axis.text.x  = element_text(size = 14),
    axis.text.y  = element_text(size = 14),
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16)
  )

ggplot(Methylation_family, aes(x = DNA_Source, y = ZhangQ_mAge, fill = DNA_Source)) +
  geom_violin(trim = FALSE, alpha = 0.6) +
  geom_boxplot(width = 0.12, outlier.shape = NA, alpha = 0.8) +
  scale_x_discrete(labels = c(
    "Saliva" = "Saliva",
    "PBMC"   = "PBMC",
    "Buffy_Coat"     = "BC"
  )) +
  scale_fill_manual(values = c(
    "Saliva" = "#009E73",
    "PBMC"   = "#E69F00",
    "Buffy_Coat"     = "#0072B2"
  )) +
  theme_classic() +
  guides(fill = "none") +
  ylab("ZhangQ Methylation Age") +
  labs(x = NULL) +
  coord_cartesian(ylim = c(0, 75)) +
  theme(
    axis.text.x  = element_text(size = 14),
    axis.text.y  = element_text(size = 14),
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16)
  )

ggplot(Methylation_family, aes(x = DNA_Source, y = LuA_mAge, fill = DNA_Source)) +
  geom_violin(trim = FALSE, alpha = 0.6) +
  geom_boxplot(width = 0.12, outlier.shape = NA, alpha = 0.8) +
  scale_x_discrete(labels = c(
    "Saliva" = "Saliva",
    "PBMC"   = "PBMC",
    "Buffy_Coat"     = "BC"
  )) +
  scale_fill_manual(values = c(
    "Saliva" = "#009E73",
    "PBMC"   = "#E69F00",
    "Buffy_Coat"     = "#0072B2"
  )) +
  theme_classic() +
  guides(fill = "none") +
  ylab("DNAmTL") +
  labs(x = NULL) +
  theme(
    axis.text.x  = element_text(size = 14),
    axis.text.y  = element_text(size = 14),
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16)
  )

ggplot(Methylation_family, aes(x = DNA_Source, y = epiTOC_mitoticdivisions, fill = DNA_Source)) +
  geom_violin(trim = FALSE, alpha = 0.6) +
  geom_boxplot(width = 0.12, outlier.shape = NA, alpha = 0.8) +
  scale_x_discrete(labels = c(
    "Saliva" = "Saliva",
    "PBMC"   = "PBMC",
    "Buffy_Coat"     = "BC"
  )) +
  scale_fill_manual(values = c(
    "Saliva" = "#009E73",
    "PBMC"   = "#E69F00",
    "Buffy_Coat"     = "#0072B2"
  )) +
  theme_classic() +
  guides(fill = "none") +
  ylab("epiTOC") +
  labs(x = NULL) +
  theme(
    axis.text.x  = element_text(size = 14),
    axis.text.y  = element_text(size = 14),
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16)
  )

ggplot(Methylation_family, aes(x = DNA_Source, y = epiTOC2_mitoticdivisions, fill = DNA_Source)) +
  geom_violin(trim = FALSE, alpha = 0.6) +
  geom_boxplot(width = 0.12, outlier.shape = NA, alpha = 0.8) +
  scale_x_discrete(labels = c(
    "Saliva" = "Saliva",
    "PBMC"   = "PBMC",
    "Buffy_Coat"     = "BC"
  )) +
  scale_fill_manual(values = c(
    "Saliva" = "#009E73",
    "PBMC"   = "#E69F00",
    "Buffy_Coat"     = "#0072B2"
  )) +
  theme_classic() +
  guides(fill = "none") +
  ylab("epiTOC2") +
  labs(x = NULL) +
  theme(
    axis.text.x  = element_text(size = 14),
    axis.text.y  = element_text(size = 14),
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16)
  )

ggplot(Methylation_family, aes(x = DNA_Source, y = PanM2_mAge, fill = DNA_Source)) +
  geom_violin(trim = FALSE, alpha = 0.6) +
  geom_boxplot(width = 0.12, outlier.shape = NA, alpha = 0.8) +
  scale_x_discrete(labels = c(
    "Saliva" = "Saliva",
    "PBMC"   = "PBMC",
    "Buffy_Coat"     = "BC"
  )) +
  scale_fill_manual(values = c(
    "Saliva" = "#009E73",
    "PBMC"   = "#E69F00",
    "Buffy_Coat"     = "#0072B2"
  )) +
  theme_classic() +
  guides(fill = "none") +
  ylab("Pan-Mammalian2 Clock") +
  labs(x = NULL) +
  coord_cartesian(ylim = c(0, 75)) +
  theme(
    axis.text.x  = element_text(size = 14),
    axis.text.y  = element_text(size = 14),
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16)
  )

ggplot(Methylation_family, aes(x = DNA_Source, y = PanM3_mAge, fill = DNA_Source)) +
  geom_violin(trim = FALSE, alpha = 0.6) +
  geom_boxplot(width = 0.12, outlier.shape = NA, alpha = 0.8) +
  scale_x_discrete(labels = c(
    "Saliva" = "Saliva",
    "PBMC"   = "PBMC",
    "Buffy_Coat"     = "BC"
  )) +
  scale_fill_manual(values = c(
    "Saliva" = "#009E73",
    "PBMC"   = "#E69F00",
    "Buffy_Coat"     = "#0072B2"
  )) +
  theme_classic() +
  guides(fill = "none") +
  ylab("Pan-Mammalian3 Clock") +
  labs(x = NULL) +
  coord_cartesian(ylim = c(0, 75)) +
  theme(
    axis.text.x  = element_text(size = 14),
    axis.text.y  = element_text(size = 14),
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16)
  )

ggplot(Methylation_family, aes(x = DNA_Source, y = PedBE_mAge, fill = DNA_Source)) +
  geom_violin(trim = FALSE, alpha = 0.6) +
  geom_boxplot(width = 0.12, outlier.shape = NA, alpha = 0.8) +
  scale_x_discrete(labels = c(
    "Saliva" = "Saliva",
    "PBMC"   = "PBMC",
    "Buffy_Coat"     = "BC"
  )) +
  scale_fill_manual(values = c(
    "Saliva" = "#009E73",
    "PBMC"   = "#E69F00",
    "Buffy_Coat"     = "#0072B2"
  )) +
  theme_classic() +
  guides(fill = "none") +
  ylab("PedBE Methylation Age") +
  labs(x = NULL) +
  coord_cartesian(ylim = c(0, 75)) +
  theme(
    axis.text.x  = element_text(size = 14),
    axis.text.y  = element_text(size = 14),
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16)
  )

ggplot(Methylation_family, aes(x = DNA_Source, y = ZhangY_mAge, fill = DNA_Source)) +
  geom_violin(trim = FALSE, alpha = 0.6) +
  geom_boxplot(width = 0.12, outlier.shape = NA, alpha = 0.8) +
  scale_x_discrete(labels = c(
    "Saliva" = "Saliva",
    "PBMC"   = "PBMC",
    "Buffy_Coat"     = "BC"
  )) +
  scale_fill_manual(values = c(
    "Saliva" = "#009E73",
    "PBMC"   = "#E69F00",
    "Buffy_Coat"     = "#0072B2"
  )) +
  theme_classic() +
  guides(fill = "none") +
  ylab("ZhangY Mortality Risk") +
  labs(x = NULL) +
  theme(
    axis.text.x  = element_text(size = 14),
    axis.text.y  = element_text(size = 14),
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16)
  )


#### Read in File as SAV for twin pair analysis ####
TwinPairFile_csv <- read_sav("MethylationAges_PhenotypeInfo_File.sav")

# Create String version of Family Type
TwinPairFile_csv$Zygosity <- ifelse(TwinPairFile_csv$FamilyType==1, "Adopted", NA )
TwinPairFile_csv$Zygosity <- ifelse(TwinPairFile_csv$FamilyType==2, "BiologicalSiblings", Pair_MethylationAges_SwapPheno_Apr25_csv$Zygosity )
TwinPairFile_csv$Zygosity <- ifelse(TwinPairFile_csv$FamilyType==3, "DZ", Pair_MethylationAges_SwapPheno_Apr25_csv$Zygosity )
TwinPairFile_csv$Zygosity <- ifelse(TwinPairFile_csv$FamilyType==4, "MZ", Pair_MethylationAges_SwapPheno_Apr25_csv$Zygosity )
table(TwinPairFile_csv$Zygosity)

# Subset based on multiple levels
Blood_clocks <- subset(TwinPairFile_csv, DNA_Source %in% c("Buffy_Coat", "PBMC")) # Subset rows where factor_var is "Buffy_Coat" or "PBMC"
Buffy_clocks <- subset(TwinPairFile_csv, DNA_Source %in% c("Buffy_Coat")) # Subset rows where factor_var is "Buffy_Coat"
PBMC_clocks <- subset(TwinPairFile_csv, DNA_Source %in% c("PBMC")) # Subset rows where factor_var is "PBMC"
Saliva_clocks <- subset(TwinPairFile_csv, DNA_Source %in% c("Saliva")) # Subset rows where factor_var is "Saliva"

## Twin pairs only
# Plot acceleration 
Blood_clocks_tw <- subset(Blood_clocks, FamilyType %in% c("3", "4")) 
Buffy_clocks_tw  <- subset(Buffy_clocks, FamilyType %in% c("3", "4"))
PBMC_clocks_tw  <- subset(PBMC_clocks, FamilyType %in% c("3", "4"))
Saliva_clocks_tw  <- subset(Saliva_clocks, FamilyType %in% c("3", "4"))

#### Twin Correlation Analysis - 100 iterations ####
set.seed(2021)
# Number of iterations
n_shuffles <- 100

clocks <- c("ShirebyG2020_Acceleration", "Dunedin_Pace", "Hannum_Age_Acceleration", 
            "Horvath_Age_Acceleration", "Horvath2_Age_Acceleration", "PCGrimAge_Acceleration",
            "PhenoAge_Acceleration", "ZhangQ_Age_Acceleration", "LuA_mAge", 
            "epiTOC_mitoticdivisions", "epiTOC2_mitoticdivisions", "PanM2_Acceleration", 
            "PanM3_Acceleration", "PedBE_Acceleration", "ZhangY_mAge")

#Saliva
Saliva_long <- Saliva_clocks_tw %>%
  pivot_longer(
    cols = contains("."), 
    names_to = c(".value", "Twin_ID"), 
    names_pattern = "(.*)\\.(.*)"
  )

Saliva_shuffles_results <- map_dfr(1:n_shuffles, function(i) {
  
  # 1. Shuffle
  shuffled_wide <- Saliva_long %>%
    group_by(FamilyID) %>%
    mutate(random_order = sample(1:n())) %>% 
    ungroup() %>%
    pivot_wider(
      id_cols = c(FamilyID, Zygosity), 
      names_from = random_order, 
      values_from = all_of(clocks),
      names_sep = ".",
      names_expand = TRUE # Forces both .1 and .2 to exist
    )
  
  # 2. Correlate with Safety Checks
  map_dfr(clocks, function(clock_name) {
    v1 <- paste0(clock_name, ".1")
    v2 <- paste0(clock_name, ".2")
    
    # --- DIAGNOSTIC CHECK 1: Do columns exist? ---
    if (!v1 %in% names(shuffled_wide) | !v2 %in% names(shuffled_wide)) {
      message(paste("Skipping", clock_name, "- Columns missing in iteration", i))
      return(NULL)
    }
    
    # --- DIAGNOSTIC CHECK 2: Is the data empty? ---
    # This checks if there are actually rows to compare for each Zygosity
    data_to_test <- shuffled_wide %>%
      filter(!is.na(get(v1)) & !is.na(get(v2)))
    
    if (nrow(data_to_test) < 3) { 
      message(paste("Skipping", clock_name, "- Not enough non-NA pairs in iteration", i))
      return(NULL)
    }
    
    # 3. Run the test with explicit namespace
    data_to_test %>%
      group_by(Zygosity) %>%
      rstatix::cor_test(vars = v1, vars2 = v2, method = "spearman") %>%
      mutate(clock = clock_name, iteration = i)
  })
})

#Summ stats
final_summary <- Saliva_shuffles_results %>%
  group_by(Zygosity, clock) %>%
  summarise(
    mean_rho = mean(cor, na.rm = TRUE),
    min_rho  = min(cor, na.rm = TRUE),
    max_rho  = max(cor, na.rm = TRUE),
    mean_p   = mean(p, na.rm = TRUE),
    stdev = sd(cor, na.rm = TRUE),
    median_rho = median(cor, na.rm = TRUE),
    median_p = median(p, na.rm = TRUE),
    .groups  = "drop"
  ) %>%
  mutate(mean_p_sci = formatC(mean_p, format = "e", digits = 3))

SalivaCI <- Saliva_shuffles_results %>%
  group_by(Zygosity, clock) %>%
  summarise(
    mean_rho = mean(cor, na.rm = TRUE),
    ci_lower = quantile(cor, probs = 0.025, na.rm = TRUE),
    ci_upper = quantile(cor, probs = 0.975, na.rm = TRUE),
  )

#BC
BC_long <- Buffy_clocks_tw %>%
  pivot_longer(
    cols = contains("."), 
    names_to = c(".value", "Twin_ID"), 
    names_pattern = "(.*)\\.(.*)"
  )


BC_shuffles_results <- map_dfr(1:n_shuffles, function(i) {
  
  # 1. Shuffle
  shuffled_wide <- BC_long %>%
    group_by(FamilyID) %>%
    mutate(random_order = sample(1:n())) %>% 
    ungroup() %>%
    pivot_wider(
      id_cols = c(FamilyID, Zygosity), 
      names_from = random_order, 
      values_from = all_of(clocks),
      names_sep = ".",
      names_expand = TRUE # Forces both .1 and .2 to exist
    )
  
  # 2. Correlate with Safety Checks
  map_dfr(clocks, function(clock_name) {
    v1 <- paste0(clock_name, ".1")
    v2 <- paste0(clock_name, ".2")
    
    # --- DIAGNOSTIC CHECK 1: Do columns exist? ---
    if (!v1 %in% names(shuffled_wide) | !v2 %in% names(shuffled_wide)) {
      message(paste("Skipping", clock_name, "- Columns missing in iteration", i))
      return(NULL)
    }
    
    # --- DIAGNOSTIC CHECK 2: Is the data empty? ---
    # This checks if there are actually rows to compare for each Zygosity
    data_to_test <- shuffled_wide %>%
      filter(!is.na(get(v1)) & !is.na(get(v2)))
    
    if (nrow(data_to_test) < 3) { 
      message(paste("Skipping", clock_name, "- Not enough non-NA pairs in iteration", i))
      return(NULL)
    }
    
    # 3. Run the test with explicit namespace
    data_to_test %>%
      group_by(Zygosity) %>%
      rstatix::cor_test(vars = v1, vars2 = v2, method = "spearman") %>%
      mutate(clock = clock_name, iteration = i)
  })
})


#Summ stats
final_summary_BC <- BC_shuffles_results %>%
  group_by(Zygosity, clock) %>%
  summarise(
    mean_rho = mean(cor, na.rm = TRUE),
    min_rho  = min(cor, na.rm = TRUE),
    max_rho  = max(cor, na.rm = TRUE),
    mean_p   = mean(p, na.rm = TRUE),
    stdev = sd(cor, na.rm = TRUE),
    median_rho = median(cor, na.rm = TRUE),
    median_p = median(p, na.rm = TRUE),
    .groups  = "drop"
  ) %>%
  mutate(mean_p_sci = formatC(mean_p, format = "e", digits = 3))

BC_CI <- BC_shuffles_results %>%
  group_by(Zygosity, clock) %>%
  summarise(
    mean_rho = mean(cor, na.rm = TRUE),
    ci_lower = quantile(cor, probs = 0.025, na.rm = TRUE),
    ci_upper = quantile(cor, probs = 0.975, na.rm = TRUE),
  )

#PBMCs
PBMC_long <- PBMC_clocks_tw %>%
  pivot_longer(
    cols = contains("."), 
    names_to = c(".value", "twin_id"), 
    names_pattern = "(.*)\\.(.*)"
  )

PBMC_shuffles_results <- map_dfr(1:n_shuffles, function(i) {
  
  # 1. Shuffle
  shuffled_wide <- PBMC_long %>%
    group_by(FamilyID) %>%
    mutate(random_order = sample(1:n())) %>% 
    ungroup() %>%
    pivot_wider(
      id_cols = c(FamilyID, Zygosity), 
      names_from = random_order, 
      values_from = all_of(clocks),
      names_sep = ".",
      names_expand = TRUE # Forces both .1 and .2 to exist
    )
  
  # 2. Correlate with Safety Checks
  map_dfr(clocks, function(clock_name) {
    v1 <- paste0(clock_name, ".1")
    v2 <- paste0(clock_name, ".2")
    
    # --- DIAGNOSTIC CHECK 1: Do columns exist? ---
    if (!v1 %in% names(shuffled_wide) | !v2 %in% names(shuffled_wide)) {
      message(paste("Skipping", clock_name, "- Columns missing in iteration", i))
      return(NULL)
    }
    
    # --- DIAGNOSTIC CHECK 2: Is the data empty? ---
    # This checks if there are actually rows to compare for each Zygosity
    data_to_test <- shuffled_wide %>%
      filter(!is.na(get(v1)) & !is.na(get(v2)))
    
    if (nrow(data_to_test) < 3) {
      message(paste("Skipping", clock_name, "- Not enough non-NA pairs in iteration", i))
      return(NULL)
    }
    
    # 3. Run the test with explicit namespace
    data_to_test %>%
      group_by(Zygosity) %>%
      rstatix::cor_test(vars = v1, vars2 = v2, method = "spearman") %>%
      mutate(clock = clock_name, iteration = i)
  })
})

#Summ stats
final_summary_PBMC <- PBMC_shuffles_results %>%
  group_by(Zygosity, clock) %>%
  summarise(
    mean_rho = mean(cor, na.rm = TRUE),
    min_rho  = min(cor, na.rm = TRUE),
    max_rho  = max(cor, na.rm = TRUE),
    mean_p   = mean(p, na.rm = TRUE),
    stdev = sd(cor, na.rm = TRUE),
    median_rho = median(cor, na.rm = TRUE),
    median_p = median(p, na.rm = TRUE),
    .groups  = "drop"
  ) %>%
  mutate(mean_p_sci = formatC(mean_p, format = "e", digits = 3))

PBMC_CI <- PBMC_shuffles_results %>%
  group_by(Zygosity, clock) %>%
  summarise(
    mean_rho = mean(cor, na.rm = TRUE),
    ci_lower = quantile(cor, probs = 0.025, na.rm = TRUE),
    ci_upper = quantile(cor, probs = 0.975, na.rm = TRUE),
  )

#### Metafor meta-analysis using means and p-values from summary stats running 100 iterations ####
Metafor <- function (
    ma.data,
    sid,
    n,
    r,
    do.meta = FALSE,
    ma.method = 'HE',
    min.results = TRUE,
    ...
)
{
  # By:
  #   Shu Fai Cheung (sfcheung@umac.mo), University of Macau, Macao, China.
  #   Darius K.-S. Chan (dchan@cuhk.edu.hk), the Chinese University of Hong Kong, Hong Kong, China.
  # Maintained by:
  #   Shu Fai Cheung (sfcheung@umac.mo), University of Macau, Macao, China.
  # Last modified: 2013-05-10
  # Use at your own risk
  #
  #	Generate the adjusted sample size based on four methods:
  #   Samplewise adjustment by individual effect size correlation: SAdj.ind
  #   Samplewise adjustment by weighted mean effect size correlation: SAdj.wt
  #   Original sample size (n): S.n
  #   Original sample size by number of effect sizes (n*p): S.np
  #
  #	Input:
  #	  ma.data:  A dataframe of the meta-analysis dataset.
  #   sid:      Study ID in ma.data
  #   n  :      Sample size in ma.data
  #   r  :      Correlation in ma.data
  #   Options:
  #   do.meta:      If TRUE, will run meta-analysis using metafor.
  #   ma.method:    Method of meta-analysis for metafor.
  #   min.results:  If TRUE, only basic results from metafor will be returned.
  #
  #	Output:
  #   SampleLevel: A dataframe with sample level mean correlation and adjusted 
  #               sample sizes.
  #     es.mean:      Within sample mean effect size, unweighted.
  #     n:            Sample size.
  #     p:            Number of effect sizes.
  #     np:           Sample size multipled by number of effect sizes.
  #     es.mean.svar: Sampling variance of the within study mean.
  #     es.svar:      Sampling variance of effect sizes within a study.
  #     es.var:       Variance of effect sizes within a study.
  #     es.cor.raw:   Estimated effect size correlation. Untruncated. Can be 
  #                   negative or greater than one in magnituded.
  #     es.cor:       Estimated effect size correlation, constrained to 0 and 1.
  #     adj:          Correction factor. The suffix represents the method used.
  #     n.adj:        Sample size adjusted by the correction factor. 
  #                   The suffix represents the method used.
  #     es.mean.svar: Adjusted sampling variance of the within study mean.
  #                   The suffix represents the method used.
  #     Suffixes of adj, n.adj, and es.mean.svar for the four methods: 
  #      .SAdj.ind:   Samplewise adjustment by indidivual effect size correlation.
  #      .SAdj.wt:    Samplewise adjustment by weighted mean effect 
  #                   size correlation. 
  #      .S.n:        Use original sample size. The samplewise-N method.
  #      .S.np:       Use original sample size multipled by the number of effect
  #                   size. The samplewise-NP method.
  #
  #   EffectLevel: The original dataframe, with sampling variance appended.
  #     es.svar:      Sampling variance of the effect size.
  #
  #   MAResults:  If do.meta is TRUE and min.results is FALSE, this is the list of
  #               the full results from metafor.
  #               If do.meta is TRUE and min.results is TRUE, this is a dataframe
  #               with only the basic results from metafor.
  #
  # Required fucntions:
  #   MADataSamplingVariance
  #   SampleLevelEffectSizeCorrelation
  
  if (do.meta) require(metafor)
  
  # ============== Get the vectors ============== 
  sid.c <- eval(substitute(sid),ma.data, parent.frame())
  n.c <- eval(substitute(n),ma.data, parent.frame())
  es.c <- eval(substitute(r),ma.data, parent.frame())
  
  # ============== Compute the sampling variance ============== 
  
  # ________ Effectwise _________
  
  # Sampling variance
  EffectLevel <- data.frame(sid=sid.c,es=es.c,n=n.c)
  EffectLevel$es.svar <- MADataSamplingVariance(es=es.c,n=n.c,UseMeanES=TRUE)
  
  # Meta-analysis
  if (do.meta) {
    ma.results.ES <- rma(EffectLevel$es,
                         EffectLevel$es.svar,
                         method=ma.method, ...)
    ma.results.ES$n.total <- sum(EffectLevel$n)
    ma.results.ES$n.mean <- mean(EffectLevel$n)
    ma.results.ES$tau <- sqrt(ma.results.ES$tau2)
    ma.results.ES$ESCorWt <- NA
  }
  # ________ Samplewise-Individual _________
  
  # Within sample simple mean, n, p, and np
  es.mean <- aggregate(es.c ~ sid.c, FUN=mean)
  colnames(es.mean) <- c('sid','es.mean')
  n <- aggregate(n.c ~ sid.c, FUN=mean)[,2]
  p <- aggregate(es.c ~ sid.c, FUN=length)[,2]
  np <- n*p
  SampleLevel <- cbind(es.mean,n,p,np)
  
  # Compute the sampling variance of sample level mean effect size
  SampleLevel$es.mean.svar <- with(SampleLevel,
                                   MADataSamplingVariance(es=es.mean,n=(np-p+1),UseMeanES=TRUE))
  
  # Compute the sampling variance of effect size level effect size
  SampleLevel$es.svar <- SampleLevel$es.mean.svar * SampleLevel$p
  
  # Initialize columns used across methods
  SampleLevel$adj <- NA
  SampleLevel$n.adj <- NA
  SampleLevel$es.mean.svar.adj <- NA
  
  # Estimate effect size correlation for each study
  SampleLevel[c('es.var','es.cor.raw','es.cor')] <- 
    SampleLevelEffectSizeCorrelation(es.c, sid.c, SampleLevel$es.svar)
  
  # Compute correction factor
  SampleLevel$adj <- with(SampleLevel, p/(1 + es.cor*(p-1)))
  SampleLevel$adj[is.na(SampleLevel$adj)] <- 1
  SampleLevel$adj.SAdj.ind <- SampleLevel$adj
  
  # Compute effective sample size
  SampleLevel$n.adj <- with(SampleLevel, {(n-1)*adj+1})
  SampleLevel$n.adj.SAdj.ind <- SampleLevel$n.adj
  
  # Compute adjusted sampling variance of sample level mean effect size
  SampleLevel$es.mean.svar.adj <- with(SampleLevel,
                                       MADataSamplingVariance(es=es.mean,n=n.adj,UseMeanES=TRUE))
  SampleLevel$es.mean.svar.SAdj.ind <- SampleLevel$es.mean.svar.adj
  
  # Meta-analysis
  if (do.meta) {
    ma.results.SAdj.ind <- rma(SampleLevel$es.mean,
                               SampleLevel$es.mean.svar.adj,
                               method=ma.method, ...)                                   
    ma.results.SAdj.ind$n.total <- sum(SampleLevel$n.adj)
    ma.results.SAdj.ind$n.mean <- mean(SampleLevel$n.adj)
    ma.results.SAdj.ind$tau <- sqrt(ma.results.SAdj.ind$tau2)
    ma.results.SAdj.ind$ESCorWt <- NA
  }
  
  # ________ Samplewise-WeightedMeanESCorr _________
  
  # Compute weighted mean of effect size correlation
  ESCorWeightedMean <- weighted.mean(SampleLevel$es.cor.raw, SampleLevel$np,
                                     na.rm=TRUE)
  ESCorWeightedMean <- max(min(ESCorWeightedMean,1),0)
  
  # Compute correction factor
  SampleLevel$adj <- with(SampleLevel, p/(1 + ESCorWeightedMean*(p-1)))
  if (range(SampleLevel$p)[1] == 1 & range(SampleLevel$p)[2] == 1) {
    SampleLevel$adj <- 1
    ESCorWeightedMean <- NA
  }
  SampleLevel$adj.SAdj.wt <- SampleLevel$adj
  
  # Compute effective sample size
  SampleLevel$n.adj <- with(SampleLevel, {(n-1)*adj+1})
  SampleLevel$n.adj.SAdj.wt <- SampleLevel$n.adj
  
  # Compute adjusted sampling variance of sample level mean effect size
  SampleLevel$es.mean.svar.adj <- with(SampleLevel,
                                       MADataSamplingVariance(es=es.mean,n=n.adj,UseMeanES=TRUE))
  SampleLevel$es.mean.svar.SAdj.wt <- SampleLevel$es.mean.svar.adj
  
  # Meta-analysis
  if (do.meta) {
    ma.results.SAdj.wt <- rma(SampleLevel$es.mean,
                              SampleLevel$es.mean.svar.adj,
                              method=ma.method, ...)
    ma.results.SAdj.wt$n.total <- sum(SampleLevel$n.adj)
    ma.results.SAdj.wt$n.mean <- mean(SampleLevel$n.adj)
    ma.results.SAdj.wt$tau <- sqrt(ma.results.SAdj.wt$tau2)
    ma.results.SAdj.wt$ESCorWt <- ESCorWeightedMean
  }
  
  # ________ Samplewise-n ________
  
  # Use n as the weigth for the within sample mean.
  
  # Compute correction factor
  SampleLevel$adj <- 1
  SampleLevel$adj.S.n <- SampleLevel$adj
  
  # Compute effective sample size
  SampleLevel$n.adj <- with(SampleLevel, {(n-1)*adj+1})
  SampleLevel$n.S.n <- SampleLevel$n.adj
  
  # Compute sampling variance of sample level mean effect size
  SampleLevel$es.mean.svar.adj <- with(SampleLevel,
                                       MADataSamplingVariance(es=es.mean,n=n.adj,UseMeanES=TRUE))
  SampleLevel$es.mean.svar.S.n <- SampleLevel$es.mean.svar.adj
  
  # Meta-analysis
  if (do.meta) {
    ma.results.S.n <- rma(SampleLevel$es.mean,
                          SampleLevel$es.mean.svar.adj,
                          method=ma.method, ...)
    ma.results.S.n$n.total <- sum(SampleLevel$n.adj)
    ma.results.S.n$n.mean <- mean(SampleLevel$n.adj)
    ma.results.S.n$tau <- sqrt(ma.results.S.n$tau2)
    ma.results.S.n$ESCorWt <- NA
  }
  
  # ________ Samplewise-np ________
  
  # Use np as the weigth for the within sample mean.
  
  # Compute correction factor
  SampleLevel$adj <- SampleLevel$p
  SampleLevel$adj.S.np <- SampleLevel$adj
  
  # Compute effective sample size
  SampleLevel$n.adj <- with(SampleLevel, {(n-1)*adj+1})
  SampleLevel$n.S.np <- SampleLevel$n.adj
  
  # Compute sampling variance of sample level mean effect size
  SampleLevel$es.mean.svar.adj <- with(SampleLevel,
                                       MADataSamplingVariance(es=es.mean,n=n.adj,UseMeanES=TRUE))
  SampleLevel$es.mean.svar.S.np <- SampleLevel$es.mean.svar.adj
  
  # Meta-analysis
  if (do.meta) {
    ma.results.S.np <- rma(SampleLevel$es.mean,
                           SampleLevel$es.mean.svar.adj,
                           method=ma.method, ...)
    ma.results.S.np$n.total <- sum(SampleLevel$n.adj)
    ma.results.S.np$n.mean <- mean(SampleLevel$n.adj)
    ma.results.S.np$tau <- sqrt(ma.results.S.np$tau2)
    ma.results.S.np$ESCorWt <- NA
  }
  
  # ============== Generate final results ============== 
  
  if(do.meta) {
    if (min.results) {
      results.to.store <- 
        c('b','se','pval','ci.lb','ci.ub','tau2','tau','se.tau2',
          'QE','QEp','k','n.total','n.mean','ESCorWt','I2')
      ma.results.SAdj.ind <-
        as.data.frame(c(Method='SAdj.ind',ma.results.SAdj.ind[results.to.store]))
      ma.results.SAdj.wt <-
        as.data.frame(c(Method='SAdj.wt', ma.results.SAdj.wt[results.to.store]))
      ma.results.ES     <-
        as.data.frame(c(Method='ES',      ma.results.ES[results.to.store]))
      ma.results.S.n    <- 
        as.data.frame(c(Method='S.n',     ma.results.S.n[results.to.store]))
      ma.results.S.np   <- 
        as.data.frame(c(Method='S.np',    ma.results.S.np[results.to.store]))
      
      ma.results.final <- cbind(
        do.call(rbind,
                list(ma.results.ES,
                     ma.results.S.n,
                     ma.results.SAdj.ind,
                     ma.results.SAdj.wt,
                     ma.results.S.np)))
      ma.results.final$tau <- sqrt(ma.results.final$tau2)
      rownames(ma.results.final) <- NULL
    } else {
      ma.results.final <- list(
        ES=ma.results.ES,
        S.n=ma.results.S.n,
        SAdj.ind=ma.results.SAdj.ind,
        SAdj.wt=ma.results.SAdj.wt,
        S.np=ma.results.S.np)
    }
  } else {
    ma.results.final <- NULL
  }
  
  # Clean up the temp columns
  SampleLevel$adj <- NULL
  SampleLevel$n.adj <- NULL
  SampleLevel$es.mean.svar.adj <- NULL
  
  # Final list of results
  results.final <- list(EffectLevel=EffectLevel,
                        SampleLevel=SampleLevel,
                        MAResults=ma.results.final)
  
  # ============== Return results ==============   
  return(results.final)
}

#Sample function call:
#Metafor(ma.data=mes.example,sid=SampleID,n=n,r=r,do.meta=TRUE,ma.method='DL',min.results=TRUE)

SampleLevelEffectSizeCorrelation <- function (
    es,
    sid,
    es.svar,
    MA.debug = FALSE
) {
  # By:
  #   Shu Fai Cheung (sfcheung@umac.mo), University of Macau, Macao, China.
  #   Darius K.-S. Chan (dchan@cuhk.edu.hk), the Chinese University of Hong Kong, Hong Kong, China.
  # Maintained by:
  #   Shu Fai Cheung (sfcheung@umac.mo), University of Macau, Macao, China.
  # Last modified: 2012-11-20
  # Use at your own risk
  
  # Goal:
  #   Estimate effect size correlation
  #
  # Input:
  #   es:  A vector of effect sizes (length = the total number of effect sizes).
  #   sid: A vector of study ID for es.
  #   es.svar: A vector of sampling variance of within-sample effect sizes.
  #             Length equal to the number of studies.
  #
  # Output:
  #   A K by 3 matrix, with
  #   es.var: The within study sampling variance of effecT sizes (unweighted).
  #   es.cor.raw: The raw estimated within study effect size correlation.
  #   es.cor: Effect size correlation rounded up to zero if negative.
  
  es.var <- aggregate(es ~ sid, FUN=var)[,2]
  es.cor.raw <- 1 - es.var/es.svar
  es.cor <- es.cor.raw
  es.cor[es.cor.raw < 0] <- 0
  
  results <- cbind(es.var,es.cor.raw,es.cor)
  
  if (MA.debug) print(results)
  
  return(results)
}

MetaforDataSamplingVariance <- function (
    es,
    n,
    UseMeanES = TRUE,
    UserMeanES,
    MA.debug = FALSE
)
{
  # By:
  #   Shu Fai Cheung (sfcheung@umac.mo), University of Macau, Macao, China.
  #   Darius K.-S. Chan (dchan@cuhk.edu.hk), the Chinese University of Hong Kong, Hong Kong, China.
  # Maintained by:
  #   Shu Fai Cheung (sfcheung@umac.mo), University of Macau, Macao, China.
  # Last modified: 2012-11-20
  # Use at your own risk
  #
  # Given a meta-analysis dataset, compute the sampling variance of correlations.
  # Compute weighted mean of observed effect size
  WeightedMean <- weighted.mean(es,n)
  if (!missing(UserMeanES)) WeightedMean <- UserMeanES
  if (MA.debug) print(WeightedMean)
  
  # Compute sampling variance of observed effect size
  if (UseMeanES) {
    es.var <- ((1-WeightedMean^2)^2)/(n-1)
  } else {
    es.var <- ((1-es^2)^2)/(n-1)
  }
  if (MA.debug) print(es.var)
  
  results <- es.var
  return(results)
  
}

###### Runs #####
Twin_Rs <- read_excel("Twin_Rs_File.xlsx") #This has the average rMZ and rDZ values along with the average p-value and sample sizes from the 100 iterations above
Twin_Rs$SampleID <- as.numeric(Twin_Rs$SampleID) #SampleID=Source (1 saliva, 2 BC, 3 PBMC)

MetaAnalysis.ALL <- 
  Metafor(ma.data=Twin_Rs, sid=SampleID, n=N, r=r, do.meta=TRUE, 
                ma.method="DL", min.results=TRUE)
MetaAnalysis.ALL

##SampleID=Source, addresses dependency within tissue type only
subset_MZ <- Twin_Rs[Twin_Rs$Zygosity == "MZ", ]
MetaAnalysis.MZ <- 
  Metafor(ma.data=subset_MZ, sid=SampleID, n=N, r=r, do.meta=TRUE, 
                ma.method="DL", min.results=TRUE)
MetaAnalysis.MZ

subset_DZ <- Twin_Rs[Twin_Rs$Zygosity == "DZ", ]
MetaAnalysis.DZ <- 
  Metafor(ma.data=subset_DZ, sid=SampleID, n=N, r=r, do.meta=TRUE, 
                ma.method="DL", min.results=TRUE)
MetaAnalysis.DZ

##SampleID=MZ by tissue
subset_MZsaliva <- subset_MZ[subset_MZ$SourceID == 1, ]
subset_MZbc <- subset_MZ[subset_MZ$SourceID == 2, ]
subset_MZpbmc <- subset_MZ[subset_MZ$SourceID == 3, ]

MetaAnalysis.MZs <- 
  Metafor(ma.data=subset_MZsaliva, sid=SampleID, n=N, r=r, do.meta=TRUE, 
                ma.method="DL", min.results=TRUE)
MetaAnalysis.MZs

MetaAnalysis.MZbc <- 
  Metafor(ma.data=subset_MZbc, sid=SampleID, n=N, r=r, do.meta=TRUE, 
                ma.method="DL", min.results=TRUE)
MetaAnalysis.MZbc

MetaAnalysis.MZpbmc <- 
  Metafor(ma.data=subset_MZpbmc, sid=SampleID, n=N, r=r, do.meta=TRUE, 
                ma.method="DL", min.results=TRUE)
MetaAnalysis.MZpbmc

##SampleID=DZ by tissue
subset_DZsaliva <- subset_DZ[subset_DZ$SourceID == 1, ]
subset_DZbc <- subset_DZ[subset_DZ$SourceID == 2, ]
subset_DZpbmc <- subset_DZ[subset_DZ$SourceID == 3, ]

MetaAnalysis.DZs <- 
  Metafor(ma.data=subset_DZsaliva, sid=SampleID, n=N, r=r, do.meta=TRUE, 
                ma.method="DL", min.results=TRUE)
MetaAnalysis.DZs

MetaAnalysis.DZbc <- 
  Metafor(ma.data=subset_DZbc, sid=SampleID, n=N, r=r, do.meta=TRUE, 
                ma.method="DL", min.results=TRUE)
MetaAnalysis.DZbc

MetaAnalysis.DZpbmc <- 
  Metafor(ma.data=subset_DZpbmc, sid=SampleID, n=N, r=r, do.meta=TRUE, 
                ma.method="DL", min.results=TRUE)
MetaAnalysis.DZpbmc

##SampleID=Source by clock type
subset_MZ1 <- subset_MZ[subset_MZ$ClockType == 1, ]
subset_MZ2 <- subset_MZ[subset_MZ$ClockType == 2, ]
subset_MZ3 <- subset_MZ[subset_MZ$ClockType == 3, ]

MetaAnalysis.MZfirstgen <- 
  Metafor(ma.data=subset_MZ1, sid=SampleID, n=N, r=r, do.meta=TRUE, 
                ma.method="DL", min.results=TRUE)
MetaAnalysis.MZfirstgen

MetaAnalysis.MZnextgen <- 
  Metafor(ma.data=subset_MZ2, sid=SampleID, n=N, r=r, do.meta=TRUE, 
                ma.method="DL", min.results=TRUE)
MetaAnalysis.MZnextgen

MetaAnalysis.MZbio <- 
  Metafor(ma.data=subset_MZ3, sid=SampleID, n=N, r=r, do.meta=TRUE, 
                ma.method="DL", min.results=TRUE)
MetaAnalysis.MZbio

##SampleID=Source by clock
subset_DZ1 <- subset_DZ[subset_DZ$ClockType == 1, ]
subset_DZ2 <- subset_DZ[subset_DZ$ClockType == 2, ]
subset_DZ3 <- subset_DZ[subset_DZ$ClockType == 3, ]

MetaAnalysis.DZfirstgen <- 
  Metafor(ma.data=subset_DZ1, sid=SampleID, n=N, r=r, do.meta=TRUE, 
                ma.method="DL", min.results=TRUE)
MetaAnalysis.DZfirstgen

MetaAnalysis.DZnextgen <- 
  Metafor(ma.data=subset_DZ2, sid=SampleID, n=N, r=r, do.meta=TRUE, 
                ma.method="DL", min.results=TRUE)
MetaAnalysis.DZnextgen

MetaAnalysis.DZbio <- 
  Metafor(ma.data=subset_DZ3, sid=SampleID, n=N, r=r, do.meta=TRUE, 
                ma.method="DL", min.results=TRUE)
MetaAnalysis.DZbio

##SampleID=Source by clock type
subset_MZmulti <- subset_MZ[subset_MZ$MultiTissue == 1, ]
MetaAnalysis.MZmulti <- 
  Metafor(ma.data=subset_MZmulti, sid=SampleID, n=N, r=r, do.meta=TRUE, 
                ma.method="DL", min.results=TRUE)
MetaAnalysis.MZmulti

subset_DZmulti <- subset_DZ[subset_DZ$MultiTissue == 1, ]
MetaAnalysis.DZmulti <- 
  Metafor(ma.data=subset_DZmulti, sid=SampleID, n=N, r=r, do.meta=TRUE, 
                ma.method="DL", min.results=TRUE)
MetaAnalysis.DZmulti

##SampleID=Source by clock type
subset_MZmulti2 <- subset_MZ[subset_MZ$MultiTissue2 == 1, ]
MetaAnalysis.MZmulti2 <- 
  Metafor(ma.data=subset_MZmulti2, sid=SampleID, n=N, r=r, do.meta=TRUE, 
                ma.method="DL", min.results=TRUE)
MetaAnalysis.MZmulti2

subset_DZmulti2 <- subset_DZ[subset_DZ$MultiTissue2 == 1, ]
MetaAnalysis.DZmulti2 <- 
  Metafor(ma.data=subset_DZmulti2, sid=SampleID, n=N, r=r, do.meta=TRUE, 
                ma.method="DL", min.results=TRUE)
MetaAnalysis.DZmulti2

##SampleID=EffectID
MetaAnalysis.MZeffect <- 
  Metafor(ma.data=subset_MZ, sid=EffectID, n=N, r=r, do.meta=TRUE, 
                ma.method="DL", min.results=TRUE)
MetaAnalysis.MZeffect

MetaAnalysis.DZeffect <- 
  Metafor(ma.data=subset_DZ, sid=EffectID, n=N, r=r, do.meta=TRUE, 
                ma.method="DL", min.results=TRUE)
MetaAnalysis.DZeffect