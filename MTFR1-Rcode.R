# TCGA & GTEx Expression: Tumor vs. Normal
source("/path/to/Sparkle.R")
library(tidyverse)
library(stringr)
library(dplyr)
library(ggplot2)
library(RColorBrewer)
library(data.table)
library(tibble)
data = getPanGeneZscore("MTFR1")
data = data[which(data[,"CancerType"] %in% "BRCA"),] 
data = data[which((data[,"MTFR1"] > -3) & (data[,"MTFR1"] < 3)),]
data_clinical = table(data$CancerType,data$Type) %>% as.data.frame()
data_clinical_delete = data_clinical[which(data_clinical$Freq < 3),]
data = data[which(data[,"CancerType"] %!in% unique(data_clinical_delete$Var1)),]
write.csv(data,"MTFR1_mRNA_BRCA_zscore_TCGA_wilcox.csv")
pvalues = sapply(unique(data$CancerType), function(x) {
  res = wilcox.test(as.numeric(expr) ~ Type, data = subset(data, CancerType == x)) 
  res$p.value
})
pv = data.frame(gene = unique(data$CancerType), pvalue = pvalues)
pv$sigcode = cut(pv$pvalue, c(0,0.0001, 0.001, 0.01, 0.05, 1),
                 labels=c('****','***', '**', '*', '')
)

#Immune subtype analysis
GeneName = "MTFR1"
CancerName = "BRCA"
data = fromto::rna_gene_exp_singlecancer(GeneName = GeneName,CancerType = CancerName)
data = data[(data[,"CancerType"] == CancerName),]
subtype = read.table("/path/to/Subtype_Immune_Model_Based.txt", header=T, sep="\t", check.names=F, row.names=1)
sameSample = intersect(row.names(subtype), row.names(data))
subtype = subtype[sameSample,]
subtype = gsub(".+Immune |\\)","",subtype)
data = data[sameSample,]
merge_data = cbind(subtype, as.data.frame(data))
merge_data[,GeneName] = scale(as.numeric(unlist(merge_data[,GeneName])), center = TRUE, scale = TRUE)
merge_data = merge_data[which(merge_data[,GeneName] < 3 & merge_data[,GeneName] > -3),]
typeTab = table(merge_data$subtype)
typeName = names(typeTab[typeTab>6])
merge_data = merge_data[which(merge_data[,"subtype"] %in% typeName),]
cliName = colnames(merge_data)[1]
colnames(merge_data)[1]="Clinical"
merge_data$Expression = factor(ifelse(merge_data[,GeneName] > median(merge_data[,GeneName]),"high","low"), levels = c("high","low"))
write.csv(merge_data,"plotdata.subtype.immune.csv",row.names=TRUE)
groups = sort(unique(merge_data$Clinical))
groups.table = table(merge_data$Clinical)
groups.num = length(groups)
samples.num = nrow(merge_data)
groups.lownum = sum(merge_data$Expression=="low")
groups.highnum = sum(merge_data$Expression=="high")
pergrouptable = table(merge_data$Clinical, merge_data$Expression)
ct.pvalue = chisq.test(pergrouptable)

#eQTL-GWAS
# Load required packages
library(gwasglue)
library(dplyr)
library(gassocplot)
library(coloc)
library(geni.plots)

# Set exposure and outcome data IDs
eqtlID <- "eqtl−a−ENSG00000066855"    
outcomeID <- "bbj−a−76"           
# Set gene chromosome location and region (https://www.ncbi.nlm.nih.gov/gene)
geneChr <- 22                         # Chromosome where the gene is located
geneStart <- 39257427                 # Gene start position
geneEnd <- 39268221                   # Gene end position

work_dir <- "H:\\11"
if (!dir.exists(work_dir)) {
  stop(sprintf("Working directory '%s' does not exist. Please check the path!", work_dir))
} else {
  setwd(work_dir)
  message(sprintf("Current working directory set to: %s", work_dir))
}


total_steps <- 6
pb <- txtProgressBar(min = 0, max = total_steps, style = 3)
current_step <- 0

current_step <- current_step + 1
setTxtProgressBar(pb, current_step)
region_buffer <- 50000
chrpos <- paste0(geneChr, ":", geneStart - region_buffer, "-", geneEnd + region_buffer)
message(sprintf("Colocalization region string generated: %s", chrpos))

current_step <- current_step + 1
setTxtProgressBar(pb, current_step)
if (!exists("ieugwasr_to_coloc")) {
  stop("Function ieugwasr_to_coloc does not exist. Please check if the gwasglue package is loaded correctly!")
}

extraction_output <- ieugwasr_to_coloc(id1 = eqtlID, id2 = outcomeID, chrompos = chrpos)
message("Data extraction completed.")


current_step <- current_step + 1
setTxtProgressBar(pb, current_step)

if (!is.list(extraction_output) || length(extraction_output) < 2) {
  stop("Extracted data structure does not meet expectations. Cannot perform colocalization analysis!")
}
coloc_result <- coloc::coloc.abf(extraction_output[[1]], extraction_output[[2]])
message("Colocalization analysis completed.")
print(coloc_result)

current_step <- current_step + 1
setTxtProgressBar(pb, current_step)
if (!"results" %in% names(coloc_result)) {
  stop("No 'results' field found in colocalization analysis results!")
}

raw_filter <- coloc_result$results
filterResult <- raw_filter %>% dplyr::filter(SNP.PP.H4 > 95)
message("Colocalization result filtering completed.")

if (nrow(filterResult) == 0) {
  warning("No colocalized loci meet the filtering criteria!")
} else {
  # Save results to CSV file
  write.csv(filterResult, file = "colocSNP.csv", row.names = FALSE)
  message("Filtered results saved as 'colocSNP.csv'.")
}

current_step <- current_step + 1
setTxtProgressBar(pb, current_step)

temp <- coloc_to_gassocplot(extraction_output)
if (is.null(temp)) {
  stop("Failed to convert colocalization results to gassocplot object!")
}
message("Conversion to gassocplot object successful.")
print(temp)

df_markers_with_z <- cbind(temp$markers, z = temp$z)
if (ncol(df_markers_with_z) < 2) {
  warning("Merged data has fewer columns than expected. Please check the input data!")
}
message("Marker data and z-value merging completed.")
print(head(df_markers_with_z))
print(colnames(df_markers_with_z))


colname_eqtl <- paste0("z.", eqtlID)
colname_outcome <- paste0("z.", outcomeID)
if (!(colname_eqtl %in% colnames(df_markers_with_z)) || !(colname_outcome %in% colnames(df_markers_with_z))) {
  warning("Expected z-value column names do not exist. Manual inspection of data structure may be required!")
} else {
  # Rename columns based on actual column names
  df_markers_with_z <- df_markers_with_z %>%
    dplyr::rename(z_1 = !!sym(colname_eqtl),
                  z_2 = !!sym(colname_outcome))
  message("Column renaming completed.")
}


current_step <- current_step + 1
setTxtProgressBar(pb, current_step)

pdf_file <- "coloc.pdf"
pdf(file = pdf_file, width = 8, height = 6, onefile = FALSE)
message(sprintf("PDF device opened. Output file: %s", pdf_file))
# Use the fig_region_stack function to generate the plot; check if the function exists
if (!exists("fig_region_stack")) {
  warning("Function fig_region_stack does not exist. Cannot generate colocalization plot!")
} else {
  fig_region_stack(
    data = df_markers_with_z,       # Use the renamed data
    traits = c(eqtlID, outcomeID),    # Set data traits
    corr = temp$corr,                 # Use correlation matrix data
    build = 37,                       # Specify genome build version
    highlights = "rs7292074",        # Optional highlighted loci
    title_center = TRUE               # Center the title
  )
}

dev.off()
message("PDF plot generated and saved.")

close(pb)

save(coloc_result, file = "coloc_result_backup.RData")
message("Colocalization analysis results backed up as 'coloc_result_backup.RData'.")

summary_data <- coloc_result$summary
write.csv(summary_data, file = "summary_result.csv", row.names = TRUE)
message("Summary results saved as 'summary_result.csv'.")

results_data <- coloc_result$results
write.csv(results_data, file = "results_result.csv", row.names = FALSE)
message("Results saved as 'results_result.csv'.")

priors_data <- coloc_result$priors
write.csv(priors_data, file = "priors_result.csv", row.names = TRUE)
message("Priors results saved as 'priors_result.csv'.")

message("All steps completed successfully!")

#Spatial transcriptome analysis
GeneName = "MTFR1"
CancerName_all = c("BRCA")
library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)
library(Matrix)
library(limma)
source("/path/to/Sparkle.R")
Merge_data = data.frame()
for (CancerName in CancerName_all) {
  stRNA = readRDS(paste0("/path/to/ST/",CancerName,".stRNA.RDS"))
  if(GeneName %!in% rownames(stRNA)){next}
  #stRNA = NormalizeData(stRNA)
  x = stRNA@meta.data[,6:ncol(stRNA@meta.data)]
  maxcol = as.data.frame(apply(x, 1, function(t) colnames(x)[which.max(t)]))
  colnames(maxcol) = "CellType"
  #stRNA@meta.data = cbind(stRNA@meta.data,maxcol)
  GeneName_data = getstRNAGeneExp(stRNA,GeneName = GeneName)
  CellType_GeneName_data = getmerge_row(maxcol,GeneName_data)
  CellType_GeneName_data = as.matrix(CellType_GeneName_data)
  rownames(CellType_GeneName_data) = CellType_GeneName_data[,1]
  CellType_GeneName_data = CellType_GeneName_data[,-1,drop=F]
  class(CellType_GeneName_data) = "numeric"
  CellType_GeneName_data = avereps(CellType_GeneName_data)
  CellType_GeneName_data = scale(CellType_GeneName_data)
  CellType_GeneName_data = as.data.frame(CellType_GeneName_data)
  CellType_GeneName_data$Sample = CancerName
  CellType_GeneName_data$CellType = rownames(CellType_GeneName_data)
  rownames(CellType_GeneName_data) = NULL
  Merge_data = rbind(Merge_data,CellType_GeneName_data)
  rm(CellType_GeneName_data,GeneName_data,maxcol,stRNA,x)
}
Merge_data$CellType = ifelse(Merge_data$CellType == "B.Plasma",
                             "PlasmaCells",
                             Merge_data$CellType)
Merge_data[,GeneName] = as.numeric(Merge_data[,GeneName])

for (CancerName in tumors) {
  stRNA = readRDS(paste0(CancerName,".stRNA.RDS"))
  x = stRNA@meta.data[,6:ncol(stRNA@meta.data)]
  maxcol = as.data.frame(apply(x, 1, function(t) colnames(x)[which.max(t)]))
  colnames(maxcol) = "CellType"
  stRNA@meta.data = cbind(stRNA@meta.data,maxcol)
  rm(stRNA,x,maxcol,p2,crop)
}

for (CancerName in tumors) {
  stRNA = readRDS(paste0(CancerName,".stRNA.RDS"))
  x = stRNA@meta.data[,6:ncol(stRNA@meta.data)]
  maxcol = as.data.frame(apply(x, 1, function(t) colnames(x)[which.max(t)]))
  colnames(maxcol) = "CellType"
  stRNA@meta.data = cbind(stRNA@meta.data,maxcol)
  rm(stRNA,x,maxcol,p2,crop)
}

for (CancerName in tumors) {
  stRNA = readRDS(paste0(CancerName,".stRNA.RDS"))
  x = stRNA@meta.data[,6:ncol(stRNA@meta.data)]
  maxcol = as.data.frame(apply(x, 1, function(t) colnames(x)[which.max(t)]))
  colnames(maxcol) = "CellType"
  stRNA@meta.data = cbind(stRNA@meta.data,maxcol)
  rm(stRNA,x,maxcol,p2,crop)
}

for (CancerName in tumors) {
  stRNA = readRDS(paste0(CancerName,".stRNA.RDS"))
  spatial_count = GetAssayData(object = stRNA, assay = "Spatial") %>% .[c(GeneName),] %>% as.matrix()
  colnames(spatial_count) = GeneName
  write.csv(spatial_count,paste0(CancerName,"_",GeneName,".csv"))
  #The cell deconvolution results start from the sixth column.
  spatial_cell = stRNA@meta.data[,c(6:ncol(stRNA@meta.data))] 
  samesample = intersect(rownames(spatial_count),rownames(spatial_cell))
  data = spatial_count[samesample,,drop=F]
  immune = spatial_cell[samesample,,drop=F]
  
  geneCor = data.frame()
  for(cell in colnames(immune)){
    for(gene in colnames(data)){
      x = as.numeric(immune[,cell])
      y = as.numeric(data[,gene])
      corT=cor.test(x, y, method="spearman")
      cor=corT$estimate
      pvalue=corT$p.value
      geneCor = rbind(geneCor, cbind(spec=gene, env=cell, r=cor, p=pvalue))
    }
  }
}

for (CancerName in tumors) {
  stRNA = readRDS(paste0(CancerName,".stRNA.RDS"))
  stRNA$group = ifelse(stRNA@meta.data$TumorCells == 1 ,"Malignant",
                       ifelse(stRNA@meta.data$TumorCells == 0,"Normal","Mixed")
  )
  if(length(unique(stRNA$group)) < 3 | length(stRNA$group[stRNA$group == "Malignant"]) < 30){
    stRNA$group = ifelse(stRNA@meta.data$TumorCells > 0.5 ,"hMal",
                         ifelse(stRNA@meta.data$TumorCells == 0,"nMal","lMal"))
    if(length(stRNA$group[stRNA$group == "lMal"]) < 30 | 
       length(stRNA$group[stRNA$group == "hMal"]) < 30){
      stRNA$group = ifelse(stRNA@meta.data$TumorCells > 0 ,"Mal","nMal")
      data1 = as.data.frame(stRNA@meta.data)
      data2 = GetAssayData(object = stRNA, assay = "Spatial") %>% .[c(GeneName),] %>%
        as.matrix() %>% as.data.frame()
      colnames(data2) = "expression"
      samesample = intersect(rownames(data1),rownames(data2))
      data1 = data1[samesample,,drop=F]
      data2 = data2[samesample,,drop=F]
      tmp = cbind(data1[,"group",drop=F],data2)
      
      p_MiNo = wilcox.test(tmp[which(tmp$group == "Mal"),"expression"],
                           tmp[which(tmp$group == "nMal"),"expression"])$p.value
      p_MiNo =ifelse(p_MiNo < 0.001,"p < 0.001",round(p_MiNo,3))
      p_MiNo
      tmp_summary = tmp %>%  
        group_by(group) %>%  
        summarise(  
          mean_expression = mean(expression, na.rm = TRUE),  
          se_expression = sd(expression, na.rm = TRUE) / sqrt(n()), 
          n = n()   
        )  
      p_values_df = data.frame(  
        Group1 = c("Mal"),  
        Group2 = c("nMal"),  
        p_value = c(p_MiNo)
      )
    }else{
      data1 = as.data.frame(stRNA@meta.data)
      data2 = GetAssayData(object = stRNA, assay = "Spatial") %>% .[c(GeneName),] %>%
        as.matrix() %>% as.data.frame()
      colnames(data2) = "expression"
      samesample = intersect(rownames(data1),rownames(data2))
      data1 = data1[samesample,,drop=F]
      data2 = data2[samesample,,drop=F]
      tmp = cbind(data1[,"group",drop=F],data2)
      
      p_MaMi = wilcox.test(tmp[which(tmp$group == "hMal"),"expression"],
                           tmp[which(tmp$group == "lMal"),"expression"])$p.value
      p_MaMi = ifelse(p_MaMi < 0.001,"p < 0.001",round(p_MaMi,3))
      p_MaMi
      p_MaNo = wilcox.test(tmp[which(tmp$group == "hMal"),"expression"],
                           tmp[which(tmp$group == "nMal"),"expression"])$p.value
      p_MaNo = ifelse(p_MaNo < 0.001,"p < 0.001",round(p_MaNo,3))
      p_MaNo
      p_MiNo = wilcox.test(tmp[which(tmp$group == "lMal"),"expression"],
                           tmp[which(tmp$group == "nMal"),"expression"])$p.value
      p_MiNo = ifelse(p_MiNo < 0.001,"p < 0.001",round(p_MiNo,3))
      p_MiNo
      
      tmp_summary = tmp %>%  
        group_by(group) %>%  
        summarise(  
          mean_expression = mean(expression, na.rm = TRUE),  
          se_expression = sd(expression, na.rm = TRUE) / sqrt(n()),  
          n = n() 
        )  
      
      p_values_df = data.frame(  
        Group1 = c("hMal", "hMal", "lMal"),  
        Group2 = c("lMal", "nMal", "nMal"),  
        p_value = c(p_MaMi, p_MaNo, p_MiNo)  
      ) 
    }
  }else{
    data1 = as.data.frame(stRNA@meta.data)
    data2 = GetAssayData(object = stRNA, assay = "Spatial") %>% .[c(GeneName),] %>%
      as.matrix() %>% as.data.frame()
    colnames(data2) = "expression"
    samesample = intersect(rownames(data1),rownames(data2))
    data1 = data1[samesample,,drop=F]
    data2 = data2[samesample,,drop=F]
    tmp = cbind(data1[,"group",drop=F],data2)
    
    p_MaMi = wilcox.test(tmp[which(tmp$group == "Malignant"),"expression"],
                         tmp[which(tmp$group == "Mixed"),"expression"])$p.value
    p_MaMi = ifelse(p_MaMi < 0.001,"p < 0.001",round(p_MaMi,3))
    p_MaMi
    p_MaNo = wilcox.test(tmp[which(tmp$group == "Malignant"),"expression"],
                         tmp[which(tmp$group == "Normal"),"expression"])$p.value
    p_MaNo = ifelse(p_MaNo < 0.001,"p < 0.001",round(p_MaNo,3))
    p_MaNo
    p_MiNo = wilcox.test(tmp[which(tmp$group == "Mixed"),"expression"],
                         tmp[which(tmp$group == "Normal"),"expression"])$p.value
    p_MiNo = ifelse(p_MiNo < 0.001,"p < 0.001",round(p_MiNo,3))
    p_MiNo
    
    tmp_summary = tmp %>%  
      group_by(group) %>%  
      summarise(  
        mean_expression = mean(expression, na.rm = TRUE),  
        se_expression = sd(expression, na.rm = TRUE) / sqrt(n()),
        n = n() 
      )  
    
    p_values_df = data.frame(  
      Group1 = c("Malignant", "Malignant", "Mixed"),  
      Group2 = c("Mixed", "Normal", "Normal"),  
      p_value = c(p_MaMi, p_MaNo, p_MiNo)  
    ) 
  }
}

for (CancerName in tumors) {
  stRNA = readRDS(paste0(CancerName,".stRNA.RDS"))
  stRNA$group = ifelse(stRNA@meta.data$TumorCells == 1 ,"Malignant",
                       ifelse(stRNA@meta.data$TumorCells == 0,"Normal","Mixed")
  )
  if(length(unique(stRNA$group)) < 3 | length(stRNA$group[stRNA$group == "Malignant"]) < 30){
    stRNA$group = ifelse(stRNA@meta.data$TumorCells > 0.5 ,"hMal",
                         ifelse(stRNA@meta.data$TumorCells == 0,"nMal","lMal"))
    if(length(stRNA$group[stRNA$group == "lMal"]) < 30 | 
       length(stRNA$group[stRNA$group == "hMal"]) < 30){
      stRNA$group = ifelse(stRNA@meta.data$TumorCells > 0 ,"Mal","nMal")
      data1 = as.data.frame(stRNA@meta.data)
      data2 = GetAssayData(object = stRNA, assay = "Spatial") %>% .[c(GeneName),] %>%
        as.matrix() %>% as.data.frame()
      colnames(data2) = "expression"
      samesample = intersect(rownames(data1),rownames(data2))
      data1 = data1[samesample,,drop=F]
      data2 = data2[samesample,,drop=F]
      tmp = cbind(data1[,"group",drop=F],data2)
      
      p_MiNo = wilcox.test(tmp[which(tmp$group == "Mal"),"expression"],
                           tmp[which(tmp$group == "nMal"),"expression"])$p.value
      p_MiNo =ifelse(p_MiNo < 0.001,"p < 0.001",round(p_MiNo,3))
      p_MiNo
      tmp_summary = tmp %>%  
        group_by(group) %>%  
        summarise(  
          mean_expression = mean(expression, na.rm = TRUE),  
          se_expression = sd(expression, na.rm = TRUE) / sqrt(n()), 
          n = n()   
        )  
      p_values_df = data.frame(  
        Group1 = c("Mal"),  
        Group2 = c("nMal"),  
        p_value = c(p_MiNo)
      )
    }else{
      data1 = as.data.frame(stRNA@meta.data)
      data2 = GetAssayData(object = stRNA, assay = "Spatial") %>% .[c(GeneName),] %>%
        as.matrix() %>% as.data.frame()
      colnames(data2) = "expression"
      samesample = intersect(rownames(data1),rownames(data2))
      data1 = data1[samesample,,drop=F]
      data2 = data2[samesample,,drop=F]
      tmp = cbind(data1[,"group",drop=F],data2)
      
      p_MaMi = wilcox.test(tmp[which(tmp$group == "hMal"),"expression"],
                           tmp[which(tmp$group == "lMal"),"expression"])$p.value
      p_MaMi = ifelse(p_MaMi < 0.001,"p < 0.001",round(p_MaMi,3))
      p_MaMi
      p_MaNo = wilcox.test(tmp[which(tmp$group == "hMal"),"expression"],
                           tmp[which(tmp$group == "nMal"),"expression"])$p.value
      p_MaNo = ifelse(p_MaNo < 0.001,"p < 0.001",round(p_MaNo,3))
      p_MaNo
      p_MiNo = wilcox.test(tmp[which(tmp$group == "lMal"),"expression"],
                           tmp[which(tmp$group == "nMal"),"expression"])$p.value
      p_MiNo = ifelse(p_MiNo < 0.001,"p < 0.001",round(p_MiNo,3))
      p_MiNo
      
      tmp_summary = tmp %>%  
        group_by(group) %>%  
        summarise(  
          mean_expression = mean(expression, na.rm = TRUE),  
          se_expression = sd(expression, na.rm = TRUE) / sqrt(n()),  
          n = n() 
        )  
      
      p_values_df = data.frame(  
        Group1 = c("hMal", "hMal", "lMal"),  
        Group2 = c("lMal", "nMal", "nMal"),  
        p_value = c(p_MaMi, p_MaNo, p_MiNo)  
      ) 
    }
  }else{
    data1 = as.data.frame(stRNA@meta.data)
    data2 = GetAssayData(object = stRNA, assay = "Spatial") %>% .[c(GeneName),] %>%
      as.matrix() %>% as.data.frame()
    colnames(data2) = "expression"
    samesample = intersect(rownames(data1),rownames(data2))
    data1 = data1[samesample,,drop=F]
    data2 = data2[samesample,,drop=F]
    tmp = cbind(data1[,"group",drop=F],data2)
    
    p_MaMi = wilcox.test(tmp[which(tmp$group == "Malignant"),"expression"],
                         tmp[which(tmp$group == "Mixed"),"expression"])$p.value
    p_MaMi = ifelse(p_MaMi < 0.001,"p < 0.001",round(p_MaMi,3))
    p_MaMi
    p_MaNo = wilcox.test(tmp[which(tmp$group == "Malignant"),"expression"],
                         tmp[which(tmp$group == "Normal"),"expression"])$p.value
    p_MaNo = ifelse(p_MaNo < 0.001,"p < 0.001",round(p_MaNo,3))
    p_MaNo
    p_MiNo = wilcox.test(tmp[which(tmp$group == "Mixed"),"expression"],
                         tmp[which(tmp$group == "Normal"),"expression"])$p.value
    p_MiNo = ifelse(p_MiNo < 0.001,"p < 0.001",round(p_MiNo,3))
    p_MiNo
    
    tmp_summary = tmp %>%  
      group_by(group) %>%  
      summarise(  
        mean_expression = mean(expression, na.rm = TRUE),  
        se_expression = sd(expression, na.rm = TRUE) / sqrt(n()),
        n = n() 
      )  
    
    p_values_df = data.frame(  
      Group1 = c("Malignant", "Malignant", "Mixed"),  
      Group2 = c("Mixed", "Normal", "Normal"),  
      p_value = c(p_MaMi, p_MaNo, p_MiNo)  
    ) 
  }
}



#Immune correlation analysis
GeneName = "MTFR1"
ImmuneGenesExp = read.table("ImmuneGenes.txt", header=T, sep="\t", check.names=F)
rownames(ImmuneGenesExp) = ImmuneGenesExp[,1]
ImmuneGenesExp = ImmuneGenesExp[,-1]
ImmuneGenesExp = ImmuneGenesExp[which(ImmuneGenesExp$Type == "Tumor"),]
ImmuneGenesExp = ImmuneGenesExp[which(ImmuneGenesExp$CancerType %in% tumors),]
ImmuneGenesExp = as.matrix(ImmuneGenesExp)
GeneNameExp = read.table(paste0("expTime.",GeneName,".txt"), header=T, sep="\t", check.names=F,row.names = 1)
GeneNameExp = GeneNameExp[,GeneName,drop=F]
ImmuneGenes_all = getmerge_row(GeneNameExp,ImmuneGenesExp)
outTab = data.frame()
for (variable in unique(ImmuneGenes_all$CancerType)) {
  ImmuneGenes_all_subset = ImmuneGenes_all[which(ImmuneGenes_all$CancerType == variable),]
  x = as.numeric(ImmuneGenes_all_subset[,GeneName])
  for (othergene in colnames(ImmuneGenes_all_subset)[2:(ncol(ImmuneGenes_all_subset)-2)]) {
    y = as.numeric(ImmuneGenes_all_subset[,othergene])
    corT = cor.test(x,y,method="pearson")
    cor = corT$estimate
    pvalue = corT$p.value
    outTab = rbind(outTab,data.frame(CancerType = variable,ImmuneGene = othergene,cor = cor,pvalue = pvalue))
  }
}
write.csv(outTab,"outTab.csv",row.names = F)

source("Sparkle.R")
immune_data = read.csv("infiltration_estimation_for_tcga_rename.csv", header=T, sep=",", check.names=F, row.names=1)
immune_data = as.matrix(immune_data)
cellname_list = readRDS("infiltration_estimation_for_tcga_rename_cellname_list.RDS")
for (cellname in names(cellname_list)) {
  cellname_subset = cellname_list[[cellname]]
  cor_test_results_rbind = data.frame()
  for (CancerName in tumors) {
    expression_subset_selected = getPanGeneTime(geneName = GeneName)
    expression_subset_selected = expression_subset_selected[which(expression_subset_selected$CancerType == CancerName),]
    expression_subset_selected = expression_subset_selected[,GeneName,drop=F]
    expression_subset_selected = scale(expression_subset_selected, center = TRUE, scale = TRUE)
    expression_subset_selected = as.data.frame(expression_subset_selected)
    cellscore_subset_selected = immune_data[,cellname_subset,drop=F] 
    cellscore_expression_tumor = getmerge_row(expression_subset_selected,cellscore_subset_selected)
    x = cellscore_expression_tumor[,GeneName]
    for (variable in colnames(cellscore_expression_tumor)[2:ncol(cellscore_expression_tumor)]) {
      y = cellscore_expression_tumor[,variable]
      if(length(unique(y))==1){next}
      cor_test = cor.test(as.numeric(x), as.numeric(y), method= "spearman")
      cor_test_results = data.frame(dataset = CancerName,gene = GeneName, immune_cells = variable, cor = cor_test$estimate, p.value = cor_test$p.value)
      cor_test_results$p_value = ifelse(as.numeric(cor_test_results$p.value) >= 0.05,"p >= 0.05","p < 0.05")
      cor_test_results_rbind = rbind(cor_test_results_rbind,cor_test_results)
    }
  }
  write.csv(cor_test_results_rbind,paste0(cellname,".csv"),row.names = F)
}

#Prognostic analysis - Cox analysis
library(dplyr)
library(ezcox)
df <- read.delim("MTFR1_GAPDH_PAN.tsv")[-2]
df2 <- df[c(1,2)]
surve_data <- read.delim("TCGA_survival_data")
surve_data <- surve_data[c(1,3,26:33)]
df2 <- df2 %>%
  dplyr::inner_join(surve_data, by = "sample") 
colnames(df2)[2] <- "values"
sss <- split(df2, df2$cancer.type.abbreviation)
tissues <- names(sss)

plot_pancancer_cox <- function(measure = "OS"){
  all_results <- do.call(rbind,lapply(tissues,function(x){
    sss_can <- sss[[x]]
    unicox_res_genes <- ezcox::ezcox(
      sss_can %>%
        dplyr::select(all_of(c("values", paste0(measure, ".time"), measure))) %>%
        na.omit(),
      covariates = "values",
      time = paste0(measure, ".time"),
      status = measure,
      verbose = FALSE
    )
    unicox_res_genes$cancer <- x
    unicox_res_genes$measure <- measure
    unicox_res_genes[c(13,14,6:11)]
  }))
  all_results <- all_results %>%
    dplyr::mutate(HR_log = log(.data$HR)) %>%
    dplyr::mutate(lower_95_log = log(.data$lower_95)) %>%
    dplyr::mutate(upper_95_log = log(.data$upper_95)) %>%
    dplyr::mutate(Type = ifelse(.data$p.value < 0.05 & .data$HR_log > 0, "Risky", ifelse(.data$p.value < 0.05 & .data$HR_log < 0, "Protective", "NS"))) %>%
    dplyr::mutate(Type = factor(Type, levels = c("NS", "Risky", "Protective")))
  
  ## visualization
  library(ggplot2)
  p <- ggplot2::ggplot(
    data = all_results,
    aes(x = cancer, y = HR_log, ymin = lower_95_log, ymax = upper_95_log, color = Type)
  ) +
    ggplot2::theme_bw() +
    ggtitle(measure)+
    ggplot2::geom_pointrange() +
    ggplot2::coord_flip() + 
    ggplot2::labs(x = "", y = "ln (Hazard Ratio)") +
    ggplot2::theme(
      axis.text.x = element_text(color = "black",angle = 45, hjust = 1),
      axis.text.y = element_text(color = "black"),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      plot.title = element_text(hjust = 0.5, size=10)
    ) +
    ggplot2::scale_color_manual(values = c("grey", "#E31A1C", "#377DB8")) +
    ggplot2::geom_hline(yintercept = c(0), linetype = "dashed")
  p
}

p <- plot_pancancer_cox(measure = "PFI")
p_data <- p$data

library(gridExtra)
library(lemon)
p1 <- plot_pancancer_cox(measure = "OS")
p2 <- plot_pancancer_cox(measure = "DSS")+theme(legend.position='none')
p3 <- plot_pancancer_cox(measure = "DFI")+theme(legend.position='none')
p4 <- plot_pancancer_cox(measure = "PFI")+theme(legend.position='none')

#p_upper <- grid.arrange(p1 + theme(legend.position = 'none'), p2, ncol = 2)  
#p_lower <- grid.arrange(p3 + theme(legend.position = 'none'), p4, ncol = 2)  
#p_combined <- grid.arrange(p_upper, p_lower, ncol = 1)  


#pdf("output.pdf", width = 14, height = 4)  
#grid::grid.draw(p_combined)  
#dev.off()  

legend <- g_legend(p1)
grid.arrange(p1+theme(legend.position='none'), p2,
             ncol = 4, nrow = 1,right=legend)


##KM plot
cutpoint <- 50
x <- "LUAD"
best_cutoff = TRUE
measure = "OS"
legend_pos = "right"
sss_can <- sss[[x]]
if (isTRUE(best_cutoff)) {
  expr2 <- sss_can %>%
    survminer::surv_cutpoint(
      time = paste0(measure, ".time"), event = measure,
      variables = c("values"),
      minprop = 0.25, progressbar = TRUE
    ) %>%
    survminer::surv_categorize(labels = c("Low", "High")) %>%
    data.frame()
  sss_can$group <- expr2$values
}else{
  sss_can <- sss_can %>%
    dplyr::arrange(.data$values) %>%
    dplyr::mutate(per_rank = 100 / nrow(.) * (1:nrow(.)))
  sss_can <- sss_can %>%
    dplyr::mutate(group = dplyr::case_when(
      .data$per_rank > cutpoint ~ "High",
      .data$per_rank <= cutpoint ~ "Low"
    ))       
}
library("survival")
library("survminer")
sss_can[,paste0(measure, ".time")] <- sss_can[,paste0(measure, ".time")]/30
fit <- survfit(Surv(get(paste0(measure, ".time")), get(measure)) ~ group, data = sss_can)
ggsurvplot(fit,
           legend=legend_pos,
           legend.title = "Group",
           xlab = paste0(measure," time (months)"),
           legend.labs = c("High", "Low"),
           pval = TRUE, 
           conf.int = TRUE,
           risk.table = F, 
           surv.median.line = "hv", 
           palette = c("red", "green"))
##########
library("survival")
library("survminer")
surv_plot <- function(data, palette = "aaas", legend_pos = "right",...) {
  fit <- survival::survfit(survival::Surv(time, status) ~ group, data = data)
  p <- survminer::ggsurvplot(fit,
                             data = data, 
                             legend= legend_pos,
                             legend.title = "Group",
                             xlab = paste0(measure," time (months)"),
                             legend.labs = c("High", "Low"),
                             pval = T, 
                             conf.int = TRUE,
                             risk.table = F, 
                             surv.median.line = "hv", 
                             palette = c("red", "green"))
  
  attr(p, "data") <- na.omit(data[, c("time", "status", "group")])
  p
}
Km_plot <- function(tumor = "LUAD",
                    measure = "OS",
                    best_cutoff = TRUE,
                    cutpoint = 50,
                    legend_pos = "right"){
  sss_can <- sss[[tumor]] %>% dplyr::select(c("sample","values",measure,paste0(measure, ".time")))
  colnames(sss_can)[3:4] <- c( "status","time")
  if (isTRUE(best_cutoff)) {
    expr2 <- sss_can %>%
      survminer::surv_cutpoint(
        time = "time", event = "status",
        variables = c("values"),
        minprop = 0.25, progressbar = TRUE
      ) %>%
      survminer::surv_categorize(labels = c("Low", "High")) %>%
      data.frame()
    sss_can$group <- expr2$values
  }else{
    sss_can <- sss_can %>%
      dplyr::arrange(.data$values) %>%
      dplyr::mutate(per_rank = 100 / nrow(.) * (1:nrow(.)))
    sss_can <- sss_can %>%
      dplyr::mutate(group = dplyr::case_when(
        .data$per_rank > cutpoint ~ "High",
        .data$per_rank <= cutpoint ~ "Low"
      ))       
  }
  sss_can[,"time"] <- sss_can[,"time"]/30
  surv_plot(sss_can)
  
}
Km_plot(tumor = "BLCA",legend_pos = c(0.8,0.8))
Km_plot(tumor = "THYM",legend_pos = c(0.8,0.8))
Km_plot(tumor = "BLCA",measure = "DFI",legend_pos =  c(0.9,0.2))


picDir <- 'KMplot/'
if (!dir.exists(picDir)) {
  dir.create(picDir)
}
pic.col<-c("LUAD",
           "LUSC",
           "BRCA",
           "BLCA"
)

for (i in pic.col) {
  print(i)
  p <- Km_plot(tumor = i)
  
  tiff(filename = paste0(picDir, measure,"_",i, '.tiff'), width = 6 ,height = 4,res = 600, units = "in")
  print(p)
  dev.off()
}

#GSEA and GSVA
source("/path/to/Sparkle.R")
data = getRNA("BRCA")
data_tumor = data[,which(substr(colnames(data),14,14) == 0)]
set.seed(18931226)
gseaRes = getlimmadegs_gene_GSEA(data = data_tumor, 
                                 GeneName = "MTFR1", 
                                 DatasetName = "BRCA",
                                 pct = pct, 
                                 gmt = NULL, 
                                 gmtrds = "/mnt/Merge/KEGG_metabolism_nc_rename_gsea.RDS")
gseaRes = as.data.frame(gseaRes)
gseaRes$Dataset = paste0("TCGA_","BRCA")
load(paste0("/path/to/","BRCA",".rda"))
for (DatasetName in names(total_expression_list)[names(total_expr_list)!=paste0("TCGA_","BRCA")]) {
  data = total_expression_list[[DatasetName]]
  clinical = total_clinical_list[[DatasetName]]
  clinical = as.data.frame(clinical)
  rownames(clinical) = clinical[,1]
  clinical = clinical[,-1,drop = FALSE]
  if("Tissue" %in% colnames(clinical)){
    clinical = clinical[which(clinical$Tissue == "Tumor"),,drop = FALSE]
  }
  SameSamples_Tumor = intersect(rownames(clinical),colnames(data))
  data = data[,SameSamples_Tumor]
  gseaRes_pre_rbind = getlimmadegs_gene_GSEA(data = data, 
                                             GeneName = "MTFR1", 
                                             DatasetName = DatasetName,
                                             pct = pct, 
                                             gmt = NULL, 
                                             gmtrds = "/path/to/KEGG_metabolism_nc_rename_gsea.RDS")
  gseaRes_pre_rbind = as.data.frame(gseaRes_pre_rbind)
  gseaRes_pre_rbind$Dataset = DatasetName
  gseaRes = rbind(gseaRes,gseaRes_pre_rbind)
  rm(data)
}
write.csv(gseaRes,"gseaRes.csv",row.names = F)

source("/path/to/Sparkle.R")
customized = getgmt2list("/path/to/CancerSEA.gmt")  
suppressPackageStartupMessages(library(GSVA))
suppressPackageStartupMessages(library(tidyr))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(ggpubr))
load(paste0("/path/to/","BRCA",".rda"))
for (DatasetName in names(total_expr_list)[names(total_expr_list)!=paste0("TCGA_","BRCA")]) {
  data = total_expr_list[[DatasetName]]
  data = as.matrix(data)
  if("MTFR1" %!in% rownames(data)){next}
  if(length(unique(data["MTFR1",])) < (ncol(data)/2)){
    next
  }else{
    clinical = total_clin_list[[DatasetName]]
    clinical = as.data.frame(clinical)
    rownames(clinical) = clinical[,1]
    clinical = clinical[,-1,drop = FALSE]
    if("Tissue" %in% colnames(clinical)){
      clinical = clinical[which(clinical$Tissue == "Tumor"),,drop = FALSE]
    }
    data = data[,rownames(clinical)]
    data_GeneName = data["MTFR1",,drop=F]
    data_GeneName = as.data.frame(data_GeneName)
    data_GeneName = t(data_GeneName)
    data_gsva_zscore = gsva(data, customized, method='zscore', kcdf='Gaussian', abs.ranking=TRUE)
    data_gsva_zscore = as.data.frame(data_gsva_zscore)
    data_gsva_zscore = t(data_gsva_zscore)
    data_gsva_zscore = scale(data_gsva_zscore,center = TRUE, scale = TRUE)
    exp_gsva = getmerge_row(data_GeneName,data_gsva_zscore)
    exp_gsva = as.data.frame(exp_gsva)
    write.csv(exp_gsva,paste0("MTFR1","_","BRCA","_",DatasetName,"_oncosignature_gsva_zscore.csv"))
    colnames(exp_gsva)[1] = "zscore"
    plotdata = gather(exp_gsva, oncogenic, gsva, Angiogenesis:Stemness, factor_key=TRUE)
    myplot = ggplot(data = plotdata, 
                    aes(x = zscore, y = gsva)
    ) + 
      stat_cor(method = "pearson", 
               label.x = -3,
               label.y = -4) +
      facet_wrap(.~oncogenic, nrow = 2)
  }
  rm(data,data_GeneName,data_gsva_zscore,exp_gsva,myplot,plotdata) 
}