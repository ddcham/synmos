#!/usr/bin/env Rscript


library(Seurat)
library(tidyr)
library(ReactomePA)

macro_col <- c("#1f77b4", "#aec7e8", "#ff7f0e", "#ffbb78",
                        "#2ca02c", "#98df8a", "#d62728", "#ff9896",
                        "#9467bd", "#c5b0d5", "#8c564b", "#c49c94",
                        "#e377c2", "#f7b6d2")


barstack_RA <- function(x, cdf,subset, colpal = "Spectral") {
  library(dplyr)
  library(Seurat)
  library(tidyr)
  library(ggplot2)
  library(RColorBrewer)
  # Idents(x) = x$type
  group_names = unique(x$tp)
  # Calculate total numbers for each group
  total_numbers <- data.frame(
    group = group_names,
    count = sapply(group_names, function(group_name) sum(x$tp == group_name))
  )
  print(total_numbers)
  
  ## Only calculate for hashtags that have more than 100 cells to avoid skewing of the data
  total_numbers = total_numbers[which(total_numbers$count > 100),]
  group_names = total_numbers$group
  
  for (group_name in group_names) {
    cluster_counts <- table(droplevels(x$type)[x$tp == group_name])
    total_count <- total_numbers$count[group_name == total_numbers$group]
    cdf[[group_name]] <- as.vector(cluster_counts) / total_count
  }
  
  # Convert to long format
  macro_cluster_long <- cdf %>%
    pivot_longer(cols = -c(type), names_to = "tp", values_to = "value") %>%
    filter(value > 0) %>%
    mutate(group = factor(tp, levels = group_names)) %>% as.data.frame()
  macro_cluster_long$type = factor(macro_cluster_long$type, levels = levels(x$type))
  # Plot bar graph
  p1 = ggplot(macro_cluster_long, aes(fill = type, y = value * 100, x = tp)) + 
    geom_bar(position = "stack", stat = "identity") +
    ylab("Relative Cell Number in percent") + 
    xlab("Timepoints") +
    # theme(axis.text.x=element_blank()) +
    scale_fill_manual(values = colpal)
  return(p1)
}




macros = readRDS(file = "~/Kroenke_scRNAseq/data/fibro_macro_addition/seurat_objects/macrophages_combined_055_24062022.rds")
macros <- RenameIdents(object = macros, "Lining" = "Vsig4+")
DimPlot(macros, label = T ,split.by = "tp")

## Process the synovial fibroblast dataset
day0 <- Read10X(data.dir = "~/Kroenke_scRNAseq/data/muscle_injury/raw_data/day0/outs/filtered_feature_bc_matrix/")
day2 <- Read10X(data.dir = "~/Kroenke_scRNAseq/data/muscle_injury/raw_data/day2_force/outs/filtered_feature_bc_matrix/")
day7 <- Read10X(data.dir = "~/Kroenke_scRNAseq/data/muscle_injury/raw_data/day7_force/outs/filtered_feature_bc_matrix/")



# macros_d0 = read.csv ("~/Kroenke_scRNAseq/data/synovial_RA/GSM3946323_SIA_0_Seurat_count_matrix.txt")
macros_d0 = Read10X (data.dir = "~/recovery/Kroenke_scRNAseq/day0/reanalysed/filtered_feature_bc_matrix/")
macros_d5 = Read10X (data.dir = "~/recovery/Kroenke_scRNAseq/day5/macro_day5/")
macros_d9 = Read10X(data.dir = "~/recovery/Kroenke_scRNAseq/day9/macro_day9/")


macros = list("day0" = macros_d0, "day5" = macros_d5, "day9" = macros_d9) 
fibros = list("day0"= day0,"day2" = day2,"day7" = day7)
  ## Identify the percentage of mitochondrial genes


macros = lapply(macros, function(x,y = 1, n = 0:2) {
  
  x <- CreateSeuratObject(counts = x, project = "syn_fibro")
  x[["percent.mt"]] = PercentageFeatureSet(x, pattern ="^mt-")
  x = subset(x, subset = nFeature_RNA > 350 & percent.mt < 5 & nCount_RNA > 500)
  x <- NormalizeData(x, normalization.method = "LogNormalize", scale.factor = 1e4)
  # x <- SCTransform(x, vars.to.regress = "percent.mt", verbose = FALSE)
  x =  FindVariableFeatures(object = x, mean.function = ExpMean, dispersion.function = LogVMR, mean.cutoff = c(0.0125,4) , dispersion.cutoff = c(0,0.5))
  
})
macros[[1]]$tp = "day0"
macros[[2]]$tp = "day5"
macros[[3]]$tp = "day9"



# ## Downsample to 938
# toRemoveR2 <- colnames(test)[grep("-R2$", colnames(test), perl = T)][sample(1:2430, 2430 - 938)]
# toRemoveR3 <- colnames(test)[grep("-R3$", colnames(test), perl = T)][sample(1:970, 970 - 938)]
 
# ## filter them out:
# test<- test[,!colnames(test) %in% toRemoveR2]
# test<- test[,!colnames(test) %in% toRemoveR3]

## Perform standard seurat downstream processing 
## - consider using dynamic approach to set thresholds !
## - assign timepoint dynamically as well

fibros = lapply(fibros, function(x,y = 1, n = 0:2) {
  
  x <- CreateSeuratObject(counts = x, project = "syn_fibro")
  x[["percent.mt"]] = PercentageFeatureSet(x, pattern ="^mt-")
  x = subset(x, subset = nFeature_RNA > 350 & percent.mt < 10 & nCount_RNA > 500)
  # x <- NormalizeData(x, normalization.method = "LogNormalize", scale.factor = 1e4)
  x <- SCTransform(x, vars.to.regress = "percent.mt", verbose = FALSE)
  x =  FindVariableFeatures(object = x, mean.function = ExpMean, dispersion.function = LogVMR, mean.cutoff = c(0.0125,4) , dispersion.cutoff = c(0,0.5))

})
fibros[[1]]$tp = "day0"
fibros[[2]]$tp = "day2"
fibros[[3]]$tp = "day7"

# NOTE: This process can take a long time for big datasets, comment out for expediency. More
# approximate techniques such as those implemented in ElbowPlot() can be used to reduce
# computation time
# mos <- JackStraw(mos, num.replicate = 200)
# mos <- ScoreJackStraw(mos, dims = 1:20)
# # # 
# # JackStrawPlot(mos, dims = 1:13)
# ElbowPlot(fibro_seurat, ndims = 30)
# ## Clustree Analysis to find out the best approximation for resolution
# # 
x = seq( from = 0.1, to = 0.5, by = 0.05)
mos <- FindClusters(immune.combined, resolution = x)
clustree(mos, prefix = "integrated_snn_res.")

# Read in the expression matrix The first row is a header row, the first column is rownames

# A list of cell cycle markers, from Tirosh et al, 2015, is loaded with Seurat.  We can
# segregate this list into markers of G2/M phase and markers of S phase
s.genes <- firstup(cc.genes$s.genes)
g2m.genes <- firstup(cc.genes$g2m.genes)



## Reso fibros: 0.2 !
## Reso macros_v1: 0.425

  immune.anchors <- FindIntegrationAnchors(object.list = macros, dims = 1:30)
  immune.combined <- IntegrateData(anchorset = immune.anchors, dims = 1:30)
  DefaultAssay(immune.combined) <- "integrated"
    
  
  # Run the standard workflow for visualization and clustering
  # immune.combined <- NormalizeData(immune.combined, verbose = FALSE)
  
  ## Regress out cell cycle genes
  # immune.combined <- CellCycleScoring(immune.combined, s.features = s.genes, g2m.features = g2m.genes, set.ident = TRUE)
  # immune.combined <- ScaleData(immune.combined, vars.to.regress = c("S.Score", "G2M.Score"), features = rownames(immune.combined))
  immune.combined <- ScaleData(immune.combined, verbose = FALSE, vars.to.regress = c("percent.mt"))
  immune.combined <- RunPCA(immune.combined, npcs = 30, verbose = FALSE)
  #     
  # DimHeatmap(immune.combined, dims = 1, cells = 500, balanced = TRUE)
  # DimHeatmap(immune.combined, dims = 15, cells = 500, balanced = TRUE)
  # DimHeatmap(immune.combined, dims = 1:15, cells = 500, balanced = TRUE)
  # t-SNE and Clustering
  immune.combined <- RunUMAP(immune.combined, reduction = "pca", dims = 1:30, return.model = T)
  immune.combined <- FindNeighbors(immune.combined, reduction = "pca", dims = 1:30)
  immune.combined <- FindClusters(immune.combined, resolution = 0.2)
  
  
  # Visualization
  # p1 <- DimPlot(immune.combined, reduction = "umap", group.by = "tp")
  # p2 <- DimPlot(immune.combined, reduction = "umap", label = TRUE) 
  # plot_grid(p1, p2)
  DefaultAssay(immune.combined) = "integrated"
  DimPlot(immune.combined, reduction = "umap", pt.size = 1.5, label = T, split.by = "tp")
  FeaturePlot(immune.combined,features = c("Retnla","Trem2","H2-Aa","Lyve1","Ccl24","Ccl8") ,pt.size =.7, label = T,slot ="data")

## Consolidating results on 07.01.2022 saving fibros at resolution 0.2 and macros at resolution 0.3  
  # saveRDS(fibro, file = "~/Kroenke_scRNAseq/data/fibro_macro_addition/fibroblast_combined_02_14012022.rds")
  # saveRDS(macros_055, file = "~/Kroenke_scRNAseq/data/fibro_macro_addition/macrophages_combined_055_01032022.rds")
  # 
  
# ## Fibroblast Pan Markers
FeaturePlot(fibro,features = c("Cd248","Cd34","Cdh11","Col1a1","Thy1","Pdpn","Fap","Clic5") ,reduction = "umap",pt.size =1, label = T)
VlnPlot(immune.combined,features = c("Cd248","Cd34","Cdh11","Col1a1","Thy1","Pdpn","Fap","Clic5"),  pt.size = 0)
VlnPlot(immune.combined,features = c("Fap","Pdpn","Thy1"),  pt.size = 0)
FeaturePlot(immune.combined,features = c("Thy1","Pdpn","Fap","Clic5") ,reduction = "umap",pt.size =1, label = T, split.by = "tp")

# 
# 
# ## Lining Fibroblast Layer
# FeaturePlot(immune.combined,features = c("Cd55","Clic5","Col22a1","Hbegf","Htra4","Tspan15") ,reduction = "umap",pt.size =1, label = T)
# VlnPlot(immune.combined,features = c("Cd55","Clic5","Col22a1","Hbegf","Htra4","Tspan15"), pt.size = 0 )
# 
# FeaturePlot(immune.combined,features = c("Pecam1") ,reduction = "umap",pt.size =1, label = T)
# 
# ## Osteoblast Markers
# FeaturePlot(immune.combined,features = c("Alpl","Bglap","Bglap2","Omd","Runx2","Sp7","Ostn") ,reduction = "umap",pt.size =1, label = T)
# VlnPlot(immune.combined,features = c("Alpl","Bglap","Bglap2","Omd","Runx2","Sp7","Ostn"),  pt.size = 0)
# 
# ## Chondrocyte Markers
# FeaturePlot(immune.combined,features = c("Cd14","Chad","Chadl","Cilp","Sox9","Matn3","Clu") ,reduction = "umap",pt.size =1, label = T)
# VlnPlot(immune.combined,features = c("Cd14","Chad","Chadl","Cilp","Sox9","Matn3","Clu"),  pt.size = 0)
# 
# ## Vascular cell markers
# FeaturePlot(immune.combined,features = c("Cdh5","Emcn","Pecam1") ,reduction = "umap",pt.size =1, label = T)
# VlnPlot(immune.combined,features = c("Cdh5","Emcn","Pecam1"),  pt.size = 0)
# 
# ## Pericyte markers
# FeaturePlot(immune.combined,features = c("Acta2","Des","Flt1","Mcam","Notch3","Rgs5") ,reduction = "umap",pt.size =1, label = T)
# VlnPlot(immune.combined,features = c("Acta2","Des","Flt1","Mcam","Notch3","Rgs5"),  pt.size = 0)
# 
# ## Muscle Markers
# FeaturePlot(immune.combined,features = c("Actn3","Aldoa","Tnnt3") ,reduction = "umap",pt.size =1, label = T)
# VlnPlot(immune.combined,features = c("Actn3","Aldoa","Tnnt3"),  pt.size = 0)
# 
# # Erythrocyte Markers
# FeaturePlot(immune.combined,features = c("H2-Aa","H2-Ab1") ,reduction = "umap",pt.size =1, label = T)
# VlnPlot(immune.combined,features = c("H2-Aa","H2-Ab1"),  pt.size = 0)
# 
# ## Cell cycle Markers
# FeaturePlot(immune.combined,features = c("Cdk1","Cenpa","Top2a","Mki67") ,reduction = "umap",pt.size =1, label = T)
# VlnPlot(immune.combined,features = c("Cdk1","Cenpa","Top2a","Mki67"),  pt.size = 0)
# 
# 
# ## Macrophage synovial markers
FeaturePlot(immune.combined,features = c("Aqp1","Acp5","Retnla","H2-Aa","Cx3cr1","Stmn1") ,reduction = "umap",pt.size =1, label = T, split.by = "tp")
# VlnPlot(macros_seurat,features = c("Il1b","Mki67","Lyve1","H2-Aa","Cx3cr1"),  pt.size = 0)
# 
# macros_seurat = immune.combined
# fibro_seurat = immune.combined

## Switch to RNA assay for DE analysis
## As a general rule, we always recommend performing
# DE on originally measured values - instead of on batch-corrected, imputed, etc. values.
# This ensures that the measurements that enter the DE test are indeed independent from each other
#  which is a requirement of any statistical DE test.


DefaultAssay(firbo) = "RNA"
DefaultAssay(fibro_seurat) = "RNA"

human = useMart("ensembl", dataset = "hsapiens_gene_ensembl")
mouse = useMart("ensembl", dataset = "mmusculus_gene_ensembl")

convertMouseGeneList <- function(x){
  genesV2 = getLDS(attributes=c("external_gene_name"),
                   filters="external_gene_name", values=x, mart= mouse,
                   attributesL=c("external_gene_name"), martL= human)
  humanx <- unique(genesV2[, 2])
  return(humanx)
}



## Perform DE analysis for each cluster independent of time point 

## Approach 1: Split up dataset into 1 Seurat object for each timepoint manually
# Run FindAllMarkers on combined object but use select for each timepoint
fibro_markers = FindAllMarkers(fibro_2, logfc.threshold = 0.25, test.use = "wilcox", min.pct = 0.1)
macro_markers_055 = FindAllMarkers(macros_055, logfc.threshold = 0.25, test.use = "wilcox", min.pct = 0.1)



# temp = fibro_markers[which(fibro_markers$p_val_adj >0),]
temp = macro_markers
temp = as.data.frame(temp %>% group_by(cluster) %>% slice(c(1:5)))
temp

fibro_markers[which(fibro_markers$cluster == 0),] %>% head(25)
macro_markers[which(macro_markers$cluster == "Relma"),] %>% head(25)


top_5_macromarkers =  as.data.frame(fibro_markers %>% group_by(cluster) %>% slice_head(n = 5))
top_8_macromarkers =  as.data.frame(macro_markers_055 %>% group_by(cluster) %>% slice_head(n = 8))
top_15_macromarkers =  as.data.frame(fibro_markers %>% group_by(cluster) %>% slice_head(n = 15))
top_15_macromarkers$num = rep(1:15,length(unique(top_15_macromarkers$cluster)))
top_15_macromarkers_long = spread(top_15_macromarkers[c("num","cluster","gene")], key = cluster, value = gene)
write.table(top_15_macromarkers_long, file = "~/Kroenke_scRNAseq/data/fibro_macro_addition/top15_fibromarkers_long.txt", sep = "\t",
            row.names = TRUE, col.names = NA)



markers_check = c("Clec3b","Cd34","Tnfaip6","Cxcl5","C4b","Fbln7","Clu","Chad","Alpl","Bglap","Cdh5","Emcn","Clic5","Col22a1","Inmt","Gata6","Ccl11","Hmcn2","Acta2","Notch3","Spock2","Sema3d","Mpz","Gypa","H2-Aa","H2-Ab1","Actn3","Tnnt3")
markers_check = c("Pi16","Cd34","Tnfaip6","Cxcl5","C4b","Fbln7","Clu","Chad","Alpl","Bglap","Cdh5","Emcn","Clic5","Col22a1","Inmt","Gata6","Ccl11","Hmcn2","Acta2","Notch3","Spock2","Sema3d","Mpz","Gypa","H2-Aa","H2-Ab1","Actn3","Tnnt3")

markers_check_macro = c("Pf4","Cd74","Aqp1","Fxyd2","Sparc","Vsig4","Spp1","Arg1","Plac8","Il1b","Acp5","Ctsk","Ifitm1","Ccr7","Stmn1","Birc5","Gzma","Gzmb","Dcn","Col1a2","Camp","Ngp","Gata2","Il6")


# VlnPlot(fibro_2, features = fibro_markers$gene[which(fibro_markers$cluster == 0)] %>% head(25) , split.by = "tp" )

markers_subset = macro_markers[0,]
for (i in 0:length(unique(macro_markers$cluster))-1){
  print(i)
  markers_subset[i+i+1,] = macro_markers[which(macro_markers$cluster == i & macro_markers$gene == markers_check_macro[(i+i+1)]) ,]
  markers_subset[i+i+2,] = macro_markers[which(macro_markers$cluster == i & macro_markers$gene == markers_check_macro[(i+i+2)]) ,]
  
}


# DotPlot(fibro_2, features = c("Clec3b","Cd34","Tnfaip6","Inhba","C4b","Fbln7","Sfrp2","Col11a1","Alpl","Bglap","Cdh5","Emcn","Clic5","Col22a1","Acta2","Notch3","Sox6","Cilp","H2-Aa","H2-Ab1","Actn3","Tnnt3"))
# DotPlot(fibro_2, features = c("Clec3b","Cd34","Tnfaip6","Cxcl5","C4b","Fbln7","Clu","Chad","Alpl","Bglap","Cdh5","Emcn","Clic5","Col22a1","Inmt","Gata6","Ccl11","Acta2","Notch3","Spock2","Sema3d","Mpz","Gypa","H2-Aa","H2-Ab1","Actn3","Tnnt3"))

# DotPlot(macros_3, features = c("Lyve1","Fxyd2","Cd74","H2-Aa","Hexb","Vsig4","Il1rn","Arg1","Il1b","Plac8","Acp5","Mmp9","Stmn1","Birc5","Ifitm1","Ccr7","Ccl5","Gzma","Dcn","Col1a2","S100a9","Camp","Hdc","Il6"))

## Figure showing the expression of the top2 Genes for each Cluster in all cells (HEATMAP)

roworder = fibro_2@meta.data 
roworder$cell_id = rownames(roworder)
ha_cluster = ha = HeatmapAnnotation(
  
  cluster = roworder$type, col = list(cluster = c("F3" = "red","F2"="green","F4"="blue","Chondrocytes"="violet","Osteoblasts"="yellow","Vascular Cells" ="black","F5 (lining)"="limegreen","F1"="brown","CCL11+"="black","Pericytes"="orange","Unknown"="gold","Erys neuronal?"="turquoise","Erythrocytes" = "orangered","Muscle Cells"= "deeppink")),
  annotation_legend_param = list(cluster = list(title = "Cluster"))
  )
# roworder = sort(as.data.frame(roworder %>% group_by(seurat_clusters) %>% select (cell_id) %>% filter(grepl("_1",cell_id))))
roworder = sort(as.data.frame(roworder %>% group_by(seurat_clusters) %>% select (cell_id)))
# roworder = sort(factor(roworder %>% group_by(seurat_clusters) %>% select (cell_id)),levels= macrophage_cluster$type)
ha_cluster@anno_list$cluster@color_mapping@levels = fibroblast_cluster$type
mat_cluster = as.data.frame(fibro_2@assays$RNA@data[top_5_macromarkers$gene,])
# mat_cluster = mat_cluster[,roworder$cell_id]
# colnames(mat_cluster) = roworder$seurat_clusters



map1 = Heatmap(  mat_cluster,
                 row_title = "Top Genes",
                 name = "Relative Expression",
                 show_heatmap_legend = T,
                 # column_title =  paste0("Cluster ", map1),
                 column_title_gp = gpar(fontsize = 8),
                 column_title_rot = 90,
                 row_names_max_width = unit(200, "mm"),
                 show_row_names = T,
                 #right_annotation = hr,
                 top_annotation = ha_cluster,
                 column_order = as.numeric(rownames(roworder)),  ## PLACEHOLDER -> IMPLEMENT SORTING BY PVALUE OR SMTH
                 row_names_gp = gpar(fontsize = 8),
                 # bottom_annotation = ha,
                 cluster_columns =  F,
                 cluster_rows = F,
                 # col = col_fun,
                 col = colorRamp2(c(-1,2.5,5), c("#030003","#d61ad4","#f1f40f")),
                 show_column_names = F,
                 show_column_dend = F,
                 show_row_dend = F,
                 column_gap = unit(1, "mm"),
                 border = T,
                 use_raster = F
)

map1




fibro_markers[which(fibro_markers$cluster == 0),] %>% head(25)
macro_markers[which(macro_markers$cluster == 0),] %>% head(25)

markers_check = c("Lyve1","Fxyd2","Cd74","H2-Aa","Sparc","Vsig4","Arg1","Spp1","Il1b","Plac8","Acp5","Mmp9","Stmn1","Birc5","Ifitm1","Ccr7","Ccl5","Il2rb","Col1a2","Dcn","S100a9","Retnlg","Hdc","Il6")



# VlnPlot(fibro_2, features = fibro_markers$gene[which(fibro_markers$cluster == 0)] %>% head(25) , split.by = "tp" )

markers_subset = macro_markers[0,]
for (i in 0:length(unique(macro_markers$cluster))-1){
  markers_subset[i+i+1,] = macro_markers[which(macro_markers$cluster == i & macro_markers$gene == markers_check[(i+i+1)]) ,]
  markers_subset[i+i+2,] = macro_markers[which(macro_markers$cluster == i & macro_markers$gene == markers_check[(i+i+2)]) ,]
  
}


# DotPlot(fibro_2, features = c("Clec3b","Cd34","Tnfaip6","Inhba","C4b","Fbln7","Sfrp2","Col11a1","Alpl","Bglap","Cdh5","Emcn","Clic5","Col22a1","Acta2","Notch3","Sox6","Cilp","H2-Aa","H2-Ab1","Actn3","Tnnt3"))
# DotPlot(fibro_2, features = c("Clec3b","Cd34","Tnfaip6","Cxcl5","C4b","Fbln7","Clu","Chad","Alpl","Bglap","Cdh5","Emcn","Clic5","Col22a1","Inmt","Gata6","Ccl11","Acta2","Notch3","Spock2","Sema3d","Mpz","Gypa","H2-Aa","H2-Ab1","Actn3","Tnnt3"))

# DotPlot(macros_3, features = c("Lyve1","Fxyd2","Cd74","H2-Aa","Hexb","Vsig4","Il1rn","Arg1","Il1b","Plac8","Acp5","Mmp9","Stmn1","Birc5","Ifitm1","Ccr7","Ccl5","Gzma","Dcn","Col1a2","S100a9","Camp","Hdc","Il6"))

## Figure showing the expression of the top2 Genes for each Cluster in all cells (HEATMAP)

roworder = macros_3@meta.data 
roworder$cell_id = rownames(roworder)
ha_cluster = ha = HeatmapAnnotation(
  cluster = roworder$seurat_clusters, col = list(cluster = c("0" = "red","1"="green","2"="blue","3"="violet","4"="yellow","5" ="black","6"="limegreen","7"="brown","8"="black","9"="orange","10"="gold","11"="turquoise"))
)
# roworder = sort(as.data.frame(roworder %>% group_by(seurat_clusters) %>% select (cell_id) %>% filter(grepl("_1",cell_id))))
roworder = sort(as.data.frame(roworder %>% group_by(seurat_clusters) %>% select (cell_id)))

mat_cluster = as.data.frame(macros_3@assays$RNA@data[markers_subset$gene,])
# mat_cluster = mat_cluster[,roworder$cell_id]
# colnames(mat_cluster) = roworder$seurat_clusters



map1 = Heatmap(  mat_cluster,
                 row_title = "Top Genes",
                 show_heatmap_legend = T,
                 # column_title =  paste0("Cluster ", map1),
                 column_title_gp = gpar(fontsize = 8),
                 column_title_rot = 90,
                 row_names_max_width = unit(200, "mm"),
                 show_row_names = T,
                 #right_annotation = hr,
                 top_annotation = ha_cluster,
                 column_order = as.numeric(rownames(roworder)),  ## PLACEHOLDER -> IMPLEMENT SORTING BY PVALUE OR SMTH
                 row_names_gp = gpar(fontsize = 8),
                 # bottom_annotation = ha,
                 cluster_columns =  F,
                 cluster_rows = F,
                 col = col_fun,
                 show_column_names = F,
                 show_column_dend = F,
                 show_row_dend = F,
                 column_gap = unit(1, "mm"),
                 border = T,
                 use_raster = F
)




## Cluster 13 seems to be and outlier cluster with very little cells also non present in day0 (artifact?)
## remove clusters not seen in all timepoints to not mess up pipeline --> Temporary --> IMPLEMENT FIX!
# unneccessary if you track cluster names

# fibro_seurat_sub = subset(x = fibro_seurat, idents = c(11,12,13), invert = T)

## First split the seurat object into a list of objects for each timepoint
macros = SplitObject (macros_0425, split.by = "tp")
macros = list(day0 = macros[[1]],day5 = macros[[2]], day9 = macros[[3]])


fibro = SplitObject (muscle_combined, split.by = "day0")
fibro = list(day0 = fibro[[1]],day2 = fibro[[2]], day7 = fibro[[3]])
## Find markers for all clusters individually
## Then add another column of average expression for the marker found averaged across cells in the cluster

macros = lapply(fibro, function(n) {
    mark = FindAllMarkers(n, logfc.threshold = 0.25, test.use = "wilcox", min.pct = 0.1)
    expression = mark$cluster
    names(expression) = mark$gene
    
    exp = AverageExpression(n,features = unique(mark$gene), assay = "RNA", slot = "data" )
    exp = exp$RNA
    
    mark$expression = NA
    
    ## Call Average Expression once for all genes belonging to one cluster 
    # Fill column of expression by querying Average expression matrix with gene name and cluster id
    for (i in 1:length(rownames(mark))){
      mark$expression[i] = exp[mark$gene[i],mark$cluster[i]]
    }
    
    # PEA with REACTOME has better coverage for human genes -> conversion from mouse genes to human
    ## Convert mouse HGNC symbols to human (quick and dirty)
    mark$humgene = toupper(mark$gene)
   
    
    ## Convert human gene symbols to ENTREZ ID for REACTOME PEA
    mark$entrez <- mapIds(org.Hs.eg.db,
                          keys= mark$humgene,
                          column="ENTREZID",
                          keytype="SYMBOL",
                          multiVals="first")
    
    mark = mark[complete.cases(mark$entrez),]
    
    
    hmaps = split(mark, mark$cluster)
    # return(hmaps)
    ## Remove list empty list elements  (probably due to low cell number) by checking whether unlisted element is empty
    ## -> Alternatively  remove clusters with less than ~10 cells prior to pipeline
    hmaps[sapply(hmaps, function(x){  is_empty(unlist(x))  })] <- NULL
    # return(hmaps)
    # n = path
    # return(hmaps)
    # Since PEA was done individually for RNAseq clusters expression values for only one column are always present for any given row
    # remove rows with 0 expression across all queried clusters

    names(hmaps) = paste0("Cluster_",names(hmaps))
    # Ids = path[c("ID","Description","p.adjust")]
    #
    ## HERE: Make distinction between gene lists from different clusters
    
    

    hmaps = lapply(hmaps, function(map) {
      ## PEA individually for clusters
      ## Perform PEA with REACTOME 
      x = enrichPathway(gene = map$entrez, pvalueCutoff = 0.05,  readable = F, organism = "human")
      y = enrichPathway(gene = map$entrez, pvalueCutoff = 0.05,  readable = T, organism = "human")
      
      

      x = as.data.frame(x)
      y = as.data.frame(y)
      
      ## names add the clusternumber to them -> remove 
      names(x) = str_remove(names(x),pattern = "Cluster[0-9]+.")
      names(y) = str_remove(names(y),pattern = "Cluster[0-9]+.")
      
      # If PEA outputs empty dataframe return null to be removed later with sapply
      print(length(rownames(x)))
      
      if (length(rownames(x)) <=0 ){return(NULL)}
      path = x
      path2 = y
      
      path2 = path2 %>% separate_rows(geneID,sep = "/")
      path2 = as.data.frame(path2)
      
      path = path %>% separate_rows(geneID,sep = "/")
      path = as.data.frame(path)
      path$geneID_name = path2$geneID
      
      
      
      
      path$geneID_name
      path = merge(path,map, all.x = T, by.x = "geneID_name",by.y = "humgene") 
      
      map = reshape2::dcast(path,Description ~ gene, value.var = "expression", fun.aggregate = mean)
      map[is.na(map)] <- 0
      
      map = makerownames(map,"Description")
      map = merge(map,unique(Ids), by.x = "row.names",by.y ="Description", all.x = T ,all.y = F)
      # n = n[which(n$ID %in% sigpathways_immu$Reactome_ID),]
      map = makerownames(map,"Row.names")
      # Temporary: Remove last column of data frame --> Reactome IDs
      # pval[[i-10]] = n %>% select("p.adjust","BgRatio1")
      map = map[rownames(map) %in% sigpathways$Description, ]
      map = map[-ncol(map)]
      map = map[-ncol(map)]
      # print (map)
      if(0 %in% colSums(map)){
        # print(map[which(colSums(map) == 0)])
        map = map[,-which(colSums(map)== 0)]
      }
      
      return(map)

      
    })
    
    # Make Sure PEA has output a full dataframe, empty ones are marked with NULL and are removed
    hmaps[sapply(hmaps, function(x){  is_empty(unlist(x))  })] <- NULL
    
    ## Loop over all heatmaps and generate new rows for each unique pathway
    unique_pathways = c()
    for (element in hmaps) {
      unique_pathways = c(unique_pathways, rownames(element))
      
    }
    unique_pathways = unique(unique_pathways)
    # return("here")
    # Define Notin Operator
    `%notin%` <- Negate(`%in%`)
    

    
    hmaps = lapply(names(hmaps),y = hmaps, function(map1,y) {
        for (i in 1:length(unique_pathways)){

          if (unique_pathways[i] %notin% rownames(y[[map1]])){
            dataf = y[[map1]][1,]
            dataf[1,] = 0
            # print(unique_pathways[i])
            rownames(dataf) = unique_pathways[i]
            y[[map1]][length(rownames(y[[map1]]))+1 , ] = dataf
          }
         }
      
      ## Order the rows for each heatmap the same way according to unique pathways!!
      # fibro[[1]][[2]][match(unique_pathways, rownames(fibro[[1]][[2]])),]
      
      y[[map1]] = y[[map1]][match(unique_pathways, rownames(y[[map1]])),]
      
      
      # return(y[[map1]])
      
      
      
      map1 = Heatmap(  y[[map1]][rownames(y[[map1]]), ],
                       row_title = "PEA",
                       show_heatmap_legend = F,
                       column_title =  paste0("Cluster ", map1),
                       column_title_gp = gpar(fontsize = 8),
                       column_title_rot = 90,
                       row_names_max_width = unit(200, "mm"),
                       show_row_names = T,
                       #right_annotation = hr,
                       row_order = unique_pathways,  ## PLACEHOLDER -> IMPLEMENT SORTING BY PVALUE OR SMTH
                       row_names_gp = gpar(fontsize = 8),
                       # bottom_annotation = ha,
                       cluster_columns =  T,
                       cluster_rows = F,
                       col = col_fun,
                       show_column_names = F,
                       show_column_dend = T,
                       show_row_dend = F,
                       column_gap = unit(1, "mm"),
                       border = T
      )

      return(map1)

    })

    
    
    
    
    
    return(hmaps)
    
    # path = reshape2::dcast(path,Description ~ gene, value.var = "expression", fun.aggregate = mean)
    # path[is.na(path)] <- 0
    # 
    # 
    # # head(n)
    # path = makerownames(path,"Description")
    # path = merge(path,unique(Ids), by.x = "row.names",by.y ="Description", all.x = T ,all.y = F)
    # # n = n[which(n$ID %in% sigpathways_immu$Reactome_ID),]
    # path = makerownames(path,"Row.names")
    # # Temporary: Remove last column of data frame --> Reactome IDs
    # # pval[[i-10]] = n %>% select("p.adjust","BgRatio1")
    # 
    # path = path[-ncol(path)]
    # path = path[-ncol(path)]
    
    # return(path)
    
    
})

fibro[[1]][[1]] + fibro[[1]][[2]]+ fibro[[1]][[3]]+ fibro[[1]][[4]] +fibro[[1]][[5]]+ fibro[[1]][[6]] +fibro[[1]][[7]] + fibro[[1]][[8]]+ fibro[[1]][[9]]+ fibro[[1]][[10]] +fibro[[1]][[11]]+ fibro[[1]][[12]]
fibro[[1]][[1]] + fibro[[1]][[3]]
fibro[[1]][[1]] + fibro[[1]][[2]] + fibro[[1]][[3]] + fibro[[1]][[4]] + fibro[[1]][[5]] + fibro[[1]][[6]] + fibro[[1]][[7]] + fibro[[1]][[8]]

macros[[1]][[1]] + macros[[1]][[2]]+ macros[[1]][[3]]+ macros[[1]][[4]] +macros[[1]][[5]]+ macros[[1]][[6]] +macros[[1]][[7]] + macros[[1]][[8]] +macros[[1]][[9]] +macros[[1]][[10]] +macros[[1]][[11]] +macros[[1]][[12]] +macros[[1]][[13]]
macros[[2]][[1]] + macros[[2]][[2]]+ macros[[2]][[3]]+ macros[[2]][[4]] +macros[[2]][[5]]+ macros[[2]][[6]] +macros[[2]][[7]] + macros[[2]][[8]] + macros[[2]][[9]] +macros[[2]][[10]] +macros[[2]][[11]] +macros[[2]][[12]] +macros[[2]][[13]]
macros[[3]][[1]] + macros[[3]][[2]]+ macros[[3]][[3]]+ macros[[3]][[4]] +macros[[3]][[5]]+ macros[[3]][[6]] +macros[[3]][[7]] + macros[[3]][[8]] + macros[[3]][[9]]

macros[[1]][[1]] + macros[[1]][[2]]+ macros[[1]][[3]] +macros[[1]][[4]]
macros[[2]][[1]] + macros[[2]][[2]]+ macros[[2]][[3]] +macros[[2]][[4]] + macros[[2]][[5]]
macros[[3]][[1]] + macros[[3]][[2]]+ macros[[3]][[3]] +macros[[3]][[4]] + macros[[3]][[5]]


lgd = Legend(col_fun = col_fun, title = "log(Expression)", at = c(0,1,2,3,4), direction = "vertical",legend_width = unit(2, "cm"))
draw(lgd, x = unit(0.91, "npc"), y = unit(0.5, "npc")) 

sum(fibro[[1]])


# ha = columnAnnotation(foo = anno_mark(at = c(1,4,15,ncol(merge_df)), labels = labels))
# hr = rowAnnotation(
  # pvalueday0 = anno_simple(sorti$pvalue_day0, col = col_fun2),
  # pvalueday2 = anno_simple(sorti$pvalue_day2, col = col_fun2),
  # pvalueday7 = anno_simple(sorti$pvalue_day7, col = col_fun2),
  # annotation_name_side = "top")
# lgd_pvalue = Legend(title = "p-value", col_fun = col_fun2, at = c(0, 4, 8, 12), 
#                     labels = c("1", "1e-4", "1e-8", "1e-12"), direction = "horizontal",legend_width = unit(2, "cm"))
# 
# pd = packLegend(lgd, lgd_pvalue, direction = "horizontal")


col_fun = colorRamp2(c(0, 0.001, 3), c("white", "grey", "red"))
# col_fun2 = colorRamp2(c(0, 3, 8), c("grey", "orange", "red"))


ht_conc1 = Heatmap(  fibro[[1]][rownames(fibro[[1]]) %in% sigpathways_immu_ext_signal_dev$Description, ],
                    row_title = "PEA",
                    show_heatmap_legend = F,
                    row_names_max_width = unit(200, "mm"),
                    show_row_names = T,
                    #right_annotation = hr,
                    #row_order = rownames(sorti),
                    row_names_gp = gpar(fontsize = 8),
                    # bottom_annotation = ha,
                    cluster_columns =  T,
                    cluster_rows = T,
                    col = col_fun,
                    show_column_names = T,
                    show_column_dend = T,
                    show_row_dend = F,
                    column_gap = unit(1, "mm"),
                    border = T
)
ht_conc1



Heatmap(  fibro[[1]][[1]],
          row_title = "PEA",
          show_heatmap_legend = F,
          # column_title =  paste0("Cluster ", map1),
          row_names_max_width = unit(200, "mm"),
          show_row_names = T,
          #right_annotation = hr,
          column_names_gp = gpar(fontsize = 8),
          row_order = factor(unique_pathways),  ## PLACEHOLDER -> IMPLEMENT SORTING BY PVALUE OR SMTH
          row_names_gp = gpar(fontsize = 8),
          # bottom_annotation = ha,
          cluster_columns =  T,
          cluster_rows = F,
          col = col_fun,
          show_column_names = T,
          show_column_dend = T,
          show_row_dend = F,
          column_gap = unit(1, "mm"),
          border = T
) +
  Heatmap(  fibro[[1]][[2]],
            row_title = "PEA",
            show_heatmap_legend = F,
            # column_title =  paste0("Cluster ", map1),
            row_names_max_width = unit(200, "mm"),
            show_row_names = T,
            #right_annotation = hr,
            row_order = factor(unique_pathways),  ## PLACEHOLDER -> IMPLEMENT SORTING BY PVALUE OR SMTH
            row_names_gp = gpar(fontsize = 8),
            
            # bottom_annotation = ha,
            cluster_columns =  T,
            cluster_rows = F,
            col = col_fun,
            show_column_names = F,
            show_column_dend = T,
            show_row_dend = F,
            column_gap = unit(1, "mm"),
            border = T
  ) 
  Heatmap(  fibro[[1]][[3]],
            row_title = "PEA",
            show_heatmap_legend = F,
            # column_title =  paste0("Cluster ", map1),
            row_names_max_width = unit(200, "mm"),
            show_row_names = T,
            #right_annotation = hr,
            row_order = order(unique_pathways),  ## PLACEHOLDER -> IMPLEMENT SORTING BY PVALUE OR SMTH
            row_names_gp = gpar(fontsize = 8),
            # bottom_annotation = ha,
            cluster_columns =  T,
            cluster_rows = F,
            col = col_fun,
            show_column_names = F,
            show_column_dend = T,
            show_row_dend = F,
            column_gap = unit(1, "mm"),
            border = T
  ) +
  Heatmap(  fibro[[1]][[4]],
            row_title = "PEA",
            show_heatmap_legend = F,
            # column_title =  paste0("Cluster ", map1),
            row_names_max_width = unit(200, "mm"),
            show_row_names = T,
            #right_annotation = hr,
            row_order = order(unique_pathways),  ## PLACEHOLDER -> IMPLEMENT SORTING BY PVALUE OR SMTH
            row_names_gp = gpar(fontsize = 8),
            # bottom_annotation = ha,
            cluster_columns =  T,
            cluster_rows = F,
            col = col_fun,
            show_column_names = F,
            show_column_dend = T,
            show_row_dend = F,
            column_gap = unit(1, "mm"),
            border = T
  )


unique_pathways = c()
for (element in fibro[[1]]) {
  unique_pathways = c(unique_pathways, rownames(element))
  
}
unique_pathways = unique(unique_pathways)


## Dotplot for multiple timepoints

levels(Idents(combFibros))
DotPlot(combFibros %>% subset(idents = levels(Idents(combFibros)) ), features = c("Pdpn","Plxna4","Sema3a") %>% rev(), split.by = "tp", cols =c("lightgrey","blue","red"),dot.scale = 10) + RotatedAxis()
DotPlot(combFibros, features =c("Pdpn","Plxna4","Sema3a"), cols  = c("red","black","blue"),split.by = "tp")


# make a new assay with the splited genes expression
Sema3a.d0 <- combFibros[['RNA']]@data["Sema3a",]* (combFibros$tp == "day0")
Sema3a.d5 <- combFibros[['RNA']]@data["Sema3a",]* (combFibros$tp == "day5")
Sema3a.d9 = combFibros[['RNA']]@data["Sema3a",] * (combFibros$tp == "day9")


combFibros[['NEW']] <- CreateAssayObject(data = rbind(Sema3a.d0, Sema3a.d5,Sema3a.d9))
DefaultAssay(combFibros) <- "NEW"
p2 <- DotPlot(combFibros, features = c("Sema3a.d0","Sema3a.d5","Sema3a.d9")) 
p2


## Function to check receptor ligand pairs in single cell data
## USAGE: fibros = combined fibroblast seurat object
##        macros = combined macrophage seurat object
##        ligand = Name of ligand gene
##        receptor = Name of receptor gene
show_ligand_pair = function(fibros, macros, ligand, receptor ){
  
  list_names_f = c(paste0("f",ligand,".d0"),paste0("f",receptor,".d0"),paste0("f",ligand,".d5"),paste0("f",receptor,".d5"),paste0("f",ligand,".d9"),paste0("f",receptor,".d9"))
  fibro_list = list( fibros[['RNA']]@data[ligand,]* (fibros$tp == "day0"), 
                     fibros[['RNA']]@data[receptor,]* (fibros$tp == "day0"),
                     fibros[['RNA']]@data[ligand,]* (fibros$tp == "day5"),
                     fibros[['RNA']]@data[receptor,]* (fibros$tp == "day5"),
                     fibros[['RNA']]@data[ligand,]* (fibros$tp == "day9"),
                     fibros[['RNA']]@data[receptor,]* (fibros$tp == "day9")
                    )
  names(fibro_list) = list_names_f
  fibros[['NEW']] <- CreateAssayObject(data =  do.call(rbind,fibro_list))
  DefaultAssay(fibros) <- "NEW"
  p1 <- DotPlot(fibros, features = list_names_f) 

  
   list_names_m = c(paste0("m",ligand,".d0"),paste0("m",receptor,".d0"),paste0("m",ligand,".d5"),paste0("m",receptor,".d5"),paste0("m",ligand,".d9"),paste0("m",receptor,".d9"))
   macro_list = list( macros[['RNA']]@data[ligand,]* (macros$tp == "day0"),
                      macros[['RNA']]@data[receptor,]* (macros$tp == "day0"),
                      macros[['RNA']]@data[ligand,]* (macros$tp == "day5"),
                      macros[['RNA']]@data[receptor,]* (macros$tp == "day5"),
                      macros[['RNA']]@data[ligand,]* (macros$tp == "day9"),
                      macros[['RNA']]@data[receptor,]* (macros$tp == "day9")
   )
   names(macro_list) = list_names_m
   macros[['NEW']] <- CreateAssayObject(data =  do.call(rbind,macro_list))
   DefaultAssay(macros) <- "NEW"
   p2 <- DotPlot(macros, features = list_names_m)


   return(list(p1,p2))

  
}

plots = show_ligand_pair(fibros = combFibros, macros = combMacros, ligand = c("Plxna4"), receptor = c("Sema3a"))
plots[[1]]/plots[[2]]




top2  = markers %>% group_by(cluster) %>% top_n(n=-5, p_val_adj)
averageexp = AverageExpression(macros, features = c("Pf4","H2-Aa","Retnla","Sparc","Vsig4","Hexb","Aqp1","Fxyd2","S100a6","Spp1","Arg1","Clec4e","Il1b","Chil3","Ccr2","Stmn1","Mki67","Birc5","H2-Ab1","Cd74","Cd209a","Acp5","Mmp9","Oscar"), assay = "RNA", slot = "data")
averageexp$RNA  = averageexp$RNA[,c("Relma","Lining","Aqp1+","Spp1+","Il1b+","Stmn1+","MHC-II+","Acp5+")]
# DoHeatmap(macros, features =c("Pf4","H2-Aa","Retnla","Sparc","Vsig4","Hexb","Aqp1","Fxyd2","S100a6","Spp1","Arg1","Clec4e","Il1b","Chil3","Ccr2","Stmn1","Mki67","Birc5","Acp5","Mmp9","Oscar") ) + NoLegend()
DoHeatmap(macros_sub, features = top2$gene, assay = "integrated",slot = "data") + NoLegend()


col_fun = colorRamp2(c(-2,0,4), c("blue","#e2e2e2", "red"))

Heatmap(scale(averageexp$RNA), cluster_rows = F,
        cluster_columns = F,
        col = col_fun,
        name = "z-score"
        )

c("#1984c5", "#22a7f0", "#63bff0", "#a7d5ed", "#e2e2e2", "#e1a692", "#de6e56", "#e14b31", "#c23728")





f_d0 = readRDS("~/Kroenke_scRNAseq/data/fibro_macro_addition/seurat_objects/fibro_2_d9_pull_17062022.rds")
f_d0 = subset(f_d0, idents = c("F1","F2","F3","F4","F5 (lining)","Chondrocytes","Osteoblasts","Vascular Cells","Pericytes","Ccl11+"))
markers = FindAllMarkers(f_d0)
markers_long = markers %>% filter(p_val_adj < 0.05 ) %>% group_by(cluster) %>% slice_head(n = 15) %>% dplyr::select(cluster,gene)
markers_long = as.data.frame(markers_long)
markers_long <- markers_long %>%
  group_by(cluster) %>%
  mutate(row_id = row_number()) %>%
  ungroup()

# Use pivot_wider to reshape the data
markers_long <- markers_long %>%
  pivot_wider(names_from = cluster, values_from = gene)
markers_long$row_id = NULL

write.csv(markers_long, file = "~/Kroenke_scRNAseq/data/fibro_macro_addition/top15_gene_fibroblast_d9.csv", sep = "\t", quote = F, row.names= F)
