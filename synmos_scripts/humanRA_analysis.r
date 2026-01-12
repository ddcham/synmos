## Human RA data exploration

library(Seurat)
library(SeuratObject)
library(dplyr)
library(ggplot2)
library(hdf5r)
library(ComplexHeatmap)

h5_files <- list.files(path = "~/recovery/austausch/austausch_markus/humanRA/", pattern = "filtered_feature_bc_matrix.+\\.h5$", full.names = TRUE)
h5_files <- gsub("([^:])//", "\\1/", h5_files)
manifest = read.csv("~/recovery/austausch/austausch_markus/humanRA/manifest_1744796765775799862.csv")
manifest = manifest[which(manifest$diagnosis == "RA"),]
filtered_df <- manifest[manifest$path %in% h5_files, ]
h5_files = h5_files[h5_files %in% manifest$path]
# Match and order ids according to unordered_strings
ordered_ids <- na.omit(filtered_df$specimenID[match( filtered_df$path,h5_files)])


seurat_list <- lapply(h5_files, function(f) {
  counts <- Read10X_h5(f)  # or your own function if not 10x
  sample_name <- manifest$specimenID[which(manifest$path == f)]
  CreateSeuratObject(counts = counts$`Gene Expression`, project = sample_name, assay = "RNA")
})

combined <- merge(seurat_list[[1]], y = seurat_list[-1], add.cell.ids = sapply(seurat_list, function(x) x@project.name))

combined <- NormalizeData(combined)
combined <- FindVariableFeatures(combined, selection.method = "vst", nfeatures = 2000)

combined = saveRDS(combined, "~/recovery/austausch/austausch_markus/humanRA/objects/combined_seurat_obj_OA.rds")
combined = readRDS(file =  "~/recovery/austausch/austausch_markus/humanRA/objects/combined_seurat_obj.rds")

## Myeloid Cellchat preparations
{
# meta = readRDS("~/recovery/austausch/austausch_markus/humanRA/objects/myeloid_reference.rds")
# meta = meta$meta_data
# rownames(meta) = paste0(meta$cell, "-1")
# 
# 
# 
# 
# library(CellChat)
# library(patchwork)
# # Here we load a scRNA-seq data matrix and its associated cell meta data
# #load(url("https://ndownloader.figshare.com/files/25950872")) # This is a combined data from two biological conditions: normal and diseases
# 
# #################### Myeloid Cellchat Object #########################
# rownames(meta) = paste0(meta$cell, "-1")
# names(meta)[2] = "samples"
# meta$samples = factor(meta$samples)
# 
# # Remove all cells that are not part of the myeloid reference
# combined$keep <- colnames(combined) %in% rownames(meta)
# 
# # Confirm before subsetting
# table(combined$keep)
# 
# # Subset based on metadata
# combined <- subset(combined, subset = keep == TRUE)
# 
# # Clean up
# combined$keep <- NULL
# 
# ## Align the two objects so that they both have the same cells
# meta = meta[colnames(combined@assays$RNA@data),]
# # Change name to conform with Cellchat standard
# 
# 
# 
# 
# 
# 
# 
# data.input = combined@assays$RNA@data # normalized data matrix
# meta = meta # a dataframe with rownames containing cell mata data
# 
# 
# unique(meta$cluster_name) # check the cell labels
# 
# cellchat.list = list(data.input, meta)
# saveRDS("~/recovery/austausch/austausch_markus/humanRA/objects/Myeloid_pre_cellchat_object.rds")
 }

meta_myeloid = readRDS("~/recovery/austausch/austausch_markus/humanRA/objects/myeloid_reference.rds")
meta_fibroblast = readRDS("~/recovery/austausch/austausch_markus/humanRA/objects/fibroblast_reference.rds")

meta_myeloid = meta_myeloid$meta_data
meta_fibroblast = meta_fibroblast$meta_data

rownames(meta_myeloid) = paste0(meta_myeloid$cell, "-1")
rownames(meta_fibroblast) = paste0(meta_fibroblast$cell, "-1")

meta_myeloid$cell_type = "Myeloid"
meta_myeloid = meta_myeloid[c("cell","sample","cluster_number","cluster_name","cell_type")]
meta_fibroblast = meta_fibroblast[c("cell","sample","cluster_number","cluster_name","cell_type")]

meta = rbind(meta_myeloid, meta_fibroblast)


library(CellChat)
library(patchwork)
# Here we load a scRNA-seq data matrix and its associated cell meta data
#load(url("https://ndownloader.figshare.com/files/25950872")) # This is a combined data from two biological conditions: normal and diseases

#################### Myeloid Cellchat Object #########################
names(meta)[2] = "samples"
meta$samples = factor(meta$samples)

# Remove all cells that are not part of the myeloid reference
combined$keep <- colnames(combined) %in% rownames(meta)

# Confirm before subsetting
table(combined$keep)

# Subset based on metadata
combined <- subset(combined, subset = keep == TRUE)

# Clean up
combined$keep <- NULL

## Align the two objects so that they both have the same cells
meta = meta[colnames(combined@assays$RNA@data),]
# Change name to conform with Cellchat standard







data.input = combined@assays$RNA@data # normalized data matrix
meta = meta # a dataframe with rownames containing cell mata data


unique(meta$cluster_name) # check the cell labels

cellchat.list = list(data.input, meta)
saveRDS( cellchat.list ,"~/recovery/austausch/austausch_markus/humanRA/objects/Myeloid_pre_cellchat_object.rds")
combined = readRDS(file ="~/recovery/austausch/austausch_markus/humanRA/objects/combined_seurat_obj.rds")




cellchat <- createCellChat(object = data.input, meta = meta, group.by = "cluster_name")
#> [1] "Create a CellChat object from a data matrix"
#> Set cell identities for the new CellChat object 
#> The cell groups used for CellChat analysis are  APOE+ FIB FBN1+ FIB COL11A1+ FIB Inflam. FIB cDC1 cDC2 LC Inflam. DC TC Inflam. TC CD40LG+ TC NKT


cellchat <- addMeta(cellchat, meta = meta)
# cellchat <- setIdent(cellchat, ident.use = "type", levels = c("Vsig4+","Ifn+","Relma","Aqp1+","Spp1+","Il1b+","Stmn1+","MHC-II+","Acp5+","Ccr7+","Retnlg+","F3","F2","F4","Chondrocytes","Osteoblasts","Vascular Cells","F5 (lining)","F1","Ccl11+","Pericytes","ECM-rich")) # set "labels" as default cell identity
levels(cellchat@idents) # show factor levels of the cell labels
cellchat@idents = droplevels(cellchat@idents)
groupSize <- as.numeric(table(cellchat@idents)) # number of cells in each cell group

CellChatDB <- CellChatDB.humannew # use CellChatDB.mouse if running on human data

showDatabaseCategory(CellChatDB)



# Show the structure of the database
# dplyr::glimpse(CellChatDB$interaction)
#> Rows: 1,939
#> Columns: 11
#> $ interaction_name   <chr> "TGFB1_TGFBR1_TGFBR2", "TGFB2_TGFBR1_TGFBR2", "TGFB…
#> $ pathway_name       <chr> "TGFb", "TGFb", "TGFb", "TGFb", "TGFb", "TGFb", "TG…
#> $ ligand             <chr> "TGFB1", "TGFB2", "TGFB3", "TGFB1", "TGFB1", "TGFB2…
#> $ receptor           <chr> "TGFbR1_R2", "TGFbR1_R2", "TGFbR1_R2", "ACVR1B_TGFb…
#> $ agonist            <chr> "TGFb agonist", "TGFb agonist", "TGFb agonist", "TG…
#> $ antagonist         <chr> "TGFb antagonist", "TGFb antagonist", "TGFb antagon…
#> $ co_A_receptor      <chr> "", "", "", "", "", "", "", "", "", "", "", "", "",…
#> $ co_I_receptor      <chr> "TGFb inhibition receptor", "TGFb inhibition recept…
#> $ evidence           <chr> "KEGG: hsa04350", "KEGG: hsa04350", "KEGG: hsa04350…
#> $ annotation         <chr> "Secreted Signaling", "Secreted Signaling", "Secret…
#> $ interaction_name_2 <chr> "TGFB1 - (TGFBR1+TGFBR2)", "TGFB2 - (TGFBR1+TGFBR2)…

# use a subset of CellChatDB for cell-cell communication analysis
# CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling") # use Secreted Signaling
# use all CellChatDB for cell-cell communication analysis
# CellChatDB.use <- CellChatDB # simply use the default CellChatDB

# set the used database in the object
cellchat@DB <- CellChatDB
# cellchat@DB <- CellChatDB
# CellChatDB.use$interaction[which(CellChatDB.use$interaction$ligand  == "Il1b"),]


# subset the expression data of signaling genes for saving computation cost
cellchat <- subsetData(cellchat) # This step is necessary even if using the whole database
# future::plan("multiprocess", workers = 4) # do parallel
#> Warning: Strategy 'multiprocess' is deprecated in future (>= 1.20.0). Instead,
#> explicitly specify either 'multisession' or 'multicore'. In the current R
#> session, 'multiprocess' equals 'multisession'.
#> Warning in supportsMulticoreAndRStudio(...): [ONE-TIME WARNING] Forked
#> processing ('multicore') is not supported when running R from RStudio
#> because it is considered unstable. For more details, how to control forked
#> processing or not, and how to silence this warning in future R sessions, see ?
#> parallelly::supportsMulticore
cellchat <- identifyOverExpressedGenes(cellchat, thresh.p = 0.05)
cellchat <- identifyOverExpressedInteractions(cellchat)

# project gene expression data onto PPI (Optional: when running it, USER should set `raw.use = FALSE` in the function `computeCommunProb()` in order to use the projected data)
# cellchat <- projectData(cellchat, PPI.human)


cellchat <- computeCommunProb(cellchat)
#> triMean is used for calculating the average gene expression per cell group. 
#> [1] ">>> Run CellChat on sc/snRNA-seq data <<< [2022-11-26 08:34:38]"
#> [1] ">>> CellChat inference is done. Parameter values are stored in `object@options$parameter` <<< [2022-11-26 08:35:36]"
# Filter out the cell-cell communication if there are only few number of cells in certain cell groups
cellchat <- filterCommunication(cellchat, min.cells = 30)

# signaling.show <- c("IL1")
# pairLR <- searchPair(signaling = signaling.show, pairLR.use = cellchat@LR$LRsig, key = "pathway_name", matching.exact = T, pair.only = F)
# cellchat <- computeCommunProb(cellchat, LR.use = pairLR, type = "truncatedMean")



cellchat <- computeCommunProbPathway(cellchat,thresh = 0.05)
df.netP <- reshape2::melt(cellchat@netP$prob, value.name = "prob")
colnames(df.netP)[1:3] <- c("source","target","pathway_name")



cellchat <- aggregateNet(cellchat)

groupSize <- as.numeric(table(cellchat@idents))
par(mfrow = c(1,2), xpd=TRUE)
netVisual_circle(cellchat@net$count, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Number of interactions")
netVisual_circle(cellchat@net$weight, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Interaction weights/strength")

cellchat = readRDS( file =  "~/recovery/austausch/austausch_markus/humanRA/objects/MandF_human_cellchat_splitDB.rds")

cols5 =c(                # "Retnlg+"= "#F0E442",
                "F-0: PRG4+ CLIC5+ lining" = "#BC80BD",             
                "F-1: PRG4+ lining" ="#80B1D3" ,
               "F-2: CD34+ sublining"= "#666666",
               "F-3: POSTN+ sublining" = "#FB8072",
               "F-4: DKK3+ sublining" = "#B3DE69",
               
               "F-5: CD74-hi sublining" = "#FDBF6F",
               "F-6: CXCL12+ SFRP1+ sublining" = "#D9D9D9",
               "F-7: NOTCH3+ sublining" = "#8DD3C7",
               # "Vascular Cells"="#FCCDE5",
               "F-8: RSPO3+ intermediate" = "#FFED6F",
               "M-0: MERTK+ SELENOP+ LYVE1+"= "#FF7F00",
               "M-1: MERTK+ SELENOP+ LYVE1-" = "#1F78B4",
               "M-2: MERTK+ S100A8+"="#A6CEE3",
               "M-3: MERTK+ HBEGF+" = "#CCEBC5",
               "M-4: SPP1+"="#33A02C",
               "M-5: C1QA+" = "#FCCDE5",
               "M-6: STAT1+ CXCL10+" = "#F0E442",
               "M-7: IL1B+ FCN1+ HBEGF+"= "#E31A1C",
               "M-8: PLCG2+" ="#A6761D" ,
               "M-9: DC3" ="#882255",
               "M-10: DC2"= "#CAB2D6",
               "M-11: CD16+/DC4"= "#999999",
               "M-12: DC1"= "#B2DF8A",
               "M-13: pDC"= "#44AA99",
               "M-14: LAMP3+" ="#6A3D9A",
               "Mu-0: Mural" ="#999933" 
)

cellchat = updateClusterLabels(cellchat, new.order = names(cols5))


pathways.show <- c("FGF2") 
# weight.max <- getMaxWeight(cellchat, slot.name = c("netP"), attribute = pathways.show) # control the edge weights across different datasets

pdf("~/recovery/Manuscripts/plots/human_Fgf2_circle_RA.pdf", width = 7, height =7)
netVisual_aggregate(cellchat, signaling = pathways.show, col = cols5[levels(cellchat@idents)], layout = "circle", edge.width.max = 10, signaling.name = paste(pathways.show))
dev.off()


netAnalysis_contribution(cellchat, signaling = pathways.show)




cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP") # the slot 'netP' means the inferred intercellular communication network of signaling pathways

pathways.show <- c("IL1")
# Visualize the computed centrality scores using heatmap, allowing ready identification of major signaling roles of cell groups
pdf("~/recovery/Manuscripts/plots/human_Il1_circle_quant.pdf", width = 8, height =6)
netAnalysis_signalingRole_network(cellchat,color.use = cols5, signaling = pathways.show, width = 20, height = 6, font.size = 10)
# netVisual_heatmap(cellchat, signaling = pathways.show, color.heatmap ="Reds")
dev.off()
# 
# netVisual_heatmap(cellchat, color.use = cols5, signaling = pathways.show)
# netVisual_bubble(cellchat, signaling = pathways.show) 
# netVisual_aggregate(cellchat, signaling = pathways.show, col = cols5[levels(cellchat@idents)], layout = "circle", edge.width.max = 10, signaling.name = paste(pathways.show))




# Signaling role analysis on the aggregated cell-cell communication network from all signaling pathways
gg1 <- netAnalysis_signalingRole_scatter(cellchat)
#> Signaling role analysis on the aggregated cell-cell communication network from all signaling pathways
# Signaling role analysis on the cell-cell communication networks of interest
gg2 <- netAnalysis_signalingRole_scatter(cellchat, signaling = c("SPP1"))
#> Signaling role analysis on the cell-cell communication network from user's input
gg1 + gg2





















