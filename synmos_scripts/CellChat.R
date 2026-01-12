## CellChat algorithm Vignette

library(CellChat)
library(patchwork)
options(stringsAsFactors = FALSE)


# Here we load a scRNA-seq data matrix and its associated cell meta data
#load(url("https://ndownloader.figshare.com/files/25950872")) # This is a combined data from two biological conditions: normal and diseases
data_1 = readRDS("~/recovery/Kroenke_scRNAseq/data/fibro_macro_addition/seurat_objects/macro_055_d9_pull_15032022.rds")
data_2 = readRDS("~/recovery/Kroenke_scRNAseq/data/fibro_macro_addition/seurat_objects/fibro_2_d9_pull_17062022.rds")
data <- merge(data_1, y = data_2, add.cell.ids = c("macro", "fibro"), project = "cellchat", merge.data = TRUE)

## day5
# data = subset(data, idents = levels(Idents(data))[c(1,2,8,9,10,11,12,13,16,17,18,23,24,25)] ) 
## day9
data = subset(data, idents = levels(Idents(data))[levels(Idents(data)) %in% c("Relma","Lining","Aqp1+","Spp1+","Il1b+","Stmn1+","MHC-II+","Acp5+","Ifn induced","Ccr7+","Retnlg+","F3","F2","F4","Chondrocytes","Vascular Cells","F5 (lining)","F1","Ccl11+","Osteoblasts","Pericytes","ECM-rich")] ) 
data <- RenameIdents(object = data, "Lining" = "Vsig4+", "Ifn induced" = "Ifn+")
# levels(Idents(data)) = c("Vsig4+","Ifn+","Relma","Aqp1+","Spp1+","Il1b+","Stmn1+","MHC-II+","Acp5+","Ccr7+","Retnlg+","F3","F2","F4","Chondrocytes","Osteoblasts","Vascular Cells","F5 (lining)","F1","Ccl11+","Pericytes","ECM-rich")
data@meta.data$type = Idents(data)


data.input = data@assays$RNA@data # normalized data matrix
meta = data@meta.data # a dataframe with rownames containing cell mata data
# cell.use = rownames(meta)[meta$tp == "day"] # extract the cell names from disease data

# Prepare input data for CelChat analysis
# data.input = data.input[, cell.use]
# meta = meta[cell.use, ]
# meta = data.frame(labels = meta$labels[cell.use], row.names = colnames(data.input)) # manually create a dataframe consisting of the cell labels
unique(meta$type) # check the cell labels
#>  [1] Inflam. FIB  FBN1+ FIB    APOE+ FIB    COL11A1+ FIB cDC2        
#>  [6] LC           Inflam. DC   cDC1         CD40LG+ TC   Inflam. TC  
#> [11] TC           NKT         
#> 12 Levels: APOE+ FIB FBN1+ FIB COL11A1+ FIB Inflam. FIB cDC1 cDC2 ... NKT
#> 

cellchat <- createCellChat(object = data.input, meta = meta, group.by = "type")
#> [1] "Create a CellChat object from a data matrix"
#> Set cell identities for the new CellChat object 
#> The cell groups used for CellChat analysis are  APOE+ FIB FBN1+ FIB COL11A1+ FIB Inflam. FIB cDC1 cDC2 LC Inflam. DC TC Inflam. TC CD40LG+ TC NKT


cellchat <- addMeta(cellchat, meta = meta)
# cellchat <- setIdent(cellchat, ident.use = "type", levels = c("Vsig4+","Ifn+","Relma","Aqp1+","Spp1+","Il1b+","Stmn1+","MHC-II+","Acp5+","Ccr7+","Retnlg+","F3","F2","F4","Chondrocytes","Osteoblasts","Vascular Cells","F5 (lining)","F1","Ccl11+","Pericytes","ECM-rich")) # set "labels" as default cell identity
levels(cellchat@idents) # show factor levels of the cell labels
cellchat@idents = droplevels(cellchat@idents)
groupSize <- as.numeric(table(cellchat@idents)) # number of cells in each cell group

CellChatDB <- CellChatDB.mousenew# use CellChatDB.human if running on human data

# pdf(file = "~/recovery/Thesis/plots/CellphoneDB_category.pdf", height = 15, width = 10)
# showDatabaseCategory(CellChatDB)
# dev.off()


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
cellchat@DB <- CellChatDB.mousenew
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

mat <- cellchat@net$weight
par(mfrow = c(3,4), xpd=TRUE)

i = 11
mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
mat2[i, ] <- mat[i, ]
netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, edge.weight.max = max(mat), title.name = rownames(mat)[i])
cellchat@netP$pathways

for (i in 1:nrow(mat)) {
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, edge.weight.max = max(mat), title.name = rownames(mat)[i])
}

pathways.show <- c("IL1") 
# Hierarchy plot
# Here we define `vertex.receive` so that the left portion of the hierarchy plot shows signaling to fibroblast and the right portion shows signaling to immune cells 
vertex.receiver = seq(1,4) # a numeric vector. 
netVisual_aggregate(cellchat, signaling = pathways.show,  vertex.receiver = vertex.receiver)
# Circle plot
par(mfrow=c(1,1))
netVisual_aggregate(cellchat, signaling = pathways.show, layout = "circle")

# Chord diagram
par(mfrow=c(1,1))
netVisual_aggregate(cellchat, signaling = pathways.show, layout = "chord")

# Heatmap
par(mfrow=c(1,1))
netVisual_heatmap(cellchat, signaling = pathways.show, color.heatmap = "Reds")
#> Do heatmap based on a single object

# Chord diagram
group.cellType <- c(rep("FIB", 4), rep("DC", 4), rep("TC", 4)) # grouping cell clusters into fibroblast, DC and TC cells
names(group.cellType) <- levels(cellchat@idents)
netVisual_chord_cell(cellchat, signaling = pathways.show, group = group.cellType, title.name = paste0(pathways.show, " signaling network"))
#> Plot the aggregated cell-cell communication network at the signaling pathway level
#> 
#> 
#> 
#> 


netAnalysis_contribution(cellchat, signaling = pathways.show)

pairLR.CXCL <- extractEnrichedLR(cellchat, signaling = pathways.show, geneLR.return = FALSE)
LR.show <- pairLR.CXCL[1,] # show one ligand-receptor pair
# Hierarchy plot
vertex.receiver = seq(1,4) # a numeric vector
netVisual_individual(cellchat, signaling = pathways.show,  pairLR.use = LR.show, vertex.receiver = vertex.receiver)
#> [[1]]
# Circle plot
netVisual_individual(cellchat, signaling = pathways.show, pairLR.use = LR.show, layout = "circle")



#> [[1]]
# Chord diagram
netVisual_individual(cellchat, signaling = pathways.show, pairLR.use = LR.show, layout = "chord")

# show all the significant interactions (L-R pairs) from some cell groups (defined by 'sources.use') to other cell groups (defined by 'targets.use')
netVisual_bubble(cellchat, sources.use = 14, remove.isolate = FALSE)
#> Comparing communications on a single object

levels(cellchat@idents)


# Compute the network centrality scores
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP") # the slot 'netP' means the inferred intercellular communication network of signaling pathways
# Visualize the computed centrality scores using heatmap, allowing ready identification of major signaling roles of cell groups
netAnalysis_signalingRole_network(cellchat, signaling = pathways.show, width = 8, height = 2.5, font.size = 10)


# Signaling role analysis on the aggregated cell-cell communication network from all signaling pathways
gg1 <- netAnalysis_signalingRole_scatter(cellchat)
#> Signaling role analysis on the aggregated cell-cell communication network from all signaling pathways
# Signaling role analysis on the cell-cell communication networks of interest
gg2 <- netAnalysis_signalingRole_scatter(cellchat, signaling = c("TGFb", "SPP1"))
#> Signaling role analysis on the cell-cell communication network from user's input
gg1 + gg2




# Signaling role analysis on the aggregated cell-cell communication network from all signaling pathways
ht1 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "outgoing")
ht2 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "incoming")
ht1 + ht2


library(NMF)
library(ggalluvial)

selectK(cellchat, pattern = "outgoing")


nPatterns = 4
cellchat <- identifyCommunicationPatterns(cellchat, pattern = "outgoing", k = nPatterns)

# river plot
netAnalysis_river(cellchat, pattern = "outgoing")
#> Please make sure you have load `library(ggalluvial)` when running this function

# dot plot
netAnalysis_dot(cellchat, pattern = "outgoing")

selectK(cellchat, pattern = "incoming")


nPatterns = 3
cellchat <- identifyCommunicationPatterns(cellchat, pattern = "incoming", k = nPatterns)

# river plot
netAnalysis_river(cellchat, pattern = "incoming")
#> Please make sure you have load `library(ggalluvial)` when running this function


# dot plot
netAnalysis_dot(cellchat, pattern = "incoming")






