## Combine two cellchat objects from different datasets and different celltypes

# #cellchat.E13 <- readRDS(url("https://ndownloader.figshare.com/files/25957094"))
# cellchat.E13 <- readRDS("/Users/jinsuoqin/Documents/CellChat/tutorial/cellchat_embryonic_E13.rds")
# cellchat.E13 <- updateCellChat(cellchat.E13)
# #> Update slot 'var.features' from a vector to a list
# #cellchat.E14 <- readRDS(url("https://ndownloader.figshare.com/files/25957634"))
# cellchat.E14 <- readRDS("/Users/jinsuoqin/Documents/CellChat/tutorial/cellchat_embryonic_E14.rds")
# cellchat.E14 <- updateCellChat(cellchat.E14)
# #> Update slot 'var.features' from a vector to a list


data_d0 = netAnalysis_computeCentrality(object = data_d0)
data_d5 = netAnalysis_computeCentrality(object = data_d5)
data_d9 = netAnalysis_computeCentrality(object = data_d9)

object.list <- list(d0 = data_d0,  d5 = data_d5, d9 = data_d9)
object.list[[1]] = updateClusterLabels(object.list[[1]], new.order = c("Vsig4+","Ifn+","Relma","Aqp1+","Spp1+","Il1b+","Stmn1+","MHC-II+","Acp5+","Ccr7+","F1","F2","F3","F4","F5 (lining)","Ccl11+","Chondrocytes","Osteoblasts","Vascular Cells","Pericytes","ECM-rich"))
object.list[[2]] = updateClusterLabels(object.list[[2]], new.order = c("Vsig4+","Ifn+","Relma","Aqp1+","Spp1+","Il1b+","Stmn1+","MHC-II+","Acp5+","Ccr7+","F1","F2","F3","F4","F5 (lining)","Ccl11+","Chondrocytes","Osteoblasts","Vascular Cells","Pericytes","ECM-rich"))
object.list[[3]] = updateClusterLabels(object.list[[3]], new.order = c("Vsig4+","Ifn+","Relma","Aqp1+","Spp1+","Il1b+","Stmn1+","MHC-II+","Acp5+","Ccr7+","Retnlg+","F1","F2","F3","F4","F5 (lining)","Ccl11+","Chondrocytes","Osteoblasts","Vascular Cells","Pericytes","ECM-rich"))
object.list[[1]] = subsetCellChat(object.list[[1]], idents.use = c("Vsig4+","Ifn+","Relma","Aqp1+","Spp1+","Il1b+","Stmn1+","MHC-II+","Acp5+","Ccr7+","F1","F2","F3","F4","F5 (lining)","Ccl11+","Chondrocytes","Osteoblasts","Pericytes","ECM-rich","Vascular Cells"))
object.list[[2]] = subsetCellChat(object.list[[2]], idents.use =c("Vsig4+","Ifn+","Relma","Aqp1+","Spp1+","Il1b+","Stmn1+","MHC-II+","Acp5+","Ccr7+","F1","F2","F3","F4","F5 (lining)","Ccl11+","Chondrocytes","Osteoblasts","Pericytes","ECM-rich", "Vascular Cells"))
object.list[[3]] = subsetCellChat(object.list[[3]], idents.use = c("Vsig4+","Ifn+","Relma","Aqp1+","Spp1+","Il1b+","Stmn1+","MHC-II+","Acp5+","Ccr7+","F1","F2","F3","F4","F5 (lining)","Ccl11+","Chondrocytes","Osteoblasts","Pericytes","ECM-rich","Vascular Cells"))




cellchat_d0 = netAnalysis_computeCentrality(object = cellchat_d0)
cellchat_d5 = netAnalysis_computeCentrality(object = cellchat_d5)
cellchat_d9 = netAnalysis_computeCentrality(object = cellchat_d9)

object.list <- list(d0 = cellchat_d0,  d5 = cellchat_d5, d9 = cellchat_d9)


cellchat <- mergeCellChat(object.list[c(1,2,3)], add.names = names(object.list[c(1,2,3)]), cell.prefix = T)


gg1 <- compareInteractions(cellchat, show.legend = F, group = c(1,2,3))
gg2 <- compareInteractions(cellchat, show.legend = F, group = c(1,2,3), measure = "weight")
pdf(file ="~/recovery/Thesis/plots/total_interactions.pdf", width =10, height = 5)
gg1 + gg2
dev.off()

for (i in 1:length(cellchat@idents) -1){
  groupSize <- as.numeric(table(cellchat@idents[[i]]))
  par(mfrow = c(1,2), xpd=TRUE)
  netVisual_circle(cellchat@net[[i]]$count, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Number of interactions")
  netVisual_circle(cellchat@net[[i]]$count, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Interaction weights/strength")
  
}
i = 1
groupSize <- as.numeric(table(cellchat@idents[[i]]))
par(mfrow = c(1,2), xpd=TRUE)
pdf(file = "~/recovery/Thesis/plots/day0_interactions.pdf", width = 10, height = 5)
netVisual_circle(cellchat@net[[i]]$count, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Number of interactions") 
netVisual_circle(cellchat@net[[i]]$weight, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Interaction weights/strength")
dev.off()

par(mfrow = c(1,2), xpd=TRUE)
netVisual_diffInteraction(cellchat, weight.scale = T)
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight")


## Add information for compartment in the meta slot of the cellchat object
cellchat@meta$type = ifelse(cellchat@meta$type %in% macro_clus$type, "macrophage","fibroblast")


gg1 <- netVisual_heatmap(cellchat)
gg1@column_order = c(3,4,5,6,7,8,12,13,1,2,10,16,11,14,15,9)
gg1@row_order = c(3,4,5,6,7,8,12,13,1,2,10,16,11,14,15,9)
gg1@matrix_param$column_split = c("M","M","F","F","F","F","F","F","M","M","M","F","F","M","M","M")
gg1
#> Do heatmap based on a merged object
gg2 <- netVisual_heatmap(cellchat, measure = "weight")
gg2@column_order = c(3,4,5,6,7,8,12,13,1,2,10,16,11,14,15,9)
gg2@row_order = c(3,4,5,6,7,8,12,13,1,2,10,16,11,14,15,9)
gg2@matrix_param$column_split = c("M","M","F","F","F","F","F","F","M","M","M","F","F","M","M","M")
gg2
#> Do heatmap based on a merged object
gg1 + gg2

weight.max <- getMaxWeight(object.list, attribute = c("idents","count"))
par(mfrow = c(1,3), xpd=TRUE)
for (i in 1:length(object.list)) {
  netVisual_circle(object.list[[i]]@net$count, weight.scale = T, label.edge= F, edge.weight.max = weight.max[2], edge.width.max = 12, title.name = paste0("Number of interactions - ", names(object.list)[i]))
}



group.cellType <- c("RM","RM","F","F","F","F","F","F","IM","RM","IM","F","F","RM","IM","RM")
group.cellType <- factor(group.cellType, levels =  c("IM","RM","F"))
object.list <- lapply(object.list, function(x) {mergeInteractions(x, group.cellType)})
cellchat <- mergeCellChat(object.list, add.names = names(object.list))
#> Merge the following slots: 'data.signaling','images','net', 'netP','meta', 'idents', 'var.features' , 'DB', and 'LR'.


weight.max <- getMaxWeight(object.list, slot.name = c("idents", "net", "net"), attribute = c("idents","count", "count.merged"))
par(mfrow = c(1,2), xpd=TRUE)
for (i in 1:length(object.list)) {
  netVisual_circle(object.list[[i]]@net$count, weight.scale = T, label.edge= T, edge.weight.max = weight.max[3], edge.width.max = 12, title.name = paste0("Number of interactions - ", names(object.list)[i]))
}



par(mfrow = c(1,2), xpd=TRUE)
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "count.merged", label.edge = T)
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight.merged", label.edge = T)

num.link <- sapply(object.list, function(x) {rowSums(x@net$count) + colSums(x@net$count)-diag(x@net$count)})
weight.MinMax <- sapply(num.link, function(x) cbind(min(x),   max(x) ))


pathways.show = c("FGF")
num.link <- sapply(object.list, function(x) {rowSums(x@net$count) + colSums(x@net$count)-diag(x@net$count)})
weight.MinMax <- c(min(num.link), max(num.link)) # control the dot size in the different datasets
# weight.MinMax <- c(min(num.link[[1]]), max(num.link[[3]])) # control the dot size in the different datasets

gg <- list()
for (i in 1:length(object.list)) {
  gg[[i]] <- netAnalysis_signalingRole_scatter(object.list[[i]], signaling = c("SPP1"), title = names(object.list)[i], weight.MinMax = weight.MinMax, label.size = 4, dot.size = c(1,4)) + 
    scale_x_continuous(breaks = seq(0, 60, 10), limits = c(0, 60)) +
    scale_y_continuous(breaks = seq(0,60,10), limits = c(0,60)) +
    geom_abline(intercept = 0 ,slope = 1, col = "red", linetype = 3 )
}
#> Signaling role analysis on the aggregated cell-cell communication network from all signaling pathways
#> Signaling role analysis on the aggregated cell-cell communication network from all signaling pathways
pdf(file = "~/recovery/Thesis/plots/Spp1_signalling_scatter.pdf", width = 10, height = 5)
patchwork::wrap_plots(plots = gg)
dev.off()
gg1 <- netAnalysis_signalingChanges_scatter(cellchat, idents.use = "Spp1+")
#> Visualizing differential outgoing and incoming signaling changes from NL to LS
#> The following `from` values were not present in `x`: 0
#> The following `from` values were not present in `x`: 0, -1
gg2 <- netAnalysis_signalingChanges_scatter(cellchat, idents.use = "Relma")
#> Visualizing differential outgoing and incoming signaling changes from NL to LS
#> The following `from` values were not present in `x`: 0, 2
#> The following `from` values were not present in `x`: 0, -1
patchwork::wrap_plots(plots = list(gg1,gg2))



## Part II 

cellchat <- computeNetSimilarityPairwise(cellchat, type = "functional")
#> Compute signaling network similarity for datasets 1 2
cellchat <- netEmbedding(cellchat, type = "functional", umap.method = "uwot")
#> Manifold learning of the signaling networks for datasets 1 2
cellchat <- netClustering(cellchat, type = "functional", do.parallel=FALSE)
#> Classification learning of the signaling networks for datasets 1 2
# Visualization in 2D-space
netVisual_embeddingPairwise(cellchat, type = "functional", label.size = 3.5)
#> 2D visualization of signaling networks from datasets 1 2
# netVisual_embeddingZoomIn(cellchat, type = "functional", nCol = 2)

cellchat <- computeNetSimilarityPairwise(cellchat, type = "structural")
  #> Compute signaling network similarity for datasets 1 2
cellchat <- netEmbedding(cellchat, type = "structural")
#> Manifold learning of the signaling networks for datasets 1 2
cellchat <- netClustering(cellchat, type = "structural",  do.parallel = F)
#> Classification learning of the signaling networks for datasets 1 2
# Visualization in 2D-space
netVisual_embeddingPairwise(cellchat, type = "structural", label.size = 3.5)
#> 2D visualization of signaling networks from datasets 1 2
#> 
#> 
#> 
#> 



netVisual_embeddingPairwiseZoomIn(cellchat, type = "structural", nCol = 2)
#> 2D visualization of signaling networks from datasets 1 2

rankSimilarity(cellchat, type = "functional")
#> Compute the distance of signaling networks between datasets 1 2
gg0 <- rankNet(cellchat,color.use =c( "#E69F00", "#4575B4"),signaling = c("FGF","HSPG","CSF","GAS","TENASCIN","CypA","ApoE","CXCL","PROS","THBS","LAMININ","ADGRG","COLLAGEN","PTN","TGFb","FN1","MK","GAP","JAM","COMPLEMENT","MIF","TNF","PERIOSTIN","VISFATIN","GALECTIN","ADGRE","ANGPTL","CCL","LAIR1","SPP1","IL1","SEMA4","VTN","BST2","SIRP","CD45","THY1","ICAM"), mode = "comparison", stacked = T, do.stat = TRUE, cutoff.pvalue = 0.05, comparison = c(1,2))

gg1 <- rankNet(cellchat,color.use =c( "#E69F00","#D73027", "#4575B4"),signaling = c("FGF","HSPG","CSF","GAS","TENASCIN","CypA","ApoE","CXCL","PROS","THBS","LAMININ","ADGRG","COLLAGEN","PTN","TGFb","FN1","MK","GAP","JAM","COMPLEMENT","MIF","TNF","PERIOSTIN","VISFATIN","GALECTIN","ADGRE","ANGPTL","CCL","LAIR1","SPP1","IL1","SEMA4","VTN","BST2","SIRP","CD45","THY1","ICAM"), mode = "comparison", stacked = T, do.stat = TRUE, cutoff.pvalue = 0.05, comparison = c(2,1,3))
gg2 <- rankNet(cellchat,color.use = c( "#E69F00","#D73027", "#4575B4"),signaling = c("FGF","HSPG","CSF","GAS","TENASCIN","CypA","ApoE","CXCL","PROS","THBS","LAMININ","ADGRG","COLLAGEN","PTN","TGFb","FN1","MK","GAP","JAM","COMPLEMENT","MIF","TNF","PERIOSTIN","VISFATIN","GALECTIN","ADGRE","ANGPTL","CCL","LAIR1","SPP1","IL1","SEMA4","VTN","BST2","SIRP","CD45","THY1","ICAM"), mode = "comparison", stacked = F, do.stat = TRUE, cutoff.pvalue = 0.05 , comparison = c(1,2,3))
gg3 <- rankNet(cellchat,color.use = c( "#E69F00","#D73027", "#4575B4"), mode = "comparison", stacked = F, do.stat = TRUE, cutoff.pvalue = 0.05 , comparison = c(1,2,3), return.data = T)

pdf(file = "~/recovery/Manuscripts/plots/rankedpathways_d5_d9_.pdf", height = 7, width = 5)
gg1 + gg2
dev.off()
i = 1
# combining all the identified signaling pathways from different datasets 
pathway.union <- union(object.list[[i]]@netP$pathways, object.list[[i+1]]@netP$pathways)
ht1 = netAnalysis_signalingRole_heatmap(object.list[[i]], pattern = "outgoing", signaling = pathway.union, title = names(object.list)[i], width = 15, height = 20)
ht2 = netAnalysis_signalingRole_heatmap(object.list[[i+1]], pattern = "outgoing", signaling = pathway.union, title = names(object.list)[i+1], width = 15, height =20)
ht3 = netAnalysis_signalingRole_heatmap(object.list[[i+2]], pattern = "outgoing", signaling = pathway.union, title = names(object.list)[i+2], width = 15, height = 20)

add_params = function(hmap){
  hmap@column_order = c(3,4,5,6,7,8,15,1,2,10,14,11,12,13,9)
  # hmap@row_order = c(3,4,5,6,7,8,15,1,2,10,14,11,12,13,9)
  hmap@matrix_param$column_split = c("M","M","F","F","F","F","F","F","M","M","M","M","M","M","F")
  return(hmap)
}
ht1 = add_params(ht1)
ht2 = add_params(ht2)
ht3 = add_params(ht3)
draw(ht1 + ht2 + ht3, ht_gap = unit(.5, "cm"))


ht1 = netAnalysis_signalingRole_heatmap(object.list[[i]], pattern = "incoming", signaling = pathway.union, title = names(object.list)[i], width = 15, height = 20, color.heatmap = "GnBu")
ht2 = netAnalysis_signalingRole_heatmap(object.list[[i+1]], pattern = "incoming", signaling = pathway.union, title = names(object.list)[i+1], width = 15, height = 20, color.heatmap = "GnBu")
ht3 = netAnalysis_signalingRole_heatmap(object.list[[i+2]], pattern = "incoming", signaling = pathway.union, title = names(object.list)[i+2], width = 15, height = 20, color.heatmap = "GnBu")
ht1 = add_params(ht1)
ht2 = add_params(ht2)
ht3 = add_params(ht3)
draw(ht1 + ht2 + ht3, ht_gap = unit(0.5, "cm"))

ht1 = netAnalysis_signalingRole_heatmap(object.list[[i]], pattern = "all", signaling = pathway.union, title = names(object.list)[i], width = 15, height = 20, color.heatmap = "OrRd")
ht2 = netAnalysis_signalingRole_heatmap(object.list[[i+1]], pattern = "all", signaling = pathway.union, title = names(object.list)[i+1], width = 15, height = 20, color.heatmap = "OrRd")
ht3 = netAnalysis_signalingRole_heatmap(object.list[[i+2]], pattern = "all", signaling = pathway.union, title = names(object.list)[i+2], width = 15, height = 20, color.heatmap = "OrRd")
ht1 = add_params(ht1)
ht2 = add_params(ht2)
ht3 = add_params(ht3)
draw(ht1 + ht2+ht3, ht_gap = unit(0.5, "cm"))



# Part III: Identify the upgulated and down-regulated signaling ligand-receptor pairs


netVisual_bubble(cellchat_d5, sources.use =  "CCL", targets.use =c("Relma","Spp1+","F3","F2","Il1b+","Lining"),  comparison = c(1, 2), angle.x = 45)
#> Comparing communications on a merged object




gg1 <- netVisual_bubble(cellchat, sources.use = "Il1b+", targets.use = c("Relma","Spp1+","F3","F2","Il1b+","Lining"),  comparison = c(1, 2), max.dataset = 2, title.name = "Increased signaling in d9", angle.x = 45, remove.isolate = T)
#> Comparing communications on a merged object
gg2 <- netVisual_bubble(cellchat, sources.use = "Il1b+", targets.use = c("Relma","Spp1+","F2","F3","Il1b+","Lining"),  comparison = c(1, 2), max.dataset = 1, title.name = "Decreased signaling in d9", angle.x = 45, remove.isolate = T)
#> Comparing communications on a merged object
gg1 + gg2





# define a positive dataset, i.e., the dataset with positive fold change against the other dataset
pos.dataset = "d5"
# define a char name used for storing the results of differential expression analysis
features.name = pos.dataset
# perform differential expression analysis
cellchat <- identifyOverExpressedGenes(cellchat, group.dataset = "datasets", pos.dataset = pos.dataset, features.name = features.name, only.pos = FALSE, thresh.pc = 0.1, thresh.fc = 0.1, thresh.p = 1)
#> Use the joint cell labels from the merged CellChat object
# map the results of differential expression analysis onto the inferred cell-cell communications to easily manage/subset the ligand-receptor pairs of interest
net <- netMappingDEG(cellchat, features.name = features.name)
# extract the ligand-receptor pairs with upregulated ligands in LS
net.up <- subsetCommunication(cellchat, net = net, datasets = "d9",ligand.logFC = 0.2, receptor.logFC = NULL)
# extract the ligand-receptor pairs with upregulated ligands and upregulated recetptors in NL, i.e.,downregulated in LS
net.down <- subsetCommunication(cellchat, net = net, datasets = "d5",ligand.logFC = -0.1, receptor.logFC = -0.1)



gene.up <- extractGeneSubsetFromPair(net.up, cellchat)
gene.down <- extractGeneSubsetFromPair(net.down, cellchat)


pairLR.use.up = net.up[, "interaction_name", drop = F]
gg1 <- netVisual_bubble(cellchat, pairLR.use = pairLR.use.up, comparison = c(1, 2), sources.use =  "Spp1+", targets.use =c("Relma","Spp1+","F3","F2","Il1b+","Lining"), angle.x = 45, remove.isolate = T,title.name = paste0("Up-regulated signaling in ", names(object.list)[2]))
#> Comparing communications on a merged object
pairLR.use.down = net.down[, "interaction_name", drop = F]
gg2 <- netVisual_bubble(cellchat, pairLR.use = pairLR.use.down, comparison = c(1, 2),sources.use =  "Spp1+", targets.use =c("Relma","Spp1+","F3","F2","Il1b+","Lining"),  angle.x = 45, remove.isolate = T,title.name = paste0("Down-regulated signaling in ", names(object.list)[2]))
#> Comparing communications on a merged object
gg1 + gg2

# Chord diagram
par(mfrow = c(1,3), xpd=TRUE)
netVisual_chord_gene(object.list[[2]], sources.use =  "F2", targets.use =c("Relma","Spp1+","F3","F2","Il1b+","Lining"), slot.name = 'net', net = net.up, lab.cex = 0.8, small.gap = 3.5, title.name = paste0("Up-regulated signaling in ", names(object.list)[1]))
netVisual_chord_gene(object.list[[1]], sources.use =  "F2", targets.use =c("Relma","Spp1+","F3","F2","Il1b+","Lining"), slot.name = 'net', net = net.down, lab.cex = 0.8, small.gap = 3.5, title.name = paste0("Down-regulated signaling in ", names(object.list)[2]))
netVisual_chord_gene(object.list[[3]], sources.use =  "F2", targets.use =c("Relma","Spp1+","F3","F2","Il1b+","Lining"), slot.name = 'net', net = net.up, lab.cex = 0.8, small.gap = 3.5, title.name = paste0("Up-regulated signaling in ", names(object.list)[3]))

net.up = net.up[complete.cases(net.up), ]

# visualize the enriched ligands in the first condition
computeEnrichmentScore(net.down, species = 'mouse')

# visualize the enriched ligands in the second condition
computeEnrichmentScore(net.up, species = 'mouse')


# Part IV: Visually compare cell-cell communication using Hierarchy plot, Circle plot or Chord diagram

cols_d9 =c( "Vsig4+" = "#1F78B4",
         "Ifn+"= "#CAB2D6",
         "Relma"= "#FF7F00",
          "Aqp1+"= "#999999",
         "Spp1+"="#33A02C",
         "Il1b+"= "#E31A1C",
          "Stmn1+"= "#B2DF8A",
         "MHC-II+"= "#44AA99",
          "Acp5+"="#A6CEE3",
          "Ccr7+" ="#6A3D9A",
         "Retnlg+"= "#F0E442",
         "F1" ="#80B1D3" ,
         "F2"= "#666666",
          "F3" = "#FB8072",
          "F4" = "#B3DE69",
         "F5 (lining)" = "#BC80BD",
         "Ccl11+" = "#FDBF6F",
          "Chondrocytes" = "#D9D9D9",
          "Osteoblasts" = "#8DD3C7",
         # "Vascular Cells"="#FCCDE5",
          "Pericytes" = "#FFED6F",
          "ECM-rich" = "#CCEBC5"
  )

# levels(object.list[[i]]@idents) = c("Vsig4+","Ifn+","Relma","Aqp1+","Spp1+","Il1b+","Stmn1+","MHC-II+","Acp5+","Ccr7+","Retnlg+","F3","F2","F4","Chondrocytes","Osteoblasts","Vascular Cells","F5 (lining)","F1","Ccl11+","Pericytes","ECM-rich")
# levels(object.list[[i]]@idents) = c("Vsig4+","Ifn+","Relma","Aqp1+","Spp1+","Il1b+","Stmn1+","MHC-II+","Acp5+","Ccr7+","Retnlg+","F3","F2","F4","Chondrocytes","Osteoblasts","Vascular Cells","F5 (lining)","F1","Ccl11+","Pericytes","ECM-rich")


pathways.show <- c("SPP1") 
weight.max <- getMaxWeight(object.list, slot.name = c("netP"), attribute = pathways.show) # control the edge weights across different datasets
pdf("~/recovery/Manuscripts/plots/Ccl2_signalling.pdf", width = 20, height = 5)
par(mfrow = c(1,3), xpd=TRUE)
# for (i in 1:length(object.list)) {
#   # levels(object.list[[i]]@idents) = c("Vsig4+","Ifn+","Relma","Aqp1+","Spp1+","Il1b+","Stmn1+","MHC-II+","Acp5+","Ccr7+","Retnlg+","F3","F2","F4","Chondrocytes","Osteoblasts","Vascular Cells","F5 (lining)","F1","Ccl11+","Pericytes","ECM-rich")
#   cols_use = cols[names(cols) %in% object.list[[i]]@idents]
#   netVisual_aggregate(object.list[[i]],color.use = cols, signaling = pathways.show, layout = "circle", edge.weight.max = weight.max[1], edge.width.max = 10, signaling.name = paste(pathways.show, names(object.list)[i]), idents.use = c("Vsig4+","Ifn+","Relma","Aqp1+","Spp1+","Il1b+","Stmn1+","MHC-II+","Acp5+","Ccr7+","Retnlg+","F3","F2","F4","Chondrocytes","Osteoblasts","F5 (lining)","F1","Ccl11+","Pericytes","ECM-rich"))
# }
for (i in 1:1){
netVisual_aggregate(object.list[[1]],color.use = cols_d0_d5, signaling = pathways.show, layout = "circle", edge.weight.max = weight.max[1], edge.width.max = 10, signaling.name = paste(pathways.show, names(object.list)[1]), idents.use = c("Vsig4+","Ifn+","Relma","Aqp1+","Spp1+","Il1b+","Stmn1+","MHC-II+","Acp5+","Ccr7+","Retnlg+","F3","F2","F4","Chondrocytes","Osteoblasts","F5 (lining)","F1","Ccl11+","Pericytes","ECM-rich"))
netVisual_aggregate(object.list[[2]],color.use = cols_d0_d5, signaling = pathways.show, layout = "circle", edge.weight.max = weight.max[1], edge.width.max = 10, signaling.name = paste(pathways.show, names(object.list)[2]), idents.use = c("Vsig4+","Ifn+","Relma","Aqp1+","Spp1+","Il1b+","Stmn1+","MHC-II+","Acp5+","Ccr7+","Retnlg+","F3","F2","F4","Chondrocytes","Osteoblasts","F5 (lining)","F1","Ccl11+","Pericytes","ECM-rich"))
netVisual_aggregate(object.list[[3]],color.use = cols_d9, signaling = pathways.show, layout = "circle", edge.weight.max = weight.max[1], edge.width.max = 10, signaling.name = paste(pathways.show, names(object.list)[3]), idents.use = c("Vsig4+","Ifn+","Relma","Aqp1+","Spp1+","Il1b+","Stmn1+","MHC-II+","Acp5+","Ccr7+","Retnlg+","F3","F2","F4","Chondrocytes","Osteoblasts","F5 (lining)","F1","Ccl11+","Pericytes","ECM-rich"))
}
dev.off()
# (1) show all the significant interactions (L-R pairs) from some cell groups (defined by 'sources.use') to other cell groups (defined by 'targets.use')
## Spp1 => 20 for day9 | Spp1 => 19 for day5
pdf("~/recovery/Manuscripts/plots/Spp1_LR_signalling_d5.pdf", width = 5, height = 4)
netVisual_bubble(object.list$d5, sources.use = 19, targets.use = c(9,10,11,12,13), remove.isolate = FALSE, signaling = pathways.show)
dev.off()
pdf("~/recovery/Manuscripts/plots/Spp1_LR_signalling_d9.pdf", width = 5, height = 4)
netVisual_bubble(object.list$d9, sources.use = 20, targets.use = c(9,10,11,12,13), remove.isolate = FALSE, signaling = pathways.show)
dev.off()
#> Comparing communications on a single object
pdf("~/recovery/Manuscripts/plots/Spp1_LR_signalling_d5d9.pdf", width = 5, height = 3)
netVisual_bubble(cellchat,comparison = c(2,3), sources.use = "Spp1+", targets.use = c("F1","F2","F3","F4","F5 (lining)"), remove.isolate = FALSE, signaling = pathways.show)
dev.off()

pdf("~/recovery/Manuscripts/plots/ccl_signalling_fromF2.pdf", width = 5, height = 3)
netVisual_bubble(cellchat,comparison = c(1,2,3), sources.use = c("F2"), targets.use = c("Vsig4+","Il1b+","Spp1+","MHC-II+","Relma"), remove.isolate = FALSE, signaling = pathways.show)
dev.off()
pdf("~/recovery/Manuscripts/plots/ccl_signalling_fromIL1b.pdf", width = 5, height = 3)
netVisual_bubble(cellchat,comparison = c(2,3), sources.use = c("Il1b+"), targets.use = c("Vsig4+","Il1b+","Spp1+","MHC-II+","Relma"), remove.isolate = FALSE, signaling = pathways.show)
dev.off()

pdf("~/recovery/Manuscripts/plots/fgf_signalling_fromF2.pdf", width = 7, height = 2)
netVisual_bubble(cellchat,comparison = c(1,2,3), sources.use = c("F2"),sort.by.target = T, targets.use = c("F1","F3","F4","F5 (lining)","Aqp1+","Relma","Vsig4+","Stmn1+"), remove.isolate = FALSE, signaling = pathways.show)
dev.off()

pdf("~/recovery/Manuscripts/plots/Spp1_LR_pair_d5.pdf", width = 5, height = 4)
test = netAnalysis_contribution(cellchat_d5, signaling = pathways.show)
dev.off()
pdf("~/recovery/Manuscripts/plots/Spp1_LR_pair_d9.pdf", width = 5, height = 4)
netAnalysis_contribution(cellchat_d9, signaling = pathways.show) +theme(axis.text.x = element_text(0, 0.5, 1))
dev.off()

pathways.show = c("IL1")
test = netAnalysis_contribution(cellchat_d0, signaling = pathways.show, return.data = T)
## Remove all contributions with less than 1%
test$LR.contribution = test$LR.contribution[which(test$LR.contribution$contribution > 0.01),]
pdf("~/recovery/Manuscripts/plots/Spp1_LR_pair_d0.pdf", width = 7, height = 4)
ggplot(test$LR.contribution, aes(x = reorder(name, contribution), y = contribution)) +
  geom_bar(stat = "identity", fill = "grey35", width = 0.8) +
  coord_flip() +  # Flip coordinates for better readability
  labs(x = NULL, y = "Relative Contribution",title = "") +
  theme_void() +  # Remove background
  theme(
    panel.grid = element_blank(),  # Remove gridlines
    axis.line = element_line(color = "black", size = 1.2),  # Thicker axis lines
    axis.text.y = element_text(color = "black", size = 12, margin = margin(r = 8)),  # Adjust y-axis font size and spacing
    axis.text.x = element_text(color = "black", size = 12, margin = margin(t = 8)),  # Adjust x-axis font size and move labels down
    axis.title.y = element_blank(),  # Remove y-axis label
    axis.title.x = element_text(color = "black", size = 14)  # Adjust x-axis title font size
  )
dev.off()




object.list$d9 <- netAnalysis_computeCentrality(object.list$d9, slot.name = "netP") # the slot 'netP' means the inferred intercellular communication network of signaling pathways
# Visualize the computed centrality scores using heatmap, allowing ready identification of major signaling roles of cell groups
netAnalysis_signalingRole_network(object.list$d9, signaling = c("SPP1"), width = 20, height = 10, font.size = 10)
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP") # the slot 'netP' means the inferred intercellular communication network of signaling pathways
# Visualize the computed centrality scores using heatmap, allowing ready identification of major signaling roles of cell groups
netAnalysis_signalingRole_network(cellchat, signaling = c("IL1"), width = 20, height = 10, font.size = 10)


netVisual_chord_cell(object.list$d5, signaling = c("IL1"))
pdf("~/recovery/Manuscripts/plots/Il1_signalling_heatmap_d9.pdf", width = 5.5, height = 4)
netVisual_heatmap(object.list$d9, signaling = c("SPP1"),color.use = cols[levels(object.list$d9@idents)] ,color.heatmap = "Reds",  row.show = c(2,6,14,15,18,19,20,21))
dev.off()


pathways.show <- c("FGF") 
par(mfrow = c(1,3), xpd=TRUE)
ht <- list()
for (i in 1:length(object.list)) {
  ht[[i]] <- netVisual_heatmap(object.list[[i]], signaling = pathways.show, color.heatmap = "Reds",title.name = paste(pathways.show, "signaling ",names(object.list)[i]))
}
#> Do heatmap based on a single object 
#> 
#> Do heatmap based on a single object
ComplexHeatmap::draw(ht[[1]] + ht[[2]], ht_gap = unit(0.5, "cm"))

# Chord diagram
pathways.show <- c("IL6") 
par(mfrow = c(1,2), xpd=TRUE)
for (i in 1:length(object.list)) {
  netVisual_aggregate(object.list[[i]], signaling = pathways.show, layout = "chord", signaling.name = paste(pathways.show, names(object.list)[i]))
}



# Chord diagram
group.cellType <- c(rep("FIB", 4), rep("DC", 4), rep("TC", 4)) # grouping cell clusters into fibroblast, DC and TC cells
names(group.cellType) <- levels(object.list[[1]]@idents)
pathways.show <- c("IL6") 
par(mfrow = c(1,2), xpd=TRUE)
for (i in 1:length(object.list)) {
  netVisual_chord_cell(object.list[[i]], signaling = pathways.show, group = group.cellType, title.name = paste0(pathways.show, " signaling network - ", names(object.list)[i]))
}
#> Plot the aggregated cell-cell communication network at the signaling pathway level
#> Plot the aggregated cell-cell communication network at the signaling pathway level

par(mfrow = c(1, 2), xpd=TRUE)
# compare all the interactions sending from Inflam.FIB to DC cells
for (i in 1:length(object.list)) {
  netVisual_chord_gene(object.list[[i]], sources.use = 4, targets.use = c(5:8), lab.cex = 0.5, title.name = paste0("Signaling from Inflam.FIB - ", names(object.list)[i]))
}



# compare all the interactions sending from fibroblast to inflamatory immune cells
par(mfrow = c(1, 2), xpd=TRUE)
for (i in 1:length(object.list)) {
  netVisual_chord_gene(object.list[[i]], sources.use = c(1,2, 3, 4), targets.use = c(8,10),  title.name = paste0("Signaling received by Inflam.DC and .TC - ", names(object.list)[i]), legend.pos.x = 10)
}


# show all the significant signaling pathways from fibroblast to immune cells
par(mfrow = c(1, 2), xpd=TRUE)
for (i in 1:length(object.list)) {
  netVisual_chord_gene(object.list[[i]], sources.use = c(1,2,3,4), targets.use = c(5:11),slot.name = "netP", title.name = paste0("Signaling pathways sending from fibroblast - ", names(object.list)[i]), legend.pos.x = 10)
}



# Part V: Compare the signaling gene expression distribution between different datasets

cellchat@meta$datasets = factor(cellchat@meta$datasets, levels = c("NL", "LS")) # set factor level
plotGeneExpression(cellchat, signaling = "IL6", split.by = c("datasets","tp"), colors.ggplot = T)
#> The default behaviour of split.by has changed.
#> Separate violin plots are now plotted side-by-side.
#> To restore the old behaviour of a single split violin,
#> set split.plot = TRUE.
#>       
#> This message will be shown once per session.
#> Scale for 'y' is already present. Adding another scale for 'y', which will
#> replace the existing scale.
#> Scale for 'y' is already present. Adding another scale for 'y', which will
#> replace the existing scale.
#> Scale for 'y' is already present. Adding another scale for 'y', which will
#> replace the existing scale.

## CellchatDB

CellChatDB <- CellChatDB.human # set CellChatDB <- CellChatDB.human if working on the human dataset
interaction_input <- CellChatDB$interaction
complex_input <- CellChatDB$complex
cofactor_input <- CellChatDB$cofactor
geneInfo <- CellChatDB$geneInfo


interaction_input[which(grepl("FGF",interaction_input$pathway_name)),]$pathway_name = interaction_input[which(grepl("FGF",interaction_input$pathway_name)),]$ligand
interaction_input[which(grepl("CCL",interaction_input$pathway_name)),]$pathway_name = interaction_input[which(grepl("CCL",interaction_input$pathway_name)),]$ligand

# interaction_input[which(grepl("Fgf",interaction_input$pathway_name)),]$pathway_name = interaction_input[which(grepl("FGF",interaction_input$pathway_name)),]$ligand
interaction_input[length(interaction_input$interaction_name)+1,] = c("Il1B_IL1R1","IL1","Il1b","Il1r1","IL","antagonist","","","PMID:  20086235","Secreted Signaling","Il1b -Il1r1","FALSE","Il1b","IL-1","Cytoplasm, Secreted Cytosol, Lysosome, Extracellular exosome","Reference proteome, Lipoprotein, Nucleus, Phosphoprotein, Secreted, Myristate, Mitogen, Direct protein sequencing, Pyrogen, Cytoplasm, 3D-structure, Inflammatory response, Cytokine, Acetylation, Glycoprotein","cytokine","FALSE","Il1r1","Interleukin-1 receptor","Cell membrane, Secreted, Membrane"," Immunity, Membrane, Secreted, Disulfide bond, Transmembrane, Receptor, Alternative splicing, Glycoprotein, Hydrolase, Reference proteome, Signal, Immunoglobulin domain, Cell membrane, Innate immunity, Transmembrane helix, Phosphoprotein, 3D-structure, NAD, Inflammatory response, Repeat","Receptors","CytokineR;IG;Type1","","cytokine","TRUE","CellChatDB v1")
# interaction_input[length(interaction_input$interaction_name)+1,] = c("Il1B_IL1R2","IL1","Il1b","Il1r2","IL","antagonist","","","PMID:  20086235","Secreted Signaling","Il1b -Il1r2","FALSE","Il1b","IL-1","Cytoplasm, Secreted Cytosol, Lysosome, Extracellular exosome","Reference proteome, Lipoprotein, Nucleus, Phosphoprotein, Secreted, Myristate, Mitogen, Direct protein sequencing, Pyrogen, Cytoplasm, 3D-structure, Inflammatory response, Cytokine, Acetylation, Glycoprotein","cytokine","FALSE","Il1r2","Interleukin-1 receptor","Cell membrane, Secreted, Membrane"," Immunity, Membrane, Secreted, Disulfide bond, Transmembrane, Receptor, Alternative splicing, Glycoprotein, Hydrolase, Reference proteome, Signal, Immunoglobulin domain, Cell membrane, Innate immunity, Transmembrane helix, Phosphoprotein, 3D-structure, NAD, Inflammatory response, Repeat","Receptors","CytokineR;IG;Type1","","cytokine","TRUE","CellChatDB v1")

interaction_input[length(interaction_input$interaction_name)+1,] <- c(
  interaction_name = "IL1B_IL1R1_IL1RAcP",  pathway_name = "IL1",  ligand = "IL-1β",  receptor = "IL-1R1",  agonist = "IL-1β",  antagonist = "IL-1Ra",  co_A_receptor = "IL-1RAcP",  co_I_receptor = "IL-1R2",  evidence = "Structural (PDB: 4DEP), Functional",  annotation = "Canonical signaling complex",  interaction_name_2 = "IL1B_IL1R1",  is_neurotransmitter = "No",  ligand.symbol = "Il1b",  ligand.family = "IL-1 family",  ligand.location = "Secreted",  ligand.keyword = "Cytokine",  ligand.secreted_type = "Soluble",  ligand.transmembrane = "No",  receptor.symbol = "Il1r1",  receptor.family = "IL-1 receptor family",  receptor.location = "Membrane",  receptor.keyword = "Cytokine receptor",  receptor.surfaceome_main = "Yes",  receptor.surfaceome_sub = "Yes",  receptor.adhesome = "No",  receptor.secreted_type = "No",  receptor.transmembrane = "Yes",  version = "1.0"
)

interaction_input[length(interaction_input$interaction_name)+1,] <- c(
  interaction_name = "IL1B_IL1R2_IL1RAcP",  pathway_name = "IL1",  ligand = "IL-1β",  receptor = "IL-1R2",  agonist = "IL-1β",  antagonist = "IL-1Ra",  co_A_receptor = "IL-1RAcP",  co_I_receptor = "IL-1R1",  evidence = "Structural (PDB: 3O4O), Functional",  annotation = "Decoy receptor complex",  interaction_name_2 = "IL1B_IL1R2",  is_neurotransmitter = "No",  ligand.symbol = "Il1b",  ligand.family = "IL-1 family",  ligand.location = "Secreted",  ligand.keyword = "Cytokine",  ligand.secreted_type = "Soluble",  ligand.transmembrane = "No",  receptor.symbol = "Il1r2",  receptor.family = "IL-1 receptor family",  receptor.location = "Membrane",  receptor.keyword = "Decoy receptor",  receptor.surfaceome_main = "Yes",  receptor.surfaceome_sub = "Yes",  receptor.adhesome = "No",  receptor.secreted_type = "Yes",  receptor.transmembrane = "No",  version = "1.0"
)

interaction_input[length(interaction_input$interaction_name)+1,] <- c(  interaction_name = "IL1Ra_IL1R1",  pathway_name = "IL-1 signaling",  ligand = "IL-1Ra",  receptor = "IL-1R1",  agonist = "None",  antagonist = "IL-1Ra",  co_A_receptor = "IL-1RAcP",  co_I_receptor = "IL-1R2",  evidence = "Functional",  annotation = "Competitive antagonist",  interaction_name_2 = "IL1Ra_IL1R1",  is_neurotransmitter = "No",  ligand.symbol = "Il1rn",  ligand.family = "IL-1 family",  ligand.location = "Secreted",  ligand.keyword = "Antagonist",  ligand.secreted_type = "Soluble",  ligand.transmembrane = "No",  receptor.symbol = "Il1r1",  receptor.family = "IL-1 receptor family",  receptor.location = "Membrane",  receptor.keyword = "Cytokine receptor",  receptor.surfaceome_main = "Yes",  receptor.surfaceome_sub = "Yes",  receptor.adhesome = "No",  receptor.secreted_type = "No",  receptor.transmembrane = "Yes",  version = "1.0"
)

interaction_input[length(interaction_input$interaction_name)+1,] <- c(
  interaction_name = "IL1A_IL1R1_IL1RAcP",  pathway_name = "IL1",  ligand = "IL-1α",receptor = "IL-1R1",agonist = "IL-1α",
  antagonist = "IL-1Ra",  co_A_receptor = "IL-1RAcP",  co_I_receptor = "IL-1R2",  evidence = "Structural (PDB: 4DEP), Functional",  annotation = "Canonical signaling complex",  interaction_name_2 = "IL1A_IL1R1",  is_neurotransmitter = "No",  ligand.symbol = "Il1a",  ligand.family = "IL-1 family",  ligand.location = "Secreted",  ligand.keyword = "Cytokine",  ligand.secreted_type = "Soluble",  ligand.transmembrane = "No",  receptor.symbol = "Il1r1",  receptor.family = "IL-1 receptor family",  receptor.location = "Membrane",  receptor.keyword = "Cytokine receptor",  receptor.surfaceome_main = "Yes",  receptor.surfaceome_sub = "Yes",  receptor.adhesome = "No",  receptor.secreted_type = "No",  receptor.transmembrane = "Yes",  version = "1.0"
)

interaction_input[length(interaction_input$interaction_name)+1,]  <- c(
  interaction_name = "IL18_IL18R1_IL18RAP",  pathway_name = "IL1",  ligand = "IL-18",  receptor = "IL-18R1",  agonist = "IL-18",  antagonist = "IL-18BP",  co_A_receptor = "IL-18RAP",  co_I_receptor = "None",  evidence = "Functional",  annotation = "Canonical signaling complex",  interaction_name_2 = "IL18_IL18R1",  is_neurotransmitter = "No",  ligand.symbol = "Il18",  ligand.family = "IL-1 family",  ligand.location = "Secreted",  ligand.keyword = "Cytokine",  ligand.secreted_type = "Soluble",  ligand.transmembrane = "No",  receptor.symbol = "Il18r1",  receptor.family = "IL-1 receptor family",  receptor.location = "Membrane",  receptor.keyword = "Cytokine receptor",  receptor.surfaceome_main = "Yes",  receptor.surfaceome_sub = "Yes",  receptor.adhesome = "No",  receptor.secreted_type = "No",  receptor.transmembrane = "Yes",  version = "1.0"
)

interaction_input[length(interaction_input$interaction_name)+1,]  <- c(
  interaction_name = "IL33_IL1RL1_IL1RAcP",  pathway_name = "IL1",  ligand = "IL-33",  receptor = "IL1RL1",  agonist = "IL-33",  antagonist = "sST2",  co_A_receptor = "IL-1RAcP",  co_I_receptor = "None",  evidence = "Functional",  annotation = "Canonical signaling complex",  interaction_name_2 = "IL33_IL1RL1",  is_neurotransmitter = "No",  ligand.symbol = "Il33",  ligand.family = "IL-1 family",  ligand.location = "Secreted",  ligand.keyword = "Cytokine",  ligand.secreted_type = "Soluble",  ligand.transmembrane = "No",  receptor.symbol = "Il1rl1",  receptor.family = "IL-1 receptor family",  receptor.location = "Membrane",  receptor.keyword = "Cytokine receptor",  receptor.surfaceome_main = "Yes",  receptor.surfaceome_sub = "Yes",  receptor.adhesome = "No",  receptor.secreted_type = "No",  receptor.transmembrane = "Yes",  version = "1.0"
)

interaction_input[length(interaction_input$interaction_name)+1,] <- c(
  interaction_name = "IL37_IL18R1_SIGIRR",  pathway_name = "IL1",  ligand = "IL-37",  receptor = "IL-18R1",  agonist = "IL-37",  antagonist = "None",  co_A_receptor = "SIGIRR",  co_I_receptor = "None",  evidence = "Functional",  annotation = "Anti-inflammatory signaling complex",  interaction_name_2 = "IL37_IL18R1",  is_neurotransmitter = "No",  ligand.symbol = "Il37",  ligand.family = "IL-1 family",  ligand.location = "Secreted",  ligand.keyword = "Anti-inflammatory",  ligand.secreted_type = "Soluble",  ligand.transmembrane = "No",  receptor.symbol = "Il18r1",  receptor.family = "IL-1 receptor family",  receptor.location = "Membrane",  receptor.keyword = "Cytokine receptor",  receptor.surfaceome_main = "Yes",  receptor.surfaceome_sub = "Yes",  receptor.adhesome = "No",  receptor.secreted_type = "No",  receptor.transmembrane = "Yes",  version = "1.0"
)

interaction_input[length(interaction_input$interaction_name)+1,]  <- c(
  interaction_name = "IL1R8_IL1R1",  pathway_name = "IL1",  ligand = "None",  receptor = "IL-1R1",  agonist = "None",  antagonist = "IL-1R8 (SIGIRR)",  co_A_receptor = "None",  co_I_receptor = "None",  evidence = "Functional",  annotation = "Negative regulator of IL-1 signaling",  interaction_name_2 = "IL1R8_IL1R1",  is_neurotransmitter = "No",  ligand.symbol = "None",  ligand.family = "None",  ligand.location = "N/A",  ligand.keyword = "N/A",  ligand.secreted_type = "N/A",  ligand.transmembrane = "N/A",  receptor.symbol = "Il1r1",  receptor.family = "IL-1 receptor family",  receptor.location = "Membrane",  receptor.keyword = "Cytokine receptor",  receptor.surfaceome_main = "Yes",  receptor.surfaceome_sub = "Yes",  receptor.adhesome = "No",  receptor.secreted_type = "No",  receptor.transmembrane = "Yes",  version = "1.0"
)


CellChatDB.mousenew <- list()
CellChatDB.mousenew$interaction <- interaction_input
CellChatDB.mousenew$complex <- complex_input
CellChatDB.mousenew$cofactor <- cofactor_input
CellChatDB.mousenew$geneInfo <- geneInfo


CellChatDB.humannew <- list()
CellChatDB.humannew$interaction <- interaction_input
CellChatDB.humannew$complex <- complex_input
CellChatDB.humannew$cofactor <- cofactor_input
CellChatDB.humannew$geneInfo <- geneInfo
