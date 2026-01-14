######################## ARCHr scATAC workflow ##################################################

# devtools::install_github("GreenleafLab/ArchR", ref="dev", repos = BiocManager::repositories(), upgrade = "never")
# 
# 
# detach("package:ArchR", unload=TRUE)
# library(ArchR)

library(ArchR)
set.seed(1)



addArchRLocking(locking = TRUE)
## Setting ArchRLocking to TRUE.
addArchRThreads(threads = 1) 
## Setting default number of Parallel threads to 1.

addArchRGenome("mm10")
## Setting default genome to mm10.

inputFiles <- c("~/recovery/Kroenke_scRNAseq/data/scATAC_seq_syno_fibro_macro/X204SC22033601-Z01-F001_01/raw_data/KK_68_2/countrun1/outs/fragments.tsv.gz",
                "~/recovery/Kroenke_scRNAseq/data/scATAC_seq_syno_fibro_macro/X204SC22033601-Z01-F001_02/raw_data/KK70_4/countrun1/outs/fragments.tsv.gz",
                "~/recovery/Kroenke_scRNAseq/data/scATAC_seq_syno_fibro_macro/X204SC22033601-Z01-F001_02/raw_data/KK70_6/countrun1/outs/fragments.tsv.gz"
                # "~/recovery/Kroenke_scRNAseq/data/scATAC_seq_syno_fibro_macro/X204SC22033601-Z01-F001_02/raw_data/KK_68_1/countrun1/outs/fragments.tsv.gz",
                # "~/recovery/Kroenke_scRNAseq/data/scATAC_seq_syno_fibro_macro/X204SC22033601-Z01-F001_02/raw_data/KK_70_3/countrun1/outs/fragments.tsv.gz",
                # "~/recovery/Kroenke_scRNAseq/data/scATAC_seq_syno_fibro_macro/X204SC22033601-Z01-F001_02/raw_data/KK_70_5/countrun1/outs/fragments.tsv.gz"
                )
names(inputFiles) <- c("m_d0","m_d5","m_d9")#,"f_d0","f_d5","f_d9")
names(inputFiles) <- c("m_d5","m_d9")#,"f_d0","f_d5","f_d9")


ArrowFiles <- createArrowFiles(
  inputFiles = inputFiles,
  sampleNames = names(inputFiles),
  minTSS = 4, #Dont set this too high because you can always increase later
  minFrags = 1000, 
  addTileMat = TRUE,
  addGeneScoreMat = TRUE
)

# Doublet Correction ##
doubScores <- addDoubletScores(
  input = ArrowFiles,
  k = 10, #Refers to how many cells near a "pseudo-doublet" to count.
  knnMethod = "UMAP", #Refers to the embedding to use for nearest neighbor search with doublet projection.
  LSIMethod = 1
)



projRA1 <- ArchRProject(
  ArrowFiles = ArrowFiles, 
  outputDirectory = "~/recovery/Kroenke_scRNAseq/data/scATAC_seq_syno_fibro_macro/ArchProj/",
  copyArrows = TRUE
)

getAvailableMatrices(projRA1)

## Subset ARchR Object ##
# idxSample <- BiocGenerics::which(projHeme1$Sample %in% "scATAC_BMMC_R1")
# projSubset <- subsetArchRProject(
#   ArchRProj = projHeme1,
#   cells = projHeme1$cellNames[idxSample],
#   outputDirectory = "ArchRSubset",
#   dropCells = TRUE,
#   force = TRUE
# )
# idxSample <- BiocGenerics::which(projHeme1$Sample %in% "scATAC_BMMC_R1")
# cellsSample <- projHeme1$cellNames[idxSample]
# projHeme1[cellsSample, ]

# idxPass <- which(projHeme1$TSSEnrichment >= 8)
# cellsPass <- projHeme1$cellNames[idxPass]
# projHeme1[cellsPass, ]

p1 <- plotGroups(
  ArchRProj = projRA1, 
  groupBy = "Sample", 
  colorBy = "cellColData", 
  name = "TSSEnrichment",
  plotAs = "ridges",
  baseSize = 10
)

p2 <- plotGroups(
  ArchRProj = projRA1, 
  groupBy = "Sample", 
  colorBy = "cellColData", 
  name = "TSSEnrichment",
  plotAs = "violin",
  alpha = 0.4,
  baseSize = 10,
  addBoxPlot = TRUE,
)
p1 <- plotFragmentSizes(ArchRProj = projRA1)
## ArchR logging to : ArchRLogs/ArchR-plotFragmentSizes-920ac6fda-Date-2025-02-06_Time-00-51-06.046969.log
## If there is an issue, please report to github with logFile!
## ArchR logging successful to : ArchRLogs/ArchR-plotFragmentSizes-920ac6fda-Date-2025-02-06_Time-00-51-06.046969.log
p1
p2 <- plotTSSEnrichment(ArchRProj = projRA1)
p2

plotPDF(p1,p2, name = "ATAC_QC_Fragsize_TSS.pdf", ArchRProj = projRA1, addDOC = FALSE, width = 5, height = 5)

# projRA1 <- saveArchRProject(ArchRProj = projRA1, outputDirectory = "Save-ProjHeme1", load = TRUE)
# projRA1 <- loadArchRProject(path = "./Save-ProjRA1")

projRA2 <- filterDoublets(projRA1)

length(getCellNames(ArchRProj = projRA1))

length(getCellNames(ArchRProj = projRA2))

projRA2 <- addIterativeLSI(
  ArchRProj = projRA2,
  useMatrix = "TileMatrix", 
  name = "IterativeLSI", 
  iterations = 2, 
  clusterParams = list( #See Seurat::FindClusters
    resolution = c(0.4), 
    sampleCells = 10000, 
    n.start = 10
  ), 
  varFeatures = 25000, 
  dimsToUse = 1:30
)

projRA2 <- addHarmony(
  ArchRProj = projRA2,
  reducedDims = "IterativeLSI",
  name = "Harmony",
  groupBy = "Sample"
)

projRA2 <- addClusters(
  input = projRA2,
  reducedDims = "IterativeLSI",
  method = "Seurat",
  name = "Clusters",
  resolution = 0.5,
  force = T
  
)


cM <- confusionMatrix(paste0(projRA2$Clusters), paste0(projRA2$Sample))
cM

library(pheatmap)
cM <- cM / Matrix::rowSums(cM)
p <- pheatmap::pheatmap(
  mat = as.matrix(cM), 
  color = paletteContinuous("whiteBlue"), 
  border_color = "black"
)
# pdf("~/recovery/Thesis/plots/scATAC_cM_clustering.pdf")
# p
# dev.off()

projRA2 <- addUMAP(
  ArchRProj = projRA2, 
  reducedDims = "IterativeLSI", 
  name = "UMAP", 
  nNeighbors = 30, 
  minDist = 0.3, 
  metric = "cosine",
  force = T
)

# Color by sample
p1 <- plotEmbedding(ArchRProj = projRA2, colorBy = "cellColData", name = "Sample", embedding = "UMAP")
# Color by cluster
p2 <- plotEmbedding(ArchRProj = projRA2, colorBy = "cellColData", name = "Clusters", embedding = "UMAP")

ggAlignPlots(p1, p2, type = "h")
# plotPDF(p1,p2, name = "Plot-UMAP-Sample-Clusters.pdf", ArchRProj = projRA2, addDOC = FALSE, width = 5, height = 5)


{
## Assess Harmony batch Correction ###
projRA2 <- addUMAP(
  ArchRProj = projRA2, 
  reducedDims = "Harmony", 
  name = "UMAPHarmony", 
  nNeighbors = 30, 
  minDist = 0.8, 
  metric = "cosine"
)
  # Color by Sample
  p3 <- plotEmbedding(ArchRProj = projRA2, colorBy = "cellColData", name = "Sample", embedding = "UMAPHarmony")
  # Color by cluster
  p4 <- plotEmbedding(ArchRProj = projRA2, colorBy = "cellColData", name = "Clusters", embedding = "UMAPHarmony")
  ggAlignPlots(p3, p4, type = "h")
}


## Marker Gene Identification
markersGS <- getMarkerFeatures(
  ArchRProj = projRA2, 
  useMatrix = "GeneScoreMatrix", 
  groupBy = "Clusters",
  bias = c("TSSEnrichment", "log10(nFrags)"),
  testMethod = "wilcoxon"
)

markerList <- getMarkers(markersGS, cutOff = "FDR <= 0.01 & Log2FC >= 1.25")
markerList$C6

markerGenes  <- c(
  "Spp1", 
  "Il1b", 
  "Tgfb1", "Vsig4","Stmn1", "Aqp1",
  "Arg1", "Retnla", "Acp5", "Cd14"

)

heatmapGS <- markerHeatmap(
  seMarker = markersGS, 
  cutOff = "FDR <= 0.01 & Log2FC >= 1.25", 
  labelMarkers = markerGenes,
  transpose = TRUE
)


ComplexHeatmap::draw(heatmapGS, heatmap_legend_side = "bot", annotation_legend_side = "bot")

heatmapGS@row_order <- c(10,11,12,3,4,5,1,2,6,8,7,9)
ComplexHeatmap::draw(heatmapGS, heatmap_legend_side = "bot", annotation_legend_side = "bot")



p <- plotEmbedding(
  ArchRProj = projRA2, 
  colorBy = "GeneScoreMatrix", 
  name = markerGenes, 
  embedding = "UMAP",
  quantCut = c(0.01, 0.95),
  imputeWeights = NULL
)


set.seed(1)


p <- plotBrowserTrack(
  ArchRProj = projRA2, 
  groupBy = "Clusters", 
  geneSymbol = markerGenes, 
  upstream = 50000,
  downstream = 50000
)

grid::grid.newpage()
grid::grid.draw(p$CD14)

##### Overlay previous scRNAseq clustering ################

#### Integration only works with Seurat Obejct v4.1.3 and Seurat 4.3.0 as well as non SCTransformed data
# remove.packages("SeuratObject")
# packageurl <- "http://cran.r-project.org/src/contrib/Archive/SeuratObject/SeuratObject_4.1.3.tar.gz"
# install.packages(packageurl, repos=NULL, type="source")
library(SeuratObject)

# remove.packages("Seurat")
# remotes::install_version(package = 'Seurat', version = package_version('4.3.0'))
library(Seurat)



seRNA <- readRDS("~/recovery/Kroenke_scRNAseq/data/fibro_macro_addition/seurat_objects/macrophages_combined_055_24062022.rds")
# Idents(seRNA) = seRNA$tp
# seRNA = subset(seRNA, idents  =c("day5","day9"))
Idents(seRNA) = seRNA$type
table(seRNA@meta.data$type)
# colnames(seRNA) <- gsub("-1", "", colnames(seRNA))
# Testing
seRNA = subset(seRNA, idents= c("Acp5+","Aqp1+","Ccr7+","Ifn induced","Il1b+","Lining","MHC-II+","Relma","Spp1+","Stmn1+"))
seRNA = NormalizeData(seRNA)
seRNA = ScaleData(seRNA)
# seRNA@meta.data$type = factor(seRNA@meta.data$type)
# seRNA@meta.data$type %>% levels()


projRA2 <- addGeneIntegrationMatrix(
  ArchRProj = projRA2, 
  useMatrix = "GeneScoreMatrix",
  matrixName = "GeneIntegrationMatrix",
  reducedDims = "IterativeLSI",
  seRNA = seRNA,
  addToArrow = FALSE,
  groupRNA = "type",
  nameCell = "predictedCell_Un",
  nameGroup = "predictedGroup_Un",
  nameScore = "predictedScore_Un"
)


cM <- as.matrix(confusionMatrix(projRA2$Clusters, projRA2$predictedGroup_Un))
p <- pheatmap::pheatmap(
  mat = as.matrix(cM), 
  color = paletteContinuous("whiteBlue"), 
  border_color = "black"
)
p


preClust <- colnames(cM)[apply(cM, 1 , which.max)]
cbind(preClust, rownames(cM)) #Assignments

unique(unique(projRA2$predictedGroup_Un))



projRA3 <- addGeneIntegrationMatrix(
  ArchRProj = projRA2, 
  useMatrix = "GeneScoreMatrix",
  matrixName = "GeneIntegrationMatrix",
  reducedDims = "IterativeLSI",
  seRNA = seRNA,
  addToArrow = TRUE,
  force= TRUE,
  # groupList = groupList,
  groupRNA = "type",
  nameCell = "predictedCell",
  nameGroup = "predictedGroup",
  nameScore = "predictedScore"
)

projRA3 <- addImputeWeights(projRA3)

markerGenes  <- c(
  "Retnla", 
  "Vsig4","Sparc",
  "Spp1", "Arg1","Il1b",
  "Stmn1", 
 "Aqp1","H2-Ab1"
)
markerGenes =c("Ctsk","Mmp9","Sparc","Ctsd","Hexb","Fxyd2","Pf4","Selenop")

p1 <- plotEmbedding(
  ArchRProj = projRA5, 
  colorBy = "GeneIntegrationMatrix", 
  name = markerGenes, 
  continuousSet = "horizonExtra",
  embedding = "UMAP",
  imputeWeights = getImputeWeights(projRA5)
)
p1
p2 <- plotEmbedding(
  ArchRProj = projRA5, 
  colorBy = "GeneScoreMatrix", 
  continuousSet = "horizonExtra",
  name = markerGenes, 
  embedding = "UMAP",
  imputeWeights = getImputeWeights(projRA5)
)
p1c <- lapply(p1, function(x){
  x + guides(color = FALSE, fill = FALSE) + 
    theme_ArchR(baseSize = 6.5) +
    theme(plot.margin = unit(c(0, 0, 0, 0), "cm")) +
    theme(
      axis.text.x=element_blank(), 
      axis.ticks.x=element_blank(), 
      axis.text.y=element_blank(), 
      axis.ticks.y=element_blank()
    )
})

p2c <- lapply(p2, function(x){
  x + guides(color = FALSE, fill = FALSE) + 
    theme_ArchR(baseSize = 6.5) +
    theme(plot.margin = unit(c(0, 0, 0, 0), "cm")) +
    theme(
      axis.text.x=element_blank(), 
      axis.ticks.x=element_blank(), 
      axis.text.y=element_blank(), 
      axis.ticks.y=element_blank()
    )
})
pdf("~/recovery/Thesis/plots/markerGenes_ScoreMatrix.pdf", height = 15, width = 15)
do.call(cowplot::plot_grid, c(list(ncol = 3), p1c))
dev.off()
do.call(cowplot::plot_grid, c(list(ncol = 3), p2c))



cM <- confusionMatrix(projRA3$Clusters, projRA3$predictedGroup)
labelOld <- rownames(cM)
labelOld
labelNew <- c("Aqp1+","Lining","Spp1+","?","Relma","MHC-II+","Acp5","Spp1+","Il1b+","Relma","Stmn1+","?","Lining")
labelNew

# Mapping of scRNAseq to scATACseq
p <- pheatmap::pheatmap(
  mat = as.matrix(cM), 
  color = paletteContinuous("whiteBlue"), 
  border_color = "black"
)
p

projRA3$Clusters2 <- mapLabels(projRA3$Clusters, newLabels = labelNew, oldLabels = labelOld)
p1 <- plotEmbedding(projRA3, colorBy = "cellColData", name = "Clusters2")
p1

# projRA3 <- saveArchRProject(ArchRProj = projRA3, outputDirectory = "Save-ProjRAe3", load = TRUE)


projRA4 <- addGroupCoverages(ArchRProj = projRA3, groupBy = "Clusters2")
projRA4@projectMetadata$GroupCoverages$Clusters2$coverageMetadata
groups <- addGroupCoverages(ArchRProj = projRA3, groupBy = "Clusters2", returnGroups = TRUE)


## Peak Calling

pathToMacs2 <- findMacs2()

projRA5 <- addReproduciblePeakSet(
  ArchRProj = projRA5,
  groupBy = "Clusters",
  pathToMacs2 = "/home/chambedd/anaconda3/envs/archr-env-pure/bin/macs2"
)
# projRA4 <- addReproduciblePeakSet(
#   ArchRProj = projRA4,
#   groupBy = "Clusters2",
#   pathToMacs2 = "/home/chambedd/recovery/apps/MACS2-2.2.9.1/bin/macs2-wrapper.sh"
# )


getPeakSet(projRA4)

# projRA4 <- saveArchRProject(ArchRProj = projRA4, outputDirectory = "Save-ProjRA4", load = TRUE)

projRA5 <- addPeakMatrix(projRA4)
projRA5 <- subsetArchRProject(
  ArchRProj = projRA5,
  cells = rownames(getCellColData(projRA5))[getCellColData(projRA5, "Clusters2")[,1] != "?"], 
  outputDirectory = "projRA5_subset",
  dropCells = TRUE,
  force = T
)
projRA5 <- subsetArchRProject(
  ArchRProj = projRA5,
  cells = rownames(getCellColData(projRA5))[getCellColData(projRA5, "Clusters2")[,1] != "Acp5"], 
  outputDirectory = "projRA5_subset",
  dropCells = TRUE,
  force = T
)
table(getCellColData(projRA5, "Clusters2"))

markerPeaks <- getMarkerFeatures(
  ArchRProj = projRA5, 
  useMatrix = "PeakMatrix", 
  groupBy = "Clusters2",
  bias = c("TSSEnrichment", "log10(nFrags)"),
  testMethod = "wilcoxon",
  useGroups = c("Spp1+", "Il1b+"),
  bgdGroups = c("Spp1+","Il1b+")
)
markerPeaks <- getMarkerFeatures(
  ArchRProj = projRA5, 
  useMatrix = "PeakMatrix", 
  groupBy = "Clusters2",
  bias = c("TSSEnrichment", "log10(nFrags)"),
  testMethod = "wilcoxon"
)


heatmapPeaks <- markerHeatmap(
  seMarker = markerPeaks, 
  cutOff = "FDR <= 0.1 & Log2FC >= 0.5",
  transpose = TRUE
)
dev.off()
draw(heatmapPeaks, heatmap_legend_side = "bot", annotation_legend_side = "bot")

pma <- plotMarkers(seMarker = markerPeaks, name = "Spp1+", cutOff = "FDR <= 0.1 & Log2FC >= 1", plotAs = "MA")
pma

pv <- plotMarkers(seMarker = markerPeaks, name = "Spp1+", cutOff = "FDR <= 0.1 & Log2FC >= 1 | Log2FC <= -1 & FDR <= 0.1", plotAs = "Volcano")
pv

p <- plotBrowserTrack(
  ArchRProj = projRA5, 
  groupBy = "Clusters2", 
  geneSymbol = c("Junb","Jund","Bach1","Bach2","Nfkb1","Runx1"),
  features =  getMarkers(markerPeaks, cutOff = "FDR <= 0.1 & Log2FC >= 1", returnGR = TRUE)["Spp1+"],
  upstream = 50000,
  downstream = 50000
)


grid::grid.newpage()
grid::grid.draw(p$Runx1)


projRA5 <- addMotifAnnotations(ArchRProj = projRA5, motifSet = "cisbp", name = "Motif", force =T)


pSet <- getPeakSet(ArchRProj = projRA5)
pSet$name <- paste(seqnames(pSet), start(pSet), end(pSet), sep = "_")


matches <- getMatches(ArchRProj = projRA5, name = "Motif")
rownames(matches) <- paste(seqnames(matches), start(matches), end(matches), sep = "_")
matches <- matches[pSet$name]


gr <- GRanges(seqnames = c("chr19"), ranges = IRanges(start = c(33792929), end = c(33794030)))

queryHits <- queryHits(findOverlaps(query = pSet, subject = gr, type = "within"))

colnames(matches)[which(assay(matches[queryHits,]))]




motifsUp <- peakAnnoEnrichment(
  seMarker = markerPeaks,
  ArchRProj = projRA5,
  peakAnnotation = "Motif",
  cutOff = "FDR <= 0.1 & Log2FC >= 0.5 | Log2FC <=-0.5 & FDR <= 0.1"
)
motifsUp <- peakAnnoEnrichment(
  seMarker = markerPeaks,
  ArchRProj = projRA5,
  peakAnnotation = "Motif",
  cutOff = "FDR <= 0.1 & Log2FC >= 0.5"
)


df <- data.frame(TF = rownames(motifsUp), mlog10Padj = assay(motifsUp)[,1], log2FC = assay(motifsUp)[1])
df <- df[order(df$mlog10Padj, decreasing = TRUE),]
df$rank <- seq_len(nrow(df))

head(df)

ggUp <- ggplot(df, aes(rank, mlog10Padj, color = mlog10Padj)) + 
  geom_point(size = 1) +
  ggrepel::geom_label_repel(
    data = df[rev(seq_len(30)), ], aes(x = rank, y = mlog10Padj, label = TF), 
    size = 3,
    nudge_x = 2,
    color = "black"
  ) + theme_ArchR() + 
  ylab("-log10(P-adj) Motif Enrichment") + 
  xlab("Rank Sorted TFs Enriched") +
  scale_color_gradientn(colors = paletteContinuous(set = "greyMagma"))
  # scale_color_gradientn(colors = paletteContinuous(set = "comet"))
ggUp


motifsDo <- peakAnnoEnrichment(
  seMarker = markerPeaks,
  ArchRProj = projRA5,
  peakAnnotation = "Motif",
  cutOff = "FDR <= 0.1 & Log2FC <= -0.5"
)
df <- data.frame(TF = rownames(motifsDo), mlog10Padj = assay(motifsDo)[,1])
df <- df[order(df$mlog10Padj, decreasing = TRUE),]
df$rank <- seq_len(nrow(df))
head(df)


ggDo <- ggplot(df, aes(rank, mlog10Padj, color = mlog10Padj)) + 
  geom_point(size = 1) +
  ggrepel::geom_label_repel(
    data = df[rev(seq_len(30)), ], aes(x = rank, y = mlog10Padj, label = TF), 
    size = 3,
    nudge_x = 2,
    color = "black"
  ) + theme_ArchR() + 
  ylab("-log10(FDR) Motif Enrichment") +
  xlab("Rank Sorted TFs Enriched") +
  scale_color_gradientn(colors = paletteContinuous(set = "greyMagma"))
  # scale_color_gradientn(colors = paletteContinuous(set = "comet"))
ggDo

pdf("~/recovery/Thesis/plots/MotifsDn_Spp.pdf")
ggDo
dev.off()
# Motif enrichment in Marker Peaks
enrichMotifs <- peakAnnoEnrichment(
  seMarker = markerPeaks,
  ArchRProj = projRA5,
  peakAnnotation = "Motif",
  cutOff = "FDR <= 0.1 & Log2FC >= 0.5"
)
heatmapEM <- plotEnrichHeatmap(enrichMotifs, n = 7, transpose = TRUE, clusterCols = F)

# Drop Acp5 column, keep all motifs
enrichMotifs.noAcp5 <- enrichMotifs[, colnames(enrichMotifs) != "Acp5"]

# Plot the heatmap
p <- plotEnrichHeatmap(enrichMotifs.noAcp5, transpose = T, n = 7, pal = paletteContinuous(set = "greyMagma", n = 100))
p

pdf("~/recovery/Thesis/plots/Heatmap_peak_markers.pdf", width = 19, height = 5)
ComplexHeatmap::draw(p, heatmap_legend_side = "bot", annotation_legend_side = "bot")
dev.off()

## Footprinting ##

motifPositions <- getPositions(projRA5)


motifs <- c("Smarcc1","Bach1","Fos","Fosb","Junb","Jund","Runx1","Runx2","Runx3","Nfkb1","Rel","Rela")
# motifs <- c("Smarcc1","Bach1","Fos","Fosb","Junb","Jund")

markerMotifs <- unlist(lapply(motifs, function(x) grep(x, names(motifPositions), value = TRUE)))
markerMotifs <- markerMotifs[markerMotifs %ni% "SREBF1_22"]
markerMotifs

if(is.null(projRA5@projectMetadata$GroupCoverages$Clusters2)){
  projRA5 <- addGroupCoverages(ArchRProj = projRA5, groupBy = "Clusters2")
}


seFoot <- getFootprints(
  ArchRProj = projRA5, 
  positions = motifPositions[markerMotifs], 
  groupBy = "Clusters2"
)

plotFootprints(
  seFoot = seFoot,
  ArchRProj = projRA5, 
  normMethod = "Subtract",
  plotName = "Footprints-Subtract-Bias",
  addDOC = FALSE,
  smoothWindow = 5
)

plotFootprints(
  seFoot = seFoot,
  ArchRProj = projRA5, 
  normMethod = "Divide",
  plotName = "Footprints-Divide-Bias",
  addDOC = FALSE,
  smoothWindow = 5,
  pal = macro_col
)

## For the publication
macro_col =c( "Lining" = "#1F78B4",
            "Ifn+"= "#CAB2D6",
            "Relma"= "#FF7F00",
            "Aqp1+"= "#999999",
            "Spp1+"="#33A02C",
            "Il1b+"= "#E31A1C",
            "Stmn1+"= "#B2DF8A",
            "MHC-II+"= "#44AA99",
            "Acp5"="#A6CEE3",
            "Ccr7+" ="#6A3D9A",
            "Retnlg+"= "#F0E442"
)
macro_col = c( "Lining" = "#aec7e8",
               "Aqp1+" = "#ff7f0e",
               "Relma" = "#1f77b4",
               "Stmn1+" =  "#98df8a",
               "Acp5+" =  "#f7b6d2",
               "Spp1+" = "#ffbb78",
               "MHC-II+" = "#d62728",
               "Il1b+" =  "#2ca02c",
               "Ccr7+" = "#8c564b",
               "Ifn+" = "#9467bd",
               "Retnlg+" =  "#e377c2"
)
p1 <- plotEmbedding(
  ArchRProj = projRA5, 
  colorBy = "cellColData", 
  name = "Clusters2", 
  embedding = "UMAP",
  pal = macro_col
)
pdf("~/recovery/Thesis/plots/DimPlot_scATAC.pdf", height = 7, width = 5)
p1
dev.off()

projRA5 = loadArchRProject(path = "~/Save-ProjRA4/", force = FALSE, showLogo = TRUE)





if("Motif" %ni% names(projRA5@peakAnnotation)){
  projRA5 <- addMotifAnnotations(ArchRProj = projRA5, motifSet = "cisbp", name = "Motif")
}
 #### ChromVar Variations ############
projRA5 <- addBgdPeaks(projRA5, force = T)

projRA5 <- addDeviationsMatrix(
  ArchRProj = projRA5, 
  peakAnnotation = "Motif",
  force = TRUE
)

plotVarDev <- getVarDeviations(projRA5, name = "MotifMatrix", plot = TRUE)

plotVarDev


motifs <- c("Smarcc1", "Fos", "Bach1", "Runx1", "Nfkb1", "Rel")
markerMotifs <- getFeatures(projRA5, select = paste(motifs, collapse="|"), useMatrix = "MotifMatrix")
markerMotifs
markerMotifs <- grep("z:", markerMotifs, value = TRUE)
markerMotifs <- markerMotifs[markerMotifs %ni% "z:SREBF1_22"]
markerMotifs

p <- plotGroups(ArchRProj = projRA5, 
                groupBy = "Clusters2", 
                colorBy = "MotifMatrix", 
                name = markerMotifs,
                imputeWeights = getImputeWeights(projRA5)
)
p2 <- lapply(seq_along(p), function(x){
  if(x != 1){
    p[[x]] + guides(color = FALSE, fill = FALSE) + 
      theme_ArchR(baseSize = 6) +
      theme(plot.margin = unit(c(0.1, 0.1, 0.1, 0.1), "cm")) +
      theme(
        axis.text.y=element_blank(), 
        axis.ticks.y=element_blank(),
        axis.title.y=element_blank()
      ) + ylab("")
  }else{
    p[[x]] + guides(color = FALSE, fill = FALSE) + 
      theme_ArchR(baseSize = 6) +
      theme(plot.margin = unit(c(0.1, 0.1, 0.1, 0.1), "cm")) +
      theme(
        axis.ticks.y=element_blank(),
        axis.title.y=element_blank()
      ) + ylab("")
  }
})
do.call(cowplot::plot_grid, c(list(nrow = 1, rel_widths = c(2, rep(1, length(p2) - 1))),p2))

p <- plotEmbedding(
  ArchRProj = projRA5, 
  colorBy = "MotifMatrix", 
  name = sort(markerMotifs), 
  embedding = "UMAP",
  imputeWeights = getImputeWeights(projRA5)
)
p2 <- lapply(p, function(x){
  x + guides(color = FALSE, fill = FALSE) + 
    theme_ArchR(baseSize = 6.5) +
    theme(plot.margin = unit(c(0, 0, 0, 0), "cm")) +
    theme(
      axis.text.x=element_blank(), 
      axis.ticks.x=element_blank(), 
      axis.text.y=element_blank(), 
      axis.ticks.y=element_blank()
    )
})
do.call(cowplot::plot_grid, c(list(ncol = 3),p2))


markerRNA <- getFeatures(projRA5, select = paste(motifs, collapse="|"), useMatrix = "GeneIntegrationMatrix")
markerRNA <- markerRNA[markerRNA %ni% c("Fos","Runx1")]
markerRNA

p <- plotEmbedding(
  ArchRProj = projRA5, 
  colorBy = "GeneIntegrationMatrix", 
  name = sort(markerRNA), 
  embedding = "UMAP",
  continuousSet = "blueYellow",
  imputeWeights = getImputeWeights(projRA5)
)
p2 <- lapply(p, function(x){
  x + guides(color = FALSE, fill = FALSE) + 
    theme_ArchR(baseSize = 6.5) +
    theme(plot.margin = unit(c(0, 0, 0, 0), "cm")) +
    theme(
      axis.text.x=element_blank(), 
      axis.ticks.x=element_blank(), 
      axis.text.y=element_blank(), 
      axis.ticks.y=element_blank()
    )
})
do.call(cowplot::plot_grid, c(list(ncol = 3),p2))


plotEmbedding(
  ArchRProj = projRA5,
  colorBy   = "GeneScoreMatrix",
  name      = c("Acp5", "Spp1", "Il1b"),
  embedding = "UMAP"
)




trajectory <- c("Il1b+", "Spp1+")
trajectory

projRA5 <- addTrajectory(
  ArchRProj = projRA5, 
  name = "MyeloidU", 
  groupBy = "Clusters2",
  trajectory = trajectory, 
  embedding = "UMAP", 
  force = TRUE
)






p <- plotTrajectory(projRA5, trajectory = "MyeloidU", colorBy = "cellColData", name = "MyeloidU")


p1 <- plotTrajectory(projRA5, trajectory = "MyeloidU", colorBy = "GeneScoreMatrix", name = "Bach1", continuousSet = "horizonExtra")

p2 <- plotTrajectory(projRA5, trajectory = "MyeloidU", colorBy = "GeneIntegrationMatrix", name = "Bach1", continuousSet = "blueYellow")

# ggAlignPlots(p1[[1]], p2[[1]], type = "h")
ggAlignPlots(p1[[2]], p2[[2]], type = "h")









library(GenomicRanges)

markerGR <- GRanges(
  seqnames = markerList$C9$seqnames,
  ranges   = IRanges(start = markerList$C9$start, end = markerList$C9$end)
)

geneAnno <- getGeneAnnotation(projRA5.1)

nearestGenes <- nearest(markerGR, geneAnno$genes)

# Build table of peaks with gene annotation
peak2gene <- data.frame(
  peak = paste0(seqnames(markerGR), ":", start(markerGR), "-", end(markerGR)),
  nearestGene = geneAnno$genes$symbol[nearestGenes],
  distanceToTSS = distanceToNearest(markerGR, geneAnno$TSS)
)

head(peak2gene)

DotPlot(macros, features = unique(peak2gene$nearestGene[30:60]), idents = c("Lining","Acp5+","Spp1+","Il1b+","MHC-II+","Relma","Aqp1+"))















