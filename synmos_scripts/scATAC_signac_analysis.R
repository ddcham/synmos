##scATAC Script
library(Signac)
library(Seurat)
library(dplyr)
library(GenomeInfoDb)
library(SeuratWrappers)
library(cicero)
library(AnnotationDbi)
library(org.Mm.eg.db)
library(monocle3)
# library(EnsDb.Hsapiens.v75)
library(EnsDb.Mmusculus.v79)
library(BSgenome.Mmusculus.UCSC.mm10)
library(ggplot2)
library(patchwork)
library(chromVAR)
library(stringr)
library(motifmatchr)
library(JASPAR2020)
library(TFBSTools)
set.seed(1234)
# 
# test = read.table(file = "~/Kroenke_scRNAseq/data/scATAC_seq_syno_fibro_macro/X204SC22033601-Z01-F001_01/raw_data/KK_68_2/mf_reanalyze_68_2/outs/peak_annotation.tsv", header = T, sep = "\t")
# test$distance = NULL
# head(test)
# write.table(test,file = "~/Kroenke_scRNAseq/data/scATAC_seq_syno_fibro_macro/X204SC22033601-Z01-F001_01/raw_data/KK_68_2/mf_reanalyze_68_2/outs/peak_annotation_re.tsv",quote = F ,sep = "\t",col.names = F, row.names = F)


mf_d0_countpath = "~/Kroenke_scRNAseq/data/scATAC_seq_syno_fibro_macro/X204SC22033601-Z01-F001_01/raw_data/KK_68_2/mf_reanalyze_68_2/outs/filtered_peak_bc_matrix.h5"
mf_d0_fragmentspath = '~/Kroenke_scRNAseq/data/scATAC_seq_syno_fibro_macro/X204SC22033601-Z01-F001_01/raw_data/KK_68_2/countrun1/outs/fragments.tsv.gz'
mf_d0_metadatapath = "~/Kroenke_scRNAseq/data/scATAC_seq_syno_fibro_macro/X204SC22033601-Z01-F001_01/raw_data/KK_68_2/mf_reanalyze_68_2/outs/singlecell.csv"
mf_d0_scpath = "~/Kroenke_scRNAseq/data/fibro_macro_addition/seurat_objects/macro_055_d0_pull_15032022.rds"

mf_d0 = load_atac_object (countpath = mf_d0_countpath, fragmentspath = mf_d0_fragmentspath, metadatapath = mf_d0_metadatapath, scpath = mf_d0_scpath )
saveRDS(mf_d0, file = "~/Kroenke_scRNAseq/data/scATAC_seq_syno_fibro_macro/seurat_objects/mf_d0_comb_28112024.rds")

mf_d5_countpath = "~/Kroenke_scRNAseq/data/scATAC_seq_syno_fibro_macro/X204SC22033601-Z01-F001_02/raw_data/KK70_4/mf_reanalyze_70_4/outs/filtered_peak_bc_matrix.h5"
mf_d5_fragmentspath = '~/Kroenke_scRNAseq/data/scATAC_seq_syno_fibro_macro/X204SC22033601-Z01-F001_02/raw_data/KK70_4/countrun1/outs/fragments.tsv.gz'
mf_d5_metadatapath = "~/Kroenke_scRNAseq/data/scATAC_seq_syno_fibro_macro/X204SC22033601-Z01-F001_02/raw_data/KK70_4/mf_reanalyze_70_4/outs/singlecell.csv"
mf_d5_scpath = "~/Kroenke_scRNAseq/data/fibro_macro_addition/seurat_objects/macro_055_d5_pull_15032022.rds"

mf_d5 = load_atac_object (countpath = mf_d5_countpath, fragmentspath = mf_d5_fragmentspath, metadatapath = mf_d5_metadatapath, scpath = mf_d5_scpath )
saveRDS(mf_d5, file = "~/Kroenke_scRNAseq/data/scATAC_seq_syno_fibro_macro/seurat_objects/mf_d5_comb_28112024.rds")


mf_d9_countpath = "~/Kroenke_scRNAseq/data/scATAC_seq_syno_fibro_macro/X204SC22033601-Z01-F001_02/raw_data/KK70_6/mf_reanalyze_70_6/outs/filtered_peak_bc_matrix.h5"
mf_d9_fragmentspath = '~/Kroenke_scRNAseq/data/scATAC_seq_syno_fibro_macro/X204SC22033601-Z01-F001_02/raw_data/KK70_6/countrun1/outs/fragments.tsv.gz'
mf_d9_metadatapath = "~/Kroenke_scRNAseq/data/scATAC_seq_syno_fibro_macro/X204SC22033601-Z01-F001_02/raw_data/KK70_6/mf_reanalyze_70_6/outs/singlecell.csv"
mf_d9_scpath = "~/Kroenke_scRNAseq/data/fibro_macro_addition/seurat_objects/macro_055_d9_pull_15032022.rds"

mf_d9 = load_atac_object (countpath = mf_d9_countpath, fragmentspath = mf_d9_fragmentspath, metadatapath = mf_d9_metadatapath, scpath = mf_d9_scpath )
saveRDS(mf_d9, file = "~/Kroenke_scRNAseq/data/scATAC_seq_syno_fibro_macro/seurat_objects/mf_d9_comb_28112024.rds")

f_d0_countpath = "~/Kroenke_scRNAseq/data/scATAC_seq_syno_fibro_macro/X204SC22033601-Z01-F001_02/raw_data/KK_68_1/mf_reanalyze_68_1/outs/filtered_peak_bc_matrix.h5"
f_d0_fragmentspath = '~/Kroenke_scRNAseq/data/scATAC_seq_syno_fibro_macro/X204SC22033601-Z01-F001_02/raw_data/KK_68_1/countrun1/outs/fragments.tsv.gz'
f_d0_metadatapath = "~/Kroenke_scRNAseq/data/scATAC_seq_syno_fibro_macro/X204SC22033601-Z01-F001_02/raw_data/KK_68_1/mf_reanalyze_68_1/outs/singlecell.csv"
f_d0_scpath = "~/Kroenke_scRNAseq/data/fibro_macro_addition/seurat_objects/fibro_2_d0_pull_17062022.rds"

f_d0 = load_atac_object (countpath = f_d0_countpath, fragmentspath = f_d0_fragmentspath, metadatapath = f_d0_metadatapath, scpath  = f_d0_scpath )
saveRDS(f_d0, file = "~/Kroenke_scRNAseq/data/scATAC_seq_syno_fibro_macro/seurat_objects/f_d0_comb_28112024.rds")

f_d5_countpath = "~/Kroenke_scRNAseq/data/scATAC_seq_syno_fibro_macro/X204SC22033601-Z01-F001_02/raw_data/KK70_3/mf_reanalyze_70_3/outs/filtered_peak_bc_matrix.h5"
f_d5_fragmentspath = '~/Kroenke_scRNAseq/data/scATAC_seq_syno_fibro_macro/X204SC22033601-Z01-F001_02/raw_data/KK70_3/countrun1/outs/fragments.tsv.gz'
f_d5_metadatapath = "~/Kroenke_scRNAseq/data/scATAC_seq_syno_fibro_macro/X204SC22033601-Z01-F001_02/raw_data/KK70_3/mf_reanalyze_70_3/outs/singlecell.csv"
f_d5_scpath = "~/Kroenke_scRNAseq/data/fibro_macro_addition/seurat_objects/fibro_2_d5_pull_17062022.rds"

f_d5 = load_atac_object (countpath = f_d5_countpath, fragmentspath = f_d5_fragmentspath, metadatapath = f_d5_metadatapath, scpath = f_d5_scpath )
saveRDS(f_d5, file = "~/Kroenke_scRNAseq/data/scATAC_seq_syno_fibro_macro/seurat_objects/f_d5_comb_28112024.rds")

f_d9_countpath = "~/Kroenke_scRNAseq/data/scATAC_seq_syno_fibro_macro/X204SC22033601-Z01-F001_02/raw_data/KK70_5/mf_reanalyze_70_5/outs/filtered_peak_bc_matrix.h5"
f_d9_fragmentspath = '~/Kroenke_scRNAseq/data/scATAC_seq_syno_fibro_macro/X204SC22033601-Z01-F001_02/raw_data/KK70_5/countrun1/outs/fragments.tsv.gz'
f_d9_metadatapath = "~/Kroenke_scRNAseq/data/scATAC_seq_syno_fibro_macro/X204SC22033601-Z01-F001_02/raw_data/KK70_5/mf_reanalyze_70_5/outs/singlecell.csv"
f_d9_scpath = "~/Kroenke_scRNAseq/data/fibro_macro_addition/seurat_objects/fibro_2_d9_pull_17062022.rds"

f_d9 = load_atac_object (countpath = f_d9_countpath, fragmentspath = f_d9_fragmentspath, metadatapath = f_d9_metadatapath, scpath = f_d9_scpath )
saveRDS(f_d9, file = "~/Kroenke_scRNAseq/data/scATAC_seq_syno_fibro_macro/seurat_objects/f_d9_comb_28112024.rds")

Ctrl_countpath = "~/austausch/austausch_kathi/lung_tumor_scATAC/Ctrl/outs/filtered_peak_bc_matrix.h5"
Ctrl_fragpath = "~/austausch/austausch_kathi/lung_tumor_scATAC/Ctrl/outs/fragments.tsv.gz"
Ctrl_metadatapath = "~/austausch/austausch_kathi/lung_tumor_scATAC/Ctrl/outs/singlecell.csv"
Ctrl_scpath = "~/austausch/austausch_kathi/lung_tumor_scRNA/Ctrl_lung_seurat.rds"

Tumor_countpath = "~/austausch/austausch_kathi/lung_tumor_scATAC/Tumor/outs/filtered_peak_bc_matrix.h5"
Tumor_fragpath = "~/austausch/austausch_kathi/lung_tumor_scATAC/Tumor/outs/fragments.tsv.gz"
Tumor_metadatapath = "~/austausch/austausch_kathi/lung_tumor_scATAC/Tumor/outs/singlecell.csv"
Tumor_scpath = "~/austausch/austausch_kathi/lung_tumor_scRNA/Tumor_lung_seurat.rds"


annotations <- GetGRangesFromEnsDb(ensdb = EnsDb.Mmusculus.v79) 


countpath = mf_d0_countpath
fragmentspath = mf_d0_fragmentspath
metadatapath = mf_d0_metadatapath
scpath = mf_d0_scpath


load_atac_object = function(countpath, fragmentspath, metadatapath,scpath){
  
  if(sum(file.exists(countpath,fragmentspath,metadatapath,scpath)) < 4){
    
   
    return(print("Check Filepaths"))
  }
  
  # counts <- Read10X_h5(filename = "~/Kroenke_scRNAseq/data/scATAC_seq_syno_fibro_macro/X204SC22033601-Z01-F001_02/raw_data/KK70_4/mf_reanalyze_70_4/outs/filtered_peak_bc_matrix.h5")
  counts = Read10X_h5(filename = countpath)
  metadata <- read.csv(
    # file = "~/Kroenke_scRNAseq/data/scATAC_seq_syno_fibro_macro/X204SC22033601-Z01-F001_02/raw_data/KK70_4/mf_reanalyze_70_4/outs/singlecell.csv",
    file = metadatapath,
     header = TRUE,
    row.names = 1
  )
  
  chrom_assay <- CreateChromatinAssay( 
    counts = counts,
    sep = c(":", "-"),
    fragments = fragmentspath, 
     # fragments = '~/Kroenke_scRNAseq/data/scATAC_seq_syno_fibro_macro/X204SC22033601-Z01-F001_02/raw_data/KK70_4/countrun1/outs/fragments.tsv.gz',
    min.cells = 10,
    annotation = annotations,
    min.features = 200,
    validate.fragments = T
  )
  
  
  
  obj <- CreateSeuratObject(
    counts = chrom_assay,
    assay = "peaks",
    meta.data = metadata
  )
  
  obj[['peaks']]
  obj
  granges(obj)
  
  DefaultAssay(obj) = "peaks"
  
  # extract gene annotations from EnsDb
  annotations <- GetGRangesFromEnsDb(ensdb = EnsDb.Mmusculus.v79)
  
  # change to UCSC style since the data was mapped to hg19
  seqlevelsStyle(annotations) <- 'UCSC'
  
  # add the gene information to the object
  Annotation(obj) <- annotations
  
  
  
  ## QUALITY CONTROL
  # compute nucleosome signal score per cell
  obj <- NucleosomeSignal(object = obj, assay = "peaks")
  
  # compute TSS enrichment score per cell
  obj <- TSSEnrichment(object = obj, fast = FALSE)
  
  # add blacklist ratio and fraction of reads in peaks
  obj$pct_reads_in_peaks <- obj$peak_region_fragments / obj$passed_filters * 100
  obj$blacklist_ratio <- obj$blacklist_region_fragments / obj$peak_region_fragments
  
  
  ## TSS ENRICHMENT
  obj$high.tss <- ifelse(obj$TSS.enrichment > 2, 'High', 'Low')
  
  
  obj$nucleosome_group <- ifelse(obj$nucleosome_signal > 4, 'NS > 4', 'NS < 4')
  
  ## APPLY QC THRESHOLDS
  obj <- subset(
    x = obj,
    subset = peak_region_fragments > 1000 &
      peak_region_fragments < 100000 &
      pct_reads_in_peaks > 15 &
      blacklist_ratio < 0.05 &
      nucleosome_signal < 4 &
      TSS.enrichment > 2
  )
  obj
  
  peaks <- CallPeaks(object = obj, macs2.path = "/home/chambedd/bin/macs2")
  
  # remove peaks on nonstandard chromosomes and in genomic blacklist regions
  peaks <- keepStandardChromosomes(peaks, pruning.mode = "coarse")
  peaks <- subsetByOverlaps(x = peaks, ranges = blacklist_mm10, invert = TRUE)
  
  # quantify counts in each peak
  macs2_counts <- FeatureMatrix(
    fragments = Fragments(obj),
    features = peaks,
    cells = colnames(obj)
  )
  
  # create a new assay using the MACS2 peak set and add it to the Seurat object
  obj[["peaks"]] <- CreateChromatinAssay(
    counts = macs2_counts,
    fragments = fragmentspath,
    annotation = annotations
  )
  
  ## NORMALIZATION
  obj <- RunTFIDF(obj)
  obj <- FindTopFeatures(obj, min.cutoff = 'q0')
  obj <- RunSVD(obj)
  
  
  
  
  # CLUSTERING
  obj <- RunUMAP(object = obj, reduction = 'lsi', dims = 2:30)
  obj <- FindNeighbors(object = obj, reduction = 'lsi', dims = 2:30)
  # obj <- FindClusters(obj, resolution = c(0,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8))
  # head(obj)
  # clustree(obj, prefix = "peaks_snn_res.")
  
  ## Day0 !:
  # obj <- FindClusters(object = obj, verbose = FALSE, algorithm = 3,resolution = 0.4)
  ## Other Days
  obj <- FindClusters(object = obj, verbose = FALSE, algorithm = 3,resolution = 0.8)
  # obj.cds.2 = obj
  # obj.cds = obj
  gene.activities <- GeneActivity(obj)
  
  # add the gene activity matrix to the Seurat object as a new assay and normalize it
  obj[['RNA']] <- CreateAssayObject(counts = gene.activities)
  obj <- NormalizeData(
    object = obj,
    assay = 'RNA',
    normalization.method = 'LogNormalize',
    scale.factor = median(obj$nCount_RNA)
  )
  
  DefaultAssay(obj) <- 'RNA'
  
  
  ## INTEGRATE WITH SCRNASEQ
  # Load the pre-processed scRNA-seq data for PBMCs
  # obj_rna <- readRDS("~/Kroenke_scRNAseq/data/fibro_macro_addition/seurat_objects/macro_055_d5_pull_15032022.rds")
  obj_rna = readRDS(scpath)
  obj = FindVariableFeatures(obj)
  obj_rna = FindVariableFeatures(obj_rna)
  gene.activities <- GeneActivity(obj, features = VariableFeatures(obj_rna), assay = "peaks")
  obj[["ACTIVITY"]] <- CreateAssayObject(counts = gene.activities)
  obj_rna = RenameCells(obj_rna, new.names = str_replace(colnames(x = obj_rna), "_[0-9]",""))
  transfer.anchors <- FindTransferAnchors(
    reference = obj_rna,
    query = obj,
    reduction = 'cca',
    features = VariableFeatures(obj_rna),
    reference.assay = "RNA",query.assay = "ACTIVITY"
  )

  predicted.labels <- TransferData(
    anchorset = transfer.anchors,
    refdata = obj_rna$type,
    weight.reduction = obj[['lsi']],
    dims = 2:30
  )
  
  
  obj <- AddMetaData(object = obj, metadata = predicted.labels)
  # obj.cds =  AddMetaData(object = obj.cds, metadata = predicted.labels)
 
  obj = subset(obj,idents = c("Lining","Spp1+","Il1b+"))
  # extract position frequency matrices for the motifs
  pwm <- getMatrixSet(
    x = JASPAR2020,
    # opts = list(species = 10090, all_versions = FALSE),
    opts = list(species = "Mus musculus", all_versions = T))
  
  # add motif information
  obj<- AddMotifs(obj, genome = BSgenome.Mmusculus.UCSC.mm10, pfm = pwm, assay = "peaks")
  # AddMotifs(mf_d9[[1]], genome = BSgenome.Mmusculus.UCSC.mm10, pfm = rownames(differential.activity), assay = "peaks")
  
  
  Idents(obj) = obj@meta.data$predicted.id
  
  obj <- RunChromVAR(
    object = obj,
    genome = BSgenome.Mmusculus.UCSC.mm10,
    assay = "peaks"
  )
  
  DefaultAssay(obj) <- 'chromvar'
  
  differential.activity <- FindAllMarkers(
    object = obj,
    only.pos = TRUE,
    mean.fxn = rowMeans,
    fc.name = "avg_diff"
  )
  
  # 
  # MotifPlot(
  #   object = obj,
  #   motifs = head(rownames(differential.activity)),
  #   assay = 'peaks'
  # )
  
  
  
  
  
  
  ##select only Motifs that appear in the pwm 
  diff_select = differential.activity[which(rownames(differential.activity) %in% names(pwm)),]
  
  # gather the footprinting information for sets of motifs
  obj <- Footprint(
    object = obj,
    in.peaks = T,
    motif.name = rownames(diff_select[order(diff_select$p_val_adj),]),
    genome = BSgenome.Mmusculus.UCSC.mm10,
    assay = "peaks"
  )
  
  diff_motifs = diff_select %>% group_by(cluster) %>% slice_min(n = 10, order_by = p_val_adj)
  
  motif_names =c()
  for (i in 1:length(which(names(pwm) %in% diff_motifs$gene))){
    index = which(names(pwm) %in% diff_motifs$gene)[i]
    motif_names[i] = pwm[[index]]@name
    
  }
  diff_motifs$motif_name = motif_names
  DefaultAssay(obj) = "peaks"
  
  diff_peaks = FindAllMarkers(
    object = obj,
    only.pos = TRUE,
    mean.fxn = rowMeans,
    assay = "peaks",
    fc.name = "avg_log2FC"
  )
  open <- split( diff_peaks , f = diff_peaks$cluster )
  
  # open = data.frame()
  open <- lapply(open, function(x){
    if(length(x$p_val_adj) == 0 ) return(NULL)
    x = x[which( x$p_val_adj < 0.05),]
    # names(x) = rownames(x[which( x$p_val_adj < 0.0005),])
    x =as.data.frame(x[!grepl("NA",x$gene),])
    
    rownames(x) = x$gene
    closest <- ClosestFeature(obj, x$gene)
    closest = closest[which(closest$type == "exon"),]
    # closest$gseastat = x[complete.cases(x[closest$query_region,]),]$p_val_adj * x[complete.cases(x[closest$query_region,]),]$avg_log2FC
    closest$gseastat = x[closest$query_region,]
    return(closest)
  })
  
  open<-open[!sapply(open,is.null)]
  
  
  return(list(obj, obj_rna,diff_motifs,open))
}

obj = f_d5[[1]]



TSSPlot(obj, group.by = 'high.tss') + NoLegend()


FragmentHistogram(object = obj, group.by = 'nucleosome_group')

VlnPlot(
  object = obj,
  features = c('pct_reads_in_peaks', 'peak_region_fragments',
               'TSS.enrichment', 'blacklist_ratio', 'nucleosome_signal'),
  pt.size = 0.1,
  ncol = 5
)

VlnPlot(
  object = obj,
  features = 'peak_region_fragments',
  pt.size = 0.1,
  ncol = 5,
  y.max = 5000
)



DepthCor(obj)

DimPlot(object = obj, label = TRUE) + NoLegend()


FeaturePlot(
  object = obj,
  features = c('Cx3cr1', 'Spp1', 'Il1b', 'Aqp1', 'Acp5', 'Trem2'),
  pt.size = 0.8,
  max.cutoff = 'q95',
  ncol = 3
)

FeaturePlot(
  object = obj_rna,
  features = c('Cx3cr1', 'Spp1', 'Il1b', 'Aqp1', 'Acp5', 'Trem2'),
  pt.size = 0.8,
  max.cutoff = 'q95',
  ncol = 3
)



VariableFeatures(obj$RNA@data)


plot1 <- DimPlot(
  object = mf_d5[[2]],
  group.by = 'type',
  # cols = brewer.pal(14,"Paired"),
  # cols = rainbow(14),
  # cols = hue_pal()(14),
  cols = c("Lining" = "#F8766D", "Relma" ="#E38900", "Aqp1+"= "#C49A00","Stmn1+" = "#99A800","Acp5+" = "#53B400", "Spp1+" =  "#00BC56","Il1b+"= "#00C094", "MHC-II+"= "#00BFC4", "Ifn induced"= "#00B6EB","Granzyme+"= "#06A4FF"
             ,"Ccr7+"= "#A58AFF" , "Cxcl12+"= "#DF70F8","Il6+"= "#FB61D7"), 
  label = TRUE,
  repel = TRUE) + ggtitle('scRNA-seq') 

plot2 <- DimPlot(
  object = mf_d5[[1]],
  # cols = rainbow(14),
  cols = c("Lining" = "#F8766D", "Relma" ="#E38900", "Aqp1+"= "#C49A00","Stmn1+" = "#99A800","Acp5+" = "#53B400", "Spp1+" =  "#00BC56","Il1b+"= "#00C094", "MHC-II+"= "#00BFC4", "Ifn induced"= "#00B6EB","Granzyme+"= "#06A4FF"
           ,"Ccr7+"= "#A58AFF" , "Cxcl12+"= "#DF70F8","Il6+"= "#FB61D7"),
  group.by = 'predicted.id',
  label = TRUE,
  repel = TRUE)  + ggtitle('scATAC-seq') + NoLegend()

plot2 + plot1

# mf_cluster = read.csv(file = "~/Kroenke_scRNAseq/data/fibro_macro_addition/seurat_objects/macro_055_clusters_15032022.csv", header = T)
# obj@meta.data$predicted.id = factor(obj@meta.data$predicted.id, levels = order )
# obj_rna@meta.data$type = factor(obj_rna@meta.data$type, levels =order )
# Lining Relma Aqp1+ Stmn1+
# order = c("Il1b+","Spp1+","Aqp1+","MHC-II+","Relma","Acp5+","Lining","Stmn1+","Cxcl12+","Ifn induced","Granzyme+","Ccr7+","Retnlg+","Il6+")
# 


# change back to working with peaks instead of gene activities
DefaultAssay(mf_d9[[1]]) <- 'peaks'

Idents(mf_d9[[1]]) = mf_d9[[1]]@meta.data$predicted.id

ident.1 = "Lining"
ident.2 = "Spp1+"


da_peaks <- FindMarkers(
  object = mf_d9[[1]],
  ident.1 = ident.1,
  ident.2 = ident.2,
  min.pct = 0.05,
  test.use = 'LR',
  latent.vars = 'peak_region_fragments'
)

head(da_peaks)


plot1 <- VlnPlot(
  object = f_d0[[1]],
  features = rownames(da_peaks)[2],
  pt.size = 0.5,
  idents = c(ident.1,ident.2)
)
plot2 <- FeaturePlot(
  object = f_d0[[1]],
  features = rownames(da_peaks)[2],
  pt.size = 0.5,
  label = T
)

plot1 | plot2


fc <- FoldChange(mf_d5[[1]], ident.1 = ident.1, ident.2 = ident.2)
head(fc)

open_ident_1 <- rownames(da_peaks[da_peaks$avg_log2FC > 0.5, ])
open_ident_2 <- rownames(da_peaks[da_peaks$avg_log2FC < -0.5, ])

closest_genes_ident_1 <- ClosestFeature(mf_d5[[1]], regions = open_ident_1)
closest_genes_ident_2 <- ClosestFeature(mf_d5[[1]], regions = open_ident_2)


head(closest_genes_ident_1$gene_name, n = 100)

head(closest_genes_ident_2$gene_name, n = 100)


# set plotting order
# levels(pbmc) <- c("CD4 Naive","CD4 Memory","CD8 Naive","CD8 Effector","DN T","NK CD56bright","NK CD56Dim","pre-B",'pro-B',"pDC","DC","CD14 Mono",'CD16 Mono')

CoveragePlot(
  object = mf_d5[[1]],
  region = "Spp1",
  features = "Spp1",
  expression.assay = "RNA",
  cols = clus_cols,
  # region = "chr3-131474419-131474902",
  extend.upstream = 50000,
  extend.downstream = 50000,
  # D9 & D5
  # idents = levels(Idents(mf_d9[[1]]))[-c(6,10,11,12,13,14)],
  # D0
  # idents = c("Lining", "Relma","Aqp1+"),
  # idents = levels(Idents(mf_d5[[1]])),
  # idents = c("Lining","Relma","Aqp1+"),
  assay = "peaks",
  label = T,
)  
  CoveragePlot(
    object = mf_d9[[1]],
    # region = "Mapk1",
    region = "chr3-131474419-131474902",
    extend.upstream = 200000,
    extend.downstream = 200000,
    idents = levels(Idents(mf_d9[[1]]))[-c(13,12,11,9,6)],
    # idents = levels(Idents(mf_d5[[1]])),
    assay = "peaks",
    label = T
  )  

########### overlay rna clustering onto ATAC clustering #######
  
  Idents(mf_d0[[1]]) = mf_d0[[1]]@meta.data$predicted.id
  Idents(mf_d0[[1]]) = mf_d0[[1]]@meta.data$peaks_snn_res.0.4
  Idents(mf_d5[[1]]) = mf_d5[[1]]@meta.data$predicted.id
  
  # Make custom color vector to keep coloring consistent
  clus_cols = hue_pal()(11)
  # order clusters
  names(clus_cols) =  unique(mf_d5[[1]]@meta.data$predicted.id)[c(1,2,3,4,5,6,7,8)]
  names(clus_cols)[9] = "Ifn induced"
  names(clus_cols)[10] = "Cxcl12+"
  names(clus_cols)[11] = "Ccr7+"
  
  
  DimPlot(mf_d5[[1]], label = T, cols = clus_cols)
  DimPlot(mf_d5[[1]], label = T)
  
  
  
## TF Footprinting 

library(motifmatchr)
library(JASPAR2020)
library(TFBSTools)
library(BSgenome.Mmusculus.UCSC.mm10)

# extract position frequency matrices for the motifs
pwm <- getMatrixSet(
  x = JASPAR2020,
  # opts = list(species = 10090, all_versions = FALSE),
  opts = list(species = "Mus musculus", all_versions = T))

# add motif information
mf_d5[[1]] <- AddMotifs(mf_d5[[1]], genome = BSgenome.Mmusculus.UCSC.mm10, pfm = pwm, assay = "peaks")
# AddMotifs(mf_d9[[1]], genome = BSgenome.Mmusculus.UCSC.mm10, pfm = rownames(differential.activity), assay = "peaks")
test = mf_d5[[1]]@assays$peaks@motifs@motif.names


Idents(mf_d5[[1]]) = mf_d5[[1]]@meta.data$predicted.id

mf_d5[[1]] <- RunChromVAR(
  object = mf_d5[[1]],
  genome = BSgenome.Mmusculus.UCSC.mm10,
  assay = "peaks"
)

DefaultAssay(mf_d5[[1]]) <- 'chromvar'


da_peaks1 <- FindMarkers(
  object = mf_d5[[1]],
  ident.1 = 'Lining',
  ident.2 = 'Spp1+',
  only.pos = TRUE,
  test.use = 'LR',
  min.pct = 0.05,
  latent.vars = 'nCount_peaks'
)
da_peaks_d01 <- FindAllMarkers(
  object = mf_d0[[1]],
  only.pos = TRUE,
  test.use = 'LR',
  min.pct = 0.05,
  latent.vars = 'nCount_peaks'
)



# get top differentially accessible peaks
top.da.peak <- rownames(da_peaks[da_peaks$p_val_adj < 0.01, ])

# test enrichment
DefaultAssay(mf_d9[[1]]) = "peaks"
mf_d5[[1]] = RegionStats(mf_d5[[1]], genome = BSgenome.Mmusculus.UCSC.mm10)


# find peaks open in cells
open.peaks <- AccessiblePeaks(mf_d5[[1]])

# match the overall GC content in the peak set
# meta.feature <- GetAssayData(mf_d9[[1]], assay = "peaks", slot = "meta.features")
# peaks.matched <- MatchRegionStats(
#   meta.feature = meta.feature[open.peaks, ],
#   query.feature = meta.feature[top.da.peak[1:10], ],
#   n = 50000
# )


enriched.motifs <- FindMotifs(
  object = mf_d5[[1]],
  features = top.da.peak,
  assay = "peaks"
  # background = peaks.matched
)

MotifPlot(
  object = mf_d9[[1]],
  motifs = head(rownames(enriched.motifs))
)
MotifPlot(
  object = mf_d9[[1]],
  motifs = "MA0150.2",
  assay = "peaks"
)


DefaultAssay(mf_d5[[1]]) = "chromvar"
p1 = DimPlot(mf_d0[[1]], label = T)

# look at the activity of Motives
p2 <- FeaturePlot(
  object = mf_d5[[1]],
  features = "MA1622.1",
  assay = "chromVar",
  min.cutoff = 'q10',
  max.cutoff = 'q90',
  pt.size = 0.1,
  label = T
)
p1 +  p2

MotifPlot(
  object = mf_d0[[1]],
  motifs = "MA0150.2",
  assay = "peaks"
)
DefaultAssay(mf_d5[[1]]) = "peaks"



differential.activity1 <- FindMarkers(
  object = mf_d9[[1]],
  ident.1 = 'Pvalb',
  ident.2 = 'Sst',
  only.pos = TRUE,
  mean.fxn = rowMeans,
  fc.name = "avg_diff"
)
differential.activity <- FindAllMarkers(
  object = mf_d5[[1]],
  only.pos = TRUE,
  mean.fxn = rowMeans,
  fc.name = "avg_diff"
)


MotifPlot(
  object = mf_d5[[1]],
  motifs = "MA1622.1",
  assay = 'peaks'
)






##select only Motifs that appear in the pwm 
diff_select = differential.activity[which(rownames(differential.activity) %in% names(pwm)),]

# gather the footprinting information for sets of motifs
mf_d5[[1]] <- Footprint(
  object = mf_d5[[1]],
  in.peaks = T,
  motif.name = rownames(diff_select[order(diff_select$p_val_adj),]),
  genome = BSgenome.Mmusculus.UCSC.mm10,
  assay = "peaks"
)

# plot the footprint data for each group of cells 
p2 <- PlotFootprint(mf_d5[[1]], features = c("MA1622.1","MA0150.2","MA0099.2","MA0102.2"), idents = as.vector(idents.plot), assay = "peaks")
p2 + patchwork::plot_layout(ncol = 1)

MotifPlot(
  object = mf_d9[[1]],
  motifs = head(rownames(differential.activity[order(differential.activity$p_val_adj),]),6),
  assay = 'peaks'
)


d0_diff_motifs = mf_d0[[3]] %>% group_by(cluster) %>% slice_min(n = 10, order_by = p_val_adj)
d9_diff_motifs = mf_d9[[3]] %>% group_by(cluster) %>% dplyr::filter(p_val_adj < 0.01)




motif_names =c()
for (i in 1:length(which( d9_diff_motifs$gene %in% names(pwm) ))){
  df = d9_diff_motifs[which( d9_diff_motifs$gene %in% names(pwm) ),]
  index = which(names(pwm) == df$gene[i])
  motif_names[i] = pwm[[index]]@name
  
}
d9_diff_motifs$motif_name = motif_names



## Create Cicero Plots

## Install the right version of cicero for monocle3 as other versions will not work
## Also SeuratWrappers function as.cell_data_set is the only one that works for Seurat versions 3 
# # Install Cicero
# if (!requireNamespace("remotes", quietly = TRUE))
#   install.packages("remotes")
# remotes::install_github("cole-trapnell-lab/cicero-release", ref = "monocle3")


library(cicero)
library(monocle3)

mf_d9 = readRDS("~/Kroenke_scRNAseq/data/scATAC_seq_syno_fibro_macro/seurat_objects/mf_d0_comb_28112024.rds")
DefaultAssay(mf_d9[[1]]) = "peaks"
mf_d9.cds <- as.cell_data_set(x = mf_d9[[1]])
mf_d9.cicero <- cicero::make_cicero_cds(mf_d9.cds, reduced_coordinates = reducedDims(mf_d9.cds)$UMAP)

# convert to CellDataSet format and make the cicero object
mf_d9.cds <- as.cell_data_set(x = mf_d5[[1]], assay = "peaks")
# mf_d9.cicero <- make_cicero_cds(mf_d9.cds, reduced_coordinates = monocle::reducedDimS(mf_d9.cds))
mf_d9.cicero <- cicero::make_cicero_cds(mf_d9.cds, reduced_coordinates = reducedDims(mf_d9.cds)$UMAP)

# get the chromosome sizes from the Seurat object

genome <- seqlengths(BSgenome.Mmusculus.UCSC.mm10)

# use chromosome 1 to save some time
# omit this step to run on the whole genome
# genome <- genome[1]

# convert chromosome sizes to a dataframe
genome.df <- data.frame("chr" = names(genome), "length" = genome)

# run cicero
conns <- run_cicero(mf_d9.cicero, genomic_coords = genome.df, sample_num = 100)
head(conns)




ccans <- generate_ccans(conns)
head(ccans)

links <- ConnectionsToLinks(conns = conns, ccans = ccans)
Signac::Links(mf_d9[[1]][["peaks"]]) <- links
CoveragePlot(mf_d9[[1]], region = "Nr3c1", assay = "peaks",extend.downstream = 60000, extend.upstream = 60000)
CoveragePlot(
  object = mf_d9[[1]],
  region = "Tgfb1",
  # region = top.da.peak[8],
  extend.upstream = 30000,
  extend.downstream = 30000,
  idents = levels(Idents(mf_d5[[1]]))[-c(9)],
  # idents = levels(Idents(mf_d5[[1]])),
  assay = "peaks",
  label = T
) 

DefaultAssay(mf_d5[[1]]) <- "peaks"

# first compute the GC content for each peak
mf_d0[[1]] <- RegionStats(mf_d0[[1]], genome = BSgenome.Mmusculus.UCSC.mm10)
mf_d5[[1]] <- RegionStats(mf_d5[[1]], genome = BSgenome.Mmusculus.UCSC.mm10)
mf_d9[[1]] <- RegionStats(mf_d9[[1]], genome = BSgenome.Mmusculus.UCSC.mm10)

# link peaks to genes
mf_d0[[1]] <- LinkPeaks(
  object = mf_d0[[1]],
  peak.assay = "peaks",
  expression.assay = "RNA",
  genes.use = c("Hmox1","Gclc","Gclm","Nqo1","Sod1","Gpx1"),
  
)

idents.plot <- c("Lining", "Relma", "Il1b+",
                 "Spp1+", "Aqp1+", "MHC-II+", "Acp5+")

p1 <- CoveragePlot(
  object = mf_d0[[1]],
  region = c("Hmox1","Gclc","Gclm","Nqo1","Sod1","Gpx1"),
  features = c("Hmox1","Gclc","Gclm","Nqo1","Sod1","Gpx1"),
  expression.assay = "RNA",
  idents = idents.plot,
  extend.upstream = 30000,
  extend.downstream = 30000
)

# link peaks to genes
mf_d5[[1]] <- LinkPeaks(
  object = mf_d5[[1]],
  peak.assay = "peaks",
  expression.assay = "RNA",
  genes.use = c("Spp1","Nfe2l2","Fgf7"),
  
)

idents.plot <- c("Lining", "Relma", "Il1b+",
                 "Spp1+", "Aqp1+", "MHC-II+", "Acp5+")

p1 <- CoveragePlot(
  object = mf_d5[[1]],
  region = c("Spp1","Nfe2l2","Fgf7"),
  features = c("Spp1","Nfe2l2","Fgf7"),
  expression.assay = "RNA",
  idents = idents.plot,
  extend.upstream = 30000,
  extend.downstream = 30000
)
p1
p2 <- CoveragePlot(
  object = mf_d5[[1]],
  region = "Klf4",
  features = "Klf4",
  expression.assay = "RNA",
  idents = idents.plot,
  extend.upstream = 30000,
  extend.downstream = 30000
)

patchwork::wrap_plots(p1, p2, ncol = 1)


    ## Export tables to excel (need to convert to dataframe as tibble wont work)
write.xlsx(as.data.frame(d0_diff_motifs), file = "~/Kroenke_scRNAseq/data/scATAC_seq_syno_fibro_macro/d0_diff_motifs.xlsx", sheetName = "Day 0", 
           col.names = TRUE, row.names = TRUE, append = FALSE)



write.csv(as.data.frame(d9_diff_motifs), file ="~/Kroenke_scRNAseq/data/scATAC_seq_syno_fibro_macro/d9_diff_motifs_p001_13092022.csv")

############# PLOTS


### Cell type prediction accuracy ### 
celltype.predictions <- TransferData(anchorset = transfer.anchors, refdata = obj_rna$type,
                                     weight.reduction = obj[["lsi"]], dims = 2:30)

obj <- AddMetaData(obj, metadata = celltype.predictions)



mf_d5[[1]]$annotation_correct <- mf_d5[[1]]$predicted.id == mf_d5[[1]]$seurat_clusters
p1 <- DimPlot(mf_d5[[1]], group.by = "predicted.id", label = TRUE) +   ggtitle("Predicted annotation")
p2 <- DimPlot(mf_d5[[1]], group.by = "seurat_clusters", label = TRUE)  + ggtitle("Ground-truth annotation")
p1 | p2




predictions <- table(mf_d5[[1]]$seurat_clusters, mf_d5[[1]]$peaks_snn_res.0.8)
predictions <- predictions/rowSums(predictions)  # normalize for number of cells in each cell type
predictions <- as.data.frame(predictions)
p1 <- ggplot(predictions, aes(Var1, Var2, fill = Freq)) + geom_tile() + scale_fill_gradient(name = "Fraction of cells",
                                                                                            low = "#ffffc8", high = "#7d0025") + xlab("Cell type annotation (RNA)") + ylab("Predicted cell type label (ATAC)") +
  theme_cowplot() + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))

correct <- length(which(mf_d5[[1]]$seurat_clusters == mf_d5[[1]]$peaks_snn_res.0.8))
incorrect <- length(which(mf_d5[[1]]$seurat_clusters != mf_d5[[1]]$peaks_snn_res.0.8))
data <- FetchData(mf_d5[[1]], vars = c("prediction.score.max", "annotation_correct"))
p2 <- ggplot(data, aes(prediction.score.max, fill = annotation_correct, colour = annotation_correct)) +
  geom_density(alpha = 0.5) + theme_cowplot() + scale_fill_discrete(name = "Annotation Correct",
                                                                    labels = c(paste0("FALSE (n = ", incorrect, ")"), paste0("TRUE (n = ", correct, ")"))) + scale_color_discrete(name = "Annotation Correct",
                                                                                                                                                                                  labels = c(paste0("FALSE (n = ", incorrect, ")"), paste0("TRUE (n = ", correct, ")"))) + xlab("Prediction Score")
p1 + p2


###

# note that we restrict the imputation to variable genes from scRNA-seq, but could impute the
# full transcriptome if we wanted to
genes.use <- VariableFeatures(obj_rna)
refdata <- GetAssayData(obj_rna, assay = "RNA", slot = "data")[genes.use, ]
refdata <- GetAssayData(obj_rna, assay = "RNA", slot = "data")

# refdata (input) contains a scRNA-seq expression matrix for the scRNA-seq cells.  imputation
# (output) will contain an imputed scRNA-seq matrix for each of the ATAC cells
imputation <- TransferData(anchorset = transfer.anchors, refdata = refdata, weight.reduction = obj[["lsi"]],
                           dims = 2:30)
obj[["RNA"]] <- imputation

coembed <- merge(x = obj_rna, y = obj)

# Finally, we run PCA and UMAP on this combined object, to visualize the co-embedding of both
# datasets
coembed <- ScaleData(coembed, features = genes.use, do.scale = FALSE)
coembed <- RunPCA(coembed, features = genes.use, verbose = FALSE)
coembed <- RunUMAP(coembed, dims = 1:30)

DimPlot(coembed, group.by = c("orig.ident"))
### --> use ATAC and RNA idents to check where more RNA cells and where more ATAC cells are from (clusterwise)

clus_cols

p<-ggplot(diffmo_d9, aes(x=motif_name, y=-log(p_val_adj), color=cluster)) +
  geom_bar(stat="identity", fill = "white") +
  scale_color_manual(values = clus_cols) + coord_flip()
p

obj = mf_d5[[1]]

splitGroupFragments(
       object = mf_d5[[1]],
       assay = "peaks",
       genome = "mm10",
       groupBy = c("predicted.id"),
       downGroupBy = "all", # If you are interested in only some clusters or #timepoints. It speeds up the calculation. "all" will all combinaison of arguments
       minCells = 5, #remove group with less than minCells
       maxCells = 1000, #cut off to maxCells per group
       # nbFrags = 100000000, # A broad idea of how many fragments are in the fragment file. Better put more than less. You can #"wc -l" on the fragments file
       nbFrags = 60000000,
       threads=1,
       test=F, #Try the script with the first "test.nbFrags" fragments of the fragments file
       test.nbFrags=10000,
       outdir = "~/pseudobulk_atac/",
       tmpdir = "~/pseudobulk_atac/tmp"
 )

exportGroupBW(
  object = mf_d5[[1]],
  assay = "peaks",
  genome = "mm10",
  groupBy = "predicted.id",
  downGroupBy = "all", # If you are interested in only some clusters or timepoints. It speeds up the calculation. "all" allows to keep all combinaison of arguments
  normMethod = "TSS.enrichment", #'ncells', 'none' or any quantitative values from @meta.data
  tileSize = 100,
  cutoff = 4, #Maximum number of fragment in a tile
  chromosome = "all", #"primary" or "all"
  threads = 1, 
  outdir = "~/bigwig",
  tmpdir = "~/bigwig/tmp"
)




library(Signac)
library(Seurat)
library(GenomicRanges)
library(rtracklayer)
library(dplyr)
library(data.table)
library(purrr)
library(future)
library(future.apply)



macro_col <- c("#1f77b4", "#aec7e8", "#ff7f0e", "#ffbb78",
               "#2ca02c", "#98df8a", "#d62728", "#ff9896",
               "#9467bd", "#c5b0d5", "#8c564b", "#c49c94",
               "#e377c2", "#f7b6d2")
names(macro_col) = c("Lining", "Aqp1+","Relma","Stmn1+","Cxcl12+","Acp5+","Spp1+","MHC-II+","Il1b+","Ccr7+","Ifn induced","Granzyme+","Retnlg+","Il6+")


obj = mf_d9
obj[[1]]$predicted.id = factor(obj[[1]]$predicted.id, levels = names(macro_col))
obj[[2]]$type = factor(obj[[2]]$type, levels = names(macro_col))
plot1 <- DimPlot(
  object = obj[[2]],
  group.by = 'type',
  cols = macro_col[unique(obj[[2]]$type)],
  label = TRUE,
  repel = TRUE)  + ggtitle('scRNA-seq')

plot2 <- DimPlot(
  object = obj[[1]],
  group.by = 'predicted.id',
  cols = macro_col[unique(obj[[1]]$predicted.id)],
  label = TRUE,
  repel = TRUE)  + ggtitle('scATAC-seq')


pdf(file = "~/Thesis/figures/macrophages/DimPlot_ATAC_d9.pdf", height = 10, width = 6)
plot1 / plot2
dev.off()

## Grab differentially open chromatin regions for each cluster

obj = mf_d9
DefaultAssay(obj[[1]]) = "peaks"

table ( mf_d9[[1]]$predicted.id ) 
## clusters with counts lower than 20 (day9) were excluded from differential region analysis
mf_d9[[1]] = subset(mf_d9[[1]], idents = c("Spp1+","Aqp1+","Il1b+","Il6+","Lining","MHC-II+","Relma","Spp1+"))




regions_highlight <- subsetByOverlaps(StringToGRanges(open_cd14mono), LookupGeneCoords(pbmc, "LYZ"))
CoveragePlot(
  object = mf_d5[[1]],
  region = "chr13-44703862-44704372",
  # features = "Nr3c1",
  expression.assay = "RNA",
  cols = clus_cols,
  region.highlight = "chr8-25518555-25519852",
  # region = "chr3-131474419-131474902",
  extend.upstream = 80000,
  extend.downstream =80000,
  # D9 & D5
  # idents = levels(Idents(mf_d9[[1]]))[-c(6,10,11,12,13,14)],
  # D0
  # idents = c("Lining", "Relma","Aqp1+"),
  # idents = levels(Idents(mf_d5[[1]])),
  # idents = c("Lining","Relma","Aqp1+"),
  assay = "peaks",
  label = T,
)  

