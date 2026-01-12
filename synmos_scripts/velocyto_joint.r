#!/usr/bin/env Rscript
library(velocyto.R)
# library(pagoda2)
library(Seurat)
library(SeuratWrappers)
library(stringr)


# you can download 10X43_1.loom from the following URL: http://pklab.med.harvard.edu/velocyto/DG1/10X43_1.loom
ldat <- read.loom.matrices("~/austausch/austausch_kathi/lung_tumor_scRNA/01.RawData/Ctrl_1/velocyto/Ctrl_1.loom")




emat <- ldat$spliced; nmat <- ldat$unspliced
emat <- emat[,rownames(r$counts)]; nmat <- nmat[,rownames(r$counts)]; # restrict to cells that passed p2 filter
# take cluster labels
cluster.label <- r$clusters$PCA[[1]]
cell.colors <- sccore::fac2col(cluster.label)
# take embedding
emb <- r$embeddings$PCA$tSNE


cell.dist <- as.dist(1-armaCor(t(r$reductions$PCA)))

emat <- filter.genes.by.cluster.expression(emat,cluster.label,min.max.cluster.average = 0.5)
nmat <- filter.genes.by.cluster.expression(nmat,cluster.label,min.max.cluster.average = 0.05)
length(intersect(rownames(emat),rownames(emat)))

fit.quantile <- 0.02
rvel.cd <- gene.relative.velocity.estimates(emat,nmat,deltaT=1,kCells=20,cell.dist=cell.dist,fit.quantile=fit.quantile)

show.velocity.on.embedding.cor(emb,rvel.cd,n=300,scale='sqrt',cell.colors=ac(cell.colors,alpha=0.5),cex=0.8,arrow.scale=5,show.grid.flow=TRUE,min.grid.cell.mass=0.5,grid.n=40,arrow.lwd=1,do.par=F,cell.border.alpha = 0.1)

gene <- "Nfib"
gene.relative.velocity.estimates(emat,nmat,deltaT=1,kCells = 20,kGenes=1,fit.quantile=fit.quantile,cell.emb=emb,cell.colors=cell.colors,cell.dist=cell.dist,show.gene=gene,old.fit=rvel.cd,do.par=T)


emat <- emat[,colSums(is.na(emat))<nrow(emat)]


# ldat <- ReadVelocity(file = "~/Downloads/SCG71.loom")
# ldat = ReadVelocity(file ="~/velocyto/mf_d9/velocyto/mf_d9.loom")
ldat <- ReadVelocity("~/Kroenke_scRNAseq/data/muscle_injury/raw_data/day7_force/velocyto/day7_force.loom")
ldat <- ReadVelocity("~/austausch/austausch_kathi/lung_tumor_scRNA/01.RawData/Ctrl_1/velocyto/Ctrl_1.loom")
ldat <- ReadVelocity("~/austausch/austausch_kathi/lung_tumor_scRNA/01.RawData/Tumor_1/velocyto/Tumor_1.loom")
ldat <- ReadVelocity("~/velocyto/f_d0/velocyto/f_d0.loom")

# 
# # mf_d9 = readRDS(file = "~/Kroenke_scRNAseq/data/fibro_macro_addition/seurat_objects/macro_055_d9_pull_15032022.rds")
# mf_d9 = MNP.subsets
# Idents(mf_d9) = mf_d9$day0
# # mf_d9 = subset(mf_d9, cells = WhichCells(mf_d9, idents = "day7"))
# mf_d9 = subset(mf_d9, cells = WhichCells(mf_d9, idents = "day7"))
# # Idents(mf_d9) = mf_d9$integrated_snn_res.0.3
# Idents(mf_d9) = mf_d9$integrated_snn_res.0.3
# # 
# velopath = "~/velocyto/mf_d0/velocyto/mf_d0.loom"
# scpath= "~/Kroenke_scRNAseq/data/fibro_macro_addition/seurat_objects/macro_055_d0_pull_15032022.rds"
# 
# p1 = veloplot(velopath = velopath, scpath = scpath, comb = T)
# 
# veloplot = function(velopath,scpath, comb ){
# 
#   ldat = ReadVelocity(file = velopath)
#   mf_d9 = readRDS(file = scpath)
#   
#   if (comb == T){
#     mf_d9 = mf_d9[[2]]
#     }
#   


# bm@meta.data = bm@meta.data[which(rownames(bm@meta.data) %in% rownames(mf_d9@meta.data)),]
library(Seurat)
library(SeuratWrappers)
library(velocyto.R)
library(stringi)
library(dplyr)
library(tidyverse)

cols =c( "Vsig4+" = "#1F78B4",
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
         "F3" = "#FB8072",
         # "F2"= "#666659",
         "F2"= "#aba4a4",
         "F4" = "#B3DE69",
         "Chondrocytes" = "#D9D9D9",
         "Osteoblasts" = "#8DD3C7",
         "Vascular Cells"="#FCCDE5",
         "F5 (lining)" = "#BC80BD",
         "F1" ="#80B1D3" ,
         "Ccl11+" = "#FDBF6F",
         "Pericytes" = "#FFED6F",
         "ECM-rich" = "#CCEBC5"
)

ldat <- ReadVelocity("~/recovery/velocyto/f_d5/velocyto/f_d5.loom")
# ldat <- read.loom.matrices("~/velocyto/mf_d0/velocyto/mf_d0.loom")
ldat$spliced = ldat$spliced[!duplicated(rownames(ldat$spliced)),]
ldat$unspliced = ldat$unspliced[!duplicated(rownames(ldat$unspliced)),]
ldat$ambiguous = ldat$ambiguous[!duplicated(rownames(ldat$ambiguous)),]


rnaobj = readRDS("~/recovery/Kroenke_scRNAseq/data/fibro_macro_addition/seurat_objects/fibro_2_d5_pull_17062022.rds")
# rnaobj <- RenameIdents(object = rnaobj, "Lining" = "Vsig4+", "Ifn induced" = "Ifn+")
rnaobj = subset(rnaobj, idents = levels(Idents(rnaobj))[levels(Idents(rnaobj)) %in% names(macro_col)])

Idents(rnaobj) = factor( Idents(rnaobj) ,levels = names(macro_col[names(macro_col) %in% levels(Idents(rnaobj))]))


# Idents(rnaobj) = factor(Idents(rnaobj), levels = levels(Idents(macros_sub)))
# rnaobj$type = factor(cdfm$type[rnaobj$seurat_clusters], levels = levels(Idents(macros_sub)))
# rnaobj = subset(rnaobj, idents =  levels(Idents(macros_sub)))
rnaobj$type = Idents(rnaobj)
bm <- as.Seurat(x = ldat)
# Cells to remove due to only 0
toRemove = colnames(bm[["spliced"]]@counts)[which(colSums(bm[["spliced"]]@counts) == 0)]
bm <- bm[,!colnames(bm) %in% toRemove]

## Change cell names so that they can be matched across the data sets
# bm = RenameCells( bm, new.names = str_replace(colnames(x  =bm),"^(mf)|(f)_d[0-9]:",""))
bm = RenameCells( bm, new.names = str_replace(colnames(x  =bm),"^f_d[0-9]:",""))
bm = RenameCells( bm, new.names = str_replace(colnames(x  =bm),"^mf_d[0-9]:",""))
bm = RenameCells( bm, new.names = str_replace(colnames(x  =bm),"^fibro_",""))

bm = RenameCells( bm, new.names = str_replace(colnames(x  =bm),"^Ctrl_[0-9]:",""))
bm = RenameCells( bm, new.names = str_replace(colnames(x  =bm),"^Tumor_[0-9]:",""))

bm = RenameCells( bm, new.names =  str_replace(colnames(x = bm),"x$",""))
bm = RenameCells( bm, new.names =  str_replace(colnames(x = bm),"day[0-9a-zA-Z_]+_?:",""))
bm = RenameCells( bm, new.names =  str_replace(colnames(x = bm),"day[0-9a-zA-Z]+:",""))

rnaobj = RenameCells(rnaobj, new.names = str_replace(colnames(x = rnaobj), "-1_[0-9]",""))

## (optional?) only include cells that are present in the scRNAseq data
# bm@meta.data = bm@meta.data[which(rownames(bm@meta.data) %in% rownames(mf_d9@meta.data)),]


bm <- SCTransform(object = bm, assay = "spliced")
bm <- RunPCA(object = bm, verbose = FALSE)
bm <- FindNeighbors(object = bm, dims = 1:20)
bm <- FindClusters(object = bm)
bm <- RunUMAP(object = bm, dims = 1:20)
# bm <- bm[,colSums(is.na(bm))<nrow(bm)]
## For day0 change kCells from 25 to 50
bm <- RunVelocity(object = bm, deltaT = 1, kCells = 50, fit.quantile = 0.02)

## Sort Idents so they match the two objects
# Idents(bm) = Idents(bm)[names(Idents(mf_d9))]
# Idents(bm) = Idents(mf_d9)
# bm = subset(bm, cells  = names(Idents(mf_d9)))
# ident.colors <- (scales::hue_pal())(n = length(x = leve.ls(x = mf_d9)))
# ident.colors <- (scales::hue_pal())(n = length(levels(Idents(rnaobj))))
ident.colors = macro_col[names(macro_col) %in% levels(Idents(rnaobj)) ]
# ident.colors <- c("#7e9e2d", "#095285", "#780018", "#98722c", "#a6a6a6")
# ident.colors <- c("#c4e07b", "#b3d2e8", "#f7a68b", "#f5c876", "#a6a6a6")
# names(x = ident.colors) <- levels(x = rnaobj)
# names(ident.colors) = c(ident.colors[1:12], "Retnlg+","Il6+")
cell.colors <- ident.colors[Idents(object = rnaobj)]
names(x = cell.colors) <- colnames(x = rnaobj)

# ident.colors <- (scales::hue_pal())(length(unique(rnaobj$seurat_clusters)))
# names(x = ident.colors) <- levels(x = rnaobj)
# cell.colors <- ident.colors[Idents(object = rnaobj)]
# names(x = cell.colors) <- colnames(x = rnaobj)
x = Embeddings(object = rnaobj, reduction = "umap")
y = Tool(object = bm,  slot = "RunVelocity")
y$deltaE = y$deltaE[,rownames(x)[rownames(x) %in% colnames(y$deltaE)]] 
y$current = y$current[,rownames(x)[rownames(x) %in% colnames(y$current)]] 
source("~/recovery/scripts/show.velocity.on.embedding.cor.my.r")
environment(show.velocity.on.embedding.cor.my) <- environment(show.velocity.on.embedding.cor)


## Macros
pdf(file = "~/recovery/Manuscripts/plots/Velocyto_m_day9.pdf", height = 3, width = 3)
pd0 = show.velocity.on.embedding.cor.my(emb = x, vel = y, 
                                     n = 300, scale = "sqrt",  cell.colors = cell.colors ,
                                     cex = 1, arrow.scale = 2.5, show.grid.flow = TRUE, min.grid.cell.mass = 1, grid.n = 40, arrow.lwd =0.6, 
                                     do.par = FALSE, cell.border.alpha = 0.1, n.cores = 1, xlim = c(-5,10), ylim = c(-10,5) )

dev.off()


## Fibros
pdf(file = "~/recovery/Manuscripts/plots/Velocyto_f_day5.pdf", height =  4, width = 4)
pd0 = show.velocity.on.embedding.cor.my(emb = x, vel = y, 
                                        n = 300, scale = "sqrt",  cell.colors = cell.colors ,
                                        cex = .7 , arrow.scale = 2.5, show.grid.flow = TRUE, min.grid.cell.mass = 1, grid.n = 40, arrow.lwd =0.3, 
                                        do.par = FALSE, cell.border.alpha = 0.05, n.cores = 1, xlim = c(-10,17), ylim = c(-10,10) )

dev.off()


# show.velocity.on.embedding.cor(emb = Embeddings(object = mf_d9, reduction = "umap"), vel = Tool(object = bm, 
#                                                                                                 slot = "RunVelocity"), n = 300, scale = "sqrt",  cell.colors = Idents(mf_d9) ,
#                                cex = 0.8, arrow.scale = 2, show.grid.flow = TRUE, min.grid.cell.mass = 0.1, grid.n = 40, arrow.lwd = 1, 
#                                do.par = FALSE, cell.border.alpha = 0.1, n.cores = 20)
# dev.off()
# emf(file = "~/Thesis/figures/fibroblasts/velocity_plot_m_day9.emf", height = 6, width = 6)

pd0 = show.velocity.on.embedding.cor(emb = Embeddings(object = rnaobj, reduction = "umap"), vel = Tool(object = bm,  slot = "RunVelocity"), 
                               n = 300, scale = "sqrt",  cell.colors = cell.colors ,
                               cex = 1, arrow.scale = 2.5, show.grid.flow = TRUE, min.grid.cell.mass = 1, grid.n = 40, arrow.lwd =1.4, 
                               do.par = FALSE, cell.border.alpha = 0.1, n.cores = 1 )

# ggsave("~/Thesis/figures/fibroblasts/velocity_plot_day9.emf",device = emf, height = 5, width = 5, units = "cm")
dev.off()

emat <- ldat$spliced; nmat <- ldat$unspliced
colnames(emat) = str_replace(colnames(x  =emat),"^mf_d[0-9]:","")
colnames(emat) = str_replace(colnames(x = emat),"x$","")
colnames(nmat) = str_replace(colnames(x  =nmat),"^mf_d[0-9]:","")
colnames(nmat) = str_replace(colnames(x = nmat),"x$","")
emat <- emat[,colnames(rnaobj@assays$RNA@counts)]; nmat <- nmat[,colnames(rnaobj@assays$RNA@counts)]; # restrict to cells that passed p2 filter
# take cluster labels

## Only for day5 Exclude clusters that have only one cell
rnaobj@meta.data = rnaobj@meta.data[-2503,]
rnaobj@meta.data[2503,]
## only day5 ####


cluster.label <- factor(rnaobj@meta.data$type)
names(cluster.label) <- rownames(rnaobj@meta.data)

ident.colors = macro_col
names(x = ident.colors) <- levels(x = rnaobj)
cell.colors <- ident.colors[Idents(object = rnaobj)]
names(x = cell.colors) <- colnames(x = rnaobj)

# cell.colors <- sccore::fac2col(cluster.label)
# take embedding
emb <- Embeddings(object = rnaobj, reduction = "umap")


# cell.dist <- as.dist(1-armaCor(t(r$reductions$PCA)))

emat <- filter.genes.by.cluster.expression(emat,cluster.label,min.max.cluster.average = 0.5)
nmat <- filter.genes.by.cluster.expression(nmat,cluster.label,min.max.cluster.average = 0.05)
length(intersect(rownames(emat),rownames(emat)))

fit.quantile <- 0.02
rvel.cd <- gene.relative.velocity.estimates(emat,nmat,deltaT=1,kCells=20,fit.quantile=fit.quantile, n.cores = 1)

for (i in 1:length(rownames(emat))) {
gene <- rownames(emat)[i]
if (gene %in% rownames(nmat)){
gene.relative.velocity.estimates(emat,nmat,deltaT=1,kCells = 20,kGenes=1,fit.quantile=fit.quantile,cell.emb=emb,cell.colors=cell.colors,show.gene=gene,old.fit=rvel.cd,do.par=T)
Sys.sleep(5)
}
}
gene = "Cav1"
gene.relative.velocity.estimates(emat,nmat,deltaT=1,kCells = 20,kGenes=1,fit.quantile=fit.quantile,cell.emb=emb,cell.colors=cell.colors,show.gene=gene,old.fit=rvel.cd,do.par=T)

show.velocity.on.embedding.cor(emb = Embeddings(object = Tumor, reduction = "umap") ,Tool(object = bm,  slot = "RunVelocity"),n=100,scale='sqrt',cell.colors=c(cell.colors),arrow.lwd=1)



show.velocity.on.embedding.eu(emb = Embeddings(object = Tumor, reduction = "umap"),
                                   vel = Tool(object = bm,  slot = "RunVelocity") ,n=40,scale='sqrt',cell.colors= cell.colors,
                                   cex=1,nPcs=30,sigma=2.5,
                                   show.trajectories=TRUE,diffusion.steps=400,n.trajectory.clusters=15,
                                   ntop.trajectories=1,embedding.knn=T,control.for.neighborhood.density=TRUE,
                                   n.cores=1) 

  
# Pagoda2 Workflow
emat <- ldat$spliced
# this dataset has already been pre-filtered, but this is where one would do some filtering
emat <- emat[,colSums(emat)>=1e3]
# Deduplicate genes
emat = emat[!duplicated(rownames(emat)),]

r <- Pagoda2$new(emat,modelType='plain',trim=10,log.scale=T)
r$adjustVariance(plot=T,do.par=T,gam.k=10)

r$calculatePcaReduction(nPcs=100,n.odgenes=3e3,maxit=300)
r$makeKnnGraph(k=30,type='PCA',center=T,distance='cosine');
r$getKnnClusters(method=multilevel.community,type='PCA',name='multilevel')
r$getEmbedding(type='PCA',embeddingType='tSNE',perplexity=50,verbose=T)

par(mfrow=c(1,2))
r$plotEmbedding(type='PCA',embeddingType='tSNE',show.legend=F,mark.clusters=T,min.group.size=10,shuffle.colors=F,mark.cluster.cex=1,alpha=0.3,main='cell clusters')
r$plotEmbedding(type='PCA',embeddingType='tSNE',colors=r$counts[,"Xist"],main='Xist')  










## Single gene Trajectory analysis

















emat <- ldat$spliced; nmat <- ldat$unspliced
emat@Dimnames[[2]] = str_replace(emat@Dimnames[[2]] ,"^mf_d[0-9]:","")
emat@Dimnames[[2]] = str_replace(emat@Dimnames[[2]] ,"x","")
nmat@Dimnames[[2]] = str_replace(nmat@Dimnames[[2]] ,"^mf_d[0-9]:","")
nmat@Dimnames[[2]] = str_replace(nmat@Dimnames[[2]] ,"x","")


# emat <- emat[,rownames(mf_d9@meta.data)]; nmat <- nmat[,rownames(mf_d9@meta.data)]; # restrict to cells that passed p2 filter
emat <- emat[,WhichCells(mf_d9, idents =c("Relma","Lining","Aqp1+","Spp1+","Il1b+","Stmn1+","MHC-II+"))]; nmat <- nmat[,WhichCells(mf_d9, idents =c("Relma","Lining","Aqp1+","Spp1+","Il1b+","Stmn1+","MHC-II+"))]; # restrict to cells that are in large clusters

## Only include bigger more interesting clusters



# take cluster labels
cluster.label <- Idents(mf_d9)
cell.colors <- sccore::fac2col(cluster.label)
# take embedding
emb <-  Embeddings(object = mf_d9, reduction = "umap")

cell.dist <- as.dist(1-armaCor(t(mf_d9@reductions$pca@cell.embeddings)))

emat <- filter.genes.by.cluster.expression(emat,cluster.label,min.max.cluster.average = 0.5)
nmat <- filter.genes.by.cluster.expression(nmat,cluster.label,min.max.cluster.average = 0.05)
length(intersect(rownames(emat),rownames(nmat)))
genes = intersect(rownames(emat),rownames(nmat))
#############################################
fit.quantile <- 0.02
rvel.cd <- gene.relative.velocity.estimates(emat,nmat,deltaT=1,kCells=20,cell.dist=cell.dist,fit.quantile=fit.quantile, n.cores = 16)

show.velocity.on.embedding.cor(emb,rvel.cd,n=300,scale='sqrt',cell.colors=cell.colors,alpha=0.5,cex=0.8,arrow.scale=5,show.grid.flow=TRUE,min.grid.cell.mass=0.5,grid.n=40,arrow.lwd=1,do.par=F,cell.border.alpha = 0.1, n.cores =16)
##############################################  


# gene <- genes[i]
gene = "Mt4"
gene.relative.velocity.estimates(emat,nmat,deltaT=1,kCells = 20,kGenes=1,fit.quantile=fit.quantile,cell.emb=Embeddings(object = mf_d9, reduction = "umap"),
                             cell.colors=cell.colors,cell.dist =cell.dist,show.gene=gene, old.fit=Tool(object = bm,  slot = "RunVelocity"),do.par=T, n.cores = 20)
i = i+1


show.velocity.on.embedding.cor(emb = Embeddings(object = mf_d9, reduction = "umap"), vel = Tool(object = bm,  slot = "RunVelocity"), 
                               n = 40, scale = "sqrt",  cell.colors = cell.colors ,control.for.neighborhood.density=TRUE,
                               cex = 1, arrow.scale = 2, show.grid.flow = TRUE, min.grid.cell.mass = 1, grid.n = 40, arrow.lwd = 2.2, 
                               do.par = FALSE, cell.border.alpha = 0.1, n.cores = 20,show.trajectories=TRUE,diffusion.steps=400,sigma = 2.5)

## Trajectory Modelling
x <- show.velocity.on.embedding.eu(emb = Embeddings(object = mf_d9, reduction = "umap") ,vel = Tool(object = bm, slot = "RunVelocity")
                                   ,n=40,scale='sqrt',cell.colors=ac(cell.colors,alpha=cell.alpha),cex=1,
                                   nPcs=30,sigma=2.5,show.trajectories=TRUE,diffusion.steps=400,n.trajectory.clusters=15,
                                   ntop.trajectories=1,embedding.knn=T,control.for.neighborhood.density=TRUE,n.cores=40) 



which(names(ac(x = cell.colors, alpha = 0.5)) == names(Idents(bm)))


x <- show.velocity.on.embedding.eu(Embeddings(object = mf_d9, reduction = "umap"),Tool(object = bm, slot = "RunVelocity"),n=30,scale='sqrt',cell.colors=cell.colors,nPcs=20,sigma=2.5,show.trajectories=TRUE,diffusion.steps=200,n.trajectory.clusters=10,ntop.trajectories=1,embedding.knn=T,control.for.neighborhood.density=TRUE,n.cores=40) 

