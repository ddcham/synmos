#!/usr/bin/env Rscript
library("ggbeeswarm")
library("vsn")
library("pheatmap")
library("RColorBrewer")
library("genefilter")
library(DESeq2)
library(EnhancedVolcanoJitter)
library(readxl)
library(rstatix)
library(ggpubr)
library(stringr)
library(AnnotationDbi)
library(org.Mm.eg.db)
library(KEGGREST)
library(ggkegg)

################### Helper functions ############################
boxplot_exp = function(gene, tpms){
  test = tpms[gene,]
  
  
  # test = log(test)
  # test[,25]
  
  # colnames(test) =  c("Ctrl_4h.1","Ctrl_4h.2" , "Ctrl_4h.3" ,"Ctrl_24h.1","Ctrl_24h.2","Ctrl_24h.3","Gluc_4h.1","Gluc_4h.2", "Gluc_4h.3" ,"Gluc_24h.1","Gluc_24h.2","Gluc_24h.3", "LPS.Gluc_4h.1" ,"LPS.Gluc_4h.2","LPS.Gluc_4h.3","LPS.Gluc_24h.1","LPS.Gluc_24h.2","LPS.Gluc_24h.3","LPS_4h.1","LPS_4h.2","LPS_4h.3","LPS_24h.1","LPS_24h.2","LPS_24h.3")
  colnames(test) = paste(targets$Stimulation)
  tempnames = unique(colnames(test))
  colnames(test) = paste(colnames(test), rep(1:3,4), sep ="_")
  # test = reshape(test, direction='long', 
  #         varying= c("Ctrl_4h.1","Ctrl_4h.2" , "Ctrl_4h.3" ,"Ctrl_24h.1","Ctrl_24h.2","Ctrl_24h.3","Gluc_4h.1","Gluc_4h.2", "Gluc_4h.3" ,"Gluc_24h.1","Gluc_24h.2","Gluc_24h.3", "LPS.Gluc_4h.1" ,"LPS.Gluc_4h.2","LPS.Gluc_4h.3","LPS.Gluc_24h.1","LPS.Gluc_24h.2","LPS.Gluc_24h.3","LPS_4h.1","LPS_4h.2","LPS_4h.3","LPS_24h.1","LPS_24h.2","LPS_24h.3"), 
  #         timevar='var',
  #         times=c('Ctrl_4h',"Ctrl_24h", 'Gluc_4h',"Gluc_24h","LPS.Gluc_4h","LPS.Gluc_24h","LPS_4h","LPS_24h"),
  #         v.names=c('1','2','3'))
  
  test = reshape(test, direction='long', 
                 varying= colnames(test), 
                 timevar='var',
                 times=unique(tempnames),
                 v.names=c('1','2','3'))
  
  
  
  names(test) = c("stimulation","r1","r2","r3","id") 
  
  
  long <- test %>% gather(replicate , value, -c(stimulation,id))
  long$condition = factor(long$stimulation, levels = c("naive","naive + OPN","naive + FGF2","naive + FGF7","STIA", "STIA + OPN", "naive + FGF2 + OPN","naive + FGF7 + OPN" ))
  long$genotype = gsub("[A-za-z\\+\\.]+_","",long$stimulation)
  
  my_comparisons <- list( c("naive", "naive + FGF2"), c("naive + FGF2", "STIA") ,c("STIA","STIA + OPN"), c("STIA + OPN","naive + FGF2 + OPN"))  
  
  p1 = ggplot(long, aes(x=condition,y = value, fill = stimulation)) + 
    labs(fill = "Stimulation") +
    stat_boxplot(geom='errorbar', linetype=1, width=0.5)+  #whiskers  
    geom_boxplot(outlier.shape=1) +    
    stat_summary(fun=mean, geom="point", size=2) + 
    ylab ("Relative mRNA expression") +
    xlab ("Treatment condition") +
    ggtitle(gene) +
    theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)) +
    geom_signif(comparisons = my_comparisons  ,
                map_signif_level=TRUE, test = "t.test", step_increase = .06) 
  stat_compare_means(method ="t.test", comparisons = my_comparisons) # Add pairwise comparisons p-value
  
  return(p1)
}
boxplot_exp_nofgf7 = function(gene, tpms){
  test = tpms[gene,]
  
  
  # test = log(test)
  # test[,25]
  
  # colnames(test) =  c("Ctrl_4h.1","Ctrl_4h.2" , "Ctrl_4h.3" ,"Ctrl_24h.1","Ctrl_24h.2","Ctrl_24h.3","Gluc_4h.1","Gluc_4h.2", "Gluc_4h.3" ,"Gluc_24h.1","Gluc_24h.2","Gluc_24h.3", "LPS.Gluc_4h.1" ,"LPS.Gluc_4h.2","LPS.Gluc_4h.3","LPS.Gluc_24h.1","LPS.Gluc_24h.2","LPS.Gluc_24h.3","LPS_4h.1","LPS_4h.2","LPS_4h.3","LPS_24h.1","LPS_24h.2","LPS_24h.3")
  # colnames(test) = paste(targets$Stimulation)
  tempnames = unique(colnames(test))
  colnames(test) = paste(colnames(test), rep(1:3,4), sep ="_")
  # test = reshape(test, direction='long', 
  #         varying= c("Ctrl_4h.1","Ctrl_4h.2" , "Ctrl_4h.3" ,"Ctrl_24h.1","Ctrl_24h.2","Ctrl_24h.3","Gluc_4h.1","Gluc_4h.2", "Gluc_4h.3" ,"Gluc_24h.1","Gluc_24h.2","Gluc_24h.3", "LPS.Gluc_4h.1" ,"LPS.Gluc_4h.2","LPS.Gluc_4h.3","LPS.Gluc_24h.1","LPS.Gluc_24h.2","LPS.Gluc_24h.3","LPS_4h.1","LPS_4h.2","LPS_4h.3","LPS_24h.1","LPS_24h.2","LPS_24h.3"), 
  #         timevar='var',
  #         times=c('Ctrl_4h',"Ctrl_24h", 'Gluc_4h',"Gluc_24h","LPS.Gluc_4h","LPS.Gluc_24h","LPS_4h","LPS_24h"),
  #         v.names=c('1','2','3'))
  
  test = reshape(test, direction='long', 
                 varying= colnames(test), 
                 timevar='var',
                 times=unique(tempnames),
                 v.names=c('1','2','3'))
  
  
  
  names(test) = c("stimulation","r1","r2","r3","id") 
  
  
  long <- test %>% gather(replicate , value, -c(stimulation,id))
  long$condition = factor(long$stimulation, levels = c("naive","naive + OPN","naive + FGF2", "naive + FGF2 + OPN" ))
  long$genotype = gsub("[A-za-z\\+\\.]+_","",long$stimulation)
  
  my_comparisons <- list( c("naive", "naive + FGF2"), c("naive + FGF2", "naive + FGF2 + OPN") )  
  custom_colors <- c("naive" = "#000000", "naive + FGF2" = "#e6c16a", "naive + OPN" = "#1d6b81", "naive + FGF2 + OPN" = "#339770")
  
  p1 = ggplot(long, aes(x=condition,y = value, fill = stimulation)) + 
    labs(fill = "Stimulation") +
    stat_boxplot(geom='errorbar', linetype=1, width=0.5)+  #whiskers
    geom_boxplot(outlier.shape=1) +
    stat_summary(fun=mean, geom="point", size=2) + 
    ylab ("Relative mRNA expression") +
    xlab ("Treatment condition") +
    ggtitle(gene) +
    theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)) +
    geom_signif(comparisons = my_comparisons  ,
                map_signif_level=TRUE, test = "t.test", step_increase = .06) +
    scale_fill_manual(values = custom_colors) 
  stat_compare_means(method ="t.test", comparisons = my_comparisons) # Add pairwise comparisons p-value
  
  return(p1)
}
convtosymbol = function(x){
  x$gene =mapIds(org.Mm.eg.db,
                 keys=rownames(x), 
                 column="SYMBOL",
                 keytype="ENSEMBL",
                 multiVals="first")
  x = x[complete.cases(x$gene), ]
  x = x[!duplicated(x$gene),]
  rownames(x) = x$gene
  x$gene = NULL
  return(x)
}


################### Helper functions ############################


setwd("~/recovery/austausch/austausch_markus/")


targets = data.frame(sample_id = paste0("s", seq(1, 24)),
                     sample_name = c("C1A","C1B","C1C","C2A","C2B","C2C","C3A","C3B","C3C","C4A","C4B","C4C","C5A","C5B","C5C","C6A","C6B","C6C","C7A","C7B","C7C","C8A","C8B","C8C"),
                     Stimulation = rep(c("STIA","STIA + OPN","naive","naive + FGF2","naive + FGF7","naive + FGF2 + OPN","naive + FGF7 + OPN","naive + OPN"), each = 3))

# targets$Stimulation = rep(c("Naive_control","naive+FGF9","CIA_control","CIA+OPN"),each = 3)
# targets = targets[,c(1,5,6)]
names(targets) = c("Sample_ID","Sample_name","Stimulation")


co = read.table("~/recovery/austausch/austausch_markus/fibro_bulk_3/fastqs/genecount_name", sep = "\t", header = T, quote = "", fill = T)
avglenfile = "~/recovery/austausch/austausch_jp/mm10-average-gene-lengths-for-fpkm-calc.csv.gz"
# form = ~Stimulation


names(co)[7:30] = gsub("(_EKRN.+)|(_\\.sorted.+)|(_MKRN.+)|","",names(co)[7:30], perl = T)
names(co)[7:30] = gsub("_\\..+$","",names(co)[7:30], perl = T)


des <- model.matrix(form, targets)
des <- des[, colSums(des) > 0]  # remove empty columns
colnames(des) <- gsub("\\b(Stimulation)", "", colnames(des)) 


## Form for only one condition ()
dds <- DESeqDataSetFromMatrix(countData = co[, c(1,7:12)],
                              colData = targets[c(1:6),],
                              design = ~Stimulation,
                              tidy = T)
## Form for only one timepoint (4h)
dds <- DESeqDataSetFromMatrix(countData = co[, c(1,7:22)],
                              colData = targets[c(1:16),],
                              design = ~Treatment,
                              tidy = T)

## Form for only everything but fgf7 conditions
dds <- DESeqDataSetFromMatrix(countData = co[, c(1,7:18,22:24,28:30)],
                              colData = targets[c(1:12,16:18,22:24),],
                              design = ~Stimulation,
                              tidy = T)

## Form when investigating multiple conditions
dds <- DESeqDataSetFromMatrix(countData = co[, c(1,7:30)],
                              colData = targets,
                              design = ~Stimulation,
                              tidy = T)

# ## Form for only LPS and LPS.Gluc
# dds <- DESeqDataSetFromMatrix(countData = co[, c(1,7:18)],
#                               colData = targets,
#                               design = ~stim + condition + stim:condition ,
#                               tidy = T)
# 


dds
keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep,]
rownames(dds) = str_replace(rownames(dds),"\\.[0-9]+","")
# dds$Genotype <- relevel(dds$Genotype, ref = "Acod1 KO")
dds$Stimulation = relevel(dds$Stimulation, ref = "naive")

dds <- DESeq(dds, betaPrior = F ) 
# ddsLRT <- DESeq(dds1, test="LRT", reduced= ~ 1)
res <- results(dds)
contrast = c("Stimulation", "naive + FGF2", "naive + FGF2 + OPN")
AC <- results(dds, contrast= contrast,
              independentFiltering=TRUE, alpha=0.05, pAdjustMethod="BH", parallel=TRUE)
AC <- lfcShrink(dds, contrast= contrast, res=AC,type="ashr")


rownames(AC) = str_replace(rownames(AC),"\\.[0-9]+","")
AC$genename = mapIds(org.Mm.eg.db,
                     keys= rownames(AC),
                     column="SYMBOL",
                     keytype="ENSEMBL",
                     multiVals="first")
AC = AC[complete.cases(AC$genename),]

keyvals <- ifelse(
  AC$log2FoldChange < -.5 & AC$padj <10e-24, '#186d83',
  ifelse(AC$log2FoldChange > .5 & AC$padj < 10e-24 , '#35a177',
         'black'))
keyvals[is.na(keyvals)] <- 'black'
names(keyvals)[keyvals == '#186d83'] <- 'up'
names(keyvals)[keyvals == 'black'] <- 'none'
names(keyvals)[keyvals == '#35a177'] <- 'down'



volc = EnhancedVolcanoJitter(AC,
                       lab = AC$genename,
                       # selectLab = c("Il1b","Ccr5","Cd163","Gpx3","Ptx3","Nos2"),
                       selectLab = AC$genename[which(AC$padj < 10e-150)],
                       x = 'log2FoldChange',
                       y = 'padj',
                       # xlab = bquote(~Log[2]~ 'fold change'),
                       pCutoff = 10e-24,
                       FCcutoff = .5,
                       pointSize = 1.0,
                       title = paste0(contrast[2]," vs ",contrast[3]),
                       labSize = 3,
                       colCustom = keyvals,
                       colAlpha = 1,
                       gridlines.major = F,
                       gridlines.minor = F,
                       # drawConnectors = F,
                       # min.segment.length = unit(1000,"mm"),
                       # directionConnectors = "both"
                       
                       
)
pdf("~/recovery/Manuscripts/plots/volcano_naivefgf2_naivefgf2opn.pdf", width = 5.5, height = 6)

volc
dev.off()



################ Generate TPMs ###############
if (file.exists(avglenfile)) {
  fpkm.lens <- read.table(gzfile(avglenfile), sep = "\t", header = T)
  fpkm.lens <- setNames(fpkm.lens[, 1], rownames(fpkm.lens))
} else {
  fpkm.lens <- fpkm.annotation(GTF, "Mus musculus")
  write.table(
    data.frame(ensembl = names(fpkm.lens), avglen = fpkm.lens),
    gzfile(avglenfile), sep = "\t", quote = F, row.names = F
  )
}

mcols(dds)$basepairs <- fpkm.lens[rownames(dds)]
tpms <- with(list(fpkms = fpkm(dds, robust = T)), {
  sweep(fpkms, 2, colSums(fpkms, na.rm = T), "/") * 1e6
})
tpms = as.data.frame(tpms)
tpms = convtosymbol(tpms)
names(tpms) = dds$Stimulation
## remove FGF7 conditions
tpms = tpms[,-c(1,2,3,4,5,6,13,14,15,19,20,21)]
names(tpms) = gsub("\\.[1-2]","",names(tpms))
# For user input design matrices one can only use numeric vectors with one element for each element in resultsNames(dds)



# Figure out how to do Lfc shrink with determining comparisons
# resLFC <- lfcShrink(dds, coef = "LPS.Gluc", type="apeglm")
# resLFC

# plotMA(res.LPS.LPS.Gluc, ylim=c(-2,2))
# plotMA(resLFC, ylim=c(-2,2))


# plotCounts(dds, gene=which.min(res.LPS.LPS.Gluc$padj), intgroup="Stimulation")


# Extracting transformed values
vsd <- vst(dds, blind=FALSE)
rld <- rlog(dds, blind=FALSE)
head(assay(vsd), 3)

ntd <- normTransform(dds)

meanSdPlot(assay(ntd))


select <- sort(rowMeans(counts(dds,normalized=F)),
               decreasing=T)[1:100]
select <- AC$genename[order(AC$padj,
                            decreasing=F)[1:30]]
# select <- AC$genename[which(AC$padj < 0.05)]
names(select) = str_replace(names(select),"\\.[0-9]+","")
names(select) = mapIds(org.Mm.eg.db,
                     keys= names(select),
                     column="SYMBOL",
                     keytype="ENSEMBL",
                     multiVals="first")
select = c("Mmp3","Ccl2","Pdpn","Tgfb1","Mmp10","Il6") #FAP und THY1 maybe?
# names(select = select[complete.cases(select$genename),]
df <- as.data.frame(colData(dds)[,c("Stimulation")])
names(df) = "Stimulation"
# ann_colors = list(
  # Stimulation = c("STIA"="black", "STIA + OPN"="white", "naive" = "", "naive + FGF2" = "","naive + FGF2 + OPN" = "","naive + OPN" = ""))

p1 = pheatmap(na.omit(log1p(tpms[select,-c(1:6)])),
              # color = my_color,
              cluster_cols =   F,
              show_colnames = F,
              show_rownames = T,
              name = "Log(TPM)",
              column_title ="",
              # annotation_col = df
)
pdf("~/recovery/Manuscripts/plots/select_genes_naive_naivefgf2.pdf",height = 1.5 , width =3)
p1
dev.off()
p1 = pheatmap(na.omit(scale(tpms[select,])),
              # color = c("blue","red"),
              cluster_cols =   F,
              show_rownames = T,
              name = "z-score",
              column_title ="Top 50 naive vs naive + FGF2"
)
p1
p1 = pheatmap(na.omit(log1p(tpms[names(select),])),
              # color = my_color,
              cluster_cols =   F,
              show_rownames = T,
              name = "Relative Expression"
)
p1
pdf("~/recovery/Manuscripts/plots/top50_genes_naive_naivefgf2.pdf", width = 5.5, height = 5)
p1
dev.off()
p1 = pheatmap(scale(na.omit(log1p(tpms[select,]))),
              # color = my_color,
              cluster_cols =   F,
              show_rownames = T,
              name = "Relative Expression"
)
dev.off()
p1
pheatmap(scale(assay(ntd)[names(select),]), cluster_rows=FALSE, show_rownames=FALSE,
         cluster_cols=FALSE)




p1 = pheatmap(log1p(tpms[grepl(rownames(tpms),pattern = "^Mmp"),]),
              # color = my_color,
              cluster_cols =   F,
              show_rownames = T,
              name = "Relative Expression"
)








# Sample to Sample Distances
# 

sampleDists <- dist(t(assay(vsd)))

sampleDistMatrix <- as.matrix(sampleDists)
rownames(sampleDistMatrix) <- paste(vsd$Stimulation, sep="-")
colnames(sampleDistMatrix) <- NULL
colors <- colorRampPalette( rev(brewer.pal(9, "Blues")) )(255)
pheatmap(sampleDistMatrix,
         clustering_distance_rows=sampleDists,
         clustering_distance_cols=sampleDists,
         col=colors)

# PCA analysis

# plotPCA(vsd, intgroup=c("Stimulation"))
colors <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442", 
                   "#0072B2", "#D55E00", "#CC79A7", "#999999")

pcaData <- plotPCA(vsd, intgroup=c("Stimulation"), returnData=TRUE)
percentVar <- round(100 * attr(pcaData, "percentVar"))
ggplot(pcaData, aes(PC1, PC2)) +
  
  # geom_text(aes(label= pcaData$group), size=2.5, hjust=1, vjust=-1) + 
  geom_point(aes(colour=pcaData$group), size = 3.5) + 
  xlab(paste0("PC1: ",percentVar[1],"% variance")) +
  ylab(paste0("PC2: ",percentVar[2],"% variance")) + 
  scale_color_manual(values = colors) +
  
  # geom_point(size=5) +
  coord_fixed(ratio  = 2)



 
  
print(plot)

plotPCA(vsd, intgroup=c("Treatment"))

## Scatterplot of Normalized Counts for specific genes

topGene <- rownames(res.LPS.LPS.Gluc)[which.min(res.LPS.LPS.Gluc$padj)]
topGene <- rownames(res.LPS.LPS.Gluc)[260]
topGene <- rownames(res.LPS.LPS.Gluc)[345]
# topGene <- rownames(res.LPS.LPS.Gluc)[407]
# topGene <- rownames(res.LPS.LPS.Gluc)[471]




geneCounts <- plotCounts(dds, gene = "ENSMUSG00000055095", intgroup = c("Stimulation"),
                         returnData = TRUE)
stat.test <- geneCounts %>% 
  t_test(count ~ Stimulation) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>% 
  mutate(y.position = c(3.2))
stat.test %>% as.data.frame()
ggplot(geneCounts, aes(x = Stimulation, y = count)) +
  scale_y_log10() +  geom_beeswarm(cex = 3) +
  stat_pvalue_manual(stat.test, label = "p.adj.signif", tip.length = 0.01)


## Volcano Plot of differentially expressed genes

keyvals <- ifelse(
  AC$log2FoldChange < -.5 & AC$padj <10e-24, '#186d83',
  ifelse(AC$log2FoldChange > .5 & AC$padj < 10e-24 , '#35a177',
         'black'))
keyvals[is.na(keyvals)] <- 'black'
names(keyvals)[keyvals == '#186d83'] <- 'up'
names(keyvals)[keyvals == 'black'] <- 'none'
names(keyvals)[keyvals == '#35a177'] <- 'down'



volc = EnhancedVolcano(AC,
                       lab = AC$genename,
                       # selectLab = c("Il1b","Ccr5","Cd163","Gpx3","Ptx3","Nos2"),
                       # selectLab = AC$genename[which(AC$padj < 10e-5)],
                       x = 'log2FoldChange',
                       y = 'padj',
                       pCutoff = 10e-5,
                       FCcutoff = .5,
                       pointSize = 1.0,
                       title = "MSU vs MSU + OPN",
                       labSize = 3,
                       # colCustom = keyvals,
                       colAlpha = 1,
                       gridlines.major = F,
                       gridlines.minor = F,
                       # drawConnectors = F,
                       # min.segment.length = unit(1000,"mm"),
                       directionConnectors = "both"
                       
                       
) 
volc
ggsave(file="~/austausch/austausch_jp/IRG1_KO_seq_2/volc_plot_WTvsKO_normalizedfortreatment_without_labels.svg", plot=volc, width=8, height=8)

murine_genes <- c("Fap", "Pdpn", "Thy1", "Mmp3", "Mmp10","Fgfr1" ,
                  "Il6", "Cxcl12", "Col1a1", "Vcam1", "Icam1")

p1 = boxplot_exp("Tgfb1", log1p(tpms))
p1
## Gene Clustering
##
#
## Boxplots expression

pdf("~/recovery/Manuscripts/plots/boxplot_ccl2.pdf", width = 5.5, height = 5)
boxplot_exp_nofgf7("Ccl2",tpms)
dev.off()
##


## Plot the top differentially expressed genes across all conditions
# mat  <- assay(vsd)[ rownames(res.LPS.Gluc24.LPS24[which(res.LPS.Gluc24.LPS24$padj < 0.01),]), ]
mat  <- assay(vsd)[ select, ]
rownames(mat) = str_replace(rownames(mat),"\\.[0-9]+","") 
rownames(mat) =as.vector( mapIds(org.Mm.eg.db,
                                 keys= rownames(mat), 
                                 column="SYMBOL",
                                 keytype="ENSEMBL",
                                 multiVals="first"))
rownames(mat) = toupper(rownames(mat))
mat = mat[AC$genename,]
mat <- mat[is.na(rownames(mat))==F,]
mat  <- mat - rowMeans(mat)
anno <- as.data.frame(colData(vsd)[, c("Stimulation","Genotype")])
anno$Genotype = gsub("[0-9]+$","",anno$Genotype)
Var1 = c("grey44","orange1","cyan2","seagreen2","red","yellow","blue","green")
Var2 = c("orangered","")
names(Var1) = c("Ctrl4","Gluc4","LPS4","LPS.Gluc4","Ctrl24","Gluc24","LPS24","LPS.Gluc24")
anno_colors = list(Stimulation = Var1)

Heatmap(scale(mat4), 
        # annotation_col = anno, 
        # annotation_colors = anno_colors, 
        col = my_color,
        cluster_columns = F,
        show_row_names =  F, 
        show_column_names = F) 
Heatmap(mat24[rownames(mat4),], 
        # annotation_col = anno, 
        # annotation_colors = anno_colors, 
        col = my_color,
        cluster_columns = F,
        show_row_names =  F, 
        show_column_names = F)






genematrix = as.data.frame(mat[,1:4])
genematrix[,1] = rowMeans(mat[,1:3])
genematrix[,2] = rowMeans(mat[,4:6])
genematrix[,3] = rowMeans(mat[,7:9])
genematrix[,4] = rowMeans(mat[,10:12])
colnames(genematrix) = c("Ctrl","Gluc","LPS","LPS.Gluc")
genematrix$genesymbol = rownames(genematrix)
## Average across biological replicates (3)
## perform PEA (focusing on Metabolic pathways)




genematrix$entrez <- mapIds(org.Mm.eg.db,
                            keys= genematrix$genesymbol,
                            column="ENTREZID",
                            keytype="SYMBOL",
                            multiVals="first")



col_fun = colorRamp2(c(-5, 0, 5), c("white", "grey", "red"))


# ha = columnAnnotation(foo = anno_mark(at = c(1,4,15,ncol(n)), labels = labels))
hr = rowAnnotation(
  pvalue = anno_simple(n, col = col_fun2),
  annotation_name_side = "top")
# lgd_pvalue = Legend(title = "p-value", col_fun = col_fun2, at = c(0, 4, 8, 12), 
# labels = c("1", "1e-4", "1e-8", "1e-12"), direction = "horizontal",legend_width = unit(2, "cm"))
# lgd = Legend(col_fun = col_fun, title = "log(Expression)", at = c(0,1,2,3,4), direction = "horizontal",legend_width = unit(2, "cm"))

# pd = packLegend(lgd, lgd_pvalue, direction = "horizontal")


# c("Ctrl", "Gluc", "LPS", "LPS.Gluc")





## Find differentially expressed genes with low expression in one condition and elevated expression in the other
## Thresholds: plot log(density) of counts -> bimodal pattern: lower peak lowly expressed genes: threhshold


plot(density(log(assay(dds))))

diffgenesBvsAB = topVarGenesBvsAB

diffgenes_count = assay(dds)[rownames(diffgenesBvsAB),]
diffgenes_count = diffgenes_count[,7:12]
diffgenes_count = data.frame(LPS = rowMeans(diffgenes_count[,1:3]), LPS.Gluc = rowMeans(diffgenes_count[,4:6]))
head( diffgenes_count)

candidates_UP = diffgenes_count[which(diffgenes_count$LPS <20 & diffgenes_count$LPS.Gluc > 55),]
candidates_DOWN = diffgenes_count[which(diffgenes_count$LPS.Gluc <20 & diffgenes_count$LPS > 55),]


candidates_all = c(rownames(candidates_UP),rownames(candidates_DOWN))
length(candidates_all)

# symbol= mapIds(org.Mm.eg.db,
#                 keys= rownames(candidates_UP),
#                 column="SYMBOL",
#                 keytype="ENSEMBL",
#                 multiVals="first")

mat  <- assay(dds)[ candidates_all, ]
mat = mat[,7:12]
mat = log1p(mat)

rownames(mat) =as.vector( mapIds(org.Mm.eg.db,
                                 keys= rownames(mat), 
                                 column="SYMBOL",
                                 keytype="ENSEMBL",
                                 multiVals="first"))

mat <- mat[is.na(rownames(mat))==F,]
# mat  <- mat - rowMeans(mat)
anno <- as.data.frame(colData(vsd)[, c("Stimulation","Genotype")])
Var1 = c("grey44","orange1","cyan2","seagreen2")
names(Var1) = c("Ctrl","Gluc","LPS","LPS.Gluc")
anno_colors = list(Stimulation = Var1)
pheatmap(mat, annotation_col = anno, annotation_colors = anno_colors, cluster_cols = F)




library(dorothea)
library(bcellViper)
library(dplyr)
library(viper)

# accessing expression data from bcellViper
data(bcellViper, package = "bcellViper")

# acessing (human) dorothea regulons
# for mouse regulons: data(dorothea_mm, package = "dorothea")
data(dorothea_mm, package = "dorothea")


regulons = dorothea_mm %>%
  filter(confidence %in% c("A","B"))


## From the TPM calculation in other script
tpms_viper = tpms
tpms_viper = tpms_viper[complete.cases(tpms_viper), ]
## TEMP ###
# # tpms_viper = data.frame(assay(ntd))
# tpms_viper$genename = mapIds(org.Mm.eg.db,
#                              keys= rownames(tpms_viper),
#                              column="SYMBOL",
#                              keytype="ENSEMBL",
#                              multiVals="first")
# tpms_viper = tpms_viper[complete.cases(tpms_viper$genename),]
# tpms_viper = tpms_viper[!duplicated(tpms_viper$genename),]
# rownames(tpms_viper) = tpms_viper$genename
# tpms_viper$genename = NULL
# ## TEMP ###

# rownames(tpms_viper) = tpms_viper$gene
# tpms_viper$gene = NULL
# head(tpms_viper)

RowVar <- function(x, ...) {
  rowSums((x - rowMeans(x, ...))^2, ...)/(dim(x)[2] - 1)
}
# oldtfs = c("E2f4","Jun","Nfkb1","Rela","Spi1","Stat3","Irf9","Rel","Fos","Foxl2","Hif1a","Stat2","Irf1","Stat1","Nfya","Rest","Egr1","Esr1","Fosl2","Ets1","Sp1","Srebf1","Trp53","Hnf1a","Hnf4a","Nfkb2","Sox10","Stat5a","Stat5b","Erg","Klf4","Etv4","Twist1","Nfatc2","Rxra","Arnt","Nr5a1","Rfx5","Sox2","Nfe2l2","Pax6","Pou2f1","Creb1","Ets2","Atf4","Epas1","Jund","Smad3","Bach1","Fosl1")
names(tpms_viper) = paste(names(tpms_viper),rep(1:3,4),sep = "_")
tpms_viper = tpms_viper[,c(7:12,16:18)]

tf_activities <- run_viper(tpms_viper, regulons, 
                           options =  list(method = "scale", minsize = 4, 
                                           eset.filter = FALSE, cores = 1, 
                                           verbose = FALSE))

# names(tf_activities) = gsub("_[0-9]$","",names(tf_activities))
names(tpms_viper) = gsub("_[0-9]$","",names(tpms_viper))

# Sort for variance across all samples then select the top 20 TF for visualisation

# highly_variable_tfs = as.data.frame(RowVar(tf_activities[,oldtfs]))

highly_variable_tfs = as.data.frame(RowVar(tf_activities[,c(4,5,6,7,8,9)])) %>% top_n(30)
highly_variable_tfs = as.data.frame(RowVar(tf_activities)) %>% top_n(30)


palette_length = 100
my_color = colorRampPalette(c("Darkblue", "white","red"))(palette_length)

my_breaks <- c(seq(min(tf_activities), 0, 
                   length.out=ceiling(palette_length/2) + 1),
               seq(max(tf_activities)/palette_length, 
                   max(tf_activities), 
                   length.out=floor(palette_length/2)))


colnames(tf_activities) = gsub("_[0-9]$","",colnames(tf_activities), perl = T)

# tf_activities = tf_activities[,c(1:12,19:24,13:18)]

pheatmap(tf_activities[rownames(highly_variable_tfs),], 
         fontsize_row = 8,
         color = my_color,
         name = "Relative TF activity",
         # column_order = factor(colnames(tf_activities), levels = c("Ctrl4","Ctrl4","Ctrl4","Gluc4","Gluc4","Gluc4","LPS.Gluc4","LPS.Gluc4","LPS.Gluc4","LPS4","LPS4","LPS4","Ctrl24","Ctrl24","Ctrl24","Gluc24","Gluc24","Gluc24","LPS.Gluc24","LPS.Gluc24","LPS.Gluc24","LPS24","LPS24","LPS24")),
         # breaks = my_breaks,
         column_split = factor(c(rep("N",3),rep("NFGF9",3),rep("C",3),rep("COPN",3)),levels = c("N","NFGF9","C","COPN")),
         main = "TF enrichment (AB)",
         # angle_col = 45,
         treeheight_col = 0,
         show_rownames = T,
         border_color = NA,
         cluster_cols = F,
         cluster_rows = T,
         # row_order = factor(oldtfs),
         legend = T
         # top_annotation = HeatmapAnnotation(foo = anno_block(gp = gpar(fill = c("grey","grey")),
         #                                                     labels = c("WT", "KO"),
         #                                                     labels_gp = gpar(col = "white", fontsize = 8))),
         
         
         
         
         # legend_breaks = c(-5,0,5,max(tf_activities)),
         # legend_labels = c(-5,0,5,"TF activity")
)

##################### Pathway analysis #####################################################
library(pathfindR)
library("readxl")

# test = read.table("genecount_name", sep = "\t", header = T, quote = "", fill = T)
# diff_df = as.data.frame (diff_df)
# names(diff_df)
# clus_markers = macro_markers[which(macro_markers$type == "Cxcl12+"),]
# diff_df = clus_markers[,c(6,2,5)]
# diff_df = markers_d7[which(markers_d7$cluster == "KI67+"),c(7,2,5)]
diff_df = as.data.frame( AC[,c(6,2,5)])
diff_df$padj[is.na(diff_df$padj)] <- 0

# diff_df = diff_df[complete.cases(diff_df),]
# diff_df = as.data.frame(diff_df)
# diff_df$names = mapIds(org.Mm.eg.db,
#                        keys=rownames(diff_df), 
#                        column="SYMBOL",
#                        keytype="ENSEMBL",
#                        multiVals="first")
# diff_df = diff_df[complete.cases(diff_df),]
# 
# ## Remove duplicated gene names as conversion might not have worked for these
# diff_df = diff_df[-which(diff_df$names %in% diff_df$names[duplicated(diff_df$names)]),]
# # diff_df = diff_df[!duplicated(diff_df[,c('names')]),]
# # rownames(diff_df) = diff_df$names
# diff_df = diff_df[,c(3,1,2)]
# # diff_df= diff_df[-which(diff_df$pvalue > 1),]

## legacy PEA
# output_df = run_pathfindR(diff_df, p_val_threshold = 0.1, gene_sets = "KEGG",search_method = "GR", grMaxDepth = 2)
output_df = run_pathfindR(diff_df, p_val_threshold = 0.01, gene_sets = "mmu_KEGG",search_method = "GR", n_processes = 15)
# saveRDS(output_df, file  = "~/austausch/muscle_d7_pea_mhcII.rds")
enrichment_chart(result_df = output_df, top_terms = 20)

input_processed <- input_processing(diff_df, pin_name_path = "KEGG", convert2alias = T)
gg_list <- visualize_terms(
  result_df = output_df,
  input_processed = input_processed,
  is_KEGG_result = TRUE
)
trace(visualize_KEGG_diagram, edit = T)
visualize_KEGG_diagram(
  kegg_pw_ids =  "mmu04068",
  input_processed = input_processed,
  legend.position = "right"
)

mmu01521
mmu04668
mmu05417
mmu04064
mmu04350
g <- pathway("mmu04068") 
ggraph(g, layout="manual", x=x, y=y)+
  geom_node_rect(fill="grey",aes(filter=type == "ortholog"))+
  overlay_raw_map("mmu04068")+
  geom_node_point(aes(filter=type == "compound"),
                  shape=21, fill="blue", color="black", size=2)+
  theme_void()











RA_clustered <- cluster_enriched_terms(output_df, plot_dend = FALSE, plot_clusters_graph = F, n_processes = 15)
enrichment_chart(result_df = RA_clustered, top_terms = 1, plot_by_cluster = T)

RA_selected <- subset(RA_clustered, Cluster %in% 5:7)
enrichment_chart(RA_selected, plot_by_cluster = TRUE)


term_gene_heatmap(result_df = output_df, genes_df = diff_df, use_description = T)

term_gene_graph(result_df = output_df, use_description = TRUE, num_terms = 7)

############### GSEA #############
library(fgsea)
library(reactome.db)
stats = as.data.frame(AC[order(AC$pvalue),])
# stats = as.data.frame(stats["log2FoldChange"])

# ranks  = -log1p(stats$pvalue) * stats$log2FoldChange
ranks  = stats$log2FoldChange/stats$lfcSE
names(ranks) = rownames(stats)
ranks = ranks[order(ranks)]


names(ranks) = mapIds(org.Mm.eg.db,
                      keys= names(ranks),
                      column="ENTREZID",
                      keytype="ENSEMBL",
                      multiVals="first")

ranks = ranks[which(is.finite(ranks))]

test <- fgsea(pathways = reactomePathways(names(ranks)),  stats = ranks, nperm = 1e+5, maxSize = 1000)

test[which(test$padj < 0.01), ]$pathway
test[order(test$padj, decreasing = F),]

# x = plotGseaTable(reactomePathways(names(ranks)), ranks, test, gseaParam=0.5)
# x
# install.packages("rempsyc")
library(rempsyc)
x = test %>% dplyr::filter(padj <0.1)  %>% dplyr::select(pathway,pval,padj) %>% nice_table(col.format.p = 2:3,
                                                                                           title = c("Table 1", "GSEA on Reactome pathways using differential genes between HAG vs GM-CSF + HAG as input"),
                                                                                           note = c(
                                                                                             "* p < .1, ** p < .01, *** p < .001"
                                                                                           )
)
x = test %>% dplyr::filter(padj <0.05)  %>% dplyr::select(pathway,pval,padj) %>% nice_table(col.format.p = 2:3,
                                                                                            title = c("Table 1", "GSEA on Reactome pathways using differential genes between STIA vs STIA + OPN as input"),
                                                                                            note = c(
                                                                                              "* p < .05, ** p < .01, *** p < .001"
                                                                                            )
)
flextable::save_as_docx(x, path = "~/recovery/austausch/austausch_markus/fibro_bulk_3/gsea_stiavsstiaopn.docx")


###### GSEA ####
library(Genekitr)


stats = as.data.frame(AC[order(AC$pvalue),])
# stats = as.data.frame(stats["log2FoldChange"])

# ranks  = -log1p(stats$pvalue) * stats$log2FoldChange
ranks  = stats$log2FoldChange/stats$lfcSE
names(ranks) = rownames(stats)
ranks = ranks[order(ranks, decreasing = T)]


names(ranks) = mapIds(org.Mm.eg.db,
                      keys= names(ranks),
                      column="ENTREZID",
                      keytype="ENSEMBL",
                      multiVals="first")
gs <- geneset::getMsigdb(org = "mouse",category = 'H')

gse <- genGSEA(genelist = ranks, geneset = gs)

pathways <- c("HALLMARK_P53_PATHWAY", "HALLMARK_GLYCOLYSIS", "HALLMARK_DNA_REPAIR")
genes <- c("MET", "TP53", "PMM2")
plotGSEA(gse, plot_type = "classic", show_pathway = pathways, show_gene = genes)



library(patchwork)
pathways <- c("HALLMARK_P53_PATHWAY", "HALLMARK_GLYCOLYSIS", "HALLMARK_DNA_REPAIR")
p1 <- plotGSEA(gse, plot_type = "volcano", show_pathway = 3)
p2 <- plotGSEA(gse, plot_type = "volcano", show_pathway = pathways)
p1 + p2 + plot_annotation(tag_levels = "A")

gse$pattern_type <- ifelse(gse$gsea_df$NES < 0, "stripe", "none")

pdf(file = "~/recovery/Manuscripts/plots/Gsea_hallmark_fgf2vsnaive.pdf", height = 4, width = 4 )
p1 = plotGSEA(gse, plot_type = "bar", colour = c("#AD7FB7", "#AD7FB7")) +
  geom_bar_pattern(
    stat = "identity",
    fill = "#AD7FB7",
    colour = "black",
    pattern = "stripe",
    pattern_fill = "black",
    pattern_angle = 45,
    pattern_density = ifelse(gse$gsea_df$NES[order(gse$gsea_df$NES, decreasing = F)] > 0, 0.5, 0),  # Only show pattern on negative bars
    pattern_spacing = 0.03,
    pattern_size = 0.01,
    linewidth = 0.1
  )
dev.off()

gse$fill_color <- ifelse(gse$gsea_df$NES < 0, NA, "skyblue")
gse$outline_color <- ifelse(gse$gsea_df$NES < 0, "firebrick", NA)

plotGSEA(gse, plot_type = "bar", colour = c("#AD7FB7", "#AD7FB7")) 




