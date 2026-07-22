rm(list = ls())
######
setwd('D:/china_japan/scrna_chm/chm_14_pesudo/')
getwd()
#######
#BiocManager::install('zellkonverter')
#BiocManager::install('kstreet13/slingshot')
############
library(zellkonverter)
library(slingshot)
library(scran)
library(scater)
library(igraph)
library(RColorBrewer)
library(tradeSeq)
#################
sc_adata<-zellkonverter::readH5AD('balf_cd4.h5ad',verbose=T,reader = 'R')
sc_adata
plotReducedDim(sc_adata, dimred = 'X_umap', colour_by = 'cluster')+
  scale_color_manual(
  values = c('#ECD078','#9E3F71','#52777A','#E20035', '#542437', '#31BCBA'
  ),name = 'cluster'
)
ss_sce <- slingshot(sc_adata,clusterLabels = 'cluster',reducedDim='X_umap')
ss_sce
custom_colors<-c('#ECD078', '#9E3F71', '#52777A', '#E20035', '#542437', '#31BCBA')
pdf('balf_cd4_01_line.pdf',width=8,height=8)
plot(reducedDims(ss_sce)$X_umap, col = custom_colors[as.numeric(ss_sce$cluster)], pch=16, asp = 1)#
lines(SlingshotDataSet(ss_sce), lwd=2, type = 'lineages', col = 'black',
      show.constraints = TRUE)
dev.off()

ss_sce_curves <- getCurves(ss_sce)
pdf('balf_cd4_02_curves.pdf',width=8,height=8)
plot(reducedDims(ss_sce_curves)$X_umap,
     col = custom_colors[as.numeric(ss_sce$cluster)],
     asp = 1, pch = 16)
lines(SlingshotDataSet(ss_sce_curves), lwd = 3, col = 'black')
dev.off()
ss_curves<-slingCurves(SlingshotDataSet(ss_sce_curves))
pdf('balf_cd4_03_arrow.pdf',width=8,height=8)
plot(reducedDims(ss_sce_curves)$X_umap,
     col = custom_colors[as.numeric(ss_sce$cluster)],
     asp = 1, pch = 16)
lines(SlingshotDataSet(ss_sce_curves), lwd = 3, col = 'black')
for (curve in ss_curves) {
  curve_points <- curve$s[curve$ord, ]
  n_points <- nrow(curve_points)
  x0 <- curve_points[n_points - 1, 1]
  y0 <- curve_points[n_points - 1, 2]
  x1 <- curve_points[n_points, 1]
  y1 <- curve_points[n_points, 2]
  
  arrows(x0, y0, x1, y1, 
         length = 0.1,
         angle = 20,
         lwd = 3,
         col = 'black')
}
dev.off()
pdf('balf_cd4_04_path1.pdf',width=8,height=8)
colors <- colorRampPalette(brewer.pal(11,'Spectral')[-6])(100)
plotcol <- colors[cut(ss_sce_curves$slingPseudotime_1, breaks=100)]
plot(reducedDims(ss_sce_curves)$X_umap, col = plotcol, pch=16, asp = 1)
lines(SlingshotDataSet(ss_sce_curves), lwd=2, col='black')
dev.off()

pdf('balf_cd4_05_path2.pdf',width=8,height=8)
colors <- colorRampPalette(brewer.pal(11,'Spectral')[-6])(100)
plotcol <- colors[cut(ss_sce_curves$slingPseudotime_2, breaks=100)]
plot(reducedDims(ss_sce_curves)$X_umap, col = plotcol, pch=16, asp = 1)
lines(SlingshotDataSet(ss_sce_curves), lwd=2, col='black')
dev.off()

pseudotime_df <- data.frame(slingPseudotime(ss_sce_curves))
pseudotime_df$cell_id <- rownames(pseudotime_df)

head(pseudotime_df)

dim(pseudotime_df)

summary(complete.cases(ss_pseudotime))
library(dplyr)
pseudotime_df$merged_pseudotime <- with(pseudotime_df, 
                                        coalesce(Lineage1, Lineage2)
)
head(pseudotime_df)
cat('NA_num:', sum(is.na(pseudotime_df$merged_pseudotime)), '\n')
print(names(colData(ss_sce_curves)))
meta_info <- data.frame(cell_id = colnames(ss_sce_curves),
  subset = ss_sce_curves$b_05_fc,
  time_from_onset = ss_sce_curves$time_from_onset
)

complete_df <- merge(pseudotime_df, meta_info, by = 'cell_id', all.x = TRUE)

head(complete_df)
write.csv(complete_df, 'balf_bcd4_06_pseudotime.csv', row.names = FALSE)
#################
saveRDS(ss_sce_curves,file='slingshot_01_bcd4.rds')
