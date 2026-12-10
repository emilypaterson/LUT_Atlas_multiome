#Emily Paterson-Rees
#7-10-2026
#updated 12-9-2026
#bladder processing snrna

## Script 2 of 2: lineage annotation and per-lineage processing
## INPUT : Seurat object saved at the end of script 1 (multiome_qc_bladder.R):
##         QC-filtered, merged, Harmony-integrated RNA data with doublet clusters removed
## OUTPUT: everything below is written to outdir (never to script 1's folder)

library(BPCells)
library(Matrix)
library(Seurat)
library(dplyr)
library(ggplot2)
library(scDblFinder)
library(harmony)
library(future)
library(future.apply)
library(intrinsicDimension)
library(clustree)

# Load the object produced by script 1 -----------------------------------
script1_outdir <- "snrna/"
script1_rds <- paste0(script1_outdir, "data/snatac_bladder.rds")
seu <- readRDS(script1_rds)

res<-seq(0.1,1.5,0.1)

# Parameters --------------------------------------------------------------
nworkers<-4
plan(multisession, workers=nworkers)
options(future.globals.maxSize=8000*1024^2)
set.seed(20260710)
numPCs<-maxLikGlobalDimEst(data = Embeddings(seu, reduction='harmony'), k=10)$dim.est%>%
  round()

## Separate output folder so script 1's outputs are not overwritten
outdir<-"snrna/lineage_processing/"
dir.create(outdir,recursive = TRUE, showWarnings = FALSE)

# scRNA preprocessing
preprocess <- function(x, 
                       numPCs = 30,
                       cluster.res = seq(0.1,1.5,0.1), 
                       default.res = "RNA_snn_res.0.8", 
                       batch.var = "Sample"){
  x <- x %>%
    NormalizeData() %>%
    FindVariableFeatures() %>%
    ScaleData() %>%
    RunPCA() %>%
    RunHarmony(group.by.vars = batch.var)
  
  x <- x %>%
    RunUMAP(dims = 1:numPCs,
            reduction = "harmony",
            metric = "euclidean"
    ) %>%
    FindNeighbors(reduction = "harmony",
                  dims = 1:numPCs) %>%
    FindClusters(resolution = cluster.res) %>%
    SetIdent(value = default.res)
  
  # Ensure idents are in numerical order
  for (i in cluster.res) {
    id <- paste0("RNA_snn_res.", i)
    top.level <- length(levels(x@meta.data[[id]])) - 1
    x@meta.data[[id]] <- factor(x@meta.data[[id]], levels = seq(0, top.level, 1))
  }
  
  # Remove ident column from metadata
  x$ident <- NULL
  return(x)
}


#elbow and dim
p.list <- list()
p.list$elbow <- ElbowPlot(seu, ndims=50, reduction='harmony') + 
  geom_vline(xintercept=numPCs)
#PCA and harmony
p.list$pca <- DimPlot(seu, reduction="pca", group.by="Sample")
p.list$harmony <- DimPlot(seu, reduction="harmony", group.by="Sample")
groups <- c(paste0("RNA_snn_res.", res), "Sample", "Donor", "Tissue")
umap_dir <- paste0(outdir, "umaps/")
dir.create(umap_dir, recursive=TRUE, showWarnings=FALSE)
for (grp in groups) {
  p <- DimPlot(seu, group.by=grp)
  ggsave(paste0(umap_dir, grp, ".png"), plot = p)
}

#cluster plot
p <- clustree(seu, prefix = "RNA_snn_res.")
ggsave(paste0(outdir, "clustree.png"),
       height=12,
       width=12*0.618,
       plot = p)

# doublet score plots
p.list$doublet_score <- FeaturePlot(seu, "scDblFinder.score")

#save files
for (p in names(p.list)) {
  ggsave(paste0(outdir, p, ".png"),
         plot = p.list[[p]])
}
datadir <- paste0(outdir, "data/")
dir.create(datadir, recursive = TRUE, showWarnings = FALSE)

Idents(seu)<-"RNA_snn_res.0.1"
DimPlot(seu, raster = F, label=TRUE) + NoLegend()

marker_list <- c("CDH19", "CCL2", "PROX1", "ACKR1", "SELP", "PECAM1", "CDH5", "GJA5", "HEY1", "ANGPT2", "EPCAM", "KRT5", "KRT19", "UPK1A", "KRT13", "KLK3", "GABRP", "CP", "LY6D", "LYPD3", "DUOXA2", 
                 "NKX3-1", "SEMG2", "TPH1", "TPH2", "SCG2", "FOXI1", "KRT6A", "CRNN", "KRT14", "S100A2", "ACTA2", "BCAM", "MCAM", "CD36", "RGS5", "SMTN", "TNNI1", "TNNI2", "MYF5", "MYLK", "STEAP4", "PDGFRA", "NGFR", "MYOC", 
                 "PCOLCE2", "DPT", "FBLN2", "PI16", "SFRP4", "CXCL14", "HHIP", "SLPI", "PRLR", "FAP", "HAS1", "HAS2", "GAS1", "PTPRC", "CD3E", "CD4", "CD8A", "MS4A1", "MS4A2", "MZB1", "C1QB", "SIGLEC1", "GZMK", 
                 "CD163", "CLEC9A", "CLEC10A", "FCGR3B", "MKI67", "TOP2A", "PCNA")
DotPlot(seu, features = marker_list) +   theme(axis.text.x = element_text(angle = 45, hjust = 1))

Idents(seu)<-"RNA_snn_res.0.1"
new.cluster.ids<-c("0" = "Epithelia", "1" = "Stroma", "2" = "Leukocyte","3" = "Leukocyte", "4" = "Stroma","5"= "Stroma","6"="Stroma","7"="Endothelia","8"="Epithelia","9"="Endothelia","10"="Endothelia","11"="Stroma")
names(new.cluster.ids)<-levels(seu)
seu<-RenameIdents(seu, new.cluster.ids)
seu[["Lineage"]]<-Idents(seu)
Idents(seu)<-"Lineage"
DimPlot(seu, reduction = "umap", label = T, pt.size = 0.5, raster = F)

markerdir <- paste0(outdir, "lineage/")
dir.create(markerdir, recursive=TRUE, showWarnings=FALSE)

grps <- paste0("RNA_snn_res.", res)
for (g in grps) {
  Idents(seu) <- g
  seu %>%
    FindAllMarkers(only.pos=TRUE, min.pct=0.1) %>%
    write.csv(paste0(markerdir, g, ".csv"))
}
saveRDS(seu,paste0(datadir, "bladder_lineage_annotated.rds"))

## Identify and remove clusters enriched for likely doublets
## (script 1 already did this, so the first pass here should just confirm
## that no clusters with >50% doublets remain and break)
dbltdir <- paste0(outdir, "doublets/")
dir.create(dbltdir, showWarnings=FALSE)
for (i in seq(1,5)) {
  
  # Doublet clusters are defined at res 0.8, so make that the active ident
  # (preprocess() resets idents to res 0.4 on every pass)
  Idents(seu) <- "RNA_snn_res.0.8"
  
  # Plot doublet fraction per cluster
  p <- seu@meta.data %>% 
    group_by(RNA_snn_res.0.8, scDblFinder.class) %>% 
    summarize(count=n()) %>% 
    group_by(RNA_snn_res.0.8) %>% 
    mutate(fraction=count/sum(count)) %>% 
    ggplot(aes(RNA_snn_res.0.8, fraction, fill=scDblFinder.class)) +
    geom_col() + 
    geom_hline(yintercept=0.5, linetype="dashed")
  ggsave(
    paste0(dbltdir, "dblts_fraction-",i,".png"),
    p
  )
  
  # Plot feature plot of doublet scores
  p <- FeaturePlot(seu, "scDblFinder.score")
  ggsave(
    paste0(dbltdir, "dblts_feature-",i,".png"),
    p
  )
  
  # Plot DimPlot
  p <- DimPlot(seu)
  ggsave(
    paste0(dbltdir, "umap-",i,".png"),
    p
  )
  
  # Plot nCount
  p <- VlnPlot(
    seu, 
    "nCount_RNA", 
    log=TRUE, 
    group.by="RNA_snn_res.0.8", 
    pt.size=0
  ) + 
    NoLegend()
  ggsave(
    paste0(dbltdir, "nCount_log-",i,".png"),
    p
  )
  
  # Identify clusters with >50% cells called doublets
  cl.rm <- seu@meta.data %>% 
    group_by(RNA_snn_res.0.8, scDblFinder.class) %>% 
    summarize(count=n()) %>% 
    group_by(RNA_snn_res.0.8) %>% 
    mutate(fraction=count/sum(count),
           rm = ifelse(scDblFinder.class == "doublet" & fraction > 0.5, TRUE, FALSE)) %>% 
    filter(rm==TRUE) %>% 
    pull(RNA_snn_res.0.8) %>% 
    as.character()
  
  # Break loop if no doublet clusters detected
  if (length(cl.rm) == 0) {
    break
  }
  
  # Remove doublet clusters
  seu <- subset(seu, idents=cl.rm, invert=TRUE)
  
  # Preprocess data
  seu <- preprocess(seu)
}
bld_lineage<-SplitObject(seu,"Lineage")
plan(sequential)
bld_lineage <- lapply(bld_lineage, preprocess)

## Library size filtering
ncountdir <- paste0(outdir, "ncount/")
dir.create(ncountdir, showWarnings=FALSE)

### Calculate thresholds

## Calculate multiome QC thresholds
mads_mult <- 3
nCount_floor <- 100

dt <- bind_rows(lapply(names(bld_lineage), function(i) {
  data.frame(
    lineage = i,
    nCount_RNA = unname(bld_lineage[[i]]$nCount_RNA)
  )
}))

mt.dt <- dt %>%
  group_by(lineage) %>%
  mutate(
    log.nCount_RNA = log(nCount_RNA)
  ) %>%
  summarize(
    nCount_RNA_med = median(log.nCount_RNA, na.rm = TRUE),
    nCount_RNA_mad = mad(log.nCount_RNA, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    nCount_RNA_threshold_lo = pmax(
      exp(nCount_RNA_med - mads_mult * nCount_RNA_mad),
      nCount_floor
    ),
    nCount_RNA_threshold_hi = exp(
      nCount_RNA_med + mads_mult * nCount_RNA_mad
    )
  ) %>%
  as.data.frame()

rownames(mt.dt) <- mt.dt$lineage
mt.dt$lineage <- NULL

### Save thresholds
write.csv(mt.dt, paste0(ncountdir, "nCount_cutoffs.csv"))

### Save violin plots with cutoffs (before filtering, so the cutoffs are visible)
for (g in names(bld_lineage)) {
  p <- VlnPlot(bld_lineage[[g]], "nCount_RNA", pt.size = 0) + 
    geom_hline(yintercept = mt.dt[g, "nCount_RNA_threshold_lo"], linetype="dashed") +
    geom_hline(yintercept = mt.dt[g, "nCount_RNA_threshold_hi"], linetype="dashed") +
    scale_y_log10() +
    NoLegend()
  ggsave(paste0(ncountdir, g, "_nCount.png"), plot = p)
}

### Apply thresholds
for (i in names(bld_lineage)) {
  lo <- mt.dt[i, "nCount_RNA_threshold_lo"]
  hi <- mt.dt[i, "nCount_RNA_threshold_hi"]
  keep_cells <- colnames(bld_lineage[[i]])[
    bld_lineage[[i]]$nCount_RNA >= lo & bld_lineage[[i]]$nCount_RNA <= hi
  ]
  bld_lineage[[i]] <- subset(bld_lineage[[i]], cells = keep_cells)
}

bld_lineage <- future_lapply(bld_lineage, preprocess, future.seed=TRUE)

## Save UMAPs and objects
objdir <- paste0(outdir, "lineage_objects/")
dir.create(objdir, showWarnings = FALSE)
for (lin in names(bld_lineage)) {
  p <- DimPlot(bld_lineage[[lin]])
  ggsave(paste0(umap_dir, lin, "_postfilter.png"), plot = p)
  saveRDS(bld_lineage[[lin]], paste0(objdir, lin, ".rds"))
}

## Save session info
capture.output(sessionInfo(), file = paste0(outdir, "session_info.txt"))
