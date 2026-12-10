#Bladder lineage processing
#Adapted 12-9-2026

## Script 3 of 3: lineage-specific QC and cleanup
## INPUT : per-lineage Seurat objects saved at the end of script 2 (bladder_lineage_processing.R):
##         snrna/lineage_processing/lineage_objects/{Epithelia,Endothelia,Leukocyte,Stroma}.rds
##         (nCount-filtered, re-clustered and Harmony-integrated within each lineage)
## OUTPUT: everything below is written to script3_outdir (never to script 2's folder)

#libraries
library(Seurat)
library(devtools)
library(dplyr)
library(ggplot2)
library(harmony)
library(intrinsicDimension)
library(clustree)
library(future)
library(future.apply)
library(presto)

# Script 2 outputs / script 3 outputs ------------------------------------
script2_outdir <- "snrna/lineage_processing/"
script2_objdir <- paste0(script2_outdir, "lineage_objects/")
script3_outdir <- "snrna/lineage_cleanup/"
dir.create(script3_outdir,recursive = T, showWarnings = FALSE)

nworkers<-4
plan(multisession, workers=nworkers)
options(future.globals.maxSize=10000*1024^2)
set.seed(42)

res<-seq(0.1,1.5,0.1)
plot.w <- 10
plot.h <- plot.w/1.62

preprocess <- function(x, 
                       cluster.res = seq(0.1,1.5,0.1), 
                       default.res = "RNA_snn_res.0.8", 
                       batch.var = "Sample"){
  x <- x %>%
    NormalizeData() %>%
    FindVariableFeatures() %>%
    ScaleData() %>%
    RunPCA() %>%
    RunHarmony(group.by.vars = batch.var)
  
  numPCs <- 30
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
  
  x$ident <- NULL
  return(x)
}

#Epithelia
epi<-readRDS(paste0(script2_objdir, "Epithelia.rds"))

outdir <- paste0(script3_outdir, "Epithelia/")
dir.create(outdir,recursive = T, showWarnings = FALSE)
plan(sequential)
epi<-preprocess(epi)

dbltsdir <- paste0(outdir, "doublets/")
dir.create(dbltsdir, showWarnings=FALSE)

## Remove doublet clusters and preprocess until either
## no clusters with >50% doublets remain, or 5 passes
for (i in seq(1,5)) {
  
  # Plot doublet fraction per cluster
  p <- epi@meta.data %>% 
    group_by(RNA_snn_res.0.8, scDblFinder.class) %>% 
    summarize(count=n()) %>% 
    group_by(RNA_snn_res.0.8) %>% 
    mutate(fraction=count/sum(count)) %>% 
    ggplot(aes(RNA_snn_res.0.8, fraction, fill=scDblFinder.class)) +
    geom_col() + 
    geom_hline(yintercept=0.5, linetype="dashed")
  ggsave(
    paste0(dbltsdir, "dblts_fraction-",i,".png"),
    p,
    width=plot.w,
    height=plot.h
  )
  
  # Plot feature plot of doublet scores
  p <- FeaturePlot(epi, "scDblFinder.score")
  ggsave(
    paste0(dbltsdir, "dblts_feature-",i,".png"),
    p,
    width=plot.w,
    height=plot.h
  )
  
  # Plot DimPlot
  p <- DimPlot(epi)
  ggsave(
    paste0(dbltsdir, "umap-",i,".png"),
    p,
    width=plot.w,
    height=plot.h
  )
  
  # Plot nCount
  p <- VlnPlot(
    epi, 
    "nCount_RNA", 
    log=TRUE, 
    group.by="RNA_snn_res.0.8", 
    pt.size=0
  ) + 
    NoLegend()
  ggsave(
    paste0(dbltsdir, "nCount_log-",i,".png"),
    p,
    width=plot.w,
    height=plot.h
  )
  
  # Identify clusters with >50% cells called doublets
  cl.rm <- epi@meta.data %>% 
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
  epi <- subset(epi, idents=cl.rm, invert=TRUE)
  
  # Preprocess data
  epi <- preprocess(epi)
  
}

#elbow and dim
numPCs<-maxLikGlobalDimEst(data = Embeddings(epi, reduction='harmony'), k=10)$dim.est%>%
  round()
p.list <- list()
p.list$elbow <- ElbowPlot(epi, ndims=50, reduction='harmony') + 
  geom_vline(xintercept=numPCs)
#PCA and harmony
p.list$pca <- DimPlot(epi, reduction="pca", group.by="Sample")
p.list$harmony <- DimPlot(epi, reduction="harmony", group.by="Sample")

#clustree plot
p <- clustree(epi, prefix = "RNA_snn_res.")
ggsave(paste0(outdir, "clustree.png"),
       height=12,
       width=12*0.618,
       plot = p)
#doublet score plots
p.list$doublet_score <- FeaturePlot(epi, "scDblFinder.score")

#save files
for (p in names(p.list)) {
  ggsave(paste0(outdir, p, ".png"),
         plot = p.list[[p]])
}
datadir <- paste0(outdir, "data/")
dir.create(datadir, recursive = TRUE, showWarnings = FALSE)
saveRDS(epi,paste0(datadir, "bldepi.rds"))

markerdir <- paste0(outdir, "epimarkers/")
dir.create(markerdir, recursive=TRUE, showWarnings = FALSE)

grps <- paste0("RNA_snn_res.", res)
for (g in grps) {
  Idents(epi) <- g
  epi %>%
    FindAllMarkers(only.pos=TRUE, min.pct=0.1) %>%
    write.csv(paste0(markerdir, g, ".csv"))
}

#through the annotation process, some clusters may be removed for contamination, doublets, or junk clusters.

#Endothelia
endo<-readRDS(paste0(script2_objdir, "Endothelia.rds"))

outdir <- paste0(script3_outdir, "Endothelia/")
dir.create(outdir,recursive = T, showWarnings = FALSE)

endo<-preprocess(endo)

dbltsdir <- paste0(outdir, "doublets/")
dir.create(dbltsdir, showWarnings=FALSE)

## Remove doublet clusters and preprocess until either
## no clusters with >50% doublets remain, or 5 passes
for (i in seq(1,5)) {
  
  # Plot doublet fraction per cluster
  p <- endo@meta.data %>% 
    group_by(RNA_snn_res.0.8, scDblFinder.class) %>% 
    summarize(count=n()) %>% 
    group_by(RNA_snn_res.0.8) %>% 
    mutate(fraction=count/sum(count)) %>% 
    ggplot(aes(RNA_snn_res.0.8, fraction, fill=scDblFinder.class)) +
    geom_col() + 
    geom_hline(yintercept=0.5, linetype="dashed")
  ggsave(
    paste0(dbltsdir, "dblts_fraction-",i,".png"),
    p,
    width=plot.w,
    height=plot.h
  )
  
  # Plot feature plot of doublet scores
  p <- FeaturePlot(endo, "scDblFinder.score")
  ggsave(
    paste0(dbltsdir, "dblts_feature-",i,".png"),
    p,
    width=plot.w,
    height=plot.h
  )
  
  # Plot DimPlot
  p <- DimPlot(endo)
  ggsave(
    paste0(dbltsdir, "umap-",i,".png"),
    p,
    width=plot.w,
    height=plot.h
  )
  
  # Plot nCount
  p <- VlnPlot(
    endo, 
    "nCount_RNA", 
    log=TRUE, 
    group.by="RNA_snn_res.0.8", 
    pt.size=0
  ) + 
    NoLegend()
  ggsave(
    paste0(dbltsdir, "nCount_log-",i,".png"),
    p,
    width=plot.w,
    height=plot.h
  )
  
  # Identify clusters with >50% cells called doublets
  cl.rm <- endo@meta.data %>% 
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
  endo <- subset(endo, idents=cl.rm, invert=TRUE)
  
  # Preprocess data
  endo <- preprocess(endo)
  
}

#elbow and dim
numPCs<-maxLikGlobalDimEst(data = Embeddings(endo, reduction='harmony'), k=10)$dim.est%>%
  round()
p.list <- list()
p.list$elbow <- ElbowPlot(endo, ndims=50, reduction='harmony') + 
  geom_vline(xintercept=numPCs)
#PCA and harmony
p.list$pca <- DimPlot(endo, reduction="pca", group.by="Sample")
p.list$harmony <- DimPlot(endo, reduction="harmony", group.by="Sample")

#cluster plot
p <- clustree(endo, prefix = "RNA_snn_res.")
ggsave(paste0(outdir, "clustree.png"),
       height=12,
       width=12*0.618,
       plot = p)
#doublet score plots
p.list$doublet_score <- FeaturePlot(endo, "scDblFinder.score")

#save files
for (p in names(p.list)) {
  ggsave(paste0(outdir, p, ".png"),
         plot = p.list[[p]])
}
datadir <- paste0(outdir, "data/")
dir.create(datadir, recursive = TRUE, showWarnings = FALSE)
saveRDS(endo,paste0(datadir, "bldendo.rds"))

markerdir <- paste0(outdir, "endomarkers/")
dir.create(markerdir, recursive=TRUE, showWarnings = FALSE)

grps <- paste0("RNA_snn_res.", res)
for (g in grps) {
  Idents(endo) <- g
  endo %>%
    FindAllMarkers(only.pos=TRUE, min.pct=0.1) %>%
    write.csv(paste0(markerdir, g, ".csv"))
}
#through the annotation process, some clusters may be removed for contamination, doublets, or junk clusters.

#Leukocyte
leu<-readRDS(paste0(script2_objdir, "Leukocyte.rds"))

outdir <- paste0(script3_outdir, "Leukocyte/")
dir.create(outdir,recursive = T, showWarnings = FALSE)

leu<-preprocess(leu)

dbltsdir <- paste0(outdir, "doublets/")
dir.create(dbltsdir, showWarnings=FALSE)

## Remove doublet clusters and preprocess until either
## no clusters with >50% doublets remain, or 5 passes
for (i in seq(1,5)) {
  
  # Plot doublet fraction per cluster
  p <- leu@meta.data %>% 
    group_by(RNA_snn_res.0.8, scDblFinder.class) %>% 
    summarize(count=n()) %>% 
    group_by(RNA_snn_res.0.8) %>% 
    mutate(fraction=count/sum(count)) %>% 
    ggplot(aes(RNA_snn_res.0.8, fraction, fill=scDblFinder.class)) +
    geom_col() + 
    geom_hline(yintercept=0.5, linetype="dashed")
  ggsave(
    paste0(dbltsdir, "dblts_fraction-",i,".png"),
    p,
    width=plot.w,
    height=plot.h
  )
  
  # Plot feature plot of doublet scores
  p <- FeaturePlot(leu, "scDblFinder.score")
  ggsave(
    paste0(dbltsdir, "dblts_feature-",i,".png"),
    p,
    width=plot.w,
    height=plot.h
  )
  
  # Plot DimPlot
  p <- DimPlot(leu)
  ggsave(
    paste0(dbltsdir, "umap-",i,".png"),
    p,
    width=plot.w,
    height=plot.h
  )
  
  # Plot nCount
  p <- VlnPlot(
    leu, 
    "nCount_RNA", 
    log=TRUE, 
    group.by="RNA_snn_res.0.8", 
    pt.size=0
  ) + 
    NoLegend()
  ggsave(
    paste0(dbltsdir, "nCount_log-",i,".png"),
    p,
    width=plot.w,
    height=plot.h
  )
  
  # Identify clusters with >50% cells called doublets
  cl.rm <- leu@meta.data %>% 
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
  leu <- subset(leu, idents=cl.rm, invert=TRUE)
  
  # Preprocess data
  leu <- preprocess(leu)
  
}

#elbow and dim
numPCs<-maxLikGlobalDimEst(data = Embeddings(leu, reduction='harmony'), k=10)$dim.est%>%
  round()
p.list <- list()
p.list$elbow <- ElbowPlot(leu, ndims=50, reduction='harmony') + 
  geom_vline(xintercept=numPCs)
#PCA and harmony
p.list$pca <- DimPlot(leu, reduction="pca", group.by="Sample")
p.list$harmony <- DimPlot(leu, reduction="harmony", group.by="Sample")

#cluster plot
p <- clustree(leu, prefix = "RNA_snn_res.")
ggsave(paste0(outdir, "clustree.png"),
       height=12,
       width=12*0.618,
       plot = p)
#doublet score plots
p.list$doublet_score <- FeaturePlot(leu, "scDblFinder.score")

#save files
for (p in names(p.list)) {
  ggsave(paste0(outdir, p, ".png"),
         plot = p.list[[p]])
}
datadir <- paste0(outdir, "data/")
dir.create(datadir, recursive = TRUE, showWarnings = FALSE)
saveRDS(leu,paste0(datadir, "bldleu.rds"))

markerdir <- paste0(outdir, "leumarkers/")
dir.create(markerdir, recursive=TRUE, showWarnings = FALSE)

grps <- paste0("RNA_snn_res.", res)
for (g in grps) {
  Idents(leu) <- g
  leu %>%
    FindAllMarkers(only.pos=TRUE, min.pct=0.1) %>%
    write.csv(paste0(markerdir, g, ".csv"))
}

#through the annotation process, some clusters may be removed for contamination, doublets, or junk clusters.


#stroma
stroma<-readRDS(paste0(script2_objdir, "Stroma.rds"))

outdir <- paste0(script3_outdir, "Stroma/")
dir.create(outdir,recursive = T, showWarnings = FALSE)

stroma<-preprocess(stroma)

dbltsdir <- paste0(outdir, "doublets/")
dir.create(dbltsdir, showWarnings=FALSE)

## Remove doublet clusters and preprocess until either
## no clusters with >50% doublets remain, or 5 passes
for (i in seq(1,5)) {
  
  # Plot doublet fraction per cluster
  p <- stroma@meta.data %>% 
    group_by(RNA_snn_res.0.8, scDblFinder.class) %>% 
    summarize(count=n()) %>% 
    group_by(RNA_snn_res.0.8) %>% 
    mutate(fraction=count/sum(count)) %>% 
    ggplot(aes(RNA_snn_res.0.8, fraction, fill=scDblFinder.class)) +
    geom_col() + 
    geom_hline(yintercept=0.5, linetype="dashed")
  ggsave(
    paste0(dbltsdir, "dblts_fraction-",i,".png"),
    p,
    width=plot.w,
    height=plot.h
  )
  
  # Plot feature plot of doublet scores
  p <- FeaturePlot(stroma, "scDblFinder.score")
  ggsave(
    paste0(dbltsdir, "dblts_feature-",i,".png"),
    p,
    width=plot.w,
    height=plot.h
  )
  
  # Plot DimPlot
  p <- DimPlot(stroma)
  ggsave(
    paste0(dbltsdir, "umap-",i,".png"),
    p,
    width=plot.w,
    height=plot.h
  )
  
  # Plot nCount
  p <- VlnPlot(
    stroma, 
    "nCount_RNA", 
    log=TRUE, 
    group.by="RNA_snn_res.0.8", 
    pt.size=0
  ) + 
    NoLegend()
  ggsave(
    paste0(dbltsdir, "nCount_log-",i,".png"),
    p,
    width=plot.w,
    height=plot.h
  )
  
  # Identify clusters with >50% cells called doublets
  cl.rm <- stroma@meta.data %>% 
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
  stroma <- subset(stroma, idents=cl.rm, invert=TRUE)
  
  # Preprocess data
  stroma <- preprocess(stroma)
  
}

#elbow and dim
numPCs<-maxLikGlobalDimEst(data = Embeddings(stroma, reduction='harmony'), k=10)$dim.est%>%
  round()
p.list <- list()
p.list$elbow <- ElbowPlot(stroma, ndims=50, reduction='harmony') + 
  geom_vline(xintercept=numPCs)
#PCA and harmony
p.list$pca <- DimPlot(stroma, reduction="pca", group.by="Sample")
p.list$harmony <- DimPlot(stroma, reduction="harmony", group.by="Sample")

#cluster plot
p <- clustree(stroma, prefix = "RNA_snn_res.")
ggsave(paste0(outdir, "clustree.png"),
       height=12,
       width=12*0.618,
       plot = p)
#doublet score plots
p.list$doublet_score <- FeaturePlot(stroma, "scDblFinder.score")

#save files
for (p in names(p.list)) {
  ggsave(paste0(outdir, p, ".png"),
         plot = p.list[[p]])
}
datadir <- paste0(outdir, "data/")
dir.create(datadir, recursive = TRUE, showWarnings = FALSE)
saveRDS(stroma,paste0(datadir, "bldstroma.rds"))

markerdir <- paste0(outdir, "stromamarkers/")
dir.create(markerdir, recursive=TRUE, showWarnings = FALSE)

grps <- paste0("RNA_snn_res.", res)
for (g in grps) {
  Idents(stroma) <- g
  stroma %>%
    FindAllMarkers(only.pos=TRUE, min.pct=0.1) %>%
    write.csv(paste0(markerdir, g, ".csv"))
}



#Example of cluster removal step
Idents(seu)<-"RNA_snn.res.1.5"
seu<-subset(seu, idents = c("11","15","17"), invert=T)
#should mark why these are removed in the future


bladder_lineage_clean<-merge(bldepi,c(bldstroma,bldendo,bldleu))
bladder_lineage_clean<-preprocess(bladder_lineage_clean)
saveRDS(bladder_lineage_clean,paste0(script2_outdir,"bladder_lineage_clean.rds"))