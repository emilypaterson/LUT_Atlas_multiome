#updated bladder h5 initial processing
#updated 12-9-2026

library(BPCells)
library(Matrix)
library(Seurat)
library(dplyr)
library(ggplot2)
library(scDblFinder)
library(harmony)
library(future)
library(future.apply)

# Set parameters
outdir <- "snrna/"
dir.create(outdir, showWarnings=FALSE)

nworkers <- 8
plan(multisession, workers=nworkers)
options(future.globals.maxSize = 8000 * 1024^2)
set.seed(20260824)

plot.w <- 10
plot.h <- plot.w/1.62

# Prepare preprocess function for RNA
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
  for (i in cluster.res) 
    id <- paste0("RNA_snn_res.", i)
    top.level <- length(levels(x@meta.data[[id]])) - 1
    x@meta.data[[id]] <- factor(x@meta.data[[id]], levels = seq(0, top.level, 1))
  x$ident <- NULL
  return(x)}

# Load data ---------------------------------------------------------------

## Read sample sheet
sample_sheet <- read.csv("/project/urology/Strand_lab/shared/Emily_Paterson/multiome/bladder_ureter/bladder/sample_complete_bladder.csv")

## Remove samples marked for drop
sample_sheet <- sample_sheet[sample_sheet$keep,]

## Read barcode whitelist from eDM and remove unused samples
eDM_whitelist <- readRDS("/project/urology/Strand_lab/shared/john_lafin/multiome_LUT/outs/EmptyDropsMultiome/barcode_whitelist_2025-09-24.rds")
eDM_whitelist <- eDM_whitelist[sample_sheet$Sample]

## Load RNA data and filter using eDM whitelist
h5_files <- sample_sheet$h5_file
names(h5_files) <- sample_sheet$Sample

sc <- future_mapply(
  FUN = function(x, whtlist) {
    
    # Load gene expression matrix
    mat <- Read10X_h5(x)[["Gene Expression"]]
    
    # Identify barcodes present in the whitelist
    keep_barcodes <- intersect(colnames(mat), whtlist)
    
    # Subset matrix to retain only whitelisted barcodes
    mat <- mat[, keep_barcodes, drop = FALSE]
    
    return(mat)
  },
  h5_files,
  eDM_whitelist,
  SIMPLIFY = FALSE,
  future.seed = TRUE
)

## Load ATAC data
### We already have fragment files
frags_raw <- list()
for (x in sample_sheet$Sample) { 
  frags_raw[[x]] <- open_fragments_dir(paste0("/project/urology/Strand_lab/shared/john_lafin/multiome_LUT/outs/BPCells/raw_fragments/", x)) 
}

### Load reference and blacklist information
genes <- read_gencode_transcripts(
  "/project/urology/Strand_lab/shared/john_lafin/multiome_LUT/references", 
  release="42", 
  transcript_choice="MANE_Select",
  annotation_set = "basic", 
  features="transcript"
)
blacklist <- read_encode_blacklist("/project/urology/Strand_lab/shared/john_lafin/multiome_LUT/references", genome="hg38")
chrom_sizes <- read_ucsc_chrom_sizes("/project/urology/Strand_lab/shared/john_lafin/multiome_LUT/references", genome="hg38")

# Quality control ---------------------------------------------------------
qcdir <- paste0(outdir, "qc/")
dir.create(qcdir, showWarnings=FALSE)

## Prepare RNA QC

### Doublet detection
### Run sequentially (the parallel workers from above are not used from here on),
### so a plain lapply is used rather than future_lapply
plan(sequential)
sc <- lapply(sc, function(x) {
  x %>%
    CreateSeuratObject(min.features=1) %>% # Remove barcodes with 0 counts
    as.SingleCellExperiment() %>%
    scDblFinder(clusters=TRUE) %>%
    as.Seurat(data=NULL)
})

### Save doublet metrics
dblt_class <- lapply(sc, `[[`, "scDblFinder.class")
num.doublets <- sapply(dblt_class, function(x){length(x[x == "doublet"])})
num.cells <- sapply(dblt_class, function(x){nrow(x)})
pct.doublets <- sapply(dblt_class, function(x){length(x[x == "doublet"])/nrow(x)})
dblts <- tibble("Sample" = names(num.doublets),
                "Doublets" = num.doublets,
                "Total droplets" = num.cells,
                "Doublets (%)" = pct.doublets*100)
write.csv(dblts, paste0(qcdir, "rna_doublets.csv"))

### Add metadata
sc <- lapply(sc, PercentageFeatureSet, pattern="^(MT|mt)-", col.name="percent.mito")
meta_add <- c("Sample", "Tissue", "Donor")

for (i in names(sc)) {
  for (j in meta_add) {
    sc[[i]] <- AddMetaData(object = sc[[i]],
                           metadata = filter(sample_sheet, Sample == i)[[j]],
                           col.name = j)
  }
}

### Calculate metrics and thresholds
qc.dt <- tibble()
for (i in sc) {
  temp <- tibble("cellName" = colnames(i),
                 "Sample" = i$Sample,
                 "Tissue" = i$Tissue,
                 "nCount_RNA" = i$nCount_RNA,
                 "nFeature_RNA" = i$nFeature_RNA,
                 "percent.mito" = i$percent.mito,
                 "doublet.score" = i$scDblFinder.score,
                 "doublet.class" = i$scDblFinder.class)
  qc.dt <- bind_rows(qc.dt, temp)
}
### Sample and Tissue stay as character until after the RNA/ATAC join
qc.dt$Sample <- as.character(qc.dt$Sample)
qc.dt$Tissue <- as.character(qc.dt$Tissue)

## Prepare ATAC QC

### Filter to eDM barcodes
for (x in names(frags_raw)) {
  frags_raw[[x]] <- select_cells(frags_raw[[x]], cell_selection=as.character(eDM_whitelist[[x]]))
}

### Calculate QC metrics
atac_qc <- lapply(frags_raw, qc_scATAC, genes=genes, blacklist=blacklist)

### Create concatenated QC table with Sample and Tissue info
for (x in names(atac_qc)) {
  atac_qc[[x]]$Sample <- x
}
### Tissue comes from the sample sheet, so it always matches the RNA side
qc.dt_atac <- bind_rows(atac_qc) %>%
  mutate(
    Sample = as.character(Sample),
    Tissue = as.character(sample_sheet$Tissue[match(Sample, sample_sheet$Sample)])
  )

## Combine QC metrics
qc.dt <- left_join(qc.dt_atac, qc.dt, by=join_by(cellName, Sample, Tissue))

### Convert Sample and Tissue to factors, keeping every sample as a level
qc.dt$Sample <- factor(qc.dt$Sample, levels=sample_sheet$Sample)
qc.dt$Tissue <- factor(qc.dt$Tissue)
qc.dt_atac$Sample <- factor(qc.dt_atac$Sample, levels=sample_sheet$Sample)
qc.dt_atac$Tissue <- factor(qc.dt_atac$Tissue)

### Calculate QC thresholds
mads_mult <- 3 # How many MADs from the median to set bounds
nCount_floor <- 100 # Minimum allowable floor for nCount_RNA
percent_mito_hi <- 20 # Maximum allowable percent mito
nFrag_lo <- 1000
TSSe_lo <- 4

mads <- qc.dt %>% 
  group_by(Sample, Tissue) %>%
  mutate(across(.cols = c(nCount_RNA, nFeature_RNA),
                .fns = log)) %>%
  summarize(across(.cols = c(nCount_RNA, nFeature_RNA), 
                   .fns = list(med = ~median(.x, na.rm=TRUE), mad = ~mad(.x, na.rm=TRUE)))) %>%
  mutate(nCount_RNA_threshold_lo = exp(nCount_RNA_med - mads_mult * nCount_RNA_mad),
         nCount_RNA_threshold_lo = ifelse(nCount_RNA_threshold_lo < nCount_floor, nCount_floor, nCount_RNA_threshold_lo),
         nCount_RNA_threshold_hi = exp(nCount_RNA_med + mads_mult * nCount_RNA_mad),
         nFeature_RNA_threshold_lo = exp(nFeature_RNA_med - mads_mult * nFeature_RNA_mad),
         nFeature_RNA_threshold_hi = exp(nFeature_RNA_med + mads_mult * nFeature_RNA_mad),
         percent.mito_threshold_hi = percent_mito_hi,
         nFrags_threshold_lo = nFrag_lo,
         TSSe_threshold_lo = TSSe_lo)
write.csv(mads, paste0(qcdir, "qc_cutoffs.csv"))

### Create directory for pre-filter plots
plotdir <- paste0(qcdir, "pre-filter/")
dir.create(plotdir, showWarnings=FALSE)
n_row <- 6 # How many rows of plots

### Doublets plot
p <- ggplot(qc.dt, aes(x = nCount_RNA, y = doublet.score, color = doublet.class)) + 
  geom_point() + 
  facet_wrap(~Sample, nrow=n_row)
ggsave(
  paste0(plotdir,"rna_doublets.png"), 
  plot=p,
  width=plot.w,
  height=plot.h
)

### nCount_RNA
p <- ggplot(qc.dt, aes(x = Sample, y = nCount_RNA)) + 
  geom_violin(aes(fill = Tissue)) +
  geom_tile(data = mads, aes(x = Sample, 
                             y = nCount_RNA_threshold_lo, 
                             height = 0.02,
                             width = 0.5)) +
  geom_tile(data = mads, aes(x = Sample, 
                             y = nCount_RNA_threshold_hi, 
                             height = 0.02,
                             width = 0.5)) +
  scale_y_log10() + 
  labs(x = "") + 
  facet_wrap(~Tissue, scales="free_x") +
  theme(axis.text.x = element_text(angle=45, hjust=1),
        legend.position="none")
ggsave(
  paste0(plotdir,"rna_nCount.png"),
  plot=p,
  width=plot.w,
  height=plot.h
)

### nFeature_RNA
p <- ggplot(qc.dt, aes(x = Sample, y = nFeature_RNA)) + 
  geom_violin(aes(fill = Tissue)) + 
  geom_tile(data = mads, aes(x = Sample, 
                             y = nFeature_RNA_threshold_hi, 
                             height = 0.02,
                             width = 0.5)) +
  geom_tile(data = mads, aes(x = Sample, 
                             y = nFeature_RNA_threshold_lo, 
                             height = 0.02,
                             width = 0.5)) +
  scale_y_log10() + 
  labs(x = "") +
  facet_wrap(~Tissue, scales="free_x") +
  theme(axis.text.x = element_text(angle=45, hjust=1),
        legend.position="none")
ggsave(
  paste0(plotdir,"rna_nFeature.png"), 
  plot=p,
  width=plot.w, 
  height=plot.h
)

### Percent mito
p <- ggplot(qc.dt, aes(x = Sample, y = percent.mito)) + 
  geom_violin(aes(fill = Tissue)) + 
  geom_hline(yintercept=percent_mito_hi, linetype="dashed") +
  labs(x = "") +
  facet_wrap(~Tissue, scales="free_x") +
  theme(axis.text.x = element_text(angle=45, hjust=1),
        legend.position="none")
ggsave(
  paste0(plotdir,"rna_percent_mito.png"), 
  plot=p,
  width=plot.w, 
  height=plot.h
)

### Trend plots
p <- ggplot(qc.dt, aes(x = nCount_RNA, y = nFeature_RNA)) + 
  facet_wrap(~Sample, nrow=n_row) +
  geom_point(aes(color=percent.mito)) + 
  stat_smooth() + 
  scale_x_log10() + 
  scale_y_log10() + 
  labs(x = "nCount_RNA",
       y = "nFeature_RNA",
       color = "% Mito")
ggsave(
  paste0(plotdir,"rna_trend.png"),plot=p,
  width=plot.w, 
  height=plot.h
)

### nFrags
p <- ggplot(qc.dt_atac, aes(Sample, nFrags, fill=Tissue)) + 
  geom_violin() + 
  geom_hline(yintercept=nFrag_lo, linetype="dashed") + 
  scale_y_log10() + 
  facet_wrap(~Tissue, scales="free_x") + 
  theme(axis.text.x = element_text(angle=45, hjust=1),
        legend.position="none")
ggsave(
  paste0(plotdir, "atac_nFrags.png"), 
  plot=p,
  width=plot.w, 
  height=plot.h
)

### TSSe score
p <- ggplot(qc.dt_atac, aes(Sample, TSSEnrichment, fill=Tissue)) + 
  geom_violin() + 
  geom_hline(yintercept=TSSe_lo, linetype="dashed") + 
  facet_wrap(~Tissue, scales="free_x") +
  theme(axis.text.x = element_text(angle=45, hjust=1),
        legend.position="none")
ggsave(
  paste0(plotdir, "atac_TSSe.png"), 
  plot=p,
  width=plot.w, 
  height=plot.h
)

### TSS scatter
dir.create(paste0(plotdir, "TSSe_scatter_plots/"), showWarnings=FALSE)
for (x in names(atac_qc)) {
  p <- plot_tss_scatter(atac_qc[[x]], min_frags=nFrag_lo, min_tss=TSSe_lo)
  ggsave(
    paste0(plotdir, "TSSe_scatter_plots/", x, ".png"), 
    plot = p,
    width=plot.w, 
    height=plot.h
  )
}

## Select barcodes to keep
qc.dt <- qc.dt %>% 
  left_join(
    select(
      mads, 
      contains(c("Sample", "threshold"))
    ), 
    by="Sample") %>% 
  mutate(keep=ifelse(
    nCount_RNA > nCount_RNA_threshold_lo &
      nCount_RNA < nCount_RNA_threshold_hi &
      nFeature_RNA > nFeature_RNA_threshold_lo &
      nFeature_RNA < nFeature_RNA_threshold_hi &
      percent.mito < percent.mito_threshold_hi &
      nFrags > nFrags_threshold_lo &
      TSSEnrichment > TSSe_threshold_lo,
    TRUE,
    FALSE
  ),
  keep=replace(keep, is.na(keep), FALSE)
  )

### Barcodes passing QC, per sample. Sample is a factor with every sample as a
### level, so split() returns an entry for each sample (empty if none passed)
cells_keep <- qc.dt %>% 
  filter(keep) %>% 
  { split(.$cellName, .$Sample) }

### Samples with no passing barcodes are dropped from all downstream objects
empty_samples <- names(cells_keep)[lengths(cells_keep) == 0]
if (length(empty_samples) > 0) {
  warning("No barcodes passed QC; dropping sample(s): ",
          paste(empty_samples, collapse=", "))
  cells_keep <- cells_keep[lengths(cells_keep) > 0]
  sc <- sc[names(cells_keep)]
  frags_raw <- frags_raw[names(cells_keep)]
}

### Create filtering summary
qc_summary <- qc.dt %>% 
  group_by(Sample) %>% 
  summarize(count=n(),
            keep=sum(keep),
            fct_keep=keep/count)

### Save QC info
qc.dt <- mutate(qc.dt, barcode=paste(Sample, cellName, sep="_")) # Add names to match objects
qc.dt <- as.data.frame(qc.dt)
rownames(qc.dt) <- qc.dt$barcode
write.csv(qc.dt, paste0(qcdir, "qc_table.csv"))
write.csv(qc_summary, paste0(qcdir, "qc_filter_summary.csv"))

## Apply filters
for (x in names(cells_keep)) {
  sc[[x]] <- subset(sc[[x]], cells=cells_keep[[x]])
  frags_raw[[x]] <- select_cells(frags_raw[[x]], cells_keep[[x]])
  frags_raw[[x]] <- prefix_cell_names(frags_raw[[x]], paste0(x, "_")) # Add prefixes to match RNA after merge
}

# Merge, preprocess, save ----------------------------------------------------------

procdir <- paste0(outdir, "preprocess/")
dir.create(procdir, showWarnings=FALSE)

## Merge RNA data into one object
seu <- merge(sc[[1]], sc[-1], add.cell.ids=names(sc))

## Merge ATAC data
obj_to_combine <- paste0("frags_raw[[", seq(1, length(frags_raw)), "]],") %>%
  paste(collapse=" ") %>%
  paste0("c(", .) %>%
  sub(",$", ")", .)
frags_c <- eval(parse(text=obj_to_combine))

## Preprocess RNA data
seu <- preprocess(seu)

## Save data
datadir <- paste0(outdir, "data/")
dir.create(datadir, showWarnings=FALSE)
write_fragments_dir(frags_c, paste0(datadir, "merged_fragments"))
saveRDS(seu, paste0(datadir, "snatac_bladder.rds"))

# Doublet filtering -------------------------------------------------------

dbltsdir <- paste0(procdir, "dblts/")
dir.create(dbltsdir, showWarnings=FALSE)

## Remove doublet clusters and preprocess until either
## no clusters with >50% doublets remain, or 5 passes
for (i in seq(1,5)) {
  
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
    paste0(dbltsdir, "dblts_fraction-",i,".png"),
    p,
    width=plot.w,
    height=plot.h
  )
  
  # Plot feature plot of doublet scores
  p <- FeaturePlot(seu, "scDblFinder.score")
  ggsave(
    paste0(dbltsdir, "dblts_feature-",i,".png"),
    p,
    width=plot.w,
    height=plot.h
  )
  
  # Plot DimPlot
  p <- DimPlot(seu)
  ggsave(
    paste0(dbltsdir, "umap-",i,".png"),
    p,
    width=plot.w,
    height=plot.h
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
    paste0(dbltsdir, "nCount_log-",i,".png"),
    p,
    width=plot.w,
    height=plot.h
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
## Save filtered RNA data
saveRDS(seu, paste0(datadir, "snatac_bladder.rds"))

# Process ATAC data -------------------------------------------------------

## Filter ATAC data
bc.keep <- colnames(seu)
frags_c <- select_cells(frags_c, bc.keep)

## Filter out fragments in the blacklist
frags_filter_blacklist <- select_regions(frags_c, ranges=blacklist, invert_selection=TRUE)

## Call peaks
peaks <- call_peaks_tile(frags_filter_blacklist, chromosome_sizes=chrom_sizes, effective_genome_size=2.8e9)

## Calculate peak matrix
top_peaks <- head(peaks, 50000)
top_peaks <- top_peaks[order_ranges(top_peaks, chrNames(frags_c)),] # Order peaks
peak_mat <- peak_matrix(frags_c, top_peaks, mode="insertions")

## TF-IDF normalization
mat_lsi <- peak_mat %>%
  multiply_cols(1 / Matrix::colSums(peak_mat)) %>%
  multiply_rows(1 / Matrix::rowMeans(peak_mat))
mat_lsi <- log1p(10000 * mat_lsi)

## Save matrix to process the queue
mat_lsi <- write_matrix_dir(mat_lsi, paste0(datadir, "combined_matrix"))

## Compute z-scores
cell_peak_stats <- matrix_stats(mat_lsi, col_stats="variance")$col_stats
cell_means <- cell_peak_stats["mean",]
cell_vars <- cell_peak_stats["variance",]
mat_lsi_norm <- mat_lsi %>%
  add_cols(-cell_means) %>%
  multiply_cols(1 / cell_vars)

## PCA
svd_atac <- BPCells::svds(mat_lsi_norm, k=30)
pca_atac <- multiply_cols(svd_atac$v, svd_atac$d)

## Save PCA
saveRDS(pca_atac, paste0(datadir, "pca_atac.rds"))

## ATAC UMAP and clustering
umap20 <- uwot::umap(pca_atac[,1:20])
clusts20 <- knn_hnsw(pca_atac[,1:20], k=20) %>%
  knn_to_snn_graph() %>% 
  cluster_graph_leiden()

## Save plot
p <- plot_embedding(clusts20, umap20)
ggsave(
  paste0(procdir, "atac_umap.png"),
  p,
  width=plot.w,
  height=plot.h
)

