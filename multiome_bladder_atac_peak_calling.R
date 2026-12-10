#Peak calling for Bladder multiome data integration
#Emily Paterson-Rees
#05-28-2026
#this is done AFTER the rna clusters are annotated for their cell types

#Libraries
library(Matrix)
library(Seurat)
library(Signac)
library(harmony)
library(BPCells)
library(SummarizedExperiment)
library(TFBSTools)
library(motifmatchr)
library(JASPAR2024)
library(BSgenome.Hsapiens.UCSC.hg38)
library(BiocParallel)
library(chromVAR)
library(dplyr)
library(ggplot2)
library(dittoSeq)
library(patchwork)


setwd("snrna/atac_data/")
set.seed(20260528)
outdir <- "outs/"
dir.create(outdir, showWarnings=FALSE)

plot.w <- 10
plot.h <- plot.w/1.62

genes <- read_gencode_transcripts(
  "multiome_LUT/references", 
  release="42", 
  transcript_choice="MANE_Select",
  annotation_set = "basic", 
  features="transcript"
)

blacklist <- read_encode_blacklist("multiome_LUT/references", genome="hg38")
chrom_sizes <- read_ucsc_chrom_sizes("multiome_LUT/references", genome="hg38")

seu<-readRDS("data/bladder_annotated.rds")

seu$cellannotation <- gsub(" ","_",seu$cellannotation)
Idents(seu) <- "cellannotation"

frags <- open_fragments_dir("outs/BPCells/2025-10-07_tsse_4/data/merged_fragments")

frags <- select_cells(frags, colnames(seu)) %>% 
  select_regions(ranges=blacklist, invert_selection=TRUE)

macsdir <- paste0(outdir, "macs/")
dir.create(macsdir, showWarnings=FALSE)
path_macs_input <- paste0(macsdir, "input/")
cell_groups <- Idents(seu) # Change this for cluster-specific peaks
path_macs_output <- paste0(macsdir, "output/", levels(cell_groups))
dir.create(path_macs_input, showWarnings=FALSE)
dir.create(paste0(macsdir, "output/"), showWarnings=FALSE)

path_bed_input <- paste0(path_macs_input, levels(cell_groups), ".bed.gz")
names(path_bed_input) <- levels(cell_groups)
effective_genome_size <- 2.9e9
additional_params = "--call-summits --keep-dup all --shift -75 --extsize 150 --nomodel"
shell_paths <- paste0(path_macs_input, levels(cell_groups), ".sh")


macs_executable <- "module load apptainer/1.4.1; singularity run docker://quay.io/biocontainers/macs3:3.0.3--py39h0699b22_0 macs3"
macs_call_template <- c('%s callpeak -g %s --name "%s" --treatment "%s"',
                        '--outdir "%s" --format BED',
                        '%s')
macs_call_template <- paste(macs_call_template, collapse = " ")
macs_call <- sprintf(macs_call_template,
                     macs_executable, effective_genome_size, levels(cell_groups),
                     path_bed_input, path_macs_output, additional_params)
for (cluster_idx in seq_along(levels(cell_groups))) { 
  writeLines(macs_call[cluster_idx], con = shell_paths[cluster_idx])
}

Sys.chmod(
  paths=shell_paths,
  mode="0777"
)

write_insertion_bed(
  fragments=frags,
  path=path_bed_input,
  cell_groups=cell_groups,
  threads=16
)

tibble(
  index=seq(0, length(levels(seu))-1),
  script=shell_paths
) %>% 
  write.table(
    file=paste0(outdir, "slurm_array_config_macs_2026-09-28.tsv"),
    sep="\t",
    row.names=FALSE,
    quote=FALSE)


peaks <- call_peaks_macs(
  fragments=frags,
  path=macsdir,
  step="read-outputs"
)

peaks <- peaks %>% 
  arrange(desc(score)) %>% 
  merge_peaks_iterative()

peaks <- peaks[order_ranges(peaks, chrNames(frags)),] # Order peaks
peak_mat <- peak_matrix(frags, peaks, mode="insertions")

peak_mat <- write_matrix_dir(peak_mat, paste0(outdir, "raw_peak_matrix"))

peak_mat_norm <- peak_mat %>%
  multiply_cols(1 / Matrix::colSums(peak_mat)) %>%
  multiply_rows(1 / Matrix::rowMeans(peak_mat))
peak_mat_norm <- log1p(10000 * peak_mat_norm)

peak_mat_norm <- write_matrix_dir(peak_mat_norm, paste0(outdir, "norm_peak_matrix"))

cell_peak_stats <- matrix_stats(peak_mat_norm, col_stats="variance")$col_stats
cell_means <- cell_peak_stats["mean",]
cell_vars <- cell_peak_stats["variance",]
peak_mat_scaled <- peak_mat_norm %>%
  add_cols(-cell_means) %>%
  multiply_cols(1 / cell_vars)

svd_atac <- BPCells::svds(peak_mat_scaled, k=30, threads=8)

qc.dt <- read.csv("outs/BPCells/2025-10-07_tsse_4/qc/qc_table.csv", row.names=1)
qc.dt <- qc.dt[colnames(seu),]
sample_sheet <- read.csv("bladder/sample_complete_bladder.csv")
barcodes <- split(qc.dt$cellName, qc.dt$Sample)
frag_files <- sample_sheet$frag_file
names(frag_files) <- sample_sheet$Sample
frag_list <- list()
for (x in names(barcodes)) {
  names(barcodes[[x]]) <- paste0(x, "_", barcodes[[x]])
  frag_list[[x]] <- CreateFragmentObject(frag_files[x], cells=barcodes[[x]])
}
seu[["ATAC"]] <- CreateChromatinAssay(
  data=as(peak_mat_norm, "dgCMatrix"),
  fragments=frag_list,
  genome="hg38",
  sep=c(":","-")
)

DefaultAssay(seu) <- "ATAC"
peak_mat_sparse <- as(peak_mat, "dgCMatrix")
rownames(peak_mat_sparse) <- sub(":", "-", rownames(peak_mat_sparse))
LayerData(seu, "counts") <- peak_mat_sparse
rm(peak_mat_sparse)

emb <- svd_atac$v
rownames(emb) <- colnames(peak_mat_norm)
seu@reductions$atac_pca <- CreateDimReducObject(
  embeddings=emb,
  loadings=svd_atac$u,
  key="PC_",
  assay="ATAC"
)

hg38 <- import("references/gencode.v42.basic.annotation.gtf.gz")
genome(hg38) <- "hg38"
seqlevelsStyle(hg38) <- "UCSC"
hg38$gene_biotype <- hg38$gene_type
Annotation(seu) <- hg38

seu$nCount_ATAC <- Matrix::colSums(LayerData(seu, assay = "ATAC", layer = "counts"))
Annotation(seu)$tx_id <- Annotation(seu)$transcript_id

atac_mat <- peak_mat[grepl("^chr", rownames(peak_mat)),] %>% 
  as("dgCMatrix")

se <- SummarizedExperiment(
  assays=list(counts=atac_mat),
  rowRanges=GRanges(rownames(atac_mat)),
  colData=qc.dt
)
rm(atac_mat)

assay(se, "counts")
se <- addGCBias(se, genome=BSgenome.Hsapiens.UCSC.hg38)
se <- filterPeaks(se, non_overlapping = TRUE)

jaspar <- JASPAR2024()
sq24 <- RSQLite::dbConnect(RSQLite::SQLite(), db(jaspar))

opts <- list(
  species = "Homo sapiens",
  collection = "CORE"
)

motifs <- TFBSTools::getMatrixSet(sq24, opts)

motif_ix <- matchMotifs(
  motifs,
  se,
  genome = BSgenome.Hsapiens.UCSC.hg38
)

motif_ix <- matchMotifs(
  motifs, 
  se, 
  genome = BSgenome.Hsapiens.UCSC.hg38
)

register(MulticoreParam(16, progressbar=TRUE))
dev <- computeDeviations(se, motif_ix)

saveRDS(dev, paste0(outdir, "chromvar_dev.rds"))

seu[["chromvar"]] <- CreateAssayObject(
  data=assays(dev)[[2]]
)

# Save object
saveRDS(seu, paste0(outdir, "integrated_bladder.rds"))

DefaultAssay(seu) <- "chromvar"
markerdir <- paste0(outdir, "markers/chromvar/")
dir.create(markerdir, recursive=TRUE)


m <- FindAllMarkers(
  seu,
  only.pos=TRUE,
  mean.fxn=rowMeans,
  fc.name="avg_diff"
)
m <- m %>% 
  dplyr::rename(motif=gene) %>% 
  mutate(gene=name(motifs)[motif])
write.csv(m, paste0(markerdir, "global_diff_motifs_all.csv"))
m %>% 
  group_by(cluster) %>% 
  slice_max(order_by=avg_diff, n=10) %>% 
  write.csv(paste0(markerdir, "global_diff_motifs_top10.csv"))


DefaultAssay(seu) <- "ATAC"
seu <- RegionStats(seu, genome=BSgenome.Hsapiens.UCSC.hg38)
seu <- LinkPeaks(
  object=seu,
  peak.assay="ATAC",
  expression.assay="RNA"
)

saveRDS(seu, paste0(outdir, "integrated_bladder.rds"))
