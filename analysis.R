suppressPackageStartupMessages({
  library(Seurat)
  library(harmony)
  library(GEOquery)
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(pheatmap)
  library(SingleCellExperiment)
  library(slingshot)
  library(multiMiR)
})

set.seed(123)
options(timeout = 3600)
dir.create("data/expression", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs", showWarnings = FALSE)

files <- list.files("data/expression", "\\.txt\\.gz$", full.names = TRUE)
sample_ids <- paste0("GSM", 4430459:4430475)
available <- sub("_.*", "", basename(files))

if (!all(sample_ids %in% available)) {
  archive <- file.path("data/expression", "GSE147424_RAW.tar")
  download.file(
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE147nnn/GSE147424/suppl/GSE147424_RAW.tar",
    archive,
    mode = "wb"
  )
  utils::untar(archive, exdir = "data/expression")
  unlink(archive)
  files <- list.files("data/expression", "\\.txt\\.gz$", full.names = TRUE)
}

files <- files[sub("_.*", "", basename(files)) %in% sample_ids]
stopifnot(all(sample_ids %in% sub("_.*", "", basename(files))))

gse <- getGEO("GSE147424", GSEMatrix = TRUE, destdir = "data/expression")
metadata <- Biobase::pData(gse[[1]])

objects <- lapply(files, function(path) {
  tab <- fread(cmd = paste("gzip -dc", shQuote(path)), data.table = FALSE)
  expression <- as.matrix(tab[, -1, drop = FALSE])
  rownames(expression) <- make.unique(as.character(tab[[1]]))
  sample_id <- sub("_.*", "", basename(path))
  info <- metadata[metadata$geo_accession == sample_id, , drop = FALSE]
  stopifnot(nrow(info) == 1)
  object <- CreateSeuratObject(expression, min.cells = 3, min.features = 200)
  object$orig.ident <- sample_id
  object$Condition <- as.character(info[["disease:ch1"]])
  object$Tissue <- as.character(info[["tissue type:ch1"]])
  object$Preservation <- as.character(info[["frozen vs. fresh:ch1"]])
  object
})

sce <- merge(objects[[1]], y = objects[-1], add.cell.ids = sample_ids)
sce[["percent.mt"]] <- PercentageFeatureSet(sce, pattern = "^MT")
sce <- subset(sce, subset = nFeature_RNA > 200 & nFeature_RNA < 5000 & percent.mt < 20)
sce <- NormalizeData(sce, scale.factor = 10000)
sce <- FindVariableFeatures(sce, selection.method = "vst", nfeatures = 2000)
sce <- ScaleData(sce, features = VariableFeatures(sce), verbose = FALSE)
sce <- RunPCA(sce, features = VariableFeatures(sce), verbose = FALSE)
sce <- RunHarmony(sce, group.by.vars = "Condition", dims.use = 1:20, reduction.save = "harmony")
sce <- RunUMAP(
  sce,
  reduction = "harmony",
  dims = 1:20,
  reduction.name = "umap.harmony",
  reduction.key = "HUMAPH_",
  verbose = FALSE
)

sce <- ScaleData(sce, verbose = FALSE)
sce <- RunPCA(sce, npcs = 30, verbose = FALSE)
sce <- FindNeighbors(sce, reduction = "pca", dims = 1:20)
sce <- FindClusters(sce, resolution = 1.2)

cluster_to_type <- c(
  "0" = "VEC", "1" = "Pericyte", "2" = "Keratinocyte",
  "3" = "Fibroblast", "4" = "Keratinocyte", "5" = "Fibroblast",
  "6" = "VEC", "7" = "VEC", "8" = "T Cell", "9" = "Macrophage",
  "10" = "Fibroblast", "11" = "T Cell", "12" = "Fibroblast",
  "13" = "Keratinocyte", "14" = "Fibroblast", "15" = "VEC",
  "16" = "LEC", "17" = "Keratinocyte", "18" = "Keratinocyte",
  "19" = "Other", "20" = "Sweat glands", "21" = "Keratinocyte",
  "22" = "Keratinocyte", "23" = "Keratinocyte", "24" = "Keratinocyte",
  "25" = "Keratinocyte", "26" = "Keratinocyte"
)

labels <- unname(cluster_to_type[as.character(Idents(sce))])
if (anyNA(labels)) stop("The cluster mapping needs review for this run.")
sce$celltype <- labels
Idents(sce) <- "celltype"
sce <- JoinLayers(sce, assay = "RNA")

umap <- DimPlot(
  sce,
  reduction = "umap.harmony",
  group.by = "celltype",
  label = TRUE,
  repel = TRUE,
  pt.size = 0.5
) + labs(title = "UMAP with Cell-Type Annotations", x = "UMAP 1", y = "UMAP 2") +
  theme_bw(base_size = 14)
ggsave("outputs/umap.png", umap, width = 10, height = 7, dpi = 300)

deg <- bind_rows(lapply(unique(sce$celltype), function(cell_type) {
  object <- subset(sce, idents = cell_type)
  Idents(object) <- "Condition"
  result <- FindMarkers(
    object,
    ident.1 = "Atopic dermatitis",
    ident.2 = "Healthy",
    assay = "RNA",
    slot = "data",
    test.use = "MAST",
    logfc.threshold = 0,
    min.pct = 0.1
  )
  result$gene <- rownames(result)
  result$celltype <- cell_type
  result$method <- "MAST"
  result$comparison <- "Atopic dermatitis vs Healthy"
  result
}))
write.csv(deg, "outputs/all_celltypes_DEG.csv", row.names = FALSE)

patients <- distinct(sce@meta.data, orig.ident, Condition) %>%
  arrange(factor(Condition, c("Atopic dermatitis", "Healthy")), orig.ident)
annotation <- data.frame(
  Condition = factor(patients$Condition, levels = c("Atopic dermatitis", "Healthy")),
  row.names = patients$orig.ident
)

for (cell_type in c("VEC", "Keratinocyte")) {
  genes <- deg %>%
    filter(celltype == cell_type, p_val_adj < 0.05, avg_log2FC > 1) %>%
    arrange(desc(avg_log2FC)) %>%
    slice_head(n = 25) %>%
    pull(gene)
  stopifnot(length(genes) > 1)
  average <- AverageExpression(
    sce, assays = "RNA", slot = "data", features = genes, group.by = "orig.ident"
  )$RNA
  z <- t(scale(t(as.matrix(average))))
  z[z < -1] <- -1
  z[z > 2] <- 2
  pheatmap(
    z[, patients$orig.ident, drop = FALSE],
    main = paste(cell_type, "Top 25 Upregulated DEG Heatmap"),
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    annotation_col = annotation,
    annotation_colors = list(Condition = c("Atopic dermatitis" = "#FF7F50", "Healthy" = "#4CBB17")),
    color = colorRampPalette(c("blue", "white", "red"))(100),
    breaks = seq(-1, 2, length.out = 101),
    gaps_col = sum(patients$Condition == "Atopic dermatitis"),
    angle_col = 45,
    border_color = NA,
    filename = file.path("outputs", paste0(cell_type, "_heatmap.png")),
    width = 9,
    height = 7
  )
}

trajectory <- as.SingleCellExperiment(sce, assay = "RNA")
SingleCellExperiment::reducedDim(trajectory, "UMAP") <- Embeddings(sce, "umap.harmony")
trajectory$cluster <- sce$celltype
trajectory <- slingshot(trajectory, clusterLabels = "cluster", reducedDim = "UMAP")
pseudotime <- slingPseudotime(trajectory, na = FALSE)[, 1]
sce$pseudotime <- pseudotime[colnames(sce)]

curves <- slingCurves(trajectory)
curve_data <- bind_rows(lapply(seq_along(curves), function(i) {
  points <- curves[[i]]$s[curves[[i]]$ord, , drop = FALSE]
  data.frame(curve = i, UMAP_1 = points[, 1], UMAP_2 = points[, 2])
}))

plot <- FeaturePlot(sce, features = "pseudotime", reduction = "umap.harmony") +
  scale_color_viridis_c(option = "magma") +
  geom_path(
    data = curve_data,
    aes(x = UMAP_1, y = UMAP_2, group = curve),
    inherit.aes = FALSE,
    color = "black",
    linewidth = 0.8
  ) + theme_minimal()
ggsave("outputs/pseudotime.png", plot, width = 10, height = 7, dpi = 300)

transition <- FindMarkers(
  sce,
  ident.1 = "Keratinocyte",
  ident.2 = "VEC",
  assay = "RNA",
  slot = "data",
  logfc.threshold = 0.25,
  min.pct = 0.1
)
transition$gene <- rownames(transition)
write.csv(transition, "outputs/transition_genes.csv", row.names = FALSE)
genes <- transition %>% arrange(p_val_adj) %>% slice_head(n = 200) %>% pull(gene)

interactions <- get_multimir(org = "hsa", target = genes, table = "validated", summary = FALSE)@data
regulators <- interactions %>%
  group_by(mature_mirna_id) %>%
  summarize(n_targets = n_distinct(target_symbol), .groups = "drop") %>%
  arrange(desc(n_targets))
write.csv(interactions, "outputs/validated_interactions.csv", row.names = FALSE)
write.csv(regulators, "outputs/validated_miRNAs.csv", row.names = FALSE)
saveRDS(sce, "outputs/analysis.rds")
saveRDS(trajectory, "outputs/trajectory.rds")
