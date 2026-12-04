## =============================================================================
## Single-cell RNA-seq analysis of B cells and antibody-secreting cells (ASCs)
## in dengue: asymptomatic (AD) vs symptomatic (SD = DF + DHF) infection
##
##   0.   Setup
##   1.  Data preprocessing and quality control
##   2.  B cell and ASC characterization and annotation
##   3.  Differential gene expression analysis
##   4.  Cell-type composition analysis
##
## Main Seurat object throughout: `obj`
## =============================================================================


## =============================================================================
## 0. Setup
## =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(harmony)
  library(Nebulosa)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggrepel)
  library(ggpubr)
  library(patchwork)
})

options(future.globals.maxSize = 1e9)
set.seed(1234)

## Paths
dir_in   <- "R_seurat"
dir_out  <- file.path(dir_in, "output")
dir_obj  <- file.path(dir_out, "objects")
dir_de   <- file.path(dir_out, "DE")
dir_comp <- file.path(dir_out, "composition")
for (d in c(dir_out, dir_obj, dir_de, dir_comp)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

## Shared parameters
n_pcs          <- 30     # principal components / Harmony dimensions used
harmony_res    <- 0.8    # clustering resolution, full object
mem_res        <- 1.0    # clustering resolution, memory B cell compartment
severity_order <- c("Asymptomatic", "DF", "DHF")


## =============================================================================
## 1. Data preprocessing and quality control
## =============================================================================

## ---- Load extracted B cells and ASCs --------------------------------------------
## Object already carries donor metadata (Sample_ID, severity)
obj <- readRDS(file.path(dir_in, "B_Metadata_181225.rds"))
message("Cells before QC: ", ncol(obj))            # 19,040

obj$severity     <- factor(obj$severity, levels = severity_order)
obj$DiseaseGroup <- factor(ifelse(obj$severity == "Asymptomatic", "AD", "SD"),
                           levels = c("AD", "SD"))

## ---- Quality control ------------------------------------------------------------------
## Mitochondrial genes: ^MT-
## Ribosomal protein genes (RPL/RPS families): ^RP[LS]  (used in step 2 for ASC annotation)
obj[["percent.mt"]]   <- PercentageFeatureSet(obj, pattern = "^MT-")
obj[["percent.ribo"]] <- PercentageFeatureSet(obj, pattern = "^RP[LS]")

FeatureScatter(obj, feature1 = "nCount_RNA", feature2 = "percent.mt") +
  FeatureScatter(obj, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")

## Retain cells with < 60,000 UMIs, < 5,000 genes and < 10% mitochondrial transcripts
obj <- subset(obj, subset = nCount_RNA < 60000 & nFeature_RNA < 5000 & percent.mt < 10)
message("Cells after QC filter: ", ncol(obj))

## ---- Normalization and highly variable genes ------------------------------------------
obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000)
obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000)

## Remove IG V/D/J segment genes from the HVG set (constant-region genes such as
## IGHM, IGHA1 and IGKC are not matched). Genes stay in the expression matrix.
ig_vdj <- grep("^IG[HKL][VDJ]", VariableFeatures(obj), value = TRUE)
message("IG V/D/J genes removed from HVGs: ", length(ig_vdj))   # 228
VariableFeatures(obj) <- setdiff(VariableFeatures(obj), ig_vdj)

## ---- Cell-cycle regression, PCA and Harmony integration ------------------------------
obj <- CellCycleScoring(
  obj,
  s.features   = intersect(cc.genes$s.genes,   rownames(obj)),
  g2m.features = intersect(cc.genes$g2m.genes, rownames(obj)),
  set.ident    = FALSE
)

obj <- ScaleData(obj, vars.to.regress = c("S.Score", "G2M.Score"),
                 features = VariableFeatures(obj))
obj <- RunPCA(obj, npcs = n_pcs, verbose = FALSE)

## Harmony with default parameters, donor (Sample_ID) as the batch variable
obj[["RNA"]] <- split(obj[["RNA"]], f = obj$Sample_ID)
obj <- IntegrateLayers(
  object         = obj,
  method         = HarmonyIntegration,
  orig.reduction = "pca",
  new.reduction  = "harmony",
  verbose        = FALSE
)
obj[["RNA"]] <- JoinLayers(obj[["RNA"]])

## ---- Clustering (Louvain) and UMAP on Harmony dims 1-30 ------------------------------
obj <- FindNeighbors(obj, reduction = "harmony", dims = 1:n_pcs)
obj <- FindClusters(obj, resolution = harmony_res, cluster.name = "harmony_clusters")
obj <- RunUMAP(obj, reduction = "harmony", dims = 1:n_pcs, reduction.name = "umap.harmony")

DimPlot(obj, reduction = "umap.harmony", group.by = "harmony_clusters", label = TRUE) +
  DimPlot(obj, reduction = "umap.harmony", group.by = "Sample_ID")

## ---- Remove non-B-cell clusters ------------------------------------------------------
## Clusters expressing T/NK/myeloid markers and lacking CD19/MS4A1
FeaturePlot(obj, features = c("CD3E", "CD8A", "NKG7", "GZMB", "GZMK", "CD14", "CD19", "MS4A1"),
            reduction = "umap.harmony", ncol = 4, label = TRUE, label.size = 2)

contaminant_clusters <- c(2, 7, 8, 10, 13, 14)   # cluster IDs from this run
obj <- subset(obj, subset = harmony_clusters %in% contaminant_clusters, invert = TRUE)
message("B cells and ASCs retained: ", ncol(obj))   # 14,535

## Supplementary Table 7.1: cells per donor
cells_per_donor <- obj@meta.data %>%
  count(Sample_ID, severity, name = "n_cells") %>%
  arrange(severity, Sample_ID)
write.csv(cells_per_donor, file.path(dir_out, "SuppTable_7.1_cells_per_donor.csv"), row.names = FALSE)

saveRDS(obj, file.path(dir_obj, "01_Bcell_harmony_QC.rds"))


## =============================================================================
## 2. B cell and ASC characterization and annotation
## =============================================================================

## ---- Cluster markers (Wilcoxon rank-sum) ------------------------------------------------
Idents(obj) <- "harmony_clusters"

cluster_markers <- FindAllMarkers(obj, test.use = "wilcox", only.pos = TRUE,
                                  min.pct = 0.25, logfc.threshold = 0.25)
write.csv(cluster_markers, file.path(dir_de, "harmony_cluster_markers.csv"), row.names = FALSE)

## Canonical lineage markers
##   naive B: MS4A1, CD19, IGHD, TCL1A
##   memory / antibody-secreting: CD27, CD38
lineage_markers <- c("MS4A1", "CD19", "IGHD", "TCL1A", "CD27", "CD38")
FeaturePlot(obj, features = lineage_markers, reduction = "umap.harmony",
            ncol = 3, label = TRUE, label.size = 2)
plot_density(obj, features = lineage_markers, reduction = "umap.harmony") +
  plot_layout(ncol = 3)

## ---- Broad annotation (Celltype_1) ------------------------------------------------------
## TODO: fill in cluster -> label from the final annotation.
## Labels: Naive_B, Memory_B, Plasmablast_riboHigh, Plasmablast_riboLow,
##         Plasma_riboHigh, Plasma_riboLow, Plasma_ASS1_IGHA2High
celltype1_map <- c(
  "0" = "",
  "1" = ""
  # ...
)
obj$Celltype_1 <- unname(celltype1_map[as.character(obj$harmony_clusters)])

## ---- Memory B cell reclustering ------------------------------------------------------------
## Memory B cells were subsetted and reclustered at resolution 1.0 on Harmony
## dims 1-30 of the full object, without a new integration.
mem <- subset(obj, subset = Celltype_1 == "Memory_B")
message("Memory B cells: ", ncol(mem))              # 3,391

mem <- FindNeighbors(mem, reduction = "harmony", dims = 1:n_pcs)
mem <- FindClusters(mem, resolution = mem_res, cluster.name = "mem_clusters")
mem <- RunUMAP(mem, reduction = "harmony", dims = 1:n_pcs, reduction.name = "umap.harmony")

## Eight memory B cell subpopulations
mbc_map <- c(
  "0" = "MBC_AREG_high",
  "1" = "MBC_riboHigh",
  "2" = "MBC_CD95",
  "3" = "Atypical_MBC",
  "4" = "MBC2",
  "5" = "MBC_transition",
  "6" = "MBC_EGR1",
  "7" = "MBC_AREG_int"
)
mem$Celltype_2 <- unname(mbc_map[as.character(mem$mem_clusters)])

DimPlot(mem, reduction = "umap.harmony", group.by = "Celltype_2", label = TRUE, label.size = 3)

saveRDS(mem, file.path(dir_obj, "02_memory_B_subclusters.rds"))

## ---- Final annotation (Celltype_2) --------------------------------------------------------
## Celltype_1 with memory B cells replaced by their subpopulation labels
obj$Celltype_2 <- as.character(obj$Celltype_1)
obj$Celltype_2[colnames(mem)] <- mem$Celltype_2

DimPlot(obj, reduction = "umap.harmony", group.by = "Celltype_2", label = TRUE, label.size = 3)

## ASC populations: ribosomal transcript proportion (percent.ribo)
asc_types <- c("Plasmablast_riboHigh", "Plasmablast_riboLow",
               "Plasma_riboHigh", "Plasma_riboLow", "Plasma_ASS1_IGHA2High")
VlnPlot(subset(obj, subset = Celltype_2 %in% asc_types),
        features = "percent.ribo", group.by = "Celltype_2", pt.size = 0)

saveRDS(obj, file.path(dir_obj, "02_Bcell_annotated.rds"))


## =============================================================================
## 3. Differential gene expression analysis
## =============================================================================

Idents(obj) <- "Celltype_2"

## ---- Marker gene panels -------------------------------------------------------------------
marker_panels <- list(
  B_identity     = c("MS4A1", "CD19", "CD79A", "TCL1A"),
  memory_ASC     = c("CD27", "CD38"),
  Atypical_MBC   = c("ITGAX", "FCRL3", "FCRL5"),
  MBC_AREG       = c("AREG", "NFKB1", "CDKN1A"),
  MBC_CD95       = c("FAS", "NT5E", "ITGB1"),
  MBC_EGR1       = c("EGR1", "CCL4", "BCL6", "CCR7"),
  MBC2           = c("FCER2", "IL4R", "IGHE"),
  ASC            = c("CD38", "PRDM1", "XBP1", "TNFRSF17", "SDC1", "MKI67")
)

for (nm in names(marker_panels)) {
  genes <- marker_panels[[nm]]
  print(FeaturePlot(obj, features = genes, reduction = "umap.harmony", ncol = 3) +
          plot_annotation(title = nm))
  print(VlnPlot(obj, features = genes, pt.size = 0, ncol = 3))
}

DotPlot(obj, features = unique(unlist(marker_panels))) +
  RotatedAxis() +
  labs(x = NULL, y = NULL)

## Ribosomal gene expression (MBC_riboHigh)
VlnPlot(obj, features = "percent.ribo", pt.size = 0)

## ---- Level 1: population markers (each population vs all others) ------------------------
population_markers <- FindAllMarkers(obj, test.use = "wilcox", only.pos = TRUE,
                                     min.pct = 0.1, logfc.threshold = 0.25)
write.csv(population_markers, file.path(dir_de, "population_markers.csv"), row.names = FALSE)

top10 <- population_markers %>%
  filter(p_val_adj < 0.05) %>%
  group_by(cluster) %>%
  slice_max(avg_log2FC, n = 10, with_ties = FALSE) %>%
  ungroup()
DoHeatmap(obj, features = unique(top10$gene)) + NoLegend()

## ---- Level 2: SD vs AD within each population ----------------------------------------------
## Wilcoxon, logfc.threshold = 0.25, min.pct = 0.1, significant at p_val_adj < 0.05
## Positive avg_log2FC = higher in SD
de_sd_ad <- list()
for (ct in sort(unique(obj$Celltype_2))) {
  sub <- subset(obj, subset = Celltype_2 == ct)
  n_grp <- table(sub$DiseaseGroup)
  if (any(n_grp < 3)) {
    message("Skipping ", ct, ": too few cells in one group")
    next
  }
  Idents(sub) <- "DiseaseGroup"
  de <- FindMarkers(sub, ident.1 = "SD", ident.2 = "AD", test.use = "wilcox",
                    logfc.threshold = 0.25, min.pct = 0.1)
  de$gene     <- rownames(de)
  de$celltype <- ct
  de$significance <- case_when(
    de$p_val_adj < 0.05 & de$avg_log2FC > 0 ~ "Up in SD",
    de$p_val_adj < 0.05 & de$avg_log2FC < 0 ~ "Up in AD",
    TRUE ~ "Not significant"
  )
  de_sd_ad[[ct]] <- de
}

de_sd_ad_all <- bind_rows(de_sd_ad)
write.csv(de_sd_ad_all, file.path(dir_de, "DE_SD_vs_AD_by_population.csv"), row.names = FALSE)

de_sd_ad_all %>%
  filter(p_val_adj < 0.05) %>%
  count(celltype, significance)

## Volcano plots
plot_volcano <- function(de, title, n_label = 20) {
  de$p_val_adj[de$p_val_adj == 0] <- 1e-300        # avoid Inf on -log10 scale
  ggplot(de, aes(avg_log2FC, -log10(p_val_adj), color = significance)) +
    geom_point(alpha = 0.7, size = 1.5) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
    geom_text_repel(
      data = de %>% filter(significance != "Not significant") %>%
        arrange(p_val_adj) %>% slice_head(n = n_label),
      aes(label = gene), size = 3, max.overlaps = Inf, show.legend = FALSE
    ) +
    scale_color_manual(values = c("Up in SD" = "red", "Up in AD" = "blue",
                                  "Not significant" = "grey")) +
    theme_minimal() +
    labs(title = title, x = "log2 fold change (SD / AD)",
         y = "-log10 adjusted p-value", color = NULL)
}

for (ct in names(de_sd_ad)) {
  p <- plot_volcano(de_sd_ad[[ct]], title = paste0(ct, ": SD vs AD"))
  print(p)
  ggsave(file.path(dir_de, paste0("volcano_", ct, "_SD_vs_AD.pdf")), p, width = 7, height = 6)
}

## ---- Level 3: pairwise DE between ASC clusters ---------------------------------------------
## Clusters are harmony_clusters IDs within the ASC compartment.
## Significant: p_val_adj < 0.05 and |avg_log2FC| > 0.5
plasma <- subset(obj, subset = Celltype_2 %in% asc_types)
Idents(plasma) <- "harmony_clusters"

DimPlot(plasma, reduction = "umap.harmony", group.by = "harmony_clusters", label = TRUE) +
  DimPlot(plasma, reduction = "umap.harmony", group.by = "Celltype_2", label = TRUE)

run_pairwise_de <- function(object, id1, id2, lfc_cut = 0.5, padj_cut = 0.05) {
  de <- FindMarkers(object, ident.1 = id1, ident.2 = id2)
  de$gene <- rownames(de)
  de$significance <- "Not Significant"
  de$significance[de$p_val_adj < padj_cut & de$avg_log2FC >  lfc_cut] <- paste("Up in", id1)
  de$significance[de$p_val_adj < padj_cut & de$avg_log2FC < -lfc_cut] <- paste("Up in", id2)
  de
}

plot_pairwise_volcano <- function(de, id1, id2, n_label = 20) {
  de$p_val_adj[de$p_val_adj == 0] <- 1e-300        # avoid Inf on -log10 scale
  cols <- setNames(c("red", "blue", "grey"),
                   c(paste("Up in", id1), paste("Up in", id2), "Not Significant"))
  ggplot(de, aes(avg_log2FC, -log10(p_val_adj), color = significance)) +
    geom_point(alpha = 0.7, size = 1.5) +
    geom_text_repel(
      data = de %>% filter(significance != "Not Significant") %>%
        arrange(p_val_adj) %>% slice_head(n = n_label),
      aes(label = gene), size = 3, max.overlaps = Inf, show.legend = FALSE
    ) +
    scale_color_manual(values = cols) +
    theme_minimal() +
    labs(title = paste0("Cluster ", id1, " vs ", id2),
         x = "log2 fold change", y = "-log10 adjusted p-value", color = NULL)
}

cluster0_3 <- run_pairwise_de(plasma, 0, 3)
cluster0_4 <- run_pairwise_de(plasma, 0, 4)
cluster0_5 <- run_pairwise_de(plasma, 0, 5)
cluster3_7 <- run_pairwise_de(plasma, 3, 7)
cluster4_5 <- run_pairwise_de(plasma, 4, 5)
cluster4_7 <- run_pairwise_de(plasma, 4, 7)

asc_pairwise <- list(
  "0_vs_3" = cluster0_3, "0_vs_4" = cluster0_4, "0_vs_5" = cluster0_5,
  "3_vs_7" = cluster3_7, "4_vs_5" = cluster4_5, "4_vs_7" = cluster4_7
)

for (key in names(asc_pairwise)) {
  ids <- strsplit(key, "_vs_")[[1]]
  write.csv(asc_pairwise[[key]], file.path(dir_de, paste0("ASC_cluster", key, ".csv")),
            row.names = FALSE)
  p <- plot_pairwise_volcano(asc_pairwise[[key]], ids[1], ids[2])
  print(p)
  ggsave(file.path(dir_de, paste0("volcano_ASC_cluster", key, ".pdf")), p, width = 7, height = 6)
}


## =============================================================================
## 4. Cell-type composition analysis
## =============================================================================
## Proportion of each population per sample; denominator = all B cells and
## ASCs analysed in that sample. AD vs SD compared with the Mann-Whitney U test.

comp <- obj@meta.data %>%
  count(Sample_ID, severity, DiseaseGroup, Celltype_2, name = "n_cells") %>%
  complete(nesting(Sample_ID, severity, DiseaseGroup), Celltype_2,
           fill = list(n_cells = 0)) %>%
  group_by(Sample_ID) %>%
  mutate(percent = 100 * n_cells / sum(n_cells)) %>%
  ungroup()

write.csv(comp, file.path(dir_comp, "celltype_proportions_per_sample.csv"), row.names = FALSE)

## ---- Stacked bar plots -----------------------------------------------------------------------
p_sample <- ggplot(comp, aes(Sample_ID, percent, fill = Celltype_2)) +
  geom_col(width = 0.9) +
  facet_grid(~DiseaseGroup, scales = "free_x", space = "free_x") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
  labs(x = "Sample", y = "% of B cells and ASCs", fill = "Cell type")

p_group <- comp %>%
  group_by(DiseaseGroup, Celltype_2) %>%
  summarise(percent = mean(percent), .groups = "drop") %>%
  ggplot(aes(DiseaseGroup, percent, fill = Celltype_2)) +
  geom_col(width = 0.7) +
  theme_bw() +
  labs(x = NULL, y = "Mean % of B cells and ASCs", fill = "Cell type")

p_sample
p_group
ggsave(file.path(dir_comp, "composition_per_sample.pdf"), p_sample, width = 12, height = 6)
ggsave(file.path(dir_comp, "composition_AD_vs_SD.pdf"),   p_group,  width = 6,  height = 6)

## ---- Per-population proportions, AD vs SD (Mann-Whitney U) ---------------------------------
p_box <- ggplot(comp, aes(DiseaseGroup, percent, fill = DiseaseGroup)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6) +
  geom_jitter(width = 0.15, size = 1.2) +
  facet_wrap(~Celltype_2, scales = "free_y") +
  stat_compare_means(method = "wilcox.test", label = "p.format", size = 3) +
  theme_bw() +
  theme(legend.position = "none") +
  labs(x = NULL, y = "% of B cells and ASCs")

p_box
ggsave(file.path(dir_comp, "composition_boxplots_AD_vs_SD.pdf"), p_box, width = 12, height = 10)

comp_stats <- comp %>%
  group_by(Celltype_2) %>%
  summarise(
    median_AD = median(percent[DiseaseGroup == "AD"]),
    median_SD = median(percent[DiseaseGroup == "SD"]),
    p_value   = wilcox.test(percent ~ DiseaseGroup, exact = FALSE)$p.value,
    .groups   = "drop"
  ) %>%
  mutate(significant = p_value < 0.05) %>%
  arrange(p_value)

comp_stats
write.csv(comp_stats, file.path(dir_comp, "composition_MannWhitney_AD_vs_SD.csv"), row.names = FALSE)


## =============================================================================
## Data export (h5ad) and session info
## =============================================================================
library(SeuratDisk)

obj_export <- obj
obj_export[["RNA"]] <- as(obj_export[["RNA"]], Class = "Assay")   # Seurat v5 -> v3 assay
obj_export <- RenameCells(obj_export, new.names = gsub("-1$", "", colnames(obj_export)))
obj_export$index_column <- gsub("-1$", "", obj_export$index_column)

SaveH5Seurat(obj_export, filename = file.path(dir_obj, "Bcell_annotated.h5Seurat"), overwrite = TRUE)
Convert(file.path(dir_obj, "Bcell_annotated.h5Seurat"), dest = "h5ad", overwrite = TRUE)
rm(obj_export)

writeLines(capture.output(sessionInfo()), file.path(dir_out, "sessionInfo.txt"))
