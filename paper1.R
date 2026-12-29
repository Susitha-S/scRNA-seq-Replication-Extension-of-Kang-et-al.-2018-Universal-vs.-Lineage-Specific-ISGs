#Load libraries
library(Seurat)
library(tidyverse)

data_dir <- path.expand("~/gse96583/data")

#Load Data
#Load sparse count matrices (Control & IFN-β Stimulated)
ctrl.sparse.m <- ReadMtx(
  mtx      = file.path(data_dir, "GSM2560248_2.1.mtx.gz"),
  features = file.path(data_dir, "GSE96583_batch2.genes.tsv.gz"),
  cells    = file.path(data_dir, "GSM2560248_barcodes.tsv.gz")
)

stim.sparse.m <- ReadMtx(
  mtx      = file.path(data_dir, "GSM2560249_2.2.mtx.gz"),
  features = file.path(data_dir, "GSE96583_batch2.genes.tsv.gz"),
  cells    = file.path(data_dir, "GSM2560249_barcodes.tsv.gz")
)

#Initialize the Seurat object with the raw data
ctrl <- CreateSeuratObject(counts = ctrl.sparse.m, project = "CTRL", min.cells = 3, min.features = 200)
stim <- CreateSeuratObject(counts = stim.sparse.m, project = "STIM", min.cells = 3, min.features = 200)
ctrl$stim <- "CTRL"
stim$stim <- "STIM"

#Merging both the objects
ifnb <- merge(ctrl, y = stim, add.cell.ids = c("CTRL", "STIM"), project = "GSE96583")

#Loading demuxlet
meta <- read.table(
  file.path(data_dir, "GSE96583_batch2.total.tsne.df.tsv.gz"),
  header = TRUE,
  sep = "\t",
  row.names = 1
)
rownames(meta) <- paste0(toupper(meta$stim), "_", rownames(meta))
ifnb <- AddMetaData(ifnb, metadata = meta[, c("ind", "multiplets", "cell")])

#QC
#Keep only singlets & filter outliers
ifnb <- subset(ifnb, subset = multiplets == "singlet")
ifnb <- subset(ifnb, subset = nFeature_RNA > 200 & nFeature_RNA < 2000 & nCount_RNA < 8000)

#Normalization
ifnb <- NormalizeData(ifnb, normalization.method = "LogNormalize", scale.factor = 10000)

#Find the highly variable genes
ifnb <- FindVariableFeatures(ifnb, selection.method = "vst", nfeatures = 2000)

#Scaling
ifnb <- ScaleData(ifnb)

#Linear dimensionality reduction
ifnb <- RunPCA(ifnb, features = VariableFeatures(object = ifnb))

#Integration
ifnb <- IntegrateLayers(
  object = ifnb,
  method = CCAIntegration,
  orig.reduction = "pca",
  new.reduction = "integrated.cca",
  verbose = FALSE
)
ifnb[["RNA"]] <- JoinLayers(ifnb[["RNA"]])

#Clustering
ifnb <- FindNeighbors(ifnb, reduction = "integrated.cca", dims = 1:20)
ifnb <- FindClusters(ifnb, resolution = 0.5)

#UMAP
ifnb <- RunUMAP(ifnb, dims = 1:20, reduction = "integrated.cca")

#Verify with canonical PBMC marker genes(DotPlot)
markers <- c(
  "CD14", "LYZ",           #CD14+ Monocytes
  "FCGR3A", "MS4A7",       #FCGR3A+ Monocytes
  "IL7R", "CCR7", "CD3D",  #CD4+ T cells
  "CD8A", "CD8B",          #CD8+ T cells
  "GNLY", "NKG7",          #NK cells
  "MS4A1", "CD79A",        #B cells
  "FCER1A", "CST3",        #Dendritic cells (DCs)
  "PPBP"                   #Megakaryocytes
)
DotPlot(ifnb, features = markers, group.by = "cell") + RotatedAxis()

#Create celltype + condition label and set as active identity
ifnb$celltype.stim <- paste(ifnb$cell, ifnb$stim, sep = "_")
Idents(ifnb) <- "celltype.stim"

lineages <- c(
  "CD14+ Monocytes",
  "FCGR3A+ Monocytes",
  "CD4 T cells",
  "CD8 T cells",
  "B cells",
  "NK cells"
)

#Run STIM vs CTRL DE inside each lineage (upregulated ISGs: log2FC > 1 & adj p < 0.05)
isg_list <- list()
for (ct in lineages) {
  de <- FindMarkers(
    ifnb,
    ident.1 = paste0(ct, "_STIM"),
    ident.2 = paste0(ct, "_CTRL"),
    logfc.threshold = 0.5,
    verbose = FALSE
  )
  #Keep strongly upregulated ISGs
  up_genes <- rownames(de)[de$avg_log2FC > 1 & de$p_val_adj < 0.05]
  isg_list[[ct]] <- up_genes
  cat(ct, ": ", length(up_genes), " upregulated ISGs\n", sep = "")
}

#Universal ISGs (all 6 lineages) & Lineage-specific ISGs (only 1 lineage)
gene_counts    <- table(unlist(isg_list))
universal_isgs <- names(gene_counts)[gene_counts == length(lineages)]
specific_isgs  <- lapply(isg_list, function(genes) genes[gene_counts[genes] == 1])

#Picking a clean set of Universal + Lineage-specific genes to visualize
univ_plot <- c("ADAR", "BST2", "CMPK2", "DDX58", "DDX60", "APOBEC3A", "AIM2")
spec_plot <- unique(unlist(lapply(specific_isgs, function(x) head(x, 3))))

#Order identities so each lineage's CTRL & STIM sit side-by-side
ifnb_major <- subset(ifnb, subset = cell %in% lineages)
ordered_idents <- as.vector(rbind(paste0(lineages, "_CTRL"), paste0(lineages, "_STIM")))
Idents(ifnb_major) <- factor(ifnb_major$celltype.stim, levels = rev(ordered_idents))

#Build the clean DotPlot
p_isg <- DotPlot(
  ifnb_major,
  features = unique(c(univ_plot, spec_plot)),
  cols = c("lightgrey", "firebrick3")
) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
    plot.title  = element_text(size = 12, face = "bold", hjust = 0.5)
  ) +
  ggtitle("Universal vs. Lineage-Specific ISGs (CTRL vs. STIM)")

#View & save high-res PNG
p_isg
ggsave(
  filename = path.expand("~/gse96583/plots/universal_vs_specific_ISGs_dotplot.png"),
  plot = p_isg,
  width = 12,
  height = 6.5,
  dpi = 300
)
