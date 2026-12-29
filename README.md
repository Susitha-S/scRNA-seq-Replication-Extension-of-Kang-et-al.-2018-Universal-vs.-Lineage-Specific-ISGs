# sc-RNA Replication Extension of Kang et al. 2018 Universal vs Lineage Specific
# 1. The Paper Used

**Kang et al. (2018)** — *"Multiplexed droplet single-cell RNA-sequencing using natural genetic variation"* (*Nature Biotechnology*).(https://pubmed.ncbi.nlm.nih.gov/29227470/)

This paper introduced a method called **demuxlet**, which uses natural genetic differences between people to identify which donor each cell came from.
Our project uses data from this study to investigate how different immune cell types respond to IFN-β stimulation.

# 2. What the Study Was About

The study involved PBMCs collected from eight patients with Systemic Lupus Erythematosus (SLE).
**SLE** is an autoimmune disease. This means the immune system mistakenly attacks the body's own tissues.
People with SLE often show increased interferon-related activity.
**IFN-β (Interferon-beta)** is a signalling protein called a cytokine. It acts like an alarm signal that activates antiviral defence mechanisms in cells.
When IFN-β binds to its receptor (IFNAR), it activates a signalling pathway inside the cell. This eventually causes certain genes to become more active.
These genes are called **interferon-stimulated genes (ISGs)**.

The important question is:
Do all immune cell types respond to IFN-β in the same way, or does each cell type have a different response?
Single-cell RNA sequencing helps us investigate this because it allows us to study gene expression in individual cells rather than measuring the combined expression of thousands of cells.

# 3. The Dataset Used

We used **GSE96583, Batch 2**.
The experiment involved eight SLE patients whose PBMCs were pooled and divided into two culture conditions.
**Control (CTRL) – GSM2560248**

- Cells were cultured for six hours.
- No additional IFN-β was added.
- This represents the control condition.

**Stimulated (STIM) – GSM2560249**

- Cells were cultured for six hours.
- IFN-β was added.
- This represents the IFN-β-stimulated condition.

One important point: CTRL does not mean that the cells had absolutely no interferon activity. SLE patients may already have some interferon-related activity. It simply means that no additional IFN-β was experimentally added.
By comparing CTRL and STIM, we can investigate which genes respond to the added IFN-β.

# 4. What the Original Study Found

The original study identified eight major PBMC populations:

- CD14+ Monocytes
- FCGR3A+ Monocytes
- CD4 T cells
- CD8 T cells
- NK cells
- B cells
- Dendritic cells
- Megakaryocytes

These are different types of immune and blood cells.
Each cell type has a different function. Therefore, even when exposed to the same IFN-β signal, they may activate different genes.

# 5. Research Question

Our project focuses on understanding the IFN-β response across six major cell populations.
We wanted to investigate:

- Which genes increase their expression after IFN-β stimulation?
- Which genes respond across all six cell types?
- Which genes show a response specific to only one cell type?
- Do different immune cell types show different patterns of response?

Our aim was to identify both shared and cell-type-specific responses to IFN-β.

# 6. Understanding the Data Before Analysis

The dataset contains gene expression information from individual cells.
However, not every captured cell should automatically be included in the analysis.
Some droplets may contain more than one cell, while others may have uncertain donor identities.
The study used **demuxlet** to identify the donor associated with each cell and detect possible doublets.
A doublet occurs when two cells are captured in the same droplet.

We removed:
- 3,156 doublets
- 1,153 ambiguous cells
- 312 unassigned cells

After this filtering, we retained 24,250 singlets.

We then performed additional quality control using:
- `nFeature_RNA > 200`
- `nFeature_RNA < 2000`
- `nCount_RNA < 8000`

These conditions removed six additional cells, leaving **24,244 cells**.

Here is what the two measurements mean:

**nFeature_RNA:** The number of different genes detected in a cell.

**nCount_RNA:** The total number of RNA counts detected in a cell.

These measurements help identify cells with unusually low or high gene expression measurements.
We also attempted to calculate mitochondrial gene percentages. However, our gene names did not match the mitochondrial gene pattern we used, so no mitochondrial genes were detected by that check. Therefore, we did not apply mitochondrial-percentage filtering.

# 7. Analysis Workflow

### Loading and Merging the Data

We started with the gene expression matrices from the CTRL and STIM samples.

A gene expression matrix contains:
- Genes as rows.
- Individual cells as columns.
- Expression counts as values.

We loaded both matrices into Seurat and combined them into one object called `ifnb`.

We added prefixes to the cell names:

- `CTRL_` for control cells.
- `STIM_` for stimulated cells.

This helps us identify which experimental condition each cell belongs to.
We also attached the metadata containing donor identity, doublet status and cell type information.

### Quality Control

We retained singlets and removed cells that were classified as doublets, ambiguous or unassigned.
We also applied the additional filtering conditions discussed earlier.

After quality control, we had 24,244 cells for further analysis.
The purpose of quality control is to reduce the influence of unreliable cells before studying their gene expression patterns.

### Normalisation and Identification of Variable Genes

Before comparing cells, we need to process their gene expression values.

**Log Normalisation**

Different cells may have different total RNA counts.

For example:
- Cell A may have 5,000 total counts.
- Cell B may have 10,000 total counts.

If we directly compare their gene counts, Cell B may appear to express more genes simply because it has more total counts.

Normalisation helps make the expression values more comparable.

We used Seurat's `LogNormalize` method with a scale factor of 10,000.

**Highly Variable Genes**

Not all genes are equally useful for distinguishing cells.
Some genes show very little variation across cells, while others show substantial variation.
Highly variable genes are genes whose expression differs considerably between cells.
We selected the top 2,000 highly variable genes using the `vst` method.
These genes are useful because they help capture differences between cell populations.

### Scaling and PCA

**Scaling**

Scaling transforms gene expression values so that genes can be compared on a similar scale.
We used `ScaleData()` to perform this step.

**PCA – Principal Component Analysis**

We have thousands of genes, so analysing every gene individually would be difficult.
PCA helps simplify this information by combining patterns of gene expression into new variables called principal components (PCs).
Think of each PC as capturing a particular pattern of variation among cells.
For example, one PC may capture variation related to immune cell identity, while another may capture variation related to cellular activation.
We examined the ElbowPlot and selected 20 PCs for the next steps.

### Integration, Clustering and UMAP

**Integration**

We have two conditions: CTRL and STIM.
IFN-β stimulation can cause substantial changes in gene expression. However, we also want to identify the same biological cell types across both conditions.
Integration helps align shared biological structures between the datasets.
We used Seurat's `IntegrateLayers()` with the `CCAIntegration` method.
After integration, we used `JoinLayers()`.
An important point: integration was used to help identify and organise cell populations. We should use the original RNA expression data, rather than integrated corrected values, for differential expression analysis.

**Clustering**

Clustering groups cells based on similarities in their gene expression patterns.
For example, cells with similar expression profiles may be grouped together.

We used:
- `FindNeighbors()`
- `FindClusters()`

We selected a resolution of 0.5.
At this stage, the clusters are simply groups of similar cells. We still need to identify what biological cell types they represent.

**UMAP – Uniform Manifold Approximation and Projection**

UMAP helps visualise the cells in two dimensions.

Each dot represents one cell.

Cells with similar gene expression profiles often appear close together.
However, UMAP is mainly a visualisation tool. The distance between two dots should not be treated as an exact measurement of biological similarity.

### Identifying Cell Types Using Marker Genes

After clustering, we needed to determine which clusters represented which biological cell types.
We used known marker genes.
A marker gene is a gene that is commonly expressed in a particular cell type and helps us identify it.

For example:

- CD14 and LYZ help identify CD14+ monocytes.
- FCGR3A helps identify FCGR3A+ monocytes.
- CD3D helps identify T cells.
- MS4A1 and CD79A help identify B cells.
- GNLY and NKG7 help identify NK cells.

We used a DotPlot to examine the expression of these marker genes across clusters.

In a DotPlot:

- **Dot size** represents the percentage of cells expressing that gene.
- **Dot colour** represents the average expression level.

By examining these patterns, we can assign biological identities to the clusters.

**Figure 1. Cell Type Marker DotPlot**
<img width="1448" height="716" alt="image" src="https://github.com/user-attachments/assets/5d6e83d3-f02a-4370-a234-803cd0e3152b" />


*Figure 1. DotPlot showing the expression of canonical marker genes across the eight major PBMC cell populations. Dot size represents the percentage of cells expressing each marker, while colour represents average expression.*

### Differential Gene Expression Analysis

This is one of the most important parts of our project.

We wanted to identify genes whose expression increased after IFN-β stimulation.
We performed differential expression analysis separately within each of the six major cell types.

For example, we compared:

- CTRL CD14+ monocytes against STIM CD14+ monocytes.
- CTRL CD4 T cells against STIM CD4 T cells.
- CTRL B cells against STIM B cells.

We repeated this for all six cell populations.
Why did we do this separately?

Imagine comparing all CTRL cells against all STIM cells without considering cell types.
The result could be influenced by differences in the proportions of monocytes, T cells, B cells and other populations.
By comparing the same cell type across the two conditions, we can focus more directly on the response within that cell population.
We used `FindMarkers()` for differential expression analysis.
We selected genes using these criteria:

- `avg_log2FC > 1`
- `p_val_adj < 0.05`

**What does avg_log2FC mean?**

It represents the difference in average gene expression between the two conditions on a log2 scale.
We compared STIM against CTRL.
A log2 fold change greater than 1 means the gene's average expression is more than two times higher in STIM than in CTRL.

**What does p_val_adj mean?**

When we test thousands of genes, some may appear significant just by chance.
Adjusted p-values account for multiple testing.
We used a threshold of less than 0.05 to select statistically significant genes.
The genes passing both criteria were considered significantly upregulated in the stimulated condition.

### Identifying Universal and Lineage-Specific Genes

After identifying upregulated genes in each cell type, we wanted to understand which genes were shared and which were more specific.
We divided the genes into two groups.

**Universal ISGs**

These are genes that met our differential expression criteria in all six cell populations.
For example, if a gene was significantly upregulated in CD14+ monocytes, CD4 T cells, CD8 T cells, B cells, NK cells and FCGR3A+ monocytes, we classified it as universal.
These genes may represent a shared interferon response across different immune cell types.

**Lineage-Specific ISGs**

These are genes that met our differential expression criteria in only one of the six cell populations.
For example, if a gene passed our criteria in CD14+ monocytes but did not pass them in the other five populations, we classified it as CD14+ monocyte-specific.
This does not necessarily mean that the gene is completely absent from the other cell types.
It simply means that it met our selected differential expression criteria in only one cell population.

### Visualising the Results Using DotPlots

We created a DotPlot to compare the expression patterns of universal and lineage-specific genes.
We placed CTRL and STIM side by side.
This allows us to visually examine how gene expression changes after stimulation.
For example, we can look at a universal gene and see whether its expression increases across all six cell populations.
We can also examine lineage-specific genes to understand whether their expression response is concentrated in a particular cell type.

**Figure 2. Universal vs. Lineage-Specific ISGs**
<img width="1448" height="716" alt="Dotplot" src="https://github.com/user-attachments/assets/72e0d18a-2320-431f-979b-aa121cf9cc57" />


*Figure 2. DotPlot comparing the expression of selected universal and lineage-specific interferon-responsive genes between CTRL and STIM conditions across six immune cell populations.*


# 8.Results

### Number of Upregulated Genes

The number of significantly upregulated genes identified in each cell population was:

| Cell Type | Upregulated Genes |
|---|---:|
| CD14+ Monocytes | 660 |
| FCGR3A+ Monocytes | 387 |
| CD4 T cells | 293 |
| B cells | 280 |
| NK cells | 171 |
| CD8 T cells | 161 |

CD14+ monocytes had the highest number of genes passing our selected criteria.

CD8 T cells had the lowest number.

This suggests that the number of genes meeting our criteria differed considerably between cell populations.

However, the number of significant genes alone does not prove that one cell type has a stronger biological response. It is also influenced by factors such as expression variability, statistical power and the selected thresholds.

### Universal ISGs

We identified **112 universal genes** that passed our criteria in all six cell populations.

Examples include:

- ADAR
- BST2
- CMPK2
- DDX58
- DDX60
- AIM2
- DHX58
- APOBEC3A

These genes represent a shared response observed across the six cell populations.

### Lineage-Specific ISGs

We identified the following numbers of lineage-specific genes:

| Cell Type | Lineage-Specific Genes |
|---|---:|
| CD14+ Monocytes | 246 |
| CD4 T cells | 43 |
| B cells | 40 |
| FCGR3A+ Monocytes | 18 |
| NK cells | 10 |
| CD8 T cells | 2 |

CD14+ monocytes had the highest number of lineage-specific genes, while CD8 T cells had the lowest.

This suggests that the patterns of genes passing our criteria were different across the cell populations.

# 9. How this Project Extends the Original Study

Our project uses the same dataset but focuses on a specific biological question.

We analysed six major cell populations separately.

We then:
- Identified upregulated genes in each population.
- Identified genes shared across all six populations.
- Identified genes that passed our criteria in only one population.
- Created a paired DotPlot to compare CTRL and STIM expression patterns.

This gives us a more focused view of shared and cell-type-specific responses to IFN-β.

# 10. Overall Conclusion

Our analysis shows that IFN-β stimulation is associated with changes in gene expression across different immune cell populations.

Some genes were upregulated across all six populations, suggesting a shared interferon response.

Other genes passed our differential expression criteria in only one population, suggesting cell-type-specific patterns of response.

CD14+ monocytes had the highest number of upregulated and lineage-specific genes under our selected criteria.

Overall, the results suggest that different immune cell populations do not respond to IFN-β in exactly the same way. They share some common responses while also showing differences in their gene expression patterns.

**An important limitation to remember:** Our cell-level `FindMarkers()` analysis treats individual cells as observations. However, cells from the same donor are not completely independent biological replicates. A more statistically rigorous follow-up would account for donor identity, for example through pseudobulk analysis.

Also, genes that pass our differential expression criteria are not automatically all confirmed ISGs. Unless we validate them against known interferon-responsive gene lists, it is more precise to call them IFN-β-upregulated differentially expressed genes.
