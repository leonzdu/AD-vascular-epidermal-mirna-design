# Single-cell analysis and miRNA design for atopic dermatitis

An investigation of a potential vascular–epidermal cell-state transition in atopic dermatitis, combining single-cell transcriptomics, trajectory inference, and generative deep learning to identify endogenous regulators and design synthetic microRNA candidates.

**Accepted for presentation at the IEEE MIT Undergraduate Research Technology Conference (URTC), with an invitation to present as a high school sophomore.**

**Leon Du · Research Student · June–August 2025**

**Harvard Undergraduate OpenBio Laboratory, Student Research Institute**

Mentored by **Alison Ke**, Department of Computational Biology, Cornell University.

Selected as one of **118 research students from more than 2,000 applicants worldwide** for the OpenBio Student Research Institute.

## Overview

Atopic dermatitis involves coordinated changes in the skin barrier, immune environment, and vasculature. This project investigated whether single-cell expression patterns could reveal a connection between vascular endothelial and epidermal cell states—and whether that connection could guide the identification of microRNA regulators.

The research integrated an atlas of approximately 40,000 skin cells with differential-expression analysis, pseudotime reconstruction, curated miRNA–mRNA interactions, and a variational autoencoder. The resulting workflow connects a biological hypothesis to a ranked set of RNA candidates for further investigation.

The central contribution is a computational framework that moves from cell-state discovery to candidate regulator design: identify the relevant populations, characterize their expression differences, retrieve known regulatory interactions, and prioritize generated sequences using sequence quality, predicted structural stability, and target-seed complementarity.

## Results

### Cell-state structure and a candidate vascular–epidermal transition

The single-cell analysis resolved nine annotated cell categories, including vascular endothelial cells, keratinocytes, lymphatic endothelial cells, pericytes, fibroblasts, macrophages, T cells, sweat-gland cells, and an additional category for other cells. Harmony integration and UMAP visualization provided the embedding used to examine these populations.

Slingshot trajectory inference revealed an expression-state relationship connecting vascular endothelial and keratinocyte populations. This supplied transcriptomic evidence for a candidate novel vascular–epidermal transition and a focused hypothesis about vascular involvement in epidermal dysfunction.

![UMAP with cell-type annotations](figures/umap.png)

![Pseudotime trajectory](figures/pseudotime.png)

### Differential expression and endogenous miRNA regulators

The archived differential-expression table contains **27,781 gene-by-cell-type results across nine categories**, comparing atopic dermatitis with healthy skin using MAST. The poster heatmaps show the **25 most strongly upregulated significant genes** selected for vascular endothelial cells and keratinocytes, using adjusted *p* < 0.05 and log₂ fold change > 1. Expression is summarized by sample for the heatmaps.

Queries against validated interaction records through multiMiR identified **let-7 family members and miR-34a-5p** as candidate regulators of the selected gene sets, linking the trajectory analysis to previously reported miRNA–mRNA interactions.

![VEC and keratinocyte differential-expression heatmaps](figures/heatmaps.png)

### Generative miRNA design and candidate prioritization

A convolutional variational autoencoder learns from human pre-miRNA sequences and samples synthetic precursor sequences from a 16-dimensional latent space. The model uses 64-dimensional nucleotide embeddings and 120-position padded precursor representations, with a reconstruction objective regularized by a KL-divergence term.

The generation workflow is configured to sample **20,000 precursor candidates**. A quality-control pipeline ranks candidates for therapeutic follow-up using RNA sequence validity, a 20–23-nucleotide mature-sequence window, predicted precursor stability using RNAfold, and complementary 7-nucleotide seed matches in target-gene 3′UTRs. The mature sequence is a fixed precursor window rather than an experimentally established processing product.

The archived export contains **20 distinct mature candidate sequences**. Representative entries are:

| Mature candidate | Predicted precursor MFE, kcal/mol | Saved predicted UTR matches |
|---|---:|---:|
| `GGGGAGGGGCGCGGCGCCGC` | −97.6 | 282 |
| `CGGGCUGGCGGGGCGCCCCG` | −105.1 | 272 |
| `GCCCUCCCCCGGGGGGCGCC` | −102.6 | 265 |

The supplied human precursor FASTA contains **514 records**. UTR-match counts measure sequence-based predictions in the archived target collection; they are not counts of experimentally confirmed targets or necessarily distinct genes. The work identifies candidates for follow-up rather than demonstrating therapeutic efficacy. Establishing a biological lineage transition and testing candidate processing, specificity, and activity require experimental validation.

## Repository

| Path | Contents |
|---|---|
| `analysis.R` | Expression-data download, preprocessing, integration, annotations, MAST analysis, heatmaps, Slingshot trajectories, and validated-interaction queries |
| `mirna.R` | VAE training or checkpoint loading, candidate generation, RNAfold filtering, and UTR seed scoring |
| `data/hsa-pre.fas` | Human precursor sequences used by the model workflow |
| `models/vae_state_dict.pt` | Archived R torch checkpoint |
| `results/all_celltypes_DEG.csv` | Archived differential-expression results |
| `results/top20_transition_targeting_miRNAs.csv` | Archived ranked candidate export |
| `figures/` | The three research-poster result figures |

The scripts consolidate the research workflow. The figures, tables, and checkpoint are preserved project outputs; newly generated results are written to `outputs/`.

## Data

The expression data are publicly available as [GSE147424](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE147424). The GEO series includes 17 sample records: nine atopic-dermatitis samples, including lesional and non-lesional skin, and eight healthy-skin samples. These are sample counts, not counts of independent patients.

`analysis.R` downloads the supplementary archive into `data/expression/` when the complete sample set is absent. This includes **GSM4430466**, the healthy sample missing from the original local archive. The downloaded matrices are GEO's published processed expression measurements, not raw sequencing reads; the historical workflow applies its preprocessing to these supplied matrices. Raw-read reprocessing is a separate analysis.

Large public expression files and generated analysis objects are excluded from version control.

## Run

Use R with Seurat v5, the R torch backend, and ViennaRNA's `RNAfold` executable available on `PATH`. Install the R dependencies from an R session:

```r
install.packages(c(
  "Seurat", "harmony", "data.table", "dplyr", "ggplot2",
  "pheatmap", "torch", "coro", "BiocManager"
))
BiocManager::install(c(
  "GEOquery", "MAST", "SingleCellExperiment", "slingshot",
  "multiMiR", "Biostrings", "biomaRt"
))
torch::install_torch()
```

Run the single-cell analysis from the repository root:

```bash
Rscript analysis.R
```

Generate and score candidates using the archived checkpoint and either newly generated or archived differential-expression results:

```bash
Rscript mirna.R
```

To train a new model on the supplied precursor set before generating candidates:

```bash
Rscript mirna.R --train
```

The checkpoint uses **R torch serialization**. Load it through R torch rather than Python's `torch.load`.

The analysis requires internet access for GEO, multiMiR, and Ensembl. The cell-type assignments retain the original cluster mapping and should be reviewed against marker expression when changing the sample set or software versions. Database updates, model sampling, and the absence of a frozen original analysis environment can change rerun values relative to the archived outputs.

## Research background

This project was conducted from **June through August 2025** through the [Harvard Undergraduate OpenBio Laboratory Student Research Institute](https://soco.college.harvard.edu/00003/2025/), under Alison Ke's mentorship. Leon Du developed the single-cell analysis, investigated the candidate transition, implemented the variational autoencoder, and assembled the candidate-quality and ranking workflow.

The research was **accepted for presentation at the IEEE MIT Undergraduate Research Technology Conference**, and Leon was invited to present the work as a high school sophomore.

Research poster title: *Transcriptomic Evidence of a Novel Vascular-Epidermal Cell-State Transition in Atopic Dermatitis Guides Discovery of Endogenous and Deep Learning-Designed microRNA Regulators for RNA-Based Therapy*.

## References

- [GSE147424: single-cell transcriptome analysis of human skin](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE147424)
- [Original dataset publication, PMID 32035984](https://pubmed.ncbi.nlm.nih.gov/32035984/)
- [Harvard Undergraduate OpenBio Laboratory: 2025 cohort](https://soco.college.harvard.edu/00003/2025/)
- [IEEE MIT Undergraduate Research Technology Conference](https://urtc.mit.edu/)
