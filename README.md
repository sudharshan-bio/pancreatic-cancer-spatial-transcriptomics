# Spatial transcriptomics of pancreatic cancer

**Do regions rich in extracellular matrix genes sit next to epithelial or immune signals?** This Python analysis compares two human pancreatic ductal adenocarcinoma (PDAC) sections from [GSE111672](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111672). It uses a matched single-cell library from each tumor to explore the tissue signals.

**Main finding.** In tumor B, spots with higher matrix scores tended to have less epithelial signal in neighboring spots. The association persisted after accounting for sequencing depth. Tumor A showed little evidence of that pattern after adjustment. The two specimens give different answers, so pooling their spots would be misleading.

[View the analysis notebook](Project3.ipynb) · [Read the research brief](PDAC_spatial_report.pdf) · [Explore the results](results/)

![Spatial distribution of four gene panels in two pancreatic tumors](results/maps.png)

Each square is a capture spot containing a mixture of cells. Rows correspond to separate tissue sections. Yellow indicates higher mean log-normalized expression within a panel. Color scales vary by map. Coordinates come from the original spatial array, without histology registration.

## What changed after adjusting for depth?

| Tumor | Focal panel | Neighbor panel | Spearman ρ | Partial ρ | Partial ρ including diagonals |
|---|---|---|---:|---:|---:|
| A | Matrix | Epithelial | 0.222 | 0.031 | 0.032 |
| B | Matrix | Epithelial | −0.344 | −0.496 | −0.483 |
| A | Matrix | Myeloid | 0.333 | 0.016 | −0.045 |
| B | Matrix | Myeloid | 0.119 | 0.104 | 0.080 |

A positive matrix–myeloid association in A nearly disappeared after adjustment. This illustrates how differences in the number of transcripts detected can affect interpretation. See [A](results/A_depth.csv) and [B](results/B_depth.csv) for unrounded estimates and lymphoid comparisons.

## Run locally

Tested with Python 3.12 on Linux. On macOS or Linux with Bash and curl, open a terminal in the extracted repository and run the following commands.

~~~bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
bash run.sh
python validate.py
~~~

The scripts download public inputs into the ignored data folder, verify SHA-256 checksums, and regenerate results. A checksum mismatch should prompt a review of the upstream file before updating the manifest. For Google Colab, upload Project3.ipynb and follow its first cell. No account credentials or private data are needed. GitHub displays the saved notebook without running it.

## Data and quality control

| Tumor | Spatial section | Spots retained | Single-cell library | Cells retained |
|---|---|---:|---|---:|
| A | GSM3036911 | 423 of 428 | GSM3036909 | 633 of 2,000 |
| B | GSM3405534 | 224 of 224 | GSM3405531 | 1,021 of 2,000 |

One ST1 section and one inDrop library per specimen were chosen to keep the example tractable. The original spatial platform predates Visium. Other libraries in the study were not analyzed. Ambiguous duplicate and date-like gene labels such as 1-Mar were removed before normalization. Spots needed 150 detected genes and cells needed 200. These exploratory cutoffs remove many low-complexity cells, especially in A, potentially changing the reference composition.

## Methods and decisions

1. **Expression maps.** Scale each observation to 10,000 counts, apply log1p and average six markers per panel. Panel definitions are in [analysis.py](analysis.py). Matrix genes include COL1A1, COL1A2, COL3A1, DCN, LUM and COL6A1. Epithelial markers can also occur in normal ducts.
2. **Single-cell reference.** Assign a provisional label using the highest panel score with at least two detected markers in that panel. Pool counts for groups with at least five cells. Fit nonnegative least squares on shared panel genes using normalized pseudobulk profiles. Weights are exploratory and uncalibrated. Tumor A had only two qualifying matrix cells so its reference omits this group. Primary comparisons use direct scores in both sections. The reference and scores share markers and cannot validate one another independently.
3. **Spatial neighborhoods.** Connect immediate horizontal and vertical grid neighbors and average their signals. One isolated spot in A drops out. Compute rank correlations over 422 and 224 focal spots. Regress both ranks on ranked focal and mean neighboring library sizes and correlate the residuals. Repeat with diagonal neighbors. Spatial dependence makes conventional independent-spot tests inappropriate.
4. **Exploratory structure.** Use the 1,000 highest-variance log-expression genes per section, 20 principal components, four illustrative K-means groups and UMAP. Colors represent local clusters with no correspondence assumed between tumors.
5. **Spatial genes and pathways.** For genes detected in at least 10% of connected spots, calculate Moran’s I with row-normalized weights. Use 999 coordinate-label permutations, one-sided empirical p-values and Benjamini–Hochberg correction per section. Test the top 100 ranked genes against 50 Hallmark sets with a hypergeometric test using eligible genes as background and separate multiple-testing correction. These screens use unadjusted log-normalized expression and are vulnerable to depth and tissue composition effects.
6. **Candidate interactions.** [followup.py](followup.py) compares adjacent expression of CXCL12–CXCR4, TGFB1–TGFBR2 and MIF–CD74. Blank values indicate fewer than ten positive spots for at least one gene. Neighboring transcripts alone cannot demonstrate signaling.

![UMAP of spatial capture spots colored by within-section cluster](results/umap.png)

## Interpretation and next steps

The highest-ranked Hallmark overlap was epithelial–mesenchymal transition in A (20 of 100 genes) and coagulation in B (12 of 100). Matrix-producing cells can contribute to the first signature. The result does not demonstrate a transition in malignant cells. Neither treatment outcomes nor response labels were analyzed. A follow-up could test the matrix–epithelial relationship in independent specimens with pathologist-defined regions and patient-level treatment outcomes.

## Sources and reproducibility

- Moncada et al. (2020). [Integrating microarray-based spatial transcriptomics and single-cell RNA-seq reveals tissue architecture in pancreatic ductal adenocarcinomas](https://doi.org/10.1038/s41587-019-0392-8). Nature Biotechnology.
- [NCBI GEO GSE111672](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111672) provides count matrices. [Input filenames](inputs.txt) and [checksums](checksums) identify the files.
- [MSigDB Hallmark 2020 via Enrichr](https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=MSigDB_Hallmark_2020) supplies the pathway sets. [Liberzon et al.](https://doi.org/10.1016/j.cels.2015.12.004) describe the collection.

This portfolio analysis used AI assistance for implementation, execution and documentation. The original investigators generated the data. Source datasets are downloaded separately.
