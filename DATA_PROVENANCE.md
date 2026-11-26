# Figure data

## Source

10x Genomics, *3k PBMCs from a Healthy Donor*, Cell Ranger 1.1.0, May 26, 2016. The filtered `hg19` matrix contains 32,738 features and 2,700 called barcodes from one donor. The underlying data are available under CC BY 4.0. This repository contains derived counts and a figure. [Dataset](https://www.10xgenomics.com/datasets/3-k-pbm-cs-from-a-healthy-donor-1-standard-1-1-0) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

`pbmc3k_filtered_gene_bc_matrices.tar.gz` SHA-256

```text
847d6ebd9a1ec9a768f2be7e40ca42cbfe75ebeb6d76a4c24167041699dc28b5
```

The archive fingerprint matches the checksum published in the Scanpy tutorial. The local reproduction used the checked upstream archive distributed through the 10x S3 link. [Published checksum](https://scanpy.readthedocs.io/en/latest/tutorials/experimental/pearson_residuals.html)

## Analysis

- [pbmc_qc.py](pbmc_qc.py) reads the archived Matrix Market count table and gene symbols. For each barcode, it counts genes with positive counts, sums UMIs across all features, and divides UMIs for symbols beginning with `MT-` by the total UMI count for the mitochondrial proportion. It computes these metrics once on the full filtered matrix.
- The nine policies cross upper detected-gene cutoffs of 2,000, 2,500, and 3,000 with upper mitochondrial UMI cutoffs of 3%, 5%, and 10%. The lower gene cutoff is inclusive. The upper cutoffs are exclusive. The fractions in the [retention table](results/pbmc-qc-sensitivity-retention.csv) all use the same 2,700-barcode denominator. Counts per exclusion criterion can overlap. `excluded_any` and `failed_multiple` count distinct barcodes.
- The 2,500-gene and 5% mitochondrial cutoffs come from the legacy Scanpy example. Its preprocessing removes features detected in fewer than three cells before calculating some QC metrics. This analysis keeps the input features fixed across all policies to isolate the effect of changing cutoffs. [Scanpy reference workflow](https://scanpy.readthedocs.io/en/stable/tutorials/basics/clustering-2017.html)

## Figure and checks

| Panels | Saved input | What is plotted |
| --- | --- | --- |
| A-C | [Distribution table](results/pbmc-qc-sensitivity-distributions.csv) | Barcodes per bin before this QC pass. Bins include their lower edge and exclude their upper edge. Total UMI bins have a width of 0.25 on a log2 scale. The other bins cover 100 detected genes or 0.5 mitochondrial percentage points. |
| D | [Retention table](results/pbmc-qc-sensitivity-retention.csv) | Retained count and percentage at each cutoff combination. Darker cells represent higher retention within the comparison. |

[pbmc-qc-sensitivity.R](pbmc-qc-sensitivity.R) draws the panels from these aggregate tables. The figure can be redrawn without fetching the source, while regenerating the tables requires the checked upstream archive.

An independent calculation in R with Matrix matched the input denominator, retained and excluded totals, criterion-specific counts, and overlapping exclusions for all nine policies. Synthetic tests check sparse aggregation and threshold equality.
