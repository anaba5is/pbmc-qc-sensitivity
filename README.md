# Single-cell QC threshold sensitivity

How much does the choice of quality-control thresholds change which barcodes are retained? This analysis compares nine combinations of detected-gene and mitochondrial UMI cutoffs on the same 10x Genomics PBMC3K count matrix. [Public dataset](https://www.10xgenomics.com/datasets/3-k-pbm-cs-from-a-healthy-donor-1-standard-1-1-0)

![Four panels showing prefilter UMI counts, detected genes, mitochondrial UMI percentages, and retention across nine QC policies](results/pbmc-qc-sensitivity.png)

**Figure 1. Cell-level QC and retained barcodes.** A-C show the input distributions for total unique molecular identifier (UMI) counts, detected genes, and the percentage of each barcode’s UMIs assigned to mitochondrial genes. Each panel uses barcodes called by Cell Ranger from one healthy donor. D reports the fraction of the 2,700 input barcodes retained by each policy. Each policy requires at least 200 detected genes and a positive UMI count. A barcode fails if it reaches either upper cutoff. The outlined reference policy retained **2,638 of 2,700 barcodes (97.70%)**.

At a fixed cutoff of 2,500 detected genes, raising the mitochondrial cutoff from 3% to 10% retained 432 additional barcodes. At a fixed mitochondrial cutoff of 5%, raising the detected-gene cutoff from 2,000 to 3,000 retained seven additional barcodes. The mitochondrial cutoff accounted for the larger change across the settings tested on this matrix.

[Retention and exclusion counts](results/pbmc-qc-sensitivity-retention.csv) · [Binned input distributions](results/pbmc-qc-sensitivity-distributions.csv) · [Figure data and methods](DATA_PROVENANCE.md)

## Reproduce

Use Python 3.11 or later to regenerate the two CSV files from the public count matrix. The first run downloads the archive and verifies its SHA-256 checksum.

```sh
python3 pbmc_qc.py
```

Use base R to redraw Figure 1 from the saved CSV files. This step can run on its own with the files in `results/`.

```sh
Rscript pbmc-qc-sensitivity.R
```

The analysis and plotting commands use the Python and R standard libraries. To regenerate the tables from an archive you already downloaded, pass `--archive /path/to/pbmc3k_filtered_gene_bc_matrices.tar.gz`. Run the offline checks with `python3 -m unittest discover -s tests -v`. [Upstream archive](https://s3-us-west-2.amazonaws.com/10x.files/samples/cell/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz)

## Scope

These results describe a second filtering pass within one healthy donor’s Cell Ranger-filtered matrix. Exceeding a threshold is a QC flag. Cell viability, multiplet status, and whether these cutoffs transfer to a new sample would require additional evidence.
