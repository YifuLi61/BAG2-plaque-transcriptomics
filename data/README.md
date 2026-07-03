# Data

Raw data are downloaded from public repositories by the analysis scripts.

Public datasets used in the Figure 1 DEG workflow:

- GSE28829
- GSE43292
- GSE100927
- GSE159677
- GSE260657

Large downloaded files and processed expression matrices are not intended to be committed to GitHub.

For GSEA, download the MSigDB C5 GMT file and place it here:

```text
data/msigdb/c5.all.v7.0.entrez.gmt
```

MSigDB GMT files are not committed to this repository.

For CIBERSORT, the repository includes the precomputed fraction table used for the submitted immune-infiltration figures:

- `CIBERSORT-Results.txt`

The script can also rerun CIBERSORT locally if the official `CIBERSORT.R` plus `LM22.txt` files are provided under `data/cibersort/`. The official CIBERSORT script and LM22 signature file should not be committed to the public repository. The ssGSEA marker table from Additional file 2 is stored in `data/immune_markers/CellMarker_ssGSEA.csv`.


For the GSE159677 single-cell overview script, arrange the 10X files as:

```text
data/raw/GSE159677/GSM4837523/matrix.mtx.gz
data/raw/GSE159677/GSM4837523/features.tsv.gz
data/raw/GSE159677/GSM4837523/barcodes.tsv.gz
...
data/raw/GSE159677/GSM4837528/matrix.mtx.gz
data/raw/GSE159677/GSM4837528/features.tsv.gz
data/raw/GSE159677/GSM4837528/barcodes.tsv.gz
```

The script also recognizes the original local project paths when run from the GitHub repository root, but public uploads should not include raw 10X matrices.

For the GSE260657 Smart-seq2 validation workflow, place the GEO raw archive here:

```text
data/raw/GSE260657/GSE260657_RAW.tar
```

The cleaned script extracts the expected `GSM8121894` to `GSM8121908` text matrices into `data/raw/GSE260657/raw_txt/` when run locally. The archive and extracted raw matrices should not be committed to GitHub.

For the MR workflow, place the BAG2 tibial artery eQTL query file here:

```text
data/mr/BAG2_ArteryTibial_fromBESD_query1.txt
```

For SMR/HEIDI and coloc support summaries, place precomputed outputs under:

```text
data/mr/smr/
data/mr/coloc/
```

Large GTEx BESD archives, 1000 Genomes PLINK files, OpenGWAS cache tables, SMR binaries, and PLINK binaries should not be committed to GitHub.
