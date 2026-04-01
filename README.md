# chr5p15.33 Manuscript Code

This repository contains two manuscript workflows:

1. MPRA analysis for barcode-level RNA/DNA quantification, QC, and allelic regression across multiple cell lines.
2. A Nextflow workflow for PacBio amplicon SNP/VNTR genotyping and phasing.

## Layout

```text
analysis/mpra/
  notebooks/
  scripts/
pipelines/pacbio_amplicon/
conf/
envs/
data/
results/
```

## Entry Points

The reproducible MPRA entry point is [`analysis/mpra/scripts/run_mpra_regression.R`](analysis/mpra/scripts/run_mpra_regression.R). The original notebook is preserved at [`analysis/mpra/notebooks/mpra_analysis_exploratory.Rmd`](analysis/mpra/notebooks/mpra_analysis_exploratory.Rmd).

The PacBio workflow entry point is [`pipelines/pacbio_amplicon/main.nf`](pipelines/pacbio_amplicon/main.nf). An example run config is provided at [`conf/pacbio_amplicon.example.config`](conf/pacbio_amplicon.example.config).

Additional workflow-specific instructions live in [`analysis/mpra/README.md`](analysis/mpra/README.md) and [`pipelines/pacbio_amplicon/README.md`](pipelines/pacbio_amplicon/README.md).

## Notes

- `data/` is intentionally empty and should hold local input data or symlinks to staged datasets.
- `results/` is ignored by git and is the default output location for both workflows.
- The PacBio workflow still requires external reference assets and a helper script for pseudoread generation that are not present in this directory.
