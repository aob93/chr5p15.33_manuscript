# MPRA Analysis

## Files

- [`scripts/run_mpra_regression.R`](scripts/run_mpra_regression.R): reproducible command-line entry point for the core MPRA workflow.
- [`notebooks/mpra_analysis_exploratory.Rmd`](notebooks/mpra_analysis_exploratory.Rmd): portable exploratory notebook that now resolves repository-relative paths and writes outputs under `results/mpra_notebook/`.

## Expected Inputs

The core script expects:

1. An oligo annotation table equivalent to `AOB.5p15.33.POOL.60K.txt`.
2. A variant annotation table equivalent to `5p15_variants.txt`.
3. A manifest directory containing one or more `*_count_paths.txt` files.

Each `*_count_paths.txt` file should contain `RNA` and `DNA` columns pointing to barcode count tables for each transfection replicate.

## Usage

Run from the repository root:

```bash
Rscript analysis/mpra/scripts/run_mpra_regression.R \
  --oligo-annotation=data/mpra/reference/AOB.5p15.33.POOL.60K.txt \
  --variant-annotation=data/mpra/reference/5p15_variants.txt \
  --count-manifest-dir=data/mpra/manifests \
  --output-dir=results/mpra
```

## Outputs

The script writes:

- `results/mpra/tables/combined_results.csv`
- `results/mpra/tables/combined_results.tsv`
- `results/mpra/tables/MPRA_results_by_cellline.xlsx`
- `results/mpra/tables/cellline_transfection_summary.tsv`
- `results/mpra/qc/MA_correlation_matrix_plot_<cell line>.pdf`
- `results/mpra/qc/rna_depth_density_plots.pdf`
- `results/mpra/sessionInfo.txt`

## Notes

- The archival notebook contains downstream analyses that depend on additional external resources not bundled here, including Chen fine-mapping tables, CRISPRi outputs, LDlink access, and motifbreakR dependencies.
- Those optional notebook sections are skipped by default. To enable them, set `MPRA_NOTEBOOK_RUN_EXTERNAL=true`; motifbreakR chunks additionally require `RUN_MOTIFBREAKR=true`.
- The original notebook included an `MP2_Fresh` exclusion with a logically unsatisfiable condition (`T1` and `T4` simultaneously). That ambiguous exclusion is not carried into the batch script.
- The batch script preserves scramble oligos during allele filtering so the scramble-based thresholds used later in the workflow remain available.
