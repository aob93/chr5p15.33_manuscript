# PacBio Amplicon Genotyping and Phasing Pipeline

## Entry Point

Use [`main.nf`](main.nf) with the top-level [`nextflow.config`](../../nextflow.config) and a run-specific config such as [`conf/pacbio_amplicon.example.config`](../../conf/pacbio_amplicon.example.config).

## Required Inputs

- PacBio BAMs matching `params.input_glob`
- Reference genome FASTA
- Amplicon FASTA
- Repeat BED for TRGT
- dbSNP VCF for the amplicon interval
- BED file covering the amplicon interval
- A helper script to generate pseudoreads from clustered consensus FASTA sequences

## Required Software

The pipeline expects the following executables either on `PATH` or supplied via config:

- `pbmm2`
- `pbindex`
- `bam2fastq`
- `pbaa`
- `trgt`
- `samtools`
- `bcftools`
- `tabix`
- `run_deepvariant`
- `glnexus_cli`
- `hiphase`
- `python3`

## Example

```bash
nextflow run pipelines/pacbio_amplicon/main.nf \
  -c conf/pacbio_amplicon.example.config
```

## Outputs

By default the pipeline writes to `results/pacbio_amplicon/`, including:

- realigned BAMs and cleaned FASTQs
- pbAA cluster outputs
- consensus BAMs
- per-sample TRGT genotypes and plots
- DeepVariant gVCFs and a joint VCF
- per-sample phased SNP/TRGT VCFs
- merged phased SNP/VNTR VCFs

## Notes

- The original pipeline contained machine-specific absolute paths and hard-coded binary locations; these have been replaced with config parameters.
