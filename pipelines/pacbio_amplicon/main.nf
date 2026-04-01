nextflow.enable.dsl=2

params.input_glob = null
params.outdir = "results/pacbio_amplicon"
params.ref_genome = null
params.amplicon_fasta = null
params.pseudoreads_script = null
params.repeats_bed = null
params.dbsnp_amplicon_vcf = null
params.amplicon_bed = null

params.python_bin = "python3"
params.pbmm2_bin = "pbmm2"
params.pbindex_bin = "pbindex"
params.bam2fastq_bin = "bam2fastq"
params.pbaa_bin = "pbaa"
params.trgt_bin = "trgt"
params.samtools_bin = "samtools"
params.bcftools_bin = "bcftools"
params.tabix_bin = "tabix"
params.deepvariant_bin = "run_deepvariant"
params.glnexus_bin = "glnexus_cli"
params.hiphase_bin = "hiphase"

params.pbmm2_threads = 4
params.trgt_threads = 4
params.hiphase_threads = 16
params.max_trgt_depth = 500

params.min_aligned_read_length = 4700
params.max_reads_per_guide = 500
params.max_consensus_reads = 500
params.pile_size = 500
params.min_var_frequency = 0.15
params.min_cluster_read_count = 30
params.min_cluster_frequency = 0.1
params.max_amplicon_size = 7145
params.pbaa_iterations = 9

def requireParam = { name ->
    if (!params[name]) {
        exit 1, "Missing required parameter --${name}. See conf/pacbio_amplicon.example.config."
    }
}

[
    "input_glob",
    "ref_genome",
    "amplicon_fasta",
    "pseudoreads_script",
    "repeats_bed",
    "dbsnp_amplicon_vcf",
    "amplicon_bed"
].each(requireParam)

process align_fastq {
    label "process_quick_low"
    tag { sample }
    publishDir "${params.outdir}/realigned_bam/${sample}", mode: "copy"

    input:
    tuple path(bam), val(sample)

    output:
    tuple path("${sample}.aligned.bam"), path("${sample}.clean.fastq"), val(sample)

    script:
    """
    ${params.pbmm2_bin} align ${params.ref_genome} ${bam} ${sample}.aligned.bam \\
        --sort \\
        -j ${params.pbmm2_threads} \\
        --min-length ${params.min_aligned_read_length} \\
        --min-gap-comp-id-perc 0.75 \\
        -r 10000 -A 2 -B 5 -z 400 -Z 50 -o 5 -O 56 -e 4 -E 0 -L 0.1 -c 10

    ${params.pbindex_bin} ${sample}.aligned.bam
    ${params.bam2fastq_bin} -u -o ${sample}.clean ${sample}.aligned.bam
    """
}

process run_pbaa_cluster {
    label "process_quick_low"
    tag { sample }
    publishDir "${params.outdir}/pbaa/${sample}", mode: "copy"

    input:
    tuple path(fastq), val(sample)

    output:
    tuple path("${sample}_read_info.txt"),
          path("${sample}_passed_cluster_sequences.fasta"),
          path("${sample}_failed_cluster_sequences.fasta"),
          val(sample)

    script:
    """
    ${params.samtools_bin} fqidx ${fastq}

    ${params.pbaa_bin} cluster \\
        --max-reads-per-guide ${params.max_reads_per_guide} \\
        --max-consensus-reads ${params.max_consensus_reads} \\
        --pile-size ${params.pile_size} \\
        --min-var-frequency ${params.min_var_frequency} \\
        --min-cluster-read-count ${params.min_cluster_read_count} \\
        --min-cluster-frequency ${params.min_cluster_frequency} \\
        --max-amplicon-size ${params.max_amplicon_size} \\
        --iterations ${params.pbaa_iterations} \\
        -j ${params.pbmm2_threads} \\
        ${params.amplicon_fasta} ${fastq} ${sample}
    """
}

process generate_consensus_bam {
    label "process_quick_low"
    tag { sample }
    publishDir "${params.outdir}/consensus_fastq_and_bam/${sample}", mode: "copy"

    input:
    tuple path(passed_seqs), val(sample)

    output:
    tuple path("${sample}_consensus.bam"), val(sample)

    script:
    """
    awk '/^>/ {p=(\$0 ~ /cluster-0|cluster-1/)} p' ${passed_seqs} > ${sample}_passed_cluster_sequences_filtered.fasta

    ${params.python_bin} ${params.pseudoreads_script} \\
        ${sample}_passed_cluster_sequences_filtered.fasta \\
        ${sample}_consensus.fastq

    ${params.pbmm2_bin} align ${params.ref_genome} \\
        ${sample}_consensus.fastq ${sample}_consensus.bam \\
        --sort \\
        --rg '@RG\\tID:${sample}\\tSM:${sample}' \\
        -j ${params.pbmm2_threads} \\
        --preset CCS
    """
}

process run_trgt {
    label "local"
    tag { sample }
    publishDir "${params.outdir}/trgt/${sample}", mode: "copy"

    input:
    tuple path(bam), val(sample)

    output:
    tuple path("${sample}_TRGT_sorted.vcf.gz"),
          path("${sample}_TRGT_sorted.vcf.gz.tbi"),
          path("${sample}_TRGT.spanning.bam"),
          path("${sample}_spanning_sorted.bam"),
          path("${sample}_spanning_sorted.bam.bai"),
          path("${sample}_allele_VNTR1.svg"),
          path("${sample}_allele_VNTR2.svg"),
          path("${sample}_wfp_VNTR1.svg"),
          path("${sample}_wfp_VNTR2.svg"),
          val(sample)

    script:
    """
    ${params.samtools_bin} index ${bam}

    ${params.trgt_bin} genotype \\
        -g ${params.ref_genome} \\
        -r ${bam} \\
        -b ${params.repeats_bed} \\
        -o ${sample}_TRGT \\
        --sample-name ${sample} \\
        --threads ${params.trgt_threads} \\
        --max-depth ${params.max_trgt_depth}

    ${params.bcftools_bin} sort -Oz -o ${sample}_TRGT_sorted.vcf.gz ${sample}_TRGT.vcf.gz
    ${params.tabix_bin} -f ${sample}_TRGT_sorted.vcf.gz

    ${params.samtools_bin} sort -o ${sample}_spanning_sorted.bam ${sample}_TRGT.spanning.bam
    ${params.samtools_bin} index ${sample}_spanning_sorted.bam

    ${params.trgt_bin} plot \\
        --genome ${params.ref_genome} \\
        --repeats ${params.repeats_bed} \\
        --vcf ${sample}_TRGT_sorted.vcf.gz \\
        --spanning-reads ${sample}_spanning_sorted.bam \\
        --repeat-id VNTR1 \\
        --image ${sample}_allele_VNTR1.svg \\
        --max-allele-reads 25 \\
        --plot-type allele

    ${params.trgt_bin} plot \\
        --genome ${params.ref_genome} \\
        --repeats ${params.repeats_bed} \\
        --vcf ${sample}_TRGT_sorted.vcf.gz \\
        --spanning-reads ${sample}_spanning_sorted.bam \\
        --repeat-id VNTR2 \\
        --image ${sample}_allele_VNTR2.svg \\
        --max-allele-reads 25 \\
        --plot-type allele

    ${params.trgt_bin} plot \\
        --genome ${params.ref_genome} \\
        --repeats ${params.repeats_bed} \\
        --vcf ${sample}_TRGT_sorted.vcf.gz \\
        --spanning-reads ${sample}_spanning_sorted.bam \\
        --repeat-id VNTR1 \\
        --image ${sample}_wfp_VNTR1.svg \\
        --max-allele-reads 25 \\
        --plot-type waterfall

    ${params.trgt_bin} plot \\
        --genome ${params.ref_genome} \\
        --repeats ${params.repeats_bed} \\
        --vcf ${sample}_TRGT_sorted.vcf.gz \\
        --spanning-reads ${sample}_spanning_sorted.bam \\
        --repeat-id VNTR2 \\
        --image ${sample}_wfp_VNTR2.svg \\
        --max-allele-reads 25 \\
        --plot-type waterfall
    """
}

process deepvariant {
    label "process_quick_low"
    tag { sample }
    publishDir "${params.outdir}/deepvariant", mode: "copy"

    input:
    tuple path(bam), val(sample)

    output:
    tuple path("${sample}.DV.g.vcf.gz"), val(sample)

    script:
    """
    ${params.samtools_bin} index ${bam}

    ${params.deepvariant_bin} \\
        --model_type=PACBIO \\
        --ref=${params.ref_genome} \\
        --reads=${bam} \\
        --regions=${params.amplicon_bed} \\
        --output_vcf=${sample}.DV.vcf.gz \\
        --output_gvcf=${sample}.DV.g.vcf.gz \\
        --call_variants_extra_args="allow_empty_examples=true" \\
        --make_examples_extra_args="proposed_variants=${params.dbsnp_amplicon_vcf},vsc_min_count_snps=1,vsc_min_count_indels=1,vsc_min_fraction_snps=0.3,vsc_min_fraction_indels=0.3,realign_reads=false"
    """
}

process GLnexus {
    label "process_quick_low"
    tag "GLnexus"
    publishDir "${params.outdir}/deepvariant_multisample", mode: "copy"

    input:
    path dv_gvcfs

    output:
    path("multisample_genotypes_rsID_AF.vcf.gz")

    script:
    """
    mkdir -p gvcfs
    cp ${dv_gvcfs} gvcfs/

    ${params.glnexus_bin} \\
        --config DeepVariant \\
        --bed ${params.amplicon_bed} \\
        gvcfs/*.g.vcf.gz > multisample.DV.bcf

    ${params.bcftools_bin} index multisample.DV.bcf
    ${params.bcftools_bin} annotate \\
        -a ${params.dbsnp_amplicon_vcf} \\
        -c CHROM,POS,ID \\
        -Oz -o multisample_genotypes_rsID_AF.vcf.gz \\
        multisample.DV.bcf
    """
}

process run_HiPhase {
    label "process_quick"
    tag { sample }
    publishDir "${params.outdir}/phased", mode: "copy"

    input:
    tuple path(bam), val(sample), path(dv_vcf), path(trgt_vcf)

    output:
    tuple path("${sample}_DV_phased.vcf.gz"),
          path("${sample}_TRGT_phased.vcf.gz"),
          path("${sample}_DV_phased.vcf.gz.tbi"),
          path("${sample}_TRGT_phased.vcf.gz.tbi"),
          val(sample)

    script:
    """
    export RUST_BACKTRACE=full

    ${params.tabix_bin} -f ${dv_vcf}
    ${params.bcftools_bin} view -v snps -s ${sample} -Oz -o ${sample}_DV.vcf.gz ${dv_vcf}
    ${params.tabix_bin} -f ${sample}_DV.vcf.gz

    ${params.tabix_bin} -f ${trgt_vcf}
    ${params.samtools_bin} index ${bam}

    ${params.hiphase_bin} \\
        --bam ${bam} \\
        --threads ${params.hiphase_threads} \\
        --vcf ${sample}_DV.vcf.gz --output-vcf ${sample}_DV_phased.vcf.gz \\
        --vcf ${trgt_vcf} --output-vcf ${sample}_TRGT_phased.vcf.gz \\
        --reference ${params.ref_genome} \\
        --sample-name ${sample} \\
        --ignore-read-groups

    ${params.tabix_bin} -f ${sample}_DV_phased.vcf.gz
    ${params.tabix_bin} -f ${sample}_TRGT_phased.vcf.gz
    """
}

process merge_deepvariant_phased_vcf {
    label "local"
    publishDir "${params.outdir}", mode: "copy"

    input:
    path phased_deepvariant_vcfs

    output:
    path("deepvariant_phased_merged.vcf.gz")

    script:
    """
    mkdir -p sorted_vcfs

    for f in ${phased_deepvariant_vcfs}; do
        basename=\$(basename \$f .vcf.gz)
        sorted="sorted_vcfs/\${basename}.sorted.vcf.gz"
        ${params.bcftools_bin} sort \$f -Oz -o \$sorted
        ${params.bcftools_bin} index -t \$sorted
    done

    ls sorted_vcfs/*.sorted.vcf.gz > DV_vcfs.txt

    if [ ! -s DV_vcfs.txt ]; then
        echo "No phased DeepVariant VCFs found to merge" >&2
        exit 1
    fi

    ${params.bcftools_bin} merge -Oz -o deepvariant_phased_merged.vcf.gz sorted_vcfs/*.sorted.vcf.gz
    """
}

process merge_trgt_phased_vcf {
    label "local"
    publishDir "${params.outdir}", mode: "copy"

    input:
    path phased_trgt_vcfs

    output:
    path("trgt_merged_phased.vcf.gz")

    script:
    """
    mkdir -p sorted_vcfs

    for f in ${phased_trgt_vcfs}; do
        basename=\$(basename \$f .vcf.gz)
        sorted="sorted_vcfs/\${basename}.sorted.vcf.gz"
        ${params.bcftools_bin} sort \$f -Oz -o \$sorted
        ${params.bcftools_bin} index -t \$sorted
    done

    ls sorted_vcfs/*.sorted.vcf.gz > TRGT_vcfs.txt

    if [ ! -s TRGT_vcfs.txt ]; then
        echo "No phased TRGT VCFs found to merge" >&2
        exit 1
    fi

    ${params.trgt_bin} merge \\
        --force-single \\
        --vcf-list TRGT_vcfs.txt \\
        -g ${params.ref_genome} \\
        -o trgt_merged_phased.vcf.gz
    """
}

process merge_phased_snps_and_vntrs {
    label "local"
    publishDir "${params.outdir}", mode: "copy"

    input:
    tuple path(deepvariant_vcf), path(trgt_vcf)

    output:
    path("snps_and_trgt_merged_phased_sorted.vcf.gz")

    script:
    """
    ${params.tabix_bin} -f ${deepvariant_vcf}
    ${params.tabix_bin} -f ${trgt_vcf}
    ${params.bcftools_bin} concat ${trgt_vcf} ${deepvariant_vcf} -Oz -o snps_and_trgt_merged_phased.vcf.gz
    ${params.bcftools_bin} sort -Oz -o snps_and_trgt_merged_phased_sorted.vcf.gz snps_and_trgt_merged_phased.vcf.gz
    """
}

workflow {
    bam_inputs = Channel
        .fromPath(params.input_glob, checkIfExists: true)
        .map { bam_file -> tuple(bam_file, bam_file.simpleName) }

    aligned_reads = align_fastq(bam_inputs)

    pbaa_input = aligned_reads.map { tuple(it[1], it[2]) }
    pbaa_results = run_pbaa_cluster(pbaa_input)

    aligned_consensus_input = pbaa_results.map { tuple(it[1], it[3]) }
    aligned_consensus = generate_consensus_bam(aligned_consensus_input)

    trgt_results = run_trgt(aligned_consensus)
    trgt_kv = trgt_results.map { tuple(it[9], it[0]) }

    dv_output = deepvariant(aligned_consensus)
    dv_gvcf_list = dv_output.map { it[0] }.collect()
    dv_joint_vcf = GLnexus(dv_gvcf_list)

    bam_kv = aligned_consensus.map { tuple(it[1], it[0]) }
    bam_trgt_joined = bam_kv.join(trgt_kv)

    hiphase_inputs = bam_trgt_joined
        .combine(dv_joint_vcf)
        .map { tuple(it[1], it[0], it[3], it[2]) }

    hiphase_results = run_HiPhase(hiphase_inputs)

    phased_deepvariant_vcfs = hiphase_results.map { it[0] }.collect()
    merged_deepvariant_phased_vcf = merge_deepvariant_phased_vcf(phased_deepvariant_vcfs)

    phased_trgt_vcfs = hiphase_results.map { it[1] }.collect()
    merged_trgt_phased_vcf = merge_trgt_phased_vcf(phased_trgt_vcfs)

    merging_input = merged_deepvariant_phased_vcf.combine(merged_trgt_phased_vcf)
    merge_phased_snps_and_vntrs(merging_input)
}
