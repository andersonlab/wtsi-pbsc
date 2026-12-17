// Step 1 of the BAM split: only sinto, in the public BioContainers image (sinto + pysam,
// no samtools). Writes one BAM per barcode group (<pool>_donorN) into sinto_out/.
process SINTO_FILTERBARCODES {
    label 'split_bam_sinto'
    container 'docker://quay.io/biocontainers/sinto@sha256:2036bb97767d81ab38217d51f020f11de518d80222b876a71f0d7cf5dfc00714'

    input:
    tuple val(pool_id), path(bam), path(bai), path(barcode_list)

    output:
    tuple val(pool_id), path("sinto_out/*.bam"), emit: split_bams
    path "versions.yml", emit: versions

    script:
    """
    sinto filterbarcodes -b ${bam} -c ${barcode_list} -p ${task.cpus} --outdir sinto_out

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        sinto: \$(sinto --version)
    END_VERSIONS
    """
}

// Step 2 of the BAM split: rewrite CB tags and read names, split supplementary /
// non-supplementary alignments and index. Needs samtools and GNU awk (lori-general).
process RETAG_SPLIT_BAM {
    label 'split_bam_sinto'
    container 'docker://omarelgarwany/lori-general:2'

    input:
    tuple val(pool_id), path(sinto_bams, stageAs: "sinto_out/*"), path(barcode_list)

    output:
    tuple val(pool_id), path("split_bam/*.bam"), emit: donor_bams
    tuple val(pool_id), path("split_bam/supplementary/*.supplementary.bam"), emit: donor_supplementary_bams
    tuple val(pool_id), path("split_bam/nosupplementary/*.nosupplementary.bam"), emit: donor_nosupplementary_bams
    path "versions.yml", emit: versions

    script:
    """
    all_barcode_groups=\$(zcat ${barcode_list} | cut -f 2 | sort | uniq)
    mkdir -p split_bam/supplementary split_bam/nosupplementary
    for barcode_group in \${all_barcode_groups}; do

        # barcode_group is <pool>_donorN. CB tags and read names already end in _<pool> (added by
        # DEDUP_READS), so -r replaces that suffix instead of stacking it: BC_<pool> -> BC_<pool>_donorN.
        # A bare BC (e.g. user-supplied BAMs) also becomes BC_<pool>_donorN.
        bash ${baseDir}/scripts/append_to_tag.sh -i sinto_out/\${barcode_group}.bam -t CB:Z -s \${barcode_group} -r ${pool_id} -O sam | bash ${baseDir}/scripts/append_to_readname.sh -s \${barcode_group} -r ${pool_id} -O bam -o split_bam/\${barcode_group}.bam -n

        samtools index -@ ${task.cpus} split_bam/\${barcode_group}.bam

        samtools view -@ ${task.cpus} -h -f 2048 -bo split_bam/supplementary/\${barcode_group}.supplementary.bam split_bam/\${barcode_group}.bam
        samtools index -@ ${task.cpus} split_bam/supplementary/\${barcode_group}.supplementary.bam
        samtools view -@ ${task.cpus} -h -F 2048 -bo split_bam/nosupplementary/\${barcode_group}.nosupplementary.bam split_bam/\${barcode_group}.bam
        samtools index -@ ${task.cpus} split_bam/nosupplementary/\${barcode_group}.nosupplementary.bam

    done
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | head -n 1)
    END_VERSIONS
    """
}


process INDEX_SPLIT_BAM {
    label 'index_bam'
    container 'docker://omarelgarwany/lori-deconv:2'
    publishDir  path: "${params.results_output}deconvolution/bam/",
          pattern: "*.bam",
          mode: 'copy',
          overwrite: "true"
    publishDir  path: "${params.results_output}deconvolution/bam/",
          pattern: "*.bai",
          mode: 'copy',
          overwrite: "true"

    input:
    tuple val(id), path(bam)

    output:
    tuple val(id), path(bam), path("${bam}.bai"), emit: donor_bams
    path "versions.yml", emit: versions

    script:
    """
    samtools index -@ ${task.cpus} ${bam}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | head -n 1)
    END_VERSIONS
    """
}


