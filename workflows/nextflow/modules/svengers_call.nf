process SVENGERS_CALL {
    tag "$sample"
    publishDir path: { "${params.outdir}/samples/${sample}" }, mode: params.publish_mode, overwrite: true, failOnError: false

    input:
    tuple val(sample), val(cram), val(depth_bg), val(vaf_bg), val(allmq_bg)

    output:
    tuple val(sample),
          path("${sample}.svengers.vcf.gz"),
          path("${sample}.svengers.vcf.gz.tbi"),
          path("${sample}.evidence.zarr"), emit: calls

    script:
    def cram_arg = cram ? "--cram '${cram}'" : ""
    def dbg_arg = depth_bg ? "--depth-bedgraph '${depth_bg}'" : ""
    def vbg_arg = vaf_bg ? "--vaf-bedgraph '${vaf_bg}'" : ""
    // the all-MAPQ depth bedgraph goes with the depth bedgraph (fast path)
    def abg_arg = (allmq_bg && depth_bg) ? "--depth-allmq-bedgraph '${allmq_bg}'" : ""
    def pon_arg = params.pon ? "--pon '${params.pon}'" : ""
    def contig_list = params.contigs instanceof List
        ? params.contigs
        : params.contigs.toString().tokenize(',')
    def contig_args = params.contigs ? contig_list.collect { "--contig ${it.trim()}" }.join(' ') : ""
    """
    ${params.svengers_bin} call \\
        --sample ${sample} \\
        --out-dir . \\
        --config ${params.svengers_config} \\
        --resources ${params.resources_dir} \\
        --threads ${task.cpus} \\
        ${cram_arg} ${dbg_arg} ${abg_arg} ${vbg_arg} ${pon_arg} ${contig_args}
    """
}
