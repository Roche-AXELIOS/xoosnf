process VG_HAPLOTYPES_CHRM_WRAPPING {
    conda false
    container 'quay.io/vgteam/vg:v1.77.0'
    // vg 1.77 ships Rust coreutils, whose date emits nanoseconds for %3N;
    // Nextflow 25.10.4 expects milliseconds while collecting task metrics.
    containerOptions {
        def date_shim = "${workflow.projectDir}/modules/local/vg/haplotypes_chrm_wrapping/bin/date"
        workflow.containerEngine == 'docker' ? "-v ${date_shim}:/usr/local/bin/date:ro" : "-B ${date_shim}:/usr/local/bin/date:ro"
    }

    tag "${meta.id}"

    label 'process_high'
    label 'process_high_memory'

    input:
    tuple val(meta), path(kmer_dict)
    tuple val(meta2), path(giraffe_index_dir)

    output:
    tuple val(meta), path("${meta.id}_personalized_graph.gbz"), emit: graphs
    tuple val("${task.process}"), val('vg'), eval("vg version | head -1 | sed 's/vg version //'"), emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    REFERENCE_PREFIX=`find -L ${giraffe_index_dir} -name "*.gbz" | head -1 | xargs basename | sed 's/\\.gbz\$//'`

    GBZ_V77=\$(mktemp --suffix=.gbz tmp.XXXXXX)
    vg haplotypes \\
        -t ${task.cpus} \\
        ${args} \\
        -i ${giraffe_index_dir}/\$REFERENCE_PREFIX.hapl \\
        -k ${kmer_dict} \\
        -g \$GBZ_V77 \\
        --high-cov-contig '${params.giraffe_mitochondrial_bam_post_process_chrm_name}' --wrap '${params.giraffe_mitochondrial_bam_post_process_chrm_name}' \\
        ${giraffe_index_dir}/\$REFERENCE_PREFIX.gbz
    vg gbwt \\
        -g ${meta.id}_personalized_graph.gbz \\
        --gbz-version 1 \\
        -Z \$GBZ_V77
    rm \$GBZ_V77
    """

    stub:
    """
    touch '${meta.id}_personalized_graph.gbz'
    """
}
