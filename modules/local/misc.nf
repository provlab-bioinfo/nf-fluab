process MASHFILTER {
    tag "${meta.id}"
    label 'process_low'

    conda "conda-forge::biopython=1.84"
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/biopython%3A1.84'
        : 'biocontainers/biopython:1.84'}"

    input:
    tuple val(meta), path(screen_file)

    output:
    tuple val(meta), path("*keep_best.screen"), emit: screen
    tuple val(meta), path("*keep_best.log"), emit: log
    //tuple val(meta), path("*.csv"), emit: csv
    tuple val("${task.process}"), val('python'), eval('python --version 2>&1 | sed -e "s/Python //g"'), emit: versions_python, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    filter_mash.py -i ${screen_file} -o ${prefix}-keep_best.screen ${args} >& ${prefix}-keep_best.log

    """

    stub:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    // TODO nf-core: A stub section should mimic the execution of the original module as best as possible
    //               Have a look at the following examples:
    //               Simple example: https://github.com/nf-core/modules/blob/818474a292b4860ae8ff88e149fbcda68814114d/modules/nf-core/bcftools/annotate/main.nf#L47-L63
    //               Complex example: https://github.com/nf-core/modules/blob/818474a292b4860ae8ff88e149fbcda68814114d/modules/nf-core/bedtools/split/main.nf#L38-L54
    """
    touch ${prefix}-keep_best.screen

    """
}

process SEQKIT_STATS_SUMMARY {
    tag "${meta.id}"

    label 'process_low'

    conda "conda-forge::python=3.12"
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/python%3A3.12'
        : 'quay.io/biocontainers/python:3.12'}"

    input:
    tuple val(meta), path(stats)

    output:
    tuple val(meta), path("*_summary.tsv"), emit: summary
    tuple val("${task.process}"), val('python'), eval('python --version 2>&1 | sed -e "s/Python //g"'), emit: versions_python, topic: versions

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    seqstats_summary.py \\
        --input ${stats} \\
        --output ${prefix}_summary.tsv
    """
}
process CREATE_SUMMARY_REPORT {
    tag "summary_report"
    label 'process_low'

    conda "conda-forge::python=3.12"
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/python:3.12'
        : 'biocontainers/python:3.12'}"

    input:
    tuple val(meta), path(all_consensus_fasta)
    path all_consensus_report
    path nextclade_report
    val flu_db_ver

    output:
    path ("${prefix}.csv"), emit: summary_report
    tuple val("${task.process}"), val('python'), eval('python --version 2>&1 | sed -e "s/Python //g"'), emit: versions_python, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "summary_report"

    """
    create_summary_report.py \\
        --fasta ${all_consensus_fasta} \\
        --consensus-report ${all_consensus_report} \\
        --nextclade-report ${nextclade_report} \\
        --flu-db-ver '${flu_db_ver}' \\
        --nf-fluab-ver '${workflow.manifest.version}' \\
        --output ${prefix}.csv
    """
}


process PLOT_DEPTH_PYTHON {
    tag "${meta.id}"
    label 'process_single'

    conda "conda-forge::matplotlib=3.11.2"
    container "https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/62/62cb8023141f43df92380988e992d4f3df5027810d7b9ab821fdb773254d916e/data"

    input:
    tuple val(meta), path(genomecov), path(fasta)

    output:
    tuple val(meta), path('*.pdf'), emit: pdf
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    plot_depth.py "${genomecov}" "${prefix}" "${fasta}"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version 2>&1 | sed 's/Python //')
    END_VERSIONS
    """
}


process FILTER_LOW_DEPTH_BED {
    tag "${meta.id}"
    label 'process_single'

    conda "bioconda::bedtools=2.31.1"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/63/6397750e9730a3fbcc5b4c43f14bd141c64c723fd7dad80e47921a68a7c3cd21/data'
        : 'community.wave.seqera.io/library/bedtools_coreutils:a623c13f66d5262b'}"

    input:
    tuple val(meta), path(cov_bed)
    val mindepth

    output:
    tuple val(meta), path("*.perbase_depth_low.bed"), emit: low_depth

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def buffer = task.memory ? "--buffer-size=${task.memory.toGiga().intdiv(2)}G" : ''
    """
    awk -v min="${mindepth}" '\$4 < min' "${cov_bed}" \\
        | LC_ALL=C sort --parallel=${task.cpus} ${buffer} -k1,1 -k2,2n \\
        > "${prefix}.perbase_depth_low.bed"
    """
}
