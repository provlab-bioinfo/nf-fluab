process NEXTCLADE_DATASET_GET {
    tag "${dataset_name}"
    label 'process_single'

    input:
    val dataset

    output:
    tuple val(dataset), path(nextclade_dataset_dir), emit: dir
    path ("versions.yml"), emit: versions

    script:
    dataset_name = dataset.name
    nextclade_dataset_dir = dataset_name.replace('/', '---')
    datasets_root = params.nextclade_datasets_dir ?: ''
    dataset_path = datasets_root ? "${datasets_root}/${nextclade_dataset_dir}" : ''

    """
    if [[ -z "${datasets_root}" ]]; then
        echo "ERROR: params.nextclade_datasets_dir is not set" >&2
        exit 1
    fi

    if [[ ! -d "${dataset_path}" ]]; then
        echo "ERROR: Nextclade dataset not found: ${dataset_path}" >&2
        echo "       Check params.nextclade_datasets_dir (currently ${datasets_root})" >&2
        exit 1
    fi

    ln -s "${dataset_path}" "${nextclade_dataset_dir}"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        dataset: ${dataset.name}
        dataset_tag: ${dataset.tag ?: 'unknown'}
    END_VERSIONS
    """
}
process NEXTCLADE_RUN {
    tag "${meta.id}"

    conda "bioconda::nextclade=3.23.0"
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/nextclade:3.23.0--h9ee0642_0'
        : 'biocontainers/nextclade:3.23.0--h9ee0642_0'}"

    input:
    tuple val(meta), path(fasta), val(dataset), path(nextclade_dataset_dir)

    output:
    tuple val(meta), val(dataset), path(nextclade_tsv), emit: tsv
    tuple val(meta), val(dataset), path(nextclade_csv), emit: csv
    tuple val(meta), val(dataset), path(nextclade_json), emit: json
    tuple val(meta), val(dataset), path(nextclade_warnings), emit: warnings
    path ("versions.yml"), emit: versions

    script:
    dataset_name = dataset.name
    def prefix = task.ext.prefix ?: "${meta.id}"

    nextclade_tsv = "${prefix}.${dataset_name.replace('/', '---')}.nextclade.tsv"
    nextclade_json = "${prefix}.${dataset_name.replace('/', '---')}.nextclade.json"
    nextclade_csv = "${prefix}.${dataset_name.replace('/', '---')}.nextclade.csv"

    nextclade_warnings = "${prefix}.${dataset_name.replace('/', '---')}.nextclade.warnings.log"

    """
    nextclade run \\
        --jobs ${task.cpus} \\
        --input-dataset ${nextclade_dataset_dir} \\
        --output-tsv ${nextclade_tsv} \\
        --output-json ${nextclade_json} \\
        --output-csv ${nextclade_csv} \\
        ${fasta} \\
        2> ${nextclade_warnings}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        nextclade: \$(nextclade --version 2>&1 | sed 's/nextclade //')
    END_VERSIONS
"""
}

process AGG_NEXTCLADE_HA_NA {
    tag "aggregate_nextclade"
    label 'process_single'

    conda "conda-forge::python=3.12"
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/python:3.12'
        : 'biocontainers/python:3.12'}"

    input:
    path nextclade_csvs

    output:
    path "*-nextclade_ha_na.short.tsv", emit: report_tsv
    path "*-nextclade_ha_na.short.csv", emit: report_csv
    path "*-nextclade_ha.long.tsv", emit: ha_long_tsv
    path "*-nextclade_na.long.tsv", emit: na_long_tsv
    path "*-nextclade_ha.long.csv", emit: ha_long_csv
    path "*-nextclade_na.long.csv", emit: na_long_csv

    script:
    def args = task.ext.args ?: ''

    """
    aggregate_nextclade.py \
        --input-dir . \
        --output-prefix all_consensus
    """
}
