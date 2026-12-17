process BLASTN {
    tag "$meta.id"
    label 'process_medium'

    conda "bioconda::blast=2.17.0"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/0c/0c86cbb145786bf5c24ea7fb13448da5f7d5cd124fd4403c1da5bc8fc60c2588/data':
        'community.wave.seqera.io/library/blast:2.17.0--d4fb881691596759' }"

    // db can be a FASTA file or a BLAST DB prefix/index file (with companion index files staged)
    input:
    tuple val(meta), path(fasta)
    path  db

    output:
    tuple val(meta), path('*.blastn_typing.tsv'), emit: tsv_typing, optional: true
    tuple val(meta), path('*.blastn_all.tsv'),    emit: tsv_blast_all, optional: true
    tuple val("${task.process}"), val("blastn"), eval("blastn -version 2>&1 | sed 's/^.*blastn: //; s/ .*\$//'"), topic: versions, emit: versions_blastn

    when:
    task.ext.when == null || task.ext.when

    script:
    def args     = task.ext.args ?: ''
    def prefix   = task.ext.prefix ?: "${meta.id}"
    def out_file = task.ext.out_file ?: ''

    """
    db_files=(${db})
    db_prefix=""
    subject_file=""

    for f in "\${db_files[@]}"; do
        case "\$f" in
            *.nhr|*.nin|*.nsq|*.nal)
                db_prefix="\${f%.*}"
                break
                ;;
            *.fasta)
                if [ -e "\${f}.nhr" ] || [ -e "\${f}.nin" ] || [ -e "\${f}.nsq" ] || [ -e "\${f}.nal" ]; then
                    db_prefix="\$f"
                    break
                fi
                subject_file="\$f"
                ;;
        esac
    done

    if [ -n "\$db_prefix" ]; then
        db_arg="-db \$db_prefix"
        default_out="${prefix}.blastn_all.tsv"
    else
        subject_file="\${subject_file:-\${db_files[0]}}"
        db_arg="-subject \$subject_file"
        default_out="${prefix}.blastn_typing.tsv"
    fi

    if [ -n "${out_file}" ]; then
        final_out="${out_file}"
    else
        final_out="\$default_out"
    fi

    if [[ "${fasta}" == *.gz ]]; then
        gzip -dc "${fasta}" | blastn -num_threads ${task.cpus} \$db_arg -query - ${args} -out "\$final_out"
    else
        blastn -num_threads ${task.cpus} \$db_arg -query "${fasta}" ${args} -out "\$final_out"
    fi
    """
}

process PARSE_BLAST_OUTPUTS {
    tag "${meta.id}"
    label 'process_single'

    conda "conda-forge::python=3.12 conda-forge::pandas=2.2.3"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/pandas%3A2.2.3':
        'community.wave.seqera.io/library/python_pandas:2.2.3--1' }"

    input:
    tuple val(meta), path(typing_blast), path(all_blast), path(query_fasta)
    path  ref_fasta

    output:
    tuple val(meta), path("*.typing_parsed.tsv"),       emit: tsv_from_typing_db
    tuple val(meta), path("*.blast_all_parsed.tsv"),    emit: tsv_from_all_db
    tuple val(meta), path("*.renamed_consensus.fasta"), emit: renamed_fasta
    tuple val("${task.process}"), val("python"), eval("python3 --version 2>&1 | sed 's/Python //'"), topic: versions, emit: versions_python

    when:
    task.ext.when == null || task.ext.when

    script:
    def args              = task.ext.args ?: ''
    def prefix            = task.ext.prefix ?: "${meta.id}"
    def out_typing        = "${prefix}.typing_parsed.tsv"
    def out_all           = "${prefix}.blast_all_parsed.tsv"
    def out_renamed_fasta = "${prefix}.renamed_consensus.fasta"

    """
    parse_blast_outputs.py \\
        --typing-blast "${typing_blast}" \\
        --all-blast "${all_blast}" \\
        --ref-fasta "${ref_fasta}" \\
        --query-fasta "${query_fasta}" \\
        --out-typing "${out_typing}" \\
        --out-all "${out_all}" \\
        --out-renamed-fasta "${out_renamed_fasta}" \\
        ${args}
    """
}


