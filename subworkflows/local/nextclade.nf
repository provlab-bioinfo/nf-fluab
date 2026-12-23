nextflow.enable.dsl = 2

include { NEXTCLADE_DATASET_GET ; NEXTCLADE_RUN ; AGG_NEXTCLADE_HA_NA } from '../../modules/local/nextclade.nf'

workflow NEXTCLADE {
    take:
    ch_input_fasta // channel: [meta, path(fasta)]

    main:
    ch_versions = Channel.empty()

    // --- Build the dataset channel from the pinned name+tag list ---
    // dataset_path_tag.txt is tab-delimited:
    //   dataset_path<TAB>tag
    //   nextstrain/flu/vic/pa<TAB>2025-09-09--12-13-13Z
    // The header row ("dataset_path<TAB>tag") is skipped.
    ch_nextclade_datasets = Channel
        .fromPath(params.nextclade_dataset_csv)
        .splitCsv(header: false, strip: true, sep: '\t')
        .map { row ->
            if (row.size() == 0) {
                return null
            }

            def dataset_name = row[0]?.trim()
            if (!dataset_name || dataset_name == 'dataset_path') {
                return null
            }

            def dataset_tag = row.size() > 1 ? row[1]?.trim() : null

            return [name: dataset_name, tag: dataset_tag]
        }
        .filter { it != null }

    // --- Check the dataset exists at params.nextclade_datasets_dir
    //     and symlink it into the work dir (no download at runtime) ---
    NEXTCLADE_DATASET_GET(ch_nextclade_datasets)
    ch_versions = ch_versions.mix(NEXTCLADE_DATASET_GET.out.versions)

    // --- Read the actual dataset tag from pathogen.json ---
    ch_datasets = NEXTCLADE_DATASET_GET.out.dir.map { dataset, dataset_dir ->
        def jsonFile = file("${dataset_dir}/pathogen.json")
        def json = new groovy.json.JsonSlurper().parseText(jsonFile.text)
        dataset.tag = json.version.tag
        return [dataset, dataset_dir]
    }

    // --- Run Nextclade on each input FASTA against each dataset ---
    NEXTCLADE_RUN(ch_input_fasta.combine(ch_datasets))
    ch_versions = ch_versions.mix(NEXTCLADE_RUN.out.versions)

    // --- Aggregate HA / NA results ---
    AGG_NEXTCLADE_HA_NA(
        NEXTCLADE_RUN.out.tsv.map { _sample, _dataset, _nextclade_tsv -> _nextclade_tsv }.collect()
    )

    nextclade_report = AGG_NEXTCLADE_HA_NA.out.report_tsv

    emit:
    nextclade_report
    versions = ch_versions
}
