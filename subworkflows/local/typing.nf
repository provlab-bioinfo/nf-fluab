include {
    BLASTN as BLASTN_TYPING
    BLASTN as BLASTN_ALL
   // PARSE_BLAST_OUTPUTS
} from '../../modules/local/blastn'

include {
    CSVTK_ADD_HEADER as CSVTK_ADD_HEADER_BLASTN_TYPING
    CSVTK_ADD_HEADER as CSVTK_ADD_HEADER_BLASTN_ALL
} from '../../modules/local/csvtk/add-header/main'


workflow TYPING {
    take:
    fasta // channel: [ val(meta), path(contig) ]

    main:
    def internal_db_files = files("${params.fluab_reference_db}/all_sequences.fasta*", checkIfExists: true)
    //def ref_fasta         = file("${params.fluab_reference_db}/all_sequences.fasta", checkIfExists: true)
    def typing_db         = file(params.typing_db, checkIfExists: true)
    def blast_cols        = "qseqid,sseqid,pident,length,mismatch,gapopen,qstart,qend,sstart,send,evalue,bitscore,qlen,slen,qcovs"

    BLASTN_TYPING(
        fasta,
        typing_db
    )

    BLASTN_ALL(
        fasta,
        internal_db_files
    )

    CSVTK_ADD_HEADER_BLASTN_TYPING(
        BLASTN_TYPING.out.tsv_typing,
        blast_cols
    )

    CSVTK_ADD_HEADER_BLASTN_ALL(
        BLASTN_ALL.out.tsv_blast_all,
        blast_cols
    )

    /* def joined_blast = CSVTK_ADD_HEADER_BLASTN_TYPING.out.tsv
    .join(CSVTK_ADD_HEADER_BLASTN_ALL.out.tsv, by: 0)
    .join(fasta, by: 0)

    PARSE_BLAST_OUTPUTS(
        joined_blast,
        ref_fasta
    )
 */

    emit:
    tsv_from_typing_db   = CSVTK_ADD_HEADER_BLASTN_TYPING.out.tsv
    tsv_from_all_db      = CSVTK_ADD_HEADER_BLASTN_ALL.out.tsv

}
