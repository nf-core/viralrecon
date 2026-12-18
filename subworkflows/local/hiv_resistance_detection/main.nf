//
// HIV resistance detection
//

include { SIERRALOCAL                                        } from '../../../modules/local/sierralocal'
include { LIFTOFF                                            } from '../../../modules/nf-core/liftoff'
include { GFF2JSON                                           } from '../../../modules/local/gff2json'
include { BAM2CODFREQ                                        } from '../../../modules/local/bam2codfreq'
include { RESISTANCE_TABLES                                  } from '../../../modules/local/resistance_tables'
include { RESISTANCE_REPORT                                  } from '../../../modules/local/resistance_report'
include { ADDITIONAL_ANNOTATION as HIV_RESISTANCE_ANNOTATION } from '../additional_annotation'
include { LIFTOFF as CONSENSUS_LIFTOFF                       } from '../../../modules/nf-core/liftoff'
include { EXTRACT_CONSENSUS_REGIONS                          } from '../../../modules/local/extract_consensus_regions'
include { NEXTCLADE_RUN                                      } from '../../../modules/nf-core/nextclade/run/main'

workflow HIV_RESISTANCE {
    take:
    consensus               // channel: [ val(meta), [ consensus ] ]
    bam                     // channel: [ val(meta), [ bam ], [bai] ]
    fasta                   // path   : genome.fasta
    gff                     // path   : genome.gff
    vcf                     // channel: [ val(meta), [ vcf ] ]
    tbi                     // channel: [ val(meta), [ tbi ] ]
    pangolin                // channel: [ val(meta), [ csv ] ]
    nextclade_report        // channel: [ val(meta), [ csv ] ]
    nextclade_db            // path   : genome.nextclade_db
    nextclade_dataset_name
    nextclade_dataset_tag

    main:

    //
    // HIV resistance detection
    //

    SIERRALOCAL (
        consensus,
        params.hivdb_xml    ? file(params.hivdb_xml, checkIfExists: true)    : [],
        params.apobec_drm   ? file(params.apobec_drm, checkIfExists: true)   : [],
        params.apobec_csv   ? file(params.apobec_csv, checkIfExists: true)   : [],
        params.unusual_csv  ? file(params.unusual_csv, checkIfExists: true)  : [],
        params.sdrms_csv    ? file(params.sdrms_csv, checkIfExists: true)    : [],
        params.mutation_csv ? file(params.mutation_csv, checkIfExists: true) : []
    )

    codfreq_sequence   = file("$projectDir/assets/codfreq.fasta", checkIfExists: true)
    codfreq_annotation = file("$projectDir/assets/codfreq.gff", checkIfExists: true)

    if (params.genome != 'codfreq') {

        // Not setted as param because we can't changed these files for codfreq and sierralocal to work toghether.
        // Using the ones in assets instead of the ones in test-datasets to avoid download issues when running offline
        LIFTOFF (
            fasta.map { f -> [ [id: f.baseName], f ] },
            codfreq_sequence,
            codfreq_annotation,
            []
        )

        GFF2JSON (
            fasta,
            LIFTOFF.out.gff3
        )

        HIV_RESISTANCE_ANNOTATION (
            vcf,
            tbi,
            fasta,
            LIFTOFF.out.gff3.map { _meta, annotation -> annotation },
            pangolin
        )

    } else {
        GFF2JSON (
            fasta,
            gff.map { f -> [ [id: f.baseName], f ] }
        )
    }

    BAM2CODFREQ (
        bam,
        GFF2JSON.out.profile_json
    )

    RESISTANCE_TABLES(
        SIERRALOCAL.out.json.join(BAM2CODFREQ.out.codfreq, by: [0])
    )

    ch_report_nextclade = nextclade_report
    ch_report_consensus = consensus
    if (params.split_hiv_fragments) {
        CONSENSUS_LIFTOFF (
            consensus,
            codfreq_sequence,
            codfreq_annotation,
            []
        )

        ch_extract_consensus_input = consensus
            .join(CONSENSUS_LIFTOFF.out.gff3, by: [0])
        EXTRACT_CONSENSUS_REGIONS(ch_extract_consensus_input)

        NEXTCLADE_RUN(
            EXTRACT_CONSENSUS_REGIONS.out.consensus_fragments_fasta,
            nextclade_db
        )
        ch_report_nextclade = nextclade_report
            .join(NEXTCLADE_RUN.out.csv, by: [0])
            .map { meta, whole_csv, fragments_csv -> tuple(meta, [whole_csv, fragments_csv]) }
        ch_report_consensus = consensus
            .join(EXTRACT_CONSENSUS_REGIONS.out.consensus_fragments_fasta, by: [0])
            .map { meta, whole_fasta, fragments_fasta -> tuple(meta, [whole_fasta, fragments_fasta]) }
    }

    ch_resistance_report_input = SIERRALOCAL.out.json
        .join(RESISTANCE_TABLES.out.mutation_csv, by: [0])
        .join(RESISTANCE_TABLES.out.resistance_csv, by: [0])
        .join(ch_report_nextclade, by: [0])
        .join(ch_report_consensus, by: [0])

    RESISTANCE_REPORT(
        ch_resistance_report_input,
        nextclade_dataset_name,
        nextclade_dataset_tag
    )

    emit:
    sierralocal_results  = SIERRALOCAL.out.json                      // channel: [ val(meta), [ json ] ]
    bam2codfreq_results  = BAM2CODFREQ.out.codfreq                   // channel: [ val(meta), [ codfreq ] ]
    mutation_table       = RESISTANCE_TABLES.out.mutation_csv        // channel: [ val(meta), [ mutation_csv ] ]
    mutation_table_short = RESISTANCE_TABLES.out.mutation_short_csv  // channel: [ val(meta), [ mutation_csv ] ]
    resistance_table     = RESISTANCE_TABLES.out.resistance_csv      // channel: [ val(meta), [ resistance_csv ] ]
    resistance_report    = RESISTANCE_REPORT.out.html
}
