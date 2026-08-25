nextflow.enable.dsl = 2

include { ECC_FINDER_SPLIT_DETECT } from '../modules/local/ecc_finder_slim/split_detect/main'
include { ECC_FINDER_MERGE_SCORE  } from '../modules/local/ecc_finder_slim/merge_score/main'
include { ECC_FINDER_ONT_MERGE    } from '../modules/local/ecc_finder_slim/ont_merge/main'
include { ECC_FINDER_DISTRIBUTION } from '../modules/local/ecc_finder_slim/distribution/main'

workflow {
    ch_ref = Channel.of([ [id:'test'], file('ref.fa') ])
    ch_bam = Channel.of([ [id:'test'], file('test.bam') ])
    ECC_FINDER_SPLIT_DETECT(ch_bam)
    ECC_FINDER_MERGE_SCORE(
        Channel.of([ [id:'test'], file('enrich.bed') ]),
        Channel.of([ [id:'test'], file('split.bed') ]),
        Channel.of([ [id:'test'], file('discordant.bed') ]),
        ch_ref)
    ECC_FINDER_ONT_MERGE(
        Channel.of([ [id:'test'], file('site.bed') ]),
        Channel.of([ [id:'test'], file('paf.bed') ]),
        ch_ref)
    ECC_FINDER_DISTRIBUTION(Channel.of([ [id:'test'], file('test.csv') ]))
}
