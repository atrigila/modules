// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

include { CELLRANGERARC_MKGTF } from '../../../modules/nf-core/cellrangerarc/mkgtf/main'
include { CELLRANGERARC_MKREF } from '../../../modules/nf-core/cellrangerarc/mkref/main'
include { CELLRANGERARC_COUNT } from '../../../modules/nf-core/cellrangerarc/count/main'

workflow FASTQ_ALIGN_CELLRANGERARC {
    take:
    ch_reads // channel: [ val(meta), val(library_types), val(sample_names), path(reads) ]
    fasta // value: [ val(meta), path(fasta) ] or [] with an existing reference
    gtf // value: [ val(meta), path(gtf) ] or [] with an existing reference
    reference // value: [ val(meta), path(reference) ] or [] to build a reference
    motifs // value: optional motifs file or []
    reference_config // value: optional ARC reference configuration file or []

    main:
    if (!reference) {
        assert fasta && gtf: 'Provide a reference or both FASTA and GTF inputs.'
        CELLRANGERARC_MKGTF(gtf)
        ch_reference_inputs = CELLRANGERARC_MKGTF.out.gtf.map { _meta, genes ->
            tuple(fasta[0], fasta[1], genes, motifs, reference_config)
        }
        CELLRANGERARC_MKREF(ch_reference_inputs)
        ch_reference = CELLRANGERARC_MKREF.out.reference.first()
    } else {
        ch_reference = reference
    }

    CELLRANGERARC_COUNT(ch_reads, ch_reference)

    ch_matrices_raw = CELLRANGERARC_COUNT.out.outs.map { meta, files ->
        tuple(meta + [input_type: 'raw'], (files instanceof List ? files : [files]).findAll { item -> item.parent.name == 'raw_feature_bc_matrix' })
    }
    ch_matrices_filtered = CELLRANGERARC_COUNT.out.outs.map { meta, files ->
        tuple(meta + [input_type: 'filtered'], (files instanceof List ? files : [files]).findAll { item -> item.parent.name == 'filtered_feature_bc_matrix' })
    }

    emit:
    outs = CELLRANGERARC_COUNT.out.outs // channel: [ val(meta), path(outs) ]
    matrices_raw = ch_matrices_raw // channel: [ val(meta), path(matrices) ]
    matrices_filtered = ch_matrices_filtered // channel: [ val(meta), path(matrices) ]
    reference = ch_reference // channel: [ val(meta), path(reference) ]
    libraries = CELLRANGERARC_COUNT.out.lib // channel: [ val(meta), path(libraries) ]
}
