// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

include { CELLRANGER_MKGTF    } from '../../../modules/nf-core/cellranger/mkgtf/main'
include { CELLRANGER_MKREF    } from '../../../modules/nf-core/cellranger/mkref/main'
include { CELLRANGER_MKVDJREF } from '../../../modules/nf-core/cellranger/mkvdjref/main'
include { CELLRANGER_MULTI    } from '../../../modules/nf-core/cellranger/multi/main'

workflow FASTQ_ALIGN_CELLRANGERMULTI {
    take:
    ch_samples          // channel: [ val(meta), val(libraries), val(files) ]
    fasta               // value: [ val(meta), path(fasta) ] or [] with existing references
    gtf                 // value: [ val(meta), path(gtf) ] or [] with existing references
    reference           // value: [ val(meta), path(reference) ] or [] to build a GEX reference
    vdj_reference       // value: VDJ reference directory or []
    build_vdj_reference // value: build a VDJ reference from FASTA and GTF
    reference_name      // value: GEX reference name, including the probe set genome version when applicable
    skip_renaming       // value: preserve FASTQ names when true

    main:
    if (!reference || build_vdj_reference) {
        assert fasta && gtf : 'Provide FASTA and GTF inputs to build references.'
        CELLRANGER_MKGTF(gtf)
    }
    if (!reference) {
        CELLRANGER_MKREF(fasta, CELLRANGER_MKGTF.out.gtf, reference_name)
        ch_reference = CELLRANGER_MKREF.out.reference.first()
    }
    else {
        ch_reference = reference
    }
    if (build_vdj_reference) {
        assert !vdj_reference : 'Provide either an existing VDJ reference or request a new one.'
        CELLRANGER_MKVDJREF(fasta[1], CELLRANGER_MKGTF.out.gtf.map { _meta, genes -> genes }, [], 'vdj_reference')
        ch_vdj_reference = CELLRANGER_MKVDJREF.out.reference.first()
    }
    else {
        ch_vdj_reference = vdj_reference
    }

    ch_inputs = ch_samples
        .map { meta, libraries, files ->
            assert libraries.keySet().every { library -> library in ['gex', 'vdj', 'vdj_t', 'vdj_t_gd', 'vdj_b', 'ab', 'beam', 'cmo', 'crispr'] } : 'Unknown library type.'
            assert !libraries.ab || files.fb_reference : 'Antibody libraries require a feature reference.'
            assert !(libraries.vdj || libraries.vdj_t || libraries.vdj_t_gd || libraries.vdj_b) || vdj_reference || build_vdj_reference : 'VDJ libraries require a VDJ reference.'
            if (!reference && files.gex_frna_probeset) {
                def genome_line = files.gex_frna_probeset.readLines().find { line -> line.startsWith('#reference_genome=') }
                assert genome_line && genome_line.split('=', 2)[1].trim() == reference_name : 'The reference name must match the probe set genome version.'
            }
            tuple(meta, libraries, files)
        }
        .multiMap { meta, libraries, files ->
            meta: meta
            gex: libraries.gex ?: [[:], [], [:]]
            vdj: libraries.vdj ?: [[:], [], [:]]
            ab: libraries.ab ?: [[:], [], [:]]
            beam: libraries.beam ?: [[:], [], [:]]
            cmo: libraries.cmo ?: [[:], [], [:]]
            crispr: libraries.crispr ?: [[:], [], [:]]
            vdj_t: libraries.vdj_t ?: [[:], [], [:]]
            vdj_t_gd: libraries.vdj_t_gd ?: [[:], [], [:]]
            vdj_b: libraries.vdj_b ?: [[:], [], [:]]
            gex_frna_probeset: files.gex_frna_probeset ?: []
            gex_targetpanel: files.gex_targetpanel ?: []
            vdj_primer_index: files.vdj_primer_index ?: []
            fb_reference: files.fb_reference ?: []
            beam_antigen_panel: files.beam_antigen_panel ?: []
            beam_control_panel: files.beam_control_panel ?: []
            cmo_reference: files.cmo_reference ?: []
            cmo_barcodes: files.cmo_barcodes ?: []
            cmo_barcode_assignment: files.cmo_barcode_assignment ?: []
            frna_sampleinfo: files.frna_sampleinfo ?: []
            ocm_barcodes: files.ocm_barcodes ?: []
        }

    CELLRANGER_MULTI(
        ch_inputs.meta,
        ch_inputs.gex,
        ch_inputs.vdj,
        ch_inputs.ab,
        ch_inputs.beam,
        ch_inputs.cmo,
        ch_inputs.crispr,
        ch_reference,
        ch_inputs.vdj_t,
        ch_inputs.vdj_t_gd,
        ch_inputs.vdj_b,
        ch_inputs.gex_frna_probeset,
        ch_inputs.gex_targetpanel,
        ch_vdj_reference,
        ch_inputs.vdj_primer_index,
        ch_inputs.fb_reference,
        ch_inputs.beam_antigen_panel,
        ch_inputs.beam_control_panel,
        ch_inputs.cmo_reference,
        ch_inputs.cmo_barcodes,
        ch_inputs.cmo_barcode_assignment,
        ch_inputs.frna_sampleinfo,
        ch_inputs.ocm_barcodes,
        skip_renaming,
    )

    ch_matrices_raw = CELLRANGER_MULTI.out.outs.flatMap { meta, files -> split_cellranger_matrices(meta, files, 'raw') }
    ch_matrices_filtered = CELLRANGER_MULTI.out.outs.flatMap { meta, files -> split_cellranger_matrices(meta, files, 'filtered') }

    emit:
    outs              = CELLRANGER_MULTI.out.outs   // channel: [ val(meta), path(outs) ]
    config            = CELLRANGER_MULTI.out.config // channel: [ val(meta), path(config) ]
    matrices_raw      = ch_matrices_raw             // channel: [ val(meta), path(matrices) ]
    matrices_filtered = ch_matrices_filtered        // channel: [ val(meta), path(matrices) ]
    reference         = ch_reference                // channel: [ val(meta), path(reference) ]
    vdj_reference     = ch_vdj_reference            // channel: path(reference) or []
}

def split_cellranger_matrices(meta, files, matrix_type) {
    def matrices = (files instanceof List ? files : [files]).findAll { item -> item.parent.name.endsWith("${matrix_type}_feature_bc_matrix") }
    def per_sample = matrices.findAll { item -> item.toString().contains('/per_sample_outs/') }
    // Prefer sample matrices over the combined matrix to avoid duplicate sample IDs.
    def selected = per_sample ?: matrices
    selected
        .groupBy { item ->
            def parts = item.toString().split('/per_sample_outs/')
            parts.size() == 2 ? parts[1].split('/')[0] : meta.id
        }
        .collect { sample_id, sample_files ->
            tuple(meta + [id: sample_id, input_type: matrix_type], sample_files)
        }
}
