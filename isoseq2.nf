nextflow.enable.dsl=2

///Modules
include {SQANTI3_QC_SPLIT; SQANTI3_QC_CHUNK; SQANTI3_QC_COMBINE; SQANTI3_FILTER} from './modules/sqanti3.nf'

///Subworkflows
include {BAM_PROCESSING; MAPPING_ONLY; DEDUP_ONLY} from './subworkflows/bam_processing/bam_processing.nf'
include {DECONVOLUTION} from './subworkflows/deconvolution/deconvolution.nf'
include {ISOQUANT_TWOPASS_WF} from './subworkflows/isoquant_recipes/isoquant_twopass.nf'
include {PFAM_ANNOTATION_WF} from './subworkflows/pfam_annotation/pfam_annotation.nf'

include {mtx_subset_wf} from './subworkflows/core/mtx_subset.nf'


//include {customPublish as customPublishFilteredH5ADIsoform} from './modules/customPublish.nf'
//include {customPublish as customPublishFilteredMTXIsoform} from  './modules/customPublish.nf'


/// Setting default parameters
if(!params.barcode_correction_percentile) {
  params.barcode_correction_percentile=98
}
if(!params.min_polya_length) {
  params.min_polya_length=20
}
// Max reads per cell barcode fed to deduplication. Barcodes above this (and all
// their reads) are dropped in BARCODE_CORRECTION: they are technical artefacts
// whose huge groups make isoseq groupdedup exceed the LSF run limit. Set very
// high to effectively disable.
if(!params.max_reads_per_barcode) {
  params.max_reads_per_barcode=500000
}

//if(!params.exclude_samples) {
//  params.exclude_samples=[]
//}


assert params.run_mode in ['with_quant', 'pre_quant'] : "ERROR: params.run_mode must be one of: 'with_quant', 'pre_quant'"


workflow full{
  BAM_PROCESSING()
  // IsoQuant always gets BAMs without supplementary alignments.
  isoquant_input=BAM_PROCESSING.out.nosupplementary_reads
  if (params.run_deconvolution == 'TRUE') {
    // Deconvolution/splitting uses the full BAM; IsoQuant gets the per-donor no-supplementary BAMs.
    DECONVOLUTION(BAM_PROCESSING.out.mapped_reads)
    isoquant_input=DECONVOLUTION.out.nosupplementaryBam_ch
  }
  isoquant_input.view()
  if (params.run_mode == 'with_quant'){
    ISOQUANT_TWOPASS_WF(isoquant_input)
  }
}

workflow bam_processing_wf {
    // Independent workflow entry for deconvolution
    BAM_PROCESSING()
}

workflow mapping_only_wf {
    MAPPING_ONLY()
}

workflow dedup_only_wf {
    DEDUP_ONLY()
}

workflow deconvolution_wf {
    // Independent workflow entry for deconvolution
    input_ch = 'independent workflow'
    DECONVOLUTION(input_ch)
}

workflow isoquant_twopass_wf {
    input_ch = 'independent workflow'
    ISOQUANT_TWOPASS_WF(input_ch)
}

workflow pfam_annotation_wf {
    input_ch = 'independent workflow'
    PFAM_ANNOTATION_WF(input_ch)
}


///////////////////////////////////////
//recheck below
///////////////////////////////////////



workflow sqanti3 {

  def input_gtf_f = params.sqanti3_gtf ?: "${params.results_output}results/gtf/transcript_models.gtf"
  def prefix = file(input_gtf_f).baseName

  SQANTI3_QC_SPLIT(input_gtf_f, params.sqanti3_num_chunks)
  SQANTI3_QC_CHUNK(
    SQANTI3_QC_SPLIT.out.chunk_gtfs.flatten(),
    params.gtf_f, params.genome_fasta_f, params.polya_f, params.cage_peak_f, params.polya_sites,
    params.sqanti3_num_chunks, prefix
  )
  SQANTI3_QC_COMBINE(
    SQANTI3_QC_CHUNK.out.chunk_dir.collect(),
    input_gtf_f, params.gtf_f, params.genome_fasta_f,
    params.sqanti3_num_chunks, prefix
  )
  SQANTI3_FILTER(SQANTI3_QC_COMBINE.out.classification, SQANTI3_QC_COMBINE.out.corrected_gtf, SQANTI3_QC_COMBINE.out.corrected_faa, SQANTI3_QC_COMBINE.out.td2_dir, input_gtf_f, params.sqanti_filter_json, prefix)

  if (!params.sqanti3_gtf && !params.sqanti3_output_dir) {
    Channel
    .fromPath("${params.results_output}results/counts/isoform/MTX/*/matrix.mtx")
    .map{path -> path.parent}
    .set{prefiltered_mtx_dir_ch}
    mtx_subset_output_ch=mtx_subset_wf(prefiltered_mtx_dir_ch, SQANTI3_FILTER.out.pass_isoforms)
    mtx_subset_output_ch.h5ad_file.view()

///  customPublishFilteredH5ADIsoform(mtx_subset_output_ch.h5ad_file,"${params.results_output}results/counts_sqanti3/isoform/H5AD/")
///  customPublishFilteredMTXIsoform((mtx_subset_output_ch.isoform_mtx).collect(),"${params.results_output}results/counts_sqanti3/isoform/MTX/")
  }

}

