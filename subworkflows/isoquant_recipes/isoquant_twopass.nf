include {run_isoquant_firstPass; run_isoquant_firstPass_perSample; create_model_construction_bam; create_model_construction_bam_perChr; run_isoquant_chunked_merged; replace_novel_names; collect_gtfs} from '../../modules/isoquant.nf'
include {chroms} from '../core/chroms.nf'
include {run_isoquant_firstPass_withmodelconstruction; replace_novel_names_firstPass_singlenovelname} from '../../modules/isoquant.nf'
include {collect_counts_as_mtx_perChr as collect_isoform_counts_as_mtx_perChr} from '../../modules/isoquant.nf'
include {collect_counts_as_mtx_perChr as collect_gene_counts_as_mtx_perChr} from '../../modules/isoquant.nf'
include {collect_counts_as_mtx_perChr as collect_intron_include_counts_as_mtx_perChr} from '../../modules/isoquant.nf'
include {collect_counts_as_mtx_perChr as collect_intron_exclude_counts_as_mtx_perChr} from '../../modules/isoquant.nf'
include {collect_counts_as_mtx_perChr as collect_exon_include_counts_as_mtx_perChr} from '../../modules/isoquant.nf'
include {collect_counts_as_mtx_perChr as collect_exon_exclude_counts_as_mtx_perChr} from '../../modules/isoquant.nf'

include {collect_counts_as_mtx_perChr as collect_isoform_chrM_counts_as_mtx_perChr} from '../../modules/isoquant.nf'
include {collect_counts_as_mtx_perChr as collect_gene_chrM_counts_as_mtx_perChr} from '../../modules/isoquant.nf'

include {collect_mtx_as_h5ad as collect_isoform_mtx_as_h5ad} from '../../modules/isoquant.nf'
include {collect_mtx_as_h5ad as collect_gene_mtx_as_h5ad} from '../../modules/isoquant.nf'
include {collect_mtx_as_h5ad as collect_intron_include_mtx_as_h5ad} from '../../modules/isoquant.nf'
include {collect_mtx_as_h5ad as collect_intron_exclude_mtx_as_h5ad} from '../../modules/isoquant.nf'
include {collect_mtx_as_h5ad as collect_exon_include_mtx_as_h5ad} from '../../modules/isoquant.nf'
include {collect_mtx_as_h5ad as collect_exon_exclude_mtx_as_h5ad} from '../../modules/isoquant.nf'

include {collect_mtx_as_h5ad as collect_isoform_chrM_mtx_as_h5ad} from '../../modules/isoquant.nf'
include {collect_mtx_as_h5ad as collect_gene_chrM_mtx_as_h5ad} from '../../modules/isoquant.nf'

include {format_intron_exon_grouped_counts_perChr as format_intron_grouped_counts_firstPass_perChr} from '../../modules/isoquant.nf'
include {format_intron_exon_grouped_counts_perChr as format_intron_grouped_counts_secondPass_perChr} from '../../modules/isoquant.nf'
include {format_intron_exon_grouped_counts_perChr as format_exon_grouped_counts_firstPass_perChr} from '../../modules/isoquant.nf'
include {format_intron_exon_grouped_counts_perChr as format_exon_grouped_counts_secondPass_perChr} from '../../modules/isoquant.nf'

include {find_mapped_and_unmapped_regions_perChr; suggest_splits_binarySearch_merged; split_bam_perChunk} from '../../modules/smartSplit.nf'

// Key for groupTuple per (CB group, chromosome)
def group_chrom_key(group, chrom) {
    return "${group}::${chrom}".toString()
}

// Results directory: results/<group>/ for grouped runs (cb_grouping), results/ otherwise
def group_results_dir(group, grouped) {
    return "${params.results_output}results/".toString() + (grouped ? "${group}/" : "")
}

// Distinct groups in a cb_grouping file (CB<TAB>group, no header). Group names end up in file names and globs.
def read_cb_groups(String path) {
    def f = file(path)
    if (!f.exists()) {
        throw new IllegalArgumentException("cb_grouping file not found: ${path}")
    }
    def group_of = [:]
    f.readLines().collect { it.trim() }.findAll { it }.each { line ->
        def cols = line.split('\t')
        if (cols.size() != 2) {
            throw new IllegalArgumentException("${path}: expected 2 tab-separated columns (CB, group), got: ${line}")
        }
        def (cb, group) = [cols[0].trim(), cols[1].trim()]
        if (!(group ==~ /[A-Za-z0-9_-]+/)) {
            throw new IllegalArgumentException("${path}: group '${group}' may only contain letters, digits, '_' and '-'")
        }
        if (group_of.containsKey(cb) && group_of[cb] != group) {
            throw new IllegalArgumentException("${path}: CB ${cb} is in more than one group (${group_of[cb]}, ${group})")
        }
        group_of[cb] = group
    }
    if (!group_of) {
        throw new IllegalArgumentException("cb_grouping file is empty: ${path}")
    }
    return group_of.values().toUnique() as List
}

workflow isoquant_twopass_perChr_wf {
  take:
    isoquant_preprocess_bam_perChr_ch
  main:
    isoquant_firstpass_output_ch=run_isoquant_firstPass(isoquant_preprocess_bam_perChr_ch, params.genedb_f, params.genome_fasta_f, params.genome_fasta_f + ".fai")
    isoquant_firstpass_output_ch
    .map{ chrom,sample_id,isoquant_output_dir,read_assignment_f,bam -> [chrom,sample_id,read_assignment_f,bam] }
    .set{ model_construction_bam_input_ch }
    model_construction_bam_ch=create_model_construction_bam(model_construction_bam_input_ch, params.isoquant_exclusion_regions_bed ?: '')

    model_construction_bam_ch
    .groupTuple(by:0)
    .set{ isoquant_secondpass_input_ch }

    isoquant_secondpass_output_ch=run_isoquant_perChr(isoquant_secondpass_input_ch, params.genedb_f, params.genome_fasta_f)

  emit:
    isoquant_secondpass_output_ch
}



workflow collect_exon_intron_coutns_perChr_wf {
  take:
    isoquant_firstpass_output_ch
    isoquant_output_novel_names_ch
    bam_nums_perChr_ch
    chunks
  main:
    /////////////////////////////////////////////////////////
    //////COLLECTION INTRON/EXON GROUPED COUNTS////////////
    /////////////////////////////////////////////////////////

    /////////////////////////////////////////////////////////
    //////A)Collecting intron grouped counts as MTX//////////
    /////////////////////////////////////////////////////////


    isoquant_firstpass_output_ch
    ///.filter{tpl -> (tpl[0]=='chr2') && (tpl[1]=='Isogut15045390') }
    .map{chrom,sample_id,isoquant_output_dir,read_assignments_f,processed_bam -> [chrom,"${sample_id}.${chrom}.intron_grouped_counts","${isoquant_output_dir}/${sample_id}.${chrom}/${sample_id}.${chrom}.intron_grouped_tag_CB_counts.tsv"]} | format_intron_grouped_counts_firstPass_perChr | set{firstPass_intron_grouped_formatted_ch}

    isoquant_output_novel_names_ch
    ///.filter{tpl -> tpl[1]=='chr2_137822130_165323855'}
    .map{chrom,programmaticRegion,isoquant_output_dir -> [chrom,"${programmaticRegion}.intron_grouped_counts","${isoquant_output_dir}/${programmaticRegion}.intron_grouped_tag_CB_counts.tsv"]} | format_intron_grouped_counts_secondPass_perChr | set{secondPass_intron_grouped_formatted_ch}

    firstPass_intron_grouped_formatted_ch
        .combine(bam_nums_perChr_ch,by:0)
        .map{chrom, include_f,exclude_f,chrom_sample_size -> [groupKey(chrom,chrom_sample_size),include_f]}
        .groupTuple(by:0)
        .map {tpl -> [tpl[0],tpl[1]]}
        .combine(
        secondPass_intron_grouped_formatted_ch
            .map{chrom, prefix,intron_f -> [groupKey(chrom,chunks),intron_f]}
            .groupTuple(by:0)
            .map {tpl -> [tpl[0],tpl[1]]}
        ,by:0
        )
        .map { chrom, firstPasslist, secondPasslist -> [chrom, firstPasslist + secondPasslist] } | collect_intron_include_counts_as_mtx_perChr | set{intron_include_mtx}

        collect_intron_include_mtx_as_h5ad(intron_include_mtx.chrom_mtx | collect, 'introns_include')

    firstPass_intron_grouped_formatted_ch
        .combine(bam_nums_perChr_ch,by:0)
        .map{chrom, include_f,exclude_f,chrom_sample_size -> [groupKey(chrom,chrom_sample_size),exclude_f]}
        .groupTuple(by:0)
        .map {tpl -> [tpl[0],tpl[1]]}
        .combine(
        secondPass_intron_grouped_formatted_ch
            .map{chrom, prefix,intron_f -> [groupKey(chrom,chunks),intron_f]}
            .groupTuple(by:0)
            .map {tpl -> [tpl[0],tpl[1]]}
        ,by:0
        )
        .map { chrom, firstPasslist, secondPasslist -> [chrom, firstPasslist + secondPasslist] } | collect_intron_exclude_counts_as_mtx_perChr | set{intron_exclude_mtx}

        collect_intron_exclude_mtx_as_h5ad(intron_exclude_mtx.chrom_mtx | collect, 'introns_exclude')




        /////////////////////////////////////////////////////////
        //////A)Collecting exon grouped counts as MTX//////////
        /////////////////////////////////////////////////////////

        isoquant_firstpass_output_ch
        ///.filter{tpl -> (tpl[0]=='chr2') && (tpl[1]=='Isogut15045390') }
        .map{chrom,sample_id,isoquant_output_dir,read_assignments_f,processed_bam -> [chrom,"${sample_id}.${chrom}.exon_grouped_counts","${isoquant_output_dir}/${sample_id}.${chrom}/${sample_id}.${chrom}.exon_grouped_tag_CB_counts.tsv"]} | format_exon_grouped_counts_firstPass_perChr | set{firstPass_exon_grouped_formatted_ch}

        isoquant_output_novel_names_ch
        ///.filter{tpl -> tpl[1]=='chr2_137822130_165323855'}
        .map{chrom,programmaticRegion,isoquant_output_dir -> [chrom,"${programmaticRegion}.exon_grouped_counts","${isoquant_output_dir}/${programmaticRegion}.exon_grouped_tag_CB_counts.tsv"]} | format_exon_grouped_counts_secondPass_perChr | set{secondPass_exon_grouped_formatted_ch}


        firstPass_exon_grouped_formatted_ch
            .combine(bam_nums_perChr_ch,by:0)
            .map{chrom, include_f,exclude_f,chrom_sample_size -> [groupKey(chrom,chrom_sample_size),include_f]}
            .groupTuple(by:0)
            .map {tpl -> [tpl[0],tpl[1]]}
            .combine(
            secondPass_exon_grouped_formatted_ch
                .map{chrom, prefix,exon_f -> [groupKey(chrom,chunks),exon_f]}
                .groupTuple(by:0)
                .map {tpl -> [tpl[0],tpl[1]]}
            ,by:0
            )
            .map { chrom, firstPasslist, secondPasslist -> [chrom, firstPasslist + secondPasslist] } | collect_exon_include_counts_as_mtx_perChr | set{exon_include_mtx}

            collect_exon_include_mtx_as_h5ad(exon_include_mtx.chrom_mtx | collect, 'exons_include_mtx')

        firstPass_exon_grouped_formatted_ch
            .combine(bam_nums_perChr_ch,by:0)
            .map{chrom, include_f,exclude_f,chrom_sample_size -> [groupKey(chrom,chrom_sample_size),exclude_f]}
            .groupTuple(by:0)
            .map {tpl -> [tpl[0],tpl[1]]}
            .combine(
            secondPass_exon_grouped_formatted_ch
                .map{chrom, prefix,exon_f -> [groupKey(chrom,chunks),exon_f]}
                .groupTuple(by:0)
                .map {tpl -> [tpl[0],tpl[1]]}
            ,by:0
            )
            .map { chrom, firstPasslist, secondPasslist -> [chrom, firstPasslist + secondPasslist] } | collect_exon_exclude_counts_as_mtx_perChr | set{exon_exclude_mtx}

            collect_exon_exclude_mtx_as_h5ad(exon_exclude_mtx.chrom_mtx | collect, 'exons_exclude_mtx')

    /////////////////////////////////////////////////////////
    //////END: COLLECTION INTRON/EXON GROUPED COUNTS////////////
    /////////////////////////////////////////////////////////
}


////////////////////////////////
//////chrM workflows///////////
///////////////////////////////
// chrM runs with model construction once per sample; its counts are split by CB group afterwards.
workflow isoquant_chrM {
  take:
    isoquant_preprocess_bam_perChr_ch   // (chrom, sample_id, bam, bai), chrM only
    sample_groups_ch                    // (sample_id, cb_grouping, [groups])
    group_sizes_ch                      // (group, number of samples with cells in the group)
  main:
    ///////////////////////////////////////////////////////
    //////////////////A-FIRST PASS/////////////////////////
    ///////////////////////////////////////////////////////
    isoquant_firstpass_output_ch=run_isoquant_firstPass_withmodelconstruction(isoquant_preprocess_bam_perChr_ch, params.genedb_f, params.genome_fasta_f, params.genome_fasta_f + ".fai")

    isoquant_firstpass_output_ch
      .map{chrom,sample_id,isoquant_tar,isoquant_input_bam -> [sample_id,chrom,isoquant_tar]}
      .join(sample_groups_ch.map{sample_id,cb_grouping,groups -> [sample_id,cb_grouping]})
      .map{sample_id,chrom,isoquant_tar,cb_grouping -> [chrom,sample_id,isoquant_tar,cb_grouping]}
      .set{replace_novel_names_input_ch}

    //Updating names of novel transcript so they don't clash between samples, and splitting the counts by CB group
    isoquant_output_novel_names_ch=replace_novel_names_firstPass_singlenovelname(replace_novel_names_input_ch)

    ///////////////////////////////////////////////////////
    //////////////////END: FIRST PASS//////////////////////
    ///////////////////////////////////////////////////////

    ////////////////////////////////////////////////////////////
    //////////////////B-OUTPUT CHANNELs/////////////////////////
    ////////////////////////////////////////////////////////////
    // One item per (group, sample)
    isoquant_output_novel_names_ch
      .map{chrom,sample_id,tar -> [sample_id,chrom,tar]}
      .combine(sample_groups_ch.map{sample_id,cb_grouping,groups -> [sample_id,groups]}, by:0)
      .flatMap{sample_id,chrom,tar,groups -> groups.collect{group -> [group,chrom,tar]}}
      .set{renamed_by_group_ch}

    // (group, chrom, tars, patterns): one tar per sample in the group
    def collect_input = { kind ->
      renamed_by_group_ch
        .combine(group_sizes_ch, by:0)
        .map{group,chrom,tar,n -> [groupKey(group_chrom_key(group,chrom),n),group,chrom,tar,"*.${chrom}.${group}.discovered_${kind}_grouped_tag_CB_counts.linear.tsv".toString()]}
        .groupTuple(by:0)
        .map{key,groups,chroms,tars,patterns -> [groups[0],chroms[0],tars,patterns]}
    }
    output_isoform_counts_ch = collect_input('transcript')
    output_gene_counts_ch = collect_input('gene')

    // (group, tars): GTFs come from every sample in the group
    renamed_by_group_ch
      .combine(group_sizes_ch, by:0)
      .map{group,chrom,tar,n -> [groupKey(group,n),group,tar]}
      .groupTuple(by:0)
      .map{key,groups,tars -> [groups[0],tars]}
      .set{output_gtf_tars_ch}

    ///////////////////////////////////////////////////////
    //////////////////END: OUTPUT CHANNELS/////////////////
    ///////////////////////////////////////////////////////

  emit:
    isoform_counts=output_isoform_counts_ch
    gene_counts=output_gene_counts_ch
    gtf_tars=output_gtf_tars_ch
}

///////////////////////////////////////////////
/////////////COLLECTION WORKFLOWS//////////////
///////////////////////////////////////////////
workflow collect_gene_isoform_counts_perChr_wf {
  take:
    isoform_counts_ch   // (group, chrom, tars, patterns)
    gene_counts_ch      // (group, chrom, tars, patterns)
    grouped
    n_chroms
  main:

    //Collecting isoform as MTX
    isoform_mtx=collect_isoform_counts_as_mtx_perChr(isoform_counts_ch,'isoform','transcript',params.gtf_f,grouped)
    gene_mtx=collect_gene_counts_as_mtx_perChr(gene_counts_ch,'gene','gene',params.gtf_f,grouped)

    // (group, [per-chromosome MTX dirs])
    def by_group = { chrom_mtx_ch ->
      chrom_mtx_ch
        .map{group,mtx_dir -> [groupKey(group,n_chroms),group,mtx_dir]}
        .groupTuple(by:0)
        .map{key,groups,mtx_dirs -> [groups[0],mtx_dirs]}
    }
    isoform_mtx_by_group_ch = by_group(isoform_mtx.chrom_mtx)
    gene_mtx_by_group_ch = by_group(gene_mtx.chrom_mtx)

    isoform_mtx_by_group_ch
      .multiMap{group,mtx_dirs ->
        mtx: mtx_dirs
        publish_dir: group_results_dir(group,grouped) + 'counts/isoform/H5AD/'
      }
      .set{isoform_h5ad_in}
    gene_mtx_by_group_ch
      .multiMap{group,mtx_dirs ->
        mtx: mtx_dirs
        publish_dir: group_results_dir(group,grouped) + 'counts/gene/H5AD/'
      }
      .set{gene_h5ad_in}

    isoform_h5ad=collect_isoform_mtx_as_h5ad(isoform_h5ad_in.mtx, 'isoforms', isoform_h5ad_in.publish_dir)
    gene_h5ad=collect_gene_mtx_as_h5ad(gene_h5ad_in.mtx, 'genes', gene_h5ad_in.publish_dir)
  emit:
    isoform_h5ad=isoform_h5ad.h5ad_file
    isoform_mtx=isoform_mtx_by_group_ch
    gene_h5ad=gene_h5ad.h5ad_file
    gene_mtx=gene_mtx_by_group_ch

}
workflow collect_output_wf {

  take:
    isoform_counts_ch   // (group, chrom, tars, patterns)
    gene_counts_ch      // (group, chrom, tars, patterns)
    gtf_tars_ch         // (group, renamed tars)
    grouped
    n_chroms
  main:
    ///////////////////////////////////////////////////////
    //////////////////B-COLLECTING OUTPUT/////////////////////////
    ///////////////////////////////////////////////////////
    //Collect counts as MTX/H5AD
    isoform_gene_mtx_h5ad=collect_gene_isoform_counts_perChr_wf(isoform_counts_ch,gene_counts_ch,grouped,n_chroms)

    ///5-Collecting transcript model GTFs, one set per group
    gtf_tars_ch
      .join(isoform_gene_mtx_h5ad.isoform_mtx.map{group,mtx_dirs -> [group,mtx_dirs.collect{mtx_dir -> "${mtx_dir}/genes.tsv"}]})
      .multiMap{group,tars,mtx_isoform_fs ->
        tars: tars
        mtx_isoform_fs: mtx_isoform_fs
        publish_dir: group_results_dir(group,grouped) + 'gtf/'
      }
      .set{gtf_in}
    gtfs=collect_gtfs(gtf_in.tars,params.gtf_f,gtf_in.mtx_isoform_fs,gtf_in.publish_dir)
}
workflow isoquant_twopass_chunked_wf {
  take:
    isoquant_preprocess_bam_perChr_ch   // (chrom, sample_id, bam, bai), chrM excluded
    sample_groups_ch                    // (sample_id, cb_grouping, [groups])
    group_sizes_ch                      // (group, number of samples with cells in the group)
    nonchrM_chroms                      // chromosomes handled here
    chrom_sizes_f
    chunks
    grouped
  main:
    // One row per sample: (sample_id, bam, bai, cb_grouping, [groups])
    isoquant_preprocess_bam_perChr_ch
      .map{chrom,sample_id,bam,bai -> [sample_id,bam,bai]}
      .unique()
      .join(sample_groups_ch)
      .set{sample_info_ch}

    ///////////////////////////////////////////////////////
    //////////////////A-FIRST PASS/////////////////////////
    ///////////////////////////////////////////////////////
    if (params.firstpass_mode == 'per_sample') {
        // Run isoquant once per sample on the full BAM; it writes one tar per chromosome (<sample_id>.<chrom>.tar)
        per_sample_firstpass_ch = run_isoquant_firstPass_perSample(
            sample_info_ch.map{sample_id,bam,bai,cb_grouping,groups -> tuple(sample_id,bam,bai,cb_grouping)},
            nonchrM_chroms, params.genedb_f, params.genome_fasta_f, params.genome_fasta_f + ".fai")
        isoquant_firstpass_output_ch = per_sample_firstpass_ch
            .flatMap { sample_id, tars, bam ->
                (tars instanceof List ? tars : [tars]).collect { tar ->
                    def chrom = tar.name.substring(sample_id.length() + 1, tar.name.length() - '.tar'.length())
                    tuple(chrom, sample_id, tar, bam)
                }
            }
    } else {
        isoquant_firstpass_output_ch = run_isoquant_firstPass(isoquant_preprocess_bam_perChr_ch, params.genedb_f, params.genome_fasta_f, params.genome_fasta_f + ".fai")
    }

    // Count tables in the first-pass tars: per_sample splits them by CB group, per_chr has the default group only
    def firstpass_pattern = { group, chrom, kind ->
        (params.firstpass_mode == 'per_sample' ?
            "*.${chrom}.${group}.${kind}_grouped_tag_CB_counts.linear.tsv" :
            "*.${chrom}.${kind}_grouped_tag_CB_counts.linear.tsv").toString()
    }

    // First-pass output per (group, chrom, sample)
    isoquant_firstpass_output_ch
      .map{chrom,sample_id,tar,bam -> [sample_id,chrom,tar]}
      .combine(sample_info_ch, by:0)
      .flatMap{sample_id,chrom,tar,bam,bai,cb_grouping,groups ->
        groups.collect{group -> [group,chrom,sample_id,tar,bam,bai,cb_grouping]}}
      .set{firstpass_by_group_ch}

    // One merged model-construction BAM per (group, chrom), from every sample with cells in the group
    firstpass_by_group_ch
      .combine(group_sizes_ch, by:0)
      .map{group,chrom,sample_id,tar,bam,bai,cb_grouping,n ->
        [groupKey(group_chrom_key(group,chrom),n),group,chrom,sample_id,tar,bam,bai,cb_grouping]}
      .groupTuple(by:0)
      .map{key,groups,chroms,sample_ids,tars,bams,bais,cb_groupings -> [groups[0],chroms[0],sample_ids,tars,bams,bais,cb_groupings]}
      .set{ model_construction_bam_input_ch }
    model_construction_bam_ch=create_model_construction_bam_perChr(model_construction_bam_input_ch, params.isoquant_exclusion_regions_bed ?: '')
    // model_construction_bam_ch: [group, chrom, merged_bam, merged_bai]
    ////////////////////////////////////////////////////////////
    //////////////////END: A-FIRST PASS/////////////////////////
    ////////////////////////////////////////////////////////////

    ///////////////////////////////////////////////////////
    //////////////////B-SECOND PASS/////////////////////////
    ///////////////////////////////////////////////////////
    ///sharding: one job per (group, chrom) on the merged BAM
    mapped_unmapped_ch=find_mapped_and_unmapped_regions_perChr(model_construction_bam_ch,chrom_sizes_f)

    model_construction_bam_ch
    .combine(mapped_unmapped_ch.unmapped_bed,by:[0,1])
    .set { modelconstructionBam_unmappedbed_tuples_ch }

    suggested_splits_ch=suggest_splits_binarySearch_merged(modelconstructionBam_unmappedbed_tuples_ch,chunks,chrom_sizes_f)

    // Chunk regions per (group, chrom). Grouped runs prefix the group to the chunk name, so chunk names
    // (and the novel transcript IDs derived from them) are unique across groups.
    suggested_splits_ch.map { group, chrom, onebased_bed, onebased_list, splits_bed ->
        def regions = file(splits_bed).text.split('\n')   // Read file content and split into lines
            .findAll { it }                               // Remove empty lines
            .collect { line ->
                def cols = line.split('\t')
                def formattedRegion = cols[0]+":"+cols[1]+"-"+cols[2]
                def programmaticRegion = cols[0]+"_"+cols[1]+"_"+cols[2]
                [formattedRegion, grouped ? "${group}__${programmaticRegion}".toString() : programmaticRegion]
            }
        [group, chrom, regions]
    }.set { chunk_regions_ch }

    chunk_regions_ch
      .flatMap{group,chrom,regions -> regions.collect{region -> [group,chrom,region[0],region[1]]}}
      .set {chrom_region_ch}
    chunk_regions_ch
      .map{group,chrom,regions -> [group,chrom,regions.size()]}
      .set {region_counts_ch}

    /// Splitting merged BAM per chunk
    model_construction_bam_ch
      .combine(chrom_region_ch,by:[0,1])
      .set {modelconstructionBam_Region_tuple_ch}
    modelconstructionRegionBam=split_bam_perChunk(modelconstructionBam_Region_tuple_ch,"model_construction_reads")


    ///Runnning second pass with merged single-BAM per chunk
    modelconstructionRegionBam
    .map {group, chrom, bam, bai, formattedRegion, programmaticRegion, counts_f  -> [group, chrom, bam, bai, formattedRegion, programmaticRegion ] }
    .set {isoquant_chunked_input}

    isoquant_secondpass_output_ch=run_isoquant_chunked_merged(isoquant_chunked_input, params.genedb_f, params.genome_fasta_f, params.genome_fasta_f + ".fai")

    //1-Updating names of novel transcript so they don't clash between chunks
    isoquant_output_novel_names_ch=replace_novel_names(isoquant_secondpass_output_ch)
    // isoquant_output_novel_names_ch: [group, chrom, programmaticRegion, renamed_tar]


    ////////////////////////////////////////////////////////////
    //////////////////B-OUTPUT CHANNELs/////////////////////////
    ////////////////////////////////////////////////////////////
    // Per (group, chrom): one first-pass tar per sample in the group + one renamed tar per chunk
    region_counts_ch
      .combine(group_sizes_ch, by:0)
      .map{group,chrom,n_regions,n_samples -> [group,chrom,n_samples+n_regions]}
      .set{count_sizes_ch}

    def collect_input = { kind, secondpass_pattern ->
      firstpass_by_group_ch
        .map{group,chrom,sample_id,tar,bam,bai,cb_grouping -> [group,chrom,tar,firstpass_pattern(group,chrom,kind)]}
        .mix(isoquant_output_novel_names_ch.map{group,chrom,programmaticRegion,tar -> [group,chrom,tar,secondpass_pattern]})
        .combine(count_sizes_ch, by:[0,1])
        .map{group,chrom,tar,pattern,n -> [groupKey(group_chrom_key(group,chrom),n),group,chrom,tar,pattern]}
        .groupTuple(by:0)
        .map{key,groups,chroms,tars,patterns -> [groups[0],chroms[0],tars,patterns]}
    }
    //Transcript-level and gene-level counts from first and second passes
    output_isoform_counts_ch = collect_input('transcript', "*.discovered_transcript_grouped_tag_CB_counts.linear.noknown.tsv")
    output_gene_counts_ch = collect_input('gene', "*.discovered_gene_grouped_tag_CB_counts.linear.tsv")

    //Transcript models GTFs from second-pass renamed tars: (group, tars) once all of the group's chunks are done
    region_counts_ch
      .map{group,chrom,n_regions -> [groupKey(group,nonchrM_chroms.size()),group,n_regions]}
      .groupTuple(by:0)
      .map{key,groups,n_regions -> [groups[0],n_regions.sum()]}
      .set{region_totals_ch}
    isoquant_output_novel_names_ch
      .map{group,chrom,programmaticRegion,tar -> [group,tar]}
      .combine(region_totals_ch, by:0)
      .map{group,tar,total -> [groupKey(group,total),group,tar]}
      .groupTuple(by:0)
      .map{key,groups,tars -> [groups[0],tars]}
      .set{output_gtf_tars_ch}

    ///////////////////////////////////////////////////////
    //////////////////END: OUTPUT CHANNELS/////////////////
    ///////////////////////////////////////////////////////

  emit:
    isoform_counts=output_isoform_counts_ch
    gene_counts=output_gene_counts_ch
    gtf_tars=output_gtf_tars_ch

}

workflow ISOQUANT_TWOPASS_WF {

  take:
    fullBam_ch
  main:
    // Optional sample-sheet column cb_grouping: per-sample TSV of CB<TAB>group. When given, transcript
    // discovery (second pass) and count collection run per group, pooling all samples with cells in it,
    // and results go to results/<group>/. Without it, everything is one group (params.default_group).
    def grouped = false
    def sample_groups_ch = null
    if (fullBam_ch == 'independent workflow'){
      def samplesheet_header = file(params.input_samples_path).readLines()[0].split(',') as List
      if ('cb_grouping' in samplesheet_header) {
        if (!('mapped_bam' in samplesheet_header)) {
          error "ERROR: the cb_grouping column needs a mapped_bam column (one BAM per sample_id): ${params.input_samples_path}"
        }
        if (params.firstpass_mode != 'per_sample') {
          error "ERROR: cb_grouping needs --firstpass_mode per_sample (got '${params.firstpass_mode}')"
        }
        grouped = true
      }
      if ('mapped_bam' in samplesheet_header) {
        // User-supplied BAMs are used as given. IsoQuant expects BAMs without
        // supplementary alignments (samtools view -F 2048), as produced elsewhere in the pipeline.
        Channel
          .fromPath(params.input_samples_path)
          .splitCsv(sep: ',', header: true)
          .map { it -> [it.sample_id, it.mapped_bam, it.mapped_bam + ".bai"] }
          .set { fullBam_ch }
        if (grouped) {
          def rows = file(params.input_samples_path).splitCsv(sep: ',', header: true)
          def missing = rows.findAll { !it.cb_grouping?.trim() }.collect { it.sample_id }
          if (missing) {
            error "ERROR: cb_grouping is empty for ${missing.size()} sample(s) (e.g. ${missing.take(5).join(', ')}). Give every row a cb_grouping file, or leave the column out."
          }
          def duplicated = rows.collect { it.sample_id }.countBy { it }.findAll { id, n -> n > 1 }.keySet()
          if (duplicated) {
            error "ERROR: with cb_grouping every sample_id must appear once; repeated: ${duplicated.take(5).join(', ')}"
          }
          sample_groups_ch = Channel.fromList(rows.collect { row ->
            def cb_grouping = row.cb_grouping.trim()
            [row.sample_id, cb_grouping, read_cb_groups(cb_grouping)]
          })
        }
      } else {
        // IsoQuant always gets BAMs without supplementary alignments.
        def deconv_dir_path = file("${params.results_output}deconvolution/bam/")
        if (deconv_dir_path.exists()) {
          // Every pool (single- or multi-donor) was split into <sample>_donorN BAMs.
          // Only take donor BAMs that exist: pools failing CHECK_VIREO or donors with
          // no cells have none.
          Channel
            .fromPath(params.input_samples_path)
            .splitCsv(sep: ',', header: true)
            .flatMap { it ->
              def sample_id = it.sample_id
              def bams = files("${params.results_output}deconvolution/bam/${sample_id}_donor*.nosupplementary.bam")
              if (bams.isEmpty()) {
                log.warn "No deconvolved BAMs found for ${sample_id} in ${params.results_output}deconvolution/bam/; skipping"
              }
              bams.collect { bam -> tuple(bam.simpleName, bam, file("${bam}.bai")) }
            }
            .set { fullBam_ch }
        } else {
          // No deconvolution run: use the pool-level no-supplementary BAMs.
          Channel
            .fromPath(params.input_samples_path)
            .splitCsv(sep: ',', header: true)
            .map { it ->
              def sample_id = it.sample_id
              def bam_path = "${params.results_output}qc/mapped/${sample_id}.mapped.realcells_only.nosupplementary.bam"
              [sample_id, file(bam_path), file("${bam_path}.bai")]
            }
            .set { fullBam_ch }
        }
      }
    }
    if (!grouped) {
      // Ungrouped: every cell of every sample is in params.default_group
      sample_groups_ch = fullBam_ch.map { sample_id, bam, bai -> [sample_id, 'NO_GROUPING', [params.default_group]] }
    }

    // (group, number of samples with cells in the group)
    sample_groups_ch
      .flatMap { sample_id, cb_grouping, groups -> groups.collect { group -> [group, sample_id] } }
      .groupTuple(by: 0)
      .map { group, sample_ids -> [group, sample_ids.size()] }
      .set { group_sizes_ch }

    def chromosomes_list = ['chr1', 'chr2', 'chr3', 'chr4', 'chr5', 'chr6', 'chr7', 'chr8', 'chr9',
                            'chr10', 'chr11', 'chr12', 'chr13', 'chr14', 'chr15', 'chr16', 'chr17',
                            'chr18', 'chr19', 'chr20', 'chr21', 'chr22', 'chrX', 'chrY','chrM']
    def nonchrM_chroms = chromosomes_list.findAll { it != 'chrM' }

    if(params.chunks) {
    chrom_sizes_f=params.nf_basedir+"data/hg38.chrom.sizes"
    }

    chrom_ch=chroms(chromosomes_list)

    preprocessed_bam_perChr_ch=chrom_ch.combine(fullBam_ch)

    //Processing chrM separately
    preprocessed_bam_perChr_ch.filter{chrom,sample_id,bam,bai -> chrom=="chrM"}.set{preprocessed_bam_chrM_ch}
    chrM_output_chs=isoquant_chrM(preprocessed_bam_chrM_ch,sample_groups_ch,group_sizes_ch)

    //Processing other chromosomes separately
    preprocessed_bam_perChr_ch.filter{chrom,sample_id,bam,bai -> chrom!="chrM"}.set{preprocessed_bam_nochrM_ch}
    nochrM_output_chs=isoquant_twopass_chunked_wf(preprocessed_bam_nochrM_ch,sample_groups_ch,group_sizes_ch,nonchrM_chroms,chrom_sizes_f,params.chunks,grouped)

    // GTF inputs per group: second-pass chunks + chrM
    nochrM_output_chs.gtf_tars
      .join(chrM_output_chs.gtf_tars, remainder: true)
      .map { group, chunk_tars, chrM_tars -> [group, (chunk_tars ?: []) + (chrM_tars ?: [])] }
      .set { gtf_tars_ch }

    //Collecting output: MTX, H5AD, GTF
    collect_output_wf(
    (nochrM_output_chs.isoform_counts).mix(chrM_output_chs.isoform_counts),
    (nochrM_output_chs.gene_counts).mix(chrM_output_chs.gene_counts),
    gtf_tars_ch,
    grouped,
    chromosomes_list.size()
    )
}
