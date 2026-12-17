# LORI: long-read informatics pipeline for single-cell RNA-seq data
<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/images/lori-logo-dark.svg">
    <img src="docs/images/lori-logo.svg" alt="LORI: Long-read informatics pipeline for single-cell RNA-seq" width="460">
  </picture>
</p>
A Nextflow pipeline for large-scale processing of PacBio Kinnex single-cell (10x Genomics 3') long-read RNA-seq data. It takes HiFi reads from the sequencer and produces per-cell gene and isoform count matrices, an extended transcript annotation, and optional donor deconvolution of multiplexed pools, transcript quality control and protein domain annotation.

## Overview

The pipeline has five major components:

1. **Read processing**: de-concatenation of Kinnex reads, primer removal, tag extraction, polyA refinement, cell barcode correction, PCR deduplication and genome alignment.
2. **Donor deconvolution**: genotype-based demultiplexing of pooled samples into per-donor BAMs, with optional pool QC and donor identification against reference genotypes or short-read barcodes.
3. **Transcriptome building**: highly parallelised transcript discovery with IsoQuant, using reads from all samples in the study pooled together. Produces a study-wide extended transcript annotation and per-cell gene and isoform count matrices against it.
4. **Transcript QC**: SQANTI3 classification and rule-based filtering of the transcript models.
5. **Protein domain annotation**: Pfam domain search on the proteins predicted from the filtered transcripts.

Entry points (selected with `-entry`):

| Entry point | Purpose |
|---|---|
| `full` | Runs read processing, then optionally deconvolution and transcriptome building, in one go. |
| `bam_processing_wf` | Read processing only: HiFi reads to deduplicated, mapped BAMs. |
| `dedup_only_wf` | Re-runs deduplication from existing barcode-corrected BAMs. |
| `mapping_only_wf` | Re-runs mapping from existing deduplicated BAMs. |
| `deconvolution_wf` | Splits pooled, mapped BAMs into per-donor BAMs and assigns donor identities. |
| `isoquant_twopass_wf` | Study-wide transcriptome building from mapped BAMs, optionally per user-defined cell groups. |
| `sqanti3` | Transcript QC and filtering of the transcriptome GTF. |
| `pfam_annotation_wf` | Pfam domain annotation of the SQANTI3-filtered transcripts. |

## Running the pipeline

```bash
nextflow run isoseq2.nf \
    -entry <entry_point> \
    -params-file params.yaml \
    -c exec.config \
    -resume
```

- `params.yaml` holds the pipeline parameters described below. Values in this file override the defaults in `conf/default_params.conf`. Several of those defaults are site-specific paths, so set every file path you need explicitly.
- `exec.config` (optional) holds executor settings such as queue, memory and CPU limits. Resource defaults per step are in `conf/base.config`. See the [Nextflow configuration documentation](https://www.nextflow.io/docs/latest/config.html).
- Software runs in Singularity containers. Singularity must be available on the compute nodes.

Example `params.yaml`:

```yaml
results_output: "/path/to/output/"      # must end with "/"
input_samples_path: "/path/to/samples.csv"
genome_fasta_f: "/path/to/GRCh38.fa"
gtf_f: "/path/to/gencode.v46.annotation.gtf"
run_mode: "with_quant"
run_deconvolution: "TRUE"
```

General conventions:

- Directory parameters (`results_output`, `nf_basedir`) must end with `/`.
- On/off switches take the string `"TRUE"`. Any other value, or leaving the parameter unset, turns the option off.
- The genome must be GRCh38 with `chr`-prefixed chromosome names. Transcriptome building covers chr1-22, chrX, chrY and chrM.
- All BAM inputs must have a `.bai` index next to them (`<file>.bam.bai`).
- `run_mode` must be `with_quant` or `pre_quant` for every entry point. The pipeline stops at startup otherwise.

### Sample sheet

All entry points except `sqanti3` and `pfam_annotation_wf` read a comma-separated sample sheet given by `input_samples_path`. One row per sample (sequencing pool). The columns used depend on the entry point:

| Column | Used by | Description |
|---|---|---|
| `sample_id` | all | Unique sample/pool identifier. Used in all output file names and appended to cell barcodes. |
| `long_read_path` | `full`, `bam_processing_wf` | Path to the HiFi reads BAM from the sequencer. |
| `nr_samples_multiplexed` | `full` with deconvolution, `deconvolution_wf` | Number of donors pooled in the sample. Pools with `1` are not deconvolved but are renamed to a single donor so outputs are consistent. |
| `mapped_bam` | `deconvolution_wf`, `isoquant_twopass_wf` (optional) | Path to a user-supplied mapped BAM, used instead of earlier pipeline outputs. |
| `cb_grouping` | `isoquant_twopass_wf` (optional) | Path to a per-sample cell-group file (see [Cell groups](#cell-groups)). |

Example:

```csv
sample_id,long_read_path,nr_samples_multiplexed
POOL01,/data/m84047_250327_173348_s2.hifi_reads.bcM0001.bam,3
POOL02,/data/m84047_250327_173348_s2.hifi_reads.bcM0002.bam,1
```

### Cell barcode and sample naming

Cell barcodes are made unique across samples. After deduplication the `CB` tag becomes `<barcode>_<sample_id>`. After deconvolution it becomes `<barcode>_<sample_id>_donor<N>`, and each per-donor BAM is treated as its own sample named `<sample_id>_donor<N>`. These are the cell identifiers that appear in the count matrices.

## Output directory layout

All outputs are written under `results_output`:

```
<results_output>/
├── qc/                      read processing outputs (BAMs and QC reports)
│   ├── lima_reports/
│   ├── correct/
│   ├── dedup/
│   └── mapped/
├── deconvolution/           per-donor BAMs and donor assignment
│   ├── bam/
│   ├── mpileup/
│   ├── cellsnp/
│   ├── vireo/
│   ├── sample_assignment/
│   └── pools_donor_count_mismatch_check.tsv
└── results/                 transcriptome, counts and annotation
    ├── counts/              (or <group>/counts/ with cell groups)
    ├── gtf/                 (or <group>/gtf/ with cell groups)
    ├── counts_sqanti3/
    └── transcript_info/
        ├── sqanti3/
        └── pfam/
```

The contents of each directory are described with the entry point that produces it.

---

## Entry points

### `full`

Runs read processing on every sample, then, depending on parameters, donor deconvolution and transcriptome building. This is the recommended entry point for a new dataset.

- `run_deconvolution: "TRUE"` adds deconvolution after mapping, and transcriptome building then runs on the per-donor BAMs.
- `run_mode: "with_quant"` adds transcriptome building. With `pre_quant` the run stops after read processing (and deconvolution, if enabled).

**Input:** sample sheet with `sample_id` and `long_read_path`, plus `nr_samples_multiplexed` when deconvolution is enabled.

**Parameters:** all parameters of `bam_processing_wf`, plus `run_mode` and `run_deconvolution`. With deconvolution, the parameters of `deconvolution_wf`. With `with_quant`, the parameters of `isoquant_twopass_wf` (cell groups are not available from this entry point).

**Output:** `qc/` as for `bam_processing_wf`. `deconvolution/` when deconvolution is enabled. `results/counts/` and `results/gtf/` when `run_mode` is `with_quant`.

### `bam_processing_wf`

Converts HiFi reads into deduplicated, barcode-corrected, genome-aligned BAMs.

**Input:** sample sheet with `sample_id` and `long_read_path`.

**Parameters:**

| Parameter | Description |
|---|---|
| `results_output` | Output directory. |
| `input_samples_path` | Sample sheet. |
| `skera_primers` | Kinnex (MAS-Seq) adapter FASTA. [Download](https://downloads.pacbcloud.com/public/dataset/MAS-Seq/REF-MAS_adapters/MAS-Seq_Adapter_v1/mas16_primers.fasta). |
| `tenx_primers` | 10x primer FASTA. [Download](https://downloads.pacbcloud.com/public/dataset/MAS-Seq/REF-10x_primers/). |
| `threeprime_whitelist` | 10x cell barcode whitelist. [Download](https://downloads.pacbcloud.com/public/dataset/MAS-Seq/REF-10x_barcodes). |
| `genome_fasta_f` | Reference genome FASTA. |
| `min_polya_length` | Minimum polyA tail length to keep a read. Default `20`. |
| `barcode_correction_method` | Cell calling method: `percentile` or `knee`. Default `percentile`. |
| `barcode_correction_percentile` | Percentile cutoff for cell calling. Only used with `percentile`. Default `98`. |
| `max_reads_per_barcode` | Barcodes with more reads than this are treated as artefacts and removed. Default `500000`. |
| `number_of_chunks` | Number of barcode chunks per sample processed in parallel during deduplication and mapping. Default `10`. |
| `dedup_batch_size` | Batch size for deduplication. Default `5000000`. |
| `min_umi_barcodes` | Only barcodes with at least this many UMIs are aligned. Leave unset or `0` to align all barcodes. Default `1000`. |

**Output:**

| Path | Contents |
|---|---|
| `qc/lima_reports/<sample_id>.lima.summary` | Primer removal summary. |
| `qc/correct/<sample_id>.dropped_barcodes.txt` | Barcodes removed by `max_reads_per_barcode`. |
| `qc/dedup/<sample_id>.dedup.bam` | Deduplicated, unaligned reads. |
| `qc/dedup/<sample_id>.dedup.json`, `.dedup.tsv` | Per-barcode read and UMI statistics after deduplication. |
| `qc/dedup/<sample_id>.min_umi_barcodes.txt` | Barcodes passing `min_umi_barcodes` (when set). |
| `qc/mapped/<sample_id>.mapped.realcells_only.bam` | All alignments. |
| `qc/mapped/<sample_id>.mapped.realcells_only.supplementary.bam` | Supplementary alignments only. |
| `qc/mapped/<sample_id>.mapped.realcells_only.nosupplementary.bam` | Alignments without supplementary records. This is the input used for transcriptome building. |

### `dedup_only_wf`

Re-runs deduplication and the post-deduplication statistics for samples whose barcode correction is already done.

**Input:** sample sheet with `sample_id`. Reads `qc/correct/<sample_id>.corrected.sorted.bam` (and its index) from `results_output`.

**Parameters:** `results_output`, `input_samples_path`, `number_of_chunks`, `dedup_batch_size`, `barcode_correction_method`, `barcode_correction_percentile`, `min_umi_barcodes`.

**Output:** the `qc/dedup/` files listed for `bam_processing_wf`.

### `mapping_only_wf`

Re-runs alignment for samples that are already deduplicated, for example after changing `min_umi_barcodes` or the reference genome.

**Input:** sample sheet with `sample_id`. Reads `qc/dedup/<sample_id>.dedup.bam` and its index from `results_output`.

**Parameters:** `results_output`, `input_samples_path`, `genome_fasta_f`, `number_of_chunks`, `barcode_correction_method`, `barcode_correction_percentile`, `min_umi_barcodes`.

**Output:** the `qc/mapped/` files and the `qc/dedup/` statistics listed for `bam_processing_wf`.

### `deconvolution_wf`

Demultiplexes pooled samples into per-donor BAMs using genotypes called from the reads. Optionally checks each pool for poorly separated donors and identifies each inferred donor by comparison to reference genotypes and/or short-read cell barcodes.

Pools with `nr_samples_multiplexed` of `1` skip demultiplexing: all their cells are assigned to `<sample_id>_donor0`.

**Input:** sample sheet with `sample_id` and `nr_samples_multiplexed`. BAMs are taken from:

- the `mapped_bam` column, if present. These should be full mapped BAMs (including supplementary alignments) with cell barcodes in the `CB` tag; or
- otherwise `qc/mapped/<sample_id>.mapped.realcells_only.bam` in `results_output`.

**Parameters:**

| Parameter | Description |
|---|---|
| `genome_fasta_f` | Reference genome FASTA. |
| `subset_regions_bed` | BED of regions in which variants are called for demultiplexing (for example coding regions). |
| `vireo_check` | `"TRUE"` to run pool QC. Pools that fail are excluded from splitting. Default `"TRUE"`. |
| `check_vireo_min_cells` | Pool QC: minimum cells per donor. `0` uses 10% of the pool's assigned cells instead. Default `100`. |
| `check_vireo_min_sites` | Pool QC: minimum shared sites for a donor pair to be compared. Default `200`. |
| `check_vireo_min_dp` | Pool QC: minimum read depth for a site to count. Default `5`. |
| `run_gtcheck` | `"TRUE"` to match inferred donors to reference genotype panels. Default `"TRUE"`. |
| `tsv_donor_panel_vcfs` | Tab-separated file with header `label` and `vcf_file_path`, one row per reference panel. Each VCF must have a `.csi` index. |
| `ZSCORE_THRESH` | Genotype match: minimum z-score for a confident match. Default `8`. |
| `ZSCORE_DIST_THRESH` | Genotype match: minimum z-score gap between the best and second-best match. Default `8`. |
| `run_barcode_check` | `"TRUE"` to match inferred donors to short-read samples by shared cell barcodes. Default `"TRUE"`. |
| `ref_barcode_list` | Tab-separated file without header: `<short-read sample ID>` and path to its Cell Ranger `barcodes.tsv.gz`. |
| `min_n_common_barcodes` | Barcode match: minimum number of shared barcodes. Default `200`. |
| `min_common_barcodes_percent` | Barcode match: minimum percentage of shared barcodes. Default `40`. |

A pool fails QC when at least one donor both has too few cells and is genetically too close to another donor in the pool, which usually means more donors were requested than are present.

**Output:**

| Path | Contents |
|---|---|
| `deconvolution/bam/<sample_id>_donor<N>.bam` | Per-donor BAM with all alignments. |
| `deconvolution/bam/<sample_id>_donor<N>.supplementary.bam` | Per-donor supplementary alignments. |
| `deconvolution/bam/<sample_id>_donor<N>.nosupplementary.bam` | Per-donor alignments without supplementary records. Used for transcriptome building. |
| `deconvolution/mpileup/` | Per-pool variant calls and cell barcode lists. |
| `deconvolution/cellsnp/cellsnp__<sample_id>/` | Per-cell allele counts. |
| `deconvolution/vireo/vireo__<sample_id>/` | Vireo results, including `donor_ids.tsv` (cell-to-donor assignment) and `GT_donors.vireo.vcf.gz` (inferred donor genotypes). |
| `deconvolution/pools_donor_count_mismatch_check.tsv` | Pool QC result per donor, with a `pool_verdict` column (`pass`/`fail`). Written when `vireo_check` is on. |
| `deconvolution/sample_assignment/donor_assignment.csv` | Combined donor identity table across all checks. Written when `run_gtcheck` or `run_barcode_check` is on. |
| `deconvolution/sample_assignment/gtmatch/` | Genotype matching results per pool and combined (`combined_*.csv`). |
| `deconvolution/sample_assignment/barcode_match/` | Barcode matching results: `combined_barcode_donor_assignments.csv`, `all_barcode_matches.tsv`, `multiple_good_barcode_matches.tsv`. |

### `isoquant_twopass_wf`

Builds a study-wide transcriptome with IsoQuant. Reads from every sample in the study are pooled so that novel transcripts are discovered from the combined evidence of all samples, rather than sample by sample. To make this feasible for large studies, the work is highly parallelised:

1. Each sample is first compared to the reference annotation, and reads that match known transcripts are assigned and counted.
2. The remaining reads, which may come from novel transcripts, are pooled across all samples, split by chromosome and then into smaller regions, and transcript discovery runs on each region in parallel.
3. The results are merged into one extended annotation (reference plus novel transcripts) and one set of per-cell gene and isoform count matrices covering the whole study.

**Input:** sample sheet with `sample_id`. BAMs are taken from, in order of precedence:

1. the `mapped_bam` column, if present. These BAMs must not contain supplementary alignments (for example filtered with `samtools view -F 2048`) and must carry cell barcodes in the `CB` tag;
2. otherwise, if `deconvolution/bam/` exists in `results_output`, all `<sample_id>_donor*.nosupplementary.bam` files for each sample. Samples without donor BAMs (for example failed pools) are skipped with a warning;
3. otherwise `qc/mapped/<sample_id>.mapped.realcells_only.nosupplementary.bam`.

**Parameters:**

| Parameter | Description |
|---|---|
| `gtf_f` | Reference annotation GTF (tested with GENCODE v46 and v50). |
| `genedb_f` | IsoQuant gene database built from `gtf_f` (see `scripts/create_genedb.py`). |
| `genome_fasta_f` | Reference genome FASTA, with a `.fai` index next to it. |
| `nf_basedir` | Path to this pipeline directory. Used to locate bundled reference data. |
| `chunks` | Number of regions each chromosome is split into for novel transcript discovery. Required. Default `16`. |
| `firstpass_mode` | `per_sample`: one known-transcript assignment job per sample. `per_chr`: one job per sample and chromosome (more jobs, less memory each). Default `per_sample`. |
| `isoquant_exclusion_regions_bed` | Optional BED of regions excluded from novel transcript discovery. `data/vdj_genes.bed` (immunoglobulin and T-cell receptor genes) is provided. |
| `local_ref_cache` | `true` to copy the reference to node-local storage before each IsoQuant job. Default `true`. |
| `default_group` | Name of the single cell group used when no cell groups are given. Default `all`. |

#### Cell groups

By default all cells from all samples are analysed together. To build a separate transcriptome for each group of cells (for example cell types), add a `cb_grouping` column to the sample sheet. Each row points to a tab-separated file without header:

```
AAACCCAAGAAACACT_POOL01_donor0	T_cell
AAACCCAAGAAACCAT_POOL01_donor0	B_cell
```

- Column 1 is the cell barcode exactly as it appears in the BAM `CB` tag. Column 2 is the group name.
- Group names may contain only letters, digits, `_` and `-`.
- A barcode may belong to only one group. Cells not listed are left out.
- Groups with the same name in different samples are combined.

Transcript discovery pools the reads of each group across all samples, and each group gets its own annotation and count matrices under `results/<group>/`. Known transcripts are assigned once per sample.

**Output** (`results/` without cell groups, `results/<group>/` with them):

| Path | Contents |
|---|---|
| `counts/isoform/H5AD/isoforms.h5ad` | Cell x transcript counts, all chromosomes, AnnData format. |
| `counts/gene/H5AD/genes.h5ad` | Cell x gene counts, all chromosomes, AnnData format. |
| `counts/isoform/MTX/<chrom>/` | Cell x transcript counts per chromosome: `matrix.mtx`, `barcodes.tsv`, `genes.tsv` (feature IDs). |
| `counts/gene/MTX/<chrom>/` | Cell x gene counts per chromosome, same format. |
| `gtf/extended_annotation.gtf` | Reference annotation plus all novel transcript models. |
| `gtf/transcript_models.gtf` | The subset of `extended_annotation.gtf` with transcripts that have counts. |

Transcript counts include reference transcripts and novel transcripts. Novel transcripts and genes are given IDs that are unique across the dataset.

### `sqanti3`

Runs SQANTI3 quality control on a transcript GTF and filters it with a rules file. By default it also restricts the isoform count matrices to transcripts that pass the filter.

**Input:** `sqanti3_gtf`, or by default `results/gtf/transcript_models.gtf` in `results_output`. No sample sheet is needed.

**Parameters:**

| Parameter | Description |
|---|---|
| `sqanti3_gtf` | GTF to analyse. Default `results/gtf/transcript_models.gtf`. Required when the transcriptome was built with cell groups. |
| `sqanti3_output_dir` | Output directory. Default `results/transcript_info/sqanti3/`. |
| `gtf_f` | Reference annotation GTF. |
| `genome_fasta_f` | Reference genome FASTA. |
| `cage_peak_f` | CAGE peak BED (for example refTSS). |
| `polya_sites` | PolyA site BED (for example PolyASite atlas). |
| `polya_f` | List of polyA motifs. |
| `sqanti_filter_json` | SQANTI3 rules filter definition. Default `conf/sqanti_filter.json`. |
| `sqanti3_num_chunks` | Number of parallel jobs the GTF is split into. Default `200`. |

**Output** (`<prefix>` is the input GTF file name without extension, for example `transcript_models`):

| Path | Contents |
|---|---|
| `results/transcript_info/sqanti3/sqanti3_qc/` | `<prefix>_classification.txt`, `<prefix>_corrected.gtf`, `.fasta`, `.faa` (predicted proteins), `TD2/` (ORF predictions) and the QC report. |
| `results/transcript_info/sqanti3/sqanti3_filter/` | `<prefix>_pass_isoforms.txt`, `<prefix>_corrected.filtered.gtf`, `<prefix>.filtered.gtf` and filtered `TD2/`. |
| `results/counts_sqanti3/<chrom>_filtered/` | Per-chromosome isoform MTX restricted to passing transcripts. Only when neither `sqanti3_gtf` nor `sqanti3_output_dir` is set. |
| `results/counts_sqanti3/isoform/H5AD/isoforms.h5ad` | AnnData version of the filtered isoform counts. Same condition. |

### `pfam_annotation_wf`

Translates the SQANTI3-filtered transcripts and searches the predicted proteins for Pfam domains.

**Input:** `results/transcript_info/sqanti3/sqanti3_filter/*_corrected.filtered.gtf` in `results_output`. No sample sheet is needed.

**Parameters:** `genome_fasta_f`, and `pfam_db` (Pfam-A HMM database, prepared with `hmmpress`).

**Output:**

| Path | Contents |
|---|---|
| `results/transcript_info/pfam/proteins.faa` | Predicted protein sequences. |
| `results/transcript_info/pfam/pfam.domtblout` | Per-domain hits (HMMER domain table). |
| `results/transcript_info/pfam/pfam.tblout` | Per-protein hits (HMMER table). |

---

## Parameter combinations and restrictions

- `run_mode` must be `with_quant` or `pre_quant`, whichever entry point is used. It only changes behaviour in `full`.
- `run_deconvolution` is only used by `full`. When it is `"TRUE"`, the sample sheet must contain `nr_samples_multiplexed`.
- `barcode_correction_method` must be `percentile` or `knee`. `barcode_correction_percentile` is ignored with `knee`.
- `chunks` must be set whenever transcriptome building runs.
- `cb_grouping` is only available with `isoquant_twopass_wf`, and requires:
  - a `mapped_bam` column in the sample sheet;
  - `firstpass_mode: per_sample`;
  - a `cb_grouping` file for every row;
  - each `sample_id` to appear only once.
- With `mapped_bam` in `isoquant_twopass_wf`, existing deconvolution outputs in `results_output` are ignored.
- `vireo_check`, `run_gtcheck` and `run_barcode_check` only apply when deconvolution runs. `tsv_donor_panel_vcfs` is required with `run_gtcheck`, and `ref_barcode_list` with `run_barcode_check`.
- `sqanti3` count filtering only runs with the default input and output locations (neither `sqanti3_gtf` nor `sqanti3_output_dir` set) and only applies to transcriptomes built without cell groups.
- `pfam_annotation_wf` reads SQANTI3 results from the default location, so it cannot be used after a `sqanti3` run with `sqanti3_output_dir` set. The input directory should contain a single filtered GTF.

## Parameter reference

Defaults are from `conf/default_params.conf`. Parameters marked "site-specific" have a default that points to local files, so set them for your environment.

| Parameter | Entry points | Default | Description |
|---|---|---|---|
| `results_output` | all | site-specific | Output directory, ending in `/`. |
| `input_samples_path` | all except `sqanti3`, `pfam_annotation_wf` | site-specific | Sample sheet (CSV). |
| `nf_basedir` | `full`, `isoquant_twopass_wf` | site-specific | Pipeline directory, ending in `/`. |
| `run_mode` | all (validated) | `pre_quant` | `with_quant` or `pre_quant`. Controls transcriptome building in `full`. |
| `run_deconvolution` | `full` | unset (off) | `"TRUE"` to run deconvolution in `full`. |
| `skera_primers` | `full`, `bam_processing_wf` | site-specific | Kinnex adapter FASTA. |
| `tenx_primers` | `full`, `bam_processing_wf` | site-specific | 10x primer FASTA. |
| `threeprime_whitelist` | `full`, `bam_processing_wf` | site-specific | 10x barcode whitelist. |
| `min_polya_length` | `full`, `bam_processing_wf` | `20` | Minimum polyA tail length. |
| `barcode_correction_method` | `full`, `bam_processing_wf`, `dedup_only_wf`, `mapping_only_wf` | `percentile` | `percentile` or `knee`. |
| `barcode_correction_percentile` | as above | `98` | Cell calling percentile (`percentile` method only). |
| `max_reads_per_barcode` | `full`, `bam_processing_wf` | `500000` | Barcodes above this read count are removed. |
| `number_of_chunks` | `full`, `bam_processing_wf`, `dedup_only_wf`, `mapping_only_wf` | `10` | Parallel chunks per sample for deduplication and mapping. |
| `dedup_batch_size` | `full`, `bam_processing_wf`, `dedup_only_wf` | `5000000` | Deduplication batch size. |
| `min_umi_barcodes` | `full`, `bam_processing_wf`, `dedup_only_wf`, `mapping_only_wf` | `1000` | Minimum UMIs for a barcode to be aligned. Unset or `0` aligns all. |
| `genome_fasta_f` | all except `dedup_only_wf` | site-specific | Reference genome FASTA (GRCh38, `chr` names, `.fai` index). |
| `subset_regions_bed` | `full` (deconvolution), `deconvolution_wf` | site-specific | Regions used for variant calling. |
| `vireo_check` | `full` (deconvolution), `deconvolution_wf` | `"TRUE"` | Pool QC on/off. |
| `check_vireo_min_cells` | as above | `100` | Pool QC minimum cells per donor (`0`: 10% of pool). |
| `check_vireo_min_sites` | as above | `200` | Pool QC minimum shared sites per donor pair. |
| `check_vireo_min_dp` | as above | `5` | Pool QC minimum read depth per site. |
| `run_gtcheck` | as above | `"TRUE"` | Genotype-based donor identification on/off. |
| `tsv_donor_panel_vcfs` | as above | site-specific | Reference genotype panels (`label`, `vcf_file_path`). |
| `ZSCORE_THRESH` | as above | `8` | Genotype match z-score threshold. |
| `ZSCORE_DIST_THRESH` | as above | `8` | Genotype match z-score gap threshold. |
| `run_barcode_check` | as above | `"TRUE"` | Barcode-based donor identification on/off. |
| `ref_barcode_list` | as above | site-specific | Short-read sample to `barcodes.tsv.gz` map. |
| `min_n_common_barcodes` | as above | `200` | Minimum shared barcodes for a match. |
| `min_common_barcodes_percent` | as above | `40` | Minimum percentage of shared barcodes for a match. |
| `gtf_f` | `full` (transcriptome building), `isoquant_twopass_wf`, `sqanti3` | site-specific | Reference annotation GTF. |
| `genedb_f` | `full` (transcriptome building), `isoquant_twopass_wf` | site-specific | IsoQuant gene database for `gtf_f`. |
| `chunks` | `full` (transcriptome building), `isoquant_twopass_wf` | `16` | Regions per chromosome for novel transcript discovery. |
| `firstpass_mode` | `full` (transcriptome building), `isoquant_twopass_wf` | `per_sample` | `per_sample` or `per_chr`. |
| `isoquant_exclusion_regions_bed` | `full` (transcriptome building), `isoquant_twopass_wf` | site-specific | Regions excluded from novel transcript discovery (optional). |
| `local_ref_cache` | `full` (transcriptome building), `isoquant_twopass_wf` | `true` | Cache reference files on node-local storage. |
| `default_group` | `full` (transcriptome building), `isoquant_twopass_wf` | `all` | Group name when no cell groups are given. |
| `sqanti3_gtf` | `sqanti3` | `results/gtf/transcript_models.gtf` | GTF to analyse. |
| `sqanti3_output_dir` | `sqanti3` | `results/transcript_info/sqanti3/` | SQANTI3 output directory. |
| `cage_peak_f` | `sqanti3` | site-specific | CAGE peak BED. |
| `polya_sites` | `sqanti3` | site-specific | PolyA site BED. |
| `polya_f` | `sqanti3` | site-specific | PolyA motif list. |
| `sqanti_filter_json` | `sqanti3` | `conf/sqanti_filter.json` | SQANTI3 filter rules. |
| `sqanti3_num_chunks` | `sqanti3` | `200` | Parallel SQANTI3 jobs. |
| `pfam_db` | `pfam_annotation_wf` | site-specific | Pfam-A HMM database (`hmmpress`ed). |

## Containers

Containers are set per process, by the `container` line in each module under `modules/`. Images are pulled by Singularity on first use and cached in `--singularity_cachedir`. Processes without a `container` line (IsoQuant, gene database, Pfam annotation, SQANTI3 input splitting and the matrix and publishing helpers) use the software available on the compute node.

| Container | Contents | Used by | Link |
|---|---|---|---|
| `omarelgarwany/lori-general:2` | IsoSeq, skera, lima, pbmm2, IsoQuant, samtools, bedtools, Python (pandas, pysam, scanpy) | read processing, deduplication, mapping (`modules/fltnc.nf`, `barcodes.nf`, `pbmm2.nf`) and `RETAG_SPLIT_BAM` | [Docker Hub](https://hub.docker.com/r/omarelgarwany/lori-general/tags?name=2) |
| `omarelgarwany/lori-deconv:2` | cellsnp-lite, vireoSNP, bcftools, samtools, htslib, Python (pandas, scipy) | deconvolution and donor matching (`modules/deconvolution.nf`, `mock_vireo.nf`, `match_gt.nf`, `matching_barcodes.nf`) and `INDEX_SPLIT_BAM` | [Docker Hub](https://hub.docker.com/r/omarelgarwany/lori-deconv/tags?name=2) |
| `quay.io/biocontainers/sinto:0.10.1--pyhdfd78af_0` | sinto | `SINTO_FILTERBARCODES` | [Quay.io](https://quay.io/repository/biocontainers/sinto?tab=tags) |
| `quay.io/biocontainers/sqanti3:6.0.1--hdfd78af_0` | SQANTI3 | `SQANTI3_QC_CHUNK`, `SQANTI3_QC_COMBINE`, `SQANTI3_FILTER` | [Quay.io](https://quay.io/repository/biocontainers/sqanti3?tab=tags) |

The two BioContainers images are pinned by digest in the modules, so the image used never changes even if the tag is rebuilt.
