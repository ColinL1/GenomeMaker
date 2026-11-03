# GenomeMaker

[![Alpha Release](https://img.shields.io/badge/release-alpha-orange)](https://github.com/ColinL1/GenomeMaker/releases)
[![Nextflow](https://img.shields.io/badge/Nextflow-%E2%89%A524.04.0-%233099C1)](https://www.nextflow.io/)
[![DSL2](https://img.shields.io/badge/DSL2-Compatible-brightgreen)](https://www.nextflow.io/docs/latest/dsl2.html)

A [Nextflow DSL2](https://www.nextflow.io/docs/latest/dsl2.html) pipeline for *de novo* assembly and annotation of eukaryotic genomes from Oxford Nanopore (ONT) long reads, from raw reads to an NCBI-ready submission. It handles host–symbiont samples: symbiont reads and contigs are separated from the host, and the symbiont bin is kept as its own output.

The defaults (taxa, BUSCO lineage, mitogenome reference) are set for a scleractinian coral with Symbiodiniaceae symbionts; for another organism, change the parameters listed under [Organism-specific settings](#organism-specific-settings).

## Contents

- [Pipeline overview](#pipeline-overview)
- [Installation](#installation)
- [Reference data](#reference-data)
- [Quick start](#quick-start)
- [Parameters](#parameters)
- [Stage toggles](#stage-toggles)
- [Contamination screens](#contamination-screens)
- [Release curation](#release-curation)
- [Outputs](#outputs)

---

## Pipeline overview

- **Input mode**: from ONT reads (stages 00 → 01 → 02 → 02b), or from an existing assembly with `--input_assembly` (00 → 02c). Both join at the mitochondrial-contig check; everything after is the same.
- **Output strategy**: *automatic* (default) runs every stage through functional annotation and writes `final/`; *automatic + release curation* (`--run_release true`) also applies rule-based curation and builds the NCBI submission in `release_curation/<release_name>/`. `final/` is written in both.

```mermaid
flowchart TD
    subgraph MODE_READS ["Mode: from reads"]
        R00["00 Read preprocessing"] --> R01["01 k-mer genome size"] --> R02["02 Assemblers"] --> R02b["02b Ranking"]
    end
    subgraph MODE_ASM ["Mode: --input_assembly"]
        A00["00 Read preprocessing"] --> A02c["02c QC of the assembly"]
    end

    R02b --> M05["05 MitoHiFi: mito contigs removed<br/><i>run_mitogenome</i>"]
    A02c --> M05
    M05 -.-> MITO["05 Mitogenome<br/>side branch<br/><i>run_mitogenome</i>"]

    M05 --> P04["04 Medaka + polish QC gate<br/><i>run_polish</i>"]
    P04 --> F03["03 BlobToolKit split<br/>host | symbiont bin | other<br/><i>run_blobtools</i>"]
    F03 --> F03b["03b purge_dups on the host bin + purge QC gate<br/><i>run_purge_dups</i>"]
    F03b --> LF["Length filter >= 200 bp"]
    LF --> S03c["03c Contamination screens<br/>last step that changes bases<br/><i>run_screens</i>"]
    S03c --> RT["03d RagTag scaffolding<br/><i>scaffold_reference</i>"]
    RT --> GF["03e TGS-GapCloser + Medaka<br/><i>run_gapfill</i>"]
    GF --> SORT["03d Sort / rename"]
    SORT --> AN06["06 Repeats<br/><i>run_repeats</i>"] --> AN07["07 Gene models + 07c refinement<br/><i>run_structural_annotation</i>"] --> AN08["08 Functional annotation<br/><i>run_functional_annotation</i>"]

    AN08 --> SUM09["09 Summary + MultiQC<br/>run overview, gates, methods"]
    AN08 --> REL10["10 Product curation, table2asn, release QC gate<br/><i>run_release</i>"]
    REL10 --> SUM09
    MITO -.-> SUM09
    F03 -. symbiont bin .-> SUM09

    SUM09 --> FINAL[("final/<br/>automatic strategy, always written")]
    SUM09 --> RELDIR[("release_curation/#lt;release_name#gt;/<br/>with release curation")]
    REL10 --> RELDIR

    classDef optional stroke-dasharray: 5 5
    class M05,MITO,P04,F03,F03b,S03c,RT,GF,AN06,AN07,AN08,REL10,RELDIR optional
```

Dashed boxes are optional; the *italic* name is the switch. A switched-off assembly step passes the assembly through unchanged. RagTag runs only when `scaffold_reference` is set, gap filling only with RagTag, and release curation only with `run_release true`; the other optional steps are on by default.

Stages in run order:

| Stage | Module | Description |
|-------|--------|-------------|
| **00** | `00_preprocess_reads` | Porechop adapter removal; FastQC/NanoPlot/NanoStat; chopper read sets (assembly, polishing, high-quality k-mer reads); optional symbiont read removal (chopper `--contam`) |
| **01** | `01_kmer_genome_size` | Meryl k-mer database and histogram; GenomeScope 2 genome size |
| **02** | `02_multi_assembler` | NECAT, Flye, hifiasm and/or Raven in parallel; BUSCO, gfastats and QUAST per assembly |
| **02b** | `02b_select_best_assembly` | Ranking: size outliers last; within the BUSCO tie band the assembly closest to the expected size wins; N50 breaks a size tie |
| **02c** | `02c_input_assembly_qc` | Replaces 01–02b with `--input_assembly` |
| **05** | `05_mitogenome` | MitoHiFi finds the mito contig, which is removed from the nuclear assembly. Mitogenome: MitoHiFi contig + Medaka (ONT) or GetOrganelle (Illumina DNA), rotation, Liftoff and MITOS2, adaptor/vector screens |
| **04** | `04_assembly_polish` | Medaka; Merqury QV and BUSCO before and after; the unpolished contigs go on if polishing makes them worse |
| **03** | `03_assembly_filtering` | BlobToolKit split (BLASTN vs nt, DIAMOND vs UniProt, ONT coverage, BUSCO) into host, symbiont bin and other |
| **03b** | `03b_purge_dups` | purge_dups on the host bin; the purge QC gate stops the run when BUSCO genes are lost; length filter |
| **03c** | `03c_screens` | NCBI FCS-adaptor, VecScreen (UniVec), FCS-GX; unclear hits are reviewed before actions are applied |
| **03d** | `03d_scaffold` | Optional RagTag scaffolding; sort and rename (`scaffold_1..N`) with a name map |
| **03e** | `03e_gapfill` | Optional gap filling of RagTag scaffolds: TGS-GapCloser `--ne`, then a second Medaka pass; AGP rebuilt; MultiQC table of gaps, joins, fills and contig N50 |
| **06** | `06_repeats` | RepeatModeler + EDTA library, RepeatClassifier, RepeatMasker soft-masking, barrnap rRNA |
| **07** | `07_structural_annotation` | RNA-seq trimming and STAR mapping, BRAKER4, tRNAscan-SE, Infernal/Rfam, StringTie, AGAT merge and GFF3 validation, compleasm and OMArk |
| **07c** | `07c_annotation_refine` | UTRs, gene membership, tRNA/ncRNA filters, haplotig and gap-fusion scans, isoform filter, protein identity check |
| **08** | `08_functional_annotation` | InterProScan, eggNOG-mapper, Phobius, funannotate annotate |
| **10** | `10_release` | Optional: product-name curation, table2asn submission, release QC gate, release folder |
| **09** | `09_summary` | summary.tsv, methods, software versions, integrated MultiQC report, `final/` |

---

## Installation

| Requirement | Version | Notes |
|-------------|---------|-------|
| [Nextflow](https://www.nextflow.io/) | >= 24.04.0 | Needed for `resourceLimits` in the binac2 profile |
| [Apptainer](https://apptainer.org/) / Singularity | >= 1.1.0 | `binac2` and `local` profiles; also on `PATH` for the FCS images and BRAKER4 |
| [Conda](https://docs.conda.io/) / Mamba | >= 22.0 | `conda` profile and the BRAKER4 Snakemake env |
| [Git](https://git-scm.com/) | any | |

```bash
conda install -c bioconda nextflow   # or: curl -s https://get.nextflow.io | bash
nextflow -v
```

### Tools set up outside the containers

| Tool | Parameter | Notes |
|------|-----------|-------|
| BRAKER4 | `--braker4_dir`, `--braker4_snakemake_env` | See [BRAKER4](#braker4) |
| NECAT | `--necat_path_bin` | Only with `necat` in `--assemblers` |
| Phobius | `--phobius_dir` | Licence-restricted; install from the licensed tarball, or `--run_phobius false` |
| InterProScan data | `--interproscan_data` | Must match the release of `--interproscan_container` (default `interpro/interproscan:5.73-104.0`) |
| FCS-adaptor / FCS-GX | `--fcs_adaptor_image`, `--fcs_gx_image` | NCBI `.sif` images, run with `apptainer exec` |
| Medaka (GPU) | `--medaka_container` | `.sif` built from `docs/medaka_gpu.def`; see [docs/medaka_gpu.md](docs/medaka_gpu.md) |
| table2asn | `--table2asn` | NCBI Linux binary; release stage only |

### BRAKER4

Structural annotation runs [BRAKER4](https://github.com/Gaius-Augustus/BRAKER4) (a Snakemake workflow) from a checkout and a Snakemake env. Both are gitignored. The defaults expect them inside the pipeline folder:

```bash
git clone https://github.com/Gaius-Augustus/BRAKER4.git .braker4/BRAKER4
git -C .braker4/BRAKER4 checkout f087ed0          # tested commit (v0.5.0-beta-19)
mamba env create -p .conda_envs/braker4_snakemake -f assets/braker4_snakemake_env.yml
```

Elsewhere, set `--braker4_dir` (the folder with `Snakefile`) and `--braker4_snakemake_env` (the env folder with `bin/snakemake`). The run stops at start-up if structural annotation is on and either is missing. BRAKER4 pulls its own containers on the first run.

By default (`--braker4_executor local`) all BRAKER4 rules run in one job. With `--braker4_executor slurm` each rule becomes its own SLURM job (`--braker4_slurm_partition`, account `--project`, `--braker4_slurm_jobs`; per-rule `--braker4_slurm_cpus`, `--braker4_slurm_mem_mb`, `--braker4_slurm_runtime`), and the env needs `snakemake-executor-plugin-slurm`.

---

## Reference data

Most defaults in `nextflow.config` point into a `config/` folder in the pipeline directory. It holds site-specific data and is **not part of the repository**: create it, or pass the paths on the command line or in your own config file.

| Parameter | Content |
|-----------|---------|
| `--blast_db` | Folder with the `core_nt` BLAST database; `new_taxdump/` next to it unless `--blast_taxdump` is set |
| `--diamond_db` | DIAMOND database of UniProt reference proteomes |
| `--busco_offline_dir` | BUSCO lineage datasets (null = download) |
| `--protein_refs` | Protein evidence for BRAKER4 (e.g. OrthoDB Metazoa) |
| `--rnaseq_dir` | Paired-end RNA-seq FASTQ files |
| `--trimmomatic_adapters` | Adapter FASTA for RNA-seq trimming |
| `--funannotate_db`, `--eggnog_db` | funannotate and eggNOG-mapper databases |
| `--omamer_db` | OMAmer database for OMArk |
| `--rfam_cm`, `--rfam_clanin`, `--rfam_family` | Rfam covariance models (cmpress'd), clan file, family table |
| `--mito_ref` | Mitogenome of a related species: MitoHiFi uses it to find the mito contig; also read recruitment |
| `--mito_annot_ref_fasta`, `--mito_annot_ref_gff` | Annotated related mitogenome for Liftoff (`false` = MITOS2 only) |

---

## Quick start

```bash
git clone https://github.com/ColinL1/GenomeMaker.git
cd GenomeMaker
```

**Stub test** (no tools, data or containers): runs every process, including optional stages and the release, on the dummy inputs in `assets/test/` to check the workflow graph and channel wiring.

```bash
nextflow run . -stub -profile test
```

**From reads:**

```bash
nextflow run main.nf -profile binac2 \
    --ont_raw_reads data/ONT_raw_reads.fastq.gz \
    --outdir results \
    --species_name My_species \
    --run_screens false
```

The contamination screens are on by default and need their databases (see [Contamination screens](#contamination-screens)); provide them or turn them off as above.

**From an existing assembly** (skips 01–02b):

```bash
nextflow run main.nf -profile binac2 \
    --input_assembly assembly.fasta \
    --ont_raw_reads data/ONT_raw_reads.fastq.gz \
    --outdir results
```

ONT reads are still required for polishing, BlobToolKit coverage, purge_dups and the mitogenome. For an assembly that is already curated, add `--run_polish false --run_purge_dups false`.

### Profiles

| Profile | Executor | Software |
|---------|----------|----------|
| `binac2` | SLURM (`--project` sets the account) | Apptainer, cached in `--apptainer_cache_dir` |
| `local` | local | Apptainer |
| `conda` | local | conda/mamba environments |
| `test` | local | none (use with `-stub`) |

Per-process CPUs, memory and time are in `process_resource.config`; adjust them there for another cluster. Failed tasks are retried with more resources only for out-of-memory and walltime exit codes (`--max_retries`, default 3).

---

## Parameters

The full list, with comments, is in `nextflow.config`. The most used ones follow.

### Core inputs

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--ont_raw_reads` | | ONT reads (FASTQ, gzipped) |
| `--input_assembly` | `null` | Existing assembly; skips k-mer sizing and assembly |
| `--outdir` | `results` | Output directory |
| `--species_name` | `Porites_sp` | Name used in output file names |
| `--genome_size` | `null` | Haploid genome size in bp; null = GenomeScope 2 estimate (one of the two is required from reads) |
| `--symbiont_refs` | `null` | Symbiont reference FASTA for read removal |
| `--version` | `1.0` | Assembly + annotation version (GFF3 file name) |

### Organism-specific settings

These defaults are set for a coral host with Symbiodiniaceae symbionts. Set them for your organism.

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--taxon_id` | `46719` | NCBI taxid (BlobToolKit dataset, FCS-GX `--tax-id`; must be in the GX database) |
| `--host_taxon_name` | `Cnidaria` | BlobToolKit taxon kept as host (matched at phylum, `--host_taxon_rank`) |
| `--symbiont_taxon_name` | `Symbiodiniaceae` | BlobToolKit taxon kept as the symbiont bin (matched at family, `--symbiont_taxon_rank`) |
| `--busco_lineage` | `anthozoa_odb12` | BUSCO lineage for all assembly QC and BRAKER4 |
| `--funannotate_busco_db` | `metazoa` | BUSCO set inside the funannotate database |
| `--mito_ref` | `config/mito-Plut_OY283138.1.fasta` | Related mitogenome for MitoHiFi |
| `--protein_refs` | `config/Metazoa.fa` | Protein evidence for BRAKER4 |

### Assembly and filtering

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--assemblers` | `['flye','hifiasm','raven']` | Any of `necat`, `flye`, `hifiasm`, `raven` |
| `--busco_tie_band` | `2.0` | BUSCO completeness difference (pp) treated as a tie |
| `--assembly_size_tolerance` | `0.30` | Deviation from the expected size before an assembly is ranked last |
| `--mito_contig_max_ratio` | `3` | MitoHiFi-listed contigs longer than this many times the reference mitogenome stay in the nuclear assembly |
| `--purge_dups_lower`, `--purge_dups_transition`, `--purge_dups_upper` | `null` | calcuts cutoffs; null = automatic |
| `--purge_busco_tolerance` | `1.0` | Purge QC gate: BUSCO completeness drop (pp) that stops the run |
| `--min_contig_length` | `200` | Sequences shorter than this are removed after purging |
| `--auto_filter` | `true` | Automatic best-hit taxon filter |
| `--filter_json` | `null` | Manual BlobToolKit Viewer selection, used instead of the automatic filter |
| `--scaffold_reference` | `null` | Reference genome for RagTag; null = no scaffolding |
| `--run_gapfill` | `true` | Gap filling of RagTag scaffolds (only with `--scaffold_reference`) |
| `--gapfill_min_nread` | `1` | TGS-GapCloser `--min_nread` |
| `--run_gapfill_polish` | `true` | Medaka on the gap-filled scaffolds |
| `--resource_gapfill_cpus`, `--resource_gapfill_memory`, `--resource_gapfill_time` | `32`, `200.GB`, `4.h` | TGS_GAPFILL resources |
| `--medaka_model` | `null` | Medaka model; null = read from the ONT read headers |
| `--medaka_bam_workers` | `32` | Pileup workers for `medaka inference` ([docs/medaka_gpu.md](docs/medaka_gpu.md)) |

### Annotation

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--related_proteomes` | `null` | Folder of related-species protein FASTA files; enables the gap-fusion split and the isoform filter |
| `--n_chromosome_scaffolds` | `null` | Number of chromosome-scale scaffolds (`scaffold_1..N`); needed by `--run_haplotig_scan` |
| `--run_haplotig_scan` | `false` | Tag genes with a near-identical copy on a chromosome scaffold |
| `--transcript_edits` | `null` | TSV of manual transcript edits (drop a transcript or replace its CDS) |
| `--rm_libraries` | `null` | RepeatMasker `Libraries/` folder with Dfam partitions for RepeatClassifier |

### Execution

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--project` | `null` | SLURM account |
| `--publish_mode` | `copy` | Publish mode for results |
| `--publish_mode_intermediate` | `symlink` | Publish mode for large intermediates; use `copy` if the work dir is purged |
| `--max_retries` | `3` | Retries for out-of-memory and walltime failures |
| `--email` / `--email_on_failure` | `null` / `false` | Completion e-mail |

### Assemblers

With several assemblers, each runs independently, every assembly gets BUSCO, gfastats and QUAST, and a comparison and ranking table (TSV and JSON) are written to `02_assembly/`. The top-ranked assembly continues; all are published.

| Assembler | Notes | Default memory |
|-----------|-------|----------------|
| `necat` | ONT reads; needs a local NECAT install | 256 GB |
| `flye` | `--meta` by default (`--flye_meta`) | 256 GB |
| `hifiasm` | PacBio HiFi or high-accuracy ONT | 256 GB |
| `raven` | Fast, lower memory | 128 GB |

---

## Stage toggles

| Parameter | Default | Effect |
|-----------|---------|--------|
| `--run_genomescope` | `true` | GenomeScope 2 size estimate (ignored with `--genome_size`) |
| `--run_porechop` | `true` | Porechop adapter removal |
| `--run_symbiont_filter` | `true` | Remove reads matching `--symbiont_refs` |
| `--run_mitogenome` | `true` | Mitogenome, and removal of mito contigs from the nuclear assembly (needs `--mito_ref`) |
| `--run_polish` | `true` | Medaka polishing of the contigs |
| `--run_polish_qc` | `true` | Polish QC gate (QV/BUSCO before and after); also the final Merqury QV |
| `--run_blobtools` | `true` | BlobToolKit host/symbiont split |
| `--run_purge_dups` | `true` | purge_dups on the host bin, with its QC gate |
| `--run_assembly_checkpoints` | `true` | BUSCO + gfastats after the split (always on with purge_dups) |
| `--run_screens` | `true` | NCBI contamination screens |
| `--run_repeats` | `true` | Repeat library and soft-masking |
| `--run_structural_annotation` | `true` | Gene prediction (needs `--run_repeats`, `--rnaseq_dir`, `--protein_refs`) |
| `--run_compleasm` | `true` | compleasm on the final assembly |
| `--run_functional_annotation` | `true` | Functional annotation (needs structural annotation) |
| `--run_release` | `false` | Release curation (needs structural and functional annotation) |

A stage that is on but cannot run stops the run at start-up, before any task: missing inputs (`--rnaseq_dir`, `--protein_refs`, `--mito_ref`, screen or NCBI settings), a stage whose prerequisite is off, no expected genome size for the ranking, or the haplotig scan without `--n_chromosome_scaffolds`. Nothing is skipped silently.

The automatic decisions (assembler ranking, polish and purge gates, mito contigs, length filter, screen actions) are listed in the MultiQC run overview and in `qc/methods.md`.

---

## Contamination screens

With `--run_screens true` (default) the purged, length-filtered contigs go through FCS-adaptor, VecScreen and FCS-GX before scaffolding. No later step changes a base (RagTag adds gaps, the sort renames; the release QC checks this). Required, and checked at start-up: `--univec`, `--fcs_gx_db`, `--fcs_adaptor_image`, `--fcs_gx_image`, `--taxon_id`.

Clear-cut hits are applied automatically. Unclear hits (FCS-GX REVIEW, VecScreen Strong/Moderate) stop the run and are listed in `03c_screens/contigs/review/screen_review.tsv`. Record a decision for each in a TSV (`seq`, `start`, `end`, `decision` = `exclude` | `mask` | `keep`, `reason`), pass it with `--screen_decisions`, and resume with `-resume`.

---

## Release curation

`--run_release true` adds rule-based curation and builds a table2asn submission and a release folder, `release_curation/<release_name>/`. The rules are the same for every genome; check the release QC gate and the table2asn tables in the MultiQC report. Required, and checked at start-up: `--table2asn`, `--ncbi_species` (exactly as in the BioSample), `--locus_tag`, `--ncbi_sbt`, `--ncbi_cmt`, `--bioproject`, `--biosample`, and `--ncbi_isolate` or `--ncbi_strain`.

| Parameter | Description |
|-----------|-------------|
| `--release_name` | Release folder name |
| `--product_draft` | TSV of checked product names (symbol to product), used before the UniProt lookup |
| `--product_cache`, `--uniprot_offline` | Reuse a UniProt lookup cache; offline mode uses only the cache |
| `--symbiont_busco_lineage` | BUSCO lineage for the symbiont bin |
| `--ncbi_linkage_evidence` | Scaffold-gap linkage evidence (null = `align-genus` with RagTag) |
| `--qc_expected_lineage`, `--qc_expected_division`, `--qc_chrom_prefix` | Expectations for the release QC checks |

Before the folder is written, the release QC gate checks the gene models, protein identity, the protein-coding count (funannotate, release GFF3, summary.tsv), scaffold names and AGP (with RagTag), that the released sequence equals the screened contigs apart from gaps and names, repeat labels, the screens and the table2asn reports. A failed check stops the run; results are in `qc/annotation_qc.tsv` and the MultiQC report.

---

## Outputs

Use `final/` (always written) and, with release curation, `release_curation/<release_name>/`. The numbered folders are the per-stage record.

```text
outdir/
├── final/                           # automatic product (both strategies)
│   ├── genome/                      # <species_name>.fa (soft-masked); scaffold_name_map.tsv with RagTag
│   ├── annotation/                  # GFF3, proteins, CDS, mRNA, annotations.txt
│   ├── repeats/                     # repeats.gff3, RepeatMasker .tbl/.out, classified library
│   ├── mitogenome/                  # sequence and annotation
│   ├── symbiont/                    # symbiont bin of the BlobToolKit split
│   ├── qc/                          # summary.tsv, methods.md, ranking, gate reports, removed contigs, screen actions
│   └── multiqc_report.html
├── release_curation/<release_name>/ # with --run_release (see below)
├── 00_preprocessing/                # read sets and read QC
├── 01_kmer_genome_size/             # meryl, GenomeScope 2
├── 02_assembly/                     # per-assembler output, QC, comparison, selection
├── 05_mitogenome/                   # MitoHiFi, GetOrganelle/ONT polish, final/, nuclear_filter/
├── 04_polishing/                    # Medaka; qc/: BUSCO, Merqury QV, polish gate
├── 03_filtering/                    # BlobDir, host and symbiont assemblies, plots
├── 03b_purge_dups/                  # purged assembly, haplotigs, cutoffs; qc/ purge gate; length_filter/
├── 03c_screens/contigs/             # FCS-adaptor, VecScreen, FCS-GX, review and actions
├── 03d_scaffolding/                 # RagTag scaffolds and AGP; sorted/ final assembly and name map
├── 03e_gapfill/                     # gap-filled AGP; tgsgapcloser/, medaka/, qc/
├── 06_repeats/  07_structural_annotation/  08_functional_annotation/
├── 10_release_curation/             # intermediate release files (with --run_release)
├── summary/
│   ├── multiqc/multiqc_report.html  # integrated report
│   ├── final/summary.tsv  release_curation/summary.tsv
│   └── methods.md, software versions, summary tables
└── pipeline_info/                   # Nextflow timeline, report, trace and DAG
```

### Release curation folder

| Path | Content |
|------|---------|
| `genome/` | Soft-masked, screened scaffolds (same sequence as `final/genome`); `scaffold_name_map.tsv` with RagTag |
| `annotation/` | GFF3, proteins, CDS, mRNA, `annotations.txt`, `.gbk` (consistent with the submission) |
| `annotation/extra/` | High-confidence GFF3 and proteins, `trna_pseudogenes.gff3`, `splits.tsv`, `id_map.tsv`, haplotig and gap candidate lists, `rrna_decisions.tsv` |
| `repeats/` | Repeat GFF3, RepeatMasker `.tbl` and `.out`, classified library |
| `ncbi/` | table2asn `.sqn`, `.val`, `.dr`, `.gbf`, `in.stats` (the mitogenome is in the same `.sqn`) |
| `mitogenome/` | Mitogenome sequence and annotation |
| `qc/` | `annotation_qc.tsv`, `summary.tsv`, refinement and protein-identity reports, product curation, screening reports, BUSCO, symbiont BUSCO, Merqury QV |
| `multiqc_report.html` | MultiQC report: run overview, every stage, release QC, methods |

See [docs/manual_validation.md](docs/manual_validation.md) for the full-data check of the stage order.

---

## License

See [LICENSE](LICENSE).
