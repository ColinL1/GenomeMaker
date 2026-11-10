// ============================================================
// 07_structural_annotation.nf
// Structural gene annotation pipeline:
// tRNAscan-SE → RNA-seq trimming → STAR mapping → BRAKER4 → AGAT merge
// ============================================================

nextflow.enable.dsl = 2

// ============================================================
// Process: TRNASCAN_SE
// Predict tRNA genes using tRNAscan-SE
// ============================================================
process TRNASCAN_SE {
    label 'structural_env'
    tag   "trnascan"

    conda 'bioconda::trnascan-se'
    container 'quay.io/biocontainers/trnascan-se:2.0.13--pl5321hab16a5f_0'
    publishDir "${params.outdir}/07_structural_annotation/trnascan", mode: params.publish_mode

    input:
    path assembly

    output:
    path "trnascan.out",  emit: trnascan_out
    path "trnascan.tbl",  emit: trnascan_tbl
    path "trnascan.gff",  emit: trnascan_gff
    path "trnascan.log",  emit: trnascan_log
    path "versions.yml", emit: versions

    script:
    """
    tRNAscan-SE -E -I -H --detail --thread ${task.cpus} \\
      -o trnascan.out \\
      -f trnascan.tbl \\
      -j trnascan.gff \\
      -m trnascan.log \\
      ${assembly}

    # zero tRNAs means the run failed
    if [ ! -s trnascan.gff ]; then
        echo "ERROR: tRNAscan-SE produced an empty GFF3 for ${assembly}" >&2
        exit 1
    fi
    
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        trnascan-se: "\$(tRNAscan-SE -h 2>&1 | grep -im1 'tRNAscan-SE [0-9]' | sed 's/tRNAscan-SE //;s/ .*//' || echo unknown)"
        container: "${task.container ?: 'conda'}"
    END_VERSIONS
    """

    stub:
    """
    touch trnascan.out trnascan.tbl trnascan.log
    printf '##gff-version 3\\nstub\\ttRNAscan-SE\\ttRNA\\t1\\t72\\t.\\t-\\t.\\tID=stub_tRNA\\n' > trnascan.gff
    echo "TRNASCAN_SE stub completed"
    
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        trnascan-se: "stub"
    END_VERSIONS
    """
}

// ============================================================
// Process: RNASEQ_TRIM
// Trim one paired-end RNA-seq library with Trimmomatic (one task per library).
// ============================================================
process RNASEQ_TRIM {
    label 'structural_env'
    tag   "rnaseq_trim_${sample_id}"

    conda 'bioconda::trimmomatic'
    container 'quay.io/biocontainers/trimmomatic:0.41--hdfd78af_0'
    publishDir "${params.outdir}/07_structural_annotation/rnaseq/trimmed", mode: params.publish_mode

    input:
    tuple val(sample_id), path(reads)
    path trimmomatic_adapters

    output:
    tuple val(sample_id), path("${sample_id}_1P.fastq.gz"), path("${sample_id}_2P.fastq.gz"), emit: trimmed_reads
    path "versions.yml", emit: versions

    script:
    def avail_mem = (task.memory.mega * 0.8).intValue()
    """
    export _JAVA_OPTIONS="-Xmx${avail_mem}M"
    trimmomatic PE -threads ${task.cpus} \\
      ${reads[0]} ${reads[1]} \\
      ${sample_id}_1P.fastq.gz ${sample_id}_1U.fastq.gz \\
      ${sample_id}_2P.fastq.gz ${sample_id}_2U.fastq.gz \\
      ILLUMINACLIP:${trimmomatic_adapters}:2:30:10 \\
      LEADING:3 TRAILING:3 SLIDINGWINDOW:4:20 MINLEN:50
    
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        trimmomatic: "\$(trimmomatic -version 2>&1 | head -1 || echo unknown)"
        container: "${task.container ?: 'conda'}"
    END_VERSIONS
    """

    stub:
    """
    touch ${sample_id}_1P.fastq.gz ${sample_id}_2P.fastq.gz
    echo "RNASEQ_TRIM stub completed for ${sample_id}"
    
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        trimmomatic: "stub"
    END_VERSIONS
    """
}

// ============================================================
// Process: STAR_GENOME_INDEX
// Generate STAR genome index from assembly
// ============================================================
process STAR_GENOME_INDEX {
    label 'structural_env'
    tag   "star_index"

    conda 'bioconda::star'
    container 'quay.io/biocontainers/star:2.7.11b--h5ca1c30_8'
    publishDir "${params.outdir}/07_structural_annotation/rnaseq/star_index", mode: params.publish_mode

    input:
    path assembly

    output:
    path "star_index", emit: star_index_dir
    path "versions.yml", emit: versions

    script:
    // STAR's RAM limit follows the allocation, with headroom for non-buffer use
    def gen_ram = (task.memory.toBytes() * 0.85) as long
    """
    # STAR's formula: min(14, log2(genomeLength)/2 - 1)
    GLEN=\$(grep -v '^>' ${assembly} | tr -d '\\n' | wc -c)
    SA_N=\$(awk -v g="\$GLEN" 'BEGIN{n=int(log(g)/log(2)/2-1); if(n>14)n=14; if(n<4)n=4; print n}')
    echo "genome length \$GLEN bp -> --genomeSAindexNbases \$SA_N"

    STAR --runThreadN ${task.cpus} \\
      --runMode genomeGenerate \\
      --genomeDir star_index \\
      --genomeFastaFiles ${assembly} \\
      --genomeSAindexNbases \$SA_N \\
      --limitGenomeGenerateRAM ${gen_ram}
    
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        star: "\$(STAR --version 2>&1 | tail -1 || echo unknown)"
        container: "${task.container ?: 'conda'}"
    END_VERSIONS
    """

    stub:
    """
    mkdir -p star_index
    touch star_index/SAindex
    echo "STAR_GENOME_INDEX stub completed"
    
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        star: "stub"
    END_VERSIONS
    """
}

// ============================================================
// Process: STAR_MAPPING
// Map one trimmed RNA-seq library to the genome with STAR.
// ============================================================
process STAR_MAPPING {
    label 'structural_env'
    tag   "star_mapping_${sample_id}"

    conda 'bioconda::star'
    container 'quay.io/biocontainers/star:2.7.11b--h5ca1c30_8'
    publishDir "${params.outdir}/07_structural_annotation/rnaseq/star_mapping", mode: params.publish_mode

    input:
    path star_index
    tuple val(sample_id), path(r1p), path(r2p)

    output:
    path "${sample_id}.sorted.bam",        emit: sample_bam
    path "${sample_id}_Log.final.out",     emit: star_log
    path "versions.yml", emit: versions

    script:
    // half the allocation for the sort buffer, the rest for the genome index
    def sort_ram = (task.memory.toBytes() * 0.5) as long
    """
    STAR \\
      --runThreadN ${task.cpus} \\
      --genomeDir ${star_index} \\
      --readFilesIn ${r1p} ${r2p} \\
      --readFilesCommand zcat \\
      --outSAMtype BAM SortedByCoordinate \\
      --outSAMstrandField intronMotif \\
      --twopassMode Basic \\
      --outFileNamePrefix ${sample_id}_ \\
      --limitBAMsortRAM ${sort_ram}

    mv ${sample_id}_Aligned.sortedByCoord.out.bam ${sample_id}.sorted.bam
    
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        star: "\$(STAR --version 2>&1 | tail -1 || echo unknown)"
        container: "${task.container ?: 'conda'}"
    END_VERSIONS
    """

    stub:
    """
    touch ${sample_id}.sorted.bam ${sample_id}_Log.final.out
    echo "STAR_MAPPING stub completed for ${sample_id}"
    
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        star: "stub"
    END_VERSIONS
    """
}

// ============================================================
// Process: MERGE_BAMS
// Merge the per-sample STAR BAMs into one indexed BAM.
// ============================================================
process MERGE_BAMS {
    label 'structural_env'
    tag   "merge_rnaseq_bams"

    conda 'bioconda::samtools'
    container 'quay.io/biocontainers/samtools:1.21--h96c455f_1'
    publishDir "${params.outdir}/07_structural_annotation/rnaseq/merged", mode: params.publish_mode

    input:
    path bams

    output:
    path "merged_rnaseq.bam", emit: rnaseq_bam
    path "merged_rnaseq.bam.bai", emit: rnaseq_bai
    path "versions.yml", emit: versions

    script:
    """
    samtools merge -@ ${task.cpus} merged_rnaseq.bam ${bams}
    samtools index merged_rnaseq.bam
    
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: "\$(samtools --version 2>&1 | head -1 | sed 's/samtools //' || echo unknown)"
        container: "${task.container ?: 'conda'}"
    END_VERSIONS
    """

    stub:
    """
    touch merged_rnaseq.bam merged_rnaseq.bam.bai
    echo "MERGE_BAMS stub completed"
    
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: "stub"
    END_VERSIONS
    """
}

// ============================================================
// Process: BRAKER4_RUN
// Structural gene prediction with BRAKER4.
//
// BRAKER3 (braker.pl 3.0.8) cannot use odb12 BUSCO lineages; BRAKER4 can.
// No container: BRAKER4 is a Snakemake workflow that launches its own, so this runs
// on the host with params.braker4_snakemake_env. Not a `conda` directive either:
// conda.enabled=true would change the resume hash of every containerised task.
// Transcript strand comes from STAR's XS tags (BRAKER4 has no --stranded option).
// ============================================================
process BRAKER4_RUN {
    label 'structural_env'
    tag   "braker4"

    publishDir "${params.outdir}/07_structural_annotation/braker", mode: params.publish_mode

    input:
    path assembly        // soft-masked (RepeatMasker -xsmall)
    path rnaseq_bam      // merged, coordinate-sorted STAR BAM
    path protein_refs

    output:
    path "braker/braker.gtf", emit: braker_gtf
    path "braker/braker.log", emit: braker_log
    path "braker/results",    emit: braker_results
    path "versions.yml", emit: versions

    script:
    def sample = params.species_name
    // Snakemake state lives outside the task dir, so a rerun of this task continues it
    def braker_workdir = params.braker4_workdir ?: "${workflow.workDir}/braker4/${sample}"
    def on_slurm = params.braker4_executor == 'slurm'
    // slurm: per-rule node size for BRAKER4 ([SLURM_ARGS]) and the executor flags
    def slurm_ini = on_slurm
        ? "printf '[SLURM_ARGS]\\ncpus_per_task = ${params.braker4_slurm_cpus}\\nmem_of_node = ${params.braker4_slurm_mem_mb}\\nmax_runtime = ${params.braker4_slurm_runtime}\\n' >> config.ini.new"
        : ''
    // --cores, not cpus_per_task, sets the threads of the GeneMark/ProtHint rules (threads: workflow.cores);
    // BRAKER4 has no localrules, so on slurm nothing runs on this task's own CPUs
    def executor_args = on_slurm
        ? "--executor slurm --jobs ${params.braker4_slurm_jobs} --max-status-checks-per-second 0.5 " +
          "--default-resources slurm_partition=${params.braker4_slurm_partition} mem_mb=${params.braker4_slurm_mem_mb}" +
          (params.project ? " slurm_account=${params.project}" : '') + " tmpdir=\"'\$BWORK/tmp'\" " +
          "--set-resources run_tsebra:mem_mb=48000 run_tsebra_etp_per_run:mem_mb=48000 " +
          "--restart-times 3 --rerun-incomplete --keep-going --cores ${params.braker4_slurm_cpus}"
        : "--cores ${task.cpus}"
    // BRAKER4's cleanup deletes the AUGUSTUS and GeneMark-ETP gene sets (needed by force_augustus)
    def no_cleanup = params.braker4_no_cleanup.toString().toBoolean()
    // TSEBRA's merge extended by all AUGUSTUS genes plus the GeneMark-ETP training genes,
    // as the BRAKER developers advise when TSEBRA keeps too few genes (BRAKER issue #634)
    def force_augustus = params.braker4_force_augustus.toString().toBoolean()
    // force_augustus BUSCO rescue: compleasm runs as its own SLURM job on slurm (this task has few CPUs)
    def compleasm_cmd = on_slurm
        ? "sbatch --wait --parsable -J force_compleasm -p ${params.braker4_slurm_partition}" +
          (params.project ? " -A ${params.project}" : '') +
          " -c ${params.braker4_slurm_cpus} --mem ${params.braker4_slurm_mem_mb} -t 180" +
          " -o \"\$OUT/force_compleasm.slurm.log\" --wrap \"bash -c 'force_compleasm ${params.braker4_slurm_cpus}'\""
        : "force_compleasm ${task.cpus}"
    """
    set -euo pipefail
    export PATH="${params.braker4_snakemake_env}/bin:\$PATH"
    BRAKER4_DIR="${params.braker4_dir}"
    TASK_DIR=\$PWD
    GENOME=\$(readlink -f ${assembly})
    BAM=\$(readlink -f ${rnaseq_bam})
    PROT_REFS=\$(readlink -f ${protein_refs})

    BWORK="${braker_workdir}"
    mkdir -p "\$BWORK"
    cd "\$BWORK"
    if [ "${params.braker4_executor}" = slurm ]; then
        python3 -c 'import snakemake_executor_plugin_slurm' 2>/dev/null || {
            echo "ERROR: braker4_executor=slurm needs snakemake-executor-plugin-slurm in ${params.braker4_snakemake_env}" >&2; exit 1; }
        mkdir -p tmp   # rules spill sort files to \$TMPDIR; the BRAKER4 dir is shared and bound
    fi

    # A rewritten but unchanged file gets a new mtime, and Snakemake would rerun the rules that read it
    replace_if_changed() { if cmp -s "\$1.new" "\$1"; then rm "\$1.new"; else mv "\$1.new" "\$1"; fi; }

    # GeneMark-ETP aborts on repeated protein IDs: keep the first record per ID
    awk '/^>/{ keep = !seen[\$1]++ } keep' "\$PROT_REFS" > proteins_dedup.faa.new
    replace_if_changed proteins_dedup.faa
    PROT=\$(readlink -f proteins_dedup.faa)

    # the soft-masked assembly serves as both genome and genome_masked
    cat > samples.csv.new <<-EOF
    sample_name,genome,genome_masked,protein_fasta,bam_files,fastq_r1,fastq_r2,sra_ids,varus_genus,varus_species,isoseq_bam,isoseq_fastq,busco_lineage,reference_gtf
    ${sample},\$GENOME,\$GENOME,\$PROT,\$BAM,,,,,,,,${params.busco_lineage},
    EOF
    replace_if_changed samples.csv

    cat > config.ini.new <<-EOF
    [paths]
    samples_file = samples.csv
    augustus_config_path = augustus_config
    [PARAMS]
    fungus = 0
    min_contig = ${params.braker4_min_contig}
    use_varus = 0
    skip_optimize_augustus = 0
    use_compleasm_hints = 1
    skip_busco = 0
    run_omark = 0
    run_ncrna = 0
    no_cleanup = ${no_cleanup ? 1 : 0}
    EOF
    ${slurm_ini}
    replace_if_changed config.ini

    # Bind every directory the containers must see: the BRAKER4 working dir, the real
    # locations of the staged inputs, and the BRAKER4 checkout (download cache).
    BINDS=\$(printf '%s\\n' "\$BWORK" "\$(dirname \$GENOME)" "\$(dirname \$BAM)" "\$(dirname \$PROT)" "\$BRAKER4_DIR" | sort -u | sed 's/^/-B /' | tr '\\n' ' ')

    # A killed run (e.g. Nextflow cancelled) leaves its lock and may leave rule jobs running
    if [ -n "\$(ls -A .snakemake/locks 2>/dev/null)" ]; then
        cat >&2 <<-EOF
    ERROR: the BRAKER4 folder is locked by an earlier Snakemake run (killed, or still running):
      \$BWORK
    1. Cancel that run's SLURM jobs still running in the folder:
         squeue -u \$USER -h -o "%i %j %Z" | awk '\\\$3 == "\$BWORK"'
         scancel <job ids>
    2. Unlock the folder:
         cd \$BWORK && ${params.braker4_snakemake_env}/bin/snakemake -s \$BRAKER4_DIR/Snakefile --cores 1 --unlock
    3. Resume the Nextflow run (-resume).
    Jobs of yours in the folder now:
    \$(squeue -u "\$USER" -h -o "%i %j %Z" 2>/dev/null | awk -v d="\$BWORK" '\$3 == d' || true)
    EOF
        exit 1
    fi

    APPTAINER_PREFIX="\${NXF_APPTAINER_CACHEDIR:-\$BWORK/apptainer_cache}"
    # mtime only: a rule reruns when an input is newer than its outputs, not when an input path changes
    run_snakemake() {
        snakemake -s "\$BRAKER4_DIR/Snakefile" \\
          ${executor_args} \\
          --rerun-triggers mtime \\
          --use-apptainer \\
          --apptainer-prefix "\$APPTAINER_PREFIX" \\
          --apptainer-args "\$BINDS" \\
          --latency-wait 120 "\$@"
    }

    OUT=\$BWORK/output/${sample}
    if [ "${force_augustus}" = true ]; then
        # Stop at BRAKER4's TSEBRA merge, replace it, then BRAKER4 runs its own steps from
        # best_by_compleasm on (BUSCO rescue, stop-codon filter, normalize, UTRs, gene support)
        run_snakemake output/${sample}/braker.tsebra.raw.gtf
        # BRAKER4's TSEBRA container; Snakemake names an image after the md5 of its URI
        URI=\$(grep -oP "'braker3_image':\\s*'\\K[^']+" "\$BRAKER4_DIR/Snakefile")
        IMG="\$APPTAINER_PREFIX/\$(printf %s "\$URI" | md5sum | cut -c1-32).simg"
        APPTAINER=\$(command -v apptainer || command -v singularity)
        LIB=\$BRAKER4_DIR/shared_data/busco_downloads/lineages
        run_img() { \$APPTAINER exec \$BINDS "\$IMG" "\$@"; }
        tsebra_keep() {  # gene sets to keep, output GTF
            run_img tsebra.py -k "\$1" -o "\$2.tmp" -q
            run_img /opt/TSEBRA/bin/rename_gtf.py --gtf "\$2.tmp" --out "\$2"
            rm -f "\$2.tmp"
        }
        # An unchanged file keeps its mtime, so a rerun skips the protein and compleasm steps below
        tsebra_keep "\$OUT/augustus.hints.fixed.gtf,\$OUT/GeneMark-ETP/training.gtf" "\$OUT/force_augustus.gtf.new"
        replace_if_changed "\$OUT/force_augustus.gtf"

        # BUSCO rescue as in BRAKER4's best_by_compleasm (which keeps a set this complete unchanged):
        # BUSCOs the forced set misses and GeneMark-ETP has complete (compleasm, protein mode)
        for s in force_augustus:\$OUT/force_augustus.gtf force_genemark:\$OUT/GeneMark-ETP/genemark.gtf; do
            if [ ! "\$OUT/\${s%%:*}.aa" -nt "\${s#*:}" ]; then
                run_img python3 /opt/Augustus/scripts/getAnnoFastaFromJoingenes.py \\
                  -g "\$OUT/genome.fa" -f "\${s#*:}" -o "\$OUT/\${s%%:*}.tmp" -s True > /dev/null
                mv "\$OUT/\${s%%:*}.tmp.aa" "\$OUT/\${s%%:*}.aa.new"
                rm -f "\$OUT/\${s%%:*}".tmp.*
                replace_if_changed "\$OUT/\${s%%:*}.aa"
            fi
        done
        force_compleasm() {  # threads
            for s in force_augustus force_genemark; do
                if [ ! "\$OUT/\${s}_compleasm/full_table.tsv" -nt "\$OUT/\$s.aa" ]; then
                    rm -rf "\$OUT/\${s}_compleasm"
                    run_img compleasm.py protein -p "\$OUT/\$s.aa" -l ${params.busco_lineage} -t "\$1" \\
                      -o "\$OUT/\${s}_compleasm" --library_path "\$LIB"
                fi
            done
        }
        if [ ! "\$OUT/force_augustus_compleasm/full_table.tsv" -nt "\$OUT/force_augustus.aa" ] ||
           [ ! "\$OUT/force_genemark_compleasm/full_table.tsv" -nt "\$OUT/force_genemark.aa" ]; then
            export OUT APPTAINER BINDS IMG LIB
            export -f force_compleasm run_img
            ${compleasm_cmd}
        fi
        awk -F'\\t' 'FNR == 1 { f++ } /^#/ { next }
            f == 1 { st[\$1] = st[\$1] "," \$2 }
            f == 2 && (\$2 == "Single" || \$2 == "Duplicated") && st[\$1] !~ /Single|Duplicated|Fragmented/ { print \$3 }' \\
          "\$OUT/force_augustus_compleasm/full_table.tsv" "\$OUT/force_genemark_compleasm/full_table.tsv" \\
          | sort -u > "\$OUT/force_busco_tx.lst"
        awk 'NR == FNR { k[\$1] = 1; next } match(\$0, /transcript_id "[^"]+"/) { if (substr(\$0, RSTART + 15, RLENGTH - 16) in k) print }' \\
          "\$OUT/force_busco_tx.lst" "\$OUT/GeneMark-ETP/genemark.gtf" > "\$OUT/force_genemark_busco.gtf"
        # A rerun gives the same file and leaves the later rules alone. braker.tsebra.raw.gtf newer than
        # force_augustus.log (written after each replacement), or without it, is a new TSEBRA merge: kept aside
        if [ ! -f "\$OUT/force_augustus.log" ] || [ "\$OUT/braker.tsebra.raw.gtf" -nt "\$OUT/force_augustus.log" ]; then
            mv "\$OUT/braker.tsebra.raw.gtf" "\$OUT/braker.tsebra.merge.gtf"
        fi
        # TSEBRA's merge kept too: its GeneMark-ETP models that AUGUSTUS lacks stay in (docs/force_step_fix.md).
        # The -k order sets the transcript order, on which BRAKER4's UTR assignment (stringtie2utr) depends
        KEEP="\$OUT/augustus.hints.fixed.gtf,\$OUT/GeneMark-ETP/training.gtf"
        if [ -s "\$OUT/force_genemark_busco.gtf" ]; then KEEP="\$KEEP,\$OUT/force_genemark_busco.gtf"; fi
        tsebra_keep "\$KEEP,\$OUT/braker.tsebra.merge.gtf" "\$OUT/braker.tsebra.raw.gtf.new"
        replace_if_changed "\$OUT/braker.tsebra.raw.gtf"
        genes() { awk -F'\\t' '\$3 == "gene"' "\$1" | wc -l; }
        {
            echo "braker4_force_augustus: tsebra.py -k augustus.hints.fixed.gtf,GeneMark-ETP/training.gtf[,force_genemark_busco.gtf],braker.tsebra.merge.gtf (BRAKER issue #634)"
            echo "TSEBRA merge (braker.tsebra.merge.gtf): \$(genes "\$OUT/braker.tsebra.merge.gtf") genes"
            echo "AUGUSTUS (augustus.hints.fixed.gtf): \$(genes "\$OUT/augustus.hints.fixed.gtf") genes"
            echo "GeneMark-ETP training genes: \$(grep -oE 'gene_id "[^"]+"' "\$OUT/GeneMark-ETP/training.gtf" | sort -u | wc -l)"
            echo "AUGUSTUS + training (force_augustus.gtf): \$(genes "\$OUT/force_augustus.gtf") genes"
            echo "BUSCOs (compleasm ${params.busco_lineage}) missing there and complete in GeneMark-ETP: \$(wc -l < "\$OUT/force_busco_tx.lst"), their GeneMark transcripts kept (force_busco_tx.lst)"
            echo "with TSEBRA's merge, used as braker.tsebra.raw.gtf: \$(genes "\$OUT/braker.tsebra.raw.gtf") genes"
        } > "\$OUT/force_augustus.log"
    elif [ -f "\$OUT/braker.tsebra.merge.gtf" ]; then
        # force_augustus turned off: back to BRAKER4's TSEBRA merge, newer than the later rules' outputs
        mv "\$OUT/braker.tsebra.merge.gtf" "\$OUT/braker.tsebra.raw.gtf"
        touch "\$OUT/braker.tsebra.raw.gtf"
        rm -f "\$OUT/force_augustus.log"
    fi
    run_snakemake

    RES=\$OUT/results
    cd "\$TASK_DIR"
    mkdir -p braker
    gunzip -c \$RES/braker.gtf.gz > braker/braker.gtf
    cp -r \$RES braker/results
    if [ "${force_augustus}" = true ]; then cp "\$OUT/force_augustus.log" braker/results/; fi
    cat "\$(ls -t \$BWORK/.snakemake/log/*.snakemake.log | head -1)" > braker/braker.log

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        braker4: "\$(git -C "\$BRAKER4_DIR" describe --tags --always 2>/dev/null || echo unknown)"
        snakemake: "\$(snakemake --version)"
        force_augustus: "${force_augustus}"
    END_VERSIONS
    """

    stub:
    """
    mkdir -p braker/results
    touch braker/braker.gtf braker/braker.log
    echo "BRAKER4_RUN stub completed"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        braker4: "stub"
    END_VERSIONS
    """
}

// ============================================================
// Process: MERGE_ANNOTATIONS
// Merge BRAKER GTF, tRNA GFF, and run AGAT fix/merge
// ============================================================
process MERGE_ANNOTATIONS {
    label 'structural_env'
    label 'res_mid_6h'
    tag   "merge_annotations"

    conda 'bioconda::agat'
    container 'quay.io/biocontainers/agat:1.7.0--pl5321hdfd78af_0'
    publishDir "${params.outdir}/07_structural_annotation/merged_annotation", mode: params.publish_mode

    input:
    path braker_gtf
    path trnascan_gff
    path ncrna_tblout   // Infernal cmscan --fmt 2 tblout, or a NO_ placeholder (Rfam off)
    path rfam_family    // Rfam family.txt (per-family type), or a NO_ placeholder

    output:
    path "${params.species_name}.v${params.version}.gff3", emit: gff3
    path "versions.yml", emit: versions

    script:
    def gff_out = "${params.species_name}.v${params.version}.gff3"
    def use_rfam = !ncrna_tblout.baseName.startsWith('NO_') && !rfam_family.baseName.startsWith('NO_')
    """
    # GTF -> GFF3
    agat_convert_sp_gxf2gxf.pl -g ${braker_gtf} -o braker.gff3

    # Non-coding RNAs (bin/ncrna_to_gff3.pl):
    #  - tRNAscan-SE: one explicit gene per tRNA. Without it AGAT groups tRNAs
    #    under shared genes and funannotate keeps one tRNA per gene.
    #  - Infernal/Rfam: gene/ncRNA|rRNA/exon for Rfam "Gene" families (not tRNA,
    #    not ribozymes), typed by Rfam family.txt; rRNAs come from here, not barrnap.
    ncrna_to_gff3.pl trnascan ${trnascan_gff} > trnascan_genes.gff3
    ${use_rfam ? "ncrna_to_gff3.pl rfam ${ncrna_tblout} ${rfam_family} > rfam_ncrna.gff3" : "# Rfam ncRNAs: skipped (no Infernal output / family.txt)"}

    agat_sp_merge_annotations.pl \\
      --gff braker.gff3 \\
      --gff trnascan_genes.gff3 \\
      ${use_rfam ? '--gff rfam_ncrna.gff3' : ''} \\
      --out merged.gff

    agat_sp_fix_overlaping_genes.pl \\
      -f merged.gff \\
      -o fixed.gff3

    agat_convert_sp_gxf2gxf.pl -g fixed.gff3 -o normalised.gff3

    # funannotate counts only mRNA children of genes; BRAKER writes coding models as 'transcript'
    awk -F'\\t' 'BEGIN{OFS="\\t"} !/^#/ && \$3=="transcript"{\$3="mRNA"} {print}' \\
      normalised.gff3 > ${gff_out}

    if [ ! -s "${gff_out}" ]; then
        echo "ERROR: ${gff_out} is empty after annotation merge" >&2
        exit 1
    fi
    
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        agat: "\$(agat_sp_merge_annotations.pl --version 2>&1 | grep -oim1 'v[0-9.]*' | sed 's/v//' || echo unknown)"
        container: "${task.container ?: 'conda'}"
    END_VERSIONS
    """

    stub:
    """
    printf '##gff-version 3\\n' > ${params.species_name}.v${params.version}.gff3
    echo "MERGE_ANNOTATIONS stub completed"
    
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        agat: "stub"
    END_VERSIONS
    """
}

// ============================================================
// Process: EXTRACT_PROTEINS
// Protein FASTA from the merged GFF3 (consumed by functional annotation).
// ============================================================
process EXTRACT_PROTEINS {
    label 'structural_env'
    label 'res_light'
    tag   "extract_proteins"

    conda 'bioconda::gffread=0.12.7'
    container 'https://depot.galaxyproject.org/singularity/gffread:0.12.7--hdcf5f25_4'
    publishDir "${params.outdir}/07_structural_annotation/merged_annotation", mode: params.publish_mode

    input:
    path gff3
    path assembly

    output:
    path "${params.species_name}.proteins.faa", emit: proteins_faa
    path "versions.yml", emit: versions

    script:
    """
    gffread ${gff3} \\
      -g ${assembly} \\
      -y ${params.species_name}.proteins.faa

    if [ ! -s "${params.species_name}.proteins.faa" ]; then
        echo "ERROR: ${params.species_name}.proteins.faa is empty" >&2
        exit 1
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gffread: "\$(gffread --version 2>&1 | head -1 || echo unknown)"
        container: "${task.container ?: 'conda'}"
    END_VERSIONS
    """

    stub:
    """
    touch ${params.species_name}.proteins.faa
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gffread: "stub"
    END_VERSIONS
    """
}

// ============================================================
// Process: GT_GFF3_VALIDATE
// Strict GFF3 spec validation with GenomeTools.
// ============================================================
process GT_GFF3_VALIDATE {
    label 'structural_env'
    tag   "gff3_validate"

    conda 'bioconda::genometools-genometools=1.6.6'
    container 'quay.io/biocontainers/genometools-genometools:1.6.6--py311h21ec246_1'
    publishDir "${params.outdir}/07_structural_annotation/merged_annotation", mode: params.publish_mode

    input:
    path gff3

    output:
    path "gff3_validation.txt", emit: report
    path "versions.yml", emit: versions

    script:
    """
    gt gff3validator ${gff3} > gff3_validation.txt 2>&1 || {
        echo "ERROR: ${gff3} failed GFF3 spec validation:" >&2
        cat gff3_validation.txt >&2
        exit 1
    }
    echo "GFF3 validation passed: ${gff3}" >> gff3_validation.txt
    
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        genometools: "\$(gt -version 2>&1 | head -1 | sed 's/gt (GenomeTools) //' || echo unknown)"
        container: "${task.container ?: 'conda'}"
    END_VERSIONS
    """

    stub:
    """
    echo "GT_GFF3_VALIDATE stub completed" > gff3_validation.txt
    
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        genometools: "stub"
    END_VERSIONS
    """
}
