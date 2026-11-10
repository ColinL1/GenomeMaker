// ============================================================
// modules/03f_final_snail.nf
// Snail plot and BlobDir of the finalised assembly (sorted scaffolds,
// with the BUSCO of that same FASTA).
// ============================================================

nextflow.enable.dsl = 2

include { meta_yaml_lines } from './03_assembly_filtering.nf'

// ============================================================
// Process: FINAL_SNAIL
// blobtools create + add --busco + snail plot
// ============================================================
process FINAL_SNAIL {
    label 'blobtools_env'
    label 'res_small'
    tag   "final_snail"

    conda 'bioconda::blobtoolkit'
    container 'genomehubs/blobtoolkit:4.4.4'
    publishDir "${params.outdir}/03f_final_snail", mode: params.publish_mode

    input:
    path assembly
    path busco_table
    val  taxid
    path taxdump_dir

    output:
    path "final_blobdir",  emit: blobdir
    path "*snail*.png",    emit: plot
    path "versions.yml",   emit: versions

    script:
    def record_type = params.scaffold_reference ? 'scaffold' : 'contig'
    def meta = meta_yaml_lines().collect { l -> l == '    record_type: contig' ? "    record_type: ${record_type}" : l }
                                .collect { l -> "'${l}'" }.join(' ')
    """
    export HOME=\$PWD
    printf '%s\\n' ${meta} > meta.yaml

    blobtools create \\
      --fasta ${assembly} \\
      --meta meta.yaml \\
      --taxid ${taxid} \\
      --taxdump ${taxdump_dir} \\
      final_blobdir

    blobtools add --busco ${busco_table} final_blobdir

    blobtools view \\
      --plot \\
      --view snail \\
      --format png \\
      --out . \\
      final_blobdir

    ls *snail*.png >/dev/null 2>&1 || { echo "ERROR: no snail plot produced" >&2; exit 1; }

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        blobtoolkit: "\$(blobtools --version 2>&1 | head -1 || echo unknown)"
        container: "${task.container ?: 'conda'}"
    END_VERSIONS
    """

    stub:
    """
    mkdir -p final_blobdir
    touch final.snail.png

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        blobtoolkit: "stub"
    END_VERSIONS
    """
}
