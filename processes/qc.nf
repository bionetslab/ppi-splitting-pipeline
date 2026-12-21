// One task per (dataset, attribute, negative set).
process BIAS_ANALYSIS {
    // Per negative set: the filename carries no set name. --bias_only samples nothing, so no set folder.
    publishDir(path: { "${params.outdir}/${meta.id}/bias" + (params.bias_only ? "" : "/${negset}") }, mode: 'copy')
    tag "${meta.id}_${negset}_${attribute}"
    label 'error_retry'

    input:
    tuple val(meta), val(attribute), val(negset),
          path(train_csv), path(val_csv), path(test_balanced_csv), path(test_realistic_csv),
          path(blast_tsv), path(embeddings), path(go_annotations), path(species), path(cooccurrence)

    output:
    tuple val(meta), val(negset), path("*_bias_mqc.tsv"), emit: mqc, optional: true

    script:
    // [] for a --bias_only DDI row without GO, or for a DDI row without a Pfam fetch or a supplied co-occurrence file.
    def go_arg = go_annotations ? "--go_annotations  ${go_annotations}" : ''
    def cooc_arg = cooccurrence ? "--cooccurrence    ${cooccurrence}" : ''
    """
    bias_analysis.py \\
        --attribute       ${attribute} \\
        --train           ${train_csv} \\
        --val             ${val_csv} \\
        --test_balanced   ${test_balanced_csv} \\
        --test_realistic  ${test_realistic_csv} \\
        --blast           ${blast_tsv} \\
        --embeddings      ${embeddings} \\
        ${go_arg} \\
        --species         ${species} \\
        ${cooc_arg} \\
        --seed            ${params.bias_seed}
    """
}

// id is the MultiQC display label for one (dataset, negative set), not meta.id.
process COLLECT_BIAS {
    tag "${id}_bias_scatter"

    input:
    tuple val(id), path(tsvs)

    output:
    tuple val(id), path("bias_scatter_mqc.html"), emit: mqc

    script:
    """
    collect_bias.py ${tsvs} --id ${id}
    """
}

// Run-wide: one manifest row per (dataset, negative set) label; every label
// brings its four split CSVs in SPLITS order, so files[4*i .. 4*i+3] belong to labels[i].
process DEGREE_RATIO_PLOT {
    tag "degree_ratio"

    input:
    val  labels
    path files, stageAs: "?/*"
    val  mqc_order  // comma-joined display labels, in report order

    output:
    tuple val("degree_ratio"), path("degree_ratio_mqc.html"), emit: mqc

    script:
    def rows = [labels, files.collate(4)].transpose().collect { l, fs -> ([l] + fs).join(' ') }.join(' ')
    """
    printf '%s %s %s %s %s\\n' ${rows} > manifest.txt
    plot_degree_ratio.py --manifest manifest.txt --mqc-order '${mqc_order}' ${params.ddi_mode ? "--ddi" : ""}
    """

    stub:
    """
    touch degree_ratio_mqc.html
    """
}

// `id` (meta.id) is the publishDir component, `label` the MultiQC display label;
// they differ for a row with several negative sets.
process SIMILARITY_HEATMAP {
    publishDir(path: { "${params.outdir}/${id}/multiqc" }, mode: 'copy')
    tag "${label}_heatmap"

    input:
    tuple val(id), val(label), path(train_fasta), path(val_fasta), path(test_fasta), path(blast_tsv)

    output:
    tuple val(id), path("similarity_heatmap_mqc.html")

    script:
    """
    plot_similarity_heatmap.py \\
        --train_fasta ${train_fasta} \\
        --val_fasta   ${val_fasta} \\
        --test_fasta  ${test_fasta} \\
        --blast       ${blast_tsv} \\
        --max_per_split ${params.heatmap_max_per_split} \\
        --seed        ${params.bias_seed} \\
        --id          ${label}
    """
}

// --robustness_test: aggregates one dataset's classifier metrics over every
// (split, sampling, training) seed combination, per negative set. seeds[i] holds the
// [split, sampling, training] seeds of metrics[i]; both lists come from the
// same groupTuple(), so their order matches.
process ROBUSTNESS_SUMMARY {
    publishDir(path: { "${params.outdir}/${id}/robustness" + (negset ? "/${negset}" : "") }, mode: 'copy')
    tag "${label}_robustness"

    input:
    tuple val(id), val(negset), val(label), val(seeds), path(metrics, stageAs: "?/*")  // negset: "" for a row with one negative set

    output:
    tuple val(id), path("robustness_summary_mqc.tsv"), emit: mqc
    path "robustness_runs.tsv"

    script:
    def files = metrics instanceof List ? metrics : [metrics]
    def rows = [files, seeds].transpose().collect { f, s -> ([f] + s).join(' ') }.join(' ')
    """
    printf '%s\\t%s\\t%s\\t%s\\n' file split_seed sampling_seed training_seed ${rows} > manifest.tsv
    robustness_summary.py --manifest manifest.tsv --id ${label}
    """
}

// One combined report for the whole run. stageAs: "?/*" stages each
// dataset's contributions into its own numbered subdirectory, since
// same-named files (e.g. classifier_metrics_mqc.tsv) would otherwise
// collide -- MultiQC scans subdirectories recursively, so this is transparent.
// relabel_mqc.py applies the run-wide dataset order here, so it stays out of the
// emitting tasks' hashes, and pins the section order MultiQC would otherwise take
// from channel arrival.
process MULTIQC {
    publishDir(path: { "${params.outdir}/multiqc" }, mode: 'copy')
    tag "multiqc"

    input:
    path multiqc_files, stageAs: "?/*"
    val  mqc_order  // comma-joined display labels, in report order

    output:
    path "multiqc_report.html", emit: report
    path "multiqc_report_data", emit: data

    script:
    """
    relabel_mqc.py . \\
        --out       relabelled \\
        --mqc-order '${mqc_order}' \\
        --config    multiqc_config.yml

    multiqc relabelled \\
        -c multiqc_config.yml \\
        --title "${params.ddi_mode ? 'DDI' : 'PPI'} Splitting Pipeline" \\
        --filename multiqc_report.html
    """
}
