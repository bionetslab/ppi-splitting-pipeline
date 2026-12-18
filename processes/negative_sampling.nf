include { mqcLabel } from '../functions/mqc_labels'

// nsuffix goes on the output filename, never on --split-name: that is looked up
// in utils.SPLIT_ORDER, and an unknown name fails the task.
process SAMPLE_NEGATIVES_DEGREE {
    publishDir(path: { params.robustness_test ? "${params.outdir}/${meta.id}/robustness/split${meta.split_seed}/sampling${meta.sampling_seed}" : "${params.outdir}/${meta.id}" }, mode: 'copy', saveAs: { f -> f.endsWith('_mqc.tsv') ? null : f })
    tag "${meta.id}${nsuffix}_${label}: seeds ${meta.split_seed}/${meta.sampling_seed}"
    label 'error_retry'

    input:
    // Staged under a fixed name distinct from "${label}${nsuffix}.csv" -- otherwise
    // for label in {train, val} the output would overwrite the staged input
    // symlink, corrupting the upstream task's cached output on -resume.
    tuple val(meta), val(negset), val(label), val(nsuffix), path(positives, stageAs: 'positives_in.csv'), val(ratio), val(uniform), path(all_positives, stageAs: 'all_positives/*')  // label: "train" | "val" | "test_balanced" | "test_realistic"

    output:
    tuple val(meta), val(negset), val(label), val(nsuffix), path("${label}${nsuffix}.csv"), emit: labelled
    tuple val(meta), path("${label}*_mqc.tsv"),                                             emit: mqc

    script:
    def uniform_flag = uniform ? '--uniform' : ''
    def self_flag    = meta.no_self_pairs ? '--no-self-pairs' : ''
    """
    sample_negatives.py \\
        --positives  ${positives} \\
        --all-positives ${all_positives} \\
        --output     ${label}${nsuffix}.csv \\
        --split-name ${label} \\
        --ratio      ${ratio} \\
        ${uniform_flag} \\
        ${self_flag} \\
        --seed       ${meta.sampling_seed} \\
        --id         ${mqcLabel(meta, negset)}
    """
}

process SAMPLE_NEGATIVES_ILP {
    publishDir(path: { params.robustness_test ? "${params.outdir}/${meta.id}/robustness/split${meta.split_seed}/sampling${meta.sampling_seed}" : "${params.outdir}/${meta.id}" }, mode: 'copy', saveAs: { f -> f.endsWith('_mqc.tsv') ? null : f })
    tag "${meta.id}${nsuffix}_${label}: seeds ${meta.split_seed}/${meta.sampling_seed}"
    label 'error_retry'
    label 'gurobi'

    input:
    // positives is staged under a fixed name distinct from any "${label}${nsuffix}.csv"
    // output -- see SAMPLE_NEGATIVES_DEGREE above for why that matters.
    tuple val(meta), val(negset), val(label), val(nsuffix), path(positives, stageAs: 'positives_in.csv'), val(neg_ratio), path(species), path(go_annotations), path(candidate_network), path(all_positives, stageAs: 'all_positives/*')  // label: "train" | "val" | "test_balanced" | "test_realistic"
    path gurobi_license  // optional; [] if params.gurobi_license is unset

    output:
    tuple val(meta), val(negset), val(label), val(nsuffix), path("${label}${nsuffix}.csv"), emit: labelled
    tuple val(meta), path("${label}*_mqc.tsv"),                                             emit: mqc

    script:
    def go_arg   = go_annotations ? "--go-annotations ${go_annotations}" : ''
    def cand_arg = candidate_network ? "--candidate-network ${candidate_network}" : ''
    def lic_arg  = gurobi_license    ? "--gurobi-license ${gurobi_license}"        : ''
    def self_arg = meta.no_self_pairs ? '--no-self-pairs' : ''
    """
    n_positives=\$(( \$(wc -l < ${positives}) - 1 ))  # -1 for the header row
    max_candidates=\$(( ${meta.neg_ilp_pool_factor} * n_positives ))

    sample_negatives_ilp.py \\
        --positives          ${positives} \\
        --all-positives      ${all_positives} \\
        --output             ${label}${nsuffix}.csv \\
        --split-name         ${label} \\
        --neg-ratio          ${neg_ratio} \\
        --species            ${species} \\
        ${go_arg} \\
        ${cand_arg} \\
        ${lic_arg} \\
        ${self_arg} \\
        --lambda-degree      ${meta.neg_ilp_lambda_degree} \\
        --lambda-taxon-pair  ${meta.neg_ilp_lambda_taxon_pair} \\
        --lambda-self-loop   ${meta.neg_ilp_lambda_self_loop} \\
        --lambda-jaccard     ${meta.neg_ilp_lambda_jaccard} \\
        --solver             ${params.neg_ilp_solver} \\
        --time-limit         ${meta.neg_ilp_time_limit} \\
        --mip-gap            ${params.neg_ilp_mip_gap} \\
        --threads            ${task.cpus} \\
        --seed               ${meta.sampling_seed} \\
        --diagnostics-out    ${label}_mqc.tsv \\
        --residuals-out      ${label}_residuals_mqc.tsv \\
        --max-candidates     \$max_candidates \\
        --verbose \\
        --id                 ${mqcLabel(meta, negset)}
    """
}

// DDI mode only: turns the labelled family pairs into domain-instance pairs --
// positives from SELECT_EXAMPLES' examples, negatives drawn from the split's universe.
process EXPAND_NEGATIVES {
    publishDir(path: { params.robustness_test ? "${params.outdir}/${meta.id}/robustness/split${meta.split_seed}/sampling${meta.sampling_seed}" : "${params.outdir}/${meta.id}" }, mode: 'copy', saveAs: { f -> f.endsWith('_mqc.tsv') ? null : f })
    tag "${meta.id}${nsuffix}_${label}: seeds ${meta.split_seed}/${meta.sampling_seed}"
    label 'error_retry'

    input:
    // split is the SELECT_EXAMPLES split ("test" for both test labels). labelled
    // is staged under a fixed name -- see SAMPLE_NEGATIVES_DEGREE.
    tuple val(meta), val(split), val(negset), val(label), val(nsuffix),
          path(labelled, stageAs: 'labelled_in.csv'),
          path(examples), path(candidate_examples), path(universe), path(fasta),
          path(instances)

    output:
    tuple val(meta), val(negset), val(label), val(nsuffix), path("${label}${nsuffix}_instances.csv"), emit: labelled
    tuple val(meta), path("${label}*_mqc.tsv"),                                                       emit: mqc

    script:
    def self_flag = meta.no_self_pairs ? '--no-self-pairs' : ''
    """
    expand_negatives.py \\
        --labelled           ${labelled} \\
        --examples           ${examples} \\
        --candidate-examples ${candidate_examples} \\
        --universe           ${universe} \\
        --instances          ${instances} \\
        --fasta              ${fasta} \\
        --output             ${label}${nsuffix}_instances.csv \\
        --split-name         ${label} \\
        ${self_flag} \\
        --seed               ${meta.sampling_seed} \\
        --id                 ${mqcLabel(meta, negset)} \\
        ${meta.split_method == 'random' || label == 'test_realistic' ? '--no-instance-balance' : ''}
    """
}
