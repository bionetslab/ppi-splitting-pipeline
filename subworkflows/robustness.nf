include { ROBUSTNESS_SUMMARY; MULTIQC } from '../processes/qc'
include { negsetSuffix } from '../functions/negsets'
include { mqcLabel } from '../functions/mqc_labels'

// --robustness_test replaces BIAS_DIAGNOSTICS/QC: every dataset's classifier
// metrics from all (split, sampling, training) seed combinations are
// aggregated into one variance summary per dataset, and the MultiQC report
// shows only those summaries.
workflow ROBUSTNESS {
    take:
    clf_mqc    // tuple(meta, negset, path or [paths]) -- one item per seed combination and negative set
    mqc_order  // comma-joined display labels, in report order

    main:
    // TRAIN_CLASSIFIER emits one file per test set; flatten to one
    // (id, negset, label, seeds, file) item per file before grouping per dataset and negative set.
    runs = clf_mqc.flatMap { meta, negset, f ->
        def files = (f instanceof List) ? f : [f]
        def ns = negsetSuffix(meta, negset) ? negset : ""
        files.collect { ff -> tuple(meta.id, ns, mqcLabel(meta, negset), [meta.split_seed, meta.sampling_seed, meta.training_seed], ff) }
    }.groupTuple(by: [0, 1, 2])

    summary = ROBUSTNESS_SUMMARY(runs)

    multiqc = MULTIQC(summary.mqc.map { id, f -> f }.collect(), mqc_order)

    emit:
    multiqc_report = multiqc.report
}
