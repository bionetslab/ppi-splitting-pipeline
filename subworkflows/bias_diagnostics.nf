include { BIAS_ANALYSIS; COLLECT_BIAS; DEGREE_RATIO_PLOT } from '../processes/qc'
include { mqcLabel } from '../functions/mqc_labels'

// Runs BIAS_ANALYSIS for every attribute applicable to each dataset and
// negative set, and collects the results into one scatter per pair. Shared by
// the full pipeline and --bias_only, so the attribute list and the
// same_species rule live in exactly one place.
workflow BIAS_DIAGNOSTICS {
    take:
    train_ppis            // tuple(meta, negset, path)
    val_ppis
    test_balanced_ppis
    test_realistic_ppis
    blast_out             // tuple(meta, path)
    embeddings
    go_annotations_ch     // tuple(meta, path_or_[])
    species_ch
    mqc_order             // comma-joined display labels, in report order

    main:
    // Whether to include "same_species" depends on each dataset's own
    // species.tsv, so it's computed per-dataset here rather than with a
    // single run-wide collect().
    // DDI mode has no GO annotations, so it drops the GO attributes and adds parent_degree.
    // Names must match bias_analysis.py's ATTRIBUTES (its argparse choices).
    attrs_ch = species_ch.map { meta, sp ->
        def taxa = sp.splitCsv(header: true, sep: '\t').collect { it.taxon_id }.unique()
        def attrs = params.ddi_mode
            ? ["sequence_similarity", "embedding_similarity", "self_interactions",
               "topology_shortcut", "parent_degree"]
            : ["sequence_similarity", "embedding_similarity",
               "functional_relatedness_BP", "functional_relatedness_MF",
               "functional_relatedness_CC", "self_interactions",
               "topology_shortcut"]
        if (taxa.size() > 1) attrs << "same_species"
        tuple(meta, attrs)
    }.flatMap { meta, attrs -> attrs.collect { a -> tuple(meta, a) } }

    // join(by: [0, 1]): a join on meta alone would pair one negative set's
    // train CSV with another's val CSV.
    negset_splits = train_ppis.join(val_ppis, by: [0, 1])
        .join(test_balanced_ppis,  by: [0, 1])
        .join(test_realistic_ppis, by: [0, 1])
    // tuple(meta, negset, train, val, test_balanced, test_realistic)

    // blast/embeddings/go/species are one-per-dataset; combine(by: 0) broadcasts
    // them to every (attribute, negative set) pair rather than a full cross-join.
    bias_inputs = negset_splits
        .combine(attrs_ch, by: 0)
        .map { meta, negset, train, val, tb, tr, attr -> tuple(meta, attr, negset, train, val, tb, tr) }
        .combine(blast_out,         by: 0)
        .combine(embeddings,        by: 0)
        .combine(go_annotations_ch, by: 0)
        .combine(species_ch,        by: 0)

    bias = BIAS_ANALYSIS(bias_inputs)

    // Group by the negset-qualified label so a row's sets get separate scatters.
    bias_by_negset = bias.mqc.flatMap { meta, negset, f ->
        def files = (f instanceof List) ? f : [f]
        files.collect { ff -> tuple(mqcLabel(meta, negset), ff) }
    }
    scatter = COLLECT_BIAS(bias_by_negset.groupTuple())

    // ADR 0016: one run-wide degree-ratio section in DDI mode; --bias_only publishes no report.
    degree_ratio = channel.empty()
    if (params.ddi_mode && !params.bias_only) {
        by_label = negset_splits
            .map { meta, negset, train, val, tb, tr -> [mqcLabel(meta, negset), [train, val, tb, tr]] }
            .toSortedList { a, b -> a[0] <=> b[0] }  // arrival order would change the task hash
        degree_ratio = DEGREE_RATIO_PLOT(
            by_label.map { items -> items.collect { it[0] } },
            by_label.map { items -> items.collectMany { it[1] } },
            mqc_order
        ).mqc
    }

    emit:
    scatter      = scatter.mqc   // tuple(display label, bias_scatter_mqc.html)
    degree_ratio = degree_ratio  // tuple("degree_ratio", degree_ratio_mqc.html); empty in PPI mode and under --bias_only
}
