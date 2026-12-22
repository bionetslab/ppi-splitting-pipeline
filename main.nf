#!/usr/bin/env nextflow
nextflow.enable.dsl=2

// Parameter types only (defaults live in conf/params.config): Nextflow 26 passes CLI values
// as Strings, so `--split_only false` would be truthy. Only the entry script's block counts.
params {
    split_only: Boolean
    bias_only: Boolean
    precomputed_split: Boolean
    robustness_test: Boolean
    no_self_pairs: Boolean
    split_seed: Integer
    sampling_seed: Integer
    training_seed: Integer
    bias_seed: Integer
    heatmap_max_per_split: Integer

    // clustering
    cdhit_identity: Float
    cdhit_wordsize: Integer
    kahip_k: Integer
    ilp_kahip_k: Integer

    // positive split
    train_split: Float
    val_split: Float
    test_split: Float
    ilp_epsilon: Float
    ilp_max_sec: Integer

    // negative sampling
    neg_ilp_lambda_degree: Float
    neg_ilp_lambda_taxon_pair: Float
    neg_ilp_lambda_self_loop: Float
    neg_ilp_lambda_jaccard: Float
    neg_ilp_pool_factor: Integer
    neg_ilp_time_limit: Integer
    neg_ilp_mip_gap: Float

    // DDI mode
    ddi_mode: Boolean
    ddi_examples_target: Integer
    ddi_examples_pool_factor: Integer
    ddi_select_max_sec: Integer
}

include { samplesheetToList } from 'plugin/nf-schema'

include { DATA_PREP }        from './subworkflows/data_prep'
include { DATA_PREP_DDI }    from './subworkflows/data_prep_ddi'
include { CLUSTERING }       from './subworkflows/clustering'
include { SPLIT_POSITIVES }  from './subworkflows/split_positives'
include { SELECT_DDI_EXAMPLES } from './subworkflows/select_ddi_examples'
include { EXTRACT_POSITIVES } from './processes/splitting'
include { SAMPLE_NEGATIVES } from './subworkflows/sample_negatives'
include { TRAIN_BASELINE }   from './subworkflows/train_baseline'
include { QC }               from './subworkflows/qc'
include { BIAS_DIAGNOSTICS } from './subworkflows/bias_diagnostics'
include { ROBUSTNESS }       from './subworkflows/robustness'
include { expandSeeds }      from './functions/seeds'
include { negsetNames }      from './functions/negsets'
include { FILTER_SELF_PAIRS } from './processes/data_prep'

include { mqcLabel }        from './functions/mqc_labels'

def isGiven(v) {
    !(v == null || v == [])
}

// val or test may be 0, but not both; train never.
def checkSplitFractions(meta) {
    def fractions = [meta.train_split, meta.val_split, meta.test_split]
    if (!fractions.every { it.toString().isBigDecimal() }) {
        error("Dataset '${meta.id}': train_split=${fractions[0]}, val_split=${fractions[1]}, test_split=${fractions[2]} -- all three must be numbers.")
    }
    def (train, val, test) = fractions.collect { it.toString().toBigDecimal() }
    if (train <= 0 || val < 0 || test < 0 || (val == 0 && test == 0) || (train + val + test - 1).abs() > 1e-6) {
        error("Dataset '${meta.id}': train_split=${train}, val_split=${val}, test_split=${test} -- train_split must be > 0, val_split and test_split must be >= 0 and not both 0, and the three must sum to 1.")
    }
}

// Parse and validate one row's comma-separated negative-set list. Called from PPI_SPLITTING
// so embedding pipelines get the same cross-column checks.
def parseNegsets(meta, candidate_network) {
    def known = ["default", "ilp", "ilp_candidates", "uniform"]
    def names = negsetNames(meta.negative_sampling_method)
    if (!names) {
        error("Dataset '${meta.id}': negative_sampling_method is empty -- name at least one of ${known.join(', ')}.")
    }
    def unknown = names.findAll { n -> !(n in known) }
    if (unknown) {
        error("Dataset '${meta.id}': unknown negative_sampling_method ${unknown.join(', ')} (known: ${known.join(', ')}).")
    }
    if (names.size() != new HashSet(names).size()) {
        error("Dataset '${meta.id}': negative_sampling_method '${meta.negative_sampling_method}' names a method more than once.")
    }
    if ("ilp_candidates" in names && !candidate_network) {
        error("Dataset '${meta.id}': negative_sampling_method lists 'ilp_candidates' but the row supplies no candidate_network.")
    }
    return names
}

// Warn when meta.mqc_labels does not cover exactly the row's negative sets.
def checkMqcLabels(meta, negsets) {
    if (!(meta.mqc_labels instanceof Map)) {
        return
    }
    def given    = meta.mqc_labels.keySet().collect { k -> k.toString() }
    def expected = negsets.collect { n -> n.toString() }
    if (given.toSorted() != expected.toSorted()) {
        log.warn "Dataset '${meta.id}': mqc_labels covers ${given.toSorted().join(', ')} but the row asks for negative sets ${expected.toSorted().join(', ')} -- missing sets fall back to '<id>_<negset>'."
    }
}

// Resolve the run's report order from every display label it will produce.
// params.mqc_order may be a list (config) or a comma-separated string (CLI).
def resolveMqcOrder(rows) {
    def requested = (params.mqc_order instanceof CharSequence)
        ? params.mqc_order.toString().tokenize(',')*.trim().findAll { r -> r }
        : (params.mqc_order ?: []).collect { r -> r.toString().trim() }.findAll { r -> r }

    def sheetOrder = !requested && rows.every { row -> row[0] != null }
    def rankedRows = sheetOrder ? rows.toSorted { row -> row[0] } : rows
    def present = rankedRows.collectMany { row -> row[1] }.unique()
    if (sheetOrder) return present.join(',')

    def ordered = []
    requested.each { r ->
        if (!(r in present)) {
            log.warn "mqc_order names '${r}', which is not a display label of this run -- ignoring it. Labels present: ${present.toSorted().join(', ')}"
        }
        else if (r in ordered) {
            log.warn "mqc_order names '${r}' more than once -- keeping the first occurrence."
        }
        else {
            ordered << r
        }
    }
    // Labels the list did not mention, appended alphabetically.
    def leftover = (present - ordered).toSorted()
    if (requested && !ordered) {
        log.warn "mqc_order was given but matched none of this run's display labels, so the report order is alphabetical. Labels present: ${present.toSorted().join(', ')}"
    }
    return (ordered + leftover).join(',')
}

// One row per PPI dataset. Anything left blank in the samplesheet falls back to the corresponding default in
// conf/params.config, so a single run can process several datasets in parallel, each with its own overrides.
def buildDatasetsChannel() {
    // samplesheetToList() returns each row as a positional list, not a map.
    // Order here must match assets/schema_input.json's `properties`.
    def fields = [
        "id", "ppis", "sequences", "go_annotations", "species", "domain_instances", "cooccurrence", "blast_results",
        "candidate_network", "partition", "node_mapping",
        "train_ppis", "val_ppis", "test_balanced_ppis", "test_realistic_ppis",
        "embedding_model", "cdhit_identity", "cdhit_wordsize", "split_method", "edge_weight",
        "kahip_k", "ilp_kahip_k", "train_split", "val_split", "test_split", "ilp_epsilon", "ilp_max_sec",
        "negative_sampling_method",
        "neg_ilp_time_limit", "neg_ilp_lambda_degree",
        "neg_ilp_lambda_taxon_pair", "neg_ilp_lambda_self_loop", "neg_ilp_lambda_jaccard",
        "neg_ilp_pool_factor", "split_seed", "no_self_pairs",
    ]
    // moduleDir, not projectDir: when included, projectDir is the embedding pipeline's.
    def rows = samplesheetToList(params.samplesheet, "${moduleDir}/assets/schema_input.json")
    rows.each { r ->
        def row_flag = r[fields.indexOf("no_self_pairs")]
        if ((isGiven(row_flag) ? row_flag : params.no_self_pairs) && params.bias_only) {
            error("Dataset '${r[0]}': no_self_pairs can't be combined with --bias_only.")
        }
    }

    return channel.fromList(rows.withIndex()).map { rowList, rowIndex ->
        def row = [fields, rowList].transpose().collectEntries { k, v -> [(k): v] }

        def meta = [
            id                       : row.id,
            embedding_model          : isGiven(row.embedding_model)          ? row.embedding_model          : params.embedding_model,
            cdhit_identity           : isGiven(row.cdhit_identity)           ? row.cdhit_identity           : params.cdhit_identity,
            cdhit_wordsize           : isGiven(row.cdhit_wordsize)           ? row.cdhit_wordsize           : params.cdhit_wordsize,
            split_method             : params.split_only ? "ilp" : (isGiven(row.split_method)             ? row.split_method             : params.split_method),
            edge_weight              : isGiven(row.edge_weight)              ? row.edge_weight              : params.edge_weight,
            kahip_k                  : isGiven(row.kahip_k)                  ? row.kahip_k                  : params.kahip_k,
            ilp_kahip_k              : isGiven(row.ilp_kahip_k)              ? row.ilp_kahip_k              : params.ilp_kahip_k,
            train_split              : isGiven(row.train_split)              ? row.train_split              : params.train_split,
            val_split                : isGiven(row.val_split)                ? row.val_split                : params.val_split,
            test_split               : isGiven(row.test_split)               ? row.test_split               : params.test_split,
            ilp_epsilon              : isGiven(row.ilp_epsilon)              ? row.ilp_epsilon              : params.ilp_epsilon,
            ilp_max_sec              : isGiven(row.ilp_max_sec)              ? row.ilp_max_sec              : params.ilp_max_sec,
            // --split_only keeps ilp/ilp_candidates and forces anything else to ilp.
            negative_sampling_method : params.split_only
                ? ((isGiven(row.negative_sampling_method) && negsetNames(row.negative_sampling_method).every { n -> n in ["ilp", "ilp_candidates"] }) ? row.negative_sampling_method : "ilp")
                : (isGiven(row.negative_sampling_method) ? row.negative_sampling_method : params.negative_sampling_method),
            neg_ilp_time_limit       : isGiven(row.neg_ilp_time_limit)       ? row.neg_ilp_time_limit       : params.neg_ilp_time_limit,
            neg_ilp_lambda_degree    : isGiven(row.neg_ilp_lambda_degree)     ? row.neg_ilp_lambda_degree     : params.neg_ilp_lambda_degree,
            neg_ilp_lambda_taxon_pair: isGiven(row.neg_ilp_lambda_taxon_pair) ? row.neg_ilp_lambda_taxon_pair : params.neg_ilp_lambda_taxon_pair,
            neg_ilp_lambda_self_loop : isGiven(row.neg_ilp_lambda_self_loop)  ? row.neg_ilp_lambda_self_loop  : params.neg_ilp_lambda_self_loop,
            neg_ilp_lambda_jaccard   : isGiven(row.neg_ilp_lambda_jaccard)    ? row.neg_ilp_lambda_jaccard    : params.neg_ilp_lambda_jaccard,
            neg_ilp_pool_factor      : isGiven(row.neg_ilp_pool_factor)       ? row.neg_ilp_pool_factor       : params.neg_ilp_pool_factor,
        ]
        if (isGiven(row.split_seed)) meta.split_seed = row.split_seed  // expandSeeds keeps it instead of expanding
        if (isGiven(row.no_self_pairs) ? row.no_self_pairs : params.no_self_pairs) meta.no_self_pairs = true  // set only when true: keeps other tasks' hashes
        // An absent optional file is [], never null: a `path` input accepts [] but not null.
        def files = [
            samplesheet_index: rowIndex,
            ppis             : row.ppis              ? file(row.ppis,              checkIfExists: true) : [],
            sequences        : row.sequences         ? file(row.sequences,         checkIfExists: true) : [],
            go_annotations   : row.go_annotations    ? file(row.go_annotations,    checkIfExists: true) : [],
            species          : row.species           ? file(row.species,           checkIfExists: true) : [],
            domain_instances : row.domain_instances  ? file(row.domain_instances,  checkIfExists: true) : [],
            cooccurrence     : row.cooccurrence      ? file(row.cooccurrence,      checkIfExists: true) : [],
            blast_results    : row.blast_results     ? file(row.blast_results,     checkIfExists: true) : [],
            candidate_network: row.candidate_network ? file(row.candidate_network, checkIfExists: true) : [],
            partition        : row.partition         ? file(row.partition,         checkIfExists: true) : [],
            node_mapping     : row.node_mapping      ? file(row.node_mapping,      checkIfExists: true) : [],
            // --bias_only: all four precomputed splits; --precomputed_split: train/val/test_balanced (*_instances.csv in DDI mode)
            train_ppis         : row.train_ppis         ? file(row.train_ppis,         checkIfExists: true) : [],
            val_ppis           : row.val_ppis           ? file(row.val_ppis,           checkIfExists: true) : [],
            test_balanced_ppis : row.test_balanced_ppis ? file(row.test_balanced_ppis, checkIfExists: true) : [],
            test_realistic_ppis: row.test_realistic_ppis ? file(row.test_realistic_ppis, checkIfExists: true) : [],
        ]
        tuple(meta, files)
    }
}

// The whole pipeline, as a named workflow so another project can `include` it.
workflow PPI_SPLITTING {
    take:
    datasets_ch   // tuple(meta, filesMap); filesMap keys as in buildDatasetsChannel(), absent = [].
                  // meta may carry an optional mqc_labels map (negset -> MultiQC label).

    main:
    // A parent pipeline without the typed params block above passes `--x false` as the truthy String "false".
    ["split_only", "bias_only", "precomputed_split", "robustness_test", "ddi_mode"].each { k ->
        if (params[k] instanceof CharSequence) {
            error("--${k} is the String '${params[k]}'; declare it Boolean in the entry script's params block.")
        }
    }
    if (params.split_only && params.bias_only) {
        error("--split_only and --bias_only are mutually exclusive.")
    }
    if (params.robustness_test && (params.split_only || params.bias_only)) {
        error("--robustness_test needs the full pipeline and can't be combined with --split_only or --bias_only.")
    }
    if (params.precomputed_split && (params.split_only || params.bias_only)) {
        error("--precomputed_split can't be combined with --split_only or --bias_only.")
    }

    def prep = params.ddi_mode ? ["sequences", "species", "domain_instances"] : ["sequences", "go_annotations", "species"]

    // Validate every caller's datasets here, never rewrite meta: it is the join key.
    validated_ch = datasets_ch.map { meta, f ->
        // Every mode except --bias_only/--precomputed_split reads the raw PPI CSV (DATA_PREP/
        // SPLIT_POSITIVES); those two never touch it, so ppis may be left blank there.
        if (!params.bias_only && !params.precomputed_split && !f.ppis) {
            error("Dataset '${meta.id}' supplies no ppis file, which every mode except --bias_only and --precomputed_split reads.")
        }
        if (!params.bias_only) {
            def missing = prep.findAll { k -> !f[k] }
            if (!params.split_only && !params.precomputed_split && missing && missing.size() < prep.size()) {
                error("Row '${meta.id}' supplies ${(prep - missing).join(', ')} but not ${missing.join(', ')}: give all three or none (none fetches them from ${params.ddi_mode ? 'Pfam' : 'UniProt'}).")
            }
            checkSplitFractions(meta)
            if (!(meta.split_method.toString() in ["ilp", "random", "kahip"])) {
                error("Dataset '${meta.id}': unknown split_method '${meta.split_method}' (known: ilp, random, kahip).")
            }
        }
        // bias_only skips DATA_PREP/CLUSTERING/SPLIT_POSITIVES/
        // SAMPLE_NEGATIVES/TRAIN_BASELINE entirely, so the splits, BLAST hits, GO/species tables, and embeddings
        // must all be supplied precomputed.
        if (params.bias_only) {
            def required = ["train_ppis", "val_ppis", "test_balanced_ppis", "test_realistic_ppis", "species", "blast_results"]
            if (!params.ddi_mode) {
                required << "go_annotations"
            }
            def missing = required.findAll { k -> !f[k] }
            if (missing) {
                error("--bias_only requires every dataset to supply ${required.join(', ')} (dataset '${meta.id}' is missing ${missing.join(', ')}).")
            }
            if (!meta.embedding_model.toString().endsWith(".npz")) {
                error("--bias_only requires embedding_model to be a path to a precomputed .npz (dataset '${meta.id}' has '${meta.embedding_model}') -- there's no embedding step to compute it.")
            }
        }
        // precomputed_split skips CLUSTERING/SPLIT_POSITIVES: the positives come from the given labelled splits
        // (their negatives are discarded and re-sampled), BLAST hits and sequences/GO/species must be supplied.
        if (params.precomputed_split) {
            def required = ["train_ppis", "val_ppis", "test_balanced_ppis"] + prep + ["blast_results"]
            def missing = required.findAll { k -> !f[k] }
            if (missing) {
                error("--precomputed_split requires every dataset to supply ${required.join(', ')} (dataset '${meta.id}' is missing ${missing.join(', ')}).")
            }
        }
        // expandSeeds keeps a seed already in meta, so a caller's key would replace that level's expansion.
        if (meta.containsKey("sampling_seed") || meta.containsKey("training_seed")) {
            error("Dataset '${meta.id}' sets sampling_seed or training_seed in meta; these come from --sampling_seed and --training_seed only.")
        }
        if (meta.containsKey("split_seed") && !params.precomputed_split) {
            error("split_seed is only used with --precomputed_split (dataset '${meta.id}').")
        }
        if (meta.containsKey("split_seed") && !meta.split_seed.toString().isBigInteger()) {
            error("Dataset '${meta.id}': split_seed '${meta.split_seed}' is not an integer.")
        }
        // Without it, --robustness_test would re-label the same given split as each of the 3 split seeds
        if (params.precomputed_split && params.robustness_test && !meta.containsKey("split_seed")) {
            error("--precomputed_split --robustness_test needs split_seed on every dataset: one per released split (dataset '${meta.id}' is missing it).")
        }
        // split_only skips FETCH_DATA/CLUSTERING/TRAIN_BASELINE/QC entirely,
        // split/negative-sampling method choice is no longer per-dataset; it's always the ILP path.
        if (params.split_only) {
            def required = prep + ["partition", "node_mapping"]
            def missing = required.findAll { k -> !f[k] }
            if (missing) {
                error("--split_only requires every dataset to supply ${required.join(', ')} (dataset '${meta.id}' is missing ${missing.join(', ')}).")
            }
            def neg_names = negsetNames(meta.negative_sampling_method)
            if (meta.split_method != "ilp" || !neg_names || !neg_names.every { n -> n in ["ilp", "ilp_candidates"] }) {
                error("--split_only runs the ILP path only, but dataset '${meta.id}' asks for split_method='${meta.split_method}', negative_sampling_method='${meta.negative_sampling_method}' (allowed: ilp, ilp_candidates or both).")
            }
        }
        tuple(meta, f)
    }

    // no_self_pairs rows continue with self-pair-free ppis and candidate_network files.
    // --precomputed_split keeps the given positives as they are; the samplers still skip self pairs.
    self_pairs = validated_ch.branch { meta, f ->
        drop: meta.no_self_pairs && !params.precomputed_split
        keep: true
    }
    no_self = FILTER_SELF_PAIRS(self_pairs.drop.map { meta, f -> tuple(meta, f.ppis, f.candidate_network) })
    checked_ch = self_pairs.keep.mix(
        self_pairs.drop.join(no_self.ppis).join(no_self.candidate_network, remainder: true)
            .map { meta, f, ppis, cand -> tuple(meta, f + [ppis: ppis, candidate_network: cand ?: []]) }
    )

    ppis_ch = checked_ch.map { meta, f -> tuple(meta, f.ppis) }

    // Gate the candidate network on ilp_candidates once, here.
    prepared_ch = checked_ch.map { meta, f ->
        def negsets = parseNegsets(meta, f.candidate_network)
        if (params.bias_only && negsets.size() != 1) {
            error("Dataset '${meta.id}': --bias_only takes one negative set per row, but negative_sampling_method names ${negsets.size()} (${negsets.join(', ')}).")
        }
        checkMqcLabels(meta, negsets)
        // Labels travel comma-joined and single-quoted into MULTIQC's shell command.
        negsets.each { ns ->
            def lbl = mqcLabel(meta, ns)
            if (lbl.contains(',') || lbl.contains("'")) {
                error("Dataset '${meta.id}': MultiQC label '${lbl}' contains ',' or a single quote, which the report order can't carry -- rename the id (or its mqc_labels entry).")
            }
        }
        if (f.candidate_network && !("ilp_candidates" in negsets)) {
            log.warn "${meta.id}: candidate_network supplied but negative_sampling_method does not list 'ilp_candidates' -- ignoring the network"
        }
        tuple(meta, negsets, ("ilp_candidates" in negsets) ? f.candidate_network : [], f.samplesheet_index)
    }
    // tuple(meta, [negset, ...]) -- the negative sets this row wants, in list order.
    negsets_ch = prepared_ch.map { meta, negsets, cand, rowIndex -> tuple(meta, negsets) }
    // tuple(meta, candidate_network or [])
    candidate_network_ch = prepared_ch.map { meta, negsets, cand, rowIndex -> tuple(meta, cand) }

    // One comma-joined report order string; only MULTIQC and DEGREE_RATIO_PLOT take it, so it stays out of other task hashes.
    mqc_order_ch = prepared_ch
        .map { meta, negsets, cand, rowIndex -> tuple(rowIndex, negsets.collect { ns -> mqcLabel(meta, ns) }) }
        .collect(flat: false)
        .map { rows -> resolveMqcOrder(rows) }

    if (params.bias_only) {
        // --bias_only: the four labelled splits come straight from the files map, one negative set per row.
        bias_in = checked_ch.join(negsets_ch).map { meta, f, negsets -> tuple(meta, negsets[0], f) }
        bias = BIAS_DIAGNOSTICS(
            bias_in.map { meta, ns, f -> tuple(meta, ns, f.train_ppis) },
            bias_in.map { meta, ns, f -> tuple(meta, ns, f.val_ppis) },
            bias_in.map { meta, ns, f -> tuple(meta, ns, f.test_balanced_ppis) },
            bias_in.map { meta, ns, f -> tuple(meta, ns, f.test_realistic_ppis) },
            checked_ch.map { meta, f -> tuple(meta, f.blast_results) },
            checked_ch.map { meta, f -> tuple(meta, file(meta.embedding_model, checkIfExists: true)) },
            // A DDI row may leave GO and co-occurrence blank; BIAS_DIAGNOSTICS then skips those attributes.
            // PPI mode ignores the DDI-only cooccurrence column (ADR 0017).
            checked_ch.map { meta, f -> tuple(meta, f.go_annotations) },
            checked_ch.map { meta, f -> tuple(meta, f.species) },
            checked_ch.map { meta, f -> tuple(meta, params.ddi_mode ? f.cooccurrence : []) },
            mqc_order_ch
        )

        // Every emit is defined in both branches so its shape does not depend on the mode.
        instances_ch        = channel.empty()
        sequences_ch        = channel.empty()
        labelled_ch         = channel.empty()
        multiqc_report_ch   = channel.empty()
        labelled_inst_ch    = channel.empty()
        dropped_families_ch = channel.empty()
    } else {
        // Both emit the same channel names, so nothing downstream branches on DDI mode.
        if (params.ddi_mode) {
            data = DATA_PREP_DDI(checked_ch)
        } else {
            data = DATA_PREP(checked_ch)
        }

        if (params.precomputed_split) {
            // --precomputed_split: the given labelled splits fix the positives, so CLUSTERING/SPLIT_POSITIVES
            // never run; only their positives (and FASTA) are recovered, negatives are re-sampled below.
            labelled = checked_ch.flatMap { meta, f ->
                [tuple(meta, "train", f.train_ppis), tuple(meta, "val", f.val_ppis), tuple(meta, "test", f.test_balanced_ppis)]
            }
            pos = EXTRACT_POSITIVES(expandSeeds(labelled.combine(data.sequences, by: 0).combine(data.instances, by: 0), ['split']))
            pos_by = pos.positives.branch { meta, label, csv, fasta ->
                train: label == "train"
                val:   label == "val"
                test:  true
            }
            pos_train_ppis  = pos_by.train.map { meta, label, csv, fasta -> tuple(meta, csv) }
            pos_val_ppis    = pos_by.val.map   { meta, label, csv, fasta -> tuple(meta, csv) }
            pos_test_ppis   = pos_by.test.map  { meta, label, csv, fasta -> tuple(meta, csv) }
            pos_train_fasta = pos_by.train.map { meta, label, csv, fasta -> tuple(meta, fasta) }
            pos_val_fasta   = pos_by.val.map   { meta, label, csv, fasta -> tuple(meta, fasta) }
            pos_test_fasta  = pos_by.test.map  { meta, label, csv, fasta -> tuple(meta, fasta) }
            sorted_mqc      = channel.empty()  // no splitting ran, so no partitioning/redundancy charts
            nr_mqc          = channel.empty()
            blast_ch        = checked_ch.map { meta, f -> tuple(meta, f.blast_results) }
            // Known positives for the negative samplers: the raw ppis if given, else the three given splits.
            all_positives_ch = pos.positives.map { meta, label, csv, fasta -> tuple(meta, csv) }.groupTuple(size: 3)
                .join(expandSeeds(ppis_ch, ['split']))
                .map { meta, csvs, ppis -> tuple(meta, ppis ?: csvs) }
        } else {
            if (params.split_only) {
                // --split_only: partition/node_mapping are precomputed and required
                // (validated above), so CLUSTERING (FETCH_DATA/
                // RUN_BLAST/MAKE_METIS/RUN_KAHIP) never needs to run at all.
                partition_ch    = expandSeeds(checked_ch.map { meta, f -> tuple(meta, f.partition) }, ['split'])
                node_mapping_ch = expandSeeds(checked_ch.map { meta, f -> tuple(meta, f.node_mapping) }, ['split'])
            } else {
                clustered = CLUSTERING(
                    data.sequences, data.lengths,
                    checked_ch.map { meta, f -> tuple(meta, f.blast_results) },
                    data.instances
                )
                partition_ch    = clustered.partition
                node_mapping_ch = clustered.node_mapping
            }

            split = SPLIT_POSITIVES(
                expandSeeds(ppis_ch, ['split']), expandSeeds(data.sequences, ['split']),
                partition_ch, node_mapping_ch,
                expandSeeds(data.instances, ['split'])
            )
            pos_train_ppis  = split.train_ppis
            pos_val_ppis    = split.val_ppis
            pos_test_ppis   = split.test_ppis
            pos_train_fasta = split.train_fasta
            pos_val_fasta   = split.val_fasta
            pos_test_fasta  = split.test_fasta
            sorted_mqc      = split.sorted_mqc
            nr_mqc          = split.nr_mqc
            all_positives_ch = expandSeeds(ppis_ch, ['split'])
            blast_ch        = params.split_only ? channel.empty() : clustered.blast_out
        }

        if (params.ddi_mode) {
            fixed_ch = params.precomputed_split ? pos.fixed.groupTuple(size: 3) : pos_train_ppis.map { meta, csv -> tuple(meta, []) }
            sel = SELECT_DDI_EXAMPLES(
                pos_train_ppis, pos_val_ppis, pos_test_ppis, pos_train_fasta, pos_val_fasta, pos_test_fasta,
                expandSeeds(data.instances, ['split']), expandSeeds(candidate_network_ch, ['split']), fixed_ch
            )
            pos_train_ppis = sel.train_ppis
            pos_val_ppis   = sel.val_ppis
            pos_test_ppis  = sel.test_ppis
            sorted_mqc     = sorted_mqc.mix(sel.mqc)
            ddi_files_ch   = sel.ddi_files
        } else {
            ddi_files_ch = channel.empty()
        }

        def to_sampling = ['split', 'sampling']
        neg = SAMPLE_NEGATIVES(
            expandSeeds(pos_train_ppis, ['sampling']), expandSeeds(pos_val_ppis, ['sampling']), expandSeeds(pos_test_ppis, ['sampling']),
            expandSeeds(data.species, to_sampling), expandSeeds(data.go_annotations, to_sampling),
            expandSeeds(candidate_network_ch, to_sampling),
            // DDI mode only (empty in PPI mode)
            expandSeeds(ddi_files_ch, ['sampling']), expandSeeds(data.instances, to_sampling),
            expandSeeds(negsets_ch, to_sampling),
            expandSeeds(all_positives_ch, ['sampling'])
        )

        // --split_only stops here: SOLVE_ILP (via SPLIT_POSITIVES) + CDHIT2D +
        // REMOVE_REDUNDANT + SAMPLE_NEGATIVES_ILP have already produced and
        // published the four split files; TRAIN_BASELINE/QC add nothing this
        // mode asks for.
        multiqc_report_ch = channel.empty()
        if (!params.split_only) {
            def all_levels  = ['split', 'sampling', 'training']
            def to_training = ['sampling', 'training']
            // EMBED_SEQUENCES embeds the union of all these FASTAs once per
            // embedding model, so expanding them doesn't repeat any embedding.
            train_fasta = expandSeeds(pos_train_fasta, to_training)
            val_fasta   = expandSeeds(pos_val_fasta, to_training)
            test_fasta  = expandSeeds(pos_test_fasta, to_training)
            neg_train          = expandSeeds(neg.train, ['training'])
            neg_val            = expandSeeds(neg.val, ['training'])
            neg_test_balanced  = expandSeeds(neg.test_balanced, ['training'])
            neg_test_realistic = expandSeeds(neg.test_realistic, ['training'])

            baseline = TRAIN_BASELINE(
                train_fasta, val_fasta, test_fasta,
                neg_train, neg_val, neg_test_balanced, neg_test_realistic
            )

            if (params.robustness_test) {
                robustness = ROBUSTNESS(baseline.metrics, mqc_order_ch)
                multiqc_report_ch = robustness.multiqc_report
            } else {
                blast_out = expandSeeds(blast_ch, all_levels)

                bias = BIAS_DIAGNOSTICS(
                    neg_train, neg_val, neg_test_balanced, neg_test_realistic,
                    blast_out, baseline.embeddings,
                    expandSeeds(data.go_annotations, all_levels), expandSeeds(data.species, all_levels),
                    expandSeeds(data.cooccurrence, all_levels),
                    mqc_order_ch
                )

                qc = QC(
                    bias.scatter.mix(bias.degree_ratio), blast_out,
                    train_fasta, val_fasta, test_fasta,
                    sorted_mqc, nr_mqc, neg.mqc, baseline.mqc,
                    mqc_order_ch
                )
                multiqc_report_ch = qc.multiqc_report
            }
        }
        // Expanded like labelled, so these join on meta.
        instances_ch        = expandSeeds(data.instances, to_sampling)
        sequences_ch        = expandSeeds(data.sequences, to_sampling)
        labelled_ch         = neg.labelled
        labelled_inst_ch    = neg.labelled_inst
        dropped_families_ch = data.dropped_families
    }

    emit:
    // negset is a tuple field, not a meta key: join these on `by: [0, 1]`.
    // Under --bias_only every channel is empty.
    instances        = instances_ch       // tuple(meta, instances.tsv); (meta, []) in PPI mode
    sequences        = sequences_ch       // tuple(meta, sequences.fasta)
    labelled         = labelled_ch        // tuple(meta, negset, label, csv) at family level
    labelled_inst    = labelled_inst_ch   // same, at domain-instance level; empty in PPI mode
    multiqc_report   = multiqc_report_ch  // path multiqc_report.html; empty under --split_only and --bias_only
    dropped_families = dropped_families_ch  // tuple([id: "_shared"], tsv); at most one item, never join() it
}

workflow {
    PPI_SPLITTING( buildDatasetsChannel() )
}
