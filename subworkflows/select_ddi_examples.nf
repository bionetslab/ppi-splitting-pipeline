include { SELECT_EXAMPLES } from '../processes/splitting'

// DDI mode: family pairs become domain-instance pairs, each parent protein
// claimed by at most one split, so one task sees all three splits. Under
// --precomputed_split, fixed_ch holds the given positive instance pairs.
workflow SELECT_DDI_EXAMPLES {
    take:
    fam_train             // tuple(meta, csv)
    fam_val               // tuple(meta, csv)
    fam_test              // tuple(meta, csv)
    fasta_train           // tuple(meta, fasta)
    fasta_val             // tuple(meta, fasta)
    fasta_test            // tuple(meta, fasta)
    instances_ch          // tuple(meta, instances)
    candidate_network_ch  // tuple(meta, candidate_network_or_[])
    fixed_ch              // tuple(meta, [train_fixed.csv, val_fixed.csv, test_fixed.csv] or [])

    main:
    gurobi_license_ch = params.gurobi_license
        ? channel.value(file(params.gurobi_license, checkIfExists: true))
        : channel.value([])

    sel_inputs = fam_train.join(fam_val).join(fam_test)
        .join(fasta_train).join(fasta_val).join(fasta_test)
        .join(instances_ch).join(candidate_network_ch).join(fixed_ch)

    sel = SELECT_EXAMPLES(sel_inputs, gurobi_license_ch)

    // Keyed (meta, split) for SAMPLE_NEGATIVES' combine(by: [0, 1]), which
    // broadcasts the test entry to both test_balanced and test_realistic.
    ddi_files = sel.train_examples.join(sel.train_candidates).join(sel.train_universe).join(sel.train_reserve).join(fasta_train)
            .map { meta, ex, cand, uni, res, fa -> tuple(meta, "train", ex, cand, uni, res, fa) }
        .mix(sel.val_examples.join(sel.val_candidates).join(sel.val_universe).join(sel.val_reserve).join(fasta_val)
            .map { meta, ex, cand, uni, res, fa -> tuple(meta, "val", ex, cand, uni, res, fa) })
        .mix(sel.test_examples.join(sel.test_candidates).join(sel.test_universe).join(sel.test_reserve).join(fasta_test)
            .map { meta, ex, cand, uni, res, fa -> tuple(meta, "test", ex, cand, uni, res, fa) })

    emit:
    // SELECT_EXAMPLES drops DDIs left with zero examples.
    train_ppis = sel.train_ppis
    val_ppis   = sel.val_ppis
    test_ppis  = sel.test_ppis
    ddi_files  = ddi_files  // tuple(meta, split, examples, candidate_examples, universe, reserve, fasta)
    mqc        = sel.mqc
}
