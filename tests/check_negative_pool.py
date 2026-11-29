from itertools import combinations_with_replacement
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from reconstruct_neg_ilp_diagnostics import reconstruct
from sample_negatives_ilp import SamplingConfig, build_candidate_set, exclude_positives, load_candidate_network


def pairs(rows):
    return {tuple(row) for row in rows.tolist()}


positive = np.array([(0, 1), (2, 3), (0, 2)])
all_pairs = set(combinations_with_replacement(range(4), 2))
cfg = SamplingConfig(max_candidates=3, lambda_self_loop=0, seed=17)

with TemporaryDirectory() as directory:
    path = Path(directory) / "network.csv"
    network = all_pairs - {(3, 3), (0, 3)}
    path.write_text("protein1,protein2\n" + "".join(f"P{i},P{j}\n" for i, j in sorted(network)))
    index = {f"P{i}": i for i in range(4)}
    for restricted in (False, True):
        if restricted:
            original = load_candidate_network(path, index, pairs(positive), cfg)
            eligible = network - pairs(positive)
        else:
            original = build_candidate_set(4, positive, cfg, max_candidates=3, seed=cfg.seed)
            eligible = all_pairs - pairs(positive)
        extra = original[:1]

        def pool(required, forbidden):
            if restricted:
                return load_candidate_network(path, index, pairs(positive), cfg, forbidden, required)
            return exclude_positives(original, positive, forbidden, 4, required, cfg.seed)

        kept = pairs(original[1:])
        assert pairs(pool(2, extra)) == kept
        refilled = pool(3, extra)
        assert len(refilled) == len(pairs(refilled)) == 3
        assert kept < pairs(refilled) <= eligible - pairs(extra)
        assert np.array_equal(refilled, pool(3, extra))
        assert not len(pool(3, np.array(sorted(eligible))))

with TemporaryDirectory() as directory:
    split_csv = Path(directory) / "train.csv"
    split_csv.write_text("protein1,protein2,label\nA,B,1\nA,A,0\n")
    all_positives = [{"protein1": "A", "protein2": "B"}, {"protein1": "B", "protein2": "B"}]
    lambdas = {f"lambda_{name}": 0.0 for name in ("degree", "taxon_pair", "self_loop", "jaccard")}
    row = reconstruct("train", split_csv, all_positives, lambdas, 17, None, None, pool_factor=2)
    assert row["n_candidates"] == 1
