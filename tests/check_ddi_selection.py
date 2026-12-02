import random

from select_examples import (
    SolveContext,
    Unit,
    component_partition,
    greedy_component,
    partition_reserve,
    solve_selection,
)
from utils import diverse_pick


def unit(split, a, b):
    return Unit(split, "pos", {}, a, b, [(a, b)], 1)


parents = {"p1": "P", "p2": "P", "q1": "Q", "q2": "Q", "r": "R", "s": "S"}
a = unit("train", "p1", "q1")
b = unit("val", "p2", "r")
c = unit("train", "q2", "s")
assert component_partition([c, a, b], parents, {"P"}) == [[a, b], [c]]

x, y, z = ("p1", "q1"), ("p2", "q2"), ("r", "s")
for seed in range(10):
    picked = set(diverse_pick([x, y, z], 2, parents, random.Random(seed)))
    assert picked in ({x, z}, {y, z})

weights = {"train": 3, "val": 1, "test": 0}
unused = {str(i) for i in range(100)}
reserve = partition_reserve(unused, weights, 42, False)
assert not reserve["test"]
assert len(reserve["train"]) > len(reserve["val"]) > 0
assert reserve["train"].isdisjoint(reserve["val"])
assert reserve["train"] | reserve["val"] == unused
assert partition_reserve(unused, weights, 42, True) == dict.fromkeys(weights, unused)

for method in ("greedy", "SCIP"):
    units = [unit("train", "p1", "q1"), unit("val", "p2", "r")]
    if method == "greedy":
        greedy_component(units, parents, {"P"}, 1, 42, "component")
    else:
        assert solve_selection(units, parents, {"P"}, 1, 0.1, 30, SolveContext(solver=method))
    assert sorted(len(u.picked) for u in units) == [0, 1]
    claimed = [{parents[i] for pair in u.picked for i in pair} for u in units]
    assert claimed[0].isdisjoint(claimed[1])
