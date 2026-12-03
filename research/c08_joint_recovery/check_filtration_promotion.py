"""Bounded reference-time activation check for the shared HT->CT edge."""
from fractions import Fraction
from pathlib import Path
import json
import hashlib
import sys

sys.dont_write_bytecode = True
import independent_source_audit as algebra

HERE = Path(__file__).resolve().parent
fits = json.loads((algebra.BASE / "research/source_ensemble/PANEL_FITS.json").read_text(encoding="utf-8-sig"))
sources = {age: {row["omitted"][0]: sum(1 << i for i in row["edge_indices"])
                 for row in fits if row["module"] == ["C08"] and row["age"] == [age]}
           for age in ["EA", "MA"]}


def events(source_masks):
    count = len(source_masks)
    return {Fraction(0), Fraction(1)} | {
        1 - Fraction(support, count) for i in range(90)
        if (support := sum(mask >> i & 1 for mask in source_masks.values()))}


def graph_at(source_masks, t):
    count = len(source_masks)
    return sum(1 << i for i in range(90)
               if (support := sum(mask >> i & 1 for mask in source_masks.values()))
               and 1 - Fraction(support, count) <= t)


ht_ct = 1 << algebra.INDEX[3, 0]
data = json.loads((HERE / "JOINT_RECOVERY_28.json").read_text())
result = {"promoted_edge": "HT->CT", "promoted_mask": hex(ht_ct), "optima": []}
birth_reference = graph_at(sources["EA"], Fraction(7, 15))
birth_background = graph_at(sources["MA"], Fraction(7, 15))
birth_boundaries = algebra.boundaries(birth_reference)
birth_h = next(z for z in algebra.cycles(birth_reference) if algebra.residual(z, birth_boundaries))
birth_representatives = [birth_h ^ b for b in algebra.span(birth_boundaries.values())]
assert len(algebra.cycles(birth_reference)) - len(birth_boundaries) == 1
assert len(birth_representatives) == 4 and all(z & ht_ct for z in birth_representatives)
assert not birth_background & ht_ct
assert graph_at(sources["MA"], Fraction(1)) & ht_ct
result["birth_carrier_certificate"] = {
    "t": "7/15", "A": hex(birth_reference), "G": hex(birth_background),
    "h": hex(birth_h), "all_representatives": [hex(z) for z in birth_representatives],
    "all_require_promoted_edge": True, "edge_shared_at_terminal": True}
for age in sources:
    recurrence = Fraction(sum(bool(g & ht_ct) for g in sources[age].values()), len(sources[age]))
    result[age + "_recurrence"] = str(recurrence)
for optimum in data["all_optima"]:
    deletion = int(optimum["D"], 16)
    addition = int(optimum["L"], 16) | ht_ct
    report = []
    for t in sorted(events(sources["EA"]) | events(sources["MA"])):
        reference = graph_at(sources["EA"], t)
        target = (graph_at(sources["MA"], t) & ~deletion) | (addition & reference)
        if t == 1:
            assert target == int(optimum["T"], 16)
        reference_boundaries = algebra.boundaries(reference)
        target_boundaries = algebra.boundaries(target)
        pairs = [(algebra.residual(z, reference_boundaries), algebra.residual(z, target_boundaries))
                 for z in algebra.cycles(reference & target)]
        ranks = [len(algebra.basis(vectors)) for vectors in
                 [[x for x, y in pairs], [y for x, y in pairs], [x | y << 90 for x, y in pairs]]]
        ref_basis = algebra.basis(reference_boundaries.values())
        homology = []
        for z in algebra.cycles(reference):
            if algebra.residual(z, ref_basis):
                homology.append(z)
                ref_basis = algebra.basis([*ref_basis.values(), z])
        assert ranks == [len(homology)] * 3
        unions = [0]
        for source in sources["EA"].values():
            unions += [union | (source & reference) for union in unions]
        unique_unions = set(unions)
        for h in algebra.span(homology)[1:]:
            representatives = [h ^ b for b in algebra.span(reference_boundaries.values())]
            carried = [z for z in representatives if not z & ~target]
            counterpart = carried[0]
            assert algebra.truth(reference, reference, h) == algebra.truth(target, target, counterpart)
            assert all(algebra.truth(reference, union, h) == algebra.truth(target, union, counterpart)
                       for union in unique_unions)
        report.append({"t": str(t), "A": hex(reference),
                       "G": hex(graph_at(sources["MA"], t)), "T": hex(target),
                       "reference_dimension": len(homology), "map_ranks": ranks,
                       "source_union_count": len(unique_unions), "all_regional_and_joint_equal": True})
    result["optima"].append({"D": optimum["D"], "terminal_L": optimum["L"],
                              "promoted_L": hex(addition), "events": report})
result["verifier_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
result["independent_algebra_sha256"] = hashlib.sha256(Path(algebra.__file__).read_bytes()).hexdigest()
result["terminal_input_sha256"] = hashlib.sha256((HERE / "JOINT_RECOVERY_28.json").read_bytes()).hexdigest()
(HERE / "FILTRATION_PROMOTION_CHECK.json").write_text(json.dumps(result, indent=2) + "\n")
print(json.dumps({"verified_optima": len(result["optima"]), "EA_recurrence": result["EA_recurrence"],
                  "MA_recurrence": result["MA_recurrence"], "events_each": len(report)}))
