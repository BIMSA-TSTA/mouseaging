"""Independently verify carrier domains and exact optima for joint recovery."""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import hashlib
import json
import sys
import time

sys.dont_write_bytecode = True
import independent_source_audit as algebra

HERE = Path(__file__).resolve().parent
WORK = HERE
BASE = algebra.BASE
preflight = "--preflight" in sys.argv
started = time.monotonic()
fits_path = BASE / "research/source_ensemble/PANEL_FITS.json"
fits = json.loads(fits_path.read_text(encoding="utf-8-sig"))
sources = {}
for age in ["EA", "MA", "OA"]:
    sources[age] = {row["omitted"][0]: sum(1 << index for index in row["edge_indices"])
                    for row in fits if row["module"] == ["C08"] and row["age"] == [age]}
reference = 0
for graph in sources["EA"].values():
    reference |= graph
unions = [0]
for graph in sources["EA"].values():
    unions += [union | graph for union in unions]
unions = sorted(set(unions))
assert len(unions) == 44
reference_boundaries = algebra.boundaries(reference)
reference_boundary_span = algebra.span(reference_boundaries.values())
requirements = json.loads((WORK / "SOURCE_REQUIREMENTS.json").read_text())
states = []
all_constraints = []
forced = 0
for expected in requirements["requirements"]:
    h = int(expected["h"], 16)
    representatives = [h ^ b for b in reference_boundary_span]
    constraints = set()
    joint_truth = {}
    for union in unions:
        truth = algebra.truth(reference, union, h)
        joint_truth[union] = truth
        minima = [s for s in range(1024) if truth >> s & 1 and
                  all(not truth >> (s ^ (1 << v)) & 1 for v in range(10) if s >> v & 1)]
        for region in minima:
            allowed = union & algebra.REGIONS[region]
            constraints.add(tuple(sorted(z for z in representatives if not z & ~allowed)))
    assert constraints == {tuple(sorted(int(z, 16) for z in row["representatives"]))
                           for row in expected["constraints"]}
    assert () not in constraints
    full_truth = joint_truth[reference]
    maxima = [s for s in range(1024) if not full_truth >> s & 1 and
              all(full_truth >> (s | (1 << v)) & 1 for v in range(10) if not s >> v & 1)]
    for group in constraints:
        required = reference
        for cycle in group:
            required &= cycle
        forced |= required
    all_constraints.extend(constraints)
    states.append({"h": h, "representatives": representatives, "joint_truth": joint_truth,
                   "full_truth": full_truth, "maxima": maxima, "constraints": len(constraints)})
assert forced == int(requirements["all_mandatory"], 16)
reference_dimension = len(algebra.cycles(reference)) - len(reference_boundaries)
class_residues = {algebra.residual(state["h"], reference_boundaries) for state in states}
assert reference_dimension == 2 and len(class_residues) == 3 and 0 not in class_residues
assert len(algebra.basis(class_residues)) == 2
assert len(algebra.span(algebra.basis(class_residues).values())) == len(class_residues) + 1


def map_ranks(common, target, ref=reference):
    left = algebra.boundaries(ref)
    right = algebra.boundaries(target)
    pairs = [(algebra.residual(z, left), algebra.residual(z, right)) for z in algebra.cycles(common)]
    return [len(algebra.basis(values)) for values in
            [[a for a, b in pairs], [b for a, b in pairs], [a | b << 90 for a, b in pairs]]]


def classify(common, target):
    ranks = map_ranks(common, target)
    if ranks != [2, 2, 2]:
        return False
    for state in states:
        cycle = next(z for z in state["representatives"] if not z & ~common)
        if any(algebra.feasible(target, target & algebra.REGIONS[region], cycle)
               for region in state["maxima"]):
            return False
    return True


def graph_at(source_masks, t):
    count = len(source_masks)
    return sum(1 << i for i in range(90)
               if (support := sum(mask >> i & 1 for mask in source_masks.values()))
               and 1 - Fraction(support, count) <= t)


def events(source_masks):
    count = len(source_masks)
    return {Fraction(0), Fraction(1)} | {
        1 - Fraction(support, count) for i in range(90)
        if (support := sum(mask >> i & 1 for mask in source_masks.values()))}


def filtration_check(age, deletion, addition):
    report = []
    previous = 0
    for t in sorted(events(sources["EA"]) | events(sources[age])):
        ref = graph_at(sources["EA"], t)
        background = graph_at(sources[age], t)
        target = (background & ~deletion) | (addition & ref)
        assert not previous & ~target
        previous = target
        ref_boundaries = algebra.boundaries(ref)
        basis = algebra.basis(ref_boundaries.values())
        homology = []
        for cycle in algebra.cycles(ref):
            if algebra.residual(cycle, basis):
                homology.append(cycle)
                basis = algebra.basis([*basis.values(), cycle])
        rank_result = map_ranks(ref & target, target, ref)
        snapshot = {"t": str(t), "reference_dimension": len(homology), "map_ranks": rank_result,
                    "map_success": rank_result == [len(homology)] * 3, "classes": []}
        for h in algebra.span(homology)[1:]:
            reps = [h ^ b for b in algebra.span(ref_boundaries.values())]
            carried = [z for z in reps if not z & ~target]
            if not carried:
                snapshot["classes"].append({"h": hex(h), "status": "no_carrier"})
                continue
            counterpart = carried[0]
            expected = algebra.truth(ref, ref, h)
            actual = algebra.truth(target, target, counterpart)
            class_result = {"h": hex(h), "status": "success" if expected == actual else "regional_mismatch"}
            early_unions = sorted({union & ref for union in unions})
            joint_equal = all(algebra.truth(ref, union, h) == algebra.truth(target, union, counterpart)
                              for union in early_unions)
            class_result["reference_labelled_joint_equal"] = joint_equal
            snapshot["classes"].append(class_result)
        snapshot["success"] = snapshot["map_success"] and all(c["status"] == "success" for c in snapshot["classes"])
        snapshot["joint_success"] = snapshot["success"] and all(c["reference_labelled_joint_equal"]
                                                               for c in snapshot["classes"])
        report.append(snapshot)
    return report


result = {"constraint_counts": [s["constraints"] for s in states], "forced_edges": hex(forced),
          "distinct_unions": len(unions), "comparisons": [],
          "input_sha256": hashlib.sha256(fits_path.read_bytes()).hexdigest(),
          "requirements_sha256": hashlib.sha256((WORK / "SOURCE_REQUIREMENTS.json").read_bytes()).hexdigest()}
for row_id, age in [(28, "MA"), (34, "OA")]:
    path = WORK / f"JOINT_RECOVERY_{row_id}.json"
    producer = json.loads(path.read_text())
    background = int(producer["G"], 16)
    common_base = reference & background
    required = forced & ~background
    optional = [1 << i for i in range(90) if reference >> i & 1 and
                not (background | required) >> i & 1]
    additions = []
    for extra in algebra.span(optional):
        addition = required | extra
        common = common_base | addition
        if all(any(not cycle & ~common for cycle in group) for group in all_constraints):
            additions.append(addition)
    assert set(additions) == {int(value, 16) for value in producer["all_carrier_feasible_additions"]}
    assert len(additions) == 288
    checked = {}
    for entry in producer["classifications"][:1] if preflight else producer["classifications"]:
        deletion, addition = int(entry["D"], 16), int(entry["L"], 16)
        assert not deletion & ~(background & ~reference)
        assert addition in additions
        key = deletion, addition
        assert key not in checked
        success = classify(common_base | addition, (background & ~deletion) | addition)
        assert success == (entry["status"] == "success"), (row_id, key)
        checked[key] = success
    if preflight:
        result["comparisons"].append({"row_id": row_id, "checked": len(checked), "preflight": True})
        break
    deletion_cost, addition_cost = producer["cost"]
    editable = [1 << i for i in range(90) if (background & ~reference) >> i & 1]
    domain_pairs = 0
    for size in range(deletion_cost + 1):
        for chosen in combinations(editable, size):
            deletion = sum(chosen)
            for addition in additions:
                if size == deletion_cost and addition.bit_count() > addition_cost:
                    continue
                domain_pairs += 1
                assert (deletion, addition) in checked
    successes = {key for key, ok in checked.items() if ok}
    expected_optima = {(int(o["D"], 16), int(o["L"], 16)) for o in producer["all_optima"]}
    assert successes == expected_optima
    optimum_checks = []
    for deletion, addition in sorted(successes):
        target = (background & ~deletion) | addition
        for state in states:
            cycle = next(z for z in state["representatives"] if not z & ~target)
            assert algebra.truth(target, target, cycle) == state["full_truth"]
            assert all(algebra.truth(target, union, cycle) == state["joint_truth"][union] for union in unions)
        filtration = filtration_check(age, deletion, addition)
        optimum_checks.append({"D": hex(deletion), "L": hex(addition), "T": hex(target),
                               "all_class_region_and_joint_truths_equal": True,
                               "filtration": filtration,
                               "filtration_success": all(x["success"] for x in filtration),
                               "filtration_joint_success": all(x["joint_success"] for x in filtration)})
    result["comparisons"].append({"row_id": row_id, "cost": producer["cost"],
                                  "checked_classifications": len(checked), "required_domain_pairs": domain_pairs,
                                  "complete_optimum_count": len(successes), "optima": optimum_checks,
                                  "producer_output_sha256": hashlib.sha256(path.read_bytes()).hexdigest()})
    print(json.dumps({"row_id": row_id, "cost": producer["cost"], "optima": len(successes),
                      "all_filtration_success": all(o["filtration_success"] for o in optimum_checks),
                      "all_filtration_joint_success": all(o["filtration_joint_success"] for o in optimum_checks)}), flush=True)
result["elapsed_seconds"] = round(time.monotonic() - started, 3)
result["verifier_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
result["independent_algebra_sha256"] = hashlib.sha256(Path(algebra.__file__).read_bytes()).hexdigest()
name = "JOINT_CHECK_PREFLIGHT.json" if preflight else "INDEPENDENT_JOINT_CHECK.json"
(HERE / name).write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
print(json.dumps({"status": "passed", "seconds": result["elapsed_seconds"]}))
