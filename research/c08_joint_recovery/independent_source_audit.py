"""Independent labelled-region audit using full forbidden-face elimination.

This consumer imports no manuscript topology implementation. It reconstructs
the labelled source unions directly from the frozen fit export.
"""
from collections import Counter
from functools import lru_cache
from pathlib import Path
import hashlib
import json
import sys
import time

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
EDGES = [(u, v) for u in range(10) for v in range(10) if u != v]
INDEX = {edge: i for i, edge in enumerate(EDGES)}
REGIONS = [sum(1 << i for i, (u, v) in enumerate(EDGES)
               if mask >> u & 1 and mask >> v & 1) for mask in range(1024)]


def basis(vectors):
    pivots = {}
    for vector in vectors:
        while vector:
            bit = vector.bit_length() - 1
            if bit in pivots:
                vector ^= pivots[bit]
            else:
                pivots[bit] = vector
                break
    return pivots


def residual(vector, pivots):
    for bit in sorted(pivots, reverse=True):
        if vector >> bit & 1:
            vector ^= pivots[bit]
    return vector


@lru_cache(None)
def cycles(graph):
    pivots = {}
    kernel = []
    for index, (u, v) in enumerate(EDGES):
        if not graph >> index & 1:
            continue
        incidence = (1 << u) ^ (1 << v)
        chain = 1 << index
        while incidence:
            bit = incidence.bit_length() - 1
            if bit in pivots:
                column, witness = pivots[bit]
                incidence ^= column
                chain ^= witness
            else:
                pivots[bit] = incidence, chain
                break
        if incidence == 0:
            kernel.append(chain)
    return tuple(kernel)


@lru_cache(None)
def boundaries(graph):
    forbidden_pivots = {}
    image = []
    for u, v in EDGES:
        if not graph >> INDEX[u, v] & 1:
            continue
        for w in range(10):
            if w == v or not graph >> INDEX[v, w] & 1:
                continue
            boundary = (1 << INDEX[u, v]) ^ (1 << INDEX[v, w])
            if u != w:
                boundary ^= 1 << INDEX[u, w]
            forbidden = boundary & ~graph
            allowed = boundary & graph
            while forbidden:
                bit = forbidden.bit_length() - 1
                if bit in forbidden_pivots:
                    bad, good = forbidden_pivots[bit]
                    forbidden ^= bad
                    allowed ^= good
                else:
                    forbidden_pivots[bit] = forbidden, allowed
                    break
            if forbidden == 0:
                image.append(allowed)
    return basis(image)


@lru_cache(None)
def feasible(ambient, restricted, representative):
    return residual(representative, basis([*boundaries(ambient).values(), *cycles(restricted)])) == 0


def truth(ambient, union, representative):
    return sum(1 << region for region in range(1024)
               if feasible(ambient, ambient & union & REGIONS[region], representative))


def span(columns):
    vectors = [0]
    for column in columns:
        vectors += [value ^ column for value in vectors]
    return vectors


def main():
    started = time.monotonic()
    fits_file = BASE / "research/source_ensemble/PANEL_FITS.json"
    fits = json.loads(fits_file.read_text(encoding="utf-8-sig"))
    sources = {row["omitted"][0]: sum(1 << index for index in row["edge_indices"])
               for row in fits if row["module"] == ["C08"] and row["age"] == ["EA"]}
    assert len(sources) == 15
    reference = 0
    for graph in sources.values():
        reference |= graph
    assert reference == int("1480442101000e880d0406", 16)
    h = int("400010406", 16)
    source_unions = [0]
    for graph in sources.values():
        source_unions += [union | graph for union in source_unions]
    multiplicity = Counter(source_unions)
    assert len(source_unions) == 32768 and len(multiplicity) == 44
    reference_reps = [h ^ b for b in span(boundaries(reference).values())]
    assert len(reference_reps) == 512
    expected = {union: truth(reference, union, h) for union in multiplicity}
    result = {"unique_source_unions": len(multiplicity), "labelled_coalitions": len(source_unions),
              "source_names": list(sources),
              "reference_true_pairs": sum(expected[u].bit_count() * n for u, n in multiplicity.items()),
              "reference_individual_supporters": [name for name, graph in sources.items()
                                                  if expected[graph]],
              "input_sha256": hashlib.sha256(fits_file.read_bytes()).hexdigest(),
              "results": []}
    for row_id in [28, 34]:
        for mode, filename in [("single", f"research/c08_single_target_recovery/C08_RECOVERY_ROW_{row_id}.json"),
                               ("simultaneous", f"research/c08_simultaneous_recovery/SIMULTANEOUS_{row_id}.json")]:
            document = json.loads((BASE / filename).read_text())
            optima = document["result"]["all_optima"]["family"] if mode == "single" else document["all_optima"]
            for index, optimum in enumerate(optima):
                target = int(optimum["T"], 16)
                carried = [z for z in reference_reps if not z & ~target]
                images = {residual(z, boundaries(target)) for z in carried}
                assert len(images) == 1 and 0 not in images
                counterpart = carried[0]
                observed = {union: truth(target, union, counterpart) for union in multiplicity}
                lost = sum((expected[u] & ~observed[u]).bit_count() * n for u, n in multiplicity.items())
                gained = sum((observed[u] & ~expected[u]).bit_count() * n for u, n in multiplicity.items())
                retained = [name for name, graph in sources.items() if observed[graph]]
                assert lost == 197952 and gained == 0 and retained == ["EA_F8"]
                result["results"].append({"row_id": row_id, "mode": mode, "index": index + 1,
                                          "lost_joint_pairs": lost, "gained_joint_pairs": gained,
                                          "individual_source_carriers": retained})
                if "--preflight" in sys.argv:
                    break
            if "--preflight" in sys.argv:
                break
        if "--preflight" in sys.argv:
            break
    result["elapsed_seconds"] = round(time.monotonic() - started, 3)
    result["verifier_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    name = "SOURCE_CHECK_PREFLIGHT.json" if "--preflight" in sys.argv else "INDEPENDENT_SOURCE_CHECK.json"
    (HERE / name).write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"verified_targets": len(result["results"]),
                      "reference_true_pairs": result["reference_true_pairs"],
                      "unique_unions": len(multiplicity), "elapsed_seconds": result["elapsed_seconds"]}))


if __name__ == "__main__":
    main()
