"""Validate the supplied measurement-to-module and source-graph inputs."""
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
import argparse
import csv
import hashlib
import json
import math


ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "computational/data"


def records(name):
    with (DATA / name).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stdout-only", action="store_true", help="Leave the saved verification report intact.")
    options = parser.parse_args()
    with (ROOT / "computational/DATA_INDEX.csv").open(encoding="utf-8-sig", newline="") as stream:
        for entry in csv.DictReader(stream):
            path = ROOT / entry["file"]
            if not path.is_file():
                raise SystemExit(f"Missing indexed input: {entry['file']}")
            if hashlib.sha256(path.read_bytes()).hexdigest() != entry["sha256"]:
                raise SystemExit(f"SHA-256 mismatch: {entry['file']}")

    metadata = records("sample_metadata.csv")
    animals = records("animals.csv")
    features = records("feature_manifest.csv")
    assert len(metadata) == 610 and len(animals) == 61 and len(features) == 1547
    assert Counter(row["age"] for row in animals) == {"AD": 16, "EA": 15, "MA": 15, "OA": 15}
    assert set(Counter(row["subject_id"] for row in metadata).values()) == {10}
    assert len({(row["subject_id"], row["region"]) for row in metadata}) == 610
    columns = {row["sample_id"]: index for index, row in enumerate(metadata)}
    coordinates = {(row["subject_id"], row["region"]): index for index, row in enumerate(metadata)}
    memberships = {row["feature_id"]: row["module"] for row in features}
    modules = sorted(set(memberships.values()))
    assert modules == [f"C{index:02}" for index in range(1, 15)]
    sums = {module: [0.0] * 610 for module in modules}
    seen = set()
    with (DATA / "processed_feature_responses.csv").open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        assert reader.fieldnames == ["feature_id", *columns]
        for row in reader:
            feature = row.pop("feature_id")
            assert feature in memberships and feature not in seen
            seen.add(feature)
            output = sums[memberships[feature]]
            for index, value in enumerate(row.values()):
                number = float(value)
                assert math.isfinite(number) and number >= 0
                output[index] += number
    assert seen == set(memberships)
    module_signals = records("module_signals.csv")
    assert len(module_signals) == 8540
    relative_errors = []
    for row in module_signals:
        expected = float(row["response"])
        actual = sums[row["module"]][coordinates[row["subject_id"], row["region"]]]
        relative_errors.append(abs(actual - expected) / (1 + abs(expected)))
    maximum_error = max(relative_errors)
    assert maximum_error < 1e-12
    fits = json.loads((ROOT / "research/source_ensemble/PANEL_FITS.json").read_text(encoding="utf-8"))
    assert len(fits) == 854
    grouped = defaultdict(list)
    for graph in fits:
        key = (graph["module"][0], graph["age"][0])
        edges = graph["edge_indices"]
        assert len(edges) == len(set(edges)) and all(isinstance(index, int) and 0 <= index < 90 for index in edges)
        grouped[key].append(graph)
    assert len(grouped) == 56
    metrics = records("module_age_metrics.csv")
    for row in metrics:
        group = grouped[row["module"], row["age"]]
        assert len(group) == (16 if row["age"] == "AD" else 15)
        assert len({graph["omitted"][0] for graph in group}) == len(group)
        mean = Fraction(sum(len(graph["edge_indices"]) for graph in group), len(group))
        assert abs(float(mean) - float(row["mean_edges"])) < 1e-12
    composition = records("module_composition.csv")
    for row in composition:
        members = [feature for feature in features if feature["module"] == row["module"]]
        assert len(members) == int(row["feature_records"])
        for group in ("glycerophospholipid", "sphingolipid", "other_lipid", "polar_or_other"):
            assert sum(feature["chemical_group"] == group for feature in members) == int(row[group])
    report = {"status": "passed", "animals": len(animals), "regional_samples": len(metadata),
              "feature_records": len(features), "modules": len(modules), "module_signals": len(module_signals),
              "source_graphs": len(fits), "module_age_conditions": len(grouped),
              "maximum_module_sum_relative_error_from_CSV": maximum_error,
              "primary_mean_edge_summaries_match": True, "module_composition_counts_match": True}
    if not options.stdout_only:
        target = ROOT / "computational/results/input_verification.json"
        target.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
