"""Calculate the S6.7 animal-level contrasts. Return the draws and all 90 tests."""
import csv
import json
from itertools import combinations
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "computational/data"
REGIONS = "CT OB HC HT BG TL MB PO MD CB".split()


def rows(name):
    with (DATA / name).open(encoding="utf-8-sig", newline="") as stream:
        yield from csv.DictReader(stream)

def matched_controls():
    """Minimum-cost distinct match on pooled median and SD of log responses."""
    selected = json.loads((ROOT / "analysis_materials/cohort_checks/OB_PO_CONTRAST.json")
                          .read_text(encoding="utf-8"))["selected_records"]
    manifest = [r for r in rows("feature_manifest.csv") if r["module"] == "C08"]
    candidates = [r["feature_id"] for r in manifest if
                  r["chemical_group"] == "glycerophospholipid" and r["assay_or_polarity"] == "CSH ESI +"]
    features = {r["feature_id"] for r in manifest}
    stats = {}
    for row in rows("processed_feature_responses.csv"):
        feature = row.pop("feature_id")
        if feature in features:
            x = np.log(np.fromiter(map(float, row.values()), dtype=float))
            stats[feature] = np.array([np.median(x), np.std(x, ddof=1)])
    scale = np.std(list(stats.values()), axis=0, ddof=1)
    best = {0: (0.0, {})}
    for candidate in candidates:
        updated = dict(best)
        for used, (cost, matching) in best.items():
            for i, feature in enumerate(selected):
                mask = used | (1 << i)
                if mask == used:
                    continue
                value = cost + np.sum(((stats[feature] - stats[candidate]) / scale) ** 2)
                if mask not in updated or value < updated[mask][0]:
                    updated[mask] = value, {**matching, feature: candidate}
        best = updated
    return best[(1 << len(selected)) - 1][1]


def contrasts():
    record = ROOT / "analysis_materials/cohort_checks/OB_PO_CONTRAST.json"
    selected = json.loads(record.read_text(encoding="utf-8"))["selected_records"]
    raw = {r["feature_id"]: r for r in rows("processed_feature_responses.csv")
           if r["feature_id"] in selected}
    samples = {(r["subject_id"], r["region"]): r["sample_id"] for r in rows("sample_metadata.csv")}
    animals = list(rows("animals.csv"))
    ages = np.array([a["age"] for a in animals])
    signals = np.array([[np.log([float(raw[f][samples[a["subject_id"], v]]) for f in selected]).mean()
                         for v in REGIONS] for a in animals])
    pairs = list(combinations(range(len(REGIONS)), 2))
    values = np.column_stack([signals[:, i] - signals[:, j] for i, j in pairs])
    rng = np.random.default_rng(2026102610)
    draws = {}
    for age in ("AD", "EA", "MA", "OA"):
        ids = np.flatnonzero(ages == age)
        draws[age] = rng.choice(ids, (4999, len(ids)), replace=True)
    rng = np.random.default_rng(2026102611)
    results, allocations = [], {}
    for age in ("EA", "MA"):
        subset = np.flatnonzero(np.isin(ages, [age, "OA"]))
        n, m = sum(ages == age), sum(ages == "OA")
        weights = np.full((19999, len(subset)), -1 / n)
        for w in weights:
            w[rng.choice(len(subset), m, replace=False)] = 1 / m
        allocations[age + "_OA"] = weights
        effect = values[ages == "OA"].mean(axis=0) - values[ages == age].mean(axis=0)
        null = weights @ values[subset]
        exceedances = (abs(null) >= abs(effect) - 1e-13).sum(axis=0)
        bootstrap = values[draws["OA"]].mean(axis=1) - values[draws[age]].mean(axis=1)
        lo, hi = np.quantile(bootstrap, [0.025, 0.975], axis=0)
        for j, (u, v) in enumerate(pairs):
            results.append(dict(contrast="OA-" + age, first_region=REGIONS[u], second_region=REGIONS[v],
                                effect_log=float(effect[j]), ratio=float(np.exp(effect[j])),
                                low_ratio=float(np.exp(lo[j])), high_ratio=float(np.exp(hi[j])),
                                exceedances=int(exceedances[j]), p=(int(exceedances[j]) + 1) / 20000))
    running = 0
    for rank, row in enumerate(sorted(results, key=lambda r: r["p"])):
        running = max(running, (len(results) - rank) * row["p"])
        row["Holm90"] = min(1, running)
    return results, draws, allocations


if __name__ == "__main__":
    import sys
    records, _, _ = contrasts()
    writer = csv.DictWriter(sys.stdout, fieldnames=list(records[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
