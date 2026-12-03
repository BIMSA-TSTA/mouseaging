# Source-region toolkit: labelled directed graph input

This Python standard-library tool computes regular GLMY first homology over F2 for new small directed graphs. It accepts vertex names, graph edges, reference classes and labelled reference subgraphs. It does not fit measurement data. Reference-source preservation means preservation of the joint realizations of the supplied reference fits; it does not create statistical evidence in another cohort.

From the extracted software directory:

```text
python -I -S -B analysis_materials/source_region_toolkit/source_regions.py analysis_materials/source_region_toolkit/examples/branches_interpret.json
python -I -S -B analysis_materials/source_region_toolkit/source_regions.py analysis_materials/source_region_toolkit/examples/c08_joint_refinement.json --output new_recovery.json
```

Existing output files are refused. Omit `--output` to print JSON. Python 3.10 or later is required. Input and delivered example outputs are paired by filename under `examples/` and `example_outputs/`.

## Minimal input

```json
{
  "operation": "interpret",
  "vertices": ["a", "b", "c"],
  "reference": {
    "edges": [["a", "b"], ["b", "c"], ["c", "a"]],
    "classes": [{"cycle": [["a", "b"], ["b", "c"], ["c", "a"]]}],
    "sources": {"fit_one": [["a", "b"], ["b", "c"], ["c", "a"]]}
  }
}
```

Edges are ordered pairs of distinct declared vertices. No parallel edges or self-loops are accepted. A `cycle` is the F2 sum of its edges; it must be closed, lie in the reference graph and represent a nonzero class. Closed chains need not be consistently oriented directed circuits. All representatives are retained as an affine base plus a complete boundary basis. Classes are returned in input order. If `classes` is omitted, all nonzero reference classes are enumerated for reference H1 dimension at most six. All source graphs must be subgraphs of the reference. Their arbitrary labels are preserved even when several coalitions have the same edge union.

## Operations and exact meanings

| Operation | Additional input | Output |
|---|---|---|
| `interpret` | None | Boundary rank, all representatives in affine form, full regional truth table, inclusion-minimal sets, necessary regions, all labelled source coalitions grouped by their equal unions |
| `register` | `target.edges` | Survival under the union comparison, every legal target lift and each lift's full representative and regional family |
| `recover` | `target.edges`; optional edit domain and objectives | Complete candidate count, successful counts, every deletion-first optimum, full cost histogram, Pareto cost frontier and minimum total edit count |

For recovery, default deletions are all target-only edges and default additions are all missing reference edges. `allowed_deletions` and `allowed_additions` can restrict these sets. The search examines every subset pair in the declared domain; a restricted-domain optimum is not a global optimum outside that domain.

The objectives are `class`, `core`, `regional` and `joint`. Each requires a unique nonzero common-carrier counterpart for every supplied reference class. `core` additionally preserves the intersection of all feasible region sets; `regional` preserves the complete region family; `joint` preserves the complete reference-source/region truth table. This CLI's `class` criterion is stricter than the manuscript's nonzero-only objective, which can admit multiple counterparts. The CLI does not discard additional common-carrier counterparts to force uniqueness. `register` always returns all legal union-registration lifts. These are different comparison maps.

For a repaired graph T, source i is the reference source intersected with T. An added edge is available under a label only if that reference source originally contained it. All coalition labels remain distinct in the output. `joint` requires nonempty source input. It is intended to preserve reference realizations, not to infer new source graphs.

## Known-answer examples

`branches_interpret.json` has three homologous four-edge cycles with three alternative branch vertices. The common necessary vertices are v0, v2 and v3.

`c08_joint_refinement.json` starts at a saved C08 regional optimum. It supplies one specified class and a restricted 128-candidate refinement domain. Class/core/regional objectives need no edit; preserving that class's full reference-source/region family needs three additions. This is not the manuscript's entire-space or whole-filtration optimization, which protects additional classes and event maps.

The benchmark script generates `invalid_domain.json`, which demonstrates a declared domain above its candidate cap. It returns `status: invalid_or_out_of_scope` and exit code 2 rather than a partial optimum. A valid input with no feasible repair returns zero successful candidates and null costs. Registration failures return `reference_filled` or `no_lift` with zero legal lifts.

## Cost and measured scope

The objective minimizes target-only deletions first, retaining as much background as possible, then missing reference additions. The returned Pareto frontier lets users assess other positive costs; minimizing total edits is also reported. This is an explanatory graph-edit cost, not a physiological intervention dose.

The exact implementation supports 2–12 vertices, at most 16 labelled sources, at most 262,144 edit candidates by default, and at most 2,000,000 distinct source-union/region tests for joint comparisons. Automatic reference-class enumeration is capped at dimension six and explicit target-lift output at dimension sixteen. All representative families use affine form rather than listing every cycle. Enumeration can still be expensive within these limits. The tool does not implement persistence matching or whole-filtration edit optimization.

Complete controlled perturbations cover 64 branch-loss targets (729 repair candidates in total) and 24 receiver targets. Independent validation covers all 4,160 directed graphs on three or four vertices and 24,704 common-carrier comparisons. Saved C08 checks cover all 32,768 labelled coalitions, compressed into 44 edge unions without losing identities.

On the recorded local Windows run, interpretation of branch graphs with 4/6/8/10/12 vertices took approximately 0.001/0.003/0.045/0.919/5.457 seconds. At 12 vertices, seven source labels generated 128 coalitions, the boundary rank was eight and 256 representatives were retained in affine form. Peak traced Python allocations were 0.735 MB. The C08 restricted repair took 26.08 seconds and 3.42 MB. These are one-run local measurements with allocation tracing, not total process memory, worst-case bounds or cross-platform acceptance. Machine-readable details are in `research/perturbations_and_benchmarks/TOOLKIT_BENCHMARK.json`.

Scientific validation: `research/perturbations_and_benchmarks/TOOLKIT_VERIFICATION.json`. Complete perturbation answers: `BRANCH_PERTURBATIONS.json` and `RECEIVER_PERTURBATIONS.json` in that directory. Recreate them with `python -B research/perturbations_and_benchmarks/benchmark_toolkit.py`; this recomputes the benchmark but does not fit animals.
