"""Frozen 61-state old-edge nonzero reconstruction census, without refitting.

Run --preflight for the first state only (no output files).
Every chronological class-state is retained; no deletion search or p values.
"""
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict, Counter
import argparse
import csv
import hashlib
import json
import sys
import time

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
RELEASE = ROOT
CORE = RELEASE / 'research/focal_topology/focus_topology/topology_core.py'
sys.path.insert(0, str(CORE.parent))
import topology_core as c


def read_json(path):
    return json.loads(path.read_text(encoding='utf-8-sig'))


def read_csv(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def scalar(x):
    return x[0] if isinstance(x, list) else x


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--preflight', action='store_true')
    args = ap.parse_args()
    start = time.perf_counter()
    schedule = read_csv(HERE / 'evidence_precheck_rows.csv')
    assert len(schedule) == 61
    fits_path = RELEASE / 'research/source_ensemble/PANEL_FITS.json'
    old_path = RELEASE / 'research/allocation_and_structure/structural/CROSS_AGE_CLASS_FATES.csv'
    fits = read_json(fits_path)
    sources = defaultdict(dict)
    for r in fits:
        assert scalar(r['treatment']) == 'original'
        key = (scalar(r['module']), scalar(r['age']))
        sources[key][scalar(r['omitted'])] = sum(1 << int(j) for j in r['edge_indices'])
    assert len(sources) == 56 and sum(map(len, sources.values())) == 854
    old = read_csv(old_path)
    graphs = {}
    rows = []
    detailed = []

    def retain_graph(g):
        key = hex(g)
        if key not in graphs:
            graphs[key] = {
                'edges': c.edge_names(g),
                'cycle_basis': [hex(z) for z in c.cycles(g)],
                'boundary_basis': [hex(z) for z in c.boundaries(g)],
                'homology_basis': [hex(z) for z in c.homology(g)],
            }
        return key

    for index, row in enumerate(schedule[:1] if args.preflight else schedule, 1):
        a, h, g = (int(row[k], 16) for k in ['A', 'h', 'G'])
        ref_sources = sources[row['module'], row['reference_age']]
        target_sources = sources[row['module'], row['target_age']]
        t = F(row['t'])
        assert c.graph(ref_sources, t) == a
        assert c.graph(target_sources, t) == g
        assert len(c.homology(a)) == int(row['reference_H1'])
        assert len(c.homology(g)) == int(row['target_H1'])
        ab = c.boundaries(a)
        assert c.contains(c.basis(c.cycles(a)), h) and not c.contains(c.basis(ab), h)
        assert len(ab) == int(row['reference_boundary_dimension'])
        span = c.basis([*ab, *(z for s in ref_sources.values() for z in c.cycles(s & a))])
        source_span_supported = c.contains(span, h)
        assert source_span_supported == (int(row['class_source_span_order']) == 1)
        individual = [sid for sid, s in ref_sources.items()
                      if c.solve([*ab, *c.cycles(s & a)], h) is not None]
        assert bool(individual) == (int(row['class_minimum_sources']) == 1)

        repair = c.repair(a, h, g)
        assert repair['representative_count'] == int(row['reference_representative_budget'])
        best = repair['rho_nonzero_only']
        minimum_rows = [r for r in repair['all_carrier_candidates'] if r['D'] in repair['minimum_additions']]
        assert all(r['feasible'] and r['cost'] == best for r in minimum_rows)
        opts = []
        for r in minimum_rows:
            target = int(r['T'], 16)
            target_b = c.basis(c.boundaries(target))
            mapping = [{'reference_representative': z,
                        'target_class_canonical': hex(c.reduce(int(z, 16), target_b))}
                       for z in r['carried_reference_representatives']]
            lifts = sorted({x['target_class_canonical'] for x in mapping}, key=lambda x: int(x, 16))
            assert '0x0' not in lifts and len(lifts) == r['fiber_classes']
            opts.append({'D': r['D'], 'T': retain_graph(target),
                         'added_edges': r['added_edges'], 'cost': r['cost'],
                         'all_legal_target_classes': lifts,
                         'all_carried_representative_maps': mapping,
                         'uniquely_nonzero': len(lifts) == 1})
        for candidate in repair['all_carrier_candidates']:
            retain_graph(int(candidate['T'], 16))

        direct_reps = [z for z in c.representatives(a, h) if not z & ~g]
        direct_images = {c.reduce(z, c.basis(c.boundaries(g))) for z in direct_reps}
        direct_state = ('no_common_carrier' if not direct_images else
                        'zero_only' if direct_images == {0} else
                        'mixed_zero_nonzero' if 0 in direct_images else 'nonzero_only')
        overlap = [i + 1 for i, old_row in enumerate(old)
                   if (old_row['module'], old_row['first_age'], old_row['last_age'], old_row['t'], old_row['stop']) ==
                   (row['module'], row['reference_age'], row['target_age'], row['t'], row['stop'])
                   and int(old_row['A'], 16) == a and int(old_row['B'], 16) == g
                   and c.contains(c.basis(ab), int(old_row['reference_cycle'], 16) ^ h)]
        for i in overlap:
            assert old[i - 1]['state'] == direct_state
        if row['reference_age'] == 'EA':
            assert len(overlap) == 1
        else:
            assert not overlap
        summary = dict(row)
        summary.update({
            'row_id': index,
            'source_span_supported': source_span_supported,
            'individual_supporter_count': len(individual),
            'individual_supporters': '|'.join(individual),
            'direct_common_carrier_state': direct_state,
            'old_addition_status': 'feasible_nonzero' if best is not None else 'blocked_all_old_additions',
            'minimum_added_edges': best,
            'number_of_tied_minimum_additions': len(opts),
            'unique_nonzero_optima': sum(r['uniquely_nonzero'] for r in opts),
            'distinct_carrier_minimal_addition_sets': repair['distinct_minimal_carrier_additions'],
            'S13_existing_row_numbers_1_based_data': '|'.join(map(str, overlap)),
        })
        rows.append(summary)
        detailed.append({
            'summary': summary, 'reference_graph': retain_graph(a), 'target_graph': retain_graph(g),
            'reference_sources_key': row['module'] + '/' + row['reference_age'],
            'target_sources_key': row['module'] + '/' + row['target_age'],
            'all_achieving_optima': opts, 'exhaustive_repair': repair,
            'direct_correspondence': {'state': direct_state,
                                      'all_reference_representatives_carried': [hex(z) for z in direct_reps],
                                      'all_target_classes': [hex(z) for z in sorted(direct_images)]},
        })
        if args.preflight:
            print(json.dumps({'preflight': 'passed', 'row': summary,
                              'elapsed_seconds': time.perf_counter() - start}, indent=2))
            return
        if index % 10 == 0:
            print(f'Completed {index}/61 frozen class-state comparisons.', flush=True)

    counts = Counter((r['reference_age'] + '>' + r['target_age'], r['old_addition_status']) for r in rows)
    areas = defaultdict(lambda: {'eligible_class_time': F(0), 'feasible_class_time': F(0), 'blocked_class_time': F(0)})
    for r in rows:
        for stratum in ['all', 'source_span' if r['source_span_supported'] else 'outside_source_span']:
            key = r['reference_age'] + '>' + r['target_age'] + '/' + stratum
            areas[key]['eligible_class_time'] += F(r['width'])
            areas[key]['feasible_class_time' if r['old_addition_status'] == 'feasible_nonzero' else 'blocked_class_time'] += F(r['width'])
    inputs = [CORE, fits_path, old_path, HERE / 'evidence_precheck_rows.csv']
    result = {
        'status': 'producer_completed_pending_independent_matrix_verification',
        'frozen_scope': 'All 14 original K14 modules, six chronological age pairs, all nonzero reference classes on every positive-width merged recurrence state. No graph refits, deletions, or significance searches.',
        'field': 'F2', 'regions': c.N,
        'input_sha256': {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs},
        'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'denominators': {'module_age_conditions': 56, 'module_forward_age_pairs': 84,
                         'class_merged_state_rows': len(rows), 'pre_existing_S13_rows': sum(bool(r['S13_existing_row_numbers_1_based_data']) for r in rows),
                         'audited_nonzero_reconstruction_rows_including_previously_known_focal_cases': len(rows),
                         'candidate_representative_budget': sum(int(r['reference_representative_budget']) for r in rows),
                         'tied_optimum_instances_counted_per_class_state': sum(len(r['all_achieving_optima']) for r in detailed)},
        'count_summary': [{'age_pair': a, 'status': s, 'count': n} for (a, s), n in sorted(counts.items())],
        'exact_class_time_summary': {k: {s: str(v) for s, v in d.items()} for k, d in sorted(areas.items())},
        'sources_by_condition': {m + '/' + a: {sid: hex(g) for sid, g in src.items()} for (m, a), src in sorted(sources.items())},
        'graph_spaces': graphs, 'results': detailed,
        'limits': ['Rows and optima are not independent biological replicates.',
                   'The old S13 direct-carrier classifications are reused and cross-checked, not claimed as new.',
                   'This producer does not compute deletion minima for newly blocked states.',
                   'No reference class is not a failed reconstruction. Zero-width terminal repetitions are excluded.',
                   'All legal target classes in each optimal correspondence are retained; full target representative families are given by each class plus the saved target boundary basis.',
                   'No claim of independent verification or population age inference is made.'],
        'elapsed_seconds': time.perf_counter() - start,
    }
    (HERE / 'evidence_panel_results.json').write_text(json.dumps(result, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    with (HERE / 'evidence_panel_results.csv').open('w', encoding='utf-8-sig', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    print(json.dumps({'status': result['status'], 'denominators': result['denominators'],
                      'counts': result['count_summary'], 'areas': result['exact_class_time_summary'],
                      'elapsed_seconds': result['elapsed_seconds']}, indent=2))


if __name__ == '__main__':
    main()
