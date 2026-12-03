"""Exact simultaneous regional recovery retaining reference-source provenance."""
from pathlib import Path
from itertools import combinations
from collections import Counter
import argparse
import hashlib
import json
import sys
import time

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
RELEASE = HERE.parents[1]
sys.path.insert(0, str(RELEASE / 'research/c08_single_target_recovery'))
import c08_exact_recovery as c
sys.path.insert(0, str(RELEASE / 'research/regional_family_recovery'))
import independent_panel_families as m


def span(vectors):
    result = [0]
    for vector in vectors:
        result += [value ^ vector for value in result]
    return result


def classify(reference, common, target, classes, candidates):
    target_boundaries = c.algebra.boundary_basis(target)
    chosen = []
    for state, possible in zip(classes, candidates, strict=True):
        cycle = next(z for z in possible if z & ~common == 0)
        chosen.append(cycle)
        bad = next((region for region in state['reference_maximal_infeasible']
                    if c.feasible(target_boundaries, cycle, region)), None)
        if bad is not None:
            return {'status': 'forbidden_region', 'row_id': state['row_id'],
                    'reference_cycle': hex(cycle), 'region': bad}
    reference_boundaries = c.algebra.boundary_basis(reference)
    pairs = [(c.algebra.reduce(z, reference_boundaries), c.algebra.reduce(z, target_boundaries))
             for z in m.cycles(common)]
    ranks = [len(c.algebra.basis(values)) for values in [
        [x for x, y in pairs], [y for x, y in pairs], [x | y << 90 for x, y in pairs]]]
    if ranks != [2, 2, 2]:
        return {'status': 'map_mismatch', 'ranks': ranks}
    return {'status': 'success', 'ranks': ranks,
            'target_dimension': len(m.cycles(target)) - len(target_boundaries),
            'carriers': [hex(z) for z in chosen]}


def solve(row_id, preflight=False):
    started = time.monotonic()
    req_path = HERE / 'SOURCE_REQUIREMENTS.json'
    requirements = json.loads(req_path.read_text())
    simultaneous_path = RELEASE / f'research/c08_simultaneous_recovery/SIMULTANEOUS_{row_id}.json'
    states = json.loads(simultaneous_path.read_text())['classes']
    a, g = (int(states[0][key], 16) for key in ['A', 'G'])
    common_base = a & g
    required = int(requirements['all_mandatory'], 16) & ~g
    missing = [1 << i for i in range(90) if a & ~g & (1 << i)]
    optional = [edge for edge in missing if not required & edge]
    editable = [1 << i for i in range(90) if g & ~a & (1 << i)]
    constraints = [[int(z, 16) for z in item['representatives']]
                   for row in requirements['requirements'] for item in row['constraints']]
    all_reps = [[int(z, 16) for z in state['all_reference_representatives']] for state in states]
    carrier_additions = []
    for optional_set in span(optional):
        addition = required | optional_set
        common = common_base | addition
        if all(any(z & ~common == 0 for z in alternatives) for alternatives in constraints):
            carrier_additions.append(addition)
    carrier_additions.sort(key=lambda value: (value.bit_count(), value))
    print(json.dumps({'row': row_id, 'required_additions': c.edge_names(required),
                      'carrier_feasible_additions': len(carrier_additions),
                      'minimum_carrier_additions': carrier_additions[0].bit_count()}), flush=True)
    best = None
    optima = []
    classifications = []
    tested = 0
    for size in range(1 if preflight else len(editable) + 1):
        for chosen in combinations(editable, size):
            deletion = sum(chosen)
            for addition in carrier_additions:
                cost = size, addition.bit_count()
                if best is not None and cost > best:
                    continue
                common = common_base | addition
                target = (g & ~deletion) | addition
                checked = classify(a, common, target, states, all_reps)
                tested += 1
                classifications.append({'D': hex(deletion), 'L': hex(addition), **checked})
                if checked['status'] == 'success':
                    if best is None or cost < best:
                        best, optima = cost, []
                    optima.append({'D': hex(deletion), 'L': hex(addition), 'T': hex(target),
                                   'deleted_edges': c.edge_names(deletion), 'added_edges': c.edge_names(addition),
                                   **checked})
        print(json.dumps({'row': row_id, 'deletion_tier': size, 'tested': tested,
                          'best': best, 'optima':len(optima)}), flush=True)
        if best is not None:
            break
    result = {'row_id': row_id, 'A': hex(a), 'G': hex(g), 'cost': best,
              'mandatory_additions': hex(required),
              'all_carrier_feasible_additions': [hex(value) for value in carrier_additions],
              'all_optima': optima, 'tested_pairs': tested,
              'classifications': classifications,
              'requirement_sha256': hashlib.sha256(req_path.read_bytes()).hexdigest(),
              'input_sha256': hashlib.sha256(simultaneous_path.read_bytes()).hexdigest(),
              'producer_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'seconds': round(time.monotonic() - started, 3)}
    name = f'JOINT_PREFLIGHT_{row_id}.json' if preflight else f'JOINT_RECOVERY_{row_id}.json'
    (HERE / name).write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({'row': row_id, 'cost': best, 'optima': len(optima),
                      'status_counts': dict(Counter(row['status'] for row in classifications)),
                      'seconds':result['seconds']}), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--row', type=int, choices=[28, 34], required=True)
    parser.add_argument('--preflight', action='store_true')
    args = parser.parse_args()
    solve(args.row, args.preflight)
