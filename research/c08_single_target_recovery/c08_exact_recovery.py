"""Exact C08 core and full-family recovery over the permitted edit domain.

For a fixed deletion set, a carried reference representative realizable in a
reference-forbidden region rules out every larger addition set. The saved
certificate records that monotone exclusion and every remaining graph tested.
"""
from pathlib import Path
from itertools import combinations
import argparse
import hashlib
import json
import sys
import time

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
RELEASE = HERE.parents[1]
sys.path.insert(0, str(RELEASE / 'research/structural_controls'))
import fast_endpoint as algebra

REGIONS = [sum(1 << index for index, (u, v) in enumerate(algebra.E)
               if mask >> u & 1 and mask >> v & 1) for mask in range(1024)]
NAMES = ['CT', 'OB', 'HC', 'HT', 'BG', 'TL', 'MB', 'PO', 'MD', 'CB']


def feasible(boundaries, cycle, region):
    outside = ~REGIONS[region]
    projected = algebra.basis(boundary & outside for boundary in boundaries.values())
    return algebra.contains(projected, cycle & outside)


def edge_names(mask):
    return [NAMES[u] + '->' + NAMES[v] for index, (u, v) in enumerate(algebra.E)
            if mask >> index & 1]


def precompute(row):
    reference = int(row['A'], 16)
    background = int(row['G'], 16)
    representatives = [int(value, 16) for value in row['all_reference_representatives']]
    missing = [int(value, 16) for value in row['missing_edges']]
    total = 1 << len(missing)
    additions = [0] * total
    for mask in range(1, total):
        bit = mask & -mask
        additions[mask] = additions[mask ^ bit] | missing[bit.bit_length() - 1]
    without_edge = [sum(1 << index for index, cycle in enumerate(representatives)
                        if not cycle & edge) for edge in missing]
    carrier_sets = [0] * total
    carrier_sets[-1] = (1 << len(representatives)) - 1
    for absent in range(1, total):
        bit = absent & -absent
        carrier_sets[(total - 1) ^ absent] = (
            carrier_sets[(total - 1) ^ (absent ^ bit)] & without_edge[bit.bit_length() - 1]
        )
    by_size = [[] for _ in range(len(missing) + 1)]
    for index in range(total):
        by_size[index.bit_count()].append(index)
    core = 1023
    for region in row['reference_minima']:
        core &= region
    return reference, background, representatives, missing, additions, carrier_sets, by_size, core


def exclude_supersets(blocked, root, full_mask):
    stack = [root]
    while stack:
        index = stack.pop()
        if blocked[index]:
            continue
        blocked[index] = 1
        absent = full_mask ^ index
        while absent:
            bit = absent & -absent
            absent ^= bit
            stack.append(index | bit)


def optimum_record(target, deletion, addition, representatives, carried, boundaries, core):
    selected = []
    while carried:
        bit = carried & -carried
        carried ^= bit
        selected.append(representatives[bit.bit_length() - 1])
    truth = [feasible(boundaries, selected[0], mask) for mask in range(1024)]
    minima = [mask for mask in range(1024) if truth[mask] and
              all(not truth[mask ^ (1 << v)] for v in range(10) if mask >> v & 1)]
    return {
        'D': hex(deletion), 'L': hex(addition), 'T': hex(target),
        'deleted_edges': edge_names(deletion), 'added_edges': edge_names(addition),
        'carried_reference_representatives': [hex(cycle) for cycle in selected],
        'target_boundary_basis': [hex(value) for value in boundaries.values()],
        'target_region_truth': ''.join('1' if value else '0' for value in truth),
        'target_minima': minima, 'target_necessary_regions': core,
    }


def solve(row, preflight=False):
    start = time.monotonic()
    reference, background, representatives, missing, additions, carriers, by_size, core = precompute(row)
    editable = [1 << index for index in range(90) if background & ~reference & (1 << index)]
    required = [v for v in range(10) if core >> v & 1]
    optional = [v for v in range(10) if not core >> v & 1]
    best = {'core': None, 'family': None}
    optima = {'core': [], 'family': []}
    searches = []
    full_mask = len(additions) - 1
    deletion_limit = 0 if preflight else len(editable)
    for deletion_size in range(deletion_limit + 1):
        for chosen in combinations(editable, deletion_size):
            deletion = sum(chosen)
            blocked = bytearray(len(additions))
            certificates = []
            examined = []
            counts = {'absent': 0, 'excluded': 0, 'tested': 0}
            completed_addition_size = -1
            for addition_size, indices in enumerate(by_size):
                if preflight and addition_size > 4:
                    break
                # A proven earlier deletion tier removes that goal from the
                # current tier. Every tied optimum at a current best is retained.
                limits = [cost[1] if cost is not None and cost[0] == deletion_size
                          else (-1 if cost is not None and cost[0] < deletion_size else len(missing))
                          for cost in best.values()]
                if addition_size > max(limits):
                    break
                for index in indices:
                    carried = carriers[index]
                    if not carried:
                        counts['absent'] += 1
                        continue
                    if blocked[index]:
                        counts['excluded'] += 1
                        continue
                    target = (background & ~deletion) | additions[index]
                    boundaries = algebra.boundary_basis(target)
                    cycle = representatives[(carried & -carried).bit_length() - 1]
                    bad_region = next((1023 ^ (1 << v) for v in required
                                       if feasible(boundaries, cycle, 1023 ^ (1 << v))), None)
                    if bad_region is not None:
                        certificates.append({'addition_index': index, 'reference_cycle': hex(cycle),
                                             'forbidden_region': bad_region})
                        exclude_supersets(blocked, index, full_mask)
                        counts['excluded'] += 1
                        continue
                    images = set()
                    remaining = carried
                    while remaining:
                        bit = remaining & -remaining
                        remaining ^= bit
                        images.add(algebra.reduce(representatives[bit.bit_length() - 1], boundaries))
                    assert 0 not in images or len(images) > 1
                    counts['tested'] += 1
                    if len(images) != 1 or 0 in images:
                        examined.append([index, 'multiple'])
                        continue
                    core_equal = all(feasible(boundaries, cycle, 1023 ^ (1 << v)) for v in optional)
                    family_equal = (
                        core_equal and
                        all(feasible(boundaries, cycle, region) for region in row['reference_minima']) and
                        not any(feasible(boundaries, cycle, region) for region in row['reference_maximal_infeasible'])
                    )
                    category = 'family' if family_equal else ('core' if core_equal else 'different_core')
                    examined.append([index, category])
                    for goal, achieved in [('core', core_equal), ('family', family_equal)]:
                        cost = [deletion_size, addition_size]
                        if not achieved or (best[goal] is not None and cost > best[goal]):
                            continue
                        if best[goal] != cost:
                            best[goal] = cost
                            optima[goal] = []
                        optima[goal].append(optimum_record(target, deletion, additions[index],
                                                          representatives, carried, boundaries, core))
                completed_addition_size = addition_size
            searches.append({'D': hex(deletion), 'deletion_size': deletion_size,
                             'searched_through_additions': completed_addition_size,
                             'counts': counts, 'monotone_exclusion_certificates': certificates,
                             'all_remaining_examined_graphs': examined})
            print(json.dumps({'row': row['row_id'], 'D': edge_names(deletion),
                              'through_additions': completed_addition_size,
                              'certificates': len(certificates), **counts, 'best': best,
                              'seconds': round(time.monotonic() - start, 3)}), flush=True)
        if best['family'] is not None and best['core'] is not None:
            break
    return {'row_id': row['row_id'], 'A': row['A'], 'G': row['G'], 'h': row['h'],
            'missing_edges': row['missing_edges'], 'target_only_edges': [hex(bit) for bit in editable],
            'reference_minima': row['reference_minima'], 'reference_core': core,
            'reference_maximal_infeasible': row['reference_maximal_infeasible'],
            'minimum_costs': best, 'all_optima': optima, 'searches': searches,
            'scope': 'preflight through four additions at zero deletions' if preflight else 'complete lexicographic permitted-edit optimization'}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--preflight', action='store_true')
    parser.add_argument('--row', type=int, choices=[28, 34])
    args = parser.parse_args()
    source_path = RELEASE / 'research/sequential_recovery/C08_FAMILY_DOMAIN.json'
    source = json.loads(source_path.read_text())
    results = []
    for row in source['results']:
        if args.row is not None and row['row_id'] != args.row:
            continue
        result = solve(row, args.preflight)
        results.append(result)
        name = f'C08_RECOVERY_ROW_{row["row_id"]}' + ('_PREFLIGHT' if args.preflight else '') + '.json'
        document = {'input_sha256': hashlib.sha256(source_path.read_bytes()).hexdigest(),
                    'producer_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                    'result': result}
        (HERE / name).write_text(json.dumps(document, indent=2) + '\n')
    print(json.dumps([{'row': row['row_id'], 'costs': row['minimum_costs'],
                       'all_optima': {goal: len(items) for goal, items in row['all_optima'].items()}}
                      for row in results]), flush=True)


if __name__ == '__main__':
    main()
