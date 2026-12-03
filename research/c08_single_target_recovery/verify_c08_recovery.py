"""Verify exact costs from independent GLMY matrices and complete domain coverage.

This consumer imports no producer code. Boolean subset transforms establish
coverage of carrier existence and certified upward exclusions independently
of the producer's carrier bitsets and depth-first exclusion traversal.
"""
from pathlib import Path
from itertools import combinations
from functools import reduce
from operator import and_
import hashlib
import json
import sys
import time

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
RELEASE = HERE.parents[1]
sys.path.insert(0, str(RELEASE / 'research/regional_family_recovery'))
import independent_panel_families as matrix

boundary_space = matrix.boundaries.__wrapped__


def feasible(boundaries, cycle, region):
    outside = ~matrix.R[region]
    return matrix.reduce(cycle & outside,
                         matrix.basis(value & outside for value in boundaries.values())) == 0


def upward_closure(seeds, dimension):
    reachable = bytearray(1 << dimension)
    for seed in seeds:
        reachable[seed] = 1
    for position in range(dimension):
        step = 1 << position
        for block in range(0, len(reachable), step * 2):
            for offset in range(step):
                if reachable[block + offset]:
                    reachable[block + step + offset] = 1
    return reachable


def verify(row_id):
    started = time.monotonic()
    path = HERE / f'C08_RECOVERY_ROW_{row_id}.json'
    document = json.loads(path.read_text())
    result = document['result']
    source_path = RELEASE / 'research/sequential_recovery/C08_FAMILY_DOMAIN.json'
    assert document['input_sha256'] == hashlib.sha256(source_path.read_bytes()).hexdigest()
    assert document['producer_sha256'] == hashlib.sha256((HERE / 'c08_exact_recovery.py').read_bytes()).hexdigest()
    source = next(row for row in json.loads(source_path.read_text())['results'] if row['row_id'] == row_id)
    reference, background, original = [int(source[name], 16) for name in ['A', 'G', 'h']]
    assert all(result[name] == source[name] for name in ['A', 'G', 'h', 'missing_edges'])
    representatives = [original]
    reference_boundaries = boundary_space(reference)
    for boundary in reference_boundaries.values():
        representatives += [cycle ^ boundary for cycle in representatives]
    assert len(representatives) == len(set(representatives)) == 512
    assert set(representatives) == {int(value, 16) for value in source['all_reference_representatives']}
    reference_truth = [feasible(reference_boundaries, original, region) for region in range(1024)]
    minima = [region for region in range(1024) if reference_truth[region] and
              all(not reference_truth[region ^ (1 << v)] for v in range(10) if region >> v & 1)]
    maxima = [region for region in range(1024) if not reference_truth[region] and
              all(reference_truth[region | (1 << v)] for v in range(10) if not region >> v & 1)]
    core = reduce(and_, minima)
    assert minima == result['reference_minima'] and maxima == result['reference_maximal_infeasible']
    assert core == result['reference_core']
    missing = [int(value, 16) for value in source['missing_edges']]
    assert sum(missing) == reference & ~background
    additions = [0] * (1 << len(missing))
    for position, edge in enumerate(missing):
        step = 1 << position
        for index in range(step):
            additions[step + index] = additions[index] | edge
    required_masks = set()
    for cycle in representatives:
        required_masks.add(sum(1 << index for index, edge in enumerate(missing) if cycle & edge))
    has_carrier = upward_closure(required_masks, len(missing))
    editable = [1 << index for index in range(90) if background & ~reference & (1 << index)]
    best_family = result['minimum_costs']['family']
    expected_deletions = {sum(parts) for size in range(best_family[0] + 1)
                          for parts in combinations(editable, size)}
    observed_deletions = [int(search['D'], 16) for search in result['searches']]
    assert len(observed_deletions) == len(set(observed_deletions))
    assert set(observed_deletions) == expected_deletions
    successes = {'core': {}, 'family': {}}
    total_covered = total_roots = total_exact = 0
    for search in result['searches']:
        deletion = int(search['D'], 16)
        cap = search['searched_through_additions']
        assert deletion.bit_count() == search['deletion_size']
        for goal, cost in result['minimum_costs'].items():
            if deletion.bit_count() < cost[0]:
                assert cap == len(missing)
            elif deletion.bit_count() == cost[0]:
                assert cap >= cost[1]
        roots = search['monotone_exclusion_certificates']
        root_indices = [entry['addition_index'] for entry in roots]
        assert len(root_indices) == len(set(root_indices))
        for entry in roots:
            index = entry['addition_index']
            cycle = int(entry['reference_cycle'], 16)
            region = entry['forbidden_region']
            target = (background & ~deletion) | additions[index]
            assert cycle in representatives and not cycle & ~target
            assert index.bit_count() <= cap
            assert region in [1023 ^ (1 << v) for v in range(10) if core >> v & 1]
            assert not reference_truth[region]
            assert feasible(boundary_space(target), cycle, region)
        total_roots += len(roots)
        excluded = upward_closure(root_indices, len(missing))
        saved_examined = dict(search['all_remaining_examined_graphs'])
        assert len(saved_examined) == len(search['all_remaining_examined_graphs'])
        actual_examined = set()
        counts = {'absent': 0, 'excluded': 0, 'tested': 0}
        for index, addition in enumerate(additions):
            if index.bit_count() > cap:
                continue
            total_covered += 1
            if not has_carrier[index]:
                counts['absent'] += 1
                continue
            if excluded[index]:
                counts['excluded'] += 1
                continue
            actual_examined.add(index)
            counts['tested'] += 1
            target = (background & ~deletion) | addition
            carried = [cycle for cycle in representatives if not cycle & ~target]
            assert carried
            boundaries = boundary_space(target)
            images = {matrix.reduce(cycle, boundaries) for cycle in carried}
            category = 'multiple'
            if len(images) == 1 and 0 not in images:
                target_core = sum(1 << v for v in range(10)
                                  if not feasible(boundaries, carried[0], 1023 ^ (1 << v)))
                core_equal = target_core == core
                family_equal = (
                    all(feasible(boundaries, carried[0], region) for region in minima) and
                    not any(feasible(boundaries, carried[0], region) for region in maxima)
                )
                category = 'family' if family_equal else ('core' if core_equal else 'different_core')
                for goal, achieved in [('core', core_equal), ('family', family_equal)]:
                    if achieved:
                        successes[goal][(deletion, addition)] = [deletion.bit_count(), index.bit_count()]
            assert category == saved_examined[index], (row_id, deletion, index, category)
        assert actual_examined == set(saved_examined)
        assert counts == search['counts']
        total_exact += counts['tested']
    optimum_counts = {}
    for goal, candidates in successes.items():
        optimum_cost = min(candidates.values())
        assert optimum_cost == result['minimum_costs'][goal]
        exact_pairs = {pair for pair, cost in candidates.items() if cost == optimum_cost}
        saved_pairs = {(int(optimum['D'], 16), int(optimum['L'], 16))
                       for optimum in result['all_optima'][goal]}
        assert exact_pairs == saved_pairs and len(saved_pairs) == len(result['all_optima'][goal])
        optimum_counts[goal] = len(saved_pairs)
        for optimum in result['all_optima'][goal]:
            deletion, addition, target = [int(optimum[name], 16) for name in ['D', 'L', 'T']]
            assert target == (background & ~deletion) | addition
            assert not deletion & ~(background & ~reference)
            assert not addition & ~(reference & ~background)
            carried = {cycle for cycle in representatives if not cycle & ~target}
            assert carried == {int(value, 16) for value in optimum['carried_reference_representatives']}
            boundaries = boundary_space(target)
            saved_boundaries = [int(value, 16) for value in optimum['target_boundary_basis']]
            assert len(boundaries) == len(saved_boundaries)
            assert all(matrix.reduce(value, boundaries) == 0 for value in saved_boundaries)
            images = {matrix.reduce(cycle, boundaries) for cycle in carried}
            assert len(images) == 1 and 0 not in images
            truth = [feasible(boundaries, next(iter(carried)), region) for region in range(1024)]
            assert ''.join('1' if value else '0' for value in truth) == optimum['target_region_truth']
            if goal == 'family':
                assert truth == reference_truth
    return {'row_id': row_id, 'minimum_costs': result['minimum_costs'],
            'all_optima': optimum_counts, 'deletion_sets': len(observed_deletions),
            'covered_addition_deletion_pairs': total_covered, 'monotone_certificates_verified': total_roots,
            'remaining_graphs_checked_with_full_matrices': total_exact,
            'seconds': round(time.monotonic() - started, 3),
            'input_sha256': hashlib.sha256(path.read_bytes()).hexdigest()}


if __name__ == '__main__':
    results = []
    for row_id in [28, 34]:
        result = verify(row_id)
        results.append(result)
        print(json.dumps(result), flush=True)
    receipt = {'status': 'passed', 'method': 'Independent full forbidden-face matrices, affine reference generation, Boolean subset coverage, exact candidate classification and every optimum truth table.',
               'results': results, 'verifier_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    (HERE / 'INDEPENDENT_C08_RECOVERY.json').write_text(json.dumps(receipt, indent=2) + '\n')
