"""Independent finite-matrix and binary-cofactor check of the new restriction."""
from pathlib import Path
import sys
import json
import hashlib
from functools import reduce as fold
from operator import and_, or_

HERE = Path(__file__).resolve().parent
RELEASE = HERE.parents[1]
sys.dont_write_bytecode = True
sys.path.insert(0, str(RELEASE / 'research/regional_family_recovery'))
from independent_panel_families import EI, R, basis, reduce, cycles, boundaries, family
from verify_exact_family import independent_hitting, path_boundary


def main():
    source_path = RELEASE / 'research/regional_family_recovery/EXACT_FAMILY.json'
    source = json.loads(source_path.read_text())
    result_path = HERE / 'SEQUENTIAL_RECOVERY.json'
    result = json.loads(result_path.read_text())
    assert result['input_sha256'] == hashlib.sha256(source_path.read_bytes()).hexdigest()
    receipt = json.loads((RELEASE / 'research/regional_family_recovery/INDEPENDENT_EXACT_FAMILY.json').read_text())
    assert receipt['status'] == 'passed' and receipt['input_sha256'] == result['input_sha256']
    checked = []
    for row, original in zip(result['results'], source['results']):
        A, G, K, L, z = (int(original[k], 16) for k in ['A', 'G', 'K', 'mandatory_additions', 'reference_core_carrier'])
        fixed = int(row['fixed_class_deletions'], 16)
        assert fixed == sum(1 << EI[edge] for edge in [(5, 2), (5, 8), (5, 9)])
        reference = family(A, z)
        supports = []
        for w in row['cut_constraints']:
            T, x, S = int(w['T'], 16), int(w['regional_cycle'], 16), w['S']
            assert int(w['reference_carrier'], 16) == z
            assert not T & ~((G & ~fixed) | L) and not x & ~(T & R[S])
            assert not reference[S] and reduce(x, basis(cycles(T))) == 0
            full, legs = path_boundary(w['paths'], T)
            support = (legs | x) & K
            assert full == z ^ x and support and support == int(w['cut_support'], 16)
            assert not support & fixed
            supports.append(support)
        (minimum, choices), states = independent_hitting(supports)
        assert minimum == row['extra_deletion_lower_bound']
        assert set(choices) == {int(d, 16) for d in row['all_minimum_extra_hitting_sets']}
        assert row['constrained_family_cost'] == [fixed.bit_count() + minimum, L.bit_count()]
        successes = set()
        representatives = [int(v, 16) for v in original['all_reference_representatives']]
        tests = {int(v['extra'], 16): v for v in row['all_candidate_tests']}
        for extra in choices:
            deleted = fixed | extra
            T = (G & ~deleted) | L
            carried = [v for v in representatives if not v & ~T]
            images = {reduce(v, boundaries(T)) for v in carried}
            assert len(images) == 1 and 0 not in images
            success = family(T, z) == reference
            assert tests[extra]['success'] == success
            if success:
                successes.add(deleted)
        assert successes == {int(o['D'], 16) for o in row['all_constrained_family_optima']}
        for optimum in row['all_constrained_family_optima']:
            T = int(optimum['T'], 16)
            assert list(map(int, family(T, z))) == optimum['family']['feasibility_by_mask_0_to_1023']
            maps = optimum['all_correspondence_maps']
            assert {int(m['reference'], 16) for m in maps} == {v for v in representatives if not v & ~T}
            assert all(reduce(int(m['reference'], 16) ^ int(m['target'], 16), boundaries(T)) == 0 for m in maps)
            for w in optimum['family']['minimal_region_witnesses']:
                x = int(w['cycle'], 16)
                full, _ = path_boundary(w['equivalence_2chain'], T)
                assert not x & ~(T & R[w['region_mask']]) and full == x ^ z
        direct = [int(o['D'], 16) for o in original['all_lexicographic_optima']]
        assert fold(and_, direct) == int(row['direct_optimum_deletion_intersection'], 16)
        assert fold(or_, direct) == int(row['direct_optimum_deletion_union'], 16)
        assert sum(d & fixed == fixed for d in direct) == row['direct_optima_compatible_with_fixed_cuts']
        checked.append({'stage': row['stage'], 'cost': row['constrained_family_cost'], 'all_optima': len(successes),
                        'all_candidates': len(choices), 'cut_witnesses': len(supports), 'independent_solver_states': states})
    output = {'status': 'passed', 'method': 'Independent full forbidden-face matrices and binary cofactor hitting solver. Previous full-domain mandatory-addition proof reused with its bound receipt.',
              'results': checked, 'input_sha256': hashlib.sha256(result_path.read_bytes()).hexdigest(),
              'verifier_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    (HERE / 'INDEPENDENT_SEQUENTIAL.json').write_text(json.dumps(output, indent=2) + '\n')
    print(json.dumps(output, indent=2))


if __name__ == '__main__':
    main()
