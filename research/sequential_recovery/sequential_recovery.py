"""Certify family recovery with the class-minimum deletions retained."""
from pathlib import Path
from functools import reduce
from operator import and_, or_
import hashlib
import json
import sys

HERE = Path(__file__).resolve().parent
RELEASE = HERE.parents[1]
sys.dont_write_bytecode = True
sys.path.insert(0, str(RELEASE / 'research/regional_family_recovery'))
from exact_family import cuts
from regional_cut_core import c, hitting


def main():
    input_path = RELEASE / 'research/regional_family_recovery/EXACT_FAMILY.json'
    source = json.loads(input_path.read_text())
    fixed = sum(1 << c.EI[edge] for edge in [(5, 2), (5, 8), (5, 9)])
    reports = []
    for row in source['results']:
        graph, allowed, additions, carrier = (
            int(row[key], 16)
            for key in ['G', 'K', 'mandatory_additions', 'reference_core_carrier']
        )
        assert fixed & allowed == fixed
        core = row['reference_family']['minimal_region_masks'][0]
        _, witnesses, history = cuts(graph & ~fixed, allowed & ~fixed, additions, carrier, core)
        (extra_cost, candidates), _ = hitting([int(w['cut_support'], 16) for w in witnesses], True)
        optima = []
        checks = []
        representatives = [int(z, 16) for z in row['all_reference_representatives']]
        for extra in candidates:
            deleted = fixed | extra
            target = (graph & ~deleted) | additions
            boundary_basis = c.basis(c.boundaries(target))
            carried = [z for z in representatives if not z & ~target]
            maps = [{'reference': hex(z), 'target': hex(c.reduce(z, boundary_basis))} for z in carried]
            images = {item['target'] for item in maps}
            assert len(images) == 1 and '0x0' not in images
            family = c.regions(target, carrier)
            success = family['feasibility_by_mask_0_to_1023'] == row['reference_family']['feasibility_by_mask_0_to_1023']
            checks.append({'extra': hex(extra), 'D': hex(deleted), 'T': hex(target), 'success': success})
            if success:
                optima.append({'D': hex(deleted), 'L': hex(additions), 'T': hex(target),
                               'deleted_edges': c.edge_names(deleted), 'added_edges': c.edge_names(additions),
                               'all_correspondence_maps': maps, 'family': family})
        assert optima, 'The cut lower bound must be attained before reporting an exact cost.'
        direct_deletions = [int(o['D'], 16) for o in row['all_lexicographic_optima']]
        common_deletions = reduce(and_, direct_deletions)
        possible_deletions = reduce(or_, direct_deletions)
        retained_class_cuts = fixed & ~possible_deletions
        reports.append({'stage': row['stage'], 't': row['t'], 'fixed_class_deletions': hex(fixed),
                        'direct_family_cost': row['minimum_family_cost'],
                        'constrained_family_cost': [fixed.bit_count() + extra_cost, additions.bit_count()],
                        'extra_deletion_lower_bound': extra_cost,
                        'direct_optima_compatible_with_fixed_cuts': sum(d & fixed == fixed for d in direct_deletions),
                        'direct_optimum_deletion_intersection': hex(common_deletions),
                        'direct_optimum_deletion_union': hex(possible_deletions),
                        'class_cuts_retained_in_every_direct_optimum': c.edge_names(retained_class_cuts),
                        'cut_constraints': witnesses, 'history': history,
                        'all_minimum_extra_hitting_sets': [hex(d) for d in candidates],
                        'all_candidate_tests': checks, 'all_constrained_family_optima': optima})
    output = {'scope': 'All permitted edits with D containing the unique class-minimum deletion set. The full mandatory-addition reduction is inherited from S50.',
              'input_sha256': hashlib.sha256(input_path.read_bytes()).hexdigest(), 'results': reports}
    (HERE / 'SEQUENTIAL_RECOVERY.json').write_text(json.dumps(output, indent=2) + '\n')
    print(json.dumps([{'stage': row['stage'], 'cost': row['constrained_family_cost'],
                       'optima': len(row['all_constrained_family_optima']),
                       'direct_optima_compatible': row['direct_optima_compatible_with_fixed_cuts'],
                       'must_retain': row['class_cuts_retained_in_every_direct_optimum']} for row in reports], indent=2))


if __name__ == '__main__':
    main()
