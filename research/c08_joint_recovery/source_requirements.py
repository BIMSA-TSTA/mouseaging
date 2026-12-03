"""Exact source-region carrier requirements on the finite reference graph."""
from pathlib import Path
import json
import hashlib
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
sys.path.insert(0, str(BASE / 'research/regional_family_recovery'))
import independent_panel_families as m


def span(vectors):
    result = [0]
    for vector in vectors:
        result += [value ^ vector for value in result]
    return result


def minimal(values):
    result = []
    for value in sorted(set(values), key=lambda x: (x.bit_count(), x)):
        if not any(old & value == old for old in result):
            result.append(value)
    return result


def edges(mask):
    return [m.N[u] + '->' + m.N[v] for i, (u, v) in enumerate(m.E) if mask >> i & 1]


data = json.loads((BASE / 'research/comparison_panel/evidence_panel_results.json').read_text())
states = data['results'][27:30]
a = int(states[0]['reference_graph'], 16)
sources = data['sources_by_condition'][states[0]['reference_sources_key']]
unions = [0]
for source in sources.values():
    unions += [value | (int(source, 16) & a) for value in unions]
first_coalition = {}
for coalition, union in enumerate(unions):
    first_coalition.setdefault(union, coalition)
bb = span(m.boundaries(a).values())
requirements = []
all_mandatory = 0
for state in states:
    h = int(state['summary']['h'], 16)
    reps = [h ^ b for b in bb]
    constraints = {}
    for union, coalition in first_coalition.items():
        allowed = [z for z in reps if z & ~union == 0]
        region_masks = minimal(sum(1 << v for v in range(10)
                                   if any(z >> i & 1 and v in edge for i, edge in enumerate(m.E)))
                               for z in allowed)
        for region in region_masks:
            candidates = tuple(sorted(z for z in allowed if z & ~m.R[region] == 0))
            constraints.setdefault(candidates, (coalition, union, region))
    mandatory = 0
    records = []
    for candidates, (coalition, union, region) in constraints.items():
        forced = a
        for z in candidates:
            forced &= z
        mandatory |= forced
        records.append({'coalition': coalition, 'union': hex(union), 'region': region,
                        'representatives': [hex(z) for z in candidates], 'forced_edges': hex(forced)})
    all_mandatory |= mandatory
    requirements.append({'h': hex(h), 'row_id': state['summary']['row_id'],
                         'constraints': records, 'mandatory_edges': hex(mandatory),
                         'mandatory_edge_names': edges(mandatory)})
out = {'A': hex(a), 'source_names': list(sources), 'distinct_unions': len(first_coalition),
       'requirements': requirements, 'all_mandatory': hex(all_mandatory),
       'all_mandatory_edge_names': edges(all_mandatory),
       'input_sha256': hashlib.sha256((BASE / 'research/comparison_panel/evidence_panel_results.json').read_bytes()).hexdigest(),
       'producer_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
(HERE / 'SOURCE_REQUIREMENTS.json').write_text(json.dumps(out, indent=2) + '\n')
print(json.dumps({'distinct_unions':len(first_coalition), 'classes':[
    {'row_id': r['row_id'], 'constraints':len(r['constraints']), 'mandatory':r['mandatory_edge_names']}
    for r in requirements], 'all_mandatory':edges(all_mandatory)}, indent=2))
