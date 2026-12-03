"""Check cohort-level graph results and plotted values with the standard library."""
from pathlib import Path
from collections import Counter,defaultdict
import csv,json,math,importlib.util

HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1]
def load(n):return json.loads((HERE/n).read_text(encoding='utf-8'))
def rows(n):
    with (HERE/n).open(encoding='utf-8',newline='') as f:return list(csv.DictReader(f))
spec=importlib.util.spec_from_file_location('graph_tool',ROOT/'analysis_materials/source_region_toolkit/source_regions.py')
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
record=load('PO_NECESSITY_VERIFICATION.json');g=m.DirectedF2(record['vertices'])
for case in record['comparisons']:
    fresh=g.register(g.mask(case['reference_edges']),g.mask(case['reference_cycle']),g.mask(case['target_edges']))
    assert fresh==case['result']
    assert all('PO' in lift['regions']['necessary_regions'] for lift in fresh['legal_lifts'])
signal=load('OB_PO_CONTRAST.json');ids=signal['selected_records']
raw=defaultdict(dict)
data = ROOT / 'computational/data'
with (data / 'processed_feature_responses.csv').open(encoding='utf-8', newline='') as stream:
    selected = {r['feature_id']: r for r in csv.DictReader(stream) if r['feature_id'] in ids}
for sample in rows(data / 'sample_metadata.csv'):
    column = sample['sample_id']
    raw[sample['subject_id']][sample['region']] = sum(math.log(float(selected[k][column])) for k in ids) / len(ids)
animals=rows('OB_PO_ANIMAL_VALUES.csv');values=defaultdict(list)
for r in animals:
    d=raw[r['subject']]['OB']-raw[r['subject']]['PO']
    assert abs(d-float(r['log_OB_PO']))<1e-10
    assert abs(math.exp(d)-float(r['OB_PO_ratio']))<1e-10
    values[r['age']].append(d)
means={k:sum(v)/len(v) for k,v in values.items()}
assert abs(math.exp(means['OA']-means['EA'])-float(signal['existing_test']['ratio']))<1e-10
unions=[0]
for s in load('SOURCE_UNION_GROUPING.json')['source_masks'].values():unions += [u|int(s,16) for u in unions]
assert len(unions)==32768 and len(set(unions))==44
groups=defaultdict(list)
with (ROOT/'research/regional_family_recovery/PANEL_FAMILIES.csv').open(encoding='utf-8-sig') as f:
    for r in csv.DictReader(f):
        if r['age_pair'].startswith('EA'):groups[r['row_id']].append(r)
counts=Counter()
for rr in groups.values():
    n=sum(r['category']=='equal' for r in rr)
    counts['all' if n==len(rr) else 'some' if n else 'none']+=1
assert counts=={'all':12,'some':3,'none':8}
manifest=rows(ROOT/'computational/data/feature_manifest.csv')
assert len(manifest)==len({r['feature_id'] for r in manifest})==1547
print(json.dumps({'status':'passed','PO_controls':2,'all_region_subsets_per_lift':1024,'animal_indices':61,
 'recomputed_fold_change':math.exp(means['OA']-means['EA']),'early_adult_retention':dict(counts),
 'source_coalitions':len(unions),'source_unions':len(set(unions)),'new_fits':0,'new_statistical_tests':0}))
