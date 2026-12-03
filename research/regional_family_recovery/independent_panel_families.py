"""Bounded independent review precheck of saved minimum-reconstruction families.

Read the stored graph masks and independently verify the panel comparisons.
Independent full forbidden-face elimination plus projected-boundary predicates.
"""
from pathlib import Path
import json, csv, sys, hashlib, time
from collections import Counter
from functools import lru_cache
from fractions import Fraction

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT
HERE = Path(__file__).resolve().parent
E = [(u,v) for u in range(10) for v in range(10) if u != v]
EI = {e:i for i,e in enumerate(E)}
N = ['CT','OB','HC','HT','BG','TL','MB','PO','MD','CB']
R = [sum(1 << i for i,(u,v) in enumerate(E) if (s >> u & 1) and (s >> v & 1)) for s in range(1024)]

def basis(vs):
    out = {}
    for x in vs:
        while x:
            p = x.bit_length()-1
            if p in out: x ^= out[p]
            else: out[p]=x; break
    return out

def reduce(x, bs):
    for p in sorted(bs, reverse=True):
        if x >> p & 1: x ^= bs[p]
    return x

@lru_cache(None)
def cycles(g):
    pivots={}; out=[]
    for j,(u,v) in enumerate(E):
        if not (g >> j & 1): continue
        node=(1 << u) ^ (1 << v); chain=1 << j
        while node:
            p=node.bit_length()-1
            if p in pivots:
                x,y=pivots[p]; node ^= x; chain ^= y
            else: pivots[p]=(node,chain); break
        if not node: out.append(chain)
    return out

@lru_cache(None)
def boundaries(g):
    forbidden_pivots={}; columns=[]
    for u,v in E:
        if not (g >> EI[u,v] & 1): continue
        for w in range(10):
            if w == v or not (g >> EI[v,w] & 1): continue
            full=(1 << EI[u,v]) ^ (1 << EI[v,w])
            if u != w: full ^= 1 << EI[u,w]
            forbidden=full & ~g
            while forbidden:
                p=forbidden.bit_length()-1
                if p in forbidden_pivots:
                    f,b=forbidden_pivots[p]; forbidden ^= f; full ^= b
                else: forbidden_pivots[p]=(forbidden,full); break
            if not forbidden: columns.append(full)
    return basis(columns)

@lru_cache(None)
def family(g,z):
    bs=boundaries(g)
    assert reduce(z,bs)
    return tuple(reduce(z & ~r, basis(b & ~r for b in bs.values())) == 0 for r in R)

def minima(truth):
    return [s for s in range(1024) if truth[s] and all(not truth[s ^ (1<<v)] for v in range(10) if s >> v & 1)]

def main():
    tic=time.perf_counter()
    path=BASE/'research/comparison_panel/evidence_panel_results.json'
    data=json.loads(path.read_text(encoding='utf-8-sig'))
    c08=json.loads((BASE/'research/c08_obstruction/C08_JOINT_CERTIFICATE.json').read_text())
    check='--preflight' in sys.argv
    rows=[]; states=[]; checked=set()
    def verify_space(mask):
        if mask in checked: return
        bb=boundaries(mask)
        saved=[int(x,16) for x in data['graph_spaces'][hex(mask)]['boundary_basis']]
        assert len(bb)==len(saved) and all(reduce(x,bb)==0 for x in saved)
        checked.add(mask)
    for state in data['results']:
        if not state['all_achieving_optima']: continue
        summary=state['summary']; a=int(state['reference_graph'],16); h=int(summary['h'],16)
        assert not h & ~a and reduce(h,basis(cycles(a))) == 0
        source_masks=data['sources_by_condition'][state['reference_sources_key']]
        support=reduce(h,basis([*boundaries(a).values(),*(z for v in source_masks.values() for z in cycles(int(v,16)&a))]))==0
        assert support==summary['source_span_supported']
        if summary['row_id'] in (28,34):
            assert a==int(c08['graphs']['U']['mask'],16)
            assert reduce(h ^ int(c08['target'],16),boundaries(a))==0
        verify_space(a); ref=family(a,h); classified=[]
        for idx,opt in enumerate(state['all_achieving_optima']):
            t=int(opt['T'],16); verify_space(t)
            reps=[int(x['reference_representative'],16) for x in opt['all_carried_representative_maps']]
            classes={reduce(z,boundaries(t)) for z in reps}
            assert len(classes)==1 and 0 not in classes
            target=family(t,reps[0]); gained=sum(y and not x for x,y in zip(ref,target)); lost=sum(x and not y for x,y in zip(ref,target))
            category='equal' if not (gained or lost) else 'enlarged' if not lost else 'reduced' if not gained else 'incomparable'
            classified.append(category)
            rows.append({'row_id':summary['row_id'],'module':summary['module'],'age_pair':summary['reference_age']+'>'+summary['target_age'],
                         't':summary['t'],'stop':summary['stop'],'width':summary['width'],'source_span_supported':summary['source_span_supported'],
                         'optimum_index':idx,'addition_cost':opt['cost'],'added':opt['D'],'T':opt['T'],'category':category,
                         'gained_region_sets':gained,'lost_region_sets':lost,'reference_minima':minima(ref),'target_minima':minima(target)})
        states.append({'row_id':summary['row_id'],'module':summary['module'],'age_pair':summary['reference_age']+'>'+summary['target_age'],
                       't':summary['t'],'source_span_supported':summary['source_span_supported'],'width':summary['width'],
                       'optima':len(classified),'categories':dict(Counter(classified)), 'any_equal': 'equal' in classified, 'all_equal': all(x=='equal' for x in classified)})
        if check: break
    out={'scope':'Saved old-addition class-minimum optima only. No deletions or search over non-minimal additions. Not a test of population effects or global family optimum.',
         'source_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'graph_boundary_spaces_independently_checked':len(checked),
         'optimum_categories':dict(Counter(x['category'] for x in rows)),'number_of_states':len(states),
         'states_with_any_equal':sum(x['any_equal'] for x in states),'states_with_all_equal':sum(x['all_equal'] for x in states),
         'strata':{},'weighted_states':{},'states':states,'optima':rows,'seconds':time.perf_counter()-tic}
    for key in sorted({(r['age_pair'],str(r['source_span_supported'])) for r in rows}):
        rr=[r for r in rows if (r['age_pair'],str(r['source_span_supported']))==key]
        out['strata']['/'.join(key)]=dict(Counter(r['category'] for r in rr))
        ss=[r for r in states if (r['age_pair'],str(r['source_span_supported']))==key]
        out['weighted_states']['/'.join(key)]={k:str(sum((Fraction(r['width']) for r in ss if test(r)),Fraction(0))) for k,test in {
            'reconstructible_class_time':lambda r:True,'at_least_one_equal_optimum_class_time':lambda r:r['any_equal'],
            'every_optimum_equal_class_time':lambda r:r['all_equal']}.items()}
    if not check:
        (HERE/'independent_panel_families.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({k:v for k,v in out.items() if k not in ('optima','states')},indent=2))

if __name__=='__main__': main()
