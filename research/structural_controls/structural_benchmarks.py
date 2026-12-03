"""Frozen-endpoint density and structural reference distributions for C12.

Exact uniform fixed-edge and overlap draws; exact row-completion sampling
for named degrees, overlap rejection and direct joint reciprocity counts.
No edge-switch MCMC. Small conditional fibres are enumerated.
All 16 observed age/background/stage cases and all structural layers stay.
"""
from pathlib import Path
from collections import Counter
from itertools import combinations
import argparse,csv,hashlib,importlib.util,json,random,time
from degree_fibres import DegreeFibre,JointFibre,signature
from fast_endpoint import repair,universal_sinks
from edit_oracle import minimum_edit

H=Path(__file__).resolve().parent;R=H.parents[1]
import sys
sys.path.insert(0,str(R/'research/allocation_and_structure'))
from common import N, boundaries, cycles, boundary_witness

def read(path):
    return json.loads(path.read_text(encoding='utf-8-sig'))

def representatives(graph, cycle):
    values = [cycle]
    for boundary in boundaries(graph):
        values += [z ^ boundary for z in values]
    return values

LAYERS=['edges','edges_overlap','degrees','degrees_overlap','degrees_overlap_reciprocity']
SAMPLE=512

def dump(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
def choose_mask(rng,indices,n):return sum(1<<j for j in rng.sample(indices,n))
def wilson(k,n):
    z=1.959963984540054;den=1+z*z/n;p=k/n
    mid=(p+z*z/(2*n))/den;half=z*((p*(1-p)/n+z*z/(4*n*n))**.5)/den
    return [max(0,mid-half),min(1,mid+half)]

def main(output, selected_case=None, selected_layer=None):
    output.mkdir(parents=True,exist_ok=True);started=time.time()
    cases=read(H/'C12_OBSERVED_ENDPOINTS.json')
    seeds=read(H/'C12_STRUCTURAL_SEEDS.json')
    observations=[]
    summaries=read(output/'C12_STRUCTURAL_SUMMARY.json') if (output/'C12_STRUCTURAL_SUMMARY.json').is_file() else []
    certificates=read(output/'C12_STRUCTURAL_CERTIFICATES.json') if (output/'C12_STRUCTURAL_CERTIFICATES.json').is_file() else []
    done={(s['case'],s['layer']) for s in summaries};total_graphs=sum(s['n'] for s in summaries)
    csvpath=output/'C12_STRUCTURAL_BACKGROUNDS.csv'
    retained=[]
    if csvpath.is_file():
        with csvpath.open(encoding='utf-8',newline='') as old:
            retained=[r for r in csv.DictReader(old) if (r['case'],r['layer']) in done]
    assert len(retained)==total_graphs
    fields=['case','construction','age','t','layer','draw','G','rho','minimum_deletions','minimum_additions_after_deletion','removed','target','carrier','universal_sink_count','oracle_queries']
    with csvpath.open('w',encoding='utf-8',newline='') as fh:
      writer=csv.DictWriter(fh,fieldnames=fields);writer.writeheader();writer.writerows(retained);fh.flush()
      for idx,rec in enumerate(cases):
        key = rec['case']
        if selected_case and key != selected_case:
            continue
        a,g,h = (int(rec[k],16) for k in ('A','G','h'))
        reps = representatives(a,h)
        obs = {'deletions':rec['minimum_deletions'], 'additions':rec['minimum_additions_after_deletion'], 'rho':rec['rho']}
        observations.append(rec)
        df=DegreeFibre(g);pop=df.count();full=list(df.enumerate()) if pop<=100000 else None
        ei=[j for j in range(90) if a>>j&1];eo=[j for j in range(90) if not a>>j&1]
        overlap=(g&a).bit_count();m=g.bit_count();r=signature(g)[2]
        for layer in LAYERS:
            if (selected_layer and layer != selected_layer) or (key,layer) in done:continue
            start=time.time();rng=random.Random(int(seeds[key][layer],16));trials=0
            exactset=None
            joint=None
            if layer.startswith('degrees') and full is not None:
                exactset=[x for x in full if (layer=='degrees' or (x&a).bit_count()==overlap)
                    and (layer!='degrees_overlap_reciprocity' or signature(x)[2]==r)]
                assert exactset and g in exactset
            if layer=='degrees_overlap_reciprocity' and exactset is None:
                joint=JointFibre(g,a);jointpop=joint.total()
                print('JOINT FIBRE',key,jointpop,'states',joint.states,flush=True)
                if jointpop<=SAMPLE:exactset=list(joint.enumerate());assert len(exactset)==jointpop
            exact=exactset is not None and len(exactset)<=SAMPLE
            number=len(exactset) if exact else SAMPLE
            conditional_size=len(exactset) if exactset is not None else (joint.population if joint is not None else None)
            counts=Counter();rhohist=Counter();dhist=Counter();unique=set();queries=0
            cert_draws={0,max(0,number//3),max(0,2*number//3),number-1}
            for draw in range(number):
                if exact:x=exactset[draw]
                elif exactset is not None:x=rng.choice(exactset)
                elif joint is not None:x=joint.sample(rng)
                elif layer=='edges':x=choose_mask(rng,range(90),m)
                elif layer=='edges_overlap':x=choose_mask(rng,ei,overlap)|choose_mask(rng,eo,m-overlap)
                else:
                    while True:
                        x=df.sample(rng);trials+=1
                        if layer!='degrees' and (x&a).bit_count()!=overlap:continue
                        if layer=='degrees_overlap_reciprocity' and signature(x)[2]!=r:continue
                        break
                unique.add(x);assert x.bit_count()==m
                if 'overlap' in layer:assert (x&a).bit_count()==overlap
                if layer.startswith('degrees'):assert signature(x)[:2]==signature(g)[:2]
                if layer.endswith('reciprocity'):assert signature(x)[2]==r
                native=repair(reps,x);keep=draw in cert_draws
                edit=minimum_edit(reps,a,x,boundary_witness,N,keep)
                dstar=edit['deletions'];rho=native['rho'];queries+=edit['oracle_queries']
                counts['infeasible']+=rho is None
                counts['at_least_observed_deletions']+=dstar>=obs['deletions']
                counts['universal_sink']+=bool(universal_sinks(x))
                rhohist['infinite' if rho is None else str(rho)]+=1;dhist[str(dstar)]+=1
                result={'case':key,'construction':rec['construction'],'age':rec['age'],'t':rec['t'],'layer':layer,'draw':draw,'G':hex(x),
                    'rho':'infinite' if rho is None else rho,'minimum_deletions':dstar,'minimum_additions_after_deletion':edit['additions'],
                    'removed':edit['removed'],'target':edit['repair']['T'],'carrier':edit['repair']['z'],
                    'universal_sink_count':len(universal_sinks(x)),'oracle_queries':edit['oracle_queries']}
                writer.writerow(result)
                if keep:certificates.append({**result,'A':hex(a),'h':hex(h),'added':edit['repair']['added'],
                    'lower_bound_carriers':edit['certificates']})
                total_graphs+=1
                boundaries.cache_clear(); cycles.cache_clear()
            fh.flush()
            summary={'case':key,'construction':rec['construction'],'age':rec['age'],'t':rec['t'],'layer':layer,
                'mode':'exact enumeration' if exact else 'iid uniform draws with replacement','n':number,'unique_masks':len(unique),
                'degree_fibre_size':pop if layer.startswith('degrees') else None,'conditional_fibre_size':conditional_size,
                'rejection_proposals':trials,'infeasible':counts['infeasible'],'infeasible_fraction':counts['infeasible']/number,
                'monte_carlo_interval':None if exact else wilson(counts['infeasible'],number),
                'at_least_observed_deletions':counts['at_least_observed_deletions'],
                'observed_deletions':obs['deletions'],'universal_sink_graphs':counts['universal_sink'],
                'rho_distribution':dict(sorted(rhohist.items())),'deletion_distribution':dict(sorted(dhist.items())),
                'oracle_queries':queries,'seconds':time.time()-start}
            summaries.append(summary);dump(output/'C12_STRUCTURAL_SUMMARY.json',summaries)
            dump(output/'C12_STRUCTURAL_CERTIFICATES.json',certificates)
            print(json.dumps(summary),flush=True)
            if joint is not None:joint.joint_count.cache_clear()
        df.count.cache_clear()
    dump(output/'C12_OBSERVED_ENDPOINTS.json',observations)
    dump(output/'STRUCTURAL_RECEIPT.json',{'status':'computed','observed_cases':len(observations),'structural_comparisons':len(summaries),
        'graph_evaluations':total_graphs,'certificate_cases':len(certificates),'sample_size_per_nonexhaustive_cell':SAMPLE,
        'seed_rule':'fixed hexadecimal seeds by case and layer from C12_STRUCTURAL_SEEDS.json','all_generated_graphs_saved':True,
        'endpoints':'zero-excluding original-class reconstruction and lexicographic minimum target-only deletions / old additions',
        'sampling':'exact fixed-cardinality sampling; exact row-completion counts, overlap rejection and direct joint overlap/reciprocity completion counts; no MCMC',
        'scope':'conditional structural graph distributions; no animal age p-values or fitted source identities are assigned',
        'input_sha256':{n:hashlib.sha256((R/n).read_bytes()).hexdigest() for n in ['research/structural_controls/C12_OBSERVED_ENDPOINTS.json','research/structural_controls/C12_STRUCTURAL_SEEDS.json'] if (R/n).is_file()},
        'seconds':time.time()-started})
    print('COMPLETED',len(summaries),'comparisons',total_graphs,'graphs',time.time()-started,flush=True)

if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--case', choices=[r['case'] for r in read(H/'C12_OBSERVED_ENDPOINTS.json')])
    parser.add_argument('--layer', choices=LAYERS)
    args = parser.parse_args()
    if args.output.exists() and any(args.output.iterdir()):
        parser.error('--output must be a new or empty directory')
    main(args.output, args.case, args.layer)
