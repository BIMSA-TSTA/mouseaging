"""Complete controlled graph perturbations and portable CLI resource examples."""
from pathlib import Path
from itertools import combinations
import sys,json,time,subprocess,hashlib,csv
R=Path(__file__).resolve().parents[2];O=Path(__file__).resolve().parent
T=R/'analysis_materials/source_region_toolkit';sys.path.insert(0,str(T))
from source_regions import DirectedF2,execute,vectors
E=T/'examples';E.mkdir(exist_ok=True);D=T/'example_outputs';D.mkdir(exist_ok=True)
def save(p,x):p.write_text(json.dumps(x,indent=2)+'\n',encoding='utf-8')
def branches(n):
    v=[f'v{i}' for i in range(n)];g=DirectedF2(v);b=[1,*range(4,n)]
    cycles=[g.mask([[v[0],v[i]],[v[i],v[2]],[v[2],v[3]],[v[3],v[0]]]) for i in b]
    a=0
    for h in cycles:a|=h
    return g,a,cycles,b
g,a,hh,bb=branches(6);h=hh[0];sources={f's{i+1}':x for i,x in enumerate(hh)}
base={'vertices':list(g.vertices),'reference':{'edges':g.named_edges(a),'classes':[{'name':'branch_class','cycle':g.named_edges(h)}],
      'sources':{k:g.named_edges(x) for k,x in sources.items()}}}
save(E/'branches_interpret.json',base)
one=base|{'operation':'recover','target':{'edges':g.named_edges(a&~g.mask([['v0','v5'],['v5','v2']]))}}
save(E/'branches_recover.json',one)
assert len(g.homology(a))==1
assert g.region_summary(g.region_truth(a,h,a))['minimal_sets']==[['v0','v1','v2','v3'],['v0','v2','v3','v4'],['v0','v2','v3','v5']]
# All 64 deletions of the six branch legs, keeping the two common return edges.
legs=[1<<g.ei[u,v] for u,v in g.edges if (u==0 and v in bb) or (u in bb and v==2)]
rows=[];count=0
for lost in vectors(legs):
    target=a&~lost;out=g.recover(a,[h],target,sources,0,lost,{'class','core','regional','joint'},1024)
    missing=[(x&lost).bit_count() for x in hh]
    # Known answers: one surviving branch for class, >=2 for original core,
    # all three complete branches for the complete region/source family.
    expected={'class':min(missing),'core':sum(sorted(missing)[:2]),'regional':lost.bit_count(),'joint':lost.bit_count()}
    for k,c in expected.items():assert tuple(out['objectives'][k]['lexicographic_cost'])==(0,c),(lost,k,c,out)
    rows.append({'lost_edges':g.named_edges(lost),'initial':g.assess(a,[h],target,sources,{'class','core','regional','joint'}),**out})
    count+=out['candidate_count']
save(O/'BRANCH_PERTURBATIONS.json',rows)
# A directed triangle plus a universal receiver: restored cycle is filled
# unless at least one receiver edge is removed. Every missing triangle edge
# and every subset of receiver edges is considered, with the full edit domain.
q=DirectedF2(['a','b','c','sink']);cycle=q.mask([['a','b'],['b','c'],['c','a']]);sink=q.mask([['a','sink'],['b','sink'],['c','sink']])
triangle=[]
for missing in [1<<j for j in range(len(q.edges)) if cycle>>j&1]:
    for noise in vectors([1<<j for j in range(len(q.edges)) if sink>>j&1]):
        target=(cycle&~missing)|noise
        rr=q.recover(cycle,[cycle],target,{'reference':cycle},noise,missing,{'class','core','regional','joint'},32)
        expected=(1 if noise==sink else 0,1)
        for x in rr['objectives'].values():assert tuple(x['lexicographic_cost'])==expected
        triangle.append({'missing':q.named_edges(missing),'added_receiver_edges':q.named_edges(noise),**rr})
save(O/'RECEIVER_PERTURBATIONS.json',triangle)
save(E/'receiver_recover.json',{'operation':'recover','vertices':list(q.vertices),
 'reference':{'edges':q.named_edges(cycle),'classes':[{'cycle':q.named_edges(cycle)}],'sources':{'reference':q.named_edges(cycle)}},
 'target':{'edges':q.named_edges((cycle&~1)|sink)}})
# Actual C08 counterexample to replacing joint preservation with regional preservation.
z=json.loads((R/'research/focal_topology/c08_bridge/inputs/C08_BRIDGE_INPUTS.json').read_text())
q=DirectedF2(['CT','OB','HC','HT','BG','TL','MB','PO','MD','CB'])
aa=int(z['terminal_event']['G'],16);hh=int(z['terminal_saved_class_target'],16)
ss={k:int(v,16)&aa for k,v in z['source_masks'].items()}
reg=json.loads((R/'research/c08_single_target_recovery/C08_RECOVERY_ROW_28.json').read_text())['result']['all_optima']['family'][0]
tt=int(reg['T'],16)
joint=json.loads((R/'research/c08_joint_recovery/JOINT_RECOVERY_28.json').read_text())['all_optima'][0]
destination=int(joint['T'],16)
# Union of both destinations is only an allowed addition/deletion envelope;
# exhaustively test this restricted refinement domain, retaining existing ref edges.
spec={'operation':'recover','vertices':list(q.vertices),'reference':{'edges':q.named_edges(aa),
 'classes':[{'cycle':q.named_edges(hh)}],'sources':{k:q.named_edges(v) for k,v in ss.items()}},
 'target':{'edges':q.named_edges(tt)},'allowed_deletions':q.named_edges(tt&~destination&~aa),
 'allowed_additions':q.named_edges(destination&~tt&aa)}
save(E/'c08_joint_refinement.json',spec)
# Fresh CLI process per run: measured Python allocations, not whole-process RSS.
resources=[]
for n in [4,6,8,10,12]:
    q,a,hh,bb=branches(n);labelled={f's{i+1}':x for i,x in enumerate(hh[:min(7,len(hh))])}
    specn={'vertices':list(q.vertices),'reference':{'edges':q.named_edges(a),'classes':[{'cycle':q.named_edges(hh[0])}],
           'sources':{k:q.named_edges(v) for k,v in labelled.items()}}}
    save(E/f'scale_{n}.json',specn)
for p in sorted(p for p in E.glob('*.json') if p.name!='invalid_domain.json'):
    cmd=[sys.executable,str(T/'source_regions.py'),str(p)]
    run=subprocess.run(cmd,capture_output=True,text=True,encoding='utf-8');assert run.returncode==0,(p,run.stderr,run.stdout)
    out=json.loads(run.stdout);save(D/(p.stem+'_result.json'),out)
    item={'input':p.name,'nodes':len(out['vertices']),'operation':out['operation'],**out['resources']}
    if out['operation']=='interpret':
        c=out['classes'][0];item.update(boundary_rank=c['boundary_rank'],representatives=c['representative_count'],sources=len(c.get('source_labels',[])),coalitions=c.get('coalition_count',0))
    else:item['edit_candidates']=out['recovery']['candidate_count']
    resources.append(item)
    print(p.name,round(item['elapsed_seconds'],4),flush=True)
bad=base|{'operation':'recover','target':{'edges':[]},'max_candidates':1}
save(E/'invalid_domain.json',bad)
run=subprocess.run([sys.executable,str(T/'source_regions.py'),str(E/'invalid_domain.json')],capture_output=True,text=True,encoding='utf-8')
assert run.returncode==2;save(D/'invalid_domain_result.json',json.loads(run.stdout))
summary={'status':'passed','branch_targets':len(rows),'branch_candidate_evaluations':count,
 'branch_targets_class_survives_but_core_changes':sum(r['initial']['class'] and not r['initial']['core'] for r in rows),
 'branch_targets_core_preserved_but_region_changes':sum(r['initial']['core'] and not r['initial']['regional'] for r in rows),
 'receiver_targets':len(triangle),'receiver_full_noise_requires_deletion':sum(len(r['added_receiver_edges'])==3 for r in triangle),
 'objective_cost_pareto_points':sorted({tuple(c) for r in rows+triangle for v in r['objectives'].values() for c in v['pareto_costs']}),
 'resources':resources,'scope':'Known-answer graph perturbations, not biological sampling or estimator error validation',
 'production_sha256':hashlib.sha256((T/'source_regions.py').read_bytes()).hexdigest()}
save(O/'TOOLKIT_BENCHMARK.json',summary);print(json.dumps({k:v for k,v in summary.items() if k!='resources'}))
