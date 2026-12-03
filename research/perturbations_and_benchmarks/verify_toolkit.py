"""Independent full-forbidden-face and brute-family checks of the new API."""
from pathlib import Path
from functools import lru_cache
import importlib.util,json,hashlib,time

R=Path(__file__).resolve().parents[2];O=Path(__file__).resolve().parent
p=R/'analysis_materials/source_region_toolkit/source_regions.py'
s=importlib.util.spec_from_file_location('toolkit',p);api=importlib.util.module_from_spec(s);s.loader.exec_module(api)

def span(cols):
    # Independent row-style reduction; no production linear routine is called.
    rows=[]
    for x in cols:
        for r in rows:x=min(x,x^r)
        if x:
            rows=[min(r,r^x) for r in rows]+[x]
            rows.sort(reverse=True)
    return rows

def residue(x,rows):
    for r in rows:x=min(x,x^r)
    return x

def null_vectors(columns):
    width=len(columns)
    height=max((x.bit_length() for x in columns),default=0)
    matrix=[[int(x>>r&1) for x in columns] for r in range(height)]
    piv=[];row=0
    for col in range(width):
        found=next((i for i in range(row,height) if matrix[i][col]),None)
        if found is None:continue
        matrix[row],matrix[found]=matrix[found],matrix[row]
        for i in range(height):
            if i!=row and matrix[i][col]:matrix[i]=[x^y for x,y in zip(matrix[i],matrix[row])]
        piv.append(col);row+=1
        if row==height:break
    ans=[]
    for free in set(range(width))-set(piv):
        x=1<<free
        for i,col in enumerate(piv):
            if matrix[i][free]:x|=1<<col
        ans.append(x)
    return ans

def full_boundary(n,g):
    edges=[(i,j) for i in range(n) for j in range(n) if i!=j];ei={e:i for i,e in enumerate(edges)}
    columns=[]
    for u in range(n):
        for v in range(n):
            for w in range(n):
                if u==v or v==w or not(g>>ei[u,v]&1 and g>>ei[v,w]&1):continue
                x=(1<<ei[u,v])^(1<<ei[v,w])
                if u!=w:x^=1<<ei[u,w]
                columns.append(x)
    null=null_vectors([x&~g for x in columns]);out=[]
    for c in null:
        x=0
        for i,b in enumerate(columns):
            if c>>i&1:x^=b
        assert not x&~g;out.append(x)
    return span(out)

def all_reps(h,bb):
    rows=[h]
    for b in bb:rows += [x^b for x in rows]
    return rows

start=time.perf_counter();graphs=0;class_checks=0;correspondence_checks=0;regional_checks=0
for n in [3,4]:
    g=api.DirectedF2([f'v{i}' for i in range(n)])
    independent={}
    for mask in range(1<<len(g.edges)):
        bb=full_boundary(n,mask);independent[mask]=bb
        prod=g.boundaries(mask)
        assert len(span([*bb,*prod]))==len(bb)==len(prod),(n,mask)
        # Check every returned boundary is an incidence cycle independently.
        for z in prod:
            incidence=0
            for i,(u,v) in enumerate(g.edges):
                if z>>i&1:incidence^=(1<<u)^(1<<v)
            assert incidence==0
        graphs+=1
    # Nontrivial references selected deterministically before target inspection.
    references=[mask for mask in independent if g.homology(mask)][:6]
    for a in references:
        for h in g.homology(a):
            reps=all_reps(h,independent[a]);class_checks+=1
            rt=0
            for region,allowed in enumerate(g.region_masks):
                truth=any(not(z&~allowed) for z in reps)
                if truth:rt|=1<<region
                regional_checks+=1
            assert rt==g.region_truth(a,h,a)
            for target,bt in independent.items():
                images={residue(z,bt) for z in reps if not z&~target}
                q=g.correspondence(a,h,target)
                expected=bool(images) and len(images)==1 and 0 not in images
                assert (q['unique'] and q['nonzero'])==expected,(n,a,h,target)
                if images:
                    assert q['zero_in_fibre']==(0 in images)
                    assert 1<<q['fibre_dimension']==len(images)
                correspondence_checks+=1

# Compare actual C08 complete families and all labelled coalition counts.
d=json.loads((R/'research/focal_topology/c08_bridge/inputs/C08_BRIDGE_INPUTS.json').read_text())
g=api.DirectedF2(['CT','OB','HC','HT','BG','TL','MB','PO','MD','CB'])
a=int(d['terminal_event']['G'],16);h=int(d['terminal_saved_class_target'],16)
sources={name:int(mask,16)&a for name,mask in d['source_masks'].items()}
assert len(span([*full_boundary(10,a),*g.boundaries(a)]))==len(g.boundaries(a))
v=g.interpret(a,h,sources)
assert v['regions']['minimal_sets']==[['CT','OB','HC','HT','MD'],['CT','OB','HC','HT','CB']]
assert v['regions']['necessary_regions']==['CT','OB','HC','HT']
assert v['coalition_count']==32768 and len(v['source_union_groups'])==44
joint=g.joint_truth(a,h,sources)
assert sum(x.bit_count() for x in joint)==1099072
r=json.loads((R/'research/c08_single_target_recovery/C08_RECOVERY_ROW_28.json').read_text())['result']
t=int(r['all_optima']['family'][0]['T'],16)
flags=g.assess(a,[h],t,sources,{'class','core','regional','joint'})
assert flags=={'class':True,'core':True,'regional':True,'joint':False}
q=g.correspondence(a,h,t);after=g.joint_truth(t,q['particular_carrier'],{k:x&t for k,x in sources.items()})
assert sum(x.bit_count() for x in joint)-sum(x.bit_count() for x in after)==197952

# Invalid input must be rejected, not silently converted or partially enumerated.
invalid=0
for spec in [
 {'vertices':['a','a'],'reference':{'edges':[]}},
 {'vertices':['a','b','c'],'reference':{'edges':[['a','b']],'classes':[{'cycle':[['a','b']]}]}},
 {'vertices':['a','b','c'],'reference':{'edges':[['a','a']]}}
]:
    try:api.execute(spec)
    except ValueError:invalid+=1
    else:raise AssertionError('Invalid input accepted')
receipt={'status':'passed','all_three_and_four_vertex_graphs':graphs,'reference_class_checks':class_checks,
 'common_carrier_checks':correspondence_checks,'brute_region_checks':regional_checks,'invalid_inputs_rejected':invalid,
 'C08_all_labelled_coalitions':32768,'C08_distinct_unions':44,'C08_reference_joint_truths':1099072,
 'C08_region_optimum_joint_losses':197952,'elapsed_seconds':time.perf_counter()-start,
 'independent_method':'Explicit regular two-path boundary matrix, nullspace of all forbidden faces, independent row reduction and brute affine representatives',
 'production_sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'checker_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
(O/'TOOLKIT_VERIFICATION.json').write_text(json.dumps(receipt,indent=2)+'\n')
print(json.dumps(receipt))
