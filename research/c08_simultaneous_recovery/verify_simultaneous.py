"""Independent coverage, full-matrix and regional-subspace verification."""
from pathlib import Path
from itertools import combinations
import hashlib,json,sys,time
sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
RELEASE=HERE.parents[1]
sys.path.insert(0,str(RELEASE/'research/regional_family_recovery'))
import independent_panel_families as m
sys.path.insert(0,str(RELEASE/'research/c08_single_target_recovery'))
from verify_c08_recovery import upward_closure
boundary=m.boundaries.__wrapped__

def feasible(bb,z,s):
    return m.reduce(z&~m.R[s],m.basis(b&~m.R[s] for b in bb.values()))==0

def region_subspaces(a,t):
    ba,bt=boundary(a),boundary(t)
    pairs=[(m.reduce(z,ba),m.reduce(z,bt)) for z in m.cycles(a&t)]
    da=len(m.basis(m.reduce(z,ba) for z in m.cycles(a)))
    ra=len(m.basis(x for x,y in pairs))
    rb=len(m.basis(y for x,y in pairs))
    joint=len(m.basis(x|(y<<90) for x,y in pairs))
    assert da==ra==rb==joint
    pivots={}
    for x,y in pairs:
        while x:
            p=x.bit_length()-1
            if p not in pivots:
                pivots[p]=(x,y);break
            u,v=pivots[p];x^=u;y^=v
        if not x:assert y==0
    def transport(x):
        y=0
        for p in sorted(pivots,reverse=True):
            if x>>p&1:
                u,v=pivots[p];x^=u;y^=v
        assert x==0
        return y
    image=m.basis(y for x,y in pairs)
    for s in range(1024):
        original=m.basis(m.reduce(z,ba) for z in m.cycles(a&m.R[s]))
        target=m.basis(m.reduce(z,bt) for z in m.cycles(t&m.R[s]))
        mapped=m.basis(transport(z) for z in original.values())
        intersection_dimension=len(image)+len(target)-len(m.basis([*image.values(),*target.values()]))
        assert len(mapped)==intersection_dimension
        assert all(m.reduce(z,target)==0 for z in mapped.values())
    return {'reference_dimension':da,'target_dimension':len(m.basis(m.reduce(z,bt) for z in m.cycles(t))),
            'common_carrier_map_ranks':[ra,rb,joint],'regional_subspace_tests':1024}

def verify(row_id):
    started=time.monotonic()
    path=HERE/f'SIMULTANEOUS_{row_id}.json'
    result=json.loads(path.read_text())
    source=RELEASE/'research/comparison_panel/evidence_panel_results.json'
    assert result['input_sha256']==hashlib.sha256(source.read_bytes()).hexdigest()
    assert result['producer_sha256']==hashlib.sha256((HERE/'simultaneous_recovery.py').read_bytes()).hexdigest()
    data=json.loads(source.read_text())
    a,g=[int(result['classes'][0][key],16) for key in ['A','G']]
    classes=[]
    missing=[1<<j for j in range(90) if a&~g&(1<<j)]
    additions=[0]*(1<<len(missing))
    for j,e in enumerate(missing):
        for mask in range(1<<j):additions[mask|(1<<j)]=additions[mask]|e
    eligible=bytearray([1])*len(additions)
    for row in result['classes']:
        original=data['results'][row['row_id']-1]
        assert row['A']==original['reference_graph'] and row['G']==original['target_graph']
        h=int(row['h'],16);assert row['h']==original['summary']['h']
        reps=[h]
        for b in boundary(a).values():reps += [z^b for z in reps]
        assert set(reps)=={int(x,16) for x in row['all_reference_representatives']}
        truth=[feasible(boundary(a),h,s) for s in range(1024)]
        minima=m.minima(truth)
        maxima=[s for s in range(1024) if not truth[s] and all(truth[s|(1<<v)] for v in range(10) if not s>>v&1)]
        assert minima==row['reference_minima'] and maxima==row['reference_maximal_infeasible']
        carrier_indices={sum(1<<j for j,e in enumerate(missing) if z&e) for z in reps}
        carrier=upward_closure(carrier_indices,len(missing))
        for i in range(len(eligible)):eligible[i]&=carrier[i]
        core=1023
        for s in minima:core&=s
        classes.append((row,reps,truth,core))
    assert len(classes)==2**len(m.basis(m.reduce(z,boundary(a)) for z in m.cycles(a)))-1
    assert len({m.reduce(int(row['h'],16),boundary(a)) for row,_,_,_ in classes})==len(classes)
    k=[1<<j for j in range(90) if g&~a&(1<<j)]
    expected={sum(parts) for d in range(result['cost'][0]+1) for parts in combinations(k,d)}
    assert {int(s['D'],16) for s in result['searches']}==expected
    assert len(result['searches'])==len(expected)
    successes=[];total=roots=checked=0
    for search in result['searches']:
        deletion=int(search['D'],16);cap=search['cap']
        assert cap==len(missing) if deletion.bit_count()<result['cost'][0] else cap>=result['cost'][1]
        for cert in search['exclusions']:
            row,reps,truth,core=next(x for x in classes if x[0]['row_id']==cert['class_row'])
            i=cert['addition_index'];z=int(cert['z'],16);s=cert['S']
            t=(g&~deletion)|additions[i]
            assert i.bit_count()<=cap and z in reps and not z&~t
            assert s in [1023^(1<<v) for v in range(10) if core>>v&1]
            assert feasible(boundary(t),z,s)
        excluded=upward_closure([x['addition_index'] for x in search['exclusions']],len(missing))
        roots+=len(search['exclusions'])
        saved=dict(search['examined']);observed=set()
        counts={'absent':0,'excluded':0,'tested':0}
        for i,addition in enumerate(additions):
            if i.bit_count()>cap:continue
            total+=1
            if not eligible[i]:counts['absent']+=1;continue
            if excluded[i]:counts['excluded']+=1;continue
            counts['tested']+=1;observed.add(i);t=(g&~deletion)|addition;bb=boundary(t)
            success=True
            for row,reps,truth,core in classes:
                carried=[z for z in reps if not z&~t]
                images={m.reduce(z,bb) for z in carried}
                if len(images)!=1 or 0 in images:
                    success=False;break
                if not all(feasible(bb,carried[0],s) for s in row['reference_minima']):
                    success=False;break
                if any(feasible(bb,carried[0],s) for s in row['reference_maximal_infeasible']):
                    success=False;break
            assert success==saved[i]
            if success:successes.append((deletion,addition))
        assert observed==set(saved) and len(saved)==len(search['examined'])
        assert counts==search['counts']
        checked+=counts['tested']
    minimum=min([d.bit_count(),l.bit_count()] for d,l in successes)
    assert minimum==result['cost']
    exact={(d,l) for d,l in successes if [d.bit_count(),l.bit_count()]==minimum}
    assert exact=={(int(x['D'],16),int(x['L'],16)) for x in result['all_optima']}
    old=json.loads((RELEASE/f'research/c08_single_target_recovery/C08_RECOVERY_ROW_{row_id}.json').read_text())['result']['all_optima']['family']
    extension=(1<<m.EI[6,2])|(1<<m.EI[6,8])
    assert exact=={(int(x['D'],16),int(x['L'],16)|extension) for x in old}
    subspaces=[]
    for opt in result['all_optima']:
        t=int(opt['T'],16)
        assert t==(g&~int(opt['D'],16))|int(opt['L'],16)
        subspaces.append(region_subspaces(a,t))
        for row,reps,truth,core in classes:
            carried=[z for z in reps if not z&~t];bb=boundary(t)
            assert [feasible(bb,carried[0],s) for s in range(1024)]==truth
    return {'primary_row':row_id,'cost':minimum,'all_optima':len(exact),'covered_pairs':total,
            'exclusion_certificates':roots,'matrix_checked_graphs':checked,
            'subspace_checks':subspaces,'extension_edges':['MB->HC','MB->MD'],
            'input_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'seconds':round(time.monotonic()-started,3)}

if __name__=='__main__':
    results=[]
    for rid in [28,34]:
        results.append(verify(rid));print(json.dumps(results[-1]),flush=True)
    receipt={'status':'passed','results':results,'verifier_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    (HERE/'INDEPENDENT_SIMULTANEOUS.json').write_text(json.dumps(receipt,indent=2)+'\n')

