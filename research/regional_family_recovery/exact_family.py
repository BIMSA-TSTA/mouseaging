"""Exact primary C12 family costs using mandatory carriers and regional cuts.

All old additions are covered by verified mandatory-addition reductions.
No graph fitting. Both the reduction facts and every witness are exported.
"""
from pathlib import Path
from collections import Counter
import sys,json,time,hashlib
sys.dont_write_bytecode=True
from regional_cut_core import c,hitting,witness,minimal,RELEASE
HERE=Path(__file__).resolve().parent

def cuts(G,K,L,z,core):
    qs=[1023^(1<<j) for j in range(10) if core>>j&1]
    constraints={};history=[]
    for iteration in range(1000):
        (cost,ds),states=hitting([int(f,16) for f in constraints])
        D=ds[0];T=(G&~D)|L
        found=[w for s in qs if (w:=witness(T,z,s,K)) is not None]
        history.append({'D':hex(D),'cost':cost,'constraints_before':len(constraints),'solver_states':states})
        for w in found:constraints[w['cut_support']]=w
        if not found:return cost,list(constraints.values()),history
    raise RuntimeError('Constraint-generation iteration cap reached')

def main():
    tic=time.perf_counter();out=[]
    ip=RELEASE/'research/comparison_panel/C12_REGIONAL_INPUTS.json'
    for stage,r in enumerate(json.loads(ip.read_text())['reports'],1):
        A,h,G=(int(r[k],16) for k in ['A','h','G']);K=G&~A;M=A&~G
        reps=c.representatives(A,h);Lstar=M
        for z in reps:Lstar&=z
        Bstar=(G&A)|Lstar;carried0=[z for z in reps if not z&~Bstar];z0=carried0[0]
        core=r['reference_family']['minimal_region_masks'][0]
        assert len(r['reference_family']['minimal_region_masks'])==1
        extra_proof=None;anchor=Lstar
        if stage==2:
            _,seed,_=cuts(G,K,Lstar,z0,core)
            forced=sum(f for f in minimal([int(w['cut_support'],16) for w in seed]) if f.bit_count()==1)
            needed=(1<<c.EI[0,1])|(1<<c.EI[1,0])
            assert forced&needed==needed and not needed&A
            additional=1<<c.EI[7,0];assert M&additional
            # Any core realization without PO->CT sees CT only in a protected
            # reciprocal dyad with HC. Its CT part can be removed by a boundary,
            # contradicting the reference family's necessity of CT.
            max_core=((A|G)&~needed&~additional)&c.REG[core]
            incident=sum(1<<j for j,(u,v) in enumerate(c.E) if 0 in (u,v) and max_core>>j&1)
            dyad=(1<<c.EI[0,2])|(1<<c.EI[2,0])
            assert incident==dyad and dyad&A&G==dyad
            assert c.contains(c.basis(c.boundaries(dyad)),dyad)
            extra_proof={'seed_carrier':hex(z0),'seed_constraints':seed,'required_deletions':hex(needed),
                'additional_mandatory_edge':hex(additional),'max_core_without_additional_edge':hex(max_core),
                'isolated_region':'CT','sole_neighbor':'HC','protected_reciprocal_dyad':hex(dyad),
                'dyad_boundary_2chain':c.boundary_witness(dyad,dyad),
                'reason':'After two universally forced cuts, CT has only a protected HC reciprocal dyad in every allowed core graph lacking PO->CT. Every core cycle can shed CT via this boundary. Hence core feasibility and CT necessity jointly require PO->CT.'}
            anchor|=additional
        base=(A&G)|anchor
        carried=[z for z in reps if not z&~base]
        z=next(z for z in carried if not z&~c.REG[core])
        assert all(c.contains(c.basis(c.boundaries(base)),z^w) for w in carried)
        cost,constraints,history=cuts(G,K,anchor,z,core)
        (dcost,allD),states=hitting([int(w['cut_support'],16) for w in constraints],True)
        assert dcost==cost
        checked=[];opts=[]
        for D in allD:
            T=(G&~D)|anchor;bb=c.boundaries(T);bp=c.basis(bb)
            carriedT=[w for w in reps if not w&~T];images=sorted({c.reduce(w,bp) for w in carriedT})
            assert carriedT==carried
            row={'D':hex(D),'T':hex(T),'images':[hex(x) for x in images]}
            if images==[0]:status='zero'
            else:
                assert len(images)==1
                bad=next((S for j in range(10) if core>>j&1
                          if (S:=1023^(1<<j))>=0 and c.solve([b&~c.REG[S] for b in bb],z&~c.REG[S]) is not None),None)
                if bad is not None:status='new_regional_option';row['bad_region']=bad
                else:status='exact_family_recovery'
            row['status']=status;checked.append(row)
            if status=='exact_family_recovery':
                fam=c.regions(T,z);assert fam['feasibility_by_mask_0_to_1023']==r['reference_family']['feasibility_by_mask_0_to_1023']
                opts.append({'D':hex(D),'L':hex(anchor),'T':hex(T),'cost':[dcost,anchor.bit_count()],
                    'deleted_edges':c.edge_names(D),'added_edges':c.edge_names(anchor),
                    'all_carried_reference_representatives':[hex(w) for w in carriedT],
                    'all_target_classes':[hex(x) for x in images],
                    'all_correspondence_maps':[{'reference':hex(w),'target_canonical':hex(c.reduce(w,bp))} for w in carriedT],
                    'boundary_basis':[hex(b) for b in bb],'nonzero_cochain':hex(c.separator(bb,z)),
                    'complete_region_family':fam})
        assert opts,'Lower bound not attained: no optimality claim permitted'
        report={'stage':stage,'t':r['t'],'A':hex(A),'h':hex(h),'G':hex(G),'K':hex(K),'M':hex(M),
            'reference_family':r['reference_family'],'reference_missing_intersection':hex(Lstar),
            'mandatory_additions':hex(anchor),'mandatory_addition_proof':extra_proof,
            'protected_base':hex(base),'reference_core_carrier':hex(z),
            'all_reference_representatives':[hex(w) for w in reps],
            'protected_carriers':[hex(w) for w in carried],
            'protected_carrier_equivalences':[{'carrier':hex(w),'paths':c.boundary_witness(base,z^w)} for w in carried],
            'minimum_family_cost':[dcost,anchor.bit_count()],'number_of_lexicographic_optima':len(opts),
            'all_lexicographic_optima':opts,'all_minimum_hitting_deletions':[hex(d) for d in allD],
            'cut_constraints':constraints,'history':history,'all_minimum_hitting_candidate_tests':checked,
            'inclusion_minimal_constraint_supports':[hex(f) for f in minimal([int(w['cut_support'],16) for w in constraints])],
            'solver_states':states,
            'proof_scope':'Complete D subset G-minus-A and L subset A-minus-G. Every feasible L contains the verified mandatory additions. Their protected graph carries the original minimal region set and makes every carried reference representative equivalent. Shrinking to these additions preserves full family recovery. Exact cut lower bound and all lexicographic optima follow.'}
        out.append(report)
        print(json.dumps({'stage':stage,'exact_cost':report['minimum_family_cost'],'optima':len(opts),'hitting_candidates':len(allD),
            'constraints':len(constraints),'first_delete':opts[0]['deleted_edges'],'add':opts[0]['added_edges'],
            'seconds':time.perf_counter()-tic}),flush=True)
    result={'status':'producer_complete_pending_independent_verification','field':'F2','regions':c.N,'results':out,
        'input_sha256':{str(ip.relative_to(RELEASE)):hashlib.sha256(ip.read_bytes()).hexdigest()},'elapsed_seconds':time.perf_counter()-tic}
    (HERE/'EXACT_FAMILY.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
if __name__=='__main__':main()
