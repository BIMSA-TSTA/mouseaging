"""Independent full-matrix and binary-cofactor verification of exact costs.
No imports from production topology_core, witness producer or hitting solver.
"""
from pathlib import Path
from functools import lru_cache
from collections import Counter
import json,hashlib,time
from independent_panel_families import E,EI,N,R,basis,reduce,cycles,boundaries,family,minima
HERE=Path(__file__).resolve().parent

def span(bs,z=0):
    out=[z]
    for b in bs:out += [x^b for x in out]
    return out

def canonical(fs):
    out=[]
    for s in sorted(set(fs),key=lambda x:(x.bit_count(),x)):
        if not any(s&t==t for t in out):out.append(s)
    return tuple(out)

def independent_hitting(fs):
    @lru_cache(None)
    def solve(clauses):
        if not clauses:return 0,(0,)
        if clauses[0]==0:return 100,()
        singles=0
        for q in clauses:
            if q.bit_count()==1:singles|=q
        if singles:
            n,xs=solve(tuple(q for q in clauses if not q&singles))
            return n+singles.bit_count(),tuple(s|singles for s in xs)
        frequency=Counter(j for q in clauses for j in range(90) if q>>j&1)
        j=max(frequency,key=lambda j:(frequency[j],-j));bit=1<<j
        # Disjoint Boolean cofactors, rather than the producer's clause-edge branches.
        ni,xi=solve(canonical(q for q in clauses if not q&bit));ni+=1
        ne,xe=solve(canonical(q&~bit for q in clauses))
        if ni<ne:return ni,tuple(x|bit for x in xi)
        if ne<ni:return ne,xe
        return ni,tuple(sorted({*(x|bit for x in xi),*xe}))
    result=solve(canonical(fs))
    return result,solve.cache_info().currsize

def path_boundary(paths,T):
    full=legs=0
    assert len(paths)==len({tuple(p) for p in paths})
    for u,v,w in paths:
        assert u!=v and v!=w
        a,b=1<<EI[u,v],1<<EI[v,w];legs|=a|b;full^=a^b
        if u!=w:full^=1<<EI[u,w]
    assert not legs&~T
    return full,legs

def main():
    tic=time.perf_counter();path=HERE/'EXACT_FAMILY.json';data=json.loads(path.read_text());reports=[]
    for row in data['results']:
        A,h,G,K,M=(int(row[k],16) for k in ['A','h','G','K','M'])
        assert K==G&~A and M==A&~G
        ba=boundaries(A);reps=set(span(ba.values(),h));assert reps=={int(z,16) for z in row['all_reference_representatives']}
        assert all(reduce(z,basis(cycles(A)))==0 and reduce(z,ba)!=0 for z in reps)
        rf=family(A,h);core=minima(rf);assert len(core)==1
        assert list(map(int,rf))==row['reference_family']['feasibility_by_mask_0_to_1023']
        intersection=M
        for z in reps:intersection&=z
        assert intersection==int(row['reference_missing_intersection'],16)
        initial=(A&G)|intersection
        assert any(not z&~initial for z in reps)
        nwitness=0
        def check_witness(w,allowed):
            nonlocal nwitness
            T=int(w['T'],16);z=int(w['reference_carrier'],16);x=int(w['regional_cycle'],16);S=w['S']
            assert z in reps and not z&~((A&G)|allowed)
            assert not T&~(G|allowed) and not x&~(T&R[S])
            assert not rf[S] and reduce(x,basis(cycles(T)))==0
            full,legs=path_boundary(w['paths'],T);assert full==z^x
            support=(legs|x)&K;assert support==int(w['cut_support'],16) and support
            nwitness+=1
            return support
        anchor=int(row['mandatory_additions'],16)
        if row['mandatory_addition_proof']:
            p=row['mandatory_addition_proof']
            seed={check_witness(w,intersection) for w in p['seed_constraints']}
            required=int(p['required_deletions'],16);extra=int(p['additional_mandatory_edge'],16)
            assert required==(1<<EI[0,1])|(1<<EI[1,0])
            assert {1<<EI[0,1],1<<EI[1,0]}<=seed
            assert extra==1<<EI[7,0] and extra&M
            maxcore=((A|G)&~required&~extra)&R[core[0]]
            assert maxcore==int(p['max_core_without_additional_edge'],16)
            incident=sum(1<<j for j,(u,v) in enumerate(E) if 0 in (u,v) and maxcore>>j&1)
            dyad=(1<<EI[0,2])|(1<<EI[2,0])
            assert incident==dyad==int(p['protected_reciprocal_dyad'],16) and dyad&A&G==dyad
            full,_=path_boundary(p['dyad_boundary_2chain'],dyad);assert full==dyad
            # Independent linear check for every cycle of the maximal core graph:
            # CT coordinates vanish after subtracting the protected dyad boundary.
            for v in cycles(maxcore):
                v2=v^dyad if v&(1<<EI[0,2]) else v
                assert not v2&incident and reduce(v^v2,boundaries(dyad))==0
            assert anchor==intersection|extra
        else:assert anchor==intersection
        base=(A&G)|anchor;z=int(row['reference_core_carrier'],16)
        assert base==int(row['protected_base'],16) and z in reps and not z&~(base&R[core[0]])
        protected={x for x in reps if not x&~base}
        assert protected=={int(x,16) for x in row['protected_carriers']}
        for eq in row['protected_carrier_equivalences']:
            x=int(eq['carrier'],16);assert x in protected
            full,_=path_boundary(eq['paths'],base);assert full==x^z
        assert {int(x['carrier'],16) for x in row['protected_carrier_equivalences']}==protected
        assert all(reduce(x^z,boundaries(base))==0 for x in protected)
        supports=[check_witness(w,anchor) for w in row['cut_constraints']]
        (cost,ds),states=independent_hitting(supports)
        assert cost==row['minimum_family_cost'][0] and anchor.bit_count()==row['minimum_family_cost'][1]
        assert set(ds)=={int(x,16) for x in row['all_minimum_hitting_deletions']}
        saved_tests={int(x['D'],16):x for x in row['all_minimum_hitting_candidate_tests']}
        assert set(saved_tests)==set(ds)
        successes=set()
        for D in ds:
            assert D.bit_count()==cost and not D&~K and all(D&s for s in supports)
            T=(G&~D)|anchor;bt=boundaries(T);carried={x for x in reps if not x&~T}
            assert carried==protected
            images={reduce(x,bt) for x in carried}
            if 0 in images:status='zero'
            else:
                assert len(images)==1
                tf=family(T,z)
                status='exact_family_recovery' if tf==rf else 'new_regional_option'
            assert saved_tests[D]['status']==status
            if status=='exact_family_recovery':successes.add(D)
        opts=row['all_lexicographic_optima']
        assert successes=={int(o['D'],16) for o in opts} and len(opts)==row['number_of_lexicographic_optima']
        for o in opts:
            D,L,T=(int(o[k],16) for k in ['D','L','T']);assert L==anchor and T==(G&~D)|L
            bt=boundaries(T);images={reduce(x,bt) for x in protected}
            assert images=={reduce(int(x,16),bt) for x in o['all_target_classes']} and len(images)==1 and 0 not in images
            assert protected=={int(x,16) for x in o['all_carried_reference_representatives']}
            assert all(reduce(int(m['reference'],16)^int(m['target_canonical'],16),bt)==0 for m in o['all_correspondence_maps'])
            assert protected=={int(m['reference'],16) for m in o['all_correspondence_maps']}
            assert len(bt)==len(o['boundary_basis']) and all(reduce(int(x,16),bt)==0 for x in o['boundary_basis'])
            q=int(o['nonzero_cochain'],16);assert (q&z).bit_count()%2==1 and all((q&b).bit_count()%2==0 for b in bt.values())
            tf=family(T,z);assert tf==rf and list(map(int,tf))==o['complete_region_family']['feasibility_by_mask_0_to_1023']
            assert set(minima(tf))==set(o['complete_region_family']['minimal_region_masks'])
            for w in o['complete_region_family']['minimal_region_witnesses']:
                x=int(w['cycle'],16);assert not x&~(T&R[w['region_mask']]) and reduce(x,basis(cycles(T)))==0
                full,_=path_boundary(w['equivalence_2chain'],T);assert full==z^x
        reports.append({'stage':row['stage'],'cost':row['minimum_family_cost'],'all_optima_verified':len(opts),
            'minimum_hitting_candidates_verified':len(ds),'witnesses_checked':nwitness,'independent_cofactor_states':states,
            'mandatory_addition_reduction_verified':True,'all_regional_truth_tables_and_maps_verified':True})
    result={'status':'passed','method':'Independent full forbidden-face matrices, incidence kernels and binary include/exclude hitting-set solver; no production imports.',
        'reports':reports,'input_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
        'verifier_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'seconds':time.perf_counter()-tic}
    (HERE/'INDEPENDENT_EXACT_FAMILY.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
