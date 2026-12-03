"""Exact, certificate-guided minimum background deletion via filling cuts."""
from fast_endpoint import boundary_basis,contains,repair,universal_sinks,E,EI

def minimal_clauses(clauses):
    out=[]
    for c in sorted(set(clauses),key=lambda x:(x.bit_count(),x)):
        if not any(d&c==d for d in out):out.append(c)
    return tuple(out)

def minimum_hitting_set(clauses,cap):
    """Exact cardinality optimum through cap; None certifies >cap."""
    clauses=minimal_clauses(clauses)
    if not clauses:return 0
    if 0 in clauses:return None
    def solve(cs,k):
        if not cs:return 0
        if k==0:return None
        # Greedy disjoint packing is a valid lower bound.
        occupied=0;lb=0
        for c in cs:
            if not c&occupied:lb+=1;occupied|=c
        if lb>k:return None
        c=cs[0];bits=[]
        while c:
            bit=c&-c;c-=bit
            bits.append((sum(bool(d&bit) for d in cs),bit))
        for _,bit in sorted(bits,reverse=True):
            rest=tuple(d for d in cs if not d&bit)
            ans=solve(rest,k-1)
            if ans is not None:return ans|bit
        return None
    for k in range(cap+1):
        ans=solve(clauses,k)
        if ans is not None:return ans
    return None

def path_legs(paths,names):
    return sum(1<<j for j in {EI[names.index(u),names.index(v)] for p in paths for u,v in zip(p,p[1:])})

def minimum_edit(reps,a,g,boundary_witness,names,keep_certificates=False):
    first=repair(reps,g)
    if first['rho'] is not None:
        return {'deletions':0,'additions':first['rho'],'removed':'0x0','repair':first['attaining'][0],
                'oracle_queries':0,'certificates':[]}
    kset=g&~a
    # Deleting all target-only edges leaves a subgraph of A; adding a
    # representative then always succeeds, supplying a finite upper bound.
    best=(kset.bit_count(),min((z&~g).bit_count() for z in reps));bestrow=None
    allcert=[];queries=0
    carriers=sorted(reps,key=lambda z:((z&~g).bit_count(),z))
    for z in carriers:
        cost=(z&~g).bit_count();available=[w for w in reps if not w&~(g|z)]
        cap=best[0] if cost<best[1] else best[0]-1
        if bestrow is None:cap=best[0]
        clauses=[];witnesses=[]
        for v in universal_sinks(g):
            star=sum(1<<EI[u,v] for u in range(10) if u!=v)&kset
            assert star;clauses.append(star)
        while True:
            d=minimum_hitting_set(clauses,cap)
            if d is None:break
            t=(g&~d)|z;bb=boundary_basis(t);queries+=1
            w=next((w for w in available if contains(bb,w)),None)
            if w is None:
                val=(d.bit_count(),cost)
                if bestrow is None or val<best:
                    best=val;bestrow={'deletions':val[0],'additions':val[1],'removed':hex(d),
                        'repair':{'added':hex(z&~g),'T':hex(t),'z':hex(z)}}
                break
            paths=boundary_witness(t,w);assert paths is not None
            f=path_legs(paths,names)&kset
            assert f and not f&d
            clauses.append(f)
            if keep_certificates:witnesses.append({'filled_reference':hex(w),'paths':paths,'target_only_support':hex(f)})
        if keep_certificates:allcert.append({'carrier':hex(z),'added_edges':cost,'tested_cap':cap,
            'clauses':[hex(x) for x in clauses],'fillings':witnesses})
    assert bestrow is not None
    bestrow.update(oracle_queries=queries,certificates=allcert)
    return bestrow
