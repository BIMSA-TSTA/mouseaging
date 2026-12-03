"""Constraint generation for deletion of unwanted regional witnesses.
Shared witness and exact hitting-set routines for the frozen primary C12 masks.
"""
from pathlib import Path
from functools import lru_cache
from collections import Counter
import sys,json,time
sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
RELEASE=HERE.parents[1]
sys.path.insert(0,str(RELEASE/'research/focal_topology/focus_topology'))
import topology_core as c

def minimal(sets):
    out=[]
    for s in sorted(set(sets),key=lambda s:(s.bit_count(),s)):
        if not any(t&s==t for t in out):out.append(s)
    return tuple(out)

def hitting(sets,all_minima=False):
    fam=minimal(sets)
    @lru_cache(None)
    def rec(fs):
        if not fs:return (0,(0,))
        f=fs[0];bits=[1<<j for j in range(90) if f>>j&1]
        freq=Counter(b for g in fs for b in bits if b&g)
        bits.sort(key=lambda b:(-freq[b],b));best=100;sol=set()
        for b in bits:
            cost,xs=rec(tuple(g for g in fs if not g&b))
            cost+=1
            if cost<best:best=cost;sol=set()
            if cost==best:
                if all_minima:sol.update(x|b for x in xs)
                elif not sol:sol.add(xs[0]|b)
        return best,tuple(sorted(sol))
    ans=rec(fam)
    return ans,rec.cache_info().currsize

def witness(T,z,S,K):
    bb,chains=c.generators(T);outside=~c.REG[S]
    q=c.solve([b&outside for b in bb],z&outside)
    if q is None:return None
    w=z^c.combine(bb,q);paths=set()
    for i,cs in enumerate(chains):
        if q>>i&1:
            for p in cs:
                if p in paths:paths.remove(p)
                else:paths.add(p)
    legs=0
    for u,v,x in paths:legs|=(1<<c.EI[u,v])|(1<<c.EI[v,x])
    assert not w&~(T&c.REG[S])
    f=(legs|w)&K
    assert f
    return {'T':hex(T),'S':S,'reference_carrier':hex(z),'regional_cycle':hex(w),
            'paths':[list(p) for p in sorted(paths)],'cut_support':hex(f),'cut_edges':c.edge_names(f)}

