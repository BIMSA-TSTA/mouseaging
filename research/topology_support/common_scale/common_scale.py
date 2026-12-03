"""Regular path-chain algebra used by the allocation screen."""
from fractions import Fraction as F
from functools import lru_cache

N = ['CT','OB','HC','HT','BG','TL','MB','PO','MD','CB']
EDGES = [(u,v) for u in range(10) for v in range(10) if u != v]
EI = {edge:i for i,edge in enumerate(EDGES)}

def basis(columns):
    b={}
    for x in columns:
        while x:
            p=x.bit_length()-1
            if p in b:x^=b[p]
            else:b[p]=x;break
    return b

def contains(b,x):
    while x:
        p=x.bit_length()-1
        if p not in b:return False
        x^=b[p]
    return True

def dependencies(columns):
    """Kernel vectors via tracked column elimination, no row-RREF import."""
    b={};dep=[]
    for j,x in enumerate(columns):
        q=1<<j
        while x:
            p=x.bit_length()-1
            if p in b:x^=b[p][0];q^=b[p][1]
            else:b[p]=(x,q);break
        if not x:dep.append(q)
    return tuple(dep)

def combine(columns,x):
    y=0
    while x:
        q=x&-x;y^=columns[q.bit_length()-1];x^=q
    return y

@lru_cache(None)
def cycles(g):
    js=[j for j in range(90) if g>>j&1]
    inc=[(1<<EDGES[j][0])^(1<<EDGES[j][1]) for j in js]
    return tuple(combine([1<<j for j in js],q) for q in dependencies(inc))

@lru_cache(None)
def boundaries(g):
    full=[]
    for u,v in EDGES:
        if not g>>EI[u,v]&1:continue
        for w in range(10):
            if w==v or not g>>EI[v,w]&1:continue
            q=(1<<EI[u,v])^(1<<EI[v,w])
            if u!=w:q^=1<<EI[u,w]
            full.append(q)
    forbidden=[q&~g for q in full]
    images=[combine(full,q) for q in dependencies(forbidden)]
    ans=tuple(basis(images).values());zc=basis(cycles(g))
    assert all(not(q&~g) and contains(zc,q) for q in ans)
    return ans

def graph_at(sources,t):
    r=len(sources)
    return sum(1<<j for j in range(90)
        if (c:=sum(g>>j&1 for g in sources.values())) and F(r-c,r)<=t)
