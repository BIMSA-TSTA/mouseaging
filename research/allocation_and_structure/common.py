"""Exact threshold profiles of the fitted source ensembles."""
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
import importlib.util
import json

path = Path(__file__).resolve().parents[1] / 'topology_support/common_scale/common_scale.py'
spec = importlib.util.spec_from_file_location('path_chain_algebra', path)
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)
basis, cycles, boundaries = m.basis, m.cycles, m.boundaries
N, E, EI, combine = m.N, m.EDGES, m.EI, m.combine

def scalar(x):return x[0] if isinstance(x,list) else x

def source_groups(path,keys=('module','age')):
    out=defaultdict(dict)
    for r in json.loads(Path(path).read_text()):
        out[tuple(scalar(r[k]) for k in keys)][scalar(r['omitted'])]=sum(1<<int(j) for j in r['edge_indices'])
    return out

def graph(src,t):return m.graph_at(src,t)

def events(src):
    nr=len(src);counts=[sum(s>>j&1 for s in src.values()) for j in range(90)]
    p=sorted({F(0),F(1),*(F(nr-c,nr) for c in counts if c)})
    return [(a,b,graph(src,a)) for a,b in zip(p,p[1:])]

def state(src,t):
    g=graph(src,t);b=boundaries(g);z=cycles(g)
    s=len(basis([*b,*(v for q in src.values() for v in cycles(q&g))]))-len(b)
    return {'G':g,'AZ':len(z),'AB':len(b),'A1':len(z)-len(b),'AS':s,'F0':9-g.bit_count()+len(z)}

def profile(src):
    out={k:F(0) for k in ['AZ','AB','A1','AS','F0']}
    for a,b,g in events(src):
        x=state(src,a)
        for k in out:out[k]+=(b-a)*x[k]
    return out

def solve(cols,target):
    p={}
    for i,v in enumerate(cols):
        q=1<<i
        while v:
            j=v.bit_length()-1
            if j in p:v^=p[j][0];q^=p[j][1]
            else:p[j]=(v,q);break
    v=target;q=0
    while v:
        j=v.bit_length()-1
        if j not in p:return None
        v^=p[j][0];q^=p[j][1]
    return q

def boundary_witness(g,z):
    paths=[];full=[]
    for u,v in E:
        if not g>>EI[u,v]&1:continue
        for w in range(10):
            if w==v or not g>>EI[v,w]&1:continue
            q=(1<<EI[u,v])^(1<<EI[v,w])
            if u!=w:q^=1<<EI[u,w]
            paths.append((u,v,w));full.append(q)
    deps=m.dependencies([q&~g for q in full]);images=[combine(full,d) for d in deps]
    coeff=solve(images,z)
    if coeff is None:return None
    q=combine(deps,coeff);selected=[paths[j] for j in range(len(paths)) if q>>j&1]
    assert combine(full,q)==z
    return [[N[v] for v in p] for p in selected]
