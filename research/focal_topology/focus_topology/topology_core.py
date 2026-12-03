"""Finite F2 regular GLMY, source recurrence, and exhaustive class certificates.

Production boundary construction reuses the endpoint-grouping method in
research/structural_controls/fast_endpoint.py. Every retained column carries its two-path
witness. Forbidden shortcuts are cancelled, never dropped.
"""
from functools import lru_cache
from fractions import Fraction as F

N=['CT','OB','HC','HT','BG','TL','MB','PO','MD','CB']
E=[(u,v) for u in range(10) for v in range(10) if u!=v]
EI={e:i for i,e in enumerate(E)}
REG=[sum(1<<i for i,(u,v) in enumerate(E) if s>>u&1 and s>>v&1) for s in range(1024)]

def basis(vs):
    p={}
    for z in vs:
        while z:
            j=z.bit_length()-1
            if j in p:z^=p[j]
            else:p[j]=z;break
    return p

def reduce(z,p):
    for j in sorted(p,reverse=True):
        if z>>j&1:z^=p[j]
    return z

def contains(p,z):return reduce(z,p)==0

def combine(cols,z):
    out=0
    while z:
        bit=z&-z;out^=cols[bit.bit_length()-1];z^=bit
    return out

def solve(cols,target):
    p={}
    for i,z in enumerate(cols):
        coeff=1<<i
        while z:
            j=z.bit_length()-1
            if j in p:z^=p[j][0];coeff^=p[j][1]
            else:p[j]=(z,coeff);break
    coeff=0
    while target:
        j=target.bit_length()-1
        if j not in p:return None
        target^=p[j][0];coeff^=p[j][1]
    return coeff

@lru_cache(None)
def cycles(g):
    piv={};out=[]
    for i,(u,v) in enumerate(E):
        if not g>>i&1:continue
        x=(1<<u)^(1<<v);z=1<<i
        while x:
            j=x.bit_length()-1
            if j in piv:x^=piv[j][0];z^=piv[j][1]
            else:piv[j]=(x,z);break
        if not x:out.append(z)
    return tuple(out)

@lru_cache(None)
def generators(g):
    """Return independent B1 columns and corresponding regular 2-chains."""
    p={};out=[];paths=[]
    def add(z,chain):
        if not z:return
        if contains(p,z):return
        out.append(z);paths.append(chain)
        p.update(basis([*p.values(),z]))
    for u in range(10):
        for w in range(10):
            mids=[v for v in range(10) if v!=u and v!=w and g>>EI[u,v]&1 and g>>EI[v,w]&1]
            if u==w:mids=[v for v in range(10) if v!=u and g>>EI[u,v]&1 and g>>EI[v,u]&1]
            if not mids:continue
            shortcut=0 if u==w else 1<<EI[u,w]
            allowed=u==w or bool(g&shortcut)
            first=mids[0]
            for v in mids:
                z=(1<<EI[u,v])^(1<<EI[v,w])
                if allowed:add(z^shortcut,((u,v,w),))
                elif v!=first:add(z^(1<<EI[u,first])^(1<<EI[first,w]),((u,v,w),(u,first,w)))
    assert all(not z&~g and contains(basis(cycles(g)),z) for z in out)
    return tuple(out),tuple(paths)

def boundaries(g):return generators(g)[0]

@lru_cache(None)
def homology(g):
    p=basis(boundaries(g));hh=[]
    for z in cycles(g):
        if not contains(p,z):hh.append(z);p=basis([*p.values(),z])
    return tuple(hh)

def boundary_witness(g,z):
    bb,chains=generators(g);q=solve(bb,z)
    assert q is not None
    selected=set()
    for i,chain in enumerate(chains):
        if q>>i&1:
            for path in chain:
                if path in selected:selected.remove(path)
                else:selected.add(path)
    return [list(p) for p in sorted(selected)]

def separator(cols,z):
    trans=[sum(((c>>i)&1)<<k for k,c in enumerate([*cols,z])) for i in range(90)]
    a=solve(trans,1<<len(cols));assert a is not None
    assert (a&z).bit_count()%2 and all((a&c).bit_count()%2==0 for c in cols)
    return a

def graph(src,t):
    n=len(src)
    return sum(1<<j for j in range(90) if (c:=sum(g>>j&1 for g in src.values())) and F(n-c,n)<=t)

def names(s):return [N[v] for v in range(10) if s>>v&1]
def edge_names(g):return [N[u]+'->'+N[v] for j,(u,v) in enumerate(E) if g>>j&1]

def all_vectors(hh):
    out=[0]
    for h in hh:out += [x^h for x in out]
    return out

def representatives(a,h):return tuple(h^z for z in all_vectors(boundaries(a)))

def regions(g,z,equivalence=None):
    """All 1024 carrier regions for the entire affine representative family."""
    u=g if equivalence is None else equivalence;bb=boundaries(u)
    truth=[]
    for s in range(1024):truth.append(int(solve([*cycles(g&REG[s]),*bb],z) is not None))
    good=[s for s,x in enumerate(truth) if x]
    mins=[s for s in good if not any(t!=s and t&s==t for t in good)]
    core=1023
    for s in mins:core&=s
    witnesses=[]
    for s in mins:
        cc=cycles(g&REG[s]);q=solve([*cc,*bb],z);w=combine(cc,q&((1<<len(cc))-1))
        witnesses.append({'region_mask':s,'cycle':hex(w),'equivalence_2chain':boundary_witness(u,z^w)})
    return {'feasibility_by_mask_0_to_1023':truth,'minimal_region_masks':mins,
            'minimal_region_sets':[names(s) for s in mins], 'necessary_region_mask':core if mins else None,
            'necessary_regions':names(core) if mins else [],'minimum_region_number':min(map(int.bit_count,mins),default=None),
            'minimal_region_witnesses':witnesses}

def compare(a,h,g,src=None,regional=True):
    u=a|g;bb=boundaries(u);zz=cycles(g)
    alive=not contains(basis(bb),h);lift=alive and solve([*zz,*bb],h) is not None
    hb=homology(g);out={'A':hex(a),'h':hex(h),'G':hex(g),'U':hex(u),'H1':len(hb),
        'reference_survives_union':alive,'registered_lift':lift,
        'status':'registered' if lift else 'union_filled' if not alive else 'no_lift',
        'native_homology_basis':[hex(x) for x in hb],'native_boundary_basis':[hex(x) for x in boundaries(g)]}
    if not alive:out['union_filling_2chain']=boundary_witness(u,h)
    else:out['union_nonzero_cochain']=hex(separator(bb,h))
    if alive and not lift:out['no_lift_cochain']=hex(separator([*zz,*bb],h))
    source_cols=[];source_col_ids=[]
    if src:
        for sid,s in src.items():
            for z in cycles(s&g):source_cols.append(z);source_col_ids.append(sid)
    source_span=basis([*boundaries(g),*source_cols])
    lifts=[]
    if lift:
        for z in all_vectors(hb):
            if contains(basis(bb),z^h):
                x={'cycle':hex(z),'comparison_2chain':boundary_witness(u,z^h),
                   'native_nonzero_cochain':hex(separator(boundaries(g),z)),
                   'all_representatives_affine_basis':[hex(b) for b in boundaries(g)],
                   'representative_count':1<<len(boundaries(g)),
                   'source_span_supported':contains(source_span,z)}
                if regional:x['region_family']=regions(g,z)
                lifts.append(x)
        assert lifts
        if regional:out['all_lifts_region_family']=regions(g,h,u)
    out['legal_lifts']=lifts;out['legal_lift_count']=len(lifts)
    supporters=[]
    if lift and src:
        for sid,s in src.items():
            cc=cycles(s&g);q=solve([*cc,*bb],h)
            if q is not None:
                z=combine(cc,q&((1<<len(cc))-1))
                supporters.append({'source_id':sid,'cycle':hex(z),'comparison_2chain':boundary_witness(u,z^h)})
    out['registered_source_supporters']=supporters
    span_sol=solve([*source_cols,*bb],h) if lift and src else None
    out['registered_reference_in_source_span']=span_sol is not None
    out['source_span_registered_lift_count']=sum(x['source_span_supported'] for x in lifts)
    if span_sol is not None:
        terms={};total=0
        for i,(z,sid) in enumerate(zip(source_cols,source_col_ids)):
            if span_sol>>i&1:terms[sid]=terms.get(sid,0)^z;total^=z
        out['source_span_witness']={'source_cycles':[{'source_id':sid,'cycle':hex(z)} for sid,z in terms.items() if z],
                                    'comparison_2chain':boundary_witness(u,total^h)}
        assert out['source_span_registered_lift_count']>0
    return out

def repair(a,h,g):
    """Exact old-edge-only rho using all representative-minimal additions.

    Any feasible D carries z in h+B1(A). D_z=supp(z) minus G is a subset of D.
    Removing extra edges cannot turn a surviving carrier into a boundary,
    and its whole carrier fibre is a subset of the former nonzero fibre.
    Thus checking all D_z preserves feasibility and the exact minimum.
    """
    reps=representatives(a,h);missing=sorted({z&~g for z in reps},key=lambda d:(d.bit_count(),d))
    rows=[];best=None;hits=[]
    for d in missing:
        t=g|d;bb=boundaries(t);p=basis(bb);carried=[z for z in reps if not z&~t]
        zero=next((z for z in carried if contains(p,z)),None)
        vals={reduce(z,p) for z in carried};feasible=bool(vals) and 0 not in vals
        row={'D':hex(d),'added_edges':edge_names(d),'T':hex(t),'cost':d.bit_count(),
             'carried_reference_representatives':[hex(z) for z in carried],
             'fiber_classes':len(vals),'zero_in_fiber':0 in vals,'feasible':feasible}
        if zero is not None:row.update({'filled_representative':hex(zero),'filling_2chain':boundary_witness(t,zero)})
        if feasible:
            row['carrier_nonzero_cochains']=[{'z':hex(z),'cochain':hex(separator(bb,z))} for z in carried]
            if best is None:best=d.bit_count()
            if d.bit_count()==best:hits.append(hex(d))
        rows.append(row)
    sinks=[v for v in range(10) if all(g>>EI[u,v]&1 for u in range(10) if u!=v)]
    return {'A':hex(a),'h':hex(h),'G':hex(g),'rho_nonzero_only':best,
      'all_reference_representatives':[hex(z) for z in reps], 'reference_boundary_basis':[hex(z) for z in boundaries(a)],
      'representative_count':len(reps),'distinct_minimal_carrier_additions':len(missing),
      'all_old_missing_edge_subsets':1<<(a&~g).bit_count(),'minimum_additions':hits,
      'all_carrier_candidates':rows,'universal_receivers':[N[v] for v in sinks],
      'universal_receiver_certificate':[{'vertex':N[v],'incoming_edge_indices':[EI[u,v] for u in range(10) if u!=v]} for v in sinks],
      'search_scope':'All old-edge-only subsets via exhaustive representative-minimal additions; no background deletion.'}
