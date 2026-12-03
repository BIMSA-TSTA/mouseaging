"""Exact small labelled-graph GLMY over F2; standard-library implementation.

Input edges and cycles are lists of [source, target] vertex labels. A cycle
denotes the sum of its listed edges over F2. Full affine representative
families and all class counterparts are retained. No network is inferred.
"""
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import argparse,json,time,tracemalloc

def basis(vectors):
    piv={}
    for x in vectors:
        while x:
            j=x.bit_length()-1
            if j in piv:x^=piv[j]
            else:piv[j]=x;break
    return piv

def reduce(x,piv):
    for j in sorted(piv,reverse=True):
        if x>>j&1:x^=piv[j]
    return x

def combine(cols,coeff):
    x=0
    while coeff:
        bit=coeff&-coeff;x^=cols[bit.bit_length()-1];coeff^=bit
    return x

def linear(cols,target=0):
    """A particular coefficient solution and a full nullspace basis."""
    piv={};kernel=[]
    for i,x in enumerate(cols):
        c=1<<i
        while x:
            j=x.bit_length()-1
            if j in piv:x^=piv[j][0];c^=piv[j][1]
            else:piv[j]=(x,c);break
        if not x:kernel.append(c)
    c=0
    while target:
        j=target.bit_length()-1
        if j not in piv:return None,tuple(kernel)
        target^=piv[j][0];c^=piv[j][1]
    return c,tuple(kernel)

def vectors(cols):
    out=[0]
    for c in cols:out += [x^c for x in out]
    return out

class DirectedF2:
    def __init__(self,vertices):
        if len(vertices)!=len(set(vertices)) or not all(isinstance(x,str) for x in vertices):
            raise ValueError('Vertices must be distinct strings')
        if not 2<=len(vertices)<=12:raise ValueError('Exact regional enumeration supports 2 to 12 vertices')
        self.vertices=tuple(vertices);self.n=len(vertices)
        self.edges=tuple((i,j) for i in range(self.n) for j in range(self.n) if i!=j)
        self.ei={e:k for k,e in enumerate(self.edges)};self.vi={v:i for i,v in enumerate(vertices)}
        self.region_masks=tuple(sum(1<<j for j,(u,v) in enumerate(self.edges) if s>>u&1 and s>>v&1) for s in range(1<<self.n))

    def mask(self,edges):
        out=0
        for pair in edges:
            if len(pair)!=2 or pair[0] not in self.vi or pair[1] not in self.vi or pair[0]==pair[1]:
                raise ValueError('Every directed edge needs two distinct declared vertices')
            bit=1<<self.ei[self.vi[pair[0]],self.vi[pair[1]]]
            if out&bit:raise ValueError('Duplicate directed edge')
            out|=bit
        return out

    def named_edges(self,g):
        return [[self.vertices[u],self.vertices[v]] for j,(u,v) in enumerate(self.edges) if g>>j&1]

    def named_regions(self,s):return [v for i,v in enumerate(self.vertices) if s>>i&1]

    @lru_cache(maxsize=200000)
    def cycles(self,g):
        edgeids=[j for j in range(len(self.edges)) if g>>j&1]
        cols=[(1<<self.edges[j][0])^(1<<self.edges[j][1]) for j in edgeids]
        _,kernel=linear(cols)
        return tuple(combine([1<<j for j in edgeids],k) for k in kernel)

    @lru_cache(maxsize=200000)
    def boundaries(self,g):
        # Group regular two-paths by their possibly forbidden shortcut.
        cols=[]
        for u in range(self.n):
            for w in range(self.n):
                mids=[v for v in range(self.n) if v!=u and v!=w and
                      g>>self.ei[u,v]&1 and g>>self.ei[v,w]&1]
                if not mids:continue
                legs=[(1<<self.ei[u,v])^(1<<self.ei[v,w]) for v in mids]
                shortcut=0 if u==w else 1<<self.ei[u,w]
                if u==w or g&shortcut:cols.extend(x^shortcut for x in legs)
                else:cols.extend(x^legs[0] for x in legs[1:])
        return tuple(basis(cols).values())

    @lru_cache(maxsize=200000)
    def homology(self,g):
        b=basis(self.boundaries(g));out=[]
        for z in self.cycles(g):
            if reduce(z,b):out.append(z);b=basis([*b.values(),z])
        return tuple(out)

    def validate_class(self,a,h):
        if h&~a:raise ValueError('Reference cycle contains an edge absent from the reference')
        if reduce(h,basis(self.cycles(a))):raise ValueError('The supplied chain is not closed')
        if not reduce(h,basis(self.boundaries(a))):raise ValueError('The supplied reference class is zero')

    def feasible(self,a,h,q):
        # h + B(a) intersects the coordinate subspace supported in q.
        outside=~q
        return linear([b&outside for b in self.boundaries(a)],h&outside)[0] is not None

    @lru_cache(maxsize=250000)
    def region_truth(self,a,h,q):
        return sum(1<<s for s,m in enumerate(self.region_masks) if self.feasible(a,h,q&m))

    def region_summary(self,truth):
        good=[s for s in range(1<<self.n) if truth>>s&1]
        minimal=[s for s in good if all(not(truth>>(s^(1<<v))&1) for v in range(self.n) if s>>v&1)]
        core=(1<<self.n)-1
        for s in minimal:core&=s
        return {'truth_bits_hex':hex(truth),'minimal_sets':[self.named_regions(s) for s in minimal],
                'necessary_regions':self.named_regions(core) if minimal else [],
                'necessary_mask':core if minimal else None,'feasible_region_count':len(good)}

    def correspondence(self,a,h,t):
        bb=self.boundaries(a);q,k=linear([b&~t for b in bb],h&~t)
        if q is None:return {'status':'no_carrier','unique':False,'nonzero':False}
        z=h^combine(bb,q);bt=basis(self.boundaries(t))
        image=basis(reduce(combine(bb,c),bt) for c in k)
        r=reduce(z,bt);zero=reduce(r,image)==0
        return {'status':'unique_nonzero' if not image and r else 'zero_in_fibre' if zero else 'multiple_nonzero',
                'unique':not image,'nonzero':not zero,'zero_in_fibre':zero,'fibre_dimension':len(image),
                'particular_carrier':z,'image_affine_basis':list(image.values())}

    def source_unions(self,sources):
        if len(sources)>16:raise ValueError('Complete source enumeration is limited to 16 labelled sources')
        labels=list(sources);unions=[0]
        for lab in labels:unions += [u|sources[lab] for u in unions]
        return labels,unions

    def joint_truth(self,a,h,sources):
        labels,unions=self.source_unions(sources)
        if len(set(unions))*(1<<self.n)>2000000:
            raise ValueError('Complete distinct-source/region domain exceeds the 2000000-test limit')
        distinct={q:self.region_truth(a,h,q) for q in set(unions)}
        return tuple(distinct[q] for q in unions)

    def interpret(self,a,h,sources):
        self.validate_class(a,h)
        out={'H1_dimension':len(self.homology(a)),'boundary_rank':len(self.boundaries(a)),
             'representative_count':1<<len(self.boundaries(a)),
             'representative_affine_base':self.named_edges(h),
             'representative_affine_basis':[self.named_edges(z) for z in self.boundaries(a)],
             'regions':self.region_summary(self.region_truth(a,h,a))}
        if sources:
            labels,unions=self.source_unions(sources);groups={}
            for mask,q in enumerate(unions):groups.setdefault(q,[]).append(mask)
            out['source_labels']=labels
            out['source_union_groups']=[{'union_edges':self.named_edges(q),'coalition_masks':masks,
                 'regions':self.region_summary(self.region_truth(a,h,q))} for q,masks in groups.items()]
            out['coalition_count']=len(unions)
        return out

    def register(self,a,h,t):
        self.validate_class(a,h);u=a|t;bu=basis(self.boundaries(u))
        if not reduce(h,bu):return {'status':'reference_filled','legal_lift_count':0}
        ht=self.homology(t)
        if len(ht)>16:raise ValueError('Too many target classes for explicit complete lift output')
        lifts=[z for z in vectors(ht) if not reduce(z^h,bu)]
        return {'status':'registered' if lifts else 'no_lift','legal_lift_count':len(lifts),
                'legal_lifts':[{'cycle':self.named_edges(z),'regions':self.region_summary(self.region_truth(t,z,t)),
                                'representative_affine_basis':[self.named_edges(b) for b in self.boundaries(t)]} for z in lifts]}

    def assess(self,a,classes,g,sources,objectives):
        cor=[self.correspondence(a,h,g) for h in classes]
        ok=all(x['unique'] and x['nonzero'] for x in cor)
        out={'class':ok,'core':False,'regional':False,'joint':False}
        if not ok or objectives=={'class'}:return out
        rt=[self.region_truth(a,h,a) for h in classes]
        tt=[self.region_truth(g,x['particular_carrier'],g) for x in cor]
        out['core']=all(self.region_summary(x)['necessary_mask']==self.region_summary(y)['necessary_mask'] for x,y in zip(rt,tt))
        out['regional']=rt==tt
        if out['regional'] and 'joint' in objectives:
            clipped={lab:s&g for lab,s in sources.items()}
            out['joint']=all(self.joint_truth(a,h,sources)==self.joint_truth(g,x['particular_carrier'],clipped) for h,x in zip(classes,cor))
        return out

    def recover(self,a,classes,g,sources,allowed_d,allowed_l,objectives,max_candidates):
        count=1<<(allowed_d.bit_count()+allowed_l.bit_count())
        if count>max_candidates:raise ValueError(f'Complete edit domain has {count} candidates, above declared limit {max_candidates}')
        dels=vectors([1<<j for j in range(len(self.edges)) if allowed_d>>j&1])
        adds=vectors([1<<j for j in range(len(self.edges)) if allowed_l>>j&1])
        success={name:0 for name in objectives};hist={name:{} for name in objectives}
        bests={name:None for name in objectives};optima={name:[] for name in objectives}
        for d in dels:
            for l in adds:
                t=(g&~d)|l;flags=self.assess(a,classes,t,sources,objectives)
                for name in objectives:
                    if flags[name]:
                        row=(d.bit_count(),l.bit_count(),d,l);success[name]+=1
                        cost=row[:2];hist[name][cost]=hist[name].get(cost,0)+1
                        if bests[name] is None or cost<bests[name]:bests[name]=cost;optima[name]=[]
                        if cost==bests[name]:optima[name].append(row)
        out={}
        for name,success_count in success.items():
            costs=sorted(hist[name]);best=min(costs,default=None)
            frontier=[c for c in costs if not any(x!=c and x[0]<=c[0] and x[1]<=c[1] for x in costs)]
            show=lambda x:{'deletions':self.named_edges(x[2]),'additions':self.named_edges(x[3])}
            out[name]={'successful_candidates':success_count,'lexicographic_cost':best,
                       'all_lexicographic_optima':[show(x) for x in optima[name]],
                       'cost_histogram':[{'cost':c,'count':hist[name][c]} for c in costs],
                       'pareto_costs':frontier,
                       'equal_edit_cost':min((sum(c) for c in costs),default=None)}
        return {'candidate_count':count,'complete_domain':True,'objectives':out}

def execute(spec):
    g=DirectedF2(spec['vertices']);ref=spec['reference'];a=g.mask(ref['edges'])
    sources={lab:g.mask(edges) for lab,edges in ref.get('sources',{}).items()}
    if any(s&~a for s in sources.values()):raise ValueError('Reference sources must be subgraphs of the reference')
    classes=[g.mask(x['cycle']) for x in ref.get('classes',[])]
    if not classes:
        hb=g.homology(a)
        if len(hb)>6:raise ValueError('Automatic complete nonzero reference class output is limited to dimension 6')
        classes=vectors(hb)[1:]
    if not classes:raise ValueError('Reference has no nonzero class')
    for h in classes:g.validate_class(a,h)
    operation=spec.get('operation','interpret')
    out={'schema_version':1,'operation':operation,'vertices':spec['vertices'],
         'coefficient_field':'F2','reference_class_count':len(classes)}
    if operation=='interpret':out['classes']=[g.interpret(a,h,sources) for h in classes]
    elif operation=='register':out['classes']=[g.register(a,h,g.mask(spec['target']['edges'])) for h in classes]
    elif operation=='recover':
        target=g.mask(spec['target']['edges'])
        d=g.mask(spec['allowed_deletions']) if 'allowed_deletions' in spec else target&~a
        l=g.mask(spec['allowed_additions']) if 'allowed_additions' in spec else a&~target
        if d&~(target&~a) or l&~(a&~target):raise ValueError('Edit domain must delete target-only edges and add missing reference edges')
        objectives=set(spec.get('objectives',['class','core','regional','joint']))
        if not objectives<={'class','core','regional','joint'} or not objectives:raise ValueError('Unknown objective')
        if 'joint' in objectives and not sources:raise ValueError('Joint recovery needs labelled reference sources')
        out['recovery']=g.recover(a,classes,target,sources,d,l,objectives,int(spec.get('max_candidates',262144)))
    else:raise ValueError('Operation must be interpret, register or recover')
    return out

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input',type=Path);parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    if args.output and args.output.exists():parser.error('Output already exists; choose a new path')
    start=time.perf_counter();tracemalloc.start()
    try:
        out=execute(json.loads(args.input.read_text(encoding='utf-8')))
        out['status']='passed'
    except (ValueError,KeyError,TypeError) as ex:
        out={'status':'invalid_or_out_of_scope','error':str(ex)}
    _,peak=tracemalloc.get_traced_memory();tracemalloc.stop()
    out['resources']={'elapsed_seconds':time.perf_counter()-start,'tracemalloc_peak_bytes':peak,
                      'memory_scope':'Python allocations, not total process RSS'}
    text=json.dumps(out,ensure_ascii=False,indent=2)+'\n'
    if args.output:args.output.write_text(text,encoding='utf-8')
    else:print(text,end='')
    if out['status']!='passed':raise SystemExit(2)

if __name__=='__main__':main()
