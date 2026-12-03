"""Uniform labelled simple digraphs with exact named in/out degrees.

Count completions of a row of a zero-diagonal binary adjacency matrix.
Integer completion counts give exact uniform sampling, without switch chains.
Optional overlap is imposed by rejection after this uniform draw. JointFibre
counts overlap and reciprocity directly. Small fibres are enumerated in full.
"""
from functools import lru_cache
from itertools import combinations
import time

N=10
E=[(u,v) for u in range(N) for v in range(N) if u!=v]
EI={e:j for j,e in enumerate(E)}

def signature(g):
    out=[0]*N; inc=[0]*N; mutual=0
    for j,(u,v) in enumerate(E):
        if g>>j&1:
            out[u]+=1; inc[v]+=1
            if u<v and g>>EI[v,u]&1:mutual+=1
    return tuple(out),tuple(inc),mutual

class DegreeFibre:
    def __init__(self,g,max_states=2000000):
        self.out,self.inc,self.mutual=signature(g)
        self.order=tuple(sorted(range(N),key=lambda u:(min(self.out[u],9-self.out[u]),-self.out[u],u)))
        self.max_states=max_states;self.states=0
        self.remaining_capacity=[]
        for i in range(N+1):
            self.remaining_capacity.append(tuple(sum(u!=v and self.out[u]>0 for u in self.order[i:]) for v in range(N)))
        self.rowtot=tuple(sum(self.out[u] for u in self.order[i:]) for i in range(N+1))

    def choices(self,i,col):
        u=self.order[i];k=self.out[u]
        possible=[v for v in range(N) if v!=u and col[v]>0]
        cap=self.remaining_capacity[i+1]
        forced=[v for v in possible if col[v]>cap[v]]
        if any(col[v]>cap[v]+(v!=u) for v in range(N)):return
        optional=[v for v in possible if v not in forced]
        if k<len(forced) or k>len(possible):return
        for ss in combinations(optional,k-len(forced)):
            cols=list(col);bits=0
            for v in [*forced,*ss]:cols[v]-=1;bits|=1<<EI[u,v]
            yield bits,tuple(cols)

    @lru_cache(None)
    def count(self,i=0,col=None):
        if col is None:col=self.inc
        self.states+=1
        if self.states>self.max_states:raise RuntimeError('degree count state cap')
        if i==N:return int(not any(col))
        if sum(col)!=self.rowtot[i] or any(x<0 or x>cap for x,cap in zip(col,self.remaining_capacity[i])):return 0
        return sum(self.count(i+1,nxt) for _,nxt in self.choices(i,col))

    def sample(self,rng):
        i=0;cols=self.inc;g=0
        while i<N:
            total=self.count(i,cols);pick=rng.randrange(total)
            for bits,nxt in self.choices(i,cols):
                n=self.count(i+1,nxt)
                if pick<n:g|=bits;cols=nxt;break
                pick-=n
            else:raise AssertionError('sample completion')
            i+=1
        return g

    def enumerate(self):
        def visit(i,cols,g):
            if i==N:
                if not any(cols):yield g
                return
            for bits,nxt in self.choices(i,cols):
                if self.count(i+1,nxt):yield from visit(i+1,nxt,g|bits)
        yield from visit(0,self.inc,0)


class JointFibre(DegreeFibre):
    """Exact row DP also imposing old-edge overlap and mutual dyad count.

Reciprocal degrees are bounded by min(in,out). The observed high-reciprocity
cases have only one or two units of slack, so enumerate reciprocal degree
vectors and count their directed completions. Each graph belongs to exactly
one such vector; its completion count supplies its sampling weight.
"""
    def __init__(self,g,a,max_states=2000000):
        super().__init__(g,max_states);self.a=a;self.overlap=(g&a).bit_count()
        self.row_a=[sum(1<<v for v in range(N) if v!=u and a>>EI[u,v]&1) for u in range(N)]
        self.future=[sum(1<<v for v in self.order[i:]) for i in range(N+1)]
        upper=tuple(min(x,y) for x,y in zip(self.out,self.inc));slack=sum(upper)-2*self.mutual
        self.bvectors=[]
        def alloc(i,left,b):
            if i==N:
                if left==0:self.bvectors.append(tuple(b))
                return
            for d in range(min(left,upper[i])+1):alloc(i+1,left-d,b+[upper[i]-d])
        alloc(0,slack,[])

    def transitions(self,i,col,pending,b,overlap):
        u=self.order[i];future=self.future[i+1]
        for bits,nxt in self.choices(i,col):
            vs=[v for v in range(N) if v!=u and bits>>EI[u,v]&1]
            delta=sum(bool(self.a>>EI[u,v]&1) for v in vs)
            if delta>overlap:continue
            nb=list(b);np=list(pending);valid=True
            for v in vs:
                if pending[u]>>v&1:
                    nb[u]-=1;nb[v]-=1
                    if nb[u]<0 or nb[v]<0:valid=False;break
                elif future>>v&1:np[v]|=1<<u
            if not valid:continue
            np[u]=0
            # Remaining reciprocal demand of a completed row can only be
            # closed by a future outgoing row containing that column.
            for v in range(N):
                if nb[v]<0:valid=False;break
                if not future>>v&1:
                    capacity=sum(bool(np[w]>>v&1) and self.out[w]>0 for w in self.order[i+1:])
                    if nb[v]>min(nxt[v],capacity):valid=False;break
                else:
                    if nb[v]>min(self.out[v],nxt[v]+np[v].bit_count()):valid=False;break
            if not valid:continue
            # Any remaining old-edge overlap is at most remaining row/column
            # capacity on those coordinates.
            if overlap-delta>sum(min(self.out[w],sum(bool(self.a>>EI[w,v]&1) and nxt[v]>0 for v in range(N) if v!=w)) for w in self.order[i+1:]):continue
            yield bits,nxt,tuple(np),tuple(nb),overlap-delta

    @lru_cache(None)
    def joint_count(self,i,col,pending,b,overlap):
        self.states+=1
        if self.states>self.max_states:raise RuntimeError('joint degree count state cap')
        if i==N:return int(not any(col) and not any(b) and overlap==0)
        return sum(self.joint_count(i+1,nc,np,nb,no) for _,nc,np,nb,no in self.transitions(i,col,pending,b,overlap))

    def total(self):
        self.weights=[self.joint_count(0,self.inc,(0,)*N,b,self.overlap) for b in self.bvectors]
        self.population=sum(self.weights)
        assert self.population>0
        return self.population

    def sample(self,rng):
        if not hasattr(self,'weights'):self.total()
        pick=rng.randrange(self.population)
        for b,n in zip(self.bvectors,self.weights):
            if pick<n:break
            pick-=n
        i=0;cols=self.inc;pending=(0,)*N;g=0;overlap=self.overlap
        while i<N:
            pick=rng.randrange(self.joint_count(i,cols,pending,b,overlap))
            for bits,nc,np,nb,no in self.transitions(i,cols,pending,b,overlap):
                n=self.joint_count(i+1,nc,np,nb,no)
                if pick<n:g|=bits;cols,pending,b,overlap=nc,np,nb,no;break
                pick-=n
            else:raise AssertionError('joint sampling')
            i+=1
        return g

    def enumerate(self):
        def visit(i,col,pending,b,overlap,g):
            if i==N:
                if not any(col) and not any(b) and overlap==0:yield g
                return
            for bits,nc,np,nb,no in self.transitions(i,col,pending,b,overlap):
                if self.joint_count(i+1,nc,np,nb,no):yield from visit(i+1,nc,np,nb,no,g|bits)
        for b,n in zip(self.bvectors,self.weights):
            if n:yield from visit(0,self.inc,(0,)*N,b,self.overlap,0)

