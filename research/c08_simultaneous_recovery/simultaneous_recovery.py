"""Exact common-target recovery of every nonzero C08 reference class."""
from pathlib import Path
from itertools import combinations
import json, hashlib, sys, time
sys.dont_write_bytecode = True
HERE=Path(__file__).resolve().parent
RELEASE=HERE.parents[1]
sys.path.insert(0,str(RELEASE/'research/c08_single_target_recovery'))
import c08_exact_recovery as core

def solve(primary_id):
    started=time.monotonic()
    source=RELEASE/'research/comparison_panel/evidence_panel_results.json'
    data=json.loads(source.read_text())
    states=data['results'][primary_id-1:primary_id+2]
    prepared=[]
    for state in states:
        a,g,h=[int(state['summary'][key],16) for key in ['A','G','h']]
        reps=[int(x,16) for x in state['exhaustive_repair']['all_reference_representatives']]
        boundaries=core.algebra.boundary_basis(a)
        truth=[core.feasible(boundaries,h,s) for s in range(1024)]
        minima=[s for s in range(1024) if truth[s] and all(not truth[s^(1<<v)] for v in range(10) if s>>v&1)]
        maxima=[s for s in range(1024) if not truth[s] and all(truth[s|(1<<v)] for v in range(10) if not s>>v&1)]
        row={'row_id':state['summary']['row_id'],'A':hex(a),'G':hex(g),'h':hex(h),
             'all_reference_representatives':[hex(z) for z in reps],
             'missing_edges':[hex(1<<j) for j in range(90) if a&~g>>0 & (1<<j)],
             'reference_minima':minima,'reference_maximal_infeasible':maxima}
        prepared.append((row,core.precompute(row)))
    a,g,_,missing,additions,_,layers,_=prepared[0][1]
    editable=[1<<j for j in range(90) if g&~a&(1<<j)]
    eligible=bytearray(all(p[1][5][i] for p in prepared) for i in range(len(additions)))
    best=None; optima=[]; searches=[]
    for d in range(len(editable)+1):
        for chosen in combinations(editable,d):
            deletion=sum(chosen);blocked=bytearray(len(additions))
            exclusions=[];examined=[];counts={'absent':0,'excluded':0,'tested':0}
            for size,indices in enumerate(layers):
                if best is not None and size>best[1]:break
                for index in indices:
                    if not eligible[index]:
                        counts['absent']+=1;continue
                    if blocked[index]:
                        counts['excluded']+=1;continue
                    target=(g&~deletion)|additions[index]
                    bb=core.algebra.boundary_basis(target)
                    fail=False;classes=[]
                    for row,p in prepared:
                        reps=p[2];carriers=p[5][index];z=reps[(carriers&-carriers).bit_length()-1]
                        bad=next((1023^(1<<v) for v in range(10) if p[7]>>v&1
                                  if core.feasible(bb,z,1023^(1<<v))),None)
                        if bad is not None:
                            exclusions.append({'addition_index':index,'class_row':row['row_id'],'z':hex(z),'S':bad})
                            core.exclude_supersets(blocked,index,len(additions)-1)
                            counts['excluded']+=1;fail=True;break
                        classes.append((row,p,z,carriers))
                    if fail:continue
                    counts['tested']+=1;success=True
                    for row,p,z,carriers in classes:
                        images=set();remaining=carriers
                        while remaining:
                            bit=remaining&-remaining;remaining^=bit
                            images.add(core.algebra.reduce(p[2][bit.bit_length()-1],bb))
                        if len(images)!=1 or 0 in images:
                            success=False;break
                        if not all(core.feasible(bb,z,s) for s in row['reference_minima']):
                            success=False;break
                        if any(core.feasible(bb,z,s) for s in row['reference_maximal_infeasible']):
                            success=False;break
                    examined.append([index,success])
                    if success:
                        if best!=[d,size]:best=[d,size];optima=[]
                        optima.append({'D':hex(deletion),'L':hex(additions[index]),'T':hex(target),
                                       'deleted_edges':core.edge_names(deletion),'added_edges':core.edge_names(additions[index])})
                cap=size
            if best is not None:cap=min(cap,best[1])
            searches.append({'D':hex(deletion),'cap':cap,'counts':counts,'exclusions':exclusions,'examined':examined})
            print(json.dumps({'row':primary_id,'d':d,'D':hex(deletion),'best':best,'seconds':round(time.monotonic()-started,2)}),flush=True)
        if best is not None:break
    result={'primary_row':primary_id,'classes':[p[0] for p in prepared],
            'cost':best,'all_optima':optima,'searches':searches,
            'input_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),
            'producer_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    (HERE/f'SIMULTANEOUS_{primary_id}.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'row':primary_id,'cost':best,'all_optima':len(optima)}),flush=True)

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('--row',type=int,choices=[28,34],required=True)
    solve(parser.parse_args().row)

