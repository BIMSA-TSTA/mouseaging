"""Recalculate Table S6.8 and replay the archived whole-animal allocations."""
import argparse
import csv
from fractions import Fraction
import json
from pathlib import Path
import subprocess
import sys

from reproduce import r_executable

ROOT = Path(__file__).resolve().parents[2]
INPUT = ROOT / "research/allocation_and_structure/inference"
sys.path.insert(0, str(INPUT.parent))
from common import profile, source_groups

def rows(name):
    with (INPUT/name).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))

def check():
    fits=source_groups(ROOT/"research/source_ensemble/PANEL_FITS.json")
    samples=rows("ALLOCATION_TOPOLOGY_PROFILES.csv")
    tests=rows("AGE_TOPOLOGY_TESTS.csv")
    pvalues=[]
    for row in tests:
        pair,metric=row["pair"],row["metric"]
        module,early,late=pair.split("_")
        direction=-1 if row["alternative"]=="EA>OA" else 1
        observed=direction*(profile(fits[module,late])[metric]-profile(fits[module,early])[metric])
        selected={int(r["allocation"]):Fraction(r[metric]) for r in samples if r["pair"]==pair}
        assert set(selected)==set(range(1,200)) and observed==Fraction(row["observed_exact"])
        count=sum(direction*v>=observed for v in selected.values())
        p=Fraction(1+count,len(selected)+1)
        assert count==int(row["exceedances"]) and p==Fraction(row["p"])
        pvalues.append(p)
    running=Fraction()
    for rank,i in enumerate(sorted(range(len(tests)),key=pvalues.__getitem__)):
        running=max(running,(len(tests)-rank)*pvalues[i])
        assert min(1,running)==Fraction(tests[i]["Holm3"])
    print(json.dumps(tests, indent=2))

def run_refits(pair,first,last):
    if not 1<=first<=last<=199:
        raise ValueError("Select an inclusive allocation range between 1 and 199.")
    out=ROOT/"computational/results/allocation_replay"
    subprocess.run([r_executable(),"--vanilla",str(Path(__file__).with_name("refit_allocations.R")),
                    str(ROOT),str(out),pair,str(first),str(last)],check=True)
    design=json.loads((INPUT/"ALLOCATIONS.json").read_text("utf-8-sig"))[pair]
    saved={int(r["allocation"]):r for r in rows("ALLOCATION_TOPOLOGY_PROFILES.csv") if r["pair"]==pair}
    def sequence(v):
        return v if isinstance(v,list) else [v]
    for i in range(first,last+1):
        result=json.loads((out/pair/f"allocation_{i:03d}.json").read_text("utf-8-sig"))
        assert result["complete"] and result["ids"]==design["ids"] and result["labels"]==design["allocations"][i-1]
        assert len(result["fits"])==30
        profiles=[]
        for g,age in enumerate(design["ages"]):
            group={s for s,label in zip(result["ids"],result["labels"]) if label==g}
            graphs={}
            for fit in result["fits"]:
                if fit["assigned_age"]==age:
                    omitted=fit["omitted"]
                    assert set(fit["subject_ids"])==group-{omitted}
                    graphs[omitted]=sum(1<<e for e in sequence(fit["edge_indices"]))
            assert set(graphs)==group and len(group)==15
            profiles.append(profile(graphs))
        for metric in profiles[0]:
            assert profiles[1][metric]-profiles[0][metric]==Fraction(saved[i][metric]),(pair,i,metric)
    print(f"{pair}: verified allocations {first} through {last} against all five saved contrasts.")

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    sub=parser.add_subparsers(dest="action",required=True)
    sub.add_parser("check")
    replay=sub.add_parser("refit")
    replay.add_argument("pair",choices=["C08_EA_OA","C12_MA_OA"])
    replay.add_argument("first",type=int)
    replay.add_argument("last",type=int)
    args=parser.parse_args()
    if args.action=="check":
        check()
    else:
        run_refits(args.pair,args.first,args.last)
