"""Verify the source-pair lifetime, matched C12 graphs and regional comparisons."""
import csv
from functools import reduce
import json
from operator import and_, or_
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"research/structural_controls"))
from fast_endpoint import E, boundary_basis, contains, repair

def load(name):
    return json.loads((ROOT/name).read_text("utf-8-sig"))

def all_reps(h,g):
    values=[h]
    for b in boundary_basis(g).values():
        values += [z^b for z in values]
    return values

def mask(v):
    return int(v,16)

def verify_lifetimes():
    case=load("evidence/C12_LIFECYCLE.json")
    fits=load("research/source_ensemble/PANEL_FITS.json")
    graphs={r["omitted"][0]:sum(1<<j for j in r["edge_indices"]) for r in fits
            if r["module"]==["C12"] and r["age"]==["EA"]}
    assert len(graphs)==15 and set(graphs)==set(case["source_order"])
    def aggregate(m):
        return sum(1<<i for i in range(90) if sum((g>>i)&1 for g in graphs.values())>=m)
    birth,death=aggregate(3),aggregate(1)
    reps=all_reps(mask(case["reference_cycle"]["hex"]),birth)
    for r in case["region_results"]:
        vertices=r["region_mask"]
        edges=sum(1<<k for k,(u,v) in enumerate(E) if (vertices>>u)&(vertices>>v)&1)
        found={}
        for entry in r["all_coalitions"]:
            names=tuple(entry["source_labels"])
            g=reduce(or_,(graphs[s] for s in names),0)&edges
            qb,qd=g&birth,g&death
            assert qb==mask(entry["Q_birth"]) and qd==mask(entry["Q_death"])
            carriers=[z for z in reps if z&~qb==0]
            assert bool(carriers)==entry["birth_feasible"]
            if carriers:
                basis=boundary_basis(qd)
                found[names]=any(contains(basis,z) for z in carriers)
        supplied={tuple(v["source_labels"]):not v["death_residue_nonzero"] for v in r["birth_feasible_pairs"]}
        assert found==supplied and len(found)==7 and sum(found.values())==2

def verify_matched():
    case=load("evidence/C12_MATCHED_STRUCTURE_WITNESS.json")
    reps=all_reps(mask(case["h"]),mask(case["A"]))
    states=case["all_graph_states"]
    assert len({v["G"] for v in states})==case["exact_fibre"]==482
    for v in states:
        result=repair(reps,mask(v["G"]))["rho"]
        assert (result is not None)==v["feasible"]
    assert sum(v["feasible"] for v in states)==case["feasible"]==140
    observed=case["observed"];matched=case["feasible_match"]
    assert repair(reps,mask(observed["G"]))["rho"] is None
    assert repair(reps,mask(matched["G"]))["rho"]==int(matched["rho"])==5

def verify_regions():
    def read(name):
        with (ROOT/name).open(encoding="utf-8-sig",newline="") as f:return list(csv.DictReader(f))
    changes=[reduce(and_,json.loads(v["reference_minima"]))!=reduce(and_,json.loads(v["target_minima"]))
             for v in read("research/regional_family_recovery/PANEL_FAMILIES.csv")]
    categories=[v["category"]!="equal" for v in read("research/regional_family_recovery/PANEL_FAMILIES.csv")]
    assert changes==categories and len(changes)==218 and sum(changes)==57
    rows=read("evidence/CROSS_K_SCALE_REGISTRATION.csv")
    outcome={(r["module"],r["comparison_mode"]):(r["status"],int(r["legal_lift_count"])) for r in rows if r["t"]=="14/15"}
    assert outcome=={("K28_g03","frozen"):("registered",1),("K28_g03","synchronous"):("union_filled",0),
                     ("K28_g12","frozen"):("registered",2),("K28_g12","synchronous"):("registered",2)}

if __name__=="__main__":
    verify_lifetimes()
    verify_matched()
    verify_regions()
    print("Verified C12 lifetimes on both region sets, 482 matched graphs, 218 regional intersections and the four registration-table entries.")
