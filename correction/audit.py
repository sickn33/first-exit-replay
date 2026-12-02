"""Recompute the claim inventory and all hardware predicates from versioned inputs."""
import csv
from collections import Counter
from decimal import Decimal
import hashlib
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parent
RELEASE=ROOT/"released"
FLIGHT=ROOT.parent
sys.path.insert(0,str(RELEASE))
from analysis import vehicle
from transfer import checks


def load(path):
    return json.loads(path.read_text())


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_csv(name, rows):
    with (ROOT/"results"/name).open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def audit():
    with (RELEASE/"campaign.csv").open() as f:
        cases={int(row["case_index"]):row for row in csv.DictReader(f)}
    positive={i:r for i,r in cases.items() if r["classification"]=="verified_PMP"}
    records=FLIGHT/"results"
    ext=load(records/"transition-extension.json")
    fit=load(records/"interior318.json")
    corrected={179:(ext,ext["base_sha256"]),318:(fit["ref"],fit["ref"]["input_sha256"])}
    changes={}
    for i,(ref,sha) in corrected.items():
        path=FLIGHT/"inputs"/f"interior{i}.mat"
        assert sha==digest(path)
        row=ref["rows"][0]
        events=row["native_outward_events"]
        assert len(events)==1 and row["earth_inward_events"]==[] and row["apex"]["inward_m"]>0
        event=events[0]
        case=cases[i]
        target=float(case["target_vinf_km_s"])**2
        margin=event["mass_kg"]-float(case["dry_kg"])
        assert abs(event["c3_km2_s2"]-target)<1e-6 and margin>0 and event["radial_km_s"]>0
        nominal=load(records/("transition-mpfr.json" if i==179 else "transition-318.json"))
        assert digest(FLIGHT/"inputs"/f"case{i}.mat")==nominal["input_sha256"]
        early=nominal["rows"][0]["native_outward_events"][0]
        assert early["days"]<event["days"] and early["c3_km2_s2"]<0
        changes[i]=dict(nominal_sha256=nominal["input_sha256"],corrected_base_sha256=sha,
                        terminal_hold_rad=ext["extension_rad"] if i==179 else 0,
                        original_crossing=early,corrected_crossing=event,apogee_clearance_m=row["apex"]["inward_m"],
                        dry_margin_kg=margin)
    assert len(cases)==320 and len(positive)==137
    inventory=[]
    for i,case in positive.items():
        cls=case["verification_class"]
        if i in changes: assert cls=="original_normal_PMP_with_zero_orbital_primer"
        inventory.append(dict(case=i,v1_class=cls,positive_evidence="replacement, first exit replayed" if i in changes else "inherited v1.0.0",
                              pmp_for_current_witness="unverified" if i in changes else "inherited v1.0.0"))
    write_csv("positive_inventory.csv",inventory)
    refs={v["case"]:v["bound_mm_s"] for v in load(RELEASE/"outer_proofs.json")}
    refs[319]=load(RELEASE/"reference_proof.json")["speed_upper_mm_s"]
    pairs=[];above=0
    for i,bound in sorted(refs.items()):
        for j,w in positive.items():
            a,b=vehicle(cases[i]),vehicle(w)
            target=int(Decimal(w["target_vinf_km_s"])*1000000)
            g=checks(a,b,bound,target)
            above+=int(g["target"])
            pairs.append(dict(reference=i,witness=j,ref=a,design=b,bound=bound,target=target,
                              budget_only=g["target"] and g["budget"],
                              wet_and_budget=g["target"] and g["initial"] and g["budget"],endpoint_rule=all(g.values())))
    assert pairs==load(RELEASE/"archive_pairs.json")
    sizing=[]
    for i in [309,319]:
        rec=cases[i]
        for j,r in positive.items():
            if Decimal(r["target_vinf_km_s"])!=Decimal("1.738"):continue
            wet=float(r["m0_kg"])
            mfinal=changes[j]["corrected_crossing"]["mass_kg"] if j in changes else wet-float(r["propellant_kg"])
            f=mfinal/wet
            k=float(r["Isp_s"])/float(rec["Isp_s"])
            w=float(rec["m0_kg"])
            sizing.append(dict(receiver=i,candidate=j,peak_thrust_N=float(r["thrust_N"])*w/wet*max(1,f**(k-1)),
                               dry_margin_kg=w*f**k-float(rec["dry_kg"])))
    write_csv("corrected_sizing.csv",sizing)
    with (RELEASE/"sizing.csv").open() as stream:
        old={(int(r["receiver"]),int(r["candidate"])):r for r in csv.DictReader(stream)}
    assert len(sizing)==len(old)==14
    for r in sizing:
        if r["candidate"]!=179:
            assert abs(float(old[r["receiver"],r["candidate"]]["peak_thrust_N"])-r["peak_thrust_N"])<1e-12
    for i,r in zip((309,319),ext["receivers"],strict=True):
        best=min((q for q in sizing if q["receiver"]==i),key=lambda q:q["peak_thrust_N"])
        assert best["candidate"]==179 and abs(best["peak_thrust_N"]-r["peak_required_N"])<1e-12
        assert abs(best["dry_margin_kg"]-r["dry_margin_kg"])<1e-9
    return dict(campaign_sha256=digest(RELEASE/"campaign.csv"),subset_counts=dict(Counter(r["v1_class"] for r in inventory)),
                historical_rows=len(inventory)-len(changes),replayed_replacements=changes,
                pair_count=len(pairs),pairs_with_a_changed_witness=sum(p["witness"] in changes for p in pairs),
                targets_above_bound=above,counts={k:sum(r[k] for r in pairs) for k in ("budget_only","wet_and_budget","endpoint_rule")},
                wet_and_budget_pairs=[[r["reference"],r["witness"]] for r in pairs if r["wet_and_budget"]])

if __name__=="__main__":
    result=audit()
    (ROOT/"results/audit.json").write_text(json.dumps(result,indent=2)+"\n")
    print(result["pair_count"],result["counts"],result["wet_and_budget_pairs"])
