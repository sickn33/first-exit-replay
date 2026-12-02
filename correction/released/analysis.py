"""Compute the design study, empirical negative controls, extended guards, and an independent ODE audit."""
import csv
from collections import Counter
from decimal import Decimal as D, ROUND_CEILING
from fractions import Fraction as Q
import json
import math
from pathlib import Path
import numpy as np
from transfer import checks, transfer

ROOT=Path(__file__).resolve().parent
DATA=ROOT/"data"
RESULTS=ROOT/"results"


def vehicle(r):
    # A twofold increase in all masses and thrust leaves both accelerations
    # invariant and represents the historical half-kilogram masses exactly.
    thrust={"HERMeS":600,"NEXT-C":236}[r["engine"]]*int(r["N"])
    wet=2*D(r["m0_kg"]);dry=2*D(r["dry_kg"])
    assert int(wet)==wet and int(dry)==dry
    return [2*thrust,int(wet),int(dry),int(D(r["Isp_s"]))]


def compare_case(ref,design):
    T,W,Dr,I=ref
    t,w,d,i=design
    k=i/I;h=(t/w)/(T/W);r=w/d
    cr=I*9.80665/1000;cb=i*9.80665/1000
    qstar=math.log(1/h)/(1/cb-1/cr)
    return dict(reference_budget_km_s=cr*math.log(W/Dr),source_budget_km_s=cb*math.log(w/d),
          initial_ratio=h,end_ratio=h*r**(1-k),crossing_km_s=qstar)


def ode_audit(bank):
    # Integrate the reference fuel consumption required by a full-throttle
    # design burn on normalized burn time [0,1], without logs or exponentiation.
    a,b=[np.array([row[key] for row in bank],dtype=float).T for key in ("ref","design")]
    h=b[0]*a[1]/(a[0]*b[1]);k=b[3]/a[3];used=1-b[2]/b[1]
    m=np.ones(len(bank));peak=h.copy();steps=2048
    def rhs(t,mass):return -k*used*mass/(1-t*used)
    dt=1/steps
    for j in range(steps):
        t=j*dt
        k1=rhs(t,m);k2=rhs(t+dt/2,m+dt*k1/2);k3=rhs(t+dt/2,m+dt*k2/2);k4=rhs(t+dt,m+dt*k3)
        m=m+dt/6*(k1+2*k2+2*k3+k4)
        peak=np.maximum(peak,h*m/(1-(t+dt)*used))
    # Tolerance is only for this independent floating-point audit at equalities.
    eps=1e-10
    predicted=(m>=a[2]/a[1]-eps)&(peak<=1+eps)&np.array([r["target"]>r["bound"] for r in bank])
    mismatches=np.flatnonzero(predicted != [row["expected"] for row in bank])
    if len(mismatches): raise ArithmeticError(mismatches.tolist())
    return dict(rk4_steps=steps,relative_tolerance_for_comparisons=eps,mismatches=len(mismatches),
         max_mass_fraction_difference=float(np.max(np.abs(m-(1-used)**k))))


def extended_guards_audit():
    # Exact rational checks for throttle floors (u_min) and availability ratios (psi_B/psi_A).
    ref_base = (2000, 3000, 1500, 3000)
    des_low_isp = (1000, 2000, 1200, 2000)   # k=2/3 < 1: ratio increases with q
    des_high_isp = (1200, 2000, 1200, 4000)  # k=4/3 > 1: ratio decreases with q
    assert transfer(ref_base, des_low_isp, 1000, 1200)
    assert transfer(ref_base, des_high_isp, 1000, 1200)
    # Continuous floor on design fails when ref has nonzero floor.
    assert not transfer(ref_base, des_low_isp, 1000, 1200, umin_ref=(1, 4), umin_design=(0, 1))
    # k < 1: minimum u_A occurs at q=0 (h * u_min,B = 3/4 * u_min,B).
    assert transfer(ref_base, des_low_isp, 1000, 1200, umin_ref=(1, 2), umin_design=(2, 3))
    assert not transfer(ref_base, des_low_isp, 1000, 1200, umin_ref=(1, 2), umin_design=(1, 2))
    # k > 1: minimum u_A occurs at q=D_B (h * (5/3)^(-1/3) * u_min,B).
    # h = (1200/2000)/(2000/3000) = 9/10; at q=D_B: (9/10)*(3/5)^(1/3) ~ 0.7591 < 4/5.
    assert not transfer(ref_base, des_high_isp, 1000, 1200, umin_ref=(4, 5), umin_design=(1, 1))
    assert transfer(ref_base, des_high_isp, 1000, 1200, umin_ref=(3, 4), umin_design=(1, 1))
    # Time-varying availability: psi_A in [17/20, 1], psi_B = 1 => rho_sup = 20/17, rho_inf = 1.
    # For des_high_isp (h = 9/10), h * rho_sup = 18/17 > 1 => fails initial ceiling.
    assert not transfer(ref_base, des_high_isp, 1000, 1200, avail_ratio=(20, 17), avail_ratio_min=(1, 1))
    # Increasing ref thrust to 2200 gives h = 9/11, h * rho_sup = 180/187 <= 1 => passes.
    ref_derated = (2200, 3000, 1500, 3000)
    assert transfer(ref_derated, des_high_isp, 1000, 1200, avail_ratio=(20, 17), avail_ratio_min=(1, 1))
    # Floor check must use rho_inf, not rho_sup: h = 9/11 ~ 0.81818; at q=D_B with k=4/3:
    # u_A_min(q=D_B) = (9/11)*(3/5)^(1/3) ~ 0.6901 < 3/4, whereas multiplying by 20/17 would falsely pass!
    assert not transfer(
        ref_derated, des_high_isp, 1000, 1200,
        umin_ref=(3, 4), umin_design=(1, 1), avail_ratio=(20, 17), avail_ratio_min=(1, 1),
    )
    # Universal cislunar receiver thrust threshold (up to D_B, not partial 830 kg burn):
    # B=(400 mN, 1000, 680, 1800), A=(T_A, 1200, 900, 3500) => k=18/35 < 1.
    # Universal ceiling requires T_A >= 400*(1200/1000)*(1000/680)^(17/35) ~ 578.89 mN;
    # with 15% derating (rho_sup=20/17): T_A >= 681.04 mN (vs partial-burn replay 525.48 / 618.21 mN).
    cislunar_b = (400, 1000, 680, 1800)
    assert not transfer((578, 1200, 900, 3500), cislunar_b, 100, 200)
    assert transfer((579, 1200, 900, 3500), cislunar_b, 100, 200)
    assert not transfer((681, 1200, 900, 3500), cislunar_b, 100, 200, avail_ratio=(20, 17), avail_ratio_min=(1, 1))
    assert transfer((682, 1200, 900, 3500), cislunar_b, 100, 200, avail_ratio=(20, 17), avail_ratio_min=(1, 1))
    return dict(
        verified_cases=11,
        cislunar_universal_min_thrust_mN=579,
        cislunar_universal_derated_min_thrust_mN=682,
    )


def study():
    rows={int(r["case_index"]):r for r in csv.DictReader((DATA/"campaign.csv").open())}
    bounds=json.loads((DATA/"campaign_bounds.json").read_text())
    refs={int(r["case"]):r["bound_mm_s"] for r in json.loads((RESULTS/"outer_proofs.json").read_text())}
    refs[319]=json.loads((RESULTS/"reference_proof.json").read_text())["speed_upper_mm_s"]
    assert len(refs)==9 and all(refs[int(i)]==int((D(str(b["upper"]))*1000000).to_integral_value(rounding=ROUND_CEILING)) for i,b in bounds.items())
    pairs=[];witnesses=[(i,r) for i,r in rows.items() if r["classification"]=="verified_PMP"]
    counts=Counter()
    for i,bound in sorted(refs.items()):
        for j,w in witnesses:
            target=int(D(w["target_vinf_km_s"])*1000000)
            a,b=vehicle(rows[i]),vehicle(w);g=checks(a,b,bound,target)
            pairs.append(dict(reference=i,witness=j,ref=a,design=b,bound=bound,target=target,
                              budget_only=g["budget"] and g["target"],
                              wet_and_budget=g["target"] and g["initial"] and g["budget"],
                              endpoint_rule=all(g.values())))
            if g["target"]:
                counts["above_bound"]+=1;counts["budget_only"]+=g["budget"]
                counts["wet_and_budget"]+=g["budget"] and g["initial"]
                counts["endpoint_rule"]+=all(g.values())
    assert list((p["reference"],p["witness"]) for p in pairs if p["wet_and_budget"])==[(309,179)]
    assert counts["endpoint_rule"]==0
    (RESULTS/"archive_pairs.json").write_text(json.dumps(pairs,separators=(",",":"))+"\n")
    leave_one_out={}
    for idx,r in rows.items():
        if idx<160:continue
        others=[]
        for source,limit in refs.items():
            if vehicle(rows[source])==vehicle(r):continue
            if all(checks(vehicle(rows[source]),vehicle(r),limit,int(D(r["target_vinf_km_s"])*1000000)).values()):
                others.append(source)
        if others:leave_one_out[str(idx)]=sorted(others)
    assert set(leave_one_out)=={"168","169"}
    anchors=compare_case(vehicle(rows[309]),vehicle(rows[179]))
    sizing=[]
    for i in [309,319]:
        ref=rows[i]
        for j,r in witnesses:
            if r["target_vinf_km_s"]!="1.738":continue
            w=float(r["m0_kg"]);W=float(ref["m0_kg"]);k=float(r["Isp_s"])/float(ref["Isp_s"])
            frac=1-float(r["propellant_kg"])/w
            tB=float(r["N"])*(.6 if r["engine"]=="HERMeS" else .236)
            peak=tB*W/w*max(1,frac**(k-1))
            sizing.append(dict(receiver=i,candidate=j,peak_thrust_N=peak,
                   final_mass_margin_kg=W*frac**k-float(ref["dry_kg"])))
    with (RESULTS/"sizing.csv").open("w") as f:
        writer=csv.DictWriter(f,fieldnames=sizing[0].keys());writer.writeheader();writer.writerows(sizing)
    bank=json.loads((DATA/"test_bank.json").read_text())
    panels={}
    for panel in sorted({row["panel"] for row in bank}):
        subset=[r for r in bank if r["panel"]==panel]
        panels[panel]=dict(n=len(subset),supported=sum(r["expected"] for r in subset))
    design=[r for r in bank if r["panel"]=="design_map"]
    bydry={}
    for dry in sorted({r["design"][2] for r in design}):
        sub=[r for r in design if r["design"][2]==dry]
        bydry[dry]=dict(n=len(sub),supported=sum(r["expected"] for r in sub),
              unsupported_by_wet_and_budget=sum(not v["expected"] and v["guards"]["budget"] and v["guards"]["initial"] for v in sub))
    # Robust independent box: 1<r_B<=1.5, .8<=k<=1.1 and 0<h<=.92.
    assert Q(3,2)**11 < Q(3228,2028)**10 and Q(92,100)**5 * Q(3,2)<1
    ext_audit = extended_guards_audit()
    return dict(archive_pair_count=len(pairs),counts=dict(counts),leave_one_hardware_out=leave_one_out,physical_counterexample=anchors,
                size_candidates=sizing,panels=panels,design_map=bydry,ode_audit=ode_audit(bank),
                extended_guards_audit=ext_audit,
                robust_box=dict(max_rB=1.5,min_k=.8,max_k=1.1,max_h=.92,
                 max_budget_ratio=1.1*math.log(1.5)/math.log(3228/2028),max_required_fraction=.92*1.5**.2))


if __name__=="__main__":
    result=study()
    (RESULTS/"study.json").write_text(json.dumps(result,indent=2)+"\n")
    print(result["counts"],result["panels"],result["design_map"],result["physical_counterexample"],result["robust_box"],result["extended_guards_audit"])
