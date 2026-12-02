"""Move the grazing passage inside the SOI with four steering-angle offsets and free terminal longitude.
Fit on a suffix cached before any changed control. Check the fitted command
by full, no-reset propagation at three angular steps.
"""
from pathlib import Path
import json
import math
import numpy as np
from scipy.integrate._ivp.rk import DOP853
from scipy.io import loadmat, savemat
from replay import kernel, run, HERE, ROOT

WINDOWS=[(5550,5618),(5626,5640),(5645,5670),(5680,5701)]
CONTACT=5625
CLEARANCE_KM=5.0
SCALAR=lambda d,k:float(d[k].item())


def rotate(d,params):
    out=dict(d)
    original_r,original_t=d["cr"],d["ct"]
    radial=original_r.copy();transverse=original_t.copy()
    for (lo,hi),angle in zip(WINDOWS,params):
        c,s=math.cos(angle),math.sin(angle)
        radial[:,lo:hi]=c*original_r[:,lo:hi]-s*original_t[:,lo:hi]
        transverse[:,lo:hi]=s*original_r[:,lo:hi]+c*original_t[:,lo:hi]
    theta=d["theta"].copy()
    theta[0,-1]+=params[-1]
    out.update(cr=radial,ct=transverse,theta=theta)
    return out


def propagate_source(fn,d,step,first=0,state=(1.,0.,0.,1.,0.)):
    arr=lambda x:np.ascontiguousarray(x,dtype=np.float64)
    th=d["theta"].ravel()[first:]
    out=np.empty((len(th),5))
    ret=fn(len(th)-1,len(d["cr"]),arr(th),arr(d["cr"][:,first:].T),arr(d["ct"][:,first:].T),
       arr(d["mode"].ravel()[first:]),SCALAR(d,"A"),SCALAR(d,"c"),step,1.,0.,0.,
       arr(DOP853.C),arr(DOP853.B),arr(DOP853.A),out,arr(state))
    if ret: raise ArithmeticError(ret)
    p,ex,ey,m,t=out.T;co=np.cos(th);si=np.sin(th);w=1+ex*co+ey*si;r=p/w
    vt=w/np.sqrt(p);vr=(ex*si-ey*co)/np.sqrt(p)
    cart=np.array([r*co,r*si,vr*co-vt*si,vr*si+vt*co,m,t])
    return out,cart


def fit():
    d=loadmat(HERE/"case179.mat")
    L,V,t0,R=[SCALAR(d,k) for k in ("L0","V0","t0","R")]
    t_target=d["expected"][5,-1]
    with kernel() as fn:
        untouched,_=propagate_source(fn,d,.002)
        first=WINDOWS[0][0]
        def residual(v):
            _,y=propagate_source(fn,rotate(d,v),.002,first,untouched[first])
            r=np.hypot(y[0],y[1])
            e=(y[2,-1]**2+y[3,-1]**2-2/r[-1])*V**2
            return np.array([(r[CONTACT-first]-R)*L+CLEARANCE_KM,(r[-1]-R)*L,
                             (e-1.738**2)*100000,(y[5,-1]-t_target)*t0])
        # Flight time is free in this problem. Fixing it at the old constrained
        # extremal is unnecessary and was ill-conditioned for the selected arcs.
        # Three equality constraints determine a minimum-step steering update.
        def target(v):
            return residual(v)[:3]
        def jac(v):
            eps=1e-6
            return np.array([(target(v+b*eps)-target(v-b*eps))/(2*eps) for b in np.eye(5)]).T
        vector=np.zeros(5)
        for iterations in range(12):
            error=target(vector)
            if np.max(np.abs(error))<2e-5:break
            update=np.linalg.lstsq(jac(vector),-error,rcond=None)[0]
            for scale in (1.,.5,.25,.125,.0625,.03125,.015625):
                if np.linalg.norm(target(vector+scale*update))<np.linalg.norm(error):
                    vector+=scale*update
                    break
            else:
                raise ArithmeticError("no descent in the steering fit")
        err=residual(vector)
        if np.max(np.abs(err[:3]))>1e-4:raise ArithmeticError(err)
        new=rotate(d,vector)
        _,ref=propagate_source(fn,new,.001)
        new["expected"]=ref
        dst=HERE/"interior179.mat"
        savemat(dst,{k:v for k,v in new.items() if not k.startswith("_")},do_compression=True)
        # Here the new source is the cross-implementation state comparator. The
        # original scalar physical targets remain in force.
        replays=[run(fn,new,name,step) for name in ("source_179","receiver_7","receiver_8")
                 for step in (.005,.002,.001)]
    report=dict(fit_step=.002,windows_zero_based_half_open=WINDOWS,angles_rad=vector[:4].tolist(),terminal_longitude_increment_rad=vector[-1],
                original_contact_node=CONTACT,requested_clearance_km=CLEARANCE_KM,
                fit_residual_scaled=err.tolist(),newton_checks=iterations+1,
                no_reset_runs=replays)
    (ROOT/"results/interior_fit.json").write_text(json.dumps(report,indent=2)+"\n")
    print(vector,err,flush=True)


if __name__=="__main__":fit()
