"""Replay the stored case 179 steering in three independently integrated mass models.
Inputs are archived angular control coefficients and an initial circular orbit.
"""
import ctypes
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import numpy as np
from scipy.integrate._ivp.rk import DOP853
from scipy.io import loadmat

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
G0=9.80665
B=(1.2,2435.0,1235.0,3000)
MODELS={"source_179":B,"receiver_7":(1.822,3074.5,1874.5,4190),"receiver_8":(1.913,3228.,2028.,4190)}


def run(fn,d,name,step):
    th=d["theta"].ravel();mode=d["mode"].ravel();expected=d["expected"]
    scalar=lambda k:float(d[k].item())
    assert np.all(mode==1) and np.all(np.diff(th)>0)
    length,speed,t0,R=[scalar(k) for k in ("L0","V0","t0","R")]
    tB,wB,dB,iB=B
    T,W,dry,isp=MODELS[name]
    assert abs(scalar("A")-tB*t0**2/(1000*wB*length))<1e-15
    assert abs(scalar("c")-iB*G0/1000/speed)<1e-12
    assert scalar("m0")==wB and scalar("dry")==dB and abs(scalar("targetC3")-1.738**2)<1e-12
    A=T*t0**2/(1000*W*length);c=isp*G0/1000/speed
    initial=tB*W/(wB*T);burn_rate=tB*t0/(iB*G0*wB);exponent=iB/isp-1
    out=np.empty((len(th),5))
    arr=lambda v:np.ascontiguousarray(v,dtype=np.float64)
    code=fn(len(mode),len(d["cr"]),arr(th),arr(d["cr"].T),arr(d["ct"].T),arr(mode),
            A,c,step,initial,burn_rate,exponent,arr(DOP853.C),arr(DOP853.B),arr(DOP853.A),out,arr([1,0,0,1,0]))
    if code: raise ArithmeticError((name,step,code))
    p,ex,ey,m,clock=out.T
    co=np.cos(th);si=np.sin(th);w=1+ex*co+ey*si;r=p/w
    vr=(ex*si-ey*co)/np.sqrt(p);vt=w/np.sqrt(p)
    errors=dict(radius_km=float((r[-1]-R)*length),
      C3_km2_s2=float((vr[-1]**2+vt[-1]**2-2/r[-1])*speed**2-1.738**2),
      max_node_position_km=float(np.max(np.hypot(r*co-expected[0],r*si-expected[1]))*length),
      terminal_velocity_km_s=float(np.hypot((vr*co-vt*si-expected[2])[-1],(vr*si+vt*co-expected[3])[-1])*speed),
      time_s=float((clock[-1]-expected[5,-1])*t0),
      final_mass_error_kg=float(W*(m[-1]-expected[4,-1]**(iB/isp))))
    assert all(abs(v)<tol for v,tol in zip(errors.values(),[.1,1e-6,1,1e-5,1,.01]))
    margin=float(W*m[-1]-dry)
    assert margin>0 and vr[-1]>0 and r.max()*length<=R*length+.1 and r.min()*length>=6378.137-.001
    peak=float(initial*(1-burn_rate*clock[-1])**exponent)
    assert 0<initial<=1 and 0<peak<=1
    return dict(case=name,max_step_rad=step,rated_thrust_N=T,dry_margin_kg=margin,
                initial_throttle=initial,final_throttle=peak,flight_days=float(clock[-1]*t0/86400),
                outbound_speed_km_s=float(vr[-1]*speed),**errors)


from contextlib import contextmanager

@contextmanager
def kernel():
    with tempfile.TemporaryDirectory() as tmp:
        lib=Path(tmp)/"replay.so";compiler=os.environ.get("CXX") or shutil.which("clang++") or shutil.which("g++")
        subprocess.run([compiler,"-std=c++17","-O3","-fno-fast-math","-ffp-contract=off",
             "-dynamiclib" if sys.platform=="darwin" else "-shared","-fPIC",str(HERE/"replay.cpp"),"-o",str(lib)],check=True)
        fn=ctypes.CDLL(str(lib)).propagate
        arr=np.ctypeslib.ndpointer(dtype=np.float64,flags="C_CONTIGUOUS")
        fn.argtypes=[ctypes.c_int]*2+[arr]*4+[ctypes.c_double]*6+[arr]*5
        yield fn

if __name__=="__main__":
    src=HERE/"case179.mat"
    cert=json.loads((HERE/"case179_certificate.json").read_text())
    assert hashlib.sha256(src.read_bytes()).hexdigest()==cert["evidence_sha256"]["zero_primer_corrected_global_replay.mat"]
    assert cert["verified_for_this_class"] and all(cert["checks"].values())
    d=loadmat(src)
    with kernel() as fn:
        experiments=[run(fn,d,name,step) for name in MODELS for step in (.005,.002,.001)]
    (ROOT/"results/orbit_replay.json").write_text(json.dumps(experiments,indent=2)+"\n")
    for r in experiments:print(r["case"],r["max_step_rad"],r["dry_margin_kg"],r["radius_km"],r["time_s"],flush=True)
