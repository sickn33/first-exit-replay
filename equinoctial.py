"""DOP853 no-reset replay, with extra knots around the audited apogee."""
import argparse
import json
import math
from pathlib import Path
import sys
import numpy as np
from numpy.polynomial import chebyshev as cheb
from scipy.io import loadmat
from scipy.interpolate import CubicHermiteSpline
from scipy.optimize import brentq

HERE=Path(__file__).resolve().parent
REFERENCE=HERE/"reference"
sys.path.insert(0,str(REFERENCE))
from interior import kernel,propagate_source,rotate


def refined(d,node):
    old=d["theta"].ravel()
    parts,radial,transverse,mode=[],[],[],[]
    coeff=d["cr"].shape[0]
    for i,(l,r) in enumerate(zip(old[:-1],old[1:])):
        if abs(i-node)>2:
            parts.append(l);radial.append(d["cr"][:,i]);transverse.append(d["ct"][:,i]);mode.append(d["mode"][0,i]);continue
        n=100
        for j in range(n):
            left=l+(r-l)*j/n; right=l+(r-l)*(j+1)/n
            parts.append(left)
            for name,blocks in (("cr",radial),("ct",transverse)):
                def val(x):
                    # Evaluate the old series in the actual rounded subinterval.
                    frac=((left-l)+(x+1)*.5*(right-left))/(r-l)
                    return cheb.chebval(2*frac-1,d[name][:,i])
                blocks.append(cheb.chebinterpolate(val,coeff-1))
            mode.append(d["mode"][0,i])
    return dict(d,theta=np.array([parts+[old[-1]]]),cr=np.array(radial).T,ct=np.array(transverse).T,mode=np.array([mode]))


def evaluate(fn,case,path,offsets=None,profile=False):
    source=loadmat(path)
    fit=json.loads((HERE/"inputs/interior_fit.json").read_text())
    scale=np.array(fit["angles_rad"]+[fit["terminal_longitude_increment_rad"]])
    original=np.hypot(*source["expected"][:2])
    peaks=np.flatnonzero((original[1:-1]>=original[:-2]) & (original[1:-1]>original[2:]))+1
    contact=peaks[np.argmax(original[peaks])]
    rows=[]
    for offset in (offsets if offsets is not None else ((-500,-50,-5,0,5,50,500) if case=="179" else (0,))):
        d=refined(rotate(source,scale*(offset/5000)) if offset else source,contact)
        th=d["theta"].ravel();R=d["R"].item();L=d["L0"].item()*1000
        for step in (.02,.01):
            out,cart=propagate_source(fn,d,step)
            r=np.hypot(*cart[:2]);vr=(cart[0]*cart[2]+cart[1]*cart[3])/r
            dr=vr*r*r/np.sqrt(out[:,0])
            event=CubicHermiteSpline(th,(r-R)*L,dr*L)
            sel=np.flatnonzero((vr[:-1]>=0)&(vr[1:]<0))
            peak=min(sel,key=lambda j:abs(th[j]-source["theta"][0,contact]))
            apex=brentq(event.derivative(),th[peak],th[peak+1],xtol=1.e-12)
            local=None
            if profile and offset==0:
                grid=apex+np.linspace(-.00006,.00006,121)
                clock=CubicHermiteSpline(th,out[:,4],r*r/np.sqrt(out[:,0]))
                local=np.column_stack(((clock(grid)-clock(apex))*d["t0"].item(),event(grid))).tolist()
            idx=np.flatnonzero((r[:-1]<R)&(r[1:]>=R))
            brackets=[(th[j],th[j+1]) for j in idx]
            if event(apex)>0 and r[peak]<R: brackets.append((th[peak],apex))
            angle=min((brentq(event,l,h) for l,h in brackets),default=None)
            rows.append(dict(command_offset_m=offset,profile=local,step_rad=step,inward_m=-float(event(apex)),
                        first_angle=angle,turn=None if angle is None else math.floor(angle/(2*math.pi)),
                        first_days=None if angle is None else np.interp(angle,th,out[:,4])*d["t0"].item()/86400,
                        terminal_m=float((r[-1]-R)*L)))
    return rows

if __name__=="__main__":
    with kernel() as fn: result=evaluate(fn,sys.argv[1],Path(sys.argv[2]))
    (HERE/"results"/f"equinoctial-{sys.argv[1]}.json").write_text(json.dumps(result,indent=2)+"\n")
