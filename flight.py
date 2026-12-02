"""Taylor propagation of frozen steering exports. Run with heyoka.py and scipy."""
import argparse
import hashlib
import json
from pathlib import Path
import math
import numpy as np
from scipy.io import loadmat
import heyoka as hy

HERE = Path(__file__).resolve().parent


def solver(bits, tol, degree, boundary, callback, floor=None, floor_callback=None):
    r, v, h, m, t = hy.make_vars("r", "v", "h", "m", "t")
    p = hy.par
    arg = 2*hy.time*p[2]-1
    def steering(start):
        if degree == 0:
            return p[start]
        one = two = 0.
        for j in range(degree,0,-1):
            one,two = 2*arg*one-two+p[start+j],one
        return arg*one-two+p[start]
    radial, transverse = steering(3), steering(4+degree)
    clock = r*r/h
    acceleration = p[0]/m/hy.sqrt(radial*radial+transverse*transverse)
    eq = [(r,clock*v),(v,h/r-1/h+clock*acceleration*radial),
          (h,clock*r*acceleration*transverse),(m,-clock*p[0]/p[1]),(t,clock)]
    real = (lambda x:hy.real(float(x),bits)) if bits else float
    args = dict(prec=bits,fp_type=hy.real) if bits else {}
    if callback is not None:
        args["nt_events"]=[hy.nt_event(r-boundary,callback=callback,direction=hy.event_direction.positive,fp_type=hy.real if bits else float)]
    if floor is not None:
        args["nt_events"].append(hy.nt_event(r-floor,callback=floor_callback,direction=hy.event_direction.negative,
                                            fp_type=hy.real if bits else float))
    return hy.taylor_adaptive(eq,[real(x) for x in (1,0,1,1,0)],tol=real(tol),compact_mode=True,**args),real


def run(path, case, bits, tol,events=False, offsets=None, profile=False, earth_guard=False):
    data = loadmat(path)
    theta=data["theta"].ravel()
    cr,ct=data["cr"].T.copy(),data["ct"].T.copy()
    modes=data["mode"].ravel()
    A,c,R,L=[data[k].item() for k in ("A","c","R","L0")]
    last=len(modes)
    ref=np.hypot(*data["expected"][:2])
    peaks=np.flatnonzero((ref[1:-1]>=ref[:-2]) & (ref[1:-1]>ref[2:]))+1
    contact=int(peaks[np.argmax(ref[peaks])])
    const=np.all(cr[:,1:]==0,axis=1)&np.all(ct[:,1:]==0,axis=1)
    # Affine interpolation of the published four offsets. Controls share a prefix.
    trans=case=="179"
    windows=[(5550,5618),(5626,5640),(5645,5670),(5680,5701)]
    if trans:
        fit=HERE/"inputs/interior_fit.json"
        params=json.loads(fit.read_text())
    cache={}
    recorded=[]
    capture=False
    origin_angle=0.
    origin_clock=0.
    def crossing(ta,time,sign):
        if capture:
            st=ta.update_d_output(time)
            speed = data["V0"].item()
            recorded.append(dict(segment_origin_rad=float(origin_angle),offset_rad=float(time),
                    seconds_since_segment_start=float(st[4]-origin_clock)*data["t0"].item(),
                    angle=origin_angle+float(time),days=float(st[4])*data["t0"].item()/86400,
                    mass_kg=float(st[3])*data["m0"].item(), radial_km_s=float(st[1])*speed,
                    c3_km2_s2=float(st[1]**2+(st[2]/st[0])**2-2/st[0])*speed**2))
    floor_hits=[]
    def floor_crossing(ta,time,sign):
        if capture:
            floor_hits.append(origin_angle+float(time))
    def get(degree):
        if degree not in cache:cache[degree]=solver(bits,tol,degree,R,crossing if events else None,6378.137/L if earth_guard else None,floor_crossing)
        return cache[degree]
    ta,real=get(0)
    samples=[]
    grid = np.linspace(4612.7214605-.00006,4612.7214605+.00006,121) if profile else []
    def march(state,start,stop,offset_m):
        nonlocal capture,origin_angle,origin_clock
        angles=theta.copy()
        rc,tc=cr,ct
        if trans and offset_m:
            rc,tc=cr.copy(),ct.copy()
            scale=offset_m/5000.
            for (lo,hi),angle in zip(windows,params["angles_rad"]):
                v=scale*angle
                rc[lo:hi]=math.cos(v)*cr[lo:hi]-math.sin(v)*ct[lo:hi]
                tc[lo:hi]=math.sin(v)*cr[lo:hi]+math.cos(v)*ct[lo:hi]
            angles[-1]+=scale*params["terminal_longitude_increment_rad"]
        apex=None
        first_exit=None
        i=start
        while i<stop:
            degree=0 if const[i] or modes[i]==0 else cr.shape[1]-1
            j=i+1
            # Merge only physically identical commands, preserving the apex bracket.
            if degree==0:
                while j<stop and abs(j-contact)>3 and modes[j]==modes[i] and (modes[i]==0 or
                     (const[j] and rc[i,0]==rc[j,0] and tc[i,0]==tc[j,0])):
                    j+=1
            cur,_=get(degree)
            width=real(angles[j])-real(angles[i])
            rad,tran=(rc[i,:degree+1],tc[i,:degree+1]) if modes[i] else ([0.],[1.])
            pars=[real(A*modes[i]),real(c),real(1)/width,*map(real,rad),*map(real,tran)]
            cur.pars[:]=pars
            before=state.copy()
            def advance(distance):
                cur.time=real(0)
                cur.state[:]=before
                result=cur.propagate_until(distance)
                if result[0]!=hy.taylor_outcome.time_limit:raise ArithmeticError(result[0])
                return cur.state.copy()
            origin_angle=angles[i]
            origin_clock=before[4]
            capture=True
            state=advance(width)
            capture=False
            if profile and offset_m==0 and angles[i]<=grid[-1] and angles[j]>=grid[0]:
                for longitude in grid[(grid>=angles[i]) & (grid<angles[j])]:
                    point=advance(real(longitude)-real(angles[i]))
                    samples.append([float(point[4])*data["t0"].item(),float((point[0]-real(R))*real(L)*1000)])
            beyond=width if state[0]>real(R) else None
            if abs(i-contact)<=3 and before[1]>=0 and state[1]<=0:
                lo,hi=real(0),width
                for _ in range(42):
                    mid=(lo+hi)/2
                    if advance(mid)[1]>0:lo=mid
                    else:hi=mid
                top=advance((lo+hi)/2)
                apex=dict(time_s=float(top[4])*data["t0"].item(),inward_m=float((real(R)-top[0])*real(L)*1000),angle=float(real(angles[i])+(lo+hi)/2))
                if top[0]>real(R):
                    beyond=(lo+hi)/2
            if first_exit is None and beyond is not None and before[0]<real(R):
                lo,hi=real(0),beyond
                for _ in range(45):
                    mid=(lo+hi)/2
                    if advance(mid)[0]<real(R):lo=mid
                    else:hi=mid
                pos=(lo+hi)/2
                crossing=advance(pos)
                angle=float(real(angles[i])+pos)
                first_exit=dict(angle=angle,turn=math.floor(angle/(2*math.pi)),days=float(crossing[4])*data["t0"].item()/86400)
            i=j
        return state,apex,first_exit
    start=windows[0][0] if trans else 0
    state,_,early=march(np.array([real(x) for x in (1,0,1,1,0)]),0,start,0)
    assert early is None and not recorded
    rows=[]
    for offset in (offsets if offsets is not None else ((-500,-50,-5,0,5,50,500) if trans else (0,))):
        recorded.clear()
        samples.clear()
        if start==0:
            floor_hits.clear()
        out,apex,exit_event=march(state,start,last,offset)
        rows.append(dict(command_offset_m=offset,profile=samples.copy() if profile else None,earth_inward_events=floor_hits.copy() if earth_guard else None,apex=apex,first_exit=exit_event,native_outward_events=recorded.copy() if events else None,
                    final_radius_minus_soi_m=float((out[0]-real(R))*real(L)*1000), final_radial_velocity=float(out[1])))
    return dict(case=case,solver="heyoka polar Taylor",bits=bits or 53,tolerance=tol,
                heyoka=hy.__version__,input_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),rows=rows)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("input",type=Path);p.add_argument("case");p.add_argument("bits",type=int);p.add_argument("tol",type=float)
    p.add_argument("--events",action="store_true")
    a=p.parse_args()
    result=run(a.input,a.case,a.bits,a.tol,a.events)
    suffix="-events" if a.events else ""
    (HERE/"results"/f"taylor-{a.case}-{a.bits}-{a.tol:g}{suffix}.json").write_text(json.dumps(result,indent=2)+"\n")
