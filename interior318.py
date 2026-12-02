"""Fit an interior-clearance replacement for the specific nominal Case 318 export."""
import hashlib
import json
import numpy as np
from scipy.io import loadmat,savemat
from flight import HERE,run
from equinoctial import evaluate,kernel,propagate_source

def generate():
    data=loadmat(HERE/"inputs/case318.mat")
    node=4694
    windows=[(node-75,node-7),(node+1,node+15),(node+20,node+45),(node+55,node+76)]
    L,V,R,target=[data[k].item() for k in ("L0","V0","R","targetC3")]
    def rotate(x):
        d=dict(data)
        for key in ("cr","ct","theta"): d[key]=data[key].copy()
        for (lo,hi),a in zip(windows,x[:4]):
            cr=data["cr"][:,lo:hi];ct=data["ct"][:,lo:hi]
            d["cr"][:,lo:hi]=np.cos(a)*cr-np.sin(a)*ct
            d["ct"][:,lo:hi]=np.sin(a)*cr+np.cos(a)*ct
        d["theta"][0,-1]+=x[-1]
        return d
    with kernel() as fn:
        first=windows[0][0]
        prefix,_=propagate_source(fn,data,.002)
        def residual(x):
            _,y=propagate_source(fn,rotate(x),.002,first,prefix[first])
            r=np.hypot(*y[:2])
            c3=(np.sum(y[2:4,-1]**2)-2/r[-1])*V**2
            return np.array([(r[node-first]-R)*L+.05,(r[-1]-R)*L-.001,(c3-target)*1e5])
        x=np.zeros(5)
        for _ in range(12):
            error=residual(x)
            if np.linalg.norm(error)<1e-5: break
            jac=np.column_stack([(residual(x+e)-residual(x-e))/2e-6 for e in np.eye(5)*1e-6])
            x+=np.linalg.lstsq(jac,-error,rcond=None)[0]
        assert np.linalg.norm(residual(x))<1e-4
        d=rotate(x)
        _,d["expected"]=propagate_source(fn,d,.001)
        path=HERE/"inputs/interior318.mat"
        savemat(path,{k:v for k,v in d.items() if not k.startswith("_")},do_compression=True)
        independent=evaluate(fn,"318-interior",path)
    ref=run(path,"318-interior",192,1e-27,True,earth_guard=True)
    row=ref["rows"][0]
    event=row["native_outward_events"][0]
    assert len(row["native_outward_events"])==1 and not row["earth_inward_events"]
    assert row["apex"]["inward_m"]>49 and abs(event["c3_km2_s2"]-target)<1e-6
    assert event["radial_km_s"]>0 and event["mass_kg"]>data["dry"].item()
    assert all(abs(q["first_days"]-event["days"])<1e-4 for q in independent)
    return dict(base="inputs/case318.mat",base_sha256=hashlib.sha256((HERE/"inputs/case318.mat").read_bytes()).hexdigest(),windows=windows,rotations_rad=x[:4].tolist(),
                terminal_increment_rad=x[-1],ref=ref,equinoctial=independent)

if __name__=="__main__":
    (HERE/"results/interior318.json").write_text(json.dumps(generate(),indent=2)+"\n")
