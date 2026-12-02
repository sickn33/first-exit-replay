"""Measure pairs of nearby steering perturbations and extend the interior witness."""
import argparse
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
from scipy.io import loadmat, savemat
from flight import HERE, run
from equinoctial import evaluate, kernel

def extension():
    source=HERE/"inputs/interior179.mat"
    data={k:v for k,v in loadmat(source).items() if not k.startswith("_")}
    # Hold the last radial/transverse command and throttle fixed in the rotating frame.
    for key in ("cr","ct"):
        vec=np.zeros_like(data[key][:,-1:])
        vec[0,0]=np.sum(data[key][:,-1])
        data[key]=np.column_stack((data[key],vec))
    data["mode"]=np.column_stack((data["mode"],data["mode"][:,-1:]))
    data["theta"]=np.column_stack((data["theta"],data["theta"][:,-1:]+1e-8))
    # expected is used only to identify the internal apogee, never to reset the state.
    with TemporaryDirectory() as tmp:
        path=Path(tmp)/"extended.mat";savemat(path,data)
        result=run(path,"interior",192,1e-27,True,earth_guard=True)
    result.pop("input_sha256")  # MAT headers contain a creation timestamp
    event=result["rows"][0]["native_outward_events"][0]
    assert event["segment_origin_rad"]==data["theta"].item(-2) and 0<event["offset_rad"]<1e-8
    fraction=event["mass_kg"]/data["m0"].item()
    assert np.all(data["mode"]==1) and not result["rows"][0]["earth_inward_events"]
    receivers=[]
    for wet,dry,rating in [(3074.5,1874.5,1.822),(3228,2028,1.913)]:
        k=3000/4190
        receivers.append(dict(wet_kg=wet,dry_kg=dry,rating_N=rating,
                     dry_margin_kg=wet*fraction**k-dry,peak_required_N=1.2*wet/2435*fraction**(k-1)))
    result.update(base_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),receivers=receivers, thrust_mode=data["mode"].item(-1),
                  radial_coefficient=data["cr"][0,-1],transverse_coefficient=data["ct"][0,-1],
                  terminal_longitude=data["theta"].item(-2), new_end_longitude=data["theta"].item(-1),
                  base="inputs/interior179.mat", extension_rad=1e-8,
                  minimum_mass_to_first_exit_kg=result["rows"][0]["native_outward_events"][0]["mass_kg"],
                  dry_kg=data["dry"].item(),target_c3=data["targetC3"].item())
    return result

def calculate(method):
    source=HERE/"inputs/case179.mat"
    if method=="extension": return extension()
    if method=="318": return run(HERE/"inputs/case318.mat","318",192,1e-25,True)
    if method=="dop853":
        with kernel() as fn: return evaluate(fn,"179",source,[0,.047,.055],True)
    bits,tol,offsets={
        "mpfr":(192,1e-25,[0,.0502,.0504]),
        "taylor14":(0,1e-14,[0,.010,.030]),
        "taylor2":(0,2e-14,[0,-.17,-.12])}[method]
    return run(source,"179",bits,tol,bool(bits),offsets,True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("method",choices=["mpfr","taylor14","taylor2","dop853","extension","318"])
    method=p.parse_args().method
    (HERE/"results"/("transition-"+method+".json")).write_text(json.dumps(calculate(method),indent=2)+"\n")
