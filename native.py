"""Instrument the released MATLAB ode113 replay to retain every outward crossing."""
import json
from pathlib import Path
import subprocess
import sys
import numpy as np
from scipy.io import loadmat,savemat
from flight import HERE

ref=HERE/"reference"
work=Path(sys.argv[1]).resolve(); work.mkdir(exist_ok=True,parents=True)
base=loadmat(HERE/"inputs/case179.mat")
fit=json.loads((HERE/"inputs/interior_fit.json").read_text())
fine="--fine" in sys.argv
offsets=(-4.0,-3.94,-.25,-.21,0) if fine else (-500,-50,-5,0,5,50,500)
for offset in offsets:
    d={k:v.copy() for k,v in base.items() if not k.startswith("_")}
    for (lo,hi),angle in zip(fit["windows_zero_based_half_open"],fit["angles_rad"]):
        angle*=offset/5000
        for key,x,y in (("cr",np.cos(angle),-np.sin(angle)),("ct",np.sin(angle),np.cos(angle))):
            d[key][:,lo:hi]=x*base["cr"][:,lo:hi]+y*base["ct"][:,lo:hi]
    d["theta"][0,-1]+=offset/5000*fit["terminal_longitude_increment_rad"]
    savemat(work/f"case{offset:g}.mat",d)
src=(ref/"replay_polar.m").read_text().replace("function report=replay_polar","function report=event_replay")
src=src.replace("if isempty(crossings)","if isempty(crossings)",1)
src=src.replace("z=[1;0;1;1;0];", "assert(isp==ispSource && wet==wetSource && T==Tsource); A=s.A; c=s.c; z=[1;0;1;1;0];")
start=src.index("    assert(size(crossings,2)")
end=src.index("    function recordEvents",start)
src=src[:start]+"""    report.apex_inward_m=(s.R-earlyPeak)*s.L0*1000;
    report.crossing_days=crossings(5,:)*s.t0/86400;
    report.crossing_angles=exitAngles;
end
"""+src[end:]
src=src.replace("crossings=[];","crossings=zeros(5,0);exitAngles=[];")
src=src.replace("crossings(:,end+1)=candidate;","crossings(:,end+1)=candidate;exitAngles(end+1)=theta(first)+solution.xe(event);")
if fine:
    src=src.replace("extended=false;", "profile=[]; probe=4612.7214605+linspace(-6e-5,6e-5,121); extended=false;")
    src=src.replace("    rr=sol.y(1,:);", """    selected=probe(probe>=theta(first) & probe<theta(last+1));
    if ~isempty(selected)
        points=deval(sol,selected-theta(first));
        profile=[profile;points(5,:)'*s.t0,(points(1,:)'-s.R)*s.L0*1000];
    end
    rr=sol.y(1,:);""")
    src=src.replace("report.apex_inward_m=","report.profile=profile; report.apex_inward_m=")
(work/"event_replay.m").write_text(src)
batch="""function suite(w)
here=fileparts(mfilename('fullpath')); addpath(here);
for offset=[-500 -50 -5 0 5 50 500]
    r=event_replay(fullfile(here,sprintf('case%d.mat',offset)),1.2,2435,1235,3000,.025,true,w);
    r.offset=offset; r.window=w;
    dest=fullfile(here,sprintf('result_%d_%g.json',offset,w)); fid=fopen(dest,'w');fprintf(fid,'%s',jsonencode(r));fclose(fid);
end
end
"""
if fine:
    batch=batch.replace("for offset=[-500 -50 -5 0 5 50 500]",
          "if isinf(w),levels=[-4 -3.94 0];else,levels=[-.25 -.21 0];end; for offset=levels")
    batch=batch.replace("case%d.mat","case%g.mat").replace("result_%d_%g","result_%g_%g")
(work/"suite.m").write_text(batch)
if len(sys.argv)>2 and sys.argv[2] in ("long","short"):
    window="Inf" if sys.argv[2]=="long" else "2*pi"
    subprocess.run(["/Applications/MATLAB_R2026b.app/bin/matlab","-batch",f"addpath('{work}'); suite({window})"],check=True)
