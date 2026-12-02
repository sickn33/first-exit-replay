"""Recompute all Python flight tables and event diagnostics from bundled controls."""
import subprocess
import sys
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

root=Path(__file__).resolve().parent
def run(args):
    subprocess.run([sys.executable,*args],cwd=root,check=True)
if __name__=="__main__":
    jobs=[]
    settings={
        "179":[(96,"1e-18"),(192,"5e-19"),(0,"1e-14"),(0,"2e-14"),(128,"1e-23"),(256,"1e-30"),(192,"1e-25","--events")],
        "318":[(96,"1e-18"),(192,"5e-19"),(256,"1e-30"),(192,"1e-25","--events")],
        "240":[(96,"1e-18"),(192,"5e-19"),(192,"1e-28"),(192,"1e-34"),(256,"1e-40")],
        "179-interior":[(192,"1e-27")]}
    for case, options in settings.items():
        path="inputs/interior179.mat" if case=="179-interior" else f"inputs/case{case}.mat"
        for bits,tol,*flags in options:
            jobs.append(["flight.py",path,case,str(bits),tol,*flags])
        if case!="179-interior":
            jobs.append(["equinoctial.py",case,path])
    with ThreadPoolExecutor(max_workers=3) as workers:
        list(workers.map(run,jobs))
    for method in ("mpfr","taylor14","taylor2","dop853","extension","318"):
        run(["transition.py",method])
    run(["interior318.py"])
