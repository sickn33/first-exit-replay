"""Generate manuscript table bodies from the numerical result files."""
import json
from pathlib import Path
ROOT=Path(__file__).resolve().parent
def read(name):return json.loads((ROOT/"results"/name).read_text())
def table(number,rows):
    target=ROOT/"tables";target.mkdir(exist_ok=True)
    (target/f"table{number}.tex").write_text("\n".join(" & ".join(map(str,row))+r"\\" for row in rows)+r"\bottomrule"+"\n")
def scalar(x):return x[0] if isinstance(x,list) else x
def val(x,n):return f"\u0024{x:+.{n}f}\u0024"
def run(case,bits,tol):
    data=read(f"taylor-{case}-{bits}-{tol}.json")["rows"]
    return next(row for row in data if row["command_offset_m"]==0)
rows=[]
for span,label in [("Inf","Throttle changes"),("6.28319","One revolution nominal")]:
    a,b=[read(f"clock240_{span}_{i}.json") for i in [1,0]]
    rows.append([label,f'{a["partitionCount"]:,}',val(a['finalRadiusErrorKm']*1000,3)+' m',val(b['finalRadiusErrorKm']*1000,3)+' m'])
table(1,rows)
rows=[]
for bits,tol,latex,digits in [(96,"1e-18","10^{-18}",6),(192,"5e-19",r"5\,10^{-19}",6),(192,"1e-28","10^{-28}",9),(192,"1e-34","10^{-34}",9),(256,"1e-40","10^{-40}",9)]:
    rows.append([f"Taylor, {bits} bits","$"+latex+"$",val(run("240",bits,tol)["final_radius_minus_soi_m"],digits)])
rows.append(["Equinoctial DOP853, binary64","0.020 / 0.010 rad"," / ".join(val(r["terminal_m"],6) for r in read("equinoctial-240.json"))])
table(2,rows)
rows=[]
native=read("ode113-179.json")
for r in read("taylor-179-256-1e-30.json")["rows"]:
    offset=r["command_offset_m"]
    match=[m for m in native if m["offset"]==offset]
    long=next(m for m in match if not m['window']);short=next(m for m in match if m['window'])
    rows.append([f"{offset:+d}" if offset else "0",val(r["apex"]["inward_m"],4),val(long["apex_inward_m"],4),val(short["apex_inward_m"],4),f'{r["first_exit"]["days"]:.5f}'])
table(3,rows)
rows=[]
for case,label,b,tol,method in [("179","179 nominal",0,"2e-14",r"Taylor, binary64, $2\,10^{-14}$"),("179","179 nominal",0,"1e-14",r"Taylor, binary64, $10^{-14}$"),("179","179 nominal",256,"1e-30","Taylor, 256 bits"),("318","318 nominal",256,"1e-30","Taylor, 256 bits")]:
    r=run(case,b,tol)
    rows.append([label,method,val(r["apex"]["inward_m"],5),f'{r["first_exit"]["days"]:.5f}'])
r=read("equinoctial-318.json")[-1]
rows.append(["318 nominal","DOP853, 0.010 rad",val(r["inward_m"],5),f'{r["first_days"]:.5f}'])
rows.append(["179 interior","Taylor, 192 bits",val(run("179-interior",192,"1e-27")["apex"]["inward_m"],5),"---"])
table(4,rows)
# Two-sided observations of the intermediate apogee, in increasing offset.
rows=[]
for method,label in [("mpfr","Taylor, 192 bits"),("dop853",r"DOP853, $0.010$ rad"),
                     ("taylor14",r"Taylor, $10^{-14}$"),("taylor2",r"Taylor, $2\,10^{-14}$"),
                     ("long",r"\texttt{ode113}, long"),("short",r"\texttt{ode113}, short")]:
    if method in ("long","short"):
        data=[(r["offset"],r["apex_inward_m"],scalar(r["crossing_days"])) for r in read("transition-ode113.json")
              if (r["window"] is None)==(method=="long")]
    elif method=="dop853":
        data=[(r["command_offset_m"],r["inward_m"],r["first_days"]) for r in read("transition-dop853.json") if r["step_rad"]==.01]
    else:
        data=[(r["command_offset_m"],r["apex"]["inward_m"],(r["first_exit"] or {}).get("days"))
              for r in read(f"transition-{method}.json")["rows"]]
    (a,d,early),(b,e,later)=sorted(r for r in data if r[0]!=0)
    assert d<0<e and 310<early<312 and (later is None or later>329)
    rows.append([label,f'{a:+.4f}',f'{b:+.4f}',f'{-d*1000:+.2f}',f'{-e*1000:+.2f}',"none" if later is None else "late"])
table(5,rows)
