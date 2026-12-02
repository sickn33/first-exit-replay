"""Generate manuscript figures from the saved experimental outputs."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE=Path(__file__).resolve().parent
def read(name):return json.loads((HERE/"results"/name).read_text())
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,"axes.spines.top":False,
                     "axes.spines.right":False,"pdf.fonttype":42})
blue,orange,green="#245285","#ab4924","#276b5c"
fig,ax=plt.subplots(figsize=(6.1,2.4),layout="constrained")
ref=read("taylor-179-192-1e-25-events.json")["rows"]
mat=read("ode113-179.json")
x=np.arange(len(ref))
for i,(label,vals,style,col) in enumerate([
    ("Taylor, 192 bits",[r["native_outward_events"][0]["days"] for r in ref],"o",blue),
    ("ode113, long",[np.atleast_1d(next(e for e in mat if e["offset"]==r["command_offset_m"] and e["window"] is None)["crossing_days"])[0] for r in ref],"x",orange),
    ("ode113, one revolution",[np.atleast_1d(next(e for e in mat if e["offset"]==r["command_offset_m"] and e["window"] is not None)["crossing_days"])[0] for r in ref],"+",green)]):
    ax.scatter(x+(i-1)*.12,vals,marker=style,c=col,s=41,label=label,zorder=3)
ax.set_xticks(x,[str(r["command_offset_m"]) for r in ref]);ax.set_xlabel("Nominal inward offset (m), ordered settings");ax.set_ylabel("First outward crossing (days)");ax.set_ylim(308,333);ax.set_yticks([311,320,330]);ax.grid(axis="y",alpha=.22);ax.legend(loc="center left",fontsize=8,frameon=False)
fig.savefig(HERE/"passages.pdf");plt.close(fig)

fig,axes=plt.subplots(1,2,figsize=(6.55,3.15),layout="constrained")
styles=[("MPFR 192",blue,"-"),("DOP853","#222222",":"),("Taylor (1)","#794783","--"),
        ("Taylor (2)","#8a6817","-."),("Adams, short",green,"--"),("Adams, long",orange,"-")]
def local_profile(data,t0=None):
    t,g=np.asarray(data).T
    if t0 is None:
        i=np.argmax(g); scale=t[i]
        a,b,_=np.polyfit(t[i-2:i+3]-scale,g[i-2:i+3],2)
        t0=scale-b/(2*a)
    return t-t0,g
series=[]
for method in ("mpfr","dop853","taylor14","taylor2","short","long"):
    if method in ("short","long"):
        r=next(r for r in read("transition-ode113.json") if r["offset"]==0 and (r["window"] is None)==(method=="long"))
        series.append(local_profile(r["profile"]))
    elif method=="dop853":
        r=next(r for r in read("transition-dop853.json") if r["command_offset_m"]==0 and r["step_rad"]==.01)
        series.append(local_profile(r["profile"],0))
    else:
        r=read(f"transition-{method}.json")["rows"][0]
        series.append(local_profile(r["profile"],r["apex"]["time_s"]))
for ax,lim,ylim in zip(axes,[( -100,100),(-25,25)],[(-7,.35),(-.32,.08)]):
    ax.axhline(0,color="0.45",lw=.8)
    for (x,y),(label,color,ls) in zip(series,styles):
        ax.plot(x,y,label=label,color=color,ls=ls,lw=1.5)
    ax.set(xlim=lim,ylim=ylim,xlabel="Seconds from local apogee")
axes[0].set_ylabel("Radius minus sphere radius (m)")
handles,labels=axes[0].get_legend_handles_labels()
fig.legend(handles,labels,loc="outside upper center",ncol=3,fontsize=7.5,frameon=False)
fig.savefig(HERE/"apogee.pdf")
