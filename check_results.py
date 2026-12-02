"""Check the reported scientific decisions on the current result files."""
import json
from pathlib import Path

root=Path(__file__).resolve().parent
def read(name): return json.loads((root/"results"/(name+".json")).read_text())

def main():
    ref=read("taylor-240-256-1e-40")["rows"][0]["final_radius_minus_soi_m"]
    assert abs(ref+9.905259500)<1e-5
    assert abs(read("equinoctial-240")[-1]["terminal_m"]-ref)<.01
    native=[read("clock240_"+suffix)["finalRadiusErrorKm"]*1000
            for suffix in ("Inf_0","Inf_1","6.28319_1","6.28319_0")]
    assert all(abs(v-ref)>250 for v in native[:3]) and abs(native[3]-ref)<2
    for case,day in [("mpfr",310.98080),("318",208.70055)]:
        row=read("transition-"+case)["rows"][0]
        ev=row["native_outward_events"][0]
        assert abs(ev["days"]-day)<.0001 and ev["c3_km2_s2"]<0
    ext=read("transition-extension"); fitted=read("interior318")
    for result,margin,energy in [(ext,4999.879,3.020644),(fitted["ref"],50.00025,2.56)]:
        row=result["rows"][0]
        assert abs(row["apex"]["inward_m"]-margin)<.01 and row["earth_inward_events"]==[]
        assert len(row["native_outward_events"])==1
        e=row["native_outward_events"][0]
        assert abs(e["c3_km2_s2"]-energy)<1e-6 and e["radial_km_s"]>0
    assert all(r["peak_required_N"]<=r["rating_N"] and r["dry_margin_kg"]>0 for r in ext["receivers"])
    assert abs(ext["receivers"][-1]["dry_margin_kg"]-.02157)<.001
    for record in fitted["equinoctial"]:
        assert abs(record["first_days"]-228.67522865)<1e-4 and abs(record["inward_m"]-50)<.01
    # tables.py checks each fine bracket's peak signs and passage labels while rendering it.
    print("Endpoint, passage identity, both corrected flights and transfer margins pass.")

if __name__=="__main__":main()
