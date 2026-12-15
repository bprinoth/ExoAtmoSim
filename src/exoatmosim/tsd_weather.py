"""Public ESO ASM audit; only UTC time ranges sent to ESO, no spectra."""
import argparse,json
from pathlib import Path
from urllib.request import urlopen
from urllib.parse import urlencode
import numpy as np
from astropy.time import Time
from .observational_extract import metadata,sha
from .observational_oot_diagnostics import atomic_json

FIELDS={"pwv_mm":"lhatpro_paranal-pwv0","seeing_arcsec":"dimm_paranal-fwhm","tau_ms":"mass_paranal-tau","temperature_C":"meteo_paranal-temp1","pressure_hPa":"meteo_paranal-press_inst","humidity_percent":"meteo_paranal-rhum1","wind_ms":"meteo_paranal-wind_speed1"}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--manifest",type=Path,required=True); p.add_argument("--output",type=Path,required=True)
    a=p.parse_args(); plan=json.loads(a.manifest.read_text())
    out=a.output.resolve(); out.mkdir(parents=True,exist_ok=False)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(len(FIELDS),1,figsize=(13,16),layout="constrained")
    rows=[]
    for night,root in enumerate(plan["observations"]):
        t,am,vs,vp,w=metadata(Path(root),plan["config"])
        times=Time(t,format="jd",scale="utc").unix*1000
        start=Time(t.min()-10/1440,format="jd",scale="utc").isot+"Z"
        end=Time(t.max()+10/1440,format="jd",scale="utc").isot+"Z"
        record=dict(night=night,start=start,end=end,fields={})
        for j,(name,field) in enumerate(FIELDS.items()):
            url="https://www.eso.org/asm/api/?"+urlencode({"from":start,"to":end,"fields":field})
            try:
                with urlopen(url,timeout=60) as f: data=json.load(f)
                atomic_json(out/f"night_{night}_{name}.json",data)
                arr=np.asarray(data.get(field,[]),float).reshape(-1,2)
                arr=arr[np.isfinite(arr).all(axis=1)]
                if not len(arr): raise ValueError("No measurements")
                idx=np.abs(times[:,None]-arr[None,:,0]).argmin(axis=1)
                dt=np.abs(times-arr[idx,0])/1000
                values=np.where(dt<=300,arr[idx,1],np.nan)
                np.savez_compressed(out/f"night_{night}_{name}.npz",jd_utc=t,value=values,match_seconds=dt)
                good=np.isfinite(values)
                record["fields"][name]=dict(matched=int(good.sum()),exposures=len(t),median=float(np.median(values[good])) if good.any() else None,minimum=float(np.min(values[good])) if good.any() else None,maximum=float(np.max(values[good])) if good.any() else None)
                ax[j].plot((t-t.min())*24,values,label=f"Night {night}")
            except (OSError,ValueError,TypeError) as exc: record["fields"][name]=dict(error=str(exc))
            ax[j].set_ylabel(name)
        rows.append(record); print(json.dumps(record),flush=True)
    for a1 in ax:
        if a1.lines: a1.legend()
    ax[-1].set_xlabel("Hours since first exposure")
    fig.savefig(out/"weather.png",dpi=150); plt.close(fig)
    atomic_json(out/"summary.json",dict(manifest_sha256=sha(a.manifest),nights=rows,limitations="Nearest public monitor measurement within 300 seconds; zenith PWV, not target-direction PWV. Missing data not interpolated. No spectra transmitted."))
if __name__=="__main__": main()
