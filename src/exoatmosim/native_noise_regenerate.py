"""Clone native observing epochs with new constant-fractional Gaussian noise.

Source geometry and noiseless flux are unchanged. Destination seed identifies
the noise realization, not the original observing epoch.
"""
import argparse
import json
import shutil
import tempfile
from pathlib import Path
import numpy as np
from astropy.io import fits
from .native_campaign import digest
from .native_extraction import load_segment, VARIANTS


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--campaign", type=Path, required=True)
    p.add_argument("--map", type=int, nargs=2, action="append", required=True,
                   metavar=("SOURCE", "DESTINATION"))
    p.add_argument("--snr", type=float, required=True)
    a = p.parse_args()
    if not np.isfinite(a.snr) or a.snr <= 0:
        p.error("SNR must be positive and finite")
    sources = {s for s, d in a.map}
    destinations = [d for s, d in a.map]
    if min(sources | set(destinations)) < 0 or len(set(destinations)) != len(destinations) or sources.intersection(destinations):
        p.error("Require distinct destination seeds, disjoint from source seeds")
    for s, d in a.map:
        src = a.campaign / f"seed_{s:04d}"
        dst = a.campaign / f"seed_{d:04d}"
        if not src.is_dir() or dst.exists():
            raise ValueError(f"Missing source or existing destination: {src}, {dst}")
    for source, dest in a.map:
        src = a.campaign / f"seed_{source:04d}"
        dst = a.campaign / f"seed_{dest:04d}"
        meta = json.loads((src / "campaign_manifest.json").read_text())
        if meta["backend"] != "NATIVE_PIXEL_V1" or meta["sampling"] != "integrated":
            raise ValueError("Expected integrated native campaign")
        old_snr = float(meta["constant_snr"])
        if not np.isfinite(old_snr) or old_snr <= 0:
            raise ValueError("Invalid source SNR")
        if sorted(meta["segments"]) != list(range(21)):
            raise ValueError("Expected all 21 CRIRES K segments")
        if digest(src / "source_config") != meta["source_config_sha256"]:
            raise ValueError("Source config mismatch")
        with tempfile.TemporaryDirectory(prefix=f".seed_{dest:04d}_", dir=a.campaign) as temp:
            stage = Path(temp) / "data"
            shutil.copytree(src, stage)
            records = []
            provenance = dict(noise_seed=dest, parent_native_seed=source,
                parent_campaign_manifest_sha256=digest(src / "campaign_manifest.json"),
                parent_constant_snr=old_snr,
                noise_regeneration="numpy default_rng SeedSequence([noise_seed, segment, variant_id]); sigma=abs(noiseless_flux)/constant_snr",
                constant_snr=a.snr, independent_noise=True)
            for k in meta["segments"]:
                for label in VARIANTS:
                    control = {"N3_noisy_null":"N2_joint_null",
                               "N5_noisy_planet":"N4_planet"}.get(label, label)
                    w, f, old_sigma, g, cm = load_segment(src, control, k)
                    ow, oy, os, og, om = load_segment(src, label, k)
                    if not np.array_equal(w, ow) or cm["source_exposures"] != meta["source_exposures"] or om["source_exposures"] != meta["source_exposures"]:
                        raise ValueError("Source geometry mismatch")
                    if cm["noise_drawn"] or not np.isfinite(f).all():
                        raise ValueError("Invalid noiseless source")
                    np.testing.assert_array_equal(old_sigma, np.abs(f)/old_snr)
                    np.testing.assert_array_equal(os, old_sigma)
                    sigma = np.abs(f)/a.snr
                    noisy = label != control
                    if noisy:
                        variant_id = 3 if label == "N3_noisy_null" else 5
                        z = np.random.default_rng(np.random.SeedSequence([dest,k,variant_id])).normal(size=f.shape)
                        y = f + sigma*z
                        if not np.isfinite(y).all(): raise ValueError("Nonfinite draw")
                        with fits.open(stage / label / f"order_{k}.fits", mode="update") as h:
                            h[0].data = y
                    else:
                        y = f
                    with fits.open(stage / label / f"noise_{k}.fits", mode="update") as h:
                        h[0].data = sigma
                    np.testing.assert_array_equal(np.isfinite(y)&np.isfinite(sigma)&(sigma>0), og)
                    records.append(dict(segment=k,variant=label,valid=int(og.sum()),
                        invalid=int(og.size-og.sum()),noise_drawn=noisy,
                        standardized_draw_rms=float(np.sqrt(np.mean(((y[og]-f[og])/sigma[og])**2))) if noisy and og.any() else None))
                print(f"seed {source} -> {dest}, segment {k}: validated", flush=True)
            for label in VARIANTS:
                mf = stage / label / "run_manifest.json"
                m = json.loads(mf.read_text())
                m.update(provenance)
                mf.write_text(json.dumps(m,indent=2))
            meta.update(provenance)
            (stage / "campaign_manifest.json").write_text(json.dumps(meta,indent=2))
            for path in ["source_config","rv_kms.csv","observing_conditions.ecsv","truth/planet_intrinsic.npz","truth/stellar_intrinsic.npz"]:
                if digest(src/path) != digest(stage/path):
                    raise ValueError(f"Copied provenance changed: {path}")
            for k in meta["segments"]:
                for label in VARIANTS:
                    w,y,s,g,m = load_segment(stage,label,k)
                    sw,sy,ss,sg,sm = load_segment(src,label,k)
                    np.testing.assert_array_equal(w,sw)
                    np.testing.assert_array_equal(g,sg)
                    if not m["noise_drawn"]: np.testing.assert_array_equal(y,sy)
            (stage/"noise_regeneration.json").write_text(json.dumps(dict(source=source,destination=dest,snr=a.snr,records=records),indent=2))
            if dst.exists(): raise FileExistsError(dst)
            stage.rename(dst)
        print(f"Completed {dst}",flush=True)

if __name__ == "__main__":
    main()
