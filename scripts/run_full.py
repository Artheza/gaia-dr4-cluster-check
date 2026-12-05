# Full run: all marginal compact HSC clusters + controls + shifted-position nulls. Resumable.
import sys, time, warnings, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); warnings.filterwarnings("ignore")
sys.path.insert(0, "."); import clusterkit as ck
import matplotlib.pyplot as plt
from pathlib import Path
from astropy.table import Table
from astroquery.gaia import Gaia
DATA, FIGS = Path("data/dr4"), Path("figures/dr4"); FIGS.mkdir(parents=True, exist_ok=True)
hr = Table.read(DATA / "hr23_clusters.fits").to_pandas()
dec = lambda x: x.decode() if isinstance(x, bytes) else str(x)
cat = pd.DataFrame({"name": hr["Name"].map(dec).str.strip(), "ra": hr["RA_ICRS"], "dec": hr["DE_ICRS"], "r50_deg": hr["r50"],
    "n_cat": hr["N"], "plx": hr["Plx"], "pmra": hr["pmRA"], "pmdec": hr["pmDE"], "cst": hr["CST"], "cmd_class": hr["CMDCl50"],
    "kind": hr["Type"].map(dec).str.strip(), "n_xmatch": hr["NXmatches"], "logage": hr["logAge50"]})
sel = cat[(cat.kind == "o") & (cat.plx > 1000/1500) & cat.n_cat.between(20, 300) & (cat.n_xmatch == 0)
          & ((cat.cst < 5) | (cat.cmd_class < 0.5)) & (cat.r50_deg < 0.5)].sort_values("plx", ascending=False)
controls = cat[cat.name.isin(["Blanco_1", "NGC_2516"])]
rows = [r.copy() for _, r in controls.iterrows()] + [r.copy() for _, r in sel.iterrows()]
roles = ["control"] * len(controls) + ["target"] * len(sel)
nulls = [ck.shifted_null_row(r, 3.0, 1 if i % 2 == 0 else -1) for i, r in enumerate(rows)]
# 60 random nulls (seeded) are enough to measure a false-positive rate of a few per cent
idx = np.random.default_rng(1).choice(len(nulls), size=min(60, len(nulls)), replace=False)
nulls = [nulls[i] for i in sorted(idx)]
rows += nulls; roles += ["nullpos"] * len(nulls)
print(f"{len(sel)} targets, {len(controls)} controls, {len(nulls)} nulls", flush=True)
pd.DataFrame(rows).assign(role=roles).to_csv(DATA / "run_rows.csv", index=False)
cols = ck.available_columns(Gaia, "gaiadr4.gaia_source")
memdir = DATA
out = []
for k, (row, role) in enumerate(zip(rows, roles)):
    name = row["name"]; t = time.time()
    if not (DATA / f"{name}_gaiadr4.csv").exists():
        # Download failed repeatedly on release week (archive 500 errors): record and move on
        d = {"name": name, "verdict": "no data", "role": role}; out.append(d)
        print(f"[{k+1}/{len(rows)}] {role:7s} {name:16s} no data", flush=True)
        continue
    try:
        cm = None
        f = DATA / f"{name}_hr23_members.csv"
        if f.exists(): cm = set(pd.read_csv(f)["source_id"])
        res, df = ck.analyse_cluster(Gaia, "gaiadr4.gaia_source", cols, row, cm, cache_file=DATA / f"{name}_gaiadr4.csv")
        if role != "nullpos" or res.verdict != "not recovered":
            fig = ck.plot_cluster(df, res, FIGS / f"{name}.png"); plt.close(fig)
        if "member" in df and df["member"].any():
            df[df["member"]].to_csv(DATA / f"{name}_dr4_members.csv", index=False)
    except Exception as e:
        res = ck.ClusterResult(name=name, verdict="error", notes=[str(e)[:200]])
    d = ck.result_to_row(res); d.update(role=role, cst=row["cst"], cmd_class=row["cmd_class"], logage=row["logage"], catalogue_plx=row["plx"])
    out.append(d)
    print(f"[{k+1}/{len(rows)}] {role:7s} {name:16s} {res.verdict:14s} n={res.n_members_p50:4d} {time.time()-t:5.0f}s", flush=True)
    if (k + 1) % 10 == 0 or k + 1 == len(rows):
        pd.DataFrame(out).to_csv(DATA / "full_verdicts.csv", index=False)
