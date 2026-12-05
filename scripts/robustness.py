# Robustness: re-run confirmed clusters on cached DR4 data with min_cluster_size 5, 10, 20.
import sys, warnings, numpy as np, pandas as pd; warnings.filterwarnings("ignore")
sys.path.insert(0, "."); import clusterkit as ck
from pathlib import Path
from astropy.table import Table
DATA = Path("data/dr4")
hr = Table.read(DATA / "hr23_clusters.fits").to_pandas()
dec = lambda x: x.decode() if isinstance(x, bytes) else str(x)
cat = pd.DataFrame({"name": hr["Name"].map(dec).str.strip(), "ra": hr["RA_ICRS"], "dec": hr["DE_ICRS"], "r50_deg": hr["r50"],
    "n_cat": hr["N"], "plx": hr["Plx"], "pmra": hr["pmRA"], "pmdec": hr["pmDE"]}).set_index("name")
full = pd.read_csv(DATA / "full_verdicts.csv")
todo = full[(full.role != "nullpos") & full.verdict.isin(["confirmed"])]["name"]
out = []
for name in todo:
    row = cat.loc[name].copy(); row["name"] = name
    d = {"name": name}
    for mcs in (5, 10, 20):
        res, _ = ck.analyse_cluster(None, "", [], row, None, min_cluster_size=mcs, cache_file=DATA / f"{name}_gaiadr4.csv")
        d[f"verdict_mcs{mcs}"] = res.verdict; d[f"n_mcs{mcs}"] = res.n_members_p50
    d["robust"] = all(d[f"verdict_mcs{m}"] == "confirmed" for m in (5, 10, 20))
    out.append(d); print(d, flush=True)
pd.DataFrame(out).to_csv(DATA / "robustness.csv", index=False)
