import sys, warnings, numpy as np, pandas as pd; warnings.filterwarnings("ignore")
sys.path.insert(0, "."); import clusterkit as ck
from sklearn.cluster import HDBSCAN
from sklearn.preprocessing import RobustScaler
from astropy.table import Table
hr = Table.read("data/dr4/hr23_clusters.fits").to_pandas()
dec = lambda x: x.decode() if isinstance(x, bytes) else str(x)
hr["name"] = hr["Name"].map(dec).str.strip(); hr = hr.set_index("name")
for name in sys.argv[1:]:
    r = hr.loc[name]
    raw = pd.read_csv(f"data/dr4/{name}_gaiadr4.csv"); rad = float(np.clip(3*r.r50, .3, 1.0))
    df = ck.clean_sample(raw, r.RA_ICRS, r.DE_ICRS); df = df[df.r_deg <= rad]
    X = RobustScaler().fit_transform(df[["xi","eta","pmra","pmdec","parallax"]])
    for meth in ["eom","leaf"]:
        for mcs, ms in [(5,10),(10,10),(15,10),(20,10),(10,5),(10,20)]:
            m = HDBSCAN(min_cluster_size=mcs, min_samples=ms, cluster_selection_method=meth, copy=True).fit(X)
            lab, d = ck.pick_target_group(df, m.labels_, (r.pmRA, r.pmDE), r.Plx)
            n = int(((m.labels_==lab)&(m.probabilities_>0.5)).sum()) if lab>=0 else 0
            print(name, meth, mcs, ms, "groups", m.labels_.max()+1, "match", round(d,2), "n", n, flush=True)
