# Re-examining under-studied open clusters with Gaia DR4

Gaia DR4 (released 2 December 2026, 66 months of data) gives proper motions about twice as precise
as DR3. This project uses it to re-test open clusters from the Hunt & Reffert (2023) catalogue that
were **new in 2023** (no match to any earlier cluster) and **marginal in DR3** (astrometric
significance CST < 5 or CMD class < 0.5), and that nobody has studied individually since.

For each cluster the pipeline (`clusterkit.py`):
1. downloads a Gaia DR4 cone in a parallax window, in 0.25° tiles (the archive aborts long jobs);
2. applies quality cuts (RUWE < 1.4, parallax S/N > 5, DR4 `unreliable_astrometry` flag);
3. runs HDBSCAN on position, proper motion and parallax;
4. picks the group matching the catalogue astrometry;
5. measures members, distance, size, internal velocity dispersion and colour–magnitude sequence width;
6. gives a transparent verdict: confirmed, uncertain or not recovered.

## Status: pilot (25 clusters + 2 controls)

| Verdict | Clusters |
|---|---|
| Confirmed (checked by eye) | HSC_181, HSC_467, HSC_505 |
| Strong candidate | HSC_1755 |
| Uncertain | 11 (incl. HSC_1346, downgraded by eye: split proper-motion clump) |
| Not recovered | 11 |

Both controls (Blanco 1, NGC 2516) are confirmed. Full table: `results/dr4_cluster_verdicts.csv`.
Member lists for the four best clusters are in `results/`, and diagnostic figures are in `figures/dr4/`.

**Not yet done:** false-positive test on shifted sky positions, verdict robustness to HDBSCAN
settings, DR4 parallax-bias correction, isochrone ages, and scaling to all ~250 marginal compact clusters.

## Notebooks
1. `01_scope_and_data_collection.ipynb`: method development on the Pleiades with Gaia DR3
2. `02_cleaning_and_eda.ipynb`: quality cuts and exploratory analysis (Pleiades)
3. `03_dr4_understudied_clusters.ipynb`: the DR4 re-examination

## Run
```bash
pip install -r requirements.txt
jupyter notebook 03_dr4_understudied_clusters.ipynb
```
Downloads are cached in `data/` (not committed). On release week a cluster takes 1–5 minutes.

## Credits
Gaia Collaboration (2026), Gaia DR4. Hunt & Reffert (2023), A&A 673, A114, via VizieR (CDS / CfA mirror).
This work has made use of data from the ESA mission Gaia, processed by the Gaia DPAC.
