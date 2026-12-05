# Re-examining under-studied open clusters with Gaia DR4

Gaia DR4 (released 2 December 2026, 66 months of data) gives proper motions about twice as precise
as DR3. This project uses it to re-test open clusters from the Hunt & Reffert (2023, A&A 673, A114)
catalogue that are:

* **new in 2023**: `NXmatches = 0`, so they match no earlier cluster (the `HSC_` objects), and nobody
  has studied them individually since;
* **marginal in DR3**: astrometric significance `CST < 5` or CMD class `< 0.5`, below the authors'
  own recommended reliability cuts;
* **within reach**: open clusters (`Type = o`) within 1.5 kpc, with 20–300 members and r50 < 0.5°.

That's 130 clusters. Gaia DR4 data could be downloaded for 122 of them. For the other 8 dense fields
the archive returned errors every time during release week.

## Result (first full run, 5 December 2026)

**12 of 122 marginal clusters are confirmed** as compact, co-moving, single-age groups in DR4. **5 of
them are robust** to the clustering settings (tier A). **0 of 55 shifted "empty" sky positions** were
confirmed, which puts the false-positive rate below about 5 % (95 % upper limit).

| Tier | Cluster | DR4 members | Distance (pc) | r50 (pc) | σ_v (km/s) | DR3 CST | DR3 CMD class |
|---|---|---|---|---|---|---|---|
| A | HSC_181  | 45 | 616 | 2.2 | 0.31 | 3.2 | 1.00 |
| A | HSC_467  | 21 | 806 | 3.8 | 0.50 | 3.3 | 1.00 |
| A | HSC_1441 | 21 | 819 | 4.4 | 0.43 | 4.8 | 0.67 |
| A | HSC_1539 | 28 | 894 | 3.7 | 1.31 | 3.9 | 0.49 |
| A | HSC_1635 | 25 | 951 | 3.4 | 0.89 | 4.4 | 0.98 |
| B | HSC_1399 | 15 | 788 | 3.4 | 0.38 | 4.3 | 0.88 |
| B | HSC_2507 | 14 | 1001 | 3.1 | 0.53 | 3.8 | 1.00 |
| B | HSC_1134 | 14 | 1071 | 0.9 | 0.82 | 6.2 | 0.05 |
| B | HSC_1039 | 12 | 1089 | 5.4 | 0.33 | 4.9 | 0.93 |
| B | HSC_564  | 13 | 1176 | 3.0 | 1.34 | 4.7 | 1.00 |
| B | HSC_1446 | 17 | 1269 | 2.1 | 0.67 | 4.7 | 0.21 |
| B | HSC_1649 | 13 | 1528 | 2.3 | 0.74 | 4.5 | 0.94 |

*Tier A*: confirmed with HDBSCAN `min_cluster_size` = 5, 10 and 20. *Tier B*: confirmed at 5 and 10.
These have fewer than 20 members, so the size-20 test cannot apply. Full parameters, including mean
position and proper motion, are in `results/confirmed_clusters.csv`. Member lists are in
`results/members/`, and diagnostic figures are in `figures/dr4/`.

The full verdict table is `results/full_verdicts.csv`: 12 confirmed, 77 uncertain, 33 not recovered,
8 without data, plus the 2 controls and 60 null positions.

**Notes from checking the figures by eye**
* HSC_181 has bright, blue upper-main-sequence members, consistent with the young catalogue age (log t ≈ 7.9).
* HSC_1441 is elongated (a ~1° chain on the sky): possibly a filament or a dissolving cluster.
* HSC_1539 has the largest dispersion among tier A, and a looser co-moving group with the same motion
  lies 3° away (see `figures/dr4/null_HSC_1539.png`). It may belong to a larger association.
* HSC_1134 and HSC_1446 had poor DR3 CMD classes (0.05 and 0.21) but show clean sequences in DR4.

## Method

`clusterkit.py`, run on every cluster by `scripts/run_full.py`:
1. Gaia DR4 cone (3 × r50, 0.3–1.0°), parallax window ±max(1 mas, 30 %), G < 19, downloaded in
   0.25° tiles with 4 parallel queries. The archive aborts jobs longer than about a minute.
2. Quality cuts: RUWE < 1.4, parallax S/N > 5, DR4 `unreliable_astrometry` = false, colour present.
3. HDBSCAN (`leaf` selection, `min_samples` = 10, `min_cluster_size` = 10) on robust-scaled
   (ξ, η, μα*, μδ, ϖ).
4. The group closest to the catalogue proper motion and parallax (within 1.5 mas/yr and 0.5 mas).
5. **Confirmed** if: ≥ 12 members with p > 0.5; colour–magnitude sequence width < 0.35 mag; internal
   velocity dispersion < 3 km/s; members centred (centroid offset < 0.25 of the cone radius) and
   concentrated (median radius < 0.5 of the cone radius).

### Validation
* **Controls.** Blanco 1 and NGC 2516 are both confirmed. With `leaf` selection, big clusters split
  into sub-groups, so control member counts are lower limits.
* **False positives.** For 60 randomly chosen clusters, the same pipeline ran 3° away in galactic
  longitude (same latitude, same catalogue motion and parallax). Before the centring test was added,
  2 of these null positions were "confirmed". Both were *other* real co-moving groups at the edge of
  the cone, not noise. With the centring test, 0 of 55 nulls are confirmed (5 had no data).
* **Robustness.** The first version used HDBSCAN's default `eom` selection, and verdicts flipped with
  `min_cluster_size`, even for NGC 2516. `scripts/sensitivity.py` shows why: `eom` merges a small cluster
  into its parent group depending on the setting. Switching to `leaf` (the choice of Hunt & Reffert)
  made the verdicts stable. All runs were redone after the switch, including the null test.

### Known limitations
* G < 19 and cones ≤ 1° recover only part of the catalogue membership. Member counts are lower limits.
* Parallaxes are not yet corrected with DR4's `tentative_parallax_bias`. Distances are 1/ϖ.
* No isochrone ages yet. Ages above are the DR3 catalogue values.
* "Not recovered" does not mean "not real".
* Hunt & Reffert are likely to publish their own DR4 catalogue: compare before claiming anything final.

## Repository
| Path | Content |
|---|---|
| `clusterkit.py` | the pipeline |
| `scripts/run_full.py` | full run: targets, controls, null positions (resumable; caches in `data/`) |
| `scripts/robustness.py`, `scripts/sensitivity.py` | HDBSCAN-setting tests |
| `03_dr4_understudied_clusters.ipynb` | walk-through notebook (pilot, 25 clusters) |
| `01_…`, `02_…` notebooks | method development on the Pleiades with Gaia DR3 |
| `results/pilot_v0/` | first pilot, superseded |

```bash
pip install -r requirements.txt
python scripts/run_full.py        # downloads to data/ (not committed); about 1 min per cluster
python scripts/robustness.py
```

## Credits
Gaia Collaboration (2026), Gaia DR4. This work has made use of data from the ESA mission Gaia,
processed by the Gaia DPAC. Hunt & Reffert (2023), A&A 673, A114, via VizieR (CfA mirror).
