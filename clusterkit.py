"""
clusterkit: re-examine open clusters with Gaia DR4.

Used by notebook 03_dr4_understudied_clusters.ipynb. Every function is self-contained and
documented, so the module can also be imported from a script.

Pipeline for one cluster
------------------------
1. Cone query of gaiadr4.gaia_source around the catalogue position, in a parallax window.
2. Quality cuts (RUWE, parallax S/N, photometry present).
3. HDBSCAN in 5-D (tangent-plane position, proper motion, parallax), robustly scaled.
4. Pick the HDBSCAN group closest to the catalogue proper motion and parallax.
5. Measure: number of members, mean astrometry, distance, physical size, internal PM dispersion,
   CMD sequence width, overlap with the published (DR3-based) member list.
6. Give a verdict: "confirmed", "uncertain" or "not recovered".
"""
from __future__ import annotations

import time
from pathlib import Path
from dataclasses import dataclass, field, asdict

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.table import Table
from sklearn.cluster import HDBSCAN
from sklearn.preprocessing import RobustScaler

# Colours used in every figure (colour-blind safe)
FIELD_C, CLUSTER_C, ACCENT_C = "#9c9c9c", "#257de0", "#f47230"

# Columns we want from gaia_source. Only the ones that exist in the release are requested.
WANTED_COLUMNS = [
    "source_id", "ra", "dec", "parallax", "parallax_error", "parallax_over_error",
    "pmra", "pmra_error", "pmdec", "pmdec_error", "ruwe",
    "phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag", "bp_rp",
    "phot_bp_rp_excess_factor", "radial_velocity", "radial_velocity_error",
    "non_single_star",
]


# --------------------------------------------------------------------------------------------
# Small helpers
# --------------------------------------------------------------------------------------------
def find_column(columns, candidates) -> str | None:
    """Return the first column (case-insensitive) that matches one of the candidate names."""
    lower = {c.lower(): c for c in columns}
    for cand in candidates:
        if cand.lower() in lower:
            return lower[cand.lower()]
    return None


def robust_std(x) -> float:
    """1.4826 * median absolute deviation: a standard deviation that ignores outliers."""
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]
    if len(x) == 0:
        return np.nan
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def retry(func, *args, tries: int = 3, wait_s: float = 10.0, **kwargs):
    """Call func, retrying with a growing pause on network errors."""
    for attempt in range(1, tries + 1):
        try:
            return func(*args, **kwargs)
        except Exception as exc:  # noqa: BLE001 (any network/HTTP error)
            print(f"    attempt {attempt}/{tries} failed: {type(exc).__name__}: {exc}")
            if attempt == tries:
                raise
            time.sleep(wait_s * attempt)


# --------------------------------------------------------------------------------------------
# Gaia archive access
# --------------------------------------------------------------------------------------------
def available_columns(gaia, table: str) -> list[str]:
    """List the columns of an archive table (so the query never asks for a missing column)."""
    meta = retry(gaia.load_table, table)
    return [c.name for c in meta.columns]


def pick_gaia_table(gaia, preferred=("gaiadr4.gaia_source", "gaiadr3.gaia_source")) -> tuple[str, list[str]]:
    """Use DR4 if the archive serves it, otherwise fall back to DR3 (and say so loudly)."""
    for table in preferred:
        try:
            cols = available_columns(gaia, table)
            print(f"Using {table} ({len(cols)} columns)")
            return table, cols
        except Exception as exc:  # noqa: BLE001
            print(f"{table} not available: {exc}")
    raise RuntimeError("No Gaia source table available")


def build_cone_query(table: str, columns: list[str], ra: float, dec: float, radius_deg: float,
                     plx_min: float, plx_max: float, g_max: float = 19.0) -> str:
    """ADQL cone search with a parallax window and a magnitude limit."""
    cols = [c for c in WANTED_COLUMNS if c in {x.lower() for x in columns}]
    return f"""
SELECT {', '.join(cols)}
FROM {table}
WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {radius_deg:.4f}))
  AND parallax BETWEEN {plx_min:.4f} AND {plx_max:.4f}
  AND phot_g_mean_mag < {g_max}
  AND pmra IS NOT NULL
"""


TILE_R = 0.25  # degrees; 0.25 worked for every field on release week (larger tiles timed out)


def tile_centers(ra: float, dec: float, radius: float, tile_r: float | None = None) -> list[tuple[float, float, float]]:
    """Cover a cone with smaller overlapping cones on a hexagonal grid.

    Large cones near the Galactic plane time out on the archive (it aborts jobs after about a
    minute), while 0.5-degree cones return in seconds. Returns (ra, dec, r) for each tile.
    """
    tile_r = TILE_R if tile_r is None else tile_r
    if radius <= tile_r:
        return [(ra, dec, radius)]
    center = SkyCoord(ra * u.deg, dec * u.deg)
    step = tile_r * np.sqrt(3)            # hex spacing that leaves no gaps
    n = int(np.ceil(radius / step)) + 1
    tiles = []
    for i in range(-n, n + 1):
        for j in range(-n, n + 1):
            x = step * (i + 0.5 * (j % 2))
            y = step * j * np.sqrt(3) / 2
            if np.hypot(x, y) <= radius + tile_r * 0.9:
                c = SkyCoord(lon=x * u.deg, lat=y * u.deg, frame=center.skyoffset_frame()).icrs
                tiles.append((c.ra.deg, c.dec.deg, tile_r))
    return tiles


N_WORKERS = 4    # parallel tile queries; 3-4 is polite to a public archive


def query_tiles(table: str, columns: list[str], tiles, plx_min: float, plx_max: float,
                g_max: float) -> pd.DataFrame:
    """Download several tiles in parallel (one archive client per thread) and merge them."""
    from concurrent.futures import ThreadPoolExecutor
    from astroquery.gaia import GaiaClass

    def one(tile):
        client = GaiaClass()
        client.ROW_LIMIT = -1
        return query_cone(client, build_cone_query(table, columns, *tile, plx_min, plx_max, g_max))

    with ThreadPoolExecutor(N_WORKERS) as pool:
        parts = list(pool.map(one, tiles))
    return pd.concat(parts, ignore_index=True).drop_duplicates("source_id")


def shifted_null_row(row: pd.Series, shift_deg: float = 3.0, sign: int = 1) -> pd.Series:
    """A fake catalogue entry for the false-positive test.

    Same proper motion, parallax and size as the real cluster, but moved `shift_deg` along galactic
    longitude (same latitude, so a similar field density). The pipeline should NOT find a cluster
    there; every "confirmed" verdict at a null position is a false positive.
    """
    c = SkyCoord(row["ra"] * u.deg, row["dec"] * u.deg).galactic
    b = c.b.deg
    new = SkyCoord(l=(c.l.deg + sign * shift_deg / max(np.cos(np.deg2rad(b)), 0.2)) * u.deg,
                   b=b * u.deg, frame="galactic").icrs
    out = row.copy()
    out["ra"], out["dec"] = new.ra.deg, new.dec.deg
    out["name"] = f"null_{row['name']}"
    return out


def query_cone(gaia, adql: str) -> pd.DataFrame:
    """Run an asynchronous ADQL job and return a pandas DataFrame with lower-case columns."""
    job = retry(gaia.launch_job_async, adql, dump_to_file=False, verbose=False)
    df = job.get_results().to_pandas()
    df.columns = [c.lower() for c in df.columns]
    return df


# --------------------------------------------------------------------------------------------
# Cleaning and clustering
# --------------------------------------------------------------------------------------------
def clean_sample(df: pd.DataFrame, ra0: float, dec0: float) -> pd.DataFrame:
    """Quality cuts and derived columns (same reasoning as notebook 02)."""
    ok = (df["ruwe"] < 1.4) & (df["parallax_over_error"] > 5)
    ok &= df[["phot_g_mean_mag", "bp_rp"]].notna().all(axis=1)
    out = df[ok].copy()
    center = SkyCoord(ra0 * u.deg, dec0 * u.deg)
    stars = SkyCoord(out["ra"].values * u.deg, out["dec"].values * u.deg)
    off = stars.transform_to(center.skyoffset_frame())
    out["xi"], out["eta"] = off.lon.deg, off.lat.deg
    out["r_deg"] = stars.separation(center).deg
    out["abs_g"] = out["phot_g_mean_mag"] + 5 * np.log10(out["parallax"].clip(lower=1e-3)) - 10
    return out


def run_hdbscan(df: pd.DataFrame, min_cluster_size: int = 10, min_samples: int = 10) -> np.ndarray:
    """HDBSCAN on robust-scaled (xi, eta, pmra, pmdec, parallax). Returns labels and probabilities."""
    X = RobustScaler().fit_transform(df[["xi", "eta", "pmra", "pmdec", "parallax"]])
    # "leaf" selection, as in Hunt & Reffert (2023). The default "excess of mass" selection merged
    # small clusters into their parent group or not depending on min_cluster_size, so verdicts
    # flipped with the setting; with "leaf" they are stable (see the robustness test).
    model = HDBSCAN(min_cluster_size=min_cluster_size, min_samples=min_samples,
                    cluster_selection_method="leaf", copy=True)
    model.fit(X)
    return model.labels_, model.probabilities_


def pick_target_group(df: pd.DataFrame, labels: np.ndarray, pm_ref, plx_ref, pm_tol=1.5, plx_tol=0.5):
    """Choose the HDBSCAN group whose median astrometry is closest to the catalogue values.

    The distance is in units of the tolerances, so a group 1.5 mas/yr away in PM counts like one
    0.5 mas away in parallax. Returns (label, normalised distance); label -1 means nothing matched.
    """
    best, best_d = -1, np.inf
    for lab in np.unique(labels[labels >= 0]):
        g = df[labels == lab]
        d = np.sqrt(((g["pmra"].median() - pm_ref[0]) / pm_tol) ** 2
                    + ((g["pmdec"].median() - pm_ref[1]) / pm_tol) ** 2
                    + ((g["parallax"].median() - plx_ref) / plx_tol) ** 2)
        if d < best_d:
            best, best_d = lab, d
    # Above 1 the group is more than one tolerance away (e.g. > 0.5 mas in parallax): in tests on
    # real DR4 data such matches were always a slice of the field, not the catalogued cluster.
    return (best, best_d) if best_d < 1.0 else (-1, best_d)


def centring(members: pd.DataFrame, radius: float) -> tuple[float, float]:
    """How well the members sit on the catalogue position, as fractions of the cone radius.

    Returns (centroid offset / radius, median member distance from centre / radius). The
    false-positive test showed why this matters: at shifted, empty positions HDBSCAN sometimes
    finds a *different* real co-moving group at the edge of the cone, or a loose association
    spread over the whole cone. Members spread uniformly over the cone have a median radius of
    about 0.71 of the cone radius.
    """
    off = np.hypot(members["xi"].mean(), members["eta"].mean()) / radius
    return float(off), float(np.median(members["r_deg"]) / radius)


def cmd_width(members: pd.DataFrame) -> float:
    """Robust scatter (mag) of members about a smooth fit to the main sequence.

    A real coeval cluster has a narrow sequence (around 0.1-0.2 mag, plus binaries). A chance
    grouping of field stars of all ages gives a much broader band.
    """
    m = members[(members["bp_rp"] > 0.3) & (members["bp_rp"] < 3.0)]
    if len(m) < 8:
        return np.nan
    coeff = np.polyfit(m["bp_rp"], m["abs_g"], 3)
    return robust_std(m["abs_g"] - np.polyval(coeff, m["bp_rp"]))


# --------------------------------------------------------------------------------------------
# One cluster from start to finish
# --------------------------------------------------------------------------------------------
@dataclass
class ClusterResult:
    name: str
    verdict: str = "not run"
    n_field: int = 0
    n_members: int = 0
    n_members_p50: int = 0
    ra: float = np.nan
    dec: float = np.nan
    pmra: float = np.nan
    pmdec: float = np.nan
    parallax: float = np.nan
    parallax_err_mean: float = np.nan
    distance_pc: float = np.nan
    r50_pc: float = np.nan
    pm_disp_kms: float = np.nan
    cmd_width_mag: float = np.nan
    overlap_with_catalogue: float = np.nan
    match_distance: float = np.nan
    cone_radius_deg: float = np.nan
    centre_offset_frac: float = np.nan
    member_r50_frac: float = np.nan
    catalogue_n: float = np.nan
    catalogue_plx: float = np.nan
    gaia_table: str = ""
    notes: list = field(default_factory=list)


def judge(res: ClusterResult) -> str:
    """Simple, transparent rules. Edit the thresholds and re-run; they are not sacred.

    confirmed     : at least 12 members with p > 0.5, a narrow CMD (< 0.35 mag), a velocity
                    dispersion below 3 km/s (plausible for a bound open cluster), and members
                    centred on the catalogue position (offset < 0.25 and median radius < 0.5 of
                    the cone radius)
    uncertain     : recovered, but fails one of those tests
    not recovered : HDBSCAN finds no group near the catalogue astrometry
    """
    if res.n_members == 0:
        return "not recovered"
    tests = [res.n_members_p50 >= 12,
             np.isfinite(res.cmd_width_mag) and res.cmd_width_mag < 0.35,
             np.isfinite(res.pm_disp_kms) and res.pm_disp_kms < 3.0,
             # centred on the catalogue position and concentrated (see centring())
             np.isfinite(res.centre_offset_frac) and res.centre_offset_frac < 0.25,
             np.isfinite(res.member_r50_frac) and res.member_r50_frac < 0.5]
    return "confirmed" if all(tests) else "uncertain"


def analyse_cluster(gaia, table: str, columns: list[str], row: pd.Series, cat_members: set | None = None,
                    g_max: float = 19.0, min_cluster_size: int = 10, cache_file=None):
    """Run the full pipeline for one catalogue row. Returns (ClusterResult, cleaned DataFrame)."""
    res = ClusterResult(name=row["name"], gaia_table=table,
                        catalogue_n=row.get("n_cat", np.nan), catalogue_plx=row["plx"])
    # Search radius: 3x the catalogue half-number radius, between 0.3 and 1.0 deg. Large enough to
    # see the cluster against its surroundings, small enough for the archive to answer quickly.
    radius = float(np.clip(3 * row["r50_deg"], 0.3, 1.0))
    # Parallax window: +-1 mas, but at least +-30 % for nearby clusters
    half = max(1.0, 0.3 * row["plx"])
    if cache_file is not None and Path(cache_file).exists():
        raw = pd.read_csv(cache_file)
    else:
        raw = query_tiles(table, columns, tile_centers(row["ra"], row["dec"], radius),
                          max(row["plx"] - half, 0.05), row["plx"] + half, g_max)
        if cache_file is not None:
            raw.to_csv(cache_file, index=False)
    df = clean_sample(raw, row["ra"], row["dec"])
    df = df[df["r_deg"] <= radius].copy()     # tiles overshoot the circle slightly
    res.n_field = len(df)
    if len(df) < 3 * min_cluster_size:
        res.verdict = "not recovered"
        res.notes.append("too few stars in the cone")
        return res, df

    labels, prob = run_hdbscan(df, min_cluster_size=min_cluster_size, min_samples=10)
    lab, dist = pick_target_group(df, labels, (row["pmra"], row["pmdec"]), row["plx"])
    res.match_distance = float(dist)
    df["member"] = labels == lab if lab >= 0 else False
    df["prob"] = np.where(df["member"], prob, 0.0)
    mem = df[df["member"]]
    res.n_members = len(mem)
    res.n_members_p50 = int((mem["prob"] > 0.5).sum())
    if res.n_members == 0:
        res.verdict = "not recovered"
        return res, df

    # Statistics use only high-probability members: low-probability stars on the edge of an
    # HDBSCAN group are mostly field interlopers and would inflate the CMD width and dispersion.
    mem = mem[mem["prob"] > 0.5]
    if len(mem) < 5:
        res.verdict = "uncertain"
        res.notes.append("fewer than 5 members with p > 0.5")
        return res, df
    res.ra, res.dec = mem["ra"].mean(), mem["dec"].mean()
    res.pmra, res.pmdec = mem["pmra"].median(), mem["pmdec"].median()
    res.parallax = mem["parallax"].median()
    res.parallax_err_mean = mem["parallax_error"].median() / np.sqrt(len(mem))
    res.distance_pc = 1000.0 / res.parallax
    res.r50_pc = np.deg2rad(np.median(mem["r_deg"])) * res.distance_pc
    # Internal dispersion: robust PM scatter minus the median measurement error, in km/s
    pm_sc = np.hypot(robust_std(mem["pmra"]), robust_std(mem["pmdec"])) / np.sqrt(2)
    pm_err = np.median(np.hypot(mem["pmra_error"], mem["pmdec_error"])) / np.sqrt(2)
    res.pm_disp_kms = 4.74047 * np.sqrt(max(pm_sc**2 - pm_err**2, 0)) / res.parallax
    res.cmd_width_mag = cmd_width(mem)
    res.cone_radius_deg = radius
    res.centre_offset_frac, res.member_r50_frac = centring(mem, radius)
    if cat_members:
        res.overlap_with_catalogue = len(set(mem["source_id"]) & cat_members) / len(cat_members)
    res.verdict = judge(res)
    return res, df


def plot_cluster(df: pd.DataFrame, res: ClusterResult, path=None):
    """Four-panel diagnostic figure: sky, proper motions, parallax, colour-magnitude."""
    mem = df[df.get("member", False) == True]  # noqa: E712
    fld = df[df.get("member", False) != True]  # noqa: E712
    fig, ax = plt.subplots(1, 4, figsize=(17, 4.2))

    ax[0].scatter(fld["xi"], fld["eta"], s=2, color=FIELD_C, alpha=0.4, rasterized=True)
    ax[0].scatter(mem["xi"], mem["eta"], s=8, color=CLUSTER_C, rasterized=True)
    ax[0].set(xlabel=r"$\xi$ (deg)", ylabel=r"$\eta$ (deg)", title="Sky")
    ax[0].invert_xaxis(); ax[0].set_aspect("equal", adjustable="datalim")

    ax[1].scatter(fld["pmra"], fld["pmdec"], s=2, color=FIELD_C, alpha=0.4, rasterized=True)
    ax[1].scatter(mem["pmra"], mem["pmdec"], s=8, color=CLUSTER_C, rasterized=True)
    if len(mem):
        cx, cy = mem["pmra"].median(), mem["pmdec"].median()
        ax[1].set_xlim(cx - 8, cx + 8); ax[1].set_ylim(cy - 8, cy + 8)
    ax[1].set(xlabel=r"$\mu_{\alpha*}$ (mas/yr)", ylabel=r"$\mu_\delta$ (mas/yr)", title="Proper motion")

    bins = np.linspace(df["parallax"].min(), df["parallax"].max(), 50)
    ax[2].hist([fld["parallax"], mem["parallax"]], bins=bins, stacked=True, histtype="stepfilled",
               color=[FIELD_C, CLUSTER_C], edgecolor="none", label=["Field", "Members"])
    ax[2].set(xlabel="Parallax (mas)", ylabel="Stars", title="Parallax")
    ax[2].legend(frameon=False)

    ax[3].scatter(fld["bp_rp"], fld["phot_g_mean_mag"], s=2, color=FIELD_C, alpha=0.3, rasterized=True)
    ax[3].scatter(mem["bp_rp"], mem["phot_g_mean_mag"], s=8, color=CLUSTER_C, rasterized=True)
    ax[3].invert_yaxis()
    ax[3].set(xlabel=r"$G_{BP}-G_{RP}$ (mag)", ylabel="G (mag)", title="Colour-magnitude")

    fig.suptitle(f"{res.name}: {res.verdict}, {res.n_members} members, d = {res.distance_pc:.0f} pc, "
                 f"CMD width {res.cmd_width_mag:.2f} mag", y=1.03)
    if path is not None:
        fig.savefig(path, bbox_inches="tight", dpi=130)
    return fig


def result_to_row(res: ClusterResult) -> dict:
    d = asdict(res)
    d["notes"] = "; ".join(d["notes"])
    return d
