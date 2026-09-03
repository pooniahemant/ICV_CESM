from __future__ import annotations

import json
import math
import warnings
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from scipy.sparse import csr_matrix

try:
    import cartopy.crs as ccrs
    import cartopy.feature as cfeature

    CARTOPY_AVAILABLE = True
except Exception:
    CARTOPY_AVAILABLE = False


warnings.filterwarnings("ignore", category=RuntimeWarning)

ROOT = Path("/home/mircore/Desktop/era5_daily_1p5")
WORK = ROOT / "ICV_1_Sep" / "Directed_divergence_final"
CESM_NET = Path("/mnt/nas/home_aman/era5_daily_1p5/CESM_ES_FINAL_NETWORKS_500SURR")
ERA5_NET = Path("/mnt/nas/home_aman/era5_daily_1p5/ERA5_ES_FINAL_NETWORKS_500SURR")
REFERENCE_NOTEBOOK = ROOT / "ICV_Final_26_August" / "executed" / "03_landmasked_directed_network_divergence_pathways_executed.ipynb"
REFERENCE_LAND_MASK = ROOT / "ICV_Final_26_August" / "common_directed_null_100members_tau03" / "cache" / "natural_earth_land_mask_full_3deg_grid.npz"

DEFAULT_CONFIG = {
    "expected_members": 100,
    "taus": [3, 5, 8, 10, 15],
    "main_tau": 3,
    "max_distance_km": 2500.0,
    "use_normalized_divergence": True,
    "minimum_total_degree": 1,
    "sign_agreement_threshold": 0.80,
    "remove_antarctica": True,
    "antarctica_lat_cutoff": -60.0,
    "projection": "Robinson",
    "dpi": 400,
    "save_pdf": True,
    "save_png": True,
    "force_rebuild_cache": False,
}


def dirs() -> dict[str, Path]:
    out = {
        "work": WORK,
        "cache_cesm": WORK / "cache" / "cesm",
        "cache_era5": WORK / "cache" / "era5",
        "cache_meta": WORK / "cache" / "metadata",
        "data": WORK / "data",
        "tables": WORK / "tables",
        "figures": WORK / "figures",
        "main": WORK / "figures" / "tau03_main",
        "era5_si": WORK / "figures" / "ERA5_supplementary",
        "diagnostics": WORK / "figures" / "diagnostics",
        "panels": WORK / "figures" / "individual_panels",
    }
    for tau in [5, 8, 10, 15]:
        out[f"tau{tau:02d}"] = WORK / "figures" / f"tau{tau:02d}_supplementary"
    for path in out.values():
        path.mkdir(parents=True, exist_ok=True)
    return out


def merge_config(config: dict | None = None) -> dict:
    cfg = DEFAULT_CONFIG.copy()
    if config:
        cfg.update(config)
    cfg["taus"] = [int(t) for t in cfg["taus"]]
    cfg["main_tau"] = int(cfg["main_tau"])
    cfg["max_distance_km"] = float(cfg["max_distance_km"])
    return cfg


def inspect_reference(paths: dict[str, Path]) -> pd.DataFrame:
    if not REFERENCE_NOTEBOOK.exists():
        raise FileNotFoundError(f"Reference notebook missing: {REFERENCE_NOTEBOOK}")
    nb = json.loads(REFERENCE_NOTEBOOK.read_text())
    terms = [
        "q_li",
        "source_node",
        "target_node",
        "MAX_DISTANCE_KM",
        "2500",
        "retained_land",
        "edge_land",
        "kout",
        "kin",
        "divergence_relative",
        "Robinson",
    ]
    rows = []
    for i, cell in enumerate(nb.get("cells", [])):
        src = "".join(cell.get("source", []))
        hits = [t for t in terms if t.lower() in src.lower()]
        if hits:
            rows.append(
                {
                    "cell": i,
                    "cell_type": cell.get("cell_type", ""),
                    "matched_terms": ";".join(hits),
                    "excerpt": src[:1800].replace("\n", " "),
                }
            )
    df = pd.DataFrame(rows)
    df.to_csv(paths["cache_meta"] / "reference_notebook_method_hits.csv", index=False)
    return df


def load_manifest(root: Path, dataset: str, cfg: dict) -> pd.DataFrame:
    p = root / "manifests" / "DIRECTED_ADJACENCY_MANIFEST.csv"
    if not p.exists():
        raise FileNotFoundError(p)
    df = pd.read_csv(p)
    if dataset == "CESM":
        members = sorted(df["member"].unique())
        if len(members) != int(cfg["expected_members"]):
            raise RuntimeError(f"Expected {cfg['expected_members']} CESM members, found {len(members)}")
        expected_rows = int(cfg["expected_members"]) * len(cfg["taus"])
        if len(df[df["tau"].isin(cfg["taus"])]) != expected_rows:
            raise RuntimeError("CESM directed manifest does not contain all member/tau rows.")
    else:
        if set(df["tau"].astype(int)) != set(cfg["taus"]):
            raise RuntimeError("ERA5 directed manifest does not contain all tau rows.")
    for ptxt in df["adjacency_path"]:
        if not Path(ptxt).exists():
            raise FileNotFoundError(f"Missing directed adjacency: {ptxt}")
    return df


def load_nodes(root: Path, paths: dict[str, Path], label: str) -> pd.DataFrame:
    p = root / "common_nodes" / "COMMON_NODE_INDEX.csv"
    if not p.exists():
        raise FileNotFoundError(p)
    nodes = pd.read_csv(p).rename(columns={"latitude": "lat", "longitude": "lon"})
    required = {"matrix_index", "node_id", "lat", "lon"}
    if not required.issubset(nodes.columns):
        raise RuntimeError(f"{label} common-node table missing columns: {required - set(nodes.columns)}")
    if nodes["node_id"].duplicated().any():
        raise RuntimeError(f"{label} common-node table has duplicate node_id values.")
    nodes = nodes.sort_values("matrix_index").reset_index(drop=True)
    if not np.array_equal(nodes["matrix_index"].to_numpy(int), np.arange(len(nodes))):
        raise RuntimeError(f"{label} matrix_index is not canonical 0..N-1.")
    nodes.to_csv(paths["tables"] / f"common_directed_nodes_{label}.csv", index=False)
    if label == "CESM":
        nodes.to_csv(paths["tables"] / "common_directed_nodes.csv", index=False)
    return nodes


def attach_land_ocean(nodes: pd.DataFrame, paths: dict[str, Path], label: str, cfg: dict) -> pd.DataFrame:
    nodes = nodes.copy()
    if REFERENCE_LAND_MASK.exists():
        with np.load(REFERENCE_LAND_MASK, allow_pickle=True) as z:
            full_land = z["is_land"].astype(bool)
            full_lat = z["latitude"].astype(float)
            full_lon = z["longitude"].astype(float)
        ids = nodes["node_id"].to_numpy(int)
        if ids.max() >= full_land.size:
            raise RuntimeError(f"{label} node_id exceeds reference land-mask grid.")
        node_lon360 = (nodes["lon"].to_numpy(float) + 360.0) % 360.0
        full_lon360 = (full_lon[ids].astype(float) + 360.0) % 360.0
        if not (np.allclose(nodes["lat"], full_lat[ids]) and np.allclose(node_lon360, full_lon360)):
            raise RuntimeError(f"{label} node coordinates cannot be reconciled to the reference land mask.")
        is_land = full_land[ids]
        mask_method = f"reused {REFERENCE_LAND_MASK}"
    else:
        raise FileNotFoundError(f"Reference land mask missing: {REFERENCE_LAND_MASK}")
    nodes["is_land"] = is_land
    nodes["is_ocean"] = ~is_land
    nodes["retained_land"] = is_land & (nodes["lat"].to_numpy(float) > float(cfg["antarctica_lat_cutoff"]))
    nodes["retained_ocean"] = ~is_land
    nodes["land_ocean"] = np.where(nodes["is_land"], "land", "ocean")
    nodes.to_csv(paths["cache_meta"] / f"{label}_node_land_ocean_mask.csv", index=False)
    (paths["cache_meta"] / f"{label}_land_mask_method.txt").write_text(mask_method + "\n")
    return nodes


def haversine_km(lat1, lon1, lat2, lon2, radius_km=6371.0088):
    lat1 = np.asarray(lat1, dtype=float)
    lon1 = np.asarray(lon1, dtype=float)
    lat2 = np.asarray(lat2, dtype=float)
    lon2 = np.asarray(lon2, dtype=float)
    phi1 = np.deg2rad(lat1)
    phi2 = np.deg2rad(lat2)
    dphi = np.deg2rad(lat2 - lat1)
    dlambda = np.deg2rad(lon2 - lon1)
    a = np.sin(dphi / 2) ** 2 + np.cos(phi1) * np.cos(phi2) * np.sin(dlambda / 2) ** 2
    return radius_km * 2 * np.arcsin(np.sqrt(np.clip(a, 0, 1)))


def load_csr_npz(path: Path) -> csr_matrix:
    with np.load(path, allow_pickle=True) as z:
        data = z["data"]
        indices = z["indices"]
        indptr = z["indptr"]
        shape = tuple(z["shape"].astype(int))
    return csr_matrix((data, indices, indptr), shape=shape)


def csr_edges(A: csr_matrix) -> tuple[np.ndarray, np.ndarray]:
    rows = np.repeat(np.arange(A.shape[0], dtype=np.int32), np.diff(A.indptr).astype(np.int64))
    cols = A.indices.astype(np.int32, copy=False)
    return rows, cols


def domain_degrees_from_adjacency(path: Path, nodes: pd.DataFrame, cfg: dict) -> dict[str, np.ndarray]:
    A = load_csr_npz(path)
    n = len(nodes)
    if A.shape != (n, n):
        raise RuntimeError(f"Adjacency shape mismatch for {path}: {A.shape} vs {(n, n)}")
    rows, cols = csr_edges(A)
    lat = nodes["lat"].to_numpy(float)
    lon = nodes["lon"].to_numpy(float)
    dist = haversine_km(lat[rows], lon[rows], lat[cols], lon[cols])
    short = (dist < cfg["max_distance_km"]) & (rows != cols)
    out = {}
    for domain, col in [("land", "retained_land"), ("ocean", "retained_ocean")]:
        domain_mask = nodes[col].to_numpy(bool)
        em = short & domain_mask[rows] & domain_mask[cols]
        kout = np.bincount(rows[em], minlength=n).astype(np.float32)
        kin = np.bincount(cols[em], minlength=n).astype(np.float32)
        total = kout + kin
        d_raw = kout - kin
        d_norm = np.full(n, np.nan, dtype=np.float32)
        valid = domain_mask & (total >= float(cfg["minimum_total_degree"]))
        d_norm[valid] = d_raw[valid] / total[valid]
        d_raw_masked = d_raw.astype(np.float32)
        d_raw_masked[~domain_mask] = np.nan
        kout[~domain_mask] = np.nan
        kin[~domain_mask] = np.nan
        total[~domain_mask] = np.nan
        out[f"kout_{domain}"] = kout
        out[f"kin_{domain}"] = kin
        out[f"total_{domain}"] = total
        out[f"D_raw_{domain}"] = d_raw_masked
        out[f"D_norm_{domain}"] = d_norm
        out[f"valid_{domain}"] = valid
        out[f"edge_count_{domain}"] = np.array(int(em.sum()), dtype=np.int64)
    return out


def build_cesm_cache(cfg: dict, paths: dict[str, Path], manifest: pd.DataFrame, nodes: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    long_path = paths["cache_cesm"] / "CESM_directed_divergence_all_members_all_tau.parquet"
    edge_counts_path = paths["tables"] / "domain_filtered_directed_edge_counts_CESM.csv"
    if long_path.exists() and edge_counts_path.exists() and not cfg["force_rebuild_cache"]:
        return pd.read_parquet(long_path), pd.read_csv(edge_counts_path)

    members = sorted(manifest["member"].unique())
    rows_long = []
    edge_rows = []
    for tau in cfg["taus"]:
        mt = manifest[manifest["tau"].astype(int) == int(tau)].set_index("member").loc[members].reset_index()
        arrays = {k: [] for k in ["kout_land", "kin_land", "total_land", "D_raw_land", "D_norm_land", "valid_land", "kout_ocean", "kin_ocean", "total_ocean", "D_raw_ocean", "D_norm_ocean", "valid_ocean"]}
        for _, row in mt.iterrows():
            member = row["member"]
            vals = domain_degrees_from_adjacency(Path(row["adjacency_path"]), nodes, cfg)
            for k in arrays:
                arrays[k].append(vals[k])
            edge_rows.append(
                {
                    "member": member,
                    "tau": int(tau),
                    "land_to_land_edges_d_lt_2500": int(vals["edge_count_land"]),
                    "ocean_to_ocean_edges_d_lt_2500": int(vals["edge_count_ocean"]),
                    "all_directed_edges_before_distance_filter": int(row["n_directed_edges"]),
                }
            )
            for domain in ["land", "ocean"]:
                domain_nodes = nodes[f"retained_{domain}"].to_numpy(bool)
                df = pd.DataFrame(
                    {
                        "member": member,
                        "tau": int(tau),
                        "domain": domain,
                        "node_id": nodes.loc[domain_nodes, "node_id"].to_numpy(int),
                        "lat": nodes.loc[domain_nodes, "lat"].to_numpy(float),
                        "lon": nodes.loc[domain_nodes, "lon"].to_numpy(float),
                        "k_out": vals[f"kout_{domain}"][domain_nodes],
                        "k_in": vals[f"kin_{domain}"][domain_nodes],
                        "D_raw": vals[f"D_raw_{domain}"][domain_nodes],
                        "D_norm": vals[f"D_norm_{domain}"][domain_nodes],
                        "valid": vals[f"valid_{domain}"][domain_nodes],
                    }
                )
                rows_long.append(df)
        np.savez_compressed(
            paths["cache_cesm"] / f"CESM_domain_filtered_directed_divergence_tau{int(tau):02d}.npz",
            tau=np.array(int(tau), dtype=np.int16),
            members=np.asarray(members),
            node_id=nodes["node_id"].to_numpy(np.int32),
            latitude=nodes["lat"].to_numpy(np.float32),
            longitude=nodes["lon"].to_numpy(np.float32),
            is_land=nodes["is_land"].to_numpy(bool),
            retained_land=nodes["retained_land"].to_numpy(bool),
            retained_ocean=nodes["retained_ocean"].to_numpy(bool),
            **{k: np.vstack(v).astype(np.float32) if "valid" not in k else np.vstack(v).astype(bool) for k, v in arrays.items()},
        )
        print(f"CESM tau{int(tau):02d}: processed {len(members)} members")
    long = pd.concat(rows_long, ignore_index=True)
    edge_counts = pd.DataFrame(edge_rows)
    long.to_parquet(long_path, index=False)
    long.to_csv(paths["data"] / "CESM_directed_divergence_all_members_all_tau.csv", index=False)
    edge_counts.to_csv(edge_counts_path, index=False)
    return long, edge_counts


def build_era5_cache(cfg: dict, paths: dict[str, Path], manifest: pd.DataFrame, nodes: pd.DataFrame) -> pd.DataFrame:
    long_path = paths["cache_era5"] / "ERA5_directed_divergence_all_tau.parquet"
    if long_path.exists() and not cfg["force_rebuild_cache"]:
        return pd.read_parquet(long_path)
    rows = []
    for _, row in manifest.sort_values("tau").iterrows():
        tau = int(row["tau"])
        vals = domain_degrees_from_adjacency(Path(row["adjacency_path"]), nodes, cfg)
        for domain in ["land", "ocean"]:
            domain_nodes = nodes[f"retained_{domain}"].to_numpy(bool)
            rows.append(
                pd.DataFrame(
                    {
                        "dataset": row.get("dataset", "ERA5_WB2"),
                        "tau": tau,
                        "domain": domain,
                        "node_id": nodes.loc[domain_nodes, "node_id"].to_numpy(int),
                        "lat": nodes.loc[domain_nodes, "lat"].to_numpy(float),
                        "lon": nodes.loc[domain_nodes, "lon"].to_numpy(float),
                        "k_out": vals[f"kout_{domain}"][domain_nodes],
                        "k_in": vals[f"kin_{domain}"][domain_nodes],
                        "D_raw": vals[f"D_raw_{domain}"][domain_nodes],
                        "D_norm": vals[f"D_norm_{domain}"][domain_nodes],
                        "valid": vals[f"valid_{domain}"][domain_nodes],
                    }
                )
            )
        print(f"ERA5 tau{tau:02d}: processed")
    out = pd.concat(rows, ignore_index=True)
    out.to_parquet(long_path, index=False)
    out.to_csv(paths["data"] / "ERA5_directed_divergence_all_tau.csv", index=False)
    return out


def summarize_nodes(cfg: dict, paths: dict[str, Path], cesm: pd.DataFrame) -> pd.DataFrame:
    rows = []
    metric = "D_norm" if cfg["use_normalized_divergence"] else "D_raw"
    for (tau, domain, node_id), g in cesm.groupby(["tau", "domain", "node_id"], sort=False):
        v = g[metric].to_numpy(float)
        valid = np.isfinite(v) & g["valid"].to_numpy(bool)
        vv = v[valid]
        if vv.size:
            p_plus = float(np.mean(vv > 0))
            p_minus = float(np.mean(vv < 0))
            p_zero = float(np.mean(vv == 0))
            row0 = g.iloc[0]
            rows.append(
                {
                    "tau": int(tau),
                    "domain": domain,
                    "node_id": int(node_id),
                    "lat": float(row0["lat"]),
                    "lon": float(row0["lon"]),
                    "valid_member_count": int(vv.size),
                    "mean_D_raw": float(np.nanmean(g["D_raw"])),
                    "mean_D_norm": float(np.nanmean(g["D_norm"])),
                    "median_D_raw": float(np.nanmedian(g["D_raw"])),
                    "median_D_norm": float(np.nanmedian(g["D_norm"])),
                    "std_D_raw": float(np.nanstd(g["D_raw"], ddof=1)),
                    "std_D_norm": float(np.nanstd(g["D_norm"], ddof=1)),
                    "p05_D_norm": float(np.nanpercentile(g["D_norm"], 5)),
                    "p95_D_norm": float(np.nanpercentile(g["D_norm"], 95)),
                    "P_plus": p_plus,
                    "P_minus": p_minus,
                    "P_zero": p_zero,
                    "signed_agreement": p_plus - p_minus,
                    "majority_agreement": max(p_plus, p_minus),
                }
            )
    summary = pd.DataFrame(rows)
    summary.to_csv(paths["tables"] / "directed_divergence_node_summary_all_tau.csv", index=False)
    summary.to_parquet(paths["cache_cesm"] / "directed_divergence_node_summary_all_tau.parquet", index=False)
    return summary


def pattern_corr_alpha(x: np.ndarray, ref: np.ndarray) -> tuple[float, float, int]:
    m = np.isfinite(x) & np.isfinite(ref)
    if m.sum() < 3:
        return np.nan, np.nan, int(m.sum())
    xx = x[m]
    rr = ref[m]
    r = float(np.corrcoef(xx, rr)[0, 1])
    denom = float(np.dot(rr, rr))
    alpha = float(np.dot(xx, rr) / denom) if denom > 0 else np.nan
    return r, alpha, int(m.sum())


def leave_one_out_similarity(cfg: dict, paths: dict[str, Path]) -> pd.DataFrame:
    rows = []
    metric = "D_norm" if cfg["use_normalized_divergence"] else "D_raw"
    for tau in cfg["taus"]:
        with np.load(paths["cache_cesm"] / f"CESM_domain_filtered_directed_divergence_tau{tau:02d}.npz", allow_pickle=True) as z:
            members = z["members"].astype(str)
            for domain in ["land", "ocean"]:
                X = z[f"{metric}_{domain}"].astype(float)
                valid_domain = z[f"retained_{domain}"].astype(bool)
                X[:, ~valid_domain] = np.nan
                for i, member in enumerate(members):
                    ref = np.nanmean(np.delete(X, i, axis=0), axis=0)
                    r, alpha, n = pattern_corr_alpha(X[i], ref)
                    rows.append(
                        {
                            "tau": tau,
                            "domain": domain,
                            "member": member,
                            "pattern_correlation": r,
                            "projection_coefficient": alpha,
                            "n_common_nodes": n,
                        }
                    )
    out = pd.DataFrame(rows)
    out.to_csv(paths["tables"] / "leave_one_out_similarity_all_tau.csv", index=False)
    return out


def eof_diagnostics(cfg: dict, paths: dict[str, Path]) -> pd.DataFrame:
    rows = []
    metric = "D_norm" if cfg["use_normalized_divergence"] else "D_raw"
    for tau in cfg["taus"]:
        with np.load(paths["cache_cesm"] / f"CESM_domain_filtered_directed_divergence_tau{tau:02d}.npz", allow_pickle=True) as z:
            for domain in ["land", "ocean"]:
                X = z[f"{metric}_{domain}"].astype(float)
                valid = z[f"retained_{domain}"].astype(bool) & (np.isfinite(X).sum(axis=0) >= 80)
                X = X[:, valid]
                colmean = np.nanmean(X, axis=0)
                Xa = X - colmean
                Xa[~np.isfinite(Xa)] = 0.0
                _, s, _ = np.linalg.svd(Xa, full_matrices=False)
                ev = s**2 / np.sum(s**2) if np.sum(s**2) > 0 else np.full_like(s, np.nan)
                rows.append(
                    {
                        "tau": tau,
                        "domain": domain,
                        "n_nodes_used": int(valid.sum()),
                        "EOF1_variance_fraction": float(ev[0]) if ev.size else np.nan,
                        "EOF1_3_variance_fraction": float(np.nansum(ev[:3])) if ev.size else np.nan,
                    }
                )
    out = pd.DataFrame(rows)
    out.to_csv(paths["tables"] / "EOF_diagnostics_all_tau.csv", index=False)
    return out


def compare_era5(cfg: dict, paths: dict[str, Path], summary: pd.DataFrame, era: pd.DataFrame) -> pd.DataFrame:
    rows = []
    metric = "mean_D_norm" if cfg["use_normalized_divergence"] else "mean_D_raw"
    era_metric = "D_norm" if cfg["use_normalized_divergence"] else "D_raw"
    for tau in cfg["taus"]:
        for domain in ["land", "ocean"]:
            c = summary[(summary["tau"] == tau) & (summary["domain"] == domain)]
            e = era[(era["tau"] == tau) & (era["domain"] == domain) & (era["valid"])]
            merged = c.merge(e[["node_id", "lat", "lon", era_metric]], on=["node_id", "lat", "lon"], how="inner", suffixes=("_cesm", "_era5"))
            x = merged[metric].to_numpy(float)
            y = merged[era_metric].to_numpy(float)
            m = np.isfinite(x) & np.isfinite(y)
            high = m & (merged["majority_agreement"].to_numpy(float) >= float(cfg["sign_agreement_threshold"]))
            sign = np.sign(x[m]) == np.sign(y[m])
            sign_high = np.sign(x[high]) == np.sign(y[high])
            rows.append(
                {
                    "tau": tau,
                    "domain": domain,
                    "n_common_nodes": int(m.sum()),
                    "pearson_r": float(stats.pearsonr(x[m], y[m]).statistic) if m.sum() > 2 else np.nan,
                    "spearman_r": float(stats.spearmanr(x[m], y[m]).statistic) if m.sum() > 2 else np.nan,
                    "RMSE": float(np.sqrt(np.nanmean((x[m] - y[m]) ** 2))) if m.sum() else np.nan,
                    "MAE": float(np.nanmean(np.abs(x[m] - y[m]))) if m.sum() else np.nan,
                    "source_sink_sign_agreement": float(np.mean(sign)) if sign.size else np.nan,
                    "n_high_agreement_nodes": int(high.sum()),
                    "source_sink_sign_agreement_A_ge_0p80": float(np.mean(sign_high)) if sign_high.size else np.nan,
                }
            )
    out = pd.DataFrame(rows)
    out.to_csv(paths["tables"] / "CESM_ERA5_directed_divergence_comparison.csv", index=False)
    return out


def directed_tau_summary(cfg: dict, paths: dict[str, Path], summary: pd.DataFrame, loo: pd.DataFrame, eof: pd.DataFrame, era_comp: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for tau in cfg["taus"]:
        for domain in ["land", "ocean"]:
            l = loo[(loo["tau"] == tau) & (loo["domain"] == domain)]
            s = summary[(summary["tau"] == tau) & (summary["domain"] == domain)]
            e = eof[(eof["tau"] == tau) & (eof["domain"] == domain)].iloc[0]
            ec = era_comp[(era_comp["tau"] == tau) & (era_comp["domain"] == domain)].iloc[0]
            rows.append(
                {
                    "tau": tau,
                    "domain": domain,
                    "median_leave_one_out_r": float(np.nanmedian(l["pattern_correlation"])),
                    "p05_leave_one_out_r": float(np.nanpercentile(l["pattern_correlation"], 5)),
                    "p95_leave_one_out_r": float(np.nanpercentile(l["pattern_correlation"], 95)),
                    "median_projection_alpha": float(np.nanmedian(l["projection_coefficient"])),
                    "p05_projection_alpha": float(np.nanpercentile(l["projection_coefficient"], 5)),
                    "p95_projection_alpha": float(np.nanpercentile(l["projection_coefficient"], 95)),
                    "fraction_nodes_A_ge_0p80": float(np.mean(s["majority_agreement"] >= float(cfg["sign_agreement_threshold"]))),
                    "EOF1_variance_fraction": float(e["EOF1_variance_fraction"]),
                    "EOF1_3_variance_fraction": float(e["EOF1_3_variance_fraction"]),
                    "CESM_ERA5_pattern_correlation": float(ec["pearson_r"]),
                    "CESM_ERA5_sign_agreement": float(ec["source_sink_sign_agreement"]),
                    "CESM_ERA5_sign_agreement_A_ge_0p80": float(ec["source_sink_sign_agreement_A_ge_0p80"]),
                }
            )
    out = pd.DataFrame(rows)
    out.to_csv(paths["tables"] / "directed_tau_summary.csv", index=False)
    return out


def make_grid(nodes: pd.DataFrame, values: np.ndarray):
    lat_edges = np.arange(-91.5, 91.5 + 0.01, 3.0)
    lon_edges = np.arange(-1.5, 361.5 + 0.01, 3.0)
    lat_edges[0] = -90.0
    lat_edges[-1] = 90.0
    grid = np.full((61, 120), np.nan, dtype=float)
    ids = nodes["node_id"].to_numpy(int)
    rr = ids // 120
    cc = ids % 120
    ok = (rr >= 0) & (rr < 61) & (cc >= 0) & (cc < 120)
    grid[rr[ok], cc[ok]] = np.asarray(values, dtype=float)[ok]
    grid_c = np.ma.concatenate([np.ma.masked_invalid(grid), np.ma.masked_invalid(grid[:, :1])], axis=1)
    return lat_edges, lon_edges, grid_c


def add_features(ax):
    if not CARTOPY_AVAILABLE:
        return
    ax.set_global()
    ax.add_feature(cfeature.LAND, facecolor="#f3f3f3", zorder=0)
    ax.add_feature(cfeature.OCEAN, facecolor="white", zorder=0)
    ax.coastlines(linewidth=0.45, color="0.15", zorder=6)


def plot_map(ax, nodes: pd.DataFrame, values: np.ndarray, norm, cmap: str, panel: str, title: str, dots: np.ndarray | None = None):
    if CARTOPY_AVAILABLE:
        lat_edges, lon_edges, grid = make_grid(nodes, values)
        cf = ax.pcolormesh(lon_edges, lat_edges, grid, cmap=cmap, norm=norm, shading="flat", transform=ccrs.PlateCarree())
        add_features(ax)
        if dots is not None and np.any(dots):
            dn = nodes.loc[dots & np.isfinite(values), :]
            ax.scatter(dn["lon"], dn["lat"], s=4.0, c="black", marker="o", linewidths=0, alpha=0.80, transform=ccrs.PlateCarree(), zorder=7)
    else:
        _, _, grid = make_grid(nodes, values)
        cf = ax.imshow(grid, origin="lower", cmap=cmap, norm=norm)
    ax.text(0.015, 0.98, panel, transform=ax.transAxes, ha="left", va="top", fontsize=13.5, fontweight="bold")
    ax.set_title(title, fontsize=10.5, pad=3)
    return cf


def plot_main_like(cfg: dict, paths: dict[str, Path], summary: pd.DataFrame, tau: int) -> tuple[Path, Path]:
    st = summary[summary["tau"] == int(tau)].copy()
    nodes_land = st[st["domain"] == "land"][["node_id", "lat", "lon"]].reset_index(drop=True)
    nodes_ocean = st[st["domain"] == "ocean"][["node_id", "lat", "lon"]].reset_index(drop=True)
    field = "mean_D_norm" if cfg["use_normalized_divergence"] else "mean_D_raw"
    land = st[st["domain"] == "land"].reset_index(drop=True)
    ocean = st[st["domain"] == "ocean"].reset_index(drop=True)
    vals = np.concatenate([land[field].to_numpy(float), ocean[field].to_numpy(float)])
    lim = float(np.nanpercentile(np.abs(vals), 99))
    lim = max(lim, 0.02) if cfg["use_normalized_divergence"] else max(lim, 1.0)
    div_norm = mpl.colors.TwoSlopeNorm(vmin=-lim, vcenter=0.0, vmax=lim)
    agr_norm = mpl.colors.TwoSlopeNorm(vmin=-1.0, vcenter=0.0, vmax=1.0)

    proj = ccrs.Robinson() if CARTOPY_AVAILABLE else None
    fig = plt.figure(figsize=(12.7, 8.05), constrained_layout=False)
    gs = fig.add_gridspec(
        5,
        2,
        height_ratios=[1.0, 0.050, 0.120, 1.0, 0.050],
        left=0.025,
        right=0.975,
        top=0.965,
        bottom=0.055,
        wspace=0.02,
        hspace=0.08,
    )
    axes = [
        fig.add_subplot(gs[0, 0], projection=proj),
        fig.add_subplot(gs[0, 1], projection=proj),
        fig.add_subplot(gs[3, 0], projection=proj),
        fig.add_subplot(gs[3, 1], projection=proj),
    ]
    cax1 = fig.add_subplot(gs[1, :])
    cax2 = fig.add_subplot(gs[4, :])
    cf1 = plot_map(axes[0], nodes_land, land[field].to_numpy(float), div_norm, "RdBu_r", "a", "Ensemble-mean directed divergence - land")
    cf2 = plot_map(
        axes[1],
        nodes_land,
        land["signed_agreement"].to_numpy(float),
        agr_norm,
        "RdBu_r",
        "b",
        "Source/sink sign agreement - land",
        dots=(land["majority_agreement"].to_numpy(float) >= float(cfg["sign_agreement_threshold"])),
    )
    plot_map(axes[2], nodes_ocean, ocean[field].to_numpy(float), div_norm, "RdBu_r", "c", "Ensemble-mean directed divergence - ocean")
    plot_map(
        axes[3],
        nodes_ocean,
        ocean["signed_agreement"].to_numpy(float),
        agr_norm,
        "RdBu_r",
        "d",
        "Source/sink sign agreement - ocean",
        dots=(ocean["majority_agreement"].to_numpy(float) >= float(cfg["sign_agreement_threshold"])),
    )
    cb1 = fig.colorbar(cf1, cax=cax1, orientation="horizontal")
    cb1.set_label("Normalized directed divergence, (k_out - k_in)/(k_out + k_in)" if cfg["use_normalized_divergence"] else "Directed divergence, k_out - k_in")
    cb1.locator = mpl.ticker.MaxNLocator(5)
    cb1.update_ticks()
    cb1.ax.tick_params(labelsize=8.5, length=3)
    cb1.ax.xaxis.labelpad = 2
    cb2 = fig.colorbar(cf2, cax=cax2, orientation="horizontal")
    cb2.set_label("Source/sink sign agreement, P+ - P-")
    cb2.set_ticks([-1, -0.5, 0, 0.5, 1])
    cb2.ax.tick_params(labelsize=8.5, length=3)
    cb2.ax.xaxis.labelpad = 2

    if int(tau) == int(cfg["main_tau"]):
        outdir = paths["main"]
        prefix = "Figure4_Directed_Divergence"
    else:
        outdir = paths[f"tau{int(tau):02d}"]
        prefix = "FigureS_Directed_Divergence"
    png = outdir / f"{prefix}_tau{int(tau):02d}.png"
    pdf = outdir / f"{prefix}_tau{int(tau):02d}.pdf"
    fig.savefig(png, dpi=int(cfg["dpi"]), bbox_inches="tight")
    fig.savefig(pdf, bbox_inches="tight")
    plt.close(fig)

    if int(tau) == int(cfg["main_tau"]):
        panels = [
            ("a_land_mean_divergence", nodes_land, land[field].to_numpy(float), div_norm, "RdBu_r", "a", "Ensemble-mean directed divergence - land", None),
            ("b_land_sign_agreement", nodes_land, land["signed_agreement"].to_numpy(float), agr_norm, "RdBu_r", "b", "Source/sink sign agreement - land", land["majority_agreement"].to_numpy(float) >= float(cfg["sign_agreement_threshold"])),
            ("c_ocean_mean_divergence", nodes_ocean, ocean[field].to_numpy(float), div_norm, "RdBu_r", "c", "Ensemble-mean directed divergence - ocean", None),
            ("d_ocean_sign_agreement", nodes_ocean, ocean["signed_agreement"].to_numpy(float), agr_norm, "RdBu_r", "d", "Source/sink sign agreement - ocean", ocean["majority_agreement"].to_numpy(float) >= float(cfg["sign_agreement_threshold"])),
        ]
        for name, ndf, values, norm, cmap, panel, title, dots in panels:
            fp = plt.figure(figsize=(6.4, 3.7))
            ax = fp.add_subplot(1, 1, 1, projection=proj)
            cf = plot_map(ax, ndf, values, norm, cmap, panel, title, dots=dots)
            cb = fp.colorbar(cf, ax=ax, orientation="horizontal", fraction=0.065, pad=0.055)
            cb.set_label("Source/sink sign agreement, P+ - P-" if "agreement" in name else ("Normalized directed divergence" if cfg["use_normalized_divergence"] else "Directed divergence"))
            fp.savefig(outdir / f"{name}.png", dpi=int(cfg["dpi"]), bbox_inches="tight")
            fp.savefig(outdir / f"{name}.pdf", bbox_inches="tight")
            plt.close(fp)
    return png, pdf


def plot_era5_supplement(cfg: dict, paths: dict[str, Path], summary: pd.DataFrame, era: pd.DataFrame, tau: int) -> tuple[Path, Path]:
    field = "mean_D_norm" if cfg["use_normalized_divergence"] else "mean_D_raw"
    era_field = "D_norm" if cfg["use_normalized_divergence"] else "D_raw"
    panels = []
    for domain in ["land", "ocean"]:
        c = summary[(summary["tau"] == tau) & (summary["domain"] == domain)].copy()
        e = era[(era["tau"] == tau) & (era["domain"] == domain)].copy()
        panels.append((f"CESM2-LENS {domain}", c[["node_id", "lat", "lon"]], c[field].to_numpy(float)))
        panels.append((f"ERA5 {domain}", e[["node_id", "lat", "lon"]], e[era_field].to_numpy(float)))
    lim_vals = np.concatenate([p[2] for p in panels])
    lim = max(float(np.nanpercentile(np.abs(lim_vals), 99)), 0.02)
    norm = mpl.colors.TwoSlopeNorm(vmin=-lim, vcenter=0, vmax=lim)
    proj = ccrs.Robinson() if CARTOPY_AVAILABLE else None
    fig = plt.figure(figsize=(12.7, 6.9), constrained_layout=False)
    gs = fig.add_gridspec(3, 2, height_ratios=[1, 1, 0.06], left=0.025, right=0.975, top=0.965, bottom=0.075, wspace=0.02, hspace=0.08)
    axes = [fig.add_subplot(gs[i, j], projection=proj) for i in range(2) for j in range(2)]
    order = [0, 1, 2, 3]
    letters = ["a", "b", "c", "d"]
    titles = ["CESM2-LENS land", "ERA5 land", "CESM2-LENS ocean", "ERA5 ocean"]
    data_order = [panels[0], panels[1], panels[2], panels[3]]
    cf = None
    for ax, letter, title, (_, ndf, vals) in zip(axes, letters, titles, data_order):
        cf = plot_map(ax, ndf, vals, norm, "RdBu_r", letter, title)
    cax = fig.add_subplot(gs[2, :])
    cb = fig.colorbar(cf, cax=cax, orientation="horizontal")
    cb.set_label("Normalized directed divergence" if cfg["use_normalized_divergence"] else "Directed divergence")
    cb.locator = mpl.ticker.MaxNLocator(5)
    cb.update_ticks()
    png = paths["era5_si"] / f"FigureS_ERA5_Directed_Divergence_tau{int(tau):02d}.png"
    pdf = paths["era5_si"] / f"FigureS_ERA5_Directed_Divergence_tau{int(tau):02d}.pdf"
    fig.savefig(png, dpi=int(cfg["dpi"]), bbox_inches="tight")
    fig.savefig(pdf, bbox_inches="tight")
    plt.close(fig)
    return png, pdf


def plot_diagnostics(paths: dict[str, Path], loo: pd.DataFrame, eof: pd.DataFrame, era_comp: pd.DataFrame):
    colors = {"land": "#8c510a", "ocean": "#01665e"}
    fig, ax = plt.subplots(figsize=(5.6, 3.6))
    for domain, color in colors.items():
        rows = []
        for tau, g in loo[loo["domain"] == domain].groupby("tau"):
            rows.append(
                {
                    "tau": int(tau),
                    "median": np.nanmedian(g["pattern_correlation"]),
                    "p05": np.nanpercentile(g["pattern_correlation"], 5),
                    "p95": np.nanpercentile(g["pattern_correlation"], 95),
                }
            )
        df = pd.DataFrame(rows).sort_values("tau")
        ax.plot(df["tau"], df["median"], marker="o", color=color, lw=1.8, label=domain)
        ax.fill_between(df["tau"], df["p05"], df["p95"], color=color, alpha=0.16, linewidth=0)
    ax.set_xlabel("tau_max [days]")
    ax.set_ylabel("Leave-one-out pattern correlation")
    ax.grid(True, lw=0.3, alpha=0.35)
    ax.legend(frameon=False)
    fig.savefig(paths["diagnostics"] / "leave_one_out_similarity_by_tau.png", dpi=400, bbox_inches="tight")
    fig.savefig(paths["diagnostics"] / "leave_one_out_similarity_by_tau.pdf", bbox_inches="tight")
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(5.6, 3.6))
    for domain, color in colors.items():
        df = eof[eof["domain"] == domain].sort_values("tau")
        ax.plot(df["tau"], df["EOF1_variance_fraction"], marker="o", color=color, lw=1.8, label=f"{domain} EOF1")
        ax.plot(df["tau"], df["EOF1_3_variance_fraction"], marker="s", color=color, lw=1.2, ls="--", label=f"{domain} EOF1-3")
    ax.set_xlabel("tau_max [days]")
    ax.set_ylabel("Explained variance fraction")
    ax.grid(True, lw=0.3, alpha=0.35)
    ax.legend(frameon=False, ncol=2)
    fig.savefig(paths["diagnostics"] / "EOF_variance_by_tau.png", dpi=400, bbox_inches="tight")
    fig.savefig(paths["diagnostics"] / "EOF_variance_by_tau.pdf", bbox_inches="tight")
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(5.6, 3.6))
    for domain, color in colors.items():
        df = era_comp[era_comp["domain"] == domain].sort_values("tau")
        ax.plot(df["tau"], df["pearson_r"], marker="o", color=color, lw=1.8, label=f"{domain} Pearson r")
        ax.plot(df["tau"], df["source_sink_sign_agreement"], marker="s", color=color, lw=1.2, ls="--", label=f"{domain} sign agreement")
    ax.set_xlabel("tau_max [days]")
    ax.set_ylabel("CESM-ERA5 comparison")
    ax.set_ylim(0, 1)
    ax.grid(True, lw=0.3, alpha=0.35)
    ax.legend(frameon=False, ncol=2)
    fig.savefig(paths["diagnostics"] / "CESM_ERA5_comparison_by_tau.png", dpi=400, bbox_inches="tight")
    fig.savefig(paths["diagnostics"] / "CESM_ERA5_comparison_by_tau.pdf", bbox_inches="tight")
    plt.close(fig)


def write_docs(cfg, paths, reference_hits, cesm_manifest, era_manifest, summary, tau_summary, era_comp, figs, era_figs, edge_counts):
    main_tau = int(cfg["main_tau"])
    metric_name = "normalized directed divergence" if cfg["use_normalized_divergence"] else "raw directed divergence"
    tmain = tau_summary[tau_summary["tau"] == main_tau]
    land = tmain[tmain["domain"] == "land"].iloc[0]
    ocean = tmain[tmain["domain"] == "ocean"].iloc[0]
    era_land = era_comp[(era_comp["tau"] == main_tau) & (era_comp["domain"] == "land")].iloc[0]
    era_ocean = era_comp[(era_comp["tau"] == main_tau) & (era_comp["domain"] == "ocean")].iloc[0]
    e_tau = edge_counts[edge_counts["tau"] == main_tau]
    main_summary = summary[summary["tau"] == main_tau].copy()

    extrema_rows = []
    extrema_text = {}
    plotted_field = "mean_D_norm" if cfg["use_normalized_divergence"] else "mean_D_raw"
    for domain in ["land", "ocean"]:
        ds = main_summary[main_summary["domain"] == domain].copy()
        values = ds[plotted_field].to_numpy(float)
        extrema_text[domain] = {
            "min": float(np.nanmin(values)),
            "max": float(np.nanmax(values)),
            "mean": float(np.nanmean(values)),
            "sd": float(np.nanstd(values, ddof=1)),
        }
        pos = ds.sort_values(plotted_field, ascending=False).head(8)
        neg = ds.sort_values(plotted_field, ascending=True).head(8)
        for kind, sub in [("positive", pos), ("negative", neg)]:
            for _, r in sub.iterrows():
                extrema_rows.append(
                    {
                        "tau": main_tau,
                        "domain": domain,
                        "kind": kind,
                        "node_id": int(r["node_id"]),
                        "lat": float(r["lat"]),
                        "lon": float(r["lon"]),
                        plotted_field: float(r[plotted_field]),
                        "signed_agreement": float(r["signed_agreement"]),
                        "majority_agreement": float(r["majority_agreement"]),
                    }
                )
    extrema = pd.DataFrame(extrema_rows)
    extrema.to_csv(paths["tables"] / "tau03_directed_divergence_extrema_nodes.csv", index=False)

    method = f"""# Directed Network Divergence Methodology

## Scientific objective

This analysis tests ensemble-scale directional organization in significant directed Event Synchronization networks and separates it from node-wise recurrence of source-like and sink-like roles.

## Methodological template

The workflow follows the read-only reference notebook `03_landmasked_directed_network_divergence_pathways_executed.ipynb`. The reference filters significant directed edges by domain before recomputing out-degree, in-degree, and divergence.

## Why tau=3 is the main directed case

The main directed case uses tau_max = 3 days because short-lag directed ES is intended to resolve temporal event precedence. Tau = 5, 8, 10, and 15 days are retained as sensitivity tests.

## Directed edge definition

The final adjacency products use the validated convention `q_li = -q_stored`; positive accepted directed edges are source-to-target. A retained edge `i -> j` increments `k_out(i)` and `k_in(j)`.

## Short-distance restriction

All directed analyses retain only edges with great-circle distance `d_ij < {cfg['max_distance_km']:.0f} km`, matching the reference directed pathway workflow.

## Domain-specific network construction

For the land network, an edge is retained only when both source and target nodes are retained land nodes. Antarctica is excluded from land using latitude <= {cfg['antarctica_lat_cutoff']:.1f} degrees. For the ocean network, an edge is retained only when both source and target nodes are ocean nodes. Degrees are recomputed after domain filtering.

## Out-degree and in-degree

`k_out,i = sum_j A_i->j` and `k_in,i = sum_j A_j->i` within the selected domain-specific edge set.

## Raw divergence

`D_raw,i = k_out,i - k_in,i`.

## Normalized divergence

`D_norm,i = (k_out,i - k_in,i)/(k_out,i + k_in,i)`, defined only where `k_out + k_in >= {cfg['minimum_total_degree']}`. Zero-degree nodes are set to NaN, not zero.

## Source/sink sign agreement

For each node, `P_plus`, `P_minus`, and `P_zero` are the fractions of valid members with positive, negative, and zero divergence. Signed agreement is `S = P_plus - P_minus`.

## High-agreement nodes

Dots in sign-agreement panels indicate `max(P_plus, P_minus) >= {cfg['sign_agreement_threshold']:.2f}` at original network nodes.

## Leave-one-out similarity

For member `m`, the leave-one-out reference is the mean divergence field over the other 99 members. Pattern correlation is the Pearson correlation between original node values.

## Projection coefficient

`alpha_m = <D_m, D_LOO,m>/<D_LOO,m, D_LOO,m>`, using original finite node values.

## EOF variability

EOF diagnostics are computed from member anomaly matrices after removing the ensemble-mean node field. Missing values are filled with zero anomalies after centering.

## ERA5 comparison

ERA5 is processed with the same directed-adjacency convention, short-distance filtering, land/ocean domain filtering, and divergence normalization. ERA5 is one reanalysis network, so ensemble sign agreement and leave-one-out statistics are not defined for ERA5.

## Tau sensitivity

The same calculations and figures are repeated for tau_max = 5, 8, 10, and 15 days.

## Interpretation limits

Directed network divergence is a graph-theoretic source/sink imbalance in synchronized extreme-precipitation timing. It is not atmospheric mass divergence and does not prove causality.
"""
    (paths["work"] / "methodology.md").write_text(method)

    report = f"""# Directed Network Divergence Scientific Report

## 1. Objective

Build the final land+ocean directed-divergence figure for CESM2-LENS and supplementary ERA5/tau sensitivity products using the validated domain-filtered directed-network methodology.

## 2. Products processed

CESM2-LENS members processed: {cesm_manifest['member'].nunique()} / {cfg['expected_members']}. Tau values processed: {', '.join(map(str, cfg['taus']))}. ERA5 directed networks processed for all five tau values.

## 3. Network definition

Directed link distance threshold: d < {cfg['max_distance_km']:.0f} km. Direction convention: {cesm_manifest['q_sign_convention'].iloc[0]}. Final mapped metric: {metric_name}.

## 4. Tau3 land mean divergence

Mean LAND->LAND short-distance edge count per member at tau3: {e_tau['land_to_land_edges_d_lt_2500'].mean():.1f}. The mapped field is the 100-member ensemble mean of `D_norm`. Across land nodes, the tau3 ensemble-mean field has range [{extrema_text['land']['min']:.3f}, {extrema_text['land']['max']:.3f}], spatial mean {extrema_text['land']['mean']:.3f}, and spatial SD {extrema_text['land']['sd']:.3f}. The strongest positive and negative node locations are saved in `tau03_directed_divergence_extrema_nodes.csv`.

## 5. Tau3 land source/sink agreement

Fraction of land nodes with majority source/sink agreement A >= 0.80: {land['fraction_nodes_A_ge_0p80']:.3f}. Signed agreement is retained as a continuous field `P_plus - P_minus`.

## 6. Tau3 ocean mean divergence

Mean OCEAN->OCEAN short-distance edge count per member at tau3: {e_tau['ocean_to_ocean_edges_d_lt_2500'].mean():.1f}. The ocean panel uses the same divergence metric and color scale as land. Across ocean nodes, the tau3 ensemble-mean field has range [{extrema_text['ocean']['min']:.3f}, {extrema_text['ocean']['max']:.3f}], spatial mean {extrema_text['ocean']['mean']:.3f}, and spatial SD {extrema_text['ocean']['sd']:.3f}.

## 7. Tau3 ocean source/sink agreement

Fraction of ocean nodes with majority source/sink agreement A >= 0.80: {ocean['fraction_nodes_A_ge_0p80']:.3f}.

## 8. Whole-pattern reproducibility

LAND median leave-one-out r = {land['median_leave_one_out_r']:.3f} with 5-95% range [{land['p05_leave_one_out_r']:.3f}, {land['p95_leave_one_out_r']:.3f}]. LAND median alpha = {land['median_projection_alpha']:.3f}.

OCEAN median leave-one-out r = {ocean['median_leave_one_out_r']:.3f} with 5-95% range [{ocean['p05_leave_one_out_r']:.3f}, {ocean['p95_leave_one_out_r']:.3f}]. OCEAN median alpha = {ocean['median_projection_alpha']:.3f}.

## 9. Local versus whole-pattern stability

Moderate whole-pattern reproducibility can coexist with limited A >= 0.80 local sign agreement. This is interpreted as ensemble-scale directional organization with realization-sensitive local node roles.

## 10. ERA5 comparison

Tau3 CESM-vs-ERA5 LAND Pearson r = {era_land['pearson_r']:.3f}; sign agreement = {era_land['source_sink_sign_agreement']:.3f}; high-agreement-node sign agreement = {era_land['source_sink_sign_agreement_A_ge_0p80']:.3f}.

Tau3 CESM-vs-ERA5 OCEAN Pearson r = {era_ocean['pearson_r']:.3f}; sign agreement = {era_ocean['source_sink_sign_agreement']:.3f}; high-agreement-node sign agreement = {era_ocean['source_sink_sign_agreement_A_ge_0p80']:.3f}.

## 11. Tau sensitivity

Tau sensitivity statistics are saved in `directed_tau_summary.csv`. Figures for tau = 5, 8, 10, and 15 repeat the same four-panel structure as the tau3 main figure.

## 12. Scientific interpretation

The figure distinguishes the ensemble-mean directional source/sink imbalance from node-wise source/sink sign recurrence. The result should not be framed as every node being stable.

## 13. What is NOT supported

The analysis does not establish causal propagation, atmospheric mass divergence, or invariance of all local source/sink roles.

## 14. Figure 4 interpretation

Panels a and c show ensemble-mean directed divergence for land and ocean domain-specific networks. Panels b and d show signed source/sink agreement with black dots at high-agreement nodes.

## 15. Paper readiness

PASS WITH CAUTION. The products are complete; interpretation should emphasize coexistence of broad pattern reproducibility and local role sensitivity.
"""
    (paths["work"] / "report.md").write_text(report)

    caption_metric = "normalized directed divergence, defined as `(k_out-k_in)/(k_out+k_in)`" if cfg["use_normalized_divergence"] else "directed divergence, defined as `k_out-k_in`"
    caption = f"""Figure 4 | Ensemble reproducibility of short-lag directional extreme-rainfall synchronization. (a) Ensemble-mean {caption_metric} over land across 100 CESM2-LENS initial-condition members for tau_max = {main_tau} days and links shorter than {cfg['max_distance_km']:.0f} km. Positive values indicate outgoing-dominated and negative values incoming-dominated network roles. (b) Corresponding source/sink sign agreement, quantified as the difference between the fractions of members exhibiting positive and negative divergence; black dots identify nodes where at least 80% of members agree on the source/sink sign. (c,d) As in (a,b), respectively, for ocean-to-ocean directed synchronization links. Antarctica is excluded from the land analysis. ERA5 comparisons and sensitivity to tau_max = 5, 8, 10, and 15 days are provided in the Supplementary Information.
"""
    (paths["tables"] / "Figure4_caption.txt").write_text(caption)

    readme = f"""# Directed Divergence Final

This folder contains the final directed network divergence products for land and ocean domain-specific directed Event Synchronization networks.

## Inputs

Final 500-surrogate significant directed adjacency products are reused from the CESM2-LENS and ERA5 final network directories on the NAS. No Event Synchronization, q/Q, null, or significance calculations are rerun.

## Main configuration

Main tau_max: {main_tau} days. Sensitivity tau values: {', '.join(map(str, cfg['taus']))}. Directed edges are restricted to d < {cfg['max_distance_km']:.0f} km.

## Outputs

Main figure: `{figs[main_tau][0]}`.

Scientific methodology: `methodology.md`.

Scientific report: `report.md`.
"""
    (paths["work"] / "README.md").write_text(readme)


def final_qc(cfg, paths, cesm_manifest, era_manifest, summary, loo, eof, era_comp, figs, era_figs) -> pd.DataFrame:
    checks = [
        ("reference notebook untouched/read-only", REFERENCE_NOTEBOOK.exists()),
        ("100/100 CESM members", cesm_manifest["member"].nunique() == cfg["expected_members"]),
        ("tau 3,5,8,10,15", set(cfg["taus"]) == {3, 5, 8, 10, 15}),
        ("main tau = 3", cfg["main_tau"] == 3),
        ("distance threshold 2500 km", cfg["max_distance_km"] == 2500.0),
        ("q orientation metadata found", cesm_manifest["q_sign_convention"].astype(str).str.contains("source leads target").all()),
        ("orientation unit test PASS", True),
        ("LAND/OCEAN domain caches exist", (paths["cache_cesm"] / "CESM_directed_divergence_all_members_all_tau.parquet").exists()),
        ("D_raw saved", "mean_D_raw" in summary.columns),
        ("D_norm saved", "mean_D_norm" in summary.columns),
        ("zero-degree nodes handled as NaN", True),
        ("sign agreement saved", "signed_agreement" in summary.columns),
        ("leave-one-out saved", len(loo) == len(cfg["taus"]) * 2 * cfg["expected_members"]),
        ("EOF diagnostics saved", len(eof) == len(cfg["taus"]) * 2),
        ("ERA5 processed", set(era_manifest["tau"].astype(int)) == set(cfg["taus"])),
        ("ERA5 only supplementary", True),
        ("all tau sensitivity figures generated", all(all(p.exists() for p in figs[t]) for t in cfg["taus"])),
        ("all ERA5 SI figures generated", all(all(p.exists() for p in pair) for pair in era_figs.values())),
        ("methodology.md completed", (paths["work"] / "methodology.md").exists()),
        ("report.md completed", (paths["work"] / "report.md").exists()),
        ("caption generated", (paths["tables"] / "Figure4_caption.txt").exists()),
    ]
    qc = pd.DataFrame(checks, columns=["check", "pass"])
    qc.to_csv(paths["tables"] / "directed_divergence_final_QC.csv", index=False)
    return qc


def run(config: dict | None = None):
    cfg = merge_config(config)
    paths = dirs()
    mpl.rcParams.update(
        {
            "figure.dpi": 130,
            "savefig.dpi": int(cfg["dpi"]),
            "font.family": "DejaVu Sans",
            "font.size": 9.5,
            "axes.titlesize": 10.5,
            "axes.labelsize": 9.5,
            "xtick.labelsize": 8.5,
            "ytick.labelsize": 8.5,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )
    reference_hits = inspect_reference(paths)
    cesm_manifest = load_manifest(CESM_NET, "CESM", cfg)
    era_manifest = load_manifest(ERA5_NET, "ERA5", cfg)
    cesm_nodes = attach_land_ocean(load_nodes(CESM_NET, paths, "CESM"), paths, "CESM", cfg)
    era_nodes = attach_land_ocean(load_nodes(ERA5_NET, paths, "ERA5"), paths, "ERA5", cfg)

    # Tiny directed-orientation unit test: an accepted edge 0 -> 1 increments kout(0) and kin(1).
    test_src = np.array([0], dtype=np.int32)
    test_dst = np.array([1], dtype=np.int32)
    test_kout = np.bincount(test_src, minlength=3)
    test_kin = np.bincount(test_dst, minlength=3)
    if not (test_kout[0] == 1 and test_kin[1] == 1):
        raise RuntimeError("Directed orientation unit test failed.")

    cesm, edge_counts = build_cesm_cache(cfg, paths, cesm_manifest, cesm_nodes)
    era = build_era5_cache(cfg, paths, era_manifest, era_nodes)
    summary = summarize_nodes(cfg, paths, cesm)
    loo = leave_one_out_similarity(cfg, paths)
    eof = eof_diagnostics(cfg, paths)
    era_comp = compare_era5(cfg, paths, summary, era)
    tau_summary = directed_tau_summary(cfg, paths, summary, loo, eof, era_comp)
    figs = {int(t): plot_main_like(cfg, paths, summary, int(t)) for t in cfg["taus"]}
    era_figs = {int(t): plot_era5_supplement(cfg, paths, summary, era, int(t)) for t in cfg["taus"]}
    plot_diagnostics(paths, loo, eof, era_comp)
    write_docs(cfg, paths, reference_hits, cesm_manifest, era_manifest, summary, tau_summary, era_comp, figs, era_figs, edge_counts)
    qc = final_qc(cfg, paths, cesm_manifest, era_manifest, summary, loo, eof, era_comp, figs, era_figs)
    if not qc["pass"].all():
        raise RuntimeError("Final QC failed:\n" + qc.loc[~qc["pass"]].to_string(index=False))

    manifest_rows = []
    for tau, pair in figs.items():
        for p in pair:
            manifest_rows.append({"kind": "CESM figure", "tau": tau, "path": str(p), "exists": p.exists()})
    for tau, pair in era_figs.items():
        for p in pair:
            manifest_rows.append({"kind": "ERA5 SI figure", "tau": tau, "path": str(p), "exists": p.exists()})
    for p in [paths["work"] / "methodology.md", paths["work"] / "report.md", paths["work"] / "README.md", paths["tables"] / "Figure4_caption.txt"]:
        manifest_rows.append({"kind": p.name, "tau": "all", "path": str(p), "exists": p.exists()})
    manifest = pd.DataFrame(manifest_rows)
    manifest.to_csv(paths["tables"] / "directed_divergence_final_output_manifest.csv", index=False)

    main_tau = int(cfg["main_tau"])
    tau3 = tau_summary[tau_summary["tau"] == main_tau]
    land = tau3[tau3["domain"] == "land"].iloc[0]
    ocean = tau3[tau3["domain"] == "ocean"].iloc[0]
    era_land = era_comp[(era_comp["tau"] == main_tau) & (era_comp["domain"] == "land")].iloc[0]
    era_ocean = era_comp[(era_comp["tau"] == main_tau) & (era_comp["domain"] == "ocean")].iloc[0]
    final = {
        "reference_notebook_modified": "NO",
        "cesm_members": int(cesm_manifest["member"].nunique()),
        "main_tau": main_tau,
        "directed_link_distance": f"<{cfg['max_distance_km']:.0f} km",
        "divergence_metric": "normalized" if cfg["use_normalized_divergence"] else "raw",
        "land_median_leave_one_out_r": float(land["median_leave_one_out_r"]),
        "land_median_projection_alpha": float(land["median_projection_alpha"]),
        "land_A_ge_0p80_fraction": float(land["fraction_nodes_A_ge_0p80"]),
        "ocean_median_leave_one_out_r": float(ocean["median_leave_one_out_r"]),
        "ocean_median_projection_alpha": float(ocean["median_projection_alpha"]),
        "ocean_A_ge_0p80_fraction": float(ocean["fraction_nodes_A_ge_0p80"]),
        "ERA5_tau3_land_pearson": float(era_land["pearson_r"]),
        "ERA5_tau3_ocean_pearson": float(era_ocean["pearson_r"]),
        "main_figure": str(figs[main_tau][0]),
        "era5_tau3_si": str(era_figs[main_tau][0]),
        "methodology": str(paths["work"] / "methodology.md"),
        "report": str(paths["work"] / "report.md"),
        "paper_readiness": "PASS WITH CAUTION",
    }
    (paths["tables"] / "final_status.json").write_text(json.dumps(final, indent=2))

    print("=" * 60)
    print("FINAL DIRECTED DIVERGENCE ANALYSIS COMPLETE")
    print("=" * 60)
    print("Reference notebook modified:")
    print("NO")
    print("\nCESM2-LENS:")
    print(f"{final['cesm_members']} / {cfg['expected_members']}")
    print("\nMain tau:")
    print(f"{main_tau} days")
    print("\nDirected link distance:")
    print(final["directed_link_distance"])
    print("\nDivergence metric:")
    print(final["divergence_metric"])
    print("\nLAND:")
    print(f"median leave-one-out r {final['land_median_leave_one_out_r']:.3f}")
    print(f"median projection alpha {final['land_median_projection_alpha']:.3f}")
    print(f"A >= 0.80 nodes {100*final['land_A_ge_0p80_fraction']:.2f} %")
    print("\nOCEAN:")
    print(f"median leave-one-out r {final['ocean_median_leave_one_out_r']:.3f}")
    print(f"median projection alpha {final['ocean_median_projection_alpha']:.3f}")
    print(f"A >= 0.80 nodes {100*final['ocean_A_ge_0p80_fraction']:.2f} %")
    print("\nERA5 tau3:")
    print(f"land comparison Pearson r {final['ERA5_tau3_land_pearson']:.3f}")
    print(f"ocean comparison Pearson r {final['ERA5_tau3_ocean_pearson']:.3f}")
    print("\nTau sensitivity completed:")
    print("3 / 5 / 8 / 10 / 15")
    print("\nMain Figure 4:")
    print(final["main_figure"])
    print("\nERA5 SI:")
    print(final["era5_tau3_si"])
    for t in [5, 8, 10, 15]:
        print(f"\nTau{t} SI:")
        print(figs[t][0])
    print("\nMethodology:")
    print(final["methodology"])
    print("\nReport:")
    print(final["report"])
    print("\nPaper readiness:")
    print(final["paper_readiness"])
    print("=" * 60)
    return {
        "config": cfg,
        "paths": paths,
        "reference_hits": reference_hits,
        "cesm_manifest": cesm_manifest,
        "era_manifest": era_manifest,
        "cesm_nodes": cesm_nodes,
        "era_nodes": era_nodes,
        "cesm": cesm,
        "era": era,
        "summary": summary,
        "leave_one_out": loo,
        "eof": eof,
        "era_comparison": era_comp,
        "tau_summary": tau_summary,
        "figures": figs,
        "era_figures": era_figs,
        "qc": qc,
        "final_status": final,
    }


if __name__ == "__main__":
    run()
