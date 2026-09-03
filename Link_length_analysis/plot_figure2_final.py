"""Final plot-only Figure 2 workflow using completed link-length products.

This module never opens adjacency matrices or runs Event Synchronization,
null-model, significance, distance, PDF, fit, or ensemble-network workflows.
The only new summary is the requested zonal spatial standard deviation,
computed from cached node-wise mean-link-length fields.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib import gridspec
from matplotlib.ticker import FormatStrFormatter, ScalarFormatter

try:
    import cartopy.crs as ccrs
    import cartopy.feature as cfeature
    CARTOPY_AVAILABLE = True
except Exception:
    CARTOPY_AVAILABLE = False


ROOT = Path(__file__).resolve().parent


DEFAULT_PLOT_STYLE = {
    # General
    "font_size": 10,
    "panel_label_size": 12,
    "title_size": 10,
    "axis_label_size": 10,
    "tick_label_size": 9,
    "legend_size": 9,
    "figure_size": (10.9, 12.6),
    "show_titles": False,

    # Map
    "map_cmap": "YlGnBu",
    "map_vmin": None,
    "map_vmax": None,
    "map_ticks": None,
    "map_level_count": 10,
    "map_longitude_ticks": [-180, -90, 0, 90, 180],
    "map_latitude_ticks": [-90, -45, 0, 45, 90],
    "minimum_valid_member_fraction": 0.50,

    # ERA5 / CESM
    "era5_color": "black",
    "cesm_color": "red",
    "cesm_spread_alpha": 0.15,

    # Profiles
    "profile_linewidth": 1.8,
    "zonal_mean_xlim": None,
    "zonal_sd_xlim": None,
    "longitudinal_ylim": None,

    # PDF markers and uncertainty
    "pdf_marker": "o",
    "pdf_marker_size": 5.0,
    "pdf_marker_edgewidth": 1.2,
    "pdf_connect_markers": False,
    "pdf_uncertainty_alpha": 0.10,
    "pdf_uncertainty_line_alpha": 0.35,
    "pdf_uncertainty_linewidth": 1.0,

    # Cached power-law fits
    "fit_linewidth": 1.5,
    "fit_linestyle": "--",

    # 2500 km divider
    "divider_km": 2500.0,
    "divider_color": "0.4",
    "divider_linestyle": "--",
    "divider_linewidth": 1.2,
    "divider_label": "2500 km",

    # Region labels
    "short_range_text": "Short-range links",
    "long_range_text": "Long-range links",

    # Optional background shading
    "shade_long_range": True,
    "long_range_facecolor": "#EEF8FC",
    "long_range_alpha": 0.7,

    # Axes
    "pdf_xlim": None,
    "pdf_ylim": None,
    "pdf_xticks": [10, 100, 1000, 10000],
    "pdf_legend_loc": "upper right",
    "pdf_legend_bbox": (1.0, 0.87),
    "grid_alpha": 0.25,

    # Figure spacing
    "left": 0.065,
    "right": 0.985,
    "bottom": 0.055,
    "top": 0.985,
    "wspace": 0.055,
    "hspace": 0.18,

    # Output
    "dpi": 400,
    "save_pdf": True,
    "save_png": True,
    "save_individual_panels": True,
    "save_old_icv_diagnostic": False,
}


def _style(style=None):
    merged = dict(DEFAULT_PLOT_STYLE)
    if style:
        merged.update(style)
    return merged


def _read_tau_csv(path, tau):
    frame = pd.read_csv(path)
    return frame[frame["tau"].eq(tau)].copy()


def _read_cached_members(root, tau):
    parquet = root / "cache" / "node_mean_link_length_CESM2_all_tau.parquet"
    columns = ["tau", "member", "node_id", "lat", "lon", "mean_link_length_km", "valid_link"]
    try:
        return pd.read_parquet(parquet, columns=columns, filters=[("tau", "=", tau)])
    except Exception:
        frame = pd.read_csv(root / "data" / "node_mean_link_length_CESM2_all_tau.csv", usecols=columns)
        return frame[frame["tau"].eq(tau)].copy()


def _load_plot_inputs(root, tau):
    root = Path(root)
    common = pd.read_csv(root / "data" / "common_node_index_CESM2_ERA5.csv").sort_values("node_id")
    node_summary_all = pd.read_csv(root / "data" / "node_link_length_summary_CESM2_all_tau.csv")
    node_summary = node_summary_all[node_summary_all["tau"].eq(tau)].sort_values("node_id").copy()
    era_all = pd.read_csv(root / "data" / "node_mean_link_length_ERA5_all_tau.csv")
    era = era_all[era_all["tau"].eq(tau)].sort_values("node_id").copy()
    members = _read_cached_members(root, tau)
    lat_profile = _read_tau_csv(root / "data" / "latitude_profiles_all_tau.csv", tau).sort_values("latitude")
    lon_profile = _read_tau_csv(root / "data" / "longitude_profiles_all_tau.csv", tau).sort_values("longitude")
    pdf_cesm = _read_tau_csv(root / "data" / "link_distance_pdf_summary_CESM2_all_tau.csv", tau).sort_values("distance_bin_center_km")
    pdf_era5 = _read_tau_csv(root / "data" / "link_distance_pdf_ERA5_all_tau.csv", tau).sort_values("distance_bin_center_km")
    fits = _read_tau_csv(root / "tables" / "link_distance_powerlaw_fits.csv", tau)

    expected = common["node_id"].to_numpy()
    if not np.array_equal(node_summary["node_id"].to_numpy(), expected):
        raise ValueError("CESM node-summary order does not match the cached common-node index")
    if not np.array_equal(era["node_id"].to_numpy(), expected):
        raise ValueError("ERA5 node order does not match the cached common-node index")

    return {
        "root": root,
        "tau": tau,
        "common": common,
        "node_summary": node_summary,
        "node_summary_all": node_summary_all,
        "era": era,
        "era_all": era_all,
        "members": members,
        "latitude_profiles": lat_profile,
        "longitude_profiles": lon_profile,
        "pdf_cesm": pdf_cesm,
        "pdf_era5": pdf_era5,
        "fits": fits,
    }


def compute_zonal_spatial_sd(data, lower_percentile=5, upper_percentile=95):
    """Compute SD over longitude at each latitude, then summarize members."""
    members = data["members"]
    era = data["era"]
    tau = data["tau"]

    member_sd = (
        members.groupby(["member", "lat"], sort=True)["mean_link_length_km"]
        .std(ddof=1)
        .rename("zonal_spatial_sd_km")
        .reset_index()
    )
    era_sd = (
        era.groupby("lat", sort=True)["mean_link_length_km"]
        .std(ddof=1)
        .rename("ERA5_zonal_spatial_sd_km")
    )

    rows = []
    for lat, group in member_sd.groupby("lat", sort=True):
        values = group["zonal_spatial_sd_km"].to_numpy(float)
        finite = values[np.isfinite(values)]
        rows.append({
            "tau": tau,
            "latitude": float(lat),
            "CESM_mean_zonal_spatial_sd_km": float(np.mean(finite)) if finite.size else np.nan,
            "CESM_p05_zonal_spatial_sd_km": float(np.percentile(finite, lower_percentile)) if finite.size else np.nan,
            "CESM_p95_zonal_spatial_sd_km": float(np.percentile(finite, upper_percentile)) if finite.size else np.nan,
            "ERA5_zonal_spatial_sd_km": float(era_sd.get(lat, np.nan)),
            "member_count": int(finite.size),
        })
    result = pd.DataFrame(rows)

    cache_path = data["root"] / "data" / "zonal_spatial_sd_profiles_all_tau.csv"
    if cache_path.exists():
        cached = pd.read_csv(cache_path)
        cached = cached[~cached["tau"].eq(tau)]
        result_to_save = pd.concat([cached, result], ignore_index=True).sort_values(["tau", "latitude"])
    else:
        result_to_save = result
    result_to_save.to_csv(cache_path, index=False)
    return result


def _node_values_to_grid(values, lat, lon):
    lat_vals = np.sort(np.unique(np.asarray(lat, float)))
    lon_vals = np.sort(np.unique(((np.asarray(lon, float) + 180.0) % 360.0) - 180.0))
    lat_index = {value: index for index, value in enumerate(lat_vals)}
    lon_index = {value: index for index, value in enumerate(lon_vals)}
    grid = np.full((len(lat_vals), len(lon_vals)), np.nan)
    for value, y, x in zip(values, np.asarray(lat, float), ((np.asarray(lon, float) + 180.0) % 360.0) - 180.0):
        grid[lat_index[y], lon_index[x]] = value
    return lat_vals, lon_vals, grid


def _map_levels(data, style):
    pooled = np.concatenate([
        data["node_summary_all"]["mean"].to_numpy(float),
        data["era_all"]["mean_link_length_km"].to_numpy(float),
    ])
    pooled = pooled[np.isfinite(pooled)]
    vmin = style["map_vmin"] if style["map_vmin"] is not None else float(np.percentile(pooled, 1))
    vmax = style["map_vmax"] if style["map_vmax"] is not None else float(np.percentile(pooled, 99))
    levels = np.linspace(vmin, vmax, int(style["map_level_count"]))
    ticks = style["map_ticks"] if style["map_ticks"] is not None else np.linspace(vmin, vmax, 6)
    return levels, ticks


def _style_map_axis(ax, style, bottom_labels):
    if CARTOPY_AVAILABLE:
        xticks = style["map_longitude_ticks"]
        yticks = style["map_latitude_ticks"]
        ax.gridlines(crs=ccrs.PlateCarree(), xlocs=xticks, ylocs=yticks,
                     linewidth=0.25, linestyle=":", color="0.45", alpha=0.45,
                     draw_labels=False)
        ax.set_xticks(xticks, crs=ccrs.PlateCarree())
        ax.set_yticks(yticks, crs=ccrs.PlateCarree())
        ax.set_xticklabels(["180°", "90°W", "0°", "90°E", "180°"] if bottom_labels else [])
        ax.set_yticklabels(["90°S", "45°S", "0°", "45°N", "90°N"])
    else:
        ax.set_xlim(-180, 180)
        ax.set_ylim(-90, 90)
    ax.tick_params(labelsize=style["tick_label_size"], length=2.0, pad=1.5)


def _plot_map(ax, values, valid, lat, lon, levels, style, bottom_labels=False):
    lats, lons, grid = _node_values_to_grid(values, lat, lon)
    _, _, valid_grid = _node_values_to_grid(valid.astype(float), lat, lon)
    mask = ~(valid_grid >= 0.5) | ~np.isfinite(grid)
    mapped = np.ma.masked_where(mask, grid)
    if CARTOPY_AVAILABLE:
        artist = ax.contourf(lons, lats, mapped, levels=levels, cmap=style["map_cmap"],
                             extend="both", transform=ccrs.PlateCarree(), antialiased=True)
        hatch_data = np.ma.masked_where(~mask, np.ones_like(grid))
        ax.contourf(lons, lats, hatch_data, levels=[0.5, 1.5], colors=["#f3f3f3"],
                    hatches=["///"], transform=ccrs.PlateCarree(), zorder=4, alpha=0.18)
        ax.coastlines(linewidth=0.65, color="black", zorder=8)
        ax.add_feature(cfeature.BORDERS, linewidth=0.18, edgecolor="0.25", zorder=8)
        ax.set_extent([-180, 180, -90, 90], crs=ccrs.PlateCarree())
    else:
        artist = ax.contourf(lons, lats, mapped, levels=levels, cmap=style["map_cmap"], extend="both")
    _style_map_axis(ax, style, bottom_labels)
    return artist


def _panel_label(ax, label, style):
    ax.text(0.012, 0.982, f"({label})", transform=ax.transAxes, ha="left", va="top",
            fontsize=style["panel_label_size"], fontweight="bold",
            bbox=dict(facecolor="white", edgecolor="none", alpha=0.70, pad=1.4), zorder=30)


def _style_latitude_axis(ax, xlabel, style):
    ax.set_ylim(-90, 90)
    ax.set_yticks([-90, -45, 0, 45, 90])
    ax.set_yticklabels(["90°S", "45°S", "0°", "45°N", "90°N"])
    ax.yaxis.tick_right()
    ax.yaxis.set_label_position("right")
    ax.set_ylabel("Latitude", fontsize=style["axis_label_size"])
    ax.set_xlabel(xlabel, fontsize=style["axis_label_size"])
    ax.grid(alpha=style["grid_alpha"], linestyle=":", linewidth=0.6)
    ax.tick_params(labelsize=style["tick_label_size"], pad=1.5)
    for spine in ["top", "left"]:
        ax.spines[spine].set_visible(False)


def plot_panel_a(ax, data, style, levels):
    era = data["era"]
    artist = _plot_map(
        ax,
        era["mean_link_length_km"].to_numpy(float),
        era["valid_link"].astype(bool).to_numpy(),
        era["lat"].to_numpy(float),
        era["lon"].to_numpy(float),
        levels,
        style,
        bottom_labels=False,
    )
    ax.text(0.018, 0.035, "ERA5", transform=ax.transAxes, fontsize=style["title_size"],
            bbox=dict(facecolor="white", edgecolor="none", alpha=0.72, pad=1.2), zorder=20)
    _panel_label(ax, "a", style)
    return artist


def plot_panel_b(ax, data, style, levels):
    cesm = data["node_summary"]
    valid = np.isfinite(cesm["mean"].to_numpy(float)) & (
        cesm["valid_member_fraction"].to_numpy(float) >= style["minimum_valid_member_fraction"]
    )
    artist = _plot_map(
        ax,
        cesm["mean"].to_numpy(float),
        valid,
        cesm["lat"].to_numpy(float),
        cesm["lon"].to_numpy(float),
        levels,
        style,
        bottom_labels=True,
    )
    ax.text(0.018, 0.035, "CESM2-LENS ensemble mean", transform=ax.transAxes,
            fontsize=style["title_size"],
            bbox=dict(facecolor="white", edgecolor="none", alpha=0.72, pad=1.2), zorder=20)
    _panel_label(ax, "b", style)
    return artist


def plot_panel_c(ax, data, style):
    profile = data["latitude_profiles"]
    latitude = profile["latitude"].to_numpy(float)
    ax.fill_betweenx(latitude, profile["CESM_p05"].to_numpy(float), profile["CESM_p95"].to_numpy(float),
                     color=style["cesm_color"], alpha=style["cesm_spread_alpha"], lw=0,
                     label="CESM2-LENS 5–95%")
    ax.plot(profile["ERA5"].to_numpy(float), latitude, color=style["era5_color"],
            lw=style["profile_linewidth"], label="ERA5")
    ax.plot(profile["CESM_mean"].to_numpy(float), latitude, color=style["cesm_color"],
            lw=style["profile_linewidth"], label="CESM2-LENS mean")
    if style["zonal_mean_xlim"] is not None:
        ax.set_xlim(*style["zonal_mean_xlim"])
    _style_latitude_axis(ax, "Zonal mean link length [km]", style)
    _panel_label(ax, "c", style)


def plot_panel_d(ax, zonal_sd, style):
    latitude = zonal_sd["latitude"].to_numpy(float)
    ax.fill_betweenx(
        latitude,
        zonal_sd["CESM_p05_zonal_spatial_sd_km"].to_numpy(float),
        zonal_sd["CESM_p95_zonal_spatial_sd_km"].to_numpy(float),
        color=style["cesm_color"], alpha=style["cesm_spread_alpha"], lw=0,
        label="CESM2-LENS 5–95%",
    )
    ax.plot(zonal_sd["ERA5_zonal_spatial_sd_km"].to_numpy(float), latitude,
            color=style["era5_color"], lw=style["profile_linewidth"], label="ERA5")
    ax.plot(zonal_sd["CESM_mean_zonal_spatial_sd_km"].to_numpy(float), latitude,
            color=style["cesm_color"], lw=style["profile_linewidth"], label="CESM2-LENS mean")
    if style["zonal_sd_xlim"] is not None:
        ax.set_xlim(*style["zonal_sd_xlim"])
    _style_latitude_axis(ax, "Zonal spatial SD [km]", style)
    _panel_label(ax, "d", style)


def plot_panel_e(ax, data, style):
    profile = data["longitude_profiles"]
    longitude = profile["longitude"].to_numpy(float)
    ax.fill_between(longitude, profile["CESM_p05"].to_numpy(float), profile["CESM_p95"].to_numpy(float),
                    color=style["cesm_color"], alpha=style["cesm_spread_alpha"], lw=0)
    ax.plot(longitude, profile["ERA5"].to_numpy(float), color=style["era5_color"],
            lw=style["profile_linewidth"], label="ERA5")
    ax.plot(longitude, profile["CESM_mean"].to_numpy(float), color=style["cesm_color"],
            lw=style["profile_linewidth"], label="CESM2-LENS mean")
    ax.set_xlim(-180, 180)
    if style["longitudinal_ylim"] is not None:
        ax.set_ylim(*style["longitudinal_ylim"])
    ax.set_xticks([-180, -90, 0, 90, 180])
    ax.set_xticklabels(["180°", "90°W", "0°", "90°E", "180°"])
    ax.set_xlabel("Longitude", fontsize=style["axis_label_size"])
    ax.set_ylabel("Mean link length [km]", fontsize=style["axis_label_size"])
    ax.grid(alpha=style["grid_alpha"], linestyle=":", linewidth=0.6)
    ax.tick_params(labelsize=style["tick_label_size"], pad=1.5)
    ax.legend(frameon=False, loc="upper right", ncol=2, fontsize=style["legend_size"])
    _panel_label(ax, "e", style)


def _cached_fit(ax, data, dataset, member, color, style):
    row = data["fits"][(data["fits"]["dataset"].eq(dataset)) & (data["fits"]["member"].eq(member))]
    if row.empty:
        return np.nan
    fit = row.iloc[0]
    alpha = float(fit["alpha"])
    intercept = float(fit["intercept"])
    if not np.isfinite(alpha) or not np.isfinite(intercept):
        return np.nan
    x = np.logspace(np.log10(float(fit["fit_min_km"])), np.log10(float(fit["fit_max_km"])), 100)
    y = (10.0 ** intercept) * (x ** (-alpha))
    ax.plot(x, y, color=color, lw=style["fit_linewidth"], ls=style["fit_linestyle"], zorder=5)
    return alpha


def plot_panel_f(ax, data, style):
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch

    cesm = data["pdf_cesm"]
    era = data["pdf_era5"]
    x = cesm["distance_bin_center_km"].to_numpy(float)
    mean_pdf = cesm["ensemble_mean_pdf"].to_numpy(float)
    p05 = cesm["p05_pdf"].to_numpy(float)
    p95 = cesm["p95_pdf"].to_numpy(float)
    x_era = era["distance_bin_center_km"].to_numpy(float)
    era_pdf = era["pdf"].to_numpy(float)
    xlim = style["pdf_xlim"] or (float(np.nanmin(x)), float(np.nanmax(x)))

    if style["shade_long_range"]:
        ax.axvspan(style["divider_km"], xlim[1], color=style["long_range_facecolor"],
                   alpha=style["long_range_alpha"], zorder=0)

    finite_spread = np.isfinite(p05) & np.isfinite(p95) & (p05 > 0) & (p95 > 0)
    ax.vlines(x[finite_spread], p05[finite_spread], p95[finite_spread],
              color=style["cesm_color"], alpha=style["pdf_uncertainty_line_alpha"],
              linewidth=style["pdf_uncertainty_linewidth"], zorder=2)
    ax.fill_between(x, p05, p95, where=finite_spread, color=style["cesm_color"],
                    alpha=style["pdf_uncertainty_alpha"], linewidth=0, zorder=1)

    marker_linestyle = "-" if style["pdf_connect_markers"] else "None"
    ax.plot(x, mean_pdf, marker=style["pdf_marker"], linestyle=marker_linestyle,
            ms=style["pdf_marker_size"], mfc="none", mec=style["cesm_color"],
            mew=style["pdf_marker_edgewidth"], color=style["cesm_color"], zorder=4)
    ax.plot(x_era, era_pdf, marker=style["pdf_marker"], linestyle=marker_linestyle,
            ms=style["pdf_marker_size"], mfc="none", mec=style["era5_color"],
            mew=style["pdf_marker_edgewidth"], color=style["era5_color"], zorder=4)

    ax.axvline(style["divider_km"], color=style["divider_color"],
               lw=style["divider_linewidth"], ls=style["divider_linestyle"], zorder=3)

    alpha_cesm = _cached_fit(ax, data, "CESM2-LENS ensemble mean", "ensemble_mean", style["cesm_color"], style)
    alpha_era5 = _cached_fit(ax, data, "ERA5", "ERA5", style["era5_color"], style)
    if np.isfinite(alpha_cesm) and np.isfinite(alpha_era5):
        ax.text(0.04, 0.07,
                r"$p(d)\propto d^{-\alpha}$" + "\n" +
                fr"$\alpha_{{CESM}}$={alpha_cesm:.2f}, $\alpha_{{ERA5}}$={alpha_era5:.2f}",
                transform=ax.transAxes, ha="left", va="bottom", fontsize=style["font_size"] - 1,
                bbox=dict(facecolor="white", edgecolor="0.8", linewidth=0.4, alpha=0.82, pad=2.0))

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(*xlim)
    positive = np.r_[p05[np.isfinite(p05) & (p05 > 0)],
                     mean_pdf[np.isfinite(mean_pdf) & (mean_pdf > 0)],
                     era_pdf[np.isfinite(era_pdf) & (era_pdf > 0)]]
    ylim = style["pdf_ylim"] or (positive.min() * 0.45, positive.max() * 2.4)
    ax.set_ylim(*ylim)

    short_x = np.sqrt(xlim[0] * style["divider_km"])
    long_x = np.sqrt(style["divider_km"] * xlim[1])
    ax.text(short_x, 0.96, style["short_range_text"], transform=ax.get_xaxis_transform(),
            ha="center", va="top", fontsize=style["font_size"] - 1, color="0.25")
    ax.text(long_x, 0.96, style["long_range_text"], transform=ax.get_xaxis_transform(),
            ha="center", va="top", fontsize=style["font_size"] - 1, color="0.25")
    ax.text(style["divider_km"], 0.82, style["divider_label"], transform=ax.get_xaxis_transform(),
            ha="right", va="top", rotation=90, fontsize=style["font_size"] - 1, color="0.30")

    ax.set_xlabel("Geographical link distance [km]", fontsize=style["axis_label_size"])
    ax.set_ylabel("Probability density", fontsize=style["axis_label_size"])
    ax.set_xticks(style["pdf_xticks"])
    ax.get_xaxis().set_major_formatter(ScalarFormatter())
    ax.tick_params(labelsize=style["tick_label_size"])
    ax.grid(alpha=style["grid_alpha"], which="major", linestyle=":")
    ax.grid(alpha=0.08, which="minor", linestyle=":")
    handles = [
        Line2D([], [], marker=style["pdf_marker"], linestyle="None", color=style["era5_color"],
               markerfacecolor="none", markeredgewidth=style["pdf_marker_edgewidth"], label="ERA5"),
        Line2D([], [], marker=style["pdf_marker"], linestyle="None", color=style["cesm_color"],
               markerfacecolor="none", markeredgewidth=style["pdf_marker_edgewidth"], label="CESM2-LENS ensemble mean"),
        Patch(facecolor=style["cesm_color"], edgecolor="none", alpha=style["cesm_spread_alpha"],
              label="CESM2-LENS 5–95%"),
    ]
    ax.legend(handles=handles, frameon=False, loc=style["pdf_legend_loc"],
              bbox_to_anchor=style["pdf_legend_bbox"], fontsize=style["legend_size"])
    _panel_label(ax, "f", style)


def _save(fig, base, style):
    base = Path(base)
    base.parent.mkdir(parents=True, exist_ok=True)
    saved = []
    if style["save_pdf"]:
        path = base.with_suffix(".pdf")
        fig.savefig(path, bbox_inches="tight")
        saved.append(path)
    if style["save_png"]:
        path = base.with_suffix(".png")
        fig.savefig(path, dpi=style["dpi"], bbox_inches="tight")
        saved.append(path)
    return saved


def _tau_figure_destination(root, tau):
    """Return the established main/SI folder and canonical combined filename."""
    tau = int(tau)
    if tau == 10:
        folder = root / "figures" / "tau10_main"
        combined_name = "Figure_link_length_tau10_MAIN"
    else:
        folder = root / "figures" / f"tau{tau:02d}_supplementary"
        combined_name = f"Figure_link_length_tau{tau:02d}_SI"
    return folder, folder / combined_name


def _save_individual_panels(data, zonal_sd, levels, map_ticks, style, output_folder, tau):
    """Save final panels A--F in the same tau-specific folder as the combined plot."""
    projection = ccrs.PlateCarree() if CARTOPY_AVAILABLE else None

    for label, function, filename in [
        ("a", plot_panel_a, f"panel_a_ERA5_mean_link_length_tau{tau:02d}"),
        ("b", plot_panel_b, f"panel_b_CESM_mean_link_length_tau{tau:02d}"),
    ]:
        fig = plt.figure(figsize=(8.2, 3.8))
        ax = fig.add_subplot(111, projection=projection) if CARTOPY_AVAILABLE else fig.add_subplot(111)
        artist = function(ax, data, style, levels)
        colorbar = fig.colorbar(artist, ax=ax, orientation="vertical", pad=0.025, shrink=0.90)
        colorbar.set_label("Mean link length [km]", fontsize=style["axis_label_size"])
        colorbar.set_ticks(map_ticks)
        colorbar.ax.yaxis.set_major_formatter(FormatStrFormatter("%0.0f"))
        colorbar.ax.tick_params(labelsize=style["tick_label_size"])
        _save(fig, output_folder / filename, style)
        plt.close(fig)

    panel_specs = [
        (f"panel_c_zonal_profile_tau{tau:02d}", plot_panel_c, data, (3.0, 4.4)),
        (f"panel_d_zonal_spatial_SD_profile_tau{tau:02d}", plot_panel_d, zonal_sd, (3.0, 4.4)),
        (f"panel_e_longitude_profile_tau{tau:02d}", plot_panel_e, data, (8.8, 2.8)),
        (f"panel_f_link_distance_pdf_tau{tau:02d}", plot_panel_f, data, (8.8, 4.2)),
    ]
    for filename, function, payload, size in panel_specs:
        fig, ax = plt.subplots(figsize=size)
        function(ax, payload, style)
        _save(fig, output_folder / filename, style)
        plt.close(fig)


def plot_old_icv_spread_diagnostic(data, style, output_base=None):
    """Optional old metric: inter-member SD of member-wise zonal means."""
    member_means = (
        data["members"].groupby(["member", "lat"])["mean_link_length_km"]
        .mean().unstack("member")
    )
    latitude = member_means.index.to_numpy(float)
    spread = member_means.std(axis=1, ddof=1).to_numpy(float)
    fig, ax = plt.subplots(figsize=(3.0, 4.4))
    ax.plot(spread, latitude, color=style["cesm_color"], lw=style["profile_linewidth"])
    _style_latitude_axis(ax, "Inter-member SD of zonal mean [km]", style)
    ax.text(0.05, 0.05, "Optional diagnostic; not panel (d)", transform=ax.transAxes,
            fontsize=style["font_size"] - 1)
    if output_base is not None:
        _save(fig, output_base, style)
    return fig, ax


def plot_combined_figure2(style=None, tau=10, root=ROOT, output_base=None):
    """Create final Figure 2 solely from saved derived products."""
    style = _style(style)
    root = Path(root)
    data = _load_plot_inputs(root, tau)
    zonal_sd = compute_zonal_spatial_sd(data)
    levels, map_ticks = _map_levels(data, style)

    mpl.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": style["font_size"],
        "axes.labelsize": style["axis_label_size"],
        "xtick.labelsize": style["tick_label_size"],
        "ytick.labelsize": style["tick_label_size"],
        "legend.fontsize": style["legend_size"],
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })

    projection = ccrs.PlateCarree() if CARTOPY_AVAILABLE else None
    fig = plt.figure(figsize=style["figure_size"], constrained_layout=False)
    gs = gridspec.GridSpec(
        4, 3, figure=fig,
        width_ratios=[0.18, 5.2, 1.15],
        height_ratios=[2.0, 2.0, 0.90, 2.30],
        left=style["left"], right=style["right"],
        bottom=style["bottom"], top=style["top"],
        wspace=style["wspace"], hspace=style["hspace"],
    )
    colorbar_axis = fig.add_subplot(gs[0:2, 0])
    ax_a = fig.add_subplot(gs[0, 1], projection=projection) if CARTOPY_AVAILABLE else fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[0, 2])
    ax_b = fig.add_subplot(gs[1, 1], projection=projection) if CARTOPY_AVAILABLE else fig.add_subplot(gs[1, 1])
    ax_d = fig.add_subplot(gs[1, 2])
    ax_e = fig.add_subplot(gs[2, 1])
    blank = fig.add_subplot(gs[2, 2]); blank.axis("off")
    ax_f = fig.add_subplot(gs[3, :])

    plot_panel_a(ax_a, data, style, levels)
    map_artist = plot_panel_b(ax_b, data, style, levels)
    colorbar = fig.colorbar(map_artist, cax=colorbar_axis, orientation="vertical")
    colorbar.set_label("Mean link length [km]", fontsize=style["axis_label_size"], labelpad=6)
    colorbar.set_ticks(map_ticks)
    colorbar.ax.yaxis.set_major_formatter(FormatStrFormatter("%0.0f"))
    colorbar.ax.tick_params(labelsize=style["tick_label_size"], pad=2)
    colorbar.outline.set_linewidth(0.5)
    plot_panel_c(ax_c, data, style)
    plot_panel_d(ax_d, zonal_sd, style)
    plot_panel_e(ax_e, data, style)
    plot_panel_f(ax_f, data, style)

    output_folder, canonical_output_base = _tau_figure_destination(root, tau)
    output_base = Path(output_base) if output_base is not None else canonical_output_base
    saved = _save(fig, output_base, style)

    if style["save_individual_panels"]:
        _save_individual_panels(data, zonal_sd, levels, map_ticks, style, output_folder, int(tau))

    if style["save_old_icv_diagnostic"]:
        diagnostic_fig, _ = plot_old_icv_spread_diagnostic(
            data, style, root / "figures" / "diagnostics" / f"panel_d_old_inter_member_zonal_mean_sd_tau{tau:02d}"
        )
        plt.close(diagnostic_fig)

    manifest = {
        "tau": tau,
        "figure_pdf": str(output_base.with_suffix(".pdf")),
        "figure_png": str(output_base.with_suffix(".png")),
        "zonal_spatial_sd_table": str(root / "data" / "zonal_spatial_sd_profiles_all_tau.csv"),
        "panel_c": "zonal mean with CESM member 5th–95th percentile envelope",
        "panel_d": "zonal spatial SD over longitude with CESM member 5th–95th percentile envelope",
        "panel_f_marker_connections": bool(style["pdf_connect_markers"]),
        "divider_km": float(style["divider_km"]),
        "heavy_calculations_rerun": False,
    }
    plt.close(fig)
    return manifest


def plot_all_tau_figures(style=None, taus=(3, 5, 8, 10, 15), root=ROOT):
    """Generate final combined and individual figures for every cached tau."""
    style = _style(style)
    root = Path(root)
    manifests = [plot_combined_figure2(style=style, tau=int(tau), root=root) for tau in taus]
    manifest = pd.DataFrame(manifests).sort_values("tau")
    manifest.to_csv(root / "tables" / "Figure2_all_tau_plot_manifest.csv", index=False)
    return manifest


if __name__ == "__main__":
    result = plot_all_tau_figures()
    print("=" * 60)
    print("FINAL LINK-LENGTH FIGURES COMPLETE")
    print("=" * 60)
    print("Original folder modified:\nNO")
    print(f"Copied folder:\n{ROOT}")
    print("Heavy calculations rerun:\nNO")
    print("Panel C:\nzonal mean + CESM 5--95% spread")
    print("Panel D:\nzonal spatial SD + CESM 5--95% spread")
    print("Panel F marker connections removed:\nYES")
    print(f"Tau values:\n{', '.join(str(int(tau)) for tau in result['tau'])}")
    print(f"2500 km divider:\n{'YES' if result['divider_km'].eq(2500).all() else 'NO'}")
    print("Short/long-range labels:\nYES")
    print("Plot-style configuration exposed:\nYES")
    print(f"Combined plotting function:\n{Path(__file__).resolve()}:plot_all_tau_figures")
    print("Figures root:\n" + str(ROOT / "figures"))
    print("=" * 60)
