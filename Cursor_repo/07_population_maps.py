# =============================================================================
# 07_population_maps.py — single map (1 km density + masks + boundaries)
# =============================================================================
# python Cursor_repo/07_population_maps.py
# =============================================================================

from __future__ import annotations

from pathlib import Path

import geopandas as gpd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.ticker as mticker
import numpy as np
import pandas as pd
import rasterio
from matplotlib.colors import Normalize
from matplotlib_scalebar.scalebar import ScaleBar
from pyproj import Transformer
from rasterio import warp
from rasterio.enums import Resampling
from rasterio.transform import from_bounds
from rasterio.windows import from_bounds as window_from_bounds
from shapely.geometry import box

try:
    import contextily as cx
except ImportError:  # pragma: no cover
    cx = None

ROOT = Path(__file__).resolve().parents[1]
CUR = ROOT / "Cursor_repo"
OUT, FIG, GIS = CUR / "outputs", CUR / "outputs" / "figures", CUR / "GIS_Layers"
FIG.mkdir(parents=True, exist_ok=True)

BLOCKS_S = GIS / "Study_blocks" / "sampled_blocks.geojson"
BLOCKS_E = GIS / "Study_blocks" / "extrapolation_blocks.geojson"
GPKG_S = OUT / "08_population_projection_500m_sampled.gpkg"
GPKG_E = OUT / "08_population_projection_500m_extrapolation.gpkg"
ENCLOSURES = GIS / "strata" / "enclosures.gpkg"
DNP = GIS / "strata" / "desert_national_park.gpkg"
MASK_TIFS = [
    GIS / "masks" / f"{n}.tif"
    for n in ("irrigated_ag", "rocky", "settlement", "undulating", "water")
]
OUT_PNG = FIG / "07_study_blocks_masks.png"

WEB_MERCATOR, ANALYSIS_CRS = "EPSG:3857", "EPSG:32642"
MASK_RES_M, DENSITY_RES_M, PAD_M = 30.0, 1000.0, 6000.0
OUT_DPI = 600
COL_INTENSIVE = "#0B3D91"   # deep blue
COL_EXTENT = "#6D28D9"      # violet — distinct from orange abundance
COL_UNSUIT = "#374151"
COL_ENCLOSURE = "#65A30D"   # lime-olive enclosures
COL_DNP = "#14532D"         # dark green DNP


def load_blocks(path: Path) -> gpd.GeoDataFrame:
    g = gpd.read_file(path)
    return (g.set_crs(ANALYSIS_CRS) if g.crs is None else g.to_crs(ANALYSIS_CRS))


def outer_boundary(gdf: gpd.GeoDataFrame) -> gpd.GeoDataFrame:
    geom = gdf.geometry.make_valid().union_all().buffer(2).buffer(-2)
    return gpd.GeoDataFrame({"geometry": [geom]}, crs=gdf.crs)


def load_vector(path: Path) -> gpd.GeoDataFrame:
    g = gpd.read_file(path)
    if g.crs is None:
        g = g.set_crs(4326)
    g = g[~g.geometry.is_empty & g.geometry.notna()].copy()
    g["geometry"] = g.geometry.make_valid()
    return g.to_crs(WEB_MERCATOR)


def map_bounds(sampled, extrap):
    u = gpd.GeoSeries(list(sampled.geometry) + list(extrap.geometry), crs=ANALYSIS_CRS).union_all()
    minx, miny, maxx, maxy = u.bounds
    return (minx - PAD_M, miny - PAD_M, maxx + PAD_M, maxy + PAD_M)


def build_unsuitable(bounds):
    minx, miny, maxx, maxy = bounds
    w = int(np.ceil((maxx - minx) / MASK_RES_M))
    h = int(np.ceil((maxy - miny) / MASK_RES_M))
    transform = from_bounds(minx, miny, maxx, maxy, w, h)
    unsuitable = np.zeros((h, w), dtype=np.uint8)
    for path in MASK_TIFS:
        with rasterio.open(path) as src:
            win = window_from_bounds(minx, miny, maxx, maxy, transform=src.transform)
            win = win.round_offsets().round_lengths()
            data = src.read(
                1, window=win, boundless=True, fill_value=0,
                out_shape=(h, w), resampling=Resampling.nearest,
            )
            unsuitable = np.where(data == 1, 1, unsuitable)
    return unsuitable, transform


def to_mercator(arr, transform_32642, bounds):
    minx, miny, maxx, maxy = bounds
    mx, my = warp.transform(ANALYSIS_CRS, WEB_MERCATOR, [minx, maxx], [miny, maxy])
    m_minx, m_maxx, m_miny, m_maxy = min(mx), max(mx), min(my), max(my)
    w = int(np.ceil((m_maxx - m_minx) / MASK_RES_M))
    h = int(np.ceil((m_maxy - m_miny) / MASK_RES_M))
    dst_transform = from_bounds(m_minx, m_miny, m_maxx, m_maxy, w, h)
    dst = np.zeros((h, w), dtype=arr.dtype)
    warp.reproject(
        source=arr, destination=dst,
        src_transform=transform_32642, src_crs=ANALYSIS_CRS,
        dst_transform=dst_transform, dst_crs=WEB_MERCATOR,
        resampling=Resampling.nearest,
    )
    return dst, (m_minx, m_maxx, m_miny, m_maxy)


def unsuitable_rgba(arr):
    rgba = np.zeros((*arr.shape, 4), dtype=np.float32)
    hit = arr == 1
    rgba[hit, 0], rgba[hit, 1], rgba[hit, 2], rgba[hit, 3] = 0.216, 0.255, 0.318, 0.55
    return rgba


def density_1km() -> gpd.GeoDataFrame:
    parts = [gpd.read_file(p) for p in (GPKG_S, GPKG_E)]
    cells = gpd.GeoDataFrame(pd.concat(parts, ignore_index=True), crs=parts[0].crs)
    if "ID2" in cells.columns:
        cells["_p"] = np.where(cells["block_set"].eq("sampled"), 1, 0)
        cells = cells.sort_values("_p").drop_duplicates("ID2", keep="last").drop(columns="_p")
    cells = cells.to_crs(ANALYSIS_CRS)
    cells["N_hat"] = cells["N_hat"].astype(float)
    c = cells.geometry.centroid
    cells["ix"], cells["iy"] = np.floor(c.x / DENSITY_RES_M).astype(int), np.floor(c.y / DENSITY_RES_M).astype(int)
    agg = cells.groupby(["ix", "iy"], as_index=False).agg(N_hat=("N_hat", "sum"))
    geoms = [
        box(r.ix * DENSITY_RES_M, r.iy * DENSITY_RES_M,
            (r.ix + 1) * DENSITY_RES_M, (r.iy + 1) * DENSITY_RES_M)
        for r in agg.itertuples(index=False)
    ]
    return gpd.GeoDataFrame(agg, geometry=geoms, crs=ANALYSIS_CRS).to_crs(WEB_MERCATOR)


def add_basemap(ax) -> None:
    ax.set_facecolor("#e8eef3")
    if cx is None:
        return
    for src in (
        getattr(cx.providers.Esri, "WorldGrayCanvas", None),
        getattr(getattr(cx.providers, "OpenStreetMap", None), "Mapnik", None),
    ):
        if src is None:
            continue
        try:
            cx.add_basemap(ax, source=src, attribution=False, zoom=13, alpha=0.95)
            return
        except Exception:
            continue


def lonlat_ticks(ax) -> None:
    to_ll = Transformer.from_crs(WEB_MERCATOR, "EPSG:4326", always_xy=True)

    def x_fmt(x, _):
        lon, _lat = to_ll.transform(x, np.mean(ax.get_ylim()))
        return f"{lon:.2f}°E"

    def y_fmt(y, _):
        _lon, lat = to_ll.transform(np.mean(ax.get_xlim()), y)
        return f"{lat:.2f}°N"

    ax.xaxis.set_major_formatter(mticker.FuncFormatter(x_fmt))
    ax.yaxis.set_major_formatter(mticker.FuncFormatter(y_fmt))
    ax.xaxis.set_major_locator(mticker.MaxNLocator(5))
    ax.yaxis.set_major_locator(mticker.MaxNLocator(6))
    ax.tick_params(labelsize=8, colors="#333333")
    ax.set_xlabel("Longitude", fontsize=9)
    ax.set_ylabel("Latitude", fontsize=9)


def main() -> None:
    for p in (GPKG_S, GPKG_E, ENCLOSURES, DNP, *MASK_TIFS, BLOCKS_S, BLOCKS_E):
        if not p.exists():
            raise FileNotFoundError(p)

    sampled, extrap = load_blocks(BLOCKS_S), load_blocks(BLOCKS_E)
    bounds = map_bounds(sampled, extrap)
    unsuit, transform = build_unsuitable(bounds)
    unsuit_m, extent = to_mercator(unsuit, transform, bounds)
    cells = density_1km()
    vmax = float(np.ceil(cells["N_hat"].max() * 10) / 10) or 1.0

    intensive = outer_boundary(sampled).to_crs(WEB_MERCATOR)
    study = outer_boundary(extrap).to_crs(WEB_MERCATOR)
    enclosures, dnp = load_vector(ENCLOSURES), load_vector(DNP)

    fig, ax = plt.subplots(figsize=(11.5, 13.0))
    ax.set_xlim(extent[0], extent[1])
    ax.set_ylim(extent[2], extent[3])
    add_basemap(ax)

    cells.plot(ax=ax, column="N_hat", cmap="Oranges", vmin=0, vmax=vmax,
               linewidth=0, edgecolor="none", alpha=0.88, zorder=3, legend=False)
    ax.imshow(unsuitable_rgba(unsuit_m), extent=extent, origin="upper",
              interpolation="nearest", zorder=4, aspect="equal")
    enclosures.boundary.plot(ax=ax, color=COL_ENCLOSURE, linewidth=1.3, zorder=5)
    dnp.boundary.plot(ax=ax, color=COL_DNP, linewidth=2.0, linestyle="--", zorder=6)
    study.boundary.plot(ax=ax, color=COL_EXTENT, linewidth=2.0, zorder=7)
    intensive.boundary.plot(ax=ax, color=COL_INTENSIVE, linewidth=2.4, zorder=8)

    lonlat_ticks(ax)
    x0, x1 = ax.get_xlim()
    y0, y1 = ax.get_ylim()
    ax.annotate(
        "N",
        xy=(x0 + 0.06 * (x1 - x0), y0 + 0.94 * (y1 - y0)),
        xytext=(x0 + 0.06 * (x1 - x0), y0 + 0.88 * (y1 - y0)),
        arrowprops=dict(arrowstyle="-|>", color="#222", lw=1.3),
        ha="center", fontsize=10, fontweight="bold", zorder=10,
    )
    ax.add_artist(ScaleBar(
        1, location="lower left", box_alpha=0.9, pad=0.5, border_pad=0.6,
        font_properties={"size": 9}, color="#222", box_color="white",
    ))

    sm = plt.cm.ScalarMappable(cmap="Oranges", norm=Normalize(0, vmax))
    sm.set_array([])
    # Colorbar alone on the right; keep it short so it stays clear of the layer legend
    cbar = fig.colorbar(sm, ax=ax, fraction=0.028, pad=0.02, shrink=0.42, anchor=(0.0, 0.72))
    cbar.set_label(r"$\hat{N}$ (birds / km$^{2}$ cell)", fontsize=10)
    cbar.ax.tick_params(labelsize=9)

    handles = [
        mpatches.Patch(facecolor="none", edgecolor=COL_INTENSIVE, linewidth=2.2,
                       label="Intensive Study Area"),
        mpatches.Patch(facecolor="none", edgecolor=COL_EXTENT, linewidth=2.0,
                       label="Study Extent"),
        mpatches.Patch(facecolor="none", edgecolor=COL_ENCLOSURE, linewidth=1.3,
                       label="Enclosures"),
        mpatches.Patch(facecolor="none", edgecolor=COL_DNP, linewidth=2.0,
                       linestyle="--", label="Desert National Park"),
        mpatches.Patch(facecolor=COL_UNSUIT, edgecolor=COL_UNSUIT, alpha=0.7,
                       label="Unsuitable (masks)"),
    ]
    # Place in empty lower-left map area (above scale bar), clear of study blocks
    ax.legend(
        handles=handles,
        loc="lower left",
        bbox_to_anchor=(0.015, 0.07),
        borderaxespad=0.0,
        fontsize=9,
        frameon=True,
        fancybox=False,
        framealpha=0.95,
        edgecolor="#bbb",
        title="Layers",
        title_fontsize=9,
    )
    fig.subplots_adjust(left=0.08, right=0.90, top=0.97, bottom=0.06)
    fig.savefig(OUT_PNG, dpi=OUT_DPI, bbox_inches="tight", facecolor="white",
                pad_inches=0.2)
    plt.close(fig)
    print(f"Wrote {OUT_PNG} ({OUT_DPI} dpi)")


if __name__ == "__main__":
    main()
