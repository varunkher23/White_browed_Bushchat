# One-shot: clip/compress relevant GIS into Cursor_repo/GIS_Layers for GitHub.
# Run from project root:  python Cursor_repo/_pack_gis_layers.py

from __future__ import annotations

from pathlib import Path

import geopandas as gpd
import numpy as np
import rasterio
from rasterio.enums import Resampling
from rasterio.transform import from_bounds
from rasterio.windows import from_bounds as window_from_bounds
from shapely.ops import unary_union

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "GIS_Layers"
DST = ROOT / "Cursor_repo" / "GIS_Layers"
PAD_M = 8000.0
RES_M = 30.0  # compact binary masks / kharif


def ensure_dirs() -> None:
    for sub in ("masks", "strata", "Study_blocks"):
        (DST / sub).mkdir(parents=True, exist_ok=True)


def study_bounds_32642():
    parts = []
    for name in ("sampled_blocks.geojson", "extrapolation_blocks.geojson"):
        g = gpd.read_file(SRC / "Study_blocks" / name)
        if g.crs is None:
            g = g.set_crs(32642)
        else:
            g = g.to_crs(32642)
        parts.append(g)
    union = unary_union([p.union_all() for p in parts])
    minx, miny, maxx, maxy = union.bounds
    return (minx - PAD_M, miny - PAD_M, maxx + PAD_M, maxy + PAD_M)


def write_clipped_mask(src_path: Path, dst_path: Path, bounds) -> None:
    minx, miny, maxx, maxy = bounds
    width = int(np.ceil((maxx - minx) / RES_M))
    height = int(np.ceil((maxy - miny) / RES_M))
    transform = from_bounds(minx, miny, maxx, maxy, width, height)

    with rasterio.open(src_path) as src:
        win = window_from_bounds(minx, miny, maxx, maxy, transform=src.transform)
        win = win.round_offsets().round_lengths()
        data = src.read(
            1,
            window=win,
            boundless=True,
            fill_value=0,
            out_shape=(height, width),
            resampling=Resampling.nearest,
        )
    out = np.where(data == 1, 1, 0).astype(np.uint8)

    profile = {
        "driver": "GTiff",
        "height": height,
        "width": width,
        "count": 1,
        "dtype": "uint8",
        "crs": "EPSG:32642",
        "transform": transform,
        "compress": "lzw",
        "tiled": True,
        "blockxsize": 256,
        "blockysize": 256,
        "nodata": 0,
    }
    with rasterio.open(dst_path, "w", **profile) as dst:
        dst.write(out, 1)
    mb = dst_path.stat().st_size / 1e6
    print(f"  {dst_path.name}: {mb:.2f} MB")


def write_vector(src: Path, dst: Path, simplify_m: float | None = None) -> None:
    g = gpd.read_file(src)
    if g.crs is None:
        g = g.set_crs(4326)
    g = g[~g.geometry.is_empty & g.geometry.notna()].copy()
    g["geometry"] = g.geometry.make_valid()
    if simplify_m and simplify_m > 0:
        # simplify in metres then back to WGS84 for compact geojson
        g32642 = g.to_crs(32642)
        g32642["geometry"] = g32642.geometry.simplify(simplify_m, preserve_topology=True)
        g = g32642.to_crs(4326)
    # Drop bulky attribute columns when present
    keep = [c for c in g.columns if c == "geometry" or c.lower() in {
        "name", "id", "id_6km", "landcover", "enclosure", "fid", "block", "nw_clid", "mnrid_6"
    }]
    if "geometry" in keep and len(keep) > 1:
        g = g[keep]
    if dst.suffix.lower() == ".gpkg":
        if dst.exists():
            dst.unlink()
        g.to_file(dst, driver="GPKG")
    else:
        g.to_file(dst, driver="GeoJSON")
    print(f"  {dst.name}: {dst.stat().st_size / 1e6:.2f} MB ({len(g)} feats)")


def write_grid_clip(bounds_32642, dst: Path) -> None:
    shp = SRC / "Jaisalmer_500m_WGS84.shp"
    grid = gpd.read_file(shp)
    grid = grid.to_crs(32642)
    minx, miny, maxx, maxy = bounds_32642
    from shapely.geometry import box

    clip = box(minx, miny, maxx, maxy)
    hit = grid.intersects(clip)
    grid = grid.loc[hit, ["ID", "ID2", "Block", "geometry"]].copy()
    grid = grid.to_crs(4326)
    if dst.exists():
        dst.unlink()
    grid.to_file(dst, driver="GPKG")
    print(f"  {dst.name}: {dst.stat().st_size / 1e6:.2f} MB ({len(grid)} cells)")


def copy_small_bird_grids() -> None:
    # Keep as GeoPackage subset of attributes
    shp = SRC / "small_bird_grids.shp"
    if not shp.exists():
        print("  skip small_bird_grids (missing)")
        return
    g = gpd.read_file(shp)
    cols = [c for c in g.columns if c == "geometry" or c in {
        "ID", "ID2", "Block", "Land_cover", "New_CellID", "minorID", "minorID2"
    }]
    g = g[cols]
    dst = DST / "small_bird_grids.gpkg"
    if dst.exists():
        dst.unlink()
    g.to_file(dst, driver="GPKG")
    print(f"  {dst.name}: {dst.stat().st_size / 1e6:.2f} MB ({len(g)} feats)")


def main() -> None:
    ensure_dirs()
    bounds = study_bounds_32642()
    print("Study clip bounds (32642 + pad):", bounds)

    print("Masks …")
    for name in ("irrigated_ag", "rocky", "settlement", "undulating", "water"):
        write_clipped_mask(
            SRC / "masks" / f"{name}.tif",
            DST / "masks" / f"{name}.tif",
            bounds,
        )

    print("Kharif …")
    write_clipped_mask(
        SRC / "strata" / "kharif_ag.tif",
        DST / "strata" / "kharif_ag.tif",
        bounds,
    )

    print("Vectors …")
    write_vector(
        SRC / "Study_blocks" / "sampled_blocks.geojson",
        DST / "Study_blocks" / "sampled_blocks.geojson",
        simplify_m=None,
    )
    write_vector(
        SRC / "Study_blocks" / "extrapolation_blocks.geojson",
        DST / "Study_blocks" / "extrapolation_blocks.geojson",
        simplify_m=None,
    )
    write_vector(
        SRC / "strata" / "protected_grassland.geojson",
        DST / "strata" / "protected_grassland.geojson",
        simplify_m=5.0,
    )
    # Prefer geojson enclosures for analysis; keep simplified kml-free gpkg for maps too
    write_vector(
        SRC / "strata" / "protected_grassland.kml",
        DST / "strata" / "enclosures.gpkg",
        simplify_m=5.0,
    )
    write_vector(
        SRC / "strata" / "regenerating_agri.geojson",
        DST / "strata" / "regenerating_agri.geojson",
        simplify_m=5.0,
    )
    write_vector(
        SRC / "strata" / "Desert National Park.kmz",
        DST / "strata" / "desert_national_park.gpkg",
        simplify_m=10.0,
    )

    print("500 m grid (clipped) …")
    write_grid_clip(bounds, DST / "jaisalmer_500m_clip.gpkg")

    print("Survey grids …")
    copy_small_bird_grids()

    # Size summary
    total = sum(p.stat().st_size for p in DST.rglob("*") if p.is_file())
    print(f"Done. Cursor_repo/GIS_Layers total = {total / 1e6:.2f} MB")


if __name__ == "__main__":
    main()
