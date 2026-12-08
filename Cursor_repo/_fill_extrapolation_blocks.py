# Fill missing 6 km grids so extrapolation clusters are full rectangles.
# Upper (N): add 3 → 3×3; Lower (S): add 1 → 4×3.
from __future__ import annotations

from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
from shapely.affinity import translate

ROOT = Path(__file__).resolve().parents[1]
PATH = ROOT / "Cursor_repo" / "GIS_Layers" / "Study_blocks" / "extrapolation_blocks.geojson"
ROOT_PATH = ROOT / "GIS_Layers" / "Study_blocks" / "extrapolation_blocks.geojson"

# Rotated grid basis (~5.9 km centroid steps)
U = np.array([-2569.5, 5312.8])  # +1 i
V = np.array([5313.0, 2568.3])   # +1 j


def main() -> None:
    gdf = gpd.read_file(PATH)
    gdf = gdf.set_crs(32642) if gdf.crs is None else gdf.to_crs(32642)
    if "33_C" in set(gdf.ID_6km):
        print("Fill cells already present; skipping geometry write.")
        return

    origin = gdf.loc[gdf.ID_6km == "34_B"].geometry.centroid.iloc[0]
    origin_xy = np.array([origin.x, origin.y])
    uinv = np.linalg.inv(np.column_stack([U, V]))

    def geom_shift(ref_id: str, di: int, dj: int):
        geom = gdf.loc[gdf.ID_6km == ref_id].geometry.iloc[0]
        if geom.geom_type == "MultiPolygon":
            geom = list(geom.geoms)[0]
        dx, dy = di * U + dj * V
        return translate(geom, xoff=float(dx), yoff=float(dy))

    # id, ref, di, dj, landcover, enclosure, Block, Nw_ClID, MnrID_6
    specs = [
        ("33_C", "33_A", 0, 1, "Enclosure", 1, "B", 33, "C"),      # south (-1,1)
        ("36_C", "36_D", 1, 0, "Agropastoral", 0, "A", 36, "C"),  # north (5,1)
        ("37_D", "36_D", 2, 0, "Agropastoral", 0, "A", 37, "D"),  # north (6,1)
        ("48_D", "48_B", 0, 1, "Agropastoral", 0, "C", 48, "D"),  # north (6,3)
    ]

    rows = []
    for i, (sid, ref, di, dj, lc, enc, block, nw, mnr) in enumerate(specs):
        geom = geom_shift(ref, di, dj)
        c = geom.centroid
        ij = np.round(uinv @ (np.array([c.x, c.y]) - origin_xy)).astype(int)
        print(f"add {sid} ij={tuple(ij)} via {ref}+({di},{dj})")
        rows.append(
            {
                "fid": float(gdf.fid.max() + 1 + i),
                "Block": block,
                "Nw_ClID": int(nw),
                "MnrID_6": mnr,
                "ID_6km": sid,
                "Enclosure": int(enc),
                "Landcover": lc,
                "geometry": geom,
            }
        )

    keep = ["fid", "Block", "Nw_ClID", "MnrID_6", "ID_6km", "Enclosure", "Landcover", "geometry"]
    new_gdf = gpd.GeoDataFrame(rows, crs=gdf.crs)
    out = gpd.GeoDataFrame(
        pd.concat([gdf[keep], new_gdf[keep]], ignore_index=True),
        crs=gdf.crs,
    )

    cy = out.geometry.centroid.y
    n_north = int((cy > 2974000).sum())
    n_south = int((cy <= 2974000).sum())
    print(f"N/S counts: {n_north}/{n_south}")
    if n_north != 9 or n_south != 12:
        raise SystemExit(f"Unexpected cluster sizes: N={n_north} S={n_south}")

    out.to_file(PATH, driver="GeoJSON")
    print("wrote", PATH, "n=", len(out))
    if ROOT_PATH.parent.exists():
        out.to_file(ROOT_PATH, driver="GeoJSON")
        print("wrote", ROOT_PATH)


if __name__ == "__main__":
    main()
