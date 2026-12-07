#!/usr/bin/env python3
"""
Forest vegetation map and vegetation (canopy) density map for any area
given as a polygon shapefile. Default inputs are for Satkosia Tiger Reserve, Odisha.

Data sources (free, no login needed):
  * Sentinel-2 L2A surface reflectance, Cloud-Optimised GeoTIFFs in the public
    AWS bucket  s3://sentinel-cogs  (https://registry.opendata.aws/sentinel-2-l2a-cogs/)
  * ESA WorldCover 2021 v200, 10 m land cover, public bucket s3://esa-worldcover
  * Copernicus GLO-30 DEM, public bucket s3://copernicus-dem-30m

How it works
  1. The shapefile is read and reprojected to the local UTM zone. A raster grid
     (default 20 m) is laid over its extent.
  2. The script finds the Sentinel-2 tiles (MGRS) that cover the area and picks
     the least-cloudy scenes in three seasons:
       - leaf-on / post-monsoon (default Oct 15 - Jan 31): true colour, NDVI, water
       - early dry season       (default Feb 1 - Mar 15):  canopy density
       - dry / leaf-off season  (default Mar 1 - May 15):  forest type
     Clouds, shadows and cirrus are masked with the Scene Classification layer
     (SCL) and a per-pixel median composite is built for each season.
  3. Spectral indices: NDVI and MNDWI (water).
  4. Vegetation density map: canopy density is estimated as fractional
     vegetation cover (FVC) with the Carlson & Ripley scaled-NDVI model
     (FVC = N*^2) on the early-dry-season composite, when crops are harvested
     and grass is dry but most trees are still in leaf. (Leaf-on NDVI saturates
     over forest and cannot separate density classes.) FVC is classed with the
     Forest Survey of India (FSI) canopy density classes
        Very Dense (>=70 %), Moderately Dense (40-70 %), Open (10-40 %),
        Scrub (<10 %) ... on forest/scrub land, plus Non-forest and Water.
  5. Forest vegetation map: ESA WorldCover gives the land-cover base (tree
     cover, shrubland, grassland, cropland, built-up, bare, water, wetland).
     Tree cover is split into the forest types of the reserve using seasonal
     greenness (phenology) and terrain from the Copernicus 30 m DEM:
        Plateau Sal / Lowland Sal  - Sal is in new leaf in Mar-May (high dry-season
                                     NDVI); split by elevation
        Moist / Dry mixed deciduous - partly / fully leafless in the dry season
        Riparian forest            - next to open water or on green valley floors
        Bamboo brakes              - steep slopes, green in Feb-Mar, shed by Apr-May
                                     (provisional rule)
     The thresholds are heuristics; tune them with field data (see --help).
  6. Outputs: GeoTIFFs, PNG maps with the core/buffer boundaries, and CSV
     area statistics (whole area and per zone).

Usage
  python vegetation_maps.py                                   # Satkosia defaults
  python vegetation_maps.py --shapefile my_area.shp --zone-field NAME --res 10

Requirements: see requirements.txt
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import datetime as dt
import json
import os
import re
import sys
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from dataclasses import dataclass
from pathlib import Path

import warnings

import numpy as np

# GDAL settings for fast, reliable reads of remote COGs. Set before rasterio import.
os.environ.setdefault("GDAL_DISABLE_READDIR_ON_OPEN", "EMPTY_DIR")
os.environ.setdefault("CPL_VSIL_CURL_ALLOWED_EXTENSIONS", ".tif")
os.environ.setdefault("GDAL_HTTP_MULTIRANGE", "YES")
os.environ.setdefault("GDAL_HTTP_MERGE_CONSECUTIVE_RANGES", "YES")
os.environ.setdefault("GDAL_HTTP_MAX_RETRY", "5")
os.environ.setdefault("GDAL_HTTP_RETRY_DELAY", "2")
os.environ.setdefault("VSI_CACHE", "TRUE")

import geopandas as gpd  # noqa: E402
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.patheffects as pe  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import mgrs  # noqa: E402
import rasterio  # noqa: E402
from matplotlib.colors import BoundaryNorm, ListedColormap  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from rasterio import features  # noqa: E402
from rasterio.enums import Resampling  # noqa: E402
from rasterio.transform import from_origin  # noqa: E402
from rasterio.warp import reproject  # noqa: E402
from rasterio.errors import NotGeoreferencedWarning  # noqa: E402
from shapely.geometry import Point  # noqa: E402

warnings.filterwarnings("ignore", category=NotGeoreferencedWarning)

S2_BUCKET = "https://sentinel-cogs.s3.us-west-2.amazonaws.com"
S2_PREFIX = "sentinel-s2-l2a-cogs"
DEM_URL = ("https://copernicus-dem-30m.s3.amazonaws.com/Copernicus_DSM_COG_10_{t}_DEM/"
           "Copernicus_DSM_COG_10_{t}_DEM.tif")
WORLDCOVER_URL = ("https://esa-worldcover.s3.eu-central-1.amazonaws.com/v200/2021/map/"
                  "ESA_WorldCover_10m_2021_v200_{tile}_Map.tif")

# Sentinel-2 asset names in the Earth Search STAC items -> band
BANDS = {"blue": "B02", "green": "B03", "red": "B04", "nir": "B08", "swir16": "B11"}
# SCL classes that are kept as clear observations
SCL_CLEAR = [2, 4, 5, 6, 7, 11]  # dark area, vegetation, bare, water, unclassified, snow

# ---------------------------------------------------------------- class tables
# Vegetation density (FSI-style canopy density classes)
DENSITY_CLASSES = [
    # code, label, colour
    (1, "Very Dense Forest (canopy >= 70%)", "#00441b"),
    (2, "Moderately Dense Forest (40-70%)", "#238b45"),
    (3, "Open Forest (10-40%)", "#74c476"),
    (4, "Scrub (< 10%)", "#d9f0a3"),
    (5, "Non-forest", "#f2e6c9"),
    (6, "Water", "#2c7fb8"),
]

# Forest vegetation / land-cover classes
VEG_CLASSES = [
    (1, "Plateau Sal forest", "#00441b"),
    (2, "Lowland Sal forest", "#2a7d3a"),
    (3, "Moist mixed deciduous forest", "#66bd63"),
    (4, "Dry mixed deciduous forest", "#c2e699"),
    (5, "Riparian forest", "#1f78b4"),
    (6, "Bamboo brakes", "#b8a400"),
    (7, "Tree cover (type not resolved)", "#4daf4a"),
    (8, "Scrub / Shrubland", "#d8b365"),
    (9, "Grassland / Meadow", "#ffff99"),
    (10, "Agriculture", "#f4a582"),
    (11, "Settlement / Built-up", "#d7191c"),
    (12, "Barren / Rocky / Sand", "#bdbdbd"),
    (13, "Water body", "#08306b"),
    (14, "Wetland", "#7fcdbb"),
]

# ESA WorldCover codes -> VEG class (tree cover, code 10, is handled separately)
WORLDCOVER_TO_VEG = {20: 8, 30: 9, 40: 10, 50: 11, 60: 12, 70: 12, 80: 13, 90: 14, 95: 14, 100: 9}


# ---------------------------------------------------------------- helpers
def log(msg: str) -> None:
    print(f"[{dt.datetime.now():%H:%M:%S}] {msg}", flush=True)


def http_get(url: str, timeout: int = 60) -> bytes:
    for attempt in range(4):
        try:
            with urllib.request.urlopen(url, timeout=timeout) as r:
                return r.read()
        except Exception:  # noqa: BLE001
            if attempt == 3:
                raise
    raise RuntimeError("unreachable")


def utm_epsg(lon: float, lat: float) -> int:
    zone = int((lon + 180) // 6) + 1
    return (32600 if lat >= 0 else 32700) + zone


@dataclass
class Grid:
    crs: str
    transform: rasterio.Affine
    width: int
    height: int
    res: float

    @property
    def shape(self):
        return (self.height, self.width)

    @property
    def extent(self):  # left, right, bottom, top (for imshow)
        left, top = self.transform.c, self.transform.f
        return (left, left + self.width * self.res, top - self.height * self.res, top)


def make_grid(aoi_utm: gpd.GeoDataFrame, res: float, pad: float = 500) -> Grid:
    minx, miny, maxx, maxy = aoi_utm.total_bounds
    minx = np.floor((minx - pad) / res) * res
    maxy = np.ceil((maxy + pad) / res) * res
    maxx = np.ceil((maxx + pad) / res) * res
    miny = np.floor((miny - pad) / res) * res
    w, h = int(round((maxx - minx) / res)), int(round((maxy - miny) / res))
    return Grid(aoi_utm.crs.to_string(), from_origin(minx, maxy, res, res), w, h, res)


# ---------------------------------------------------------------- Sentinel-2 search
def mgrs_tiles(aoi_ll: gpd.GeoDataFrame, step_deg: float = 0.03) -> list[str]:
    """MGRS 100 km tile ids touched by the AOI (sampled on a fine lon/lat lattice)."""
    m = mgrs.MGRS()
    geom = aoi_ll.union_all() if hasattr(aoi_ll, "union_all") else aoi_ll.unary_union
    geom = geom.buffer(0.01)
    minx, miny, maxx, maxy = geom.bounds
    tiles = set()
    for lon in np.arange(minx, maxx + step_deg, step_deg):
        for lat in np.arange(miny, maxy + step_deg, step_deg):
            if geom.contains(Point(lon, lat)):
                tiles.add(m.toMGRS(lat, lon, MGRSPrecision=0))
    for x, y in geom.exterior.coords if geom.geom_type == "Polygon" else []:
        tiles.add(m.toMGRS(y, x, MGRSPrecision=0))
    return sorted(tiles)


def list_prefixes(prefix: str) -> list[str]:
    url = f"{S2_BUCKET}/?list-type=2&delimiter=/&prefix={prefix}"
    out, token = [], None
    while True:
        u = url + (f"&continuation-token={urllib.parse.quote(token)}" if token else "")
        root = ET.fromstring(http_get(u))
        ns = {"s": root.tag.split("}")[0].strip("{")}
        out += [p.text for p in root.findall("s:CommonPrefixes/s:Prefix", ns)]
        nxt = root.find("s:NextContinuationToken", ns)
        if nxt is None:
            return out
        token = nxt.text


def months_between(start: dt.date, end: dt.date):
    y, m = start.year, start.month
    while (y, m) <= (end.year, end.month):
        yield y, m
        y, m = (y + 1, 1) if m == 12 else (y, m + 1)


def find_scenes(tile: str, start: dt.date, end: dt.date, max_cloud: float, max_scenes: int):
    """Return the least-cloudy STAC items for one MGRS tile in [start, end]."""
    zone, band, sq = tile[:-3], tile[-3], tile[-2:]
    names: dict[str, str] = {}
    for y, mo in months_between(start, end):
        for p in list_prefixes(f"{S2_PREFIX}/{zone}/{band}/{sq}/{y}/{mo}/"):
            name = p.rstrip("/").split("/")[-1]  # e.g. S2A_45QTC_20251204_0_L2A
            mt = re.match(r"S2[ABC]_\w{5}_(\d{8})_(\d+)_L2A", name)
            if not mt:
                continue
            d = dt.datetime.strptime(mt.group(1), "%Y%m%d").date()
            if start <= d <= end:
                key = f"{name[:3]}_{d}"
                # keep the latest reprocessing (_1_ over _0_)
                if key not in names or names[key] < p:
                    names[key] = p

    def fetch(p):
        name = p.rstrip("/").split("/")[-1]
        try:
            return json.loads(http_get(f"{S2_BUCKET}/{p}{name}.json"))
        except Exception:  # noqa: BLE001
            return None

    with cf.ThreadPoolExecutor(8) as ex:
        items = [i for i in ex.map(fetch, names.values()) if i]
    items = [i for i in items if i["properties"].get("eo:cloud_cover", 100) <= max_cloud]
    items.sort(key=lambda i: i["properties"].get("eo:cloud_cover", 100))
    return items[:max_scenes]


# ---------------------------------------------------------------- raster reading
def read_to_grid(url: str, grid: Grid, resampling=Resampling.bilinear, dtype="float32",
                 src_nodata=0, dst_nodata=np.nan) -> np.ndarray:
    dst = np.full(grid.shape, dst_nodata, dtype=dtype)
    with rasterio.open(url) as src:
        reproject(
            source=rasterio.band(src, 1),
            destination=dst,
            src_nodata=src_nodata,
            dst_transform=grid.transform,
            dst_crs=grid.crs,
            dst_nodata=dst_nodata,
            resampling=resampling,
        )
    return dst


def read_scene(item: dict, grid: Grid) -> dict[str, np.ndarray] | None:
    """Read the bands of one scene onto the grid as reflectance, clouds set to NaN."""
    a = item["assets"]
    try:
        scl = read_to_grid(a["scl"]["href"], grid, Resampling.nearest, "uint8", 0, 0)
    except Exception as e:  # noqa: BLE001
        log(f"   ! SCL failed for {item['id']}: {e}")
        return None
    clear = np.isin(scl, SCL_CLEAR)
    if clear.sum() == 0:
        return None
    out = {}
    for asset, bname in BANDS.items():
        rb = (a[asset].get("raster:bands") or [{}])[0]
        scale, offset = rb.get("scale", 1e-4), rb.get("offset", 0.0)
        # Earth Search: when the BOA offset is already applied to the pixels
        # (processing baseline >= 04.00), do not apply it a second time.
        if item["properties"].get("earthsearch:boa_offset_applied", False):
            offset = 0.0
        arr = read_to_grid(a[asset]["href"], grid)
        arr = arr * scale + offset
        arr[~clear] = np.nan
        out[bname] = arr.astype("float32")
    out["SCL"] = scl
    return out


def seasonal_composite(tiles, start, end, grid, max_cloud, max_scenes, label):
    """Median composite of the clear observations of all selected scenes."""
    log(f"Searching Sentinel-2 scenes for {label} ({start} .. {end}) in tiles {tiles}")
    items = []
    for t in tiles:
        found = find_scenes(t, start, end, max_cloud, max_scenes)
        log(f"   {t}: " + (", ".join(f"{i['id']} ({i['properties']['eo:cloud_cover']:.1f}% cloud)"
                                     for i in found) or "no scenes"))
        items += found
    if not items:
        return None, []

    stacks = {b: [] for b in BANDS.values()}
    water_votes = np.zeros(grid.shape, "uint8")
    with cf.ThreadPoolExecutor(4) as ex:
        for item, sc in zip(items, ex.map(lambda i: read_scene(i, grid), items)):
            if sc is None:
                continue
            valid = ~np.isnan(sc["B04"])
            if valid.sum() == 0:
                continue
            log(f"   read {item['id']}: {valid.mean() * 100:.1f}% of grid clear")
            for b in BANDS.values():
                stacks[b].append(sc[b])
            water_votes += (sc["SCL"] == 6).astype("uint8")
    if not stacks["B04"]:
        return None, []
    comp = {}
    with np.errstate(all="ignore"):
        for b, lst in stacks.items():
            comp[b] = np.nanmedian(np.stack(lst), axis=0).astype("float32")
            stacks[b] = None
    comp["SCL_WATER_VOTES"] = water_votes
    return comp, [i["id"] for i in items]


# ---------------------------------------------------------------- WorldCover
def worldcover(aoi_ll: gpd.GeoDataFrame, grid: Grid) -> np.ndarray:
    minx, miny, maxx, maxy = aoi_ll.total_bounds
    out = np.zeros(grid.shape, "uint8")
    for lat in range(int(np.floor(miny / 3) * 3), int(np.floor(maxy / 3) * 3) + 1, 3):
        for lon in range(int(np.floor(minx / 3) * 3), int(np.floor(maxx / 3) * 3) + 1, 3):
            tile = f"{'N' if lat >= 0 else 'S'}{abs(lat):02d}{'E' if lon >= 0 else 'W'}{abs(lon):03d}"
            url = WORLDCOVER_URL.format(tile=tile)
            log(f"Reading ESA WorldCover tile {tile}")
            part = read_to_grid(url, grid, Resampling.mode, "uint8", 0, 0)
            out = np.where(out == 0, part, out)
    return out


def cached_composite(cache_dir, tiles, start, end, grid, max_cloud, max_scenes, label):
    """seasonal_composite() with an optional on-disk cache (npz) so re-runs skip downloads."""
    if cache_dir is None:
        return seasonal_composite(tiles, start, end, grid, max_cloud, max_scenes, label)
    cache_dir = Path(cache_dir)
    cache_dir.mkdir(parents=True, exist_ok=True)
    key = (f"s2_{start}_{end}_{grid.res:g}m_{grid.width}x{grid.height}_"
           f"{int(grid.transform.c)}_{int(grid.transform.f)}_c{max_cloud:g}_n{max_scenes}")
    f = cache_dir / f"{key}.npz"
    if f.exists():
        log(f"Using cached {label} composite {f.name}")
        z = np.load(f, allow_pickle=False)
        comp = {k: z[k] for k in z.files if k != "_ids"}
        return comp, [str(i) for i in z["_ids"]]
    comp, ids = seasonal_composite(tiles, start, end, grid, max_cloud, max_scenes, label)
    if comp is not None:
        np.savez_compressed(f, _ids=np.array(ids), **comp)
    return comp, ids


# ---------------------------------------------------------------- terrain
def copernicus_dem(aoi_ll: gpd.GeoDataFrame, grid: Grid) -> np.ndarray:
    """Copernicus GLO-30 DEM (30 m) resampled to the grid, metres above sea level."""
    minx, miny, maxx, maxy = aoi_ll.total_bounds
    out = np.full(grid.shape, np.nan, "float32")
    for lat in range(int(np.floor(miny - 0.02)), int(np.floor(maxy + 0.02)) + 1):
        for lon in range(int(np.floor(minx - 0.02)), int(np.floor(maxx + 0.02)) + 1):
            t = (f"{'N' if lat >= 0 else 'S'}{abs(lat):02d}_00_"
                 f"{'E' if lon >= 0 else 'W'}{abs(lon):03d}_00")
            log(f"Reading Copernicus DEM tile {t}")
            try:
                part = read_to_grid(DEM_URL.format(t=t), grid, Resampling.bilinear, "float32",
                                    -32767, np.nan)
            except Exception as e:  # noqa: BLE001  (ocean tiles do not exist)
                log(f"   ! DEM tile {t} not available: {e}")
                continue
            out = np.where(np.isnan(out), part, out)
    return out


def terrain(dem: np.ndarray, res: float, tpi_radius_m: float):
    """Slope (degrees) and topographic position index (m, DEM minus local mean)."""
    from scipy import ndimage
    filled = np.where(np.isfinite(dem), dem, np.nanmean(dem))
    gy, gx = np.gradient(filled, res)
    slope = np.degrees(np.arctan(np.hypot(gx, gy))).astype("float32")
    size = max(3, int(2 * tpi_radius_m / res) | 1)
    tpi = (filled - ndimage.uniform_filter(filled, size=size, mode="nearest")).astype("float32")
    slope[~np.isfinite(dem)] = np.nan
    tpi[~np.isfinite(dem)] = np.nan
    return slope, tpi


def remove_small(mask: np.ndarray, min_pixels: int) -> np.ndarray:
    """Drop connected patches smaller than min_pixels."""
    from scipy import ndimage
    lab, n = ndimage.label(mask)
    if n == 0:
        return mask
    sizes = np.bincount(lab.ravel())
    keep = sizes >= min_pixels
    keep[0] = False
    return keep[lab]


def distance_to(mask: np.ndarray, res: float) -> np.ndarray:
    """Distance (m) from every pixel to the nearest True pixel of mask."""
    from scipy import ndimage
    if not mask.any():
        return np.full(mask.shape, np.inf, "float32")
    return (ndimage.distance_transform_edt(~mask) * res).astype("float32")


# ---------------------------------------------------------------- analysis
def ndi(a, b):
    with np.errstate(all="ignore"):
        r = (a - b) / (a + b)
    r[(a <= 0) | (b <= 0)] = np.nan  # invalid reflectance
    return np.clip(r, -1, 1)


def fractional_cover(ndvi, wc, inside, soil=None, veg=None):
    """Fractional vegetation cover with the Carlson & Ripley (1997) scaled-NDVI model:
         N* = (NDVI - NDVIsoil) / (NDVIveg - NDVIsoil),   FVC = N*^2
    NDVIsoil: median NDVI of WorldCover bare/built pixels (fallback 0.10).
    NDVIveg : 99th percentile NDVI of WorldCover tree cover."""
    if soil is None:
        bare = ndvi[np.isin(wc, [50, 60]) & np.isfinite(ndvi)]
        soil = float(np.median(bare)) if bare.size >= 100 else 0.10
    if veg is None:
        trees = ndvi[(wc == 10) & inside & np.isfinite(ndvi)]
        trees = trees if trees.size >= 100 else ndvi[inside & np.isfinite(ndvi)]
        veg = float(np.percentile(trees, 99))
    nstar = np.clip((ndvi - soil) / (veg - soil), 0, 1)
    return (nstar ** 2).astype("float32"), soil, veg


def density_map(fvc, wc, water, inside):
    """FSI-style canopy density classes on forest/scrub land."""
    cls = np.zeros(fvc.shape, "uint8")
    forest_land = np.isin(wc, [10, 20])  # tree cover + shrubland
    cls[inside] = 5
    m = inside & forest_land & np.isfinite(fvc)
    cls[m & (fvc >= 0.70)] = 1
    cls[m & (fvc >= 0.40) & (fvc < 0.70)] = 2
    cls[m & (fvc >= 0.10) & (fvc < 0.40)] = 3
    cls[m & (fvc < 0.10)] = 4
    cls[inside & water] = 6
    return cls


def vegetation_map(wc, water, inside, ndvi_wet, ndvi_den, ndvi_dry, dem, slope, tpi, dist_water, p):
    """Forest vegetation classes.

    Tree cover (ESA WorldCover) is split in this order, later rules overriding earlier ones:
      1. dry-season NDVI (Mar-May; Sal is in new leaf, mixed forests are leafless):
           >= sal_ndvi                -> Sal
           >= mixed_ndvi              -> Moist mixed deciduous
           <  mixed_ndvi              -> Dry mixed deciduous
      2. Bamboo brakes: non-Sal forest on steep slopes (>= bamboo_slope deg) that is still
         green in Feb-Mar and sheds leaves by Apr-May (NDVI drop >= bamboo_drop).
      3. Riparian: forest within riparian_dist m of open water, or on flat valley floors
         (TPI <= valley_tpi m, slope <= valley_slope deg) that stay green (dry NDVI >= riparian_ndvi).
      4. Sal at or above plateau_elev m -> Plateau Sal, below -> Lowland Sal.
    """
    cls = np.zeros(wc.shape, "uint8")
    for code, veg in WORLDCOVER_TO_VEG.items():
        cls[inside & (wc == code)] = veg
    tree = inside & (wc == 10)
    cls[tree] = 7
    sal = np.zeros(wc.shape, bool)
    if ndvi_dry is not None:
        known = tree & np.isfinite(ndvi_dry)
        sal = known & (ndvi_dry >= p.sal_ndvi)
        cls[known & (ndvi_dry >= p.mixed_ndvi) & ~sal] = 3
        cls[known & (ndvi_dry < p.mixed_ndvi)] = 4
        cls[sal] = 1
        with np.errstate(invalid="ignore"):
            bamboo = (tree & ~sal & (slope >= p.bamboo_slope)
                      & ((ndvi_den - ndvi_dry) >= p.bamboo_drop))
            cls[bamboo] = 6
            valley = (tpi <= p.valley_tpi) & (slope <= p.valley_slope) & (ndvi_dry >= p.riparian_ndvi)
            riparian = tree & ((dist_water <= p.riparian_dist) | valley)
        cls[riparian] = 5
        with np.errstate(invalid="ignore"):
            cls[sal & ~riparian & (dem < p.plateau_elev)] = 2
    cls[inside & water] = 13
    # pixels WorldCover leaves unlabelled: decide from leaf-on NDVI
    left = inside & (cls == 0)
    cls[left & (ndvi_wet >= 0.5)] = 7
    cls[left & ~(ndvi_wet >= 0.5)] = 12
    return cls


def area_table(cls, classes, grid, zones, zone_names, path):
    px_ha = grid.res * grid.res / 1e4
    rows = ["zone,class_code,class,area_ha,area_km2,percent"]
    for zname in ["All"] + zone_names:
        zmask = cls > 0 if zname == "All" else zones == (zone_names.index(zname) + 1)
        total = (zmask & (cls > 0)).sum() * px_ha
        for code, label, _ in classes:
            a = (zmask & (cls == code)).sum() * px_ha
            pct = 100 * a / total if total else 0
            rows.append(f"{zname},{code},\"{label}\",{a:.1f},{a / 100:.2f},{pct:.2f}")
    Path(path).write_text("\n".join(rows) + "\n")
    return path


# ---------------------------------------------------------------- output
def save_tif(path, arr, grid, nodata=None, colormap=None):
    prof = dict(driver="GTiff", height=grid.height, width=grid.width, count=1,
                dtype=arr.dtype.name, crs=grid.crs, transform=grid.transform,
                compress="deflate", tiled=True, blockxsize=256, blockysize=256)
    if nodata is not None:
        prof["nodata"] = nodata
    if arr.dtype.kind == "f":
        prof["predictor"] = 3
    with rasterio.open(path, "w", **prof) as dst:
        dst.write(arr, 1)
        if colormap:
            dst.write_colormap(1, colormap)


def hex_to_rgba(h):
    h = h.lstrip("#")
    return tuple(int(h[i:i + 2], 16) for i in (0, 2, 4)) + (255,)


def add_map_furniture(ax, grid, aoi_utm, zone_field):
    if zone_field and zone_field in aoi_utm.columns:
        z = aoi_utm.dissolve(by=zone_field).reset_index()
        styles = {0: ("black", 1.6, "-"), 1: ("#444444", 1.0, "--")}
        for i, (_, r) in enumerate(z.iterrows()):
            c, lw, ls = styles.get(i, ("black", 1, "-"))
            gpd.GeoSeries([r.geometry], crs=aoi_utm.crs).boundary.plot(
                ax=ax, color=c, linewidth=lw, linestyle=ls, label=f"{r[zone_field]} boundary")
    else:
        aoi_utm.boundary.plot(ax=ax, color="black", linewidth=1.2, label="Boundary")
    left, right, bottom, top = grid.extent
    # north arrow
    ax.annotate("N", xy=(0.96, 0.95), xytext=(0.96, 0.85), xycoords="axes fraction",
                ha="center", va="center", fontsize=13, fontweight="bold",
                arrowprops=dict(facecolor="black", width=4, headwidth=12))
    # scale bar
    span = right - left
    bar = 10 ** np.floor(np.log10(span / 4))
    bar = bar * (2 if span / bar > 8 else 1)
    x0, y0 = left + 0.04 * span, bottom + 0.05 * (top - bottom)
    ax.plot([x0, x0 + bar], [y0, y0], color="black", linewidth=4, solid_capstyle="butt")
    ax.text(x0 + bar / 2, y0 + 0.015 * (top - bottom), f"{bar / 1000:g} km",
            ha="center", va="bottom", fontsize=9, fontweight="bold",
            path_effects=[pe.withStroke(linewidth=3, foreground="white")])
    ax.set_xlim(left, right)
    ax.set_ylim(bottom, top)
    ax.ticklabel_format(style="plain")
    ax.set_xlabel(f"Easting (m), {grid.crs}")
    ax.set_ylabel("Northing (m)")
    ax.tick_params(labelsize=7)


def plot_classes(path, cls, classes, grid, aoi_utm, zone_field, title, subtitle):
    codes = [c for c, _, _ in classes]
    cmap = ListedColormap([col for _, _, col in classes])
    norm = BoundaryNorm(np.arange(min(codes) - 0.5, max(codes) + 1.5), cmap.N)
    data = np.ma.masked_equal(cls, 0)
    fig, ax = plt.subplots(figsize=(13, 9.5), dpi=200)
    ax.imshow(data, cmap=cmap, norm=norm, extent=grid.extent, interpolation="nearest")
    add_map_furniture(ax, grid, aoi_utm, zone_field)
    present = set(np.unique(cls)) - {0}
    handles = [Patch(facecolor=col, edgecolor="#555555", label=lab)
               for c, lab, col in classes if c in present]
    handles += [h for h in ax.get_legend_handles_labels()[0]]
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.01, 1), fontsize=9,
              frameon=False, title="Legend", title_fontsize=10)
    ax.set_title(title, fontsize=15, fontweight="bold", loc="left")
    fig.text(0.01, 0.01, subtitle, fontsize=7.5, color="#444444")
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)


def plot_continuous(path, arr, grid, aoi_utm, zone_field, title, cmap, vmin, vmax, label, subtitle):
    fig, ax = plt.subplots(figsize=(13, 9.5), dpi=200)
    im = ax.imshow(np.ma.masked_invalid(arr), cmap=cmap, vmin=vmin, vmax=vmax,
                   extent=grid.extent, interpolation="nearest")
    add_map_furniture(ax, grid, aoi_utm, zone_field)
    cb = fig.colorbar(im, ax=ax, shrink=0.7, pad=0.02)
    cb.set_label(label)
    ax.legend(loc="upper left", fontsize=8, frameon=True)
    ax.set_title(title, fontsize=15, fontweight="bold", loc="left")
    fig.text(0.01, 0.01, subtitle, fontsize=7.5, color="#444444")
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)


def plot_rgb(path, comp, grid, aoi_utm, zone_field, inside, title, subtitle):
    rgb = np.dstack([comp["B04"], comp["B03"], comp["B02"]])
    lo, hi = np.nanpercentile(rgb[inside], 2), np.nanpercentile(rgb[inside], 98)
    rgb = np.clip((rgb - lo) / (hi - lo), 0, 1) ** 0.8
    rgba = np.dstack([np.nan_to_num(rgb), np.isfinite(comp["B04"]).astype(float)])
    fig, ax = plt.subplots(figsize=(13, 9.5), dpi=200)
    ax.imshow(rgba, extent=grid.extent, interpolation="bilinear")
    add_map_furniture(ax, grid, aoi_utm, zone_field)
    ax.legend(loc="upper left", fontsize=8)
    ax.set_title(title, fontsize=15, fontweight="bold", loc="left")
    fig.text(0.01, 0.01, subtitle, fontsize=7.5, color="#444444")
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------- main
def parse_args():
    here = Path(__file__).resolve().parent
    today = dt.date.today()
    # most recent complete seasons
    wet_year = today.year - 1 if today.month >= 2 else today.year - 2
    dry_year = today.year if today.month >= 6 else today.year - 1
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--shapefile", default=str(here / "data/satkosia_tiger_reserve/core_buffer_reorg.shp"))
    p.add_argument("--zone-field", default="CORE_BUFF",
                   help="attribute with zone names (e.g. Core/Buffer); '' to ignore")
    p.add_argument("--name", default="Satkosia Tiger Reserve", help="area name for map titles")
    p.add_argument("--out", default=str(here / "output"))
    p.add_argument("--res", type=float, default=20, help="output pixel size in metres (10 or 20)")
    p.add_argument("--start", default=f"{wet_year}-10-15", help="leaf-on season start (YYYY-MM-DD)")
    p.add_argument("--end", default=f"{wet_year + 1}-01-31", help="leaf-on season end")
    p.add_argument("--density-start", default=f"{wet_year + 1}-02-01",
                   help="canopy-density season start (early dry season: trees in leaf, crops off)")
    p.add_argument("--density-end", default=f"{wet_year + 1}-03-15", help="canopy-density season end")
    p.add_argument("--dry-start", default=f"{dry_year}-03-01", help="dry season start")
    p.add_argument("--dry-end", default=f"{dry_year}-05-15", help="dry season end")
    p.add_argument("--cache-dir", default=str(here / "cache"),
                   help="folder for cached Sentinel-2 composites ('' to disable)")
    p.add_argument("--max-cloud", type=float, default=30, help="max scene cloud %%")
    p.add_argument("--max-scenes", type=int, default=4, help="scenes per tile per season")
    p.add_argument("--ndvi-soil", type=float, default=None, help="NDVI of bare soil (default: auto)")
    p.add_argument("--ndvi-veg", type=float, default=None, help="NDVI of full canopy (default: auto)")
    g = p.add_argument_group("forest type rules (tune with field data)")
    g.add_argument("--sal-ndvi", type=float, default=0.65,
                   help="dry-season NDVI >= this -> Sal (in new leaf in Mar-May)")
    g.add_argument("--mixed-ndvi", type=float, default=0.40,
                   help="dry-season NDVI >= this -> moist mixed deciduous, below -> dry mixed deciduous")
    g.add_argument("--plateau-elev", type=float, default=350,
                   help="Sal at or above this elevation (m) -> Plateau Sal, below -> Lowland Sal")
    g.add_argument("--riparian-dist", type=float, default=200,
                   help="forest within this distance (m) of open water -> Riparian")
    g.add_argument("--riparian-min-water", type=float, default=1.0,
                   help="only water bodies at least this large (ha) count for the riparian buffer")
    g.add_argument("--valley-tpi", type=float, default=-30,
                   help="valley floor: topographic position index <= this (m) ...")
    g.add_argument("--valley-slope", type=float, default=8, help="... and slope <= this (deg)")
    g.add_argument("--riparian-ndvi", type=float, default=0.45,
                   help="... and dry-season NDVI >= this -> Riparian")
    g.add_argument("--tpi-radius", type=float, default=500, help="radius (m) for the TPI")
    g.add_argument("--bamboo-slope", type=float, default=20,
                   help="bamboo brakes: non-Sal forest on slopes >= this (deg) ...")
    g.add_argument("--bamboo-drop", type=float, default=0.15,
                   help="... whose NDVI falls by >= this from Feb-Mar to Mar-May")
    return p.parse_args()


def main():
    a = parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    d = dt.date.fromisoformat

    # ---- AOI and grid
    aoi = gpd.read_file(a.shapefile)
    aoi = aoi[aoi.geometry.notna() & ~aoi.geometry.is_empty].copy()
    aoi["geometry"] = aoi.geometry.make_valid() if hasattr(aoi.geometry, "make_valid") else aoi.buffer(0)
    aoi_ll = aoi.to_crs(4326)
    c = aoi_ll.geometry.union_all().centroid if hasattr(aoi_ll.geometry, "union_all") \
        else aoi_ll.geometry.unary_union.centroid
    epsg = utm_epsg(c.x, c.y)
    aoi_utm = aoi.to_crs(epsg)
    zf = a.zone_field if a.zone_field and a.zone_field in aoi_utm.columns else None
    grid = make_grid(aoi_utm, a.res)
    log(f"AOI: {len(aoi)} polygons, {aoi_utm.area.sum() / 1e6:.1f} km2, "
        f"grid {grid.width}x{grid.height} @ {a.res} m in EPSG:{epsg}")

    inside = features.geometry_mask(aoi_utm.geometry, grid.shape, grid.transform, invert=True)
    zone_names, zones = [], np.zeros(grid.shape, "uint8")
    if zf:
        zone_names = sorted(aoi_utm[zf].astype(str).unique(), key=lambda s: (s.lower() != "core", s))
        shapes = [(g, zone_names.index(str(v)) + 1) for g, v in zip(aoi_utm.geometry, aoi_utm[zf])]
        zones = features.rasterize(shapes, out_shape=grid.shape, transform=grid.transform, dtype="uint8")

    tiles = mgrs_tiles(aoi_ll)
    cache = a.cache_dir or None

    # ---- Sentinel-2 composites
    wet, wet_ids = cached_composite(cache, tiles, d(a.start), d(a.end), grid, a.max_cloud,
                                      a.max_scenes, "leaf-on season")
    if wet is None:
        sys.exit("No usable Sentinel-2 scenes for the leaf-on season; widen --start/--end or --max-cloud.")
    dry, dry_ids = cached_composite(cache, tiles, d(a.dry_start), d(a.dry_end), grid, a.max_cloud,
                                    a.max_scenes, "dry season")

    den, den_ids = cached_composite(cache, tiles, d(a.density_start), d(a.density_end), grid,
                                      a.max_cloud, a.max_scenes, "canopy-density season")
    if den is None:
        log("   no scenes for the density season; using the leaf-on composite instead")
        den, den_ids, a.density_start, a.density_end = wet, wet_ids, a.start, a.end

    ndvi = ndi(wet["B08"], wet["B04"])
    ndvi_den = ndi(den["B08"], den["B04"])
    mndwi = ndi(wet["B03"], wet["B11"])
    ndvi_dry = ndi(dry["B08"], dry["B04"]) if dry is not None else None

    # ---- WorldCover
    wc = worldcover(aoi_ll, grid)

    # ---- water: open water in the composite, WorldCover water, or SCL water majority
    water = ((mndwi > 0.1) & (ndvi < 0.15)) | (wc == 80)
    water &= ~((ndvi > 0.4) & np.isfinite(ndvi))

    # ---- density
    fvc, soil, veg = fractional_cover(ndvi_den, wc, inside & ~water, a.ndvi_soil, a.ndvi_veg)
    dens = density_map(fvc, wc, water, inside)
    dem = copernicus_dem(aoi_ll, grid)
    slope, tpi = terrain(dem, grid.res, a.tpi_radius)
    # riparian distance is measured from water bodies >= --riparian-min-water ha only
    big_water = remove_small(water, int(np.ceil(a.riparian_min_water * 1e4 / grid.res ** 2)))
    dist_water = distance_to(big_water, grid.res)
    vegm = vegetation_map(wc, water, inside, ndvi, ndvi_den, ndvi_dry, dem, slope, tpi, dist_water, a)
    log(f"FVC end-members: NDVI soil={soil:.3f}, full canopy={veg:.3f}")

    # ---- write rasters
    nan_out = lambda x: np.where(inside, x, np.nan).astype("float32")  # noqa: E731
    save_tif(out / "vegetation_density_classes.tif", dens, grid, 0,
             {c: hex_to_rgba(col) for c, _, col in DENSITY_CLASSES})
    save_tif(out / "forest_vegetation_map.tif", vegm, grid, 0,
             {c: hex_to_rgba(col) for c, _, col in VEG_CLASSES})
    save_tif(out / "canopy_density_percent.tif", nan_out(np.round(fvc * 100, 1)), grid, np.nan)
    save_tif(out / "ndvi_leaf_on.tif", nan_out(ndvi), grid, np.nan)
    save_tif(out / "ndvi_density_season.tif", nan_out(ndvi_den), grid, np.nan)
    if ndvi_dry is not None:
        save_tif(out / "ndvi_dry_season.tif", nan_out(ndvi_dry), grid, np.nan)
    save_tif(out / "elevation_m.tif", nan_out(dem), grid, np.nan)
    save_tif(out / "slope_deg.tif", nan_out(slope), grid, np.nan)

    # ---- stats
    area_table(dens, DENSITY_CLASSES, grid, zones, zone_names, out / "vegetation_density_area_stats.csv")
    area_table(vegm, VEG_CLASSES, grid, zones, zone_names, out / "forest_vegetation_area_stats.csv")

    # ---- maps
    wet_src = f"Sentinel-2 L2A median composite {a.start} to {a.end} ({len(wet_ids)} scenes)"
    den_src = (f"Sentinel-2 L2A median composite {a.density_start} to {a.density_end} "
               f"({len(den_ids)} scenes)")
    dry_src = (f"; dry-season composite {a.dry_start} to {a.dry_end} ({len(dry_ids)} scenes)"
               if dry_ids else "")
    plot_classes(out / "vegetation_density_map.png", dens, DENSITY_CLASSES, grid, aoi_utm, zf,
                 f"{a.name} - Vegetation Density Map",
                 f"Canopy density = fractional vegetation cover, scaled NDVI squared (soil NDVI "
                 f"{soil:.2f}, full canopy {veg:.2f}), on ESA WorldCover 2021 tree/shrub land.\n"
                 f"Classes follow Forest Survey of India. Data: {den_src}. {a.res:g} m pixels.")
    plot_classes(out / "forest_vegetation_map.png", vegm, VEG_CLASSES, grid, aoi_utm, zf,
                 f"{a.name} - Forest Vegetation Map",
                 f"Land cover: ESA WorldCover 2021. Forest types from dry-season NDVI (Sal >= "
                 f"{a.sal_ndvi:g}; moist mixed >= {a.mixed_ndvi:g}; else dry mixed), Plateau Sal >= "
                 f"{a.plateau_elev:g} m (Copernicus DEM), Riparian <= {a.riparian_dist:g} m from water or "
                 f"valley floor,\nBamboo brakes = non-Sal forest on slopes >= {a.bamboo_slope:g} deg "
                 f"shedding leaves Feb-Mar to Mar-May (provisional). Data: {wet_src}{dry_src}. "
                 f"{a.res:g} m pixels.")
    plot_continuous(out / "canopy_density_percent.png", nan_out(fvc * 100), grid, aoi_utm, zf,
                    f"{a.name} - Canopy Density (%)", "YlGn", 0, 100, "Canopy density (%)",
                    f"Fractional vegetation cover, scaled NDVI squared. Data: {den_src}.")
    plot_continuous(out / "ndvi_leaf_on.png", nan_out(ndvi), grid, aoi_utm, zf,
                    f"{a.name} - NDVI (leaf-on)", "RdYlGn", -0.1, 0.9, "NDVI", f"Data: {wet_src}.")
    plot_rgb(out / "true_colour_composite.png", wet, grid, aoi_utm, zf, inside,
             f"{a.name} - Sentinel-2 True Colour", f"Data: {wet_src}.")

    (out / "scenes_used.json").write_text(json.dumps(
        {"leaf_on": {"start": a.start, "end": a.end, "scenes": wet_ids},
         "density_season": {"start": a.density_start, "end": a.density_end, "scenes": den_ids},
         "dry_season": {"start": a.dry_start, "end": a.dry_end, "scenes": dry_ids},
         "mgrs_tiles": tiles, "resolution_m": a.res, "crs": f"EPSG:{epsg}",
         "ndvi_soil": soil, "ndvi_full_canopy": veg,
         "forest_type_rules": {k: getattr(a, k) for k in [
             "sal_ndvi", "mixed_ndvi", "plateau_elev", "riparian_dist", "riparian_min_water", "valley_tpi",
             "valley_slope", "riparian_ndvi", "tpi_radius", "bamboo_slope", "bamboo_drop"]}},
        indent=2))
    log(f"Done. Outputs in {out}")


if __name__ == "__main__":
    main()
