# Satkosia Tiger Reserve: Forest Vegetation and Vegetation Density Maps

`vegetation_maps.py` makes a **forest vegetation map** and a **vegetation (canopy) density map** for any area
supplied as a polygon shapefile. The inputs default to the core/buffer boundary of **Satkosia Tiger Reserve,
Odisha**, which is in `data/satkosia_tiger_reserve/`.

All input data is free and read straight from public cloud buckets, so you need no account and no API key:

* **Sentinel-2 L2A** surface reflectance, from the AWS Open Data bucket `sentinel-cogs` (10–20 m, cloud-masked median composites)
* **ESA WorldCover 2021 v200**, 10 m land cover, from the bucket `esa-worldcover`

## Quick start

```bash
pip install -r requirements.txt
python vegetation_maps.py                       # Satkosia, 20 m, latest complete seasons
python vegetation_maps.py --res 10              # full 10 m resolution (slower, more memory)
python vegetation_maps.py --shapefile other.shp --zone-field NAME --name "My Forest"
python vegetation_maps.py --help                # all options (seasons, thresholds, cloud limits)
```

A run takes about 5 minutes at 20 m. Everything is written to `output/`.

## Method

1. **Area and grid.** The shapefile is reprojected to the local UTM zone (here EPSG:32645), and a raster grid is laid over its extent.
2. **Sentinel-2 composites.** The script finds the MGRS tiles that cover the area (here 45QTC, 45QTD, 45QUC) and picks the 4 least-cloudy scenes per tile in each of three seasons. Clouds, shadows and cirrus are masked with the SCL layer, and a per-pixel median composite is built:
   | Season | Default window | Used for |
   |---|---|---|
   | Leaf-on / post-monsoon | 15 Oct – 31 Jan | true colour, NDVI, water |
   | Early dry season | 1 Feb – 15 Mar | canopy density |
   | Dry / leaf-off | 1 Mar – 15 May | forest type |
3. **Vegetation density map.** Canopy density is estimated as fractional vegetation cover with the Carlson & Ripley scaled-NDVI model: `N* = (NDVI − NDVIsoil)/(NDVIveg − NDVIsoil)`, `FVC = N*²`. NDVIsoil is the median NDVI of bare pixels and NDVIveg is the 99th percentile of tree cover. Pixels are then grouped into the **Forest Survey of India** classes on WorldCover tree/shrub land: Very Dense (≥70%), Moderately Dense (40–70%), Open (10–40%) and Scrub (<10%), plus Non-forest and Water. The early-dry-season image is used because leaf-on NDVI saturates over forest (0.75–0.87 across almost the whole reserve) and cannot separate the density classes.
4. **Forest vegetation map.** ESA WorldCover supplies the land-cover classes: scrub, grassland, agriculture, settlement, barren, water and wetland. Tree cover is split into forest types by how green it stays in the dry season (dry-season NDVI):
   * ≥ 0.65: Semi-evergreen / Riparian forest
   * 0.40 – 0.65: Moist deciduous (Sal) forest
   * < 0.40: Dry deciduous forest

## Outputs (`output/`)

| File | Description |
|---|---|
| `forest_vegetation_map.png` / `.tif` | Forest vegetation / land-cover classes (GeoTIFF has an embedded colour table) |
| `vegetation_density_map.png` / `vegetation_density_classes.tif` | FSI canopy density classes |
| `canopy_density_percent.png` / `.tif` | Continuous canopy density, 0–100% |
| `ndvi_leaf_on.*`, `ndvi_density_season.tif`, `ndvi_dry_season.tif` | NDVI composites |
| `true_colour_composite.png` | Sentinel-2 true colour |
| `*_area_stats.csv` | Area of each class, for the whole reserve and for Core and Buffer separately |
| `scenes_used.json` | The Sentinel-2 scenes, dates and parameters used |

## Results (Sentinel-2, 2025–26 seasons, 20 m)

![Forest vegetation map](output/forest_vegetation_map.png)
![Vegetation density map](output/vegetation_density_map.png)

### Vegetation density
| Class | All (km²) | Core (km²) | Buffer (km²) | % of reserve |
|---|---:|---:|---:|---:|
| Very Dense Forest (canopy >= 70%) | 447.23 | 202.22 | 245.01 | 36.5 |
| Moderately Dense Forest (40-70%) | 557.76 | 248.09 | 309.67 | 45.5 |
| Open Forest (10-40%) | 159.00 | 65.56 | 93.43 | 13.0 |
| Scrub (< 10%) | 5.83 | 1.51 | 4.31 | 0.5 |
| Non-forest | 36.78 | 17.15 | 19.63 | 3.0 |
| Water | 20.10 | 18.33 | 1.76 | 1.6 |

### Forest vegetation
| Class | All (km²) | Core (km²) | Buffer (km²) | % of reserve |
|---|---:|---:|---:|---:|
| Semi-evergreen / Riparian forest | 209.15 | 96.08 | 113.06 | 17.1 |
| Moist deciduous (Sal) forest | 775.32 | 340.35 | 434.97 | 63.2 |
| Dry deciduous forest | 185.09 | 80.90 | 104.19 | 15.1 |
| Scrub / Shrubland | 0.25 | 0.06 | 0.20 | 0.0 |
| Grassland / Meadow | 15.40 | 4.50 | 10.90 | 1.3 |
| Agriculture | 13.26 | 5.14 | 8.13 | 1.1 |
| Settlement / Built-up | 0.17 | 0.08 | 0.09 | 0.0 |
| Barren / Rocky / Sand | 7.71 | 7.23 | 0.48 | 0.6 |
| Water body | 20.33 | 18.54 | 1.78 | 1.7 |

## Limitations

* Canopy density from NDVI is a spectral proxy. FSI calibrates its classes with field plots, so check these against
  ground data before using them officially. The NDVI end-members can be overridden with `--ndvi-soil` and `--ndvi-veg`.
* The forest-type thresholds (`--evergreen-ndvi`, `--moist-ndvi`) are heuristic. They separate forests by how green
  they stay in the dry season, not by species, so tune them with field plots or a working-plan forest-type map.
* ESA WorldCover is from 2021. Land-cover changes since then show up only in the density and NDVI layers.
