
### Calculate Ephemeral Surface Water (as AWEI; monthly) ###

import ee
import os

# Initialize Earth Engine configurations
ee.Initialize(project='wildfire-tlh-2026')

# Imports custom functions
from utils import (
    get_tiles,
    get_monthly_dates,
    get_s2_cld_col,
    add_awei,
    get_dynamic_threshold,
    get_wettest_years,
    get_mwf_mask
)



out_dir = "rasters/ESW_10m"
if not os.path.exists(out_dir):
    os.makedirs(out_dir)

# =========================================================
# REGION SPECIFICATIONS & TIMELINES
# =========================================================
raw_regions = [
    {
        "name": "GL_TFCA",
        "lon": [30.9, 35.4],
        "lat": [-25.6, -21.8],
        "start": "2022-03-01",
        "end": "2025-07-31",
        "split": (2, 2)
    },
    {
        "name": "KAZA_TFCA",
        "lon": [22.8, 27.0],
        "lat": [-19.1, -14.9],
        "start": "2022-12-01",
        "end": "2025-07-31",
        "split": (2, 2)
    }
]

# =========================================================
# EXECUTION WORKFLOW
# =========================================================
for r in raw_regions:
    bbox = [r["lon"][0], r["lat"][0], r["lon"][1], r["lat"][1]]
    region_geom = ee.Geometry.Rectangle(bbox)
    
    print(f"\n--- Processing Region: {r['name']} ---")
    print("Calculating historical weather variations via CHIRPS...")
    top_years = get_wettest_years(region_geom, start_yr=2016, end_yr=2021, top_n=3)
    print(f"Top wettest baseline seasons identified: {top_years}")
    
    tiles = get_tiles(bbox, r["split"][0], r["split"][1])
    date_intervals = get_monthly_dates(r["start"], r["end"])
    
    for idx, tile_coords in enumerate(tiles):
        tile_roi = ee.Geometry.Rectangle(tile_coords)
        print(f"-> Structuring localized MWF mask framework for tile {idx}...")
        mwf_mask = get_mwf_mask(tile_roi, top_years)
        
        for m_start, m_end in date_intervals:
            month_label = m_start[:7]
            
            # Extract and compress timeframe data
            s2_col = get_s2_cld_col(tile_roi, m_start, m_end, cloud_prob=20)
            awei_median = s2_col.map(add_awei).select('AWEInsh').median().clip(tile_roi)
            ot_thresh = get_dynamic_threshold(awei_median, tile_roi, scale=200, min_val=-0.7)

            # Generate binary index intersection map
            water_mask = (awei_median.gt(ot_thresh)
                          .And(mwf_mask)
                          .rename('isWater')
                          .toUint8())

            filename = f"{r['name']}_ESW_{month_label}_tile{idx}"
            print(f"   Submitting task: {filename}")
            
            try:
                task = ee.batch.Export.image.toDrive(
                    image=water_mask,
                    description=filename,
                    folder="ESW_10m",
                    fileNamePrefix=filename,
                    region=tile_roi,
                    scale=10,
                    maxPixels=1e13
                )
                task.start()
            except Exception as e:
                print(f"   [ERROR] Skipping export task for {filename}: {e}")
