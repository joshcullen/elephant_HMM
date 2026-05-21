
### Calculate Ephemeral Surface Water (as AWEI; monthly) ###

import ee
import os
from datetime import datetime, timedelta
from dotenv import load_dotenv

# Load .env file w/ credentials (if needed for other APIs)
load_dotenv()

# 1. Initialize Earth Engine
# Uncomment the line below the very first time you run this script to log in.
# ee.Authenticate(auth_mode='localhost', force=True)
ee.Initialize(project='wildfire-tlh-2026')

# Define your output directory (though these are exporting to Google Drive)
out_dir = "rasters/ESW_10m"
if not os.path.exists(out_dir):
    os.makedirs(out_dir)

# =========================================================
# HELPER FUNCTIONS (Dates and Spatial Tiling)
# =========================================================

def get_tiles(region_extent, nx, ny):
    """Splits a bounding box into nx * ny smaller rectangles to prevent EE memory limits."""
    lon_min, lat_min, lon_max, lat_max = region_extent
    dx = (lon_max - lon_min) / nx
    dy = (lat_max - lat_min) / ny
    
    tiles = []
    for i in range(nx):
        for j in range(ny):
            x1 = lon_min + i * dx
            x2 = x1 + dx
            y1 = lat_min + j * dy
            y2 = y1 + dy
            tiles.append([x1, y1, x2, y2])
    return tiles

def get_monthly_dates(start_str, end_str):
    """Generates a list of (start, end) tuples for each quasi-monthly period."""
    start = datetime.strptime(start_str, "%Y-%m-%d")
    end = datetime.strptime(end_str, "%Y-%m-%d")
    current = start
    months = []
    while current < end:
        m_start = current.strftime("%Y-%m-%d")
        next_month = (current.replace(day=28) + timedelta(days=4)).replace(day=1)
        m_end = next_month.strftime("%Y-%m-%d")
        months.append((m_start, m_end))
        current = next_month
    return months

# =========================================================
# GLOBAL MASKING ASSETS
# =========================================================

# Settlements, Buildings, and Burn Scars
wsf = ee.Image("DLR/WSF/WSF2015/v1").select('WSF').gt(0) 
buildings = ee.ImageCollection("GOOGLE/Research/open-buildings-temporal/v1").select('building_presence').median().gt(0.5)
burn_coll = ee.ImageCollection("MODIS/061/MCD64A1").select('BurnDate')

# >>> IMPORTANT: Replace this path with your actual uploaded OSM asset path <<<
# osm_roads = ee.FeatureCollection("projects/wildfire-tlh-2026/assets/osm_roads_southern_africa")

# Convert the road lines into a 20-meter buffered raster mask (1 = road, 0 = no road)
# road_mask = ee.Image().paint(osm_roads, 1).focal_max(20, 'circle', 'meters').unmask(0)

# =========================================================
# S2 PREPARATION & CLOUD MASKING
# =========================================================

def get_s2_cld_col(aoi, start_date, end_date, cloud_prob=20):
    """Joins Sentinel-2 SR with s2cloudless and applies strict infrastructure/cloud masks."""
    
    s2_sr_col = (ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
                 .filterBounds(aoi)
                 .filterDate(start_date, end_date))
    
    s2_cld_col = (ee.ImageCollection('COPERNICUS/S2_CLOUD_PROBABILITY')
                  .filterBounds(aoi)
                  .filterDate(start_date, end_date))

    # Join collections
    condition = ee.Filter.equals(leftField='system:index', rightField='system:index')
    
    # FIXED: Removed the {} dictionary wrapper, passing arguments directly
    joined = ee.ImageCollection(ee.Join.saveFirst('s2cloudless').apply(
        primary=s2_sr_col,
        secondary=s2_cld_col,
        condition=condition
    ))

    # Get burns for this specific time window
    burn_mask = burn_coll.filterDate(start_date, end_date).max().unmask(0).gt(0)

    def apply_masks(img):
        # Strict Cloud mask (20% threshold)
        cld_prb = ee.Image(img.get('s2cloudless')).select('probability')
        is_clear = cld_prb.lt(cloud_prob)
        
        # Combine all masks: 1 is keep, 0 is drop
        final_mask = (is_clear
                      .And(burn_mask.Not())
                      .And(wsf.Not())
                      .And(buildings.unmask(0).Not()))
                    #   .And(road_mask.Not()))
        
        return img.updateMask(final_mask)

    return joined.map(apply_masks)

# =========================================================
# OTSU THRESHOLDING FUNCTIONS
# =========================================================

def get_otsu(histogram):
    """Calculates the Otsu threshold from a GEE histogram dictionary."""
    histogram = ee.Dictionary(histogram)
    counts = ee.Array(histogram.get('histogram'))
    means = ee.Array(histogram.get('bucketMeans'))
    size = means.length().get([0])
    total = counts.reduce(ee.Reducer.sum(), [0]).get([0])
    sum_vals = means.multiply(counts).reduce(ee.Reducer.sum(), [0]).get([0])
    mean = sum_vals.divide(total)
    indices = ee.List.sequence(1, size)

    def compute_bss(i):
        aCounts = counts.slice(0, 0, i)
        aCount = aCounts.reduce(ee.Reducer.sum(), [0]).get([0])
        aMeans = means.slice(0, 0, i)
        aMean = aMeans.multiply(aCounts).reduce(ee.Reducer.sum(), [0]).get([0]).divide(aCount)
        bCount = total.subtract(aCount)
        bMean = sum_vals.subtract(aCount.multiply(aMean)).divide(bCount)
        
        part1 = aCount.multiply(aMean.subtract(mean).pow(2))
        part2 = bCount.multiply(bMean.subtract(mean).pow(2))
        return part1.add(part2)

    bss = indices.map(compute_bss)
    return means.sort(bss).get([-1])

def get_dynamic_threshold(image, bounds, scale=200, min_val=-0.7):
    """Finds edge transitions and calculates the Otsu threshold specifically on those edges."""
    mask = image.mask().gt(0).clip(bounds).focal_min(ee.Number(scale).multiply(3), 'circle', 'meters')
    edge = ee.Algorithms.CannyEdgeDetector(image, 0.7, 1).multiply(mask)
    
    edgeBuffer = edge.focal_max(ee.Number(scale), 'square', 'meters')
    edge = edge.updateMask(edgeBuffer)
    edgeBuffer2 = edge.focal_max(ee.Number(scale).multiply(1), 'square', 'meters')
    imageEdge = image.mask(edgeBuffer2)
    
    edgeMask = imageEdge.where(imageEdge.gt(min_val), 1).where(imageEdge.lte(min_val), 0)
    imageEdgeSliced = imageEdge.updateMask(edgeMask)
    
    hist_reg = imageEdgeSliced.reduceRegion(
        reducer=ee.Reducer.histogram(100),
        geometry=bounds,
        scale=scale,
        maxPixels=1e13
    )
    
    hist = ee.Dictionary(hist_reg.get('AWEInsh'))
    
    threshold = ee.Algorithms.If(
        hist.contains('bucketMeans'), 
        get_otsu(hist), 
        min_val
    )
    
    return ee.Number(threshold).max(min_val)

def add_awei(img):
    """Calculates and adds the AWEInsh band to a Sentinel-2 image."""
    sharp = img.divide(10000)
    awei = sharp.expression(
        '4 * (B3 - B11) - (0.25 * B8 + 2.75 * B12)', {
            'B3': sharp.select('B3'),
            'B8': sharp.select('B8'),
            'B11': sharp.select('B11'),
            'B12': sharp.select('B12')
        }
    ).rename('AWEInsh')
    return img.addBands(awei)

def get_wettest_years(region_geom, start_yr=2016, end_yr=2021, top_n=3):
    """
    Finds the top `n` wettest years based on CHIRPS daily rainfall 
    aggregated from Nov 1 to May 1 of the following year.
    """
    chirps = ee.ImageCollection("UCSB-CHG/CHIRPS/DAILY")
    rain_data = []
    
    for y in range(start_yr, end_yr + 1):
        t1 = f"{y-1}-11-01"
        t2 = f"{y}-05-01"
        # Sum precipitation for the wet season
        season_rain = chirps.filterDate(t1, t2).sum()
        
        # Get mean precipitation across the specific region
        mean_rain_dict = season_rain.reduceRegion(
            reducer=ee.Reducer.mean(),
            geometry=region_geom,
            scale=5566, # Nominal CHIRPS scale
            maxPixels=1e9
        ).getInfo() # Evaluates client-side
        
        if mean_rain_dict and 'precipitation' in mean_rain_dict:
            mean_rain = mean_rain_dict['precipitation']
            if mean_rain is not None:
                rain_data.append((y, mean_rain))
                
    # Sort descending by rainfall and return the top years
    rain_data.sort(key=lambda x: x[1], reverse=True)
    return [x[0] for x in rain_data[:top_n]]

def get_mwf_mask(tile_roi, top_years):
    """
    Calculates the Maximum Water Fill (MWF) mask by combining 
    the wet season ESW maps of the top rainfall years + JRC GSW.
    """
    masks = []
    for y in top_years:
        t1 = f"{y-1}-11-01"
        t2 = f"{y}-05-01"
        
        # Run identical S2 prep & Otsu threshold pipeline for the wet season
        s2_col = get_s2_cld_col(tile_roi, t1, t2, cloud_prob=20)
        awei = s2_col.map(add_awei).select('AWEInsh').median().clip(tile_roi)
        ot = get_dynamic_threshold(awei, tile_roi, scale=200, min_val=-0.7)
        
        # 1 if water, 0 if not
        water_yr = awei.gt(ot).unmask(0)
        masks.append(water_yr)
    
    # Combine the top S2 years (max value: 1 if water appeared in any of those years)
    s2_combined_max = ee.ImageCollection(masks).max()
    
    # Add JRC Global Surface Water (max_extent band = 1 if water was ever detected)
    gsw = ee.Image("JRC/GSW1_4/GlobalSurfaceWater").select('max_extent').unmask(0)
    
    # Final MWF: 1 if water in S2 OR water in GSW
    mwf = s2_combined_max.Or(gsw).rename('MWF_Mask')
    
    return mwf

# =========================================================
# DATA STRUCTURE & PROCESSING LOOP
# =========================================================

# Split increased to 4x2 to accommodate the heavy computational graph of the masks
raw_regions = [
    {
        "name": "GL_TFCA",
        "lon": [30.9, 35.4],
        "lat": [-25.6, -21.8],
        "start": "2022-03-01",
        "end": "2025-07-31",
        "split": (4, 2)
    },
    {
        "name": "KAZA_TFCA",
        "lon": [22.8, 27.0],
        "lat": [-19.1, -14.9],
        "start": "2022-12-01",
        "end": "2025-07-31",
        "split": (4, 2)
    }
]

for r in raw_regions:
    bbox = [r["lon"][0], r["lat"][0], r["lon"][1], r["lat"][1]]
    region_geom = ee.Geometry.Rectangle(bbox)
    
    # Calculate wettest years for the region
    print(f"Calculating wettest years for {r['name']}...")
    top_years = get_wettest_years(region_geom, start_yr=2016, end_yr=2021, top_n=3)
    print(f"Top {len(top_years)} wettest years identified as: {top_years}")
    
    tiles = get_tiles(bbox, r["split"][0], r["split"][1])
    date_intervals = get_monthly_dates(r["start"], r["end"])
    
    # Loop over tiles FIRST so we only build the heavy MWF mask once per geography
    for idx, tile_coords in enumerate(tiles):
        tile_roi = ee.Geometry.Rectangle(tile_coords)
        
        # NEW: Build the MWF Mask for this specific tile
        print(f"Building MWF mask for tile {idx}...")
        mwf_mask = get_mwf_mask(tile_roi, top_years)
        
        for m_start, m_end in date_intervals:
            month_label = m_start[:7]
            
            s2_col = get_s2_cld_col(tile_roi, m_start, m_end, cloud_prob=20)
            awei_median = s2_col.map(add_awei).select('AWEInsh').median().clip(tile_roi)
            ot_thresh = get_dynamic_threshold(awei_median, tile_roi, scale=200, min_val=-0.7)

            # NEW: Calculate water mask, then update it so ONLY MWF positive areas remain
            water_mask = (awei_median.gt(ot_thresh)
                          .And(mwf_mask) # Restrict to MWF areas
                          .rename('isWater')
                          .toUint8())

            filename = f"{r['name']}_ESW_{month_label}_tile{idx}"
            print(f"Exporting {filename}...")
            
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
                print(f"Skipping {filename} due to error: {e}")
