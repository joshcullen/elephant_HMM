
import ee
from datetime import datetime, timedelta

# =========================================================
# GLOBAL MASKING ASSETS
# =========================================================

# 1. WSF Settlement Masking: Unmask background to 0. 
wsf_unmasked = ee.Image("DLR/WSF/WSF2015/v1").select('WSF').unmask(0)
wsf_keep = wsf_unmasked.eq(0)

# 2. Open Buildings Masking: Reduce collection, unmask background to 0
build_med = ee.ImageCollection("GOOGLE/Research/open-buildings-temporal/v1").select('building_presence').median().unmask(0)
build_mask = build_med.gt(0.5)
buildings_keep = build_mask.focal_max(10, 'circle', 'meters').Not()

# 3. MODIS Burn Scars Collection base
burn_coll = ee.ImageCollection("MODIS/061/MCD64A1").select('BurnDate')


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
# S2 PREPARATION & CORE METHOD FUNCTIONS
# =========================================================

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


def get_s2_cld_col(aoi, start_date, end_date, cloud_prob=20):
    """Joins Sentinel-2 SR with s2cloudless and applies non-propagating thematic masks."""
    s2_sr_col = (ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
                 .filterBounds(aoi)
                 .filterDate(start_date, end_date))
    
    s2_cld_col = (ee.ImageCollection('COPERNICUS/S2_CLOUD_PROBABILITY')
                  .filterBounds(aoi)
                  .filterDate(start_date, end_date))

    condition = ee.Filter.equals(leftField='system:index', rightField='system:index')
    
    joined = ee.ImageCollection(ee.Join.saveFirst('s2cloudless').apply(
        primary=s2_sr_col,
        secondary=s2_cld_col,
        condition=condition
    ))

    # Safely isolate historical burn windows without propagating outer no-data fields
    burn_mask = burn_coll.filterDate(start_date, end_date).max().unmask(0).gt(0)

    def apply_masks(img):
        cld_prb = ee.Image(img.get('s2cloudless')).select('probability')
        is_clear = cld_prb.lt(cloud_prob)
        
        # Intersect clear frames with zero-risk unmasked baseline filters
        final_mask = (is_clear
                      .And(burn_mask.Not())
                      .And(wsf_keep)
                      .And(buildings_keep))
        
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
    """Finds edge transitions and calculates the Otsu threshold on those boundaries."""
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
    
    # Conditional validation prevents dictionary errors over edge-less blocks
    has_awei = hist_reg.contains('AWEInsh')
    
    threshold = ee.Algorithms.If(
        has_awei,
        ee.Algorithms.If(ee.Dictionary(hist_reg.get('AWEInsh')).contains('bucketMeans'), get_otsu(ee.Dictionary(hist_reg.get('AWEInsh'))), min_val),
        min_val
    )
    
    return ee.Number(threshold).max(min_val)


# =========================================================
# MAXIMUM WATER FILL (MWF) TRACKING
# =========================================================

def get_wettest_years(region_geom, start_yr=2016, end_yr=2021, top_n=3):
    """Finds top 'n' wettest years based on CHIRPS daily rainfall aggregated Nov 1 to May 1."""
    chirps = ee.ImageCollection("UCSB-CHG/CHIRPS/DAILY")
    rain_data = []
    
    for y in range(start_yr, end_yr + 1):
        t1 = f"{y-1}-11-01"
        t2 = f"{y}-05-01"
        season_rain = chirps.filterDate(t1, t2).sum()
        
        mean_rain_dict = season_rain.reduceRegion(
            reducer=ee.Reducer.mean(),
            geometry=region_geom,
            scale=5566,
            maxPixels=1e9
        ).getInfo()
        
        if mean_rain_dict and 'precipitation' in mean_rain_dict:
            mean_rain = mean_rain_dict['precipitation']
            if mean_rain is not None:
                rain_data.append((y, mean_rain))
                
    rain_data.sort(key=lambda x: x[1], reverse=True)
    return [x[0] for x in rain_data[:top_n]]


def get_mwf_mask(tile_roi, top_years):
    """Calculates Maximum Water Fill (MWF) mask from top wet-season years + JRC GSW."""
    masks = []
    for y in top_years:
        t1 = f"{y-1}-11-01"
        t2 = f"{y}-05-01"
        
        s2_col = get_s2_cld_col(tile_roi, t1, t2, cloud_prob=20)
        awei = s2_col.map(add_awei).select('AWEInsh').median().clip(tile_roi)
        ot = get_dynamic_threshold(awei, tile_roi, scale=200, min_val=-0.7)
        
        water_yr = awei.gt(ot).unmask(0)
        masks.append(water_yr)
    
    s2_combined_max = ee.ImageCollection(masks).max()
    gsw = ee.Image("JRC/GSW1_4/GlobalSurfaceWater").select('max_extent').unmask(0)
    mwf = s2_combined_max.Or(gsw).rename('MWF_Mask')
    return mwf