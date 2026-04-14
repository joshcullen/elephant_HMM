
import ee
import geemap
import os
from datetime import datetime, timedelta
from dotenv import load_dotenv
from sentinelhub import (
    SHConfig, SentinelHubRequest, DataCollection, MimeType,
    CRS, BBox, bbox_to_dimensions, SentinelHubCatalog
)

#Load .env file w/ Sentinel Hub creds
load_dotenv()

### Download MNDWI from Sentinel-2A (10 m, monthly) ###

# 1. Initialize Earth Engine
# Uncomment ee.Authenticate() the very first time you run this to log in.
# ee.Authenticate(auth_mode='localhost', force=True)
ee.Initialize(project='wildfire-tlh-2026')

# Define your output directory
out_dir = "rasters/Water_10m"
if not os.path.exists(out_dir):
    os.makedirs(out_dir)

# 1. Helper Function to create tiles
def get_tiles(region_extent, nx, ny):
    """Splits a bounding box into nx * ny smaller rectangles."""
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

# 2. Updated Data Structure
# We define how many tiles to split each region into to stay under the limit
raw_regions = [
    {
        "name": "GL_TFCA",
        "lon": [30.9, 35.4],
        "lat": [-25.6, -21.8],
        "start": "2022-03-01",
        "end": "2025-07-31",
        "split": (2, 1)
    },
    {
        "name": "KAZA_TFCA",
        "lon": [22.8, 27.0],
        "lat": [-19.1, -14.9],
        "start": "2022-12-01",
        "end": "2025-07-31",
        "split": (2, 1)
    }
]

def get_monthly_dates(start_str, end_str):
    """Generates a list of (start, end) tuples for each month."""
    start = datetime.strptime(start_str, "%Y-%m-%d")
    end = datetime.strptime(end_str, "%Y-%m-%d")
    current = start
    months = []
    while current < end:
        m_start = current.strftime("%Y-%m-%d")
        # Find the first day of next month
        next_month = (current.replace(day=28) + timedelta(days=4)).replace(day=1)
        m_end = next_month.strftime("%Y-%m-%d")
        months.append((m_start, m_end))
        current = next_month
    return months



# 3. Processing Loop
for r in raw_regions:
    # Correct order: lon_min, lat_min, lon_max, lat_max
    bbox = [r["lon"][0], r["lat"][0], r["lon"][1], r["lat"][1]]
    tiles = get_tiles(bbox, r["split"][0], r["split"][1])
    
    date_intervals = get_monthly_dates(r["start"], r["end"])
    
    for m_start, m_end in date_intervals:
        month_label = m_start[:7]
        
        for idx, tile_coords in enumerate(tiles):
            # Create the specific geometry for this tile
            tile_roi = ee.Geometry.Rectangle(tile_coords)
            
            # Use raw Sentinel-2 data instead of Dynamic World for the water check
            s2_col = (ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
                .filterBounds(tile_roi)
                .filterDate(m_start, m_end)
                .map(lambda img: img.updateMask(img.select('QA60').lt(1))) # Only mask clear clouds
            )

            # Calculate MNDWI: (Green - SWIR) / (Green + SWIR)
            def add_mndwi(img):
                mndwi = img.normalizedDifference(['B3', 'B11']).rename('mndwi')
                return img.addBands(mndwi)

            mndwi = s2_col.map(add_mndwi).select('mndwi').median().clip(tile_roi)
            # Create a 1/0 mask: 1 for water, 0 for everything else
            # 0.0 is the standard threshold for MNDWI water detection, but using 0.1 to be safe
            water_mask = mndwi.gt(0.1).rename('water_mask').toUint8()

            filename = os.path.join(out_dir, f"{r['name']}_{month_label}_tile{idx}.tif")
            
            print(f"Exporting {r['name']} {month_label} Tile {idx}...")
            
            try:
                # 3. Use download_ee_image which handles the REST API limits more gracefully
                # geemap.download_ee_image(
                #     water_mask, 
                #     filename=filename, 
                #     scale=10, 
                #     region=tile_roi, # Explicitly pass the geometry here
                #     crs='EPSG:4326',
                #     # throttle internal tile downloads
                #     max_requests=2,   # or even 1
                #     max_cpus=1,

                #     # larger internal tiles -> fewer HTTP requests overall
                #     max_tile_size=16  # try 16 or 24; must stay below EE's 32 MB limit
                # )
                task = ee.batch.Export.image.toDrive(
                    image=water_mask,
                    description=f"{r['name']}_{month_label}_tile{idx}",
                    folder="Water_10m",
                    fileNamePrefix=f"{r['name']}_{month_label}_tile{idx}",
                    region=tile_roi,
                    scale=10,
                    maxPixels=1e13
                )
                task.start()
            except Exception as e:
                print(f"Skipping {r['name']} Tile {idx} due to error: {e}")





### Download NDVI from Copernicus LMS (300 m, 10-day) ###

# Store these in your shell before running:
# export CDSE_CLIENT_ID="your-client-id"
# export CDSE_CLIENT_SECRET="your-client-secret"

config = SHConfig()
config.sh_client_id = os.getenv("CDSE_CLIENT_ID")
config.sh_client_secret = os.getenv("CDSE_CLIENT_SECRET")
config.sh_base_url = "https://sh.dataspace.copernicus.eu"
config.sh_auth_base_url = "https://identity.dataspace.copernicus.eu"
config.sh_token_url = "https://identity.dataspace.copernicus.eu/auth/realms/CDSE/protocol/openid-connect/token"

if not config.sh_client_id or not config.sh_client_secret:
    raise ValueError(
        "Missing CDSE credentials. Set CDSE_CLIENT_ID and CDSE_CLIENT_SECRET "
        "as environment variables."
    )

# Official NDVI V3 BYOC collection ID
ndvi_v3 = DataCollection.define_byoc(
    collection_id="6303088f-3c19-4967-9038-119267c6d090",
    name="CLMS_NDVI_300M_10DAILY_V3",
)

# Separate output directory for NDVI
ndvi_out_dir = "rasters/NDVI_300m"
os.makedirs(ndvi_out_dir, exist_ok=True)

# =========================================================
# HELPERS
# =========================================================

# def get_tiles(region_extent, nx, ny):
#     """Splits a bounding box into nx * ny smaller rectangles."""
#     lon_min, lat_min, lon_max, lat_max = region_extent
#     dx = (lon_max - lon_min) / nx
#     dy = (lat_max - lat_min) / ny

#     tiles = []
#     for i in range(nx):
#         for j in range(ny):
#             x1 = lon_min + i * dx
#             x2 = x1 + dx
#             y1 = lat_min + j * dy
#             y2 = y1 + dy
#             tiles.append([x1, y1, x2, y2])
#     return tiles


def get_10day_dates(start_str, end_str):
    """
    Generates a list of [start, end) 10-day intervals.
    These are generic 10-day windows from the requested start date.
    """
    start = datetime.strptime(start_str, "%Y-%m-%d")
    end = datetime.strptime(end_str, "%Y-%m-%d")

    intervals = []
    current = start
    while current < end:
        next_date = min(current + timedelta(days=10), end)
        intervals.append(
            (current.strftime("%Y-%m-%d"), next_date.strftime("%Y-%m-%d"))
        )
        current = next_date
    return intervals


# =========================================================
# YOUR REGIONS
# =========================================================

# raw_regions = [
#     {
#         "name": "GL_TFCA",
#         "lon": [30.9, 35.4],
#         "lat": [-25.6, -21.8],
#         "start": "2022-03-01",
#         "end": "2025-07-31",
#         "split": (2, 1),
#     },
#     {
#         "name": "KAZA_TFCA",
#         "lon": [22.8, 27.0],
#         "lat": [-19.1, -14.9],
#         "start": "2022-12-01",
#         "end": "2025-07-31",
#         "split": (2, 1),
#     },
# ]

# =========================================================
# EVALSCRIPT
# =========================================================
# Returns physical NDVI as FLOAT32:
# docs say physical NDVI = raw / 250 - 0.08

evalscript_ndvi = """
//VERSION=3
function setup() {
  return {
    input: ["NDVI"],
    output: {
      bands: 1,
      sampleType: "FLOAT32"
    }
  };
}

function evaluatePixel(sample) {
  return [sample.NDVI / 250.0 - 0.08];
}
"""

# Optional alternative if you also want quality flag in a 2-band output:
# input: ["NDVI", "QFLAG"]
# output: { bands: 2, sampleType: "FLOAT32" }
# return [sample.NDVI / 250.0 - 0.08, sample.QFLAG];


# =========================================================
# DOWNLOAD LOOP
# =========================================================

for r in raw_regions:
    bbox = [r["lon"][0], r["lat"][0], r["lon"][1], r["lat"][1]]
    tiles = get_tiles(bbox, r["split"][0], r["split"][1])

    date_intervals = get_10day_dates(r["start"], r["end"])

    for d_start, d_end in date_intervals:
        date_label = d_start.replace("-", "")

        for idx, tile_coords in enumerate(tiles):
            tile_bbox = BBox(bbox=tile_coords, crs=CRS.WGS84)

            # 300 m target resolution
            width, height = bbox_to_dimensions(tile_bbox, resolution=300)

            filename = os.path.join(
                ndvi_out_dir,
                f"{r['name']}_{date_label}_tile{idx}_NDVI.tif"
            )

            print(f"Downloading NDVI for {r['name']} {d_start} to {d_end} tile {idx}...")

            request = SentinelHubRequest(
                data_folder=ndvi_out_dir,
                evalscript=evalscript_ndvi,
                input_data=[
                    SentinelHubRequest.input_data(
                        data_collection=ndvi_v3,
                        time_interval=(d_start, d_end),
                    )
                ],
                responses=[
                    SentinelHubRequest.output_response("default", MimeType.TIFF)
                ],
                bbox=tile_bbox,
                size=(width, height),
                config=config,
            )

            try:
                # Saves file in the request's data_folder
                request.get_data(save_data=True)

                # SentinelHubRequest saves into nested folders with its own names.
                # To keep deterministic filenames, find the newest TIFF and rename it.
                newest_tif = None
                newest_mtime = -1

                for root, _, files in os.walk(ndvi_out_dir):
                    for f in files:
                        if f.lower().endswith(".tif") or f.lower().endswith(".tiff"):
                            full_path = os.path.join(root, f)
                            mtime = os.path.getmtime(full_path)
                            if mtime > newest_mtime:
                                newest_mtime = mtime
                                newest_tif = full_path

                if newest_tif and newest_tif != filename:
                    os.replace(newest_tif, filename)

                print(f"Saved: {filename}")

            except Exception as e:
                print(f"Skipping {r['name']} {d_start} tile {idx} due to error: {e}")

