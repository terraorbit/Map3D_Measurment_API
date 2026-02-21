# TerraFusion Measurement API

High-performance geospatial measurement engine for DSM Cloud-Optimized GeoTIFFs (COG) with dynamic TiTiler tile rendering, colourmap selection, and an interactive OpenLayers web frontend.

---

## Quick Start

```bash
# 1. Clone the project
cd Map3D_API

# 2. Create virtual environment & install dependencies
python -m venv .venv
# Windows:
.venv\Scripts\activate
# Linux/Mac:
source .venv/bin/activate

pip install -r requirements.txt

# 3. Configure your data sources
cp config.template.json config.json
# Edit config.json — set your DSM COG, (optional) ortho tile URL, EPT URL, and default colourmap

# 4. Start the API server
python measurement_api.py
# → http://localhost:8001  (Measurement API)

# 5. Start the frontend (separate terminal)
python server.py
# → http://localhost:8080/index.html
```

---

## Configuration

All settings are in **`config.json`**. Copy the template to get started:

```bash
cp config.template.json config.json
```

### config.json — Full Reference

```jsonc
{
    // ─── DATA SOURCES ───────────────────────────────────────────
    // URL to your Cloud-Optimized GeoTIFF (COG).
    // Supports: HTTPS (S3, GCS, Azure), local file path, relative path.
    "dsm_cog_url": "https://your-bucket.s3.region.amazonaws.com/path/to/dsm_cog.tif",

    // Pre-rendered orthophoto XYZ tile overlay. Leave empty "" if not used.
    "ortho_tiles_url": "https://your-bucket.s3.region.amazonaws.com/path/to/ortho_tiles/{z}/{x}/{-y}.png",

    // URL to Entwine Point Tiles (EPT) index. Leave empty "" if not used.
    "ept_url": "https://your-bucket.s3.region.amazonaws.com/path/to/ept.json",

    // ─── COLOURMAP ──────────────────────────────────────────────
    // Default colourmap for DSM tile rendering via TiTiler.
    // Options: gist_earth | Greys | jet | hsv | rainbow
    "default_colormap": "gist_earth",

    // ─── SERVER ─────────────────────────────────────────────────
    "server": {
        "host": "0.0.0.0",       // Bind address (0.0.0.0 = all interfaces)
        "port": 8001,             // API port
        "log_level": "info"       // debug | info | warning | error
    },

    // ─── FRONTEND DEV SERVER ────────────────────────────────────
    "frontend": {
        "port": 8080              // Static file server port
    },

    // ─── GDAL PERFORMANCE TUNING ────────────────────────────────
    "gdal": {
        "vsi_cache_size_mb": 5,           // In-memory tile cache
        "http_multiplex": true,           // HTTP/2 multiplexing
        "merge_consecutive_ranges": true  // Merge byte-range requests
    }
}
```

### Changing the DSM URL

To point to a different DSM, edit **only** `dsm_cog_url` in `config.json`:

```jsonc
{
    // Example 1: AWS S3
    "dsm_cog_url": "https://my-bucket.s3.us-east-1.amazonaws.com/projects/site_42/dsm.tif",

    // Example 2: Google Cloud Storage
    "dsm_cog_url": "https://storage.googleapis.com/my-bucket/dsm_cog.tif",

    // Example 3: Azure Blob Storage
    "dsm_cog_url": "https://myaccount.blob.core.windows.net/container/dsm_cog.tif",

    // Example 4: Local / relative file
    "dsm_cog_url": "dsm_cog/dsm.tif",

    // Pre-rendered orthophoto tiles (optional)
    "ortho_tiles_url": "https://my-bucket.s3.us-east-1.amazonaws.com/ortho/{z}/{x}/{-y}.png",

    // Default colourmap (changeable in the UI at runtime)
    "default_colormap": "gist_earth",

    "ept_url": ""
}
```

Then restart the API server — **no code changes needed**.

### DSM Requirements

Your COG file must meet these requirements:

| Property | Requirement |
|----------|-------------|
| Format | GeoTIFF with COG layout (tiled, with overviews) |
| CRS | Any projected CRS (UTM recommended). WGS84 geographic also works. |
| Tiling | Internal tiles (256×256 or 512×512) |
| Overviews | At least 2–3 overview levels (e.g., 2×, 4×, 8×) |
| Compression | Deflate or LZW recommended for remote access |
| Band | Single band (elevation values in meters) |
| NoData | Set a nodata value (e.g., -9999) |

**Creating a COG from an existing GeoTIFF:**

```bash
# Using GDAL
gdal_translate input.tif output_cog.tif \
    -of COG \
    -co COMPRESS=DEFLATE \
    -co BLOCKSIZE=512 \
    -co OVERVIEWS=AUTO \
    -co OVERVIEW_RESAMPLING=AVERAGE

# Validate
rio cogeo validate output_cog.tif
```

---

## Architecture

```
┌─────────────────────────────┐
│  Browser (OpenLayers + UI)  │
│  index.html                 │
└─────────────┬───────────────┘
              │ HTTP
              ▼
┌──────────────────────────────────────────────────┐
│  FastAPI Server  (port 8001)                     │
│                                                  │
│  ┌───────────────────┐  ┌─────────────────────┐  │
│  │ Measurement API   │  │ Config / Health      │  │
│  │ /api/v1/measure/  │  │ /health              │  │
│  │   point           │  │ /config              │  │
│  │   line            │  │ /api/v1/dsm/metadata │  │
│  │   polygon         │  │                      │  │
│  │   volume          │  │                      │  │
│  └────────┬──────────┘  └──────────────────────┘  │
│           │                                       │
│  ┌────────┴────────────────────────────────────┐  │
│  │  TiTiler COG Tile Server  /cog/tiles/…      │  │
│  │  Dynamic tile rendering with colourmap      │  │
│  │  (Earth, Greys, Jet, HSV, Rainbow)          │  │
│  └─────────────────────────────────────────────┘  │
│           │                                       │
│  ┌────────┴────────────────────────────────────┐  │
│  │  terrafusion_measurement_engine.py          │  │
│  │  (rasterio windowed reads, numpy, scipy)    │  │
│  └──────────────────┬──────────────────────────┘  │
└─────────────────────┼────────────────────────────┘
                      │ GDAL /vsicurl/
                      ▼
              ┌──────────────┐     ┌────────────────────┐
              │  S3 / GCS /  │     │  Pre-rendered XYZ   │
              │  Local File  │     │  Tile Overlays      │
              │  (COG .tif)  │     │  (Ortho PNG)        │
              └──────────────┘     └────────────────────┘
```

## Project Files

| File | Purpose |
|------|---------|
| `config.json` | **Your configuration** — DSM URL, ortho tile URL, colourmap, server ports, GDAL tuning |
| `config.template.json` | Template — copy to `config.json` and edit |
| `measurement_api.py` | FastAPI server — REST endpoints for measurements |
| `terrafusion_measurement_engine.py` | Core engine — DSM reads, volume, polygon, line, point algorithms |
| `index.html` | OpenLayers web frontend — map, measurement tools, layer tree |
| `server.py` | Simple HTTP server for frontend (dev only) |
| `requirements.txt` | Python dependencies (pinned versions) |

---

## API Endpoints

All measurement endpoints accept **WGS84 (lon, lat)** coordinates and convert to the raster's native CRS internally.

### Health & Config

| Method | Path | Description |
|--------|------|-------------|
| `GET` | `/health` | Service status + configured URLs |
| `GET` | `/config` | Active data-source URLs |
| `GET` | `/api/v1/dsm/metadata` | COG metadata: CRS, bounds, resolution, overviews |

### Measurements

#### `POST /api/v1/measure/point`

Query elevation at a single coordinate.

```json
{
    "lon": 80.4937,
    "lat": 16.4621,
    "source": "dsm"
}
```

**Response:**
```json
{
    "elevation": 172.622,
    "easting": 445993.12,
    "northing": 1820125.45,
    "source": "dsm_cog"
}
```

#### `POST /api/v1/measure/line`

Elevation profile along a polyline.

```json
{
    "coordinates": [[80.492, 16.461], [80.495, 16.463]],
    "sample_interval": 1.0,
    "source": "dsm"
}
```

**Response includes:** `total_distance`, `elevation_gain`, `elevation_loss`, `min_elevation`, `max_elevation`, `profile` (array of chainage/easting/northing/elevation).

#### `POST /api/v1/measure/polygon`

Area and elevation statistics for a polygon.

```json
{
    "coordinates": [
        [80.493, 16.460], [80.491, 16.461], [80.493, 16.463],
        [80.496, 16.463], [80.495, 16.460], [80.493, 16.460]
    ],
    "resolution": 0.5,
    "source": "dsm"
}
```

**Response includes:** `area_2d`, `area_3d`, `perimeter`, `min_elevation`, `max_elevation`, `mean_elevation`, `volume_above_min`.

#### `POST /api/v1/measure/volume`

Cut & fill volume calculation.

```json
{
    "coordinates": [
        [80.493, 16.460], [80.491, 16.461], [80.493, 16.463],
        [80.496, 16.463], [80.495, 16.460], [80.493, 16.460]
    ],
    "reference": "custom",
    "custom_elevation": 100.0,
    "resolution": 0.5,
    "source": "dsm"
}
```

**Reference methods:**

| Value | Description |
|-------|-------------|
| `tin` | TIN interpolation from boundary elevations (default) |
| `bestfit` | Least-squares best-fit plane |
| `min` | Minimum boundary elevation |
| `max` | Maximum boundary elevation |
| `avg` | Average boundary elevation |
| `custom` | User-specified elevation (requires `custom_elevation`) |

**Response includes:** `cut_volume`, `fill_volume`, `net_volume`, `reference_elevation`, `area_2d`, `area_3d`.

### Tile Overlays

**DSM tiles** are rendered dynamically from the COG using [TiTiler](https://developmentseed.org/titiler/). No pre-rendered tile set is needed — the server reads the COG on-the-fly and applies the selected colourmap. The tile URL pattern is:

```
GET /cog/tiles/WebMercatorQuad/{z}/{x}/{y}.png
    ?url=<dsm_cog_url>
    &colormap_name=<name>     # gist_earth | Greys | jet | hsv | rainbow
    &rescale=<min>,<max>      # elevation range
```

**Orthophoto tiles** still use pre-rendered XYZ tile sets served from object storage.

| Config key | Description |
|------------|-------------|
| `dsm_cog_url` | COG file used by TiTiler for dynamic DSM tile rendering |
| `ortho_tiles_url` | XYZ URL template for orthophoto tiles |
| `default_colormap` | Initial colourmap for DSM overlay (`gist_earth`, `Greys`, `jet`, `hsv`, `rainbow`) |

#### Available Colourmaps

| Name | Value | Description |
|------|-------|-------------|
| Earth | `gist_earth` | Natural terrain colours — ocean blue → green → brown → white |
| Greys | `Greys` | Greyscale — black (low) → white (high) |
| Jet | `jet` | Classic blue → cyan → green → yellow → red |
| HSV | `hsv` | Full hue cycle — red → yellow → green → cyan → blue → magenta |
| Rainbow | `rainbow` | Purple → blue → cyan → green → yellow → red |

The colourmap can be changed at runtime from the **Colormap** dropdown in the layer switcher panel.

---

## Performance

| Endpoint | Cold (1st request) | Cached |
|----------|-------------------|--------|
| Point | ~530 ms | ~200 ms |
| Line (431 pts) | ~2.1 s | ~290 ms |
| Polygon (118K m²) | ~3 s | ~323 ms |
| Volume (118K m²) | ~3.8 s | ~373 ms |

Cold calls include HTTP round-trips to S3 for COG tile fetching. Subsequent calls benefit from GDAL's in-memory VSI cache.

---

## Frontend Features

The included `index.html` provides:

- **OpenLayers map** with satellite/OSM base layers
- **DSM elevation overlay** via TiTiler dynamic tile rendering
- **5 colourmaps** — Earth, Greys, Jet, HSV, Rainbow (switchable at runtime)
- **Orthophoto overlay** via pre-rendered XYZ tiles
- **Layer tree** — toggle visibility & opacity per layer
- **4 measurement tools** — Point, Line Profile, Polygon Area, Volume
- **Elevation statistics** — real min/max/mean from the COG
- **Chart.js line profile** visualization

---

## Deployment

### Windows (Development)

```powershell
cd Map3D_API
.venv\Scripts\activate
python measurement_api.py
```

> **Note:** `measurement_api.py` auto-detects the `PROJ_LIB`/`PROJ_DATA` path from the virtual-environment at startup — no manual env vars needed.

### Linux / Ubuntu (Production)

```bash
cd /opt/terrafusion/Map3D_API
source .venv/bin/activate
python measurement_api.py
```

### Systemd Service

```ini
# /etc/systemd/system/terrafusion-api.service
[Unit]
Description=TerraFusion Measurement API
After=network.target

[Service]
Type=simple
User=www-data
WorkingDirectory=/opt/terrafusion/Map3D_API
ExecStart=/opt/terrafusion/Map3D_API/.venv/bin/python measurement_api.py
Restart=always
RestartSec=3
Environment=PROJ_LIB=/opt/terrafusion/.venv/lib/python3.12/site-packages/pyproj/proj_dir/share/proj

[Install]
WantedBy=multi-user.target
```

```bash
sudo systemctl daemon-reload
sudo systemctl enable --now terrafusion-api
```

### Reverse Proxy (Nginx)

```nginx
server {
    listen 443 ssl;
    server_name api.yourdomain.com;

    location / {
        proxy_pass http://127.0.0.1:8001;
        proxy_set_header Host $host;
        proxy_set_header X-Real-IP $remote_addr;
        proxy_read_timeout 120s;
    }
}
```

### Cloudflare Tunnel

```bash
cloudflared tunnel --url http://localhost:8001
```

---

## Key Algorithms

| Feature | Technique |
|---------|-----------|
| COG reads | Windowed reads via GDAL `/vsicurl/`, overview selection for target resolution |
| Volume | Vectorized numpy cut/fill: `np.where(dsm > ref, dsm - ref, 0)` × pixel area |
| 3D Area | Gradient-based: `√(1 + dx² + dy²) × pixel_area` |
| Reference surfaces | TIN interpolation, least-squares plane, min/max/avg/custom constant |
| Coordinate conversion | WGS84 ↔ UTM via pyproj at API entry, all internals in native CRS |
| Tile rendering | Dynamic COG tile rendering via TiTiler with colourmap selection |

---

## Troubleshooting

| Problem | Solution |
|---------|----------|
| `Cannot find proj.db` | Set `PROJ_LIB` / `PROJ_DATA` env vars (see Deployment) |
| `Could not resolve host` | Check `dsm_cog_url` in `config.json` — must be a valid, reachable URL |
| Tiles not rendering | Verify API is running. TiTiler fetches server-side (no CORS needed on COG host). Check `dsm_cog_url` is a valid, reachable COG. |
| Slow first request | Normal — GDAL downloads COG index + first tiles. Cache warms after. |
| `HTTP 500` on metadata | DSM URL unreachable or invalid GeoTIFF. Test: `rasterio info <url>` |
| Port already in use | Change `server.port` / `frontend.port` in `config.json` |
| `config.json not found` | Copy `config.template.json` → `config.json` |
