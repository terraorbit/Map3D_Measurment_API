"""
TerraFusion Map3D — Measurement API Server
============================================
FastAPI server exposing the TerraFusion Measurement Engine.

Configuration:
    All settings are loaded from config.json (same directory).
    Copy config.template.json → config.json and edit your DSM/EPT URLs.

Run:  python measurement_api.py
"""

import os, json, logging, math, time
from dataclasses import asdict
from typing import List, Optional
from contextlib import asynccontextmanager

import numpy as np
import pandas as pd
import uvicorn
from fastapi import FastAPI, HTTPException
from fastapi.responses import JSONResponse
from fastapi.middleware.cors import CORSMiddleware
from pydantic import BaseModel

# Fix PROJ_LIB / PROJ_DATA for pyproj+rasterio on Windows
# Prevents PostgreSQL/PostGIS proj.db from being picked up via PATH
_base_dir_proj = os.path.dirname(os.path.abspath(__file__))
_venv = os.path.join(_base_dir_proj, ".venv")
_rio_proj = os.path.join(_venv, "Lib", "site-packages", "rasterio", "proj_data")
_pyproj_proj = os.path.join(_venv, "Lib", "site-packages", "pyproj", "proj_dir", "share", "proj")
_proj_dir = _rio_proj if os.path.isdir(_rio_proj) else _pyproj_proj
if os.path.isdir(_proj_dir):
    _abs = os.path.abspath(_proj_dir)
    os.environ["PROJ_LIB"] = _abs
    os.environ["PROJ_DATA"] = _abs


# ╔══════════════════════════════════════════════════════════════════╗
# ║  CONFIGURATION — loaded from config.json                         ║
# ╚══════════════════════════════════════════════════════════════════╝

_BASE_DIR = os.path.dirname(os.path.abspath(__file__))
_CFG_PATH = os.path.join(_BASE_DIR, "config.json")
_TEMPLATE_PATH = os.path.join(_BASE_DIR, "config.template.json")

# Default configuration (used if config.json is missing)
_DEFAULTS = {
    "dsm_cog_url": "https://terramap3d-webapp.s3.ap-south-1.amazonaws.com/site_001/01/dsm/dsm_web/dsm_cog.tif",
    "ept_url": "https://terramap3d-webapp.s3.ap-south-1.amazonaws.com/site_001/01/pc/ept.json",
    "server": {"host": "0.0.0.0", "port": 8001, "log_level": "info"},
    "frontend": {"port": 8080},
    "gdal": {
        "vsi_cache_size_mb": 5,
        "http_multiplex": True,
        "merge_consecutive_ranges": True,
    },
}


def _load_config() -> dict:
    """Load config.json, fall back to defaults if missing."""
    if os.path.isfile(_CFG_PATH):
        with open(_CFG_PATH, "r", encoding="utf-8") as f:
            cfg = json.load(f)
        return cfg
    else:
        print(f"[WARN] config.json not found at {_CFG_PATH}")
        print(f"       Using built-in defaults. Copy config.template.json → config.json to customise.")
        return _DEFAULTS


_cfg = _load_config()

DSM_COG_URL = _cfg.get("dsm_cog_url", _DEFAULTS["dsm_cog_url"])
# Resolve relative paths against the script directory
if DSM_COG_URL and not DSM_COG_URL.startswith(("http://", "https://")) and not os.path.isabs(DSM_COG_URL):
    DSM_COG_URL = os.path.join(_BASE_DIR, DSM_COG_URL)
EPT_URL = _cfg.get("ept_url", _DEFAULTS["ept_url"])
ORTHO_TILES_URL = _cfg.get("ortho_tiles_url", "")
DEFAULT_COLORMAP = _cfg.get("default_colormap", "gist_earth")
_srv_cfg = _cfg.get("server", _DEFAULTS["server"])
SERVER_HOST = _srv_cfg.get("host", "0.0.0.0")
SERVER_PORT = _srv_cfg.get("port", 8001)
LOG_LEVEL = _srv_cfg.get("log_level", "info")

# ─── GDAL optimisations from config ─────────────────────────────
_gdal_cfg = _cfg.get("gdal", _DEFAULTS["gdal"])
os.environ.setdefault("GDAL_DISABLE_READDIR_ON_OPEN", "EMPTY_DIR")
os.environ.setdefault("CPL_VSIL_CURL_ALLOWED_EXTENSIONS", ".tif,.tiff,.vrt")
os.environ.setdefault("GDAL_HTTP_MERGE_CONSECUTIVE_RANGES",
                       "YES" if _gdal_cfg.get("merge_consecutive_ranges", True) else "NO")
os.environ.setdefault("GDAL_HTTP_MULTIPLEX",
                       "YES" if _gdal_cfg.get("http_multiplex", True) else "NO")
os.environ.setdefault("VSI_CACHE", "TRUE")
os.environ.setdefault("VSI_CACHE_SIZE",
                       str(_gdal_cfg.get("vsi_cache_size_mb", 5) * 1_000_000))

from terrafusion_measurement_engine import (
    DSMDataSource,
    PointCloudDataSource,
    MeasurementEngine,
)

logging.basicConfig(level=getattr(logging, LOG_LEVEL.upper(), logging.INFO))
logger = logging.getLogger("measurement_api")

# ─── Data sources ────────────────────────────────────────────────
# Use rasterio to read COG directly via HTTP (GDAL /vsicurl/)
dsm_source = DSMDataSource(local_path=DSM_COG_URL)
pc_source = PointCloudDataSource(ept_url=EPT_URL)
engine = MeasurementEngine(dsm_source=dsm_source, pc_source=pc_source)


def _sanitize(obj):
    """Recursively replace NaN / Inf with None so JSON serialization works."""
    if isinstance(obj, float):
        if math.isnan(obj) or math.isinf(obj):
            return None
        return obj
    if isinstance(obj, dict):
        return {k: _sanitize(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_sanitize(v) for v in obj]
    if isinstance(obj, np.floating):
        v = float(obj)
        return None if math.isnan(v) or math.isinf(v) else v
    if isinstance(obj, np.integer):
        return int(obj)
    if isinstance(obj, np.ndarray):
        return _sanitize(obj.tolist())
    if isinstance(obj, pd.DataFrame):
        return _sanitize(
            obj.where(obj.notna(), None).to_dict(orient="records")
        )
    return obj


# ─── Pydantic models ────────────────────────────────────────────

class PointRequest(BaseModel):
    lon: float
    lat: float
    source: str = "dsm"

class LineRequest(BaseModel):
    coordinates: List[List[float]]  # [[lon, lat], ...]
    sample_interval: float = 1.0
    source: str = "dsm"

class PolygonRequest(BaseModel):
    coordinates: List[List[float]]
    source: str = "dsm"
    resolution: float = 0.5

class VolumeRequest(BaseModel):
    coordinates: List[List[float]]
    reference: str = "tin"
    custom_elevation: Optional[float] = None
    source: str = "dsm"
    resolution: float = 0.5


# ─── App ─────────────────────────────────────────────────────────

@asynccontextmanager
async def lifespan(app: FastAPI):
    logger.info("TerraFusion Measurement API starting")
    logger.info(f"  DSM COG : {DSM_COG_URL}")
    logger.info(f"  EPT PC  : {EPT_URL}")
    yield
    logger.info("TerraFusion Measurement API shutting down")


app = FastAPI(
    title="TerraFusion Measurement API",
    version="1.0.0",
    lifespan=lifespan,
)

app.add_middleware(
    CORSMiddleware,
    allow_origins=["*"],
    allow_methods=["*"],
    allow_headers=["*"],
)

# ─── TiTiler COG tile server ─────────────────────────────────────
from titiler.core.factory import TilerFactory
cog_tiler = TilerFactory(router_prefix="/cog")
app.include_router(cog_tiler.router, prefix="/cog", tags=["COG Tiles"])

# ─── Health ──────────────────────────────────────────────────────

@app.get("/health")
async def health():
    return {
        "status": "ok",
        "dsm_cog": DSM_COG_URL,
        "ept_url": EPT_URL,
    }


@app.get("/config")
async def config():
    """Return active data-source URLs for the frontend."""
    return {
        "dsm_cog_url": DSM_COG_URL,
        "ortho_tiles_url": ORTHO_TILES_URL,
        "ept_url": EPT_URL,
        "default_colormap": DEFAULT_COLORMAP,
    }


@app.get("/api/v1/dsm/metadata")
async def dsm_metadata():
    """Return COG metadata: bounds, CRS, resolution, overviews, min/max elevation."""
    try:
        ds = dsm_source._get_rasterio_ds()
        bounds = ds.bounds            # BoundingBox(left, bottom, right, top) in native CRS
        crs_epsg = ds.crs.to_epsg()
        # Fallback: if to_epsg() returns None, try to extract from CRS authority
        if crs_epsg is None:
            crs_epsg = ds.crs.to_epsg(confidence_threshold=20)
        if crs_epsg is None:
            # Last resort: parse from WKT or use known default for UTM Zone 44N
            crs_epsg = 32644
        res_x, res_y = ds.res         # (pixel_width, pixel_height)
        w, h = ds.width, ds.height
        nodata = ds.nodata
        overviews = ds.overviews(1)    # overview factors for band 1

        # Convert UTM bounds → WGS84 lon/lat for the frontend map
        from pyproj import Transformer as T
        to_wgs = T.from_crs(f"EPSG:{crs_epsg}", "EPSG:4326", always_xy=True)
        lon_min, lat_min = to_wgs.transform(bounds.left, bounds.bottom)
        lon_max, lat_max = to_wgs.transform(bounds.right, bounds.top)

        # Approximate elevation range from lowest overview for fast stats
        try:
            if overviews:
                ov_factor = overviews[-1]
                out_h, out_w = max(1, h // ov_factor), max(1, w // ov_factor)
            else:
                out_h, out_w = min(h, 512), min(w, 512)
            sample = ds.read(1, out_shape=(out_h, out_w))
            if nodata is not None:
                valid = sample[sample != nodata]
            else:
                valid = sample[~np.isnan(sample.astype(float))]
            elev_min = float(np.nanmin(valid)) if len(valid) > 0 else 0.0
            elev_max = float(np.nanmax(valid)) if len(valid) > 0 else 100.0
        except Exception:
            elev_min, elev_max = 0.0, 100.0

        return {
            "crs_epsg": crs_epsg,
            "bounds_native": {
                "left": bounds.left, "bottom": bounds.bottom,
                "right": bounds.right, "top": bounds.top,
            },
            "bounds_wgs84": {
                "west": lon_min, "south": lat_min,
                "east": lon_max, "north": lat_max,
            },
            "center_wgs84": {
                "lon": (lon_min + lon_max) / 2,
                "lat": (lat_min + lat_max) / 2,
            },
            "resolution": {"x": res_x, "y": abs(res_y)},
            "size": {"width": w, "height": h},
            "nodata": nodata,
            "overviews": overviews,
            "cog_url": DSM_COG_URL,
            "elevation_range": {"min": elev_min, "max": elev_max},
        }
    except Exception as e:
        logger.exception("dsm_metadata failed")
        raise HTTPException(status_code=500, detail=str(e))


# ─── Point ───────────────────────────────────────────────────────

@app.post("/api/v1/measure/point")
async def measure_point(req: PointRequest):
    try:
        t0 = time.perf_counter()
        result = await engine.measure_point(req.lon, req.lat, req.source)
        resp = _sanitize(asdict(result))
        resp["_compute_time_ms"] = round((time.perf_counter() - t0) * 1000, 1)
        return JSONResponse(content=resp)
    except Exception as e:
        logger.exception("measure_point failed")
        raise HTTPException(status_code=500, detail=str(e))


# ─── Line Profile ───────────────────────────────────────────────

@app.post("/api/v1/measure/line")
async def measure_line(req: LineRequest):
    try:
        t0 = time.perf_counter()
        coords = [(c[0], c[1]) for c in req.coordinates]
        result = await engine.measure_line(
            coords, req.sample_interval, req.source
        )
        resp = asdict(result)
        # Profile DataFrame → list of dicts, NaN-safe
        resp["profile"] = _sanitize(
            result.profile.where(result.profile.notna(), None).to_dict(orient="records")
        )
        resp = _sanitize(resp)
        resp["_compute_time_ms"] = round((time.perf_counter() - t0) * 1000, 1)
        return JSONResponse(content=resp)
    except Exception as e:
        logger.exception("measure_line failed")
        raise HTTPException(status_code=500, detail=str(e))


# ─── Polygon ────────────────────────────────────────────────────

@app.post("/api/v1/measure/polygon")
async def measure_polygon(req: PolygonRequest):
    try:
        t0 = time.perf_counter()
        coords = [(c[0], c[1]) for c in req.coordinates]
        result = await engine.measure_polygon(
            coords, req.source, req.resolution
        )
        resp = _sanitize(asdict(result))
        resp["_compute_time_ms"] = round((time.perf_counter() - t0) * 1000, 1)
        return JSONResponse(content=resp)
    except Exception as e:
        logger.exception("measure_polygon failed")
        raise HTTPException(status_code=500, detail=str(e))


# ─── Volume ─────────────────────────────────────────────────────

@app.post("/api/v1/measure/volume")
async def measure_volume(req: VolumeRequest):
    try:
        t0 = time.perf_counter()
        coords = [(c[0], c[1]) for c in req.coordinates]
        result = await engine.measure_volume(
            coords, req.reference, req.custom_elevation,
            req.source, req.resolution
        )
        resp = _sanitize(asdict(result))
        resp["_compute_time_ms"] = round((time.perf_counter() - t0) * 1000, 1)
        return JSONResponse(content=resp)
    except Exception as e:
        logger.exception("measure_volume failed")
        raise HTTPException(status_code=500, detail=str(e))


# ─── Run ─────────────────────────────────────────────────────────

if __name__ == "__main__":
    uvicorn.run(app, host=SERVER_HOST, port=SERVER_PORT, log_level=LOG_LEVEL)
