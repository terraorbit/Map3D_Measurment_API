"""
TerraFusion Map3D — Measurement Engine
=======================================
DSM-based measurement tools for professional geospatial analysis.
Supports: Point, Line Profile, Polygon (Area/Perimeter 2D/3D), Volume (TIN/BestFit/Custom)

Dependencies:
    pip install numpy scipy rasterio shapely pyproj geopandas pandas pdal

Data Sources:
    - DSM COG via TiTiler (primary, fast)
    - Point Cloud via EPT/PDAL (high accuracy, 3D view)

Author: TerraFusion / TerraOrbit Mapping Pvt. Ltd.
"""

import numpy as np
import pandas as pd
from scipy.spatial import Delaunay, KDTree
from scipy.interpolate import LinearNDInterpolator
from shapely.geometry import Point, LineString, Polygon, mapping
from shapely.ops import transform
from pyproj import Transformer, CRS
from dataclasses import dataclass
from typing import List, Tuple, Optional, Literal
import json
import logging

logger = logging.getLogger(__name__)


# ╔══════════════════════════════════════════════════════════════════╗
# ║  1. COORDINATE SYSTEMS & PROJECTION UTILITIES                   ║
# ╚══════════════════════════════════════════════════════════════════╝

class CRSHelper:
    """
    Handle CRS transformations for accurate 2D/3D measurements.
    All measurements done in projected CRS (UTM) for metric accuracy.
    """

    def __init__(self, source_epsg: int = 4326):
        self.source_epsg = source_epsg
        self._transformers = {}

    def get_utm_epsg(self, lon: float, lat: float) -> int:
        """Auto-detect UTM zone from lon/lat."""
        zone_number = int((lon + 180) / 6) + 1
        if lat >= 0:
            return 32600 + zone_number  # North
        else:
            return 32700 + zone_number  # South

    def get_transformer(self, target_epsg: int) -> Transformer:
        """Cache and return transformer."""
        key = (self.source_epsg, target_epsg)
        if key not in self._transformers:
            self._transformers[key] = Transformer.from_crs(
                CRS.from_epsg(self.source_epsg),
                CRS.from_epsg(target_epsg),
                always_xy=True
            )
        return self._transformers[key]

    def to_utm(self, lon: float, lat: float) -> Tuple[float, float]:
        """Convert lon/lat → UTM easting/northing."""
        utm_epsg = self.get_utm_epsg(lon, lat)
        transformer = self.get_transformer(utm_epsg)
        return transformer.transform(lon, lat)

    def lonlat_to_utm_array(self, coords: np.ndarray) -> Tuple[np.ndarray, int]:
        """
        Convert Nx2 (lon, lat) array → Nx2 (easting, northing).
        Returns (utm_coords, utm_epsg).
        """
        centroid_lon = np.mean(coords[:, 0])
        centroid_lat = np.mean(coords[:, 1])
        utm_epsg = self.get_utm_epsg(centroid_lon, centroid_lat)
        transformer = self.get_transformer(utm_epsg)

        eastings, northings = transformer.transform(coords[:, 0], coords[:, 1])
        return np.column_stack([eastings, northings]), utm_epsg

    def project_shapely(self, geom, target_epsg: int):
        """Project a Shapely geometry to target CRS."""
        transformer = self.get_transformer(target_epsg)
        return transform(transformer.transform, geom)


crs_helper = CRSHelper(source_epsg=4326)


# ╔══════════════════════════════════════════════════════════════════╗
# ║  2. DSM DATA ACCESS LAYER                                       ║
# ╚══════════════════════════════════════════════════════════════════╝

class DSMDataSource:
    """
    Abstraction over DSM data access.
    Reads DSM via rasterio (local files or remote COGs via /vsicurl/).

    ASSUMPTION: All raster data is in UTM (projected CRS).
    All query methods accept UTM easting/northing directly.

    Performance notes for remote COGs:
    - Dataset handle is cached (avoids repeated HTTP handshakes)
    - Point queries use windowed reads (fetches only the needed pixel tile)
    - Batch queries read a single bounding-box window for all points
    """

    def __init__(self, local_path: str = None):
        self.local_path = local_path
        self._rasterio_ds = None        # cached dataset handle
        self._rasterio_nodata = None

    def _get_rasterio_ds(self):
        """Return a cached rasterio dataset (works for local & /vsicurl/ remote COGs)."""
        if self._rasterio_ds is None:
            import rasterio
            path = self.local_path
            # Transparently support HTTPS URLs via GDAL vsicurl
            if path and path.startswith(("http://", "https://")):
                path = f"/vsicurl/{path}"
            self._rasterio_ds = rasterio.open(path)
            self._rasterio_nodata = self._rasterio_ds.nodata
        return self._rasterio_ds

    async def get_point_elevation(self, x: float, y: float) -> float:
        """
        Query single point elevation from DSM.
        x, y are in the raster's native CRS (UTM easting/northing).
        """
        if self.local_path:
            return self._query_rasterio_point(x, y)
        raise ValueError("No DSM source configured")

    def _query_rasterio_point(self, x: float, y: float) -> float:
        """
        Single-pixel windowed read from COG.
        x, y are in the raster's native CRS (UTM easting/northing).
        For a remote COG this fetches only the one internal tile.
        """
        from rasterio.windows import Window
        src = self._get_rasterio_ds()
        row, col = src.index(x, y)
        window = Window(col, row, 1, 1)
        value = src.read(1, window=window)
        val = float(value[0, 0])
        if src.nodata is not None and val == src.nodata:
            return float('nan')
        return val

    def query_rasterio_points_batch(
        self,
        xs: np.ndarray,
        ys: np.ndarray
    ) -> np.ndarray:
        """
        Tile-aware batch elevation query.
        xs, ys are in the raster's native CRS (UTM easting/northing).

        Algorithm:
        1. Convert each point to pixel row/col
        2. Compute which internal COG tile each point falls in
        3. Group points by tile
        4. Read each unique tile once (one HTTP range-request per tile)
        5. Sample all points within that tile from the in-memory array

        This avoids reading a huge bounding-box window when points are
        spread across a diagonal line — only the tiles actually needed
        are fetched.
        """
        from rasterio.windows import Window
        src = self._get_rasterio_ds()

        xs = np.asarray(xs, dtype=float)
        ys = np.asarray(ys, dtype=float)

        if len(xs) == 0:
            return np.array([], dtype=float)

        nodata = src.nodata  # -9999 for this COG
        block_h, block_w = src.block_shapes[0]  # (512, 512)
        raster_h, raster_w = src.shape           # (rows, cols)

        # ── Convert all points to pixel coordinates ──
        inv_transform = ~src.transform
        rows_f = np.empty(len(xs), dtype=float)
        cols_f = np.empty(len(xs), dtype=float)
        for i in range(len(xs)):
            c, r = inv_transform * (xs[i], ys[i])
            rows_f[i] = r
            cols_f[i] = c

        pixel_rows = np.round(rows_f).astype(int)
        pixel_cols = np.round(cols_f).astype(int)

        # ── Determine tile indices for each point ──
        tile_rows = pixel_rows // block_h
        tile_cols = pixel_cols // block_w

        # ── Group point indices by tile ──
        tile_map = {}  # (tile_row, tile_col) -> [point_indices]
        for i in range(len(xs)):
            pr, pc = pixel_rows[i], pixel_cols[i]
            # Out-of-bounds check
            if pr < 0 or pr >= raster_h or pc < 0 or pc >= raster_w:
                continue
            key = (tile_rows[i], tile_cols[i])
            if key not in tile_map:
                tile_map[key] = []
            tile_map[key].append(i)

        # ── Read each tile once and sample points ──
        elevations = np.full(len(xs), np.nan, dtype=float)
        tile_cache = {}  # cache in case tiles overlap with buffer

        for (tr, tc), indices in tile_map.items():
            # Tile pixel origin
            row_off = tr * block_h
            col_off = tc * block_w
            # Clamp tile size at raster edge
            height = min(block_h, raster_h - row_off)
            width = min(block_w, raster_w - col_off)

            if height <= 0 or width <= 0:
                continue

            # Read this one tile
            window = Window(col_off, row_off, width, height)
            if (tr, tc) not in tile_cache:
                tile_cache[(tr, tc)] = src.read(1, window=window)
            tile_data = tile_cache[(tr, tc)]

            # Sample each point in this tile
            for i in indices:
                lr = pixel_rows[i] - row_off  # local row within tile
                lc = pixel_cols[i] - col_off  # local col within tile
                if 0 <= lr < tile_data.shape[0] and 0 <= lc < tile_data.shape[1]:
                    val = float(tile_data[lr, lc])
                    if nodata is not None and val == nodata:
                        elevations[i] = np.nan
                    else:
                        elevations[i] = val

        return elevations

    def _read_rasterio_window(self, bbox, resolution):
        """Read rasterio window (uses cached dataset handle)."""
        from rasterio.windows import from_bounds
        src = self._get_rasterio_ds()
        window = from_bounds(*bbox, transform=src.transform)
        data = src.read(1, window=window)
        win_transform = src.window_transform(window)
        meta = {
            "transform": win_transform,
            "crs": src.crs,
            "resolution": src.res,
            "nodata": src.nodata,
            "bounds": bbox
        }
        return data, meta

    def read_polygon_overview(
        self,
        polygon_utm,
        target_resolution: float = 0.5
    ) -> dict:
        """
        Read DSM inside polygon at optimal overview level.

        Algorithm (Pix4D-style):
        1. Pick the COG overview level closest to target_resolution
        2. Read the bounding-box window at that overview (single HTTP read)
        3. Build polygon mask via rasterio.features.geometry_mask
        4. Return grid data + valid mask + coordinates

        Returns dict with:
            elev_grid   — 2D array (overview res)
            valid_mask  — boolean mask (inside polygon & not nodata)
            eastings    — 1D array of easting coords for valid pixels
            northings   — 1D array of northing coords for valid pixels
            elevations  — 1D array of valid elevations
            pixel_area  — area of each pixel (m²)
            effective_res — actual resolution used (m)
            bounds      — (minx, miny, maxx, maxy)
            out_shape   — (rows, cols)
        """
        from rasterio.windows import from_bounds
        from rasterio.transform import from_bounds as tf_from_bounds
        from rasterio.features import geometry_mask
        from shapely.geometry import mapping

        src = self._get_rasterio_ds()
        nodata = src.nodata
        native_res = src.res[0]

        # Pick optimal overview level
        overviews = src.overviews(1) or []
        overview_level = 1
        for ov in sorted(overviews):
            if native_res * ov <= target_resolution * 1.2:
                overview_level = ov
        effective_res = native_res * overview_level

        bounds = polygon_utm.bounds  # (minx, miny, maxx, maxy)

        # Window in native pixel coords → downsample to overview
        window = from_bounds(*bounds, transform=src.transform)
        out_h = max(int(window.height / overview_level), 1)
        out_w = max(int(window.width / overview_level), 1)

        # Single read at overview resolution (GDAL uses internal overviews)
        data = src.read(1, window=window, out_shape=(out_h, out_w))

        # Transform for the downsampled grid
        out_transform = tf_from_bounds(
            bounds[0], bounds[1], bounds[2], bounds[3], out_w, out_h
        )

        # Polygon mask
        mask = geometry_mask(
            [mapping(polygon_utm)],
            out_shape=(out_h, out_w),
            transform=out_transform,
            invert=True
        )

        # Combined valid mask: inside polygon & not nodata
        valid = mask & (data != nodata) if nodata is not None else mask

        # Pixel coordinates for valid cells
        rows, cols = np.where(valid)
        px_e = bounds[0] + (cols + 0.5) * (bounds[2] - bounds[0]) / out_w
        px_n = bounds[3] - (rows + 0.5) * (bounds[3] - bounds[1]) / out_h
        elevations = data[valid].astype(np.float64)

        return {
            "elev_grid": data,
            "valid_mask": valid,
            "eastings": px_e,
            "northings": px_n,
            "elevations": elevations,
            "pixel_area": effective_res * effective_res,
            "effective_res": effective_res,
            "bounds": bounds,
            "out_shape": (out_h, out_w),
            "out_transform": out_transform,
        }

    def _sample_rasterio_polygon(self, polygon, resolution) -> pd.DataFrame:
        """
        Sample all DSM pixels within polygon.
        Returns DataFrame: easting, northing, elevation
        """
        import rasterio
        from rasterio.mask import mask as rio_mask

        src = self._get_rasterio_ds()
        # Mask DSM with polygon
        out_image, out_transform = rio_mask(
            src, [mapping(polygon)], crop=True, nodata=src.nodata
        )
        elev = out_image[0]

        # Generate coordinates for each valid pixel
        nodata = src.nodata if src.nodata is not None else -9999
        rows, cols = np.where(elev != nodata)
        if len(rows) == 0:
            return pd.DataFrame(columns=["easting", "northing", "elevation"])

        xs, ys = rasterio.transform.xy(out_transform, rows, cols)

        df = pd.DataFrame({
            "easting": np.array(xs),
            "northing": np.array(ys),
            "elevation": elev[rows, cols].astype(float)
        })

        return df


# ╔══════════════════════════════════════════════════════════════════╗
# ║  3. POINT CLOUD DATA SOURCE (EPT/PDAL)                          ║
# ╚══════════════════════════════════════════════════════════════════╝

class PointCloudDataSource:
    """
    Query point cloud via PDAL for high-accuracy measurements.
    Supports EPT (Entwine Point Tiles) and COPC formats.
    """

    def __init__(self, ept_url: str = None, copc_path: str = None):
        self.ept_url = ept_url
        self.copc_path = copc_path

    @property
    def reader_config(self) -> dict:
        if self.ept_url:
            return {"type": "readers.ept", "filename": self.ept_url}
        elif self.copc_path:
            return {"type": "readers.copc", "filename": self.copc_path}
        raise ValueError("No point cloud source configured")

    def query_points_in_bounds(
        self,
        bounds: Tuple[float, float, float, float],
        classification: List[int] = None
    ) -> pd.DataFrame:
        """
        Query points within 2D bounding box.
        Returns DataFrame: X (easting), Y (northing), Z (elevation),
                          Classification, Intensity, ReturnNumber
        """
        import pdal

        minx, miny, maxx, maxy = bounds
        pipeline_stages = [
            {
                **self.reader_config,
                "bounds": f"([{minx},{maxx}],[{miny},{maxy}])"
            }
        ]

        if classification:
            cls_expr = " || ".join(
                [f"Classification == {c}" for c in classification]
            )
            pipeline_stages.append({
                "type": "filters.expression",
                "expression": cls_expr
            })

        pipeline = pdal.Pipeline(json.dumps({"pipeline": pipeline_stages}))
        pipeline.execute()
        arrays = pipeline.arrays[0]

        return pd.DataFrame({
            "X": arrays["X"],
            "Y": arrays["Y"],
            "Z": arrays["Z"],
            "classification": arrays.get("Classification", np.zeros(len(arrays["X"]))),
            "intensity": arrays.get("Intensity", np.zeros(len(arrays["X"]))),
        })

    def query_points_in_polygon(
        self,
        polygon_wkt: str,
        bounds: Tuple[float, float, float, float] = None
    ) -> pd.DataFrame:
        """Query points within arbitrary polygon."""
        import pdal

        pipeline_stages = [self.reader_config]

        if bounds:
            minx, miny, maxx, maxy = bounds
            pipeline_stages[0]["bounds"] = f"([{minx},{maxx}],[{miny},{maxy}])"

        pipeline_stages.append({
            "type": "filters.crop",
            "polygon": polygon_wkt
        })

        pipeline = pdal.Pipeline(json.dumps({"pipeline": pipeline_stages}))
        pipeline.execute()
        arrays = pipeline.arrays[0]

        return pd.DataFrame({
            "X": arrays["X"],
            "Y": arrays["Y"],
            "Z": arrays["Z"],
        })

    def query_nearest_point(
        self,
        easting: float, northing: float,
        search_radius: float = 1.0
    ) -> Optional[dict]:
        """
        Find nearest point cloud point to given coordinate.
        Uses KDTree for efficient nearest-neighbor search.
        """
        bounds = (
            easting - search_radius, northing - search_radius,
            easting + search_radius, northing + search_radius
        )
        df = self.query_points_in_bounds(bounds)

        if df.empty:
            return None

        # Build KDTree for fast nearest neighbor
        tree = KDTree(df[["X", "Y"]].values)
        dist, idx = tree.query([easting, northing], k=1)

        row = df.iloc[idx]
        return {
            "easting": float(row["X"]),
            "northing": float(row["Y"]),
            "elevation": float(row["Z"]),
            "distance_to_query": float(dist),
            "source": "point_cloud"
        }


# ╔══════════════════════════════════════════════════════════════════╗
# ║  4. RESULT DATA CLASSES                                          ║
# ╚══════════════════════════════════════════════════════════════════╝

@dataclass
class PointMeasurement:
    easting: float
    northing: float
    elevation: float
    longitude: float
    latitude: float
    utm_zone: str
    source: str  # "dsm_cog" or "point_cloud"
    source_resolution: Optional[float] = None
    nearest_point_distance: Optional[float] = None  # if from PC


@dataclass
class LineMeasurement:
    length_2d: float          # horizontal distance (m)
    length_3d: float          # slope distance (m)
    slope_percent: float      # overall slope %
    slope_degrees: float      # overall slope degrees
    start_elevation: float
    end_elevation: float
    min_elevation: float
    max_elevation: float
    avg_elevation: float
    elevation_gain: float     # total ascent
    elevation_loss: float     # total descent
    delta_elevation: float    # end - start
    vertex_count: int
    profile: pd.DataFrame     # chainage, elevation, easting, northing


@dataclass
class PolygonMeasurement:
    perimeter_2d: float       # horizontal perimeter (m)
    perimeter_3d: float       # slope perimeter (m)
    area_2d: float            # planimetric area (m²)
    area_3d: float            # TIN surface area (m²)
    min_elevation: float
    max_elevation: float
    avg_elevation: float
    std_elevation: float
    vertex_count: int
    centroid_easting: float
    centroid_northing: float
    tin_triangles: int        # number of TIN faces used


@dataclass
class VolumeMeasurement:
    cut_volume: float         # m³ (above reference)
    fill_volume: float        # m³ (below reference)
    net_volume: float         # cut - fill (m³)
    reference_method: str     # "tin", "bestfit", "custom", "min", "max", "avg"
    reference_elevation: float  # the base plane elevation (or description)
    area_2d: float            # planimetric footprint (m²)
    area_3d: float            # surface area (m²)
    min_elevation: float
    max_elevation: float
    avg_elevation: float
    grid_points: int          # points used in calculation
    tin_triangles: int
    bestfit_plane: Optional[dict] = None  # {a, b, c, d} for ax+by+cz+d=0
    cut_area: float = 0.0    # area where cut occurs (m²)
    fill_area: float = 0.0   # area where fill occurs (m²)


# ╔══════════════════════════════════════════════════════════════════╗
# ║  5. MEASUREMENT ENGINE — CORE ALGORITHMS                        ║
# ╚══════════════════════════════════════════════════════════════════╝

class MeasurementEngine:
    """
    Core measurement computation engine.
    All calculations done in projected coordinates (UTM meters).

    Algorithm choices:
    ─────────────────
    • KDTree (scipy)     → Nearest-neighbor point cloud queries
    • Delaunay TIN       → 3D surface area, TIN-based volume
    • LinearNDInterp     → Elevation interpolation for line profiles
    • Least-squares      → Best-fit plane for volume reference
    • Shapely + PyProj   → 2D area/perimeter in projected CRS
    """

    def __init__(
        self,
        dsm_source: DSMDataSource = None,
        pc_source: PointCloudDataSource = None
    ):
        self.dsm = dsm_source
        self.pc = pc_source

    # ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
    #  5A. POINT MEASUREMENT
    # ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━

    async def measure_point(
        self,
        lon: float, lat: float,
        source: Literal["dsm", "point_cloud"] = "dsm"
    ) -> PointMeasurement:
        """
        Measure elevation at a single point.

        2D mode: query DSM COG via TiTiler
        3D mode: query point cloud, find nearest point via KDTree
        """
        easting, northing = crs_helper.to_utm(lon, lat)
        utm_epsg = crs_helper.get_utm_epsg(lon, lat)
        utm_zone = f"{int((lon + 180) / 6) + 1}{'N' if lat >= 0 else 'S'}"

        if source == "point_cloud" and self.pc:
            result = self.pc.query_nearest_point(easting, northing)
            if result is None:
                raise ValueError(f"No point cloud data near ({easting}, {northing})")
            return PointMeasurement(
                easting=result["easting"],
                northing=result["northing"],
                elevation=result["elevation"],
                longitude=lon,
                latitude=lat,
                utm_zone=utm_zone,
                source="point_cloud",
                nearest_point_distance=result["distance_to_query"]
            )
        else:
            # DSM is in UTM — query directly with easting/northing
            elevation = await self.dsm.get_point_elevation(easting, northing)
            return PointMeasurement(
                easting=easting,
                northing=northing,
                elevation=elevation,
                longitude=lon,
                latitude=lat,
                utm_zone=utm_zone,
                source="dsm_cog"
            )

    # ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
    #  5B. LINE PROFILE MEASUREMENT
    # ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━

    async def measure_line(
        self,
        coordinates: List[Tuple[float, float]],
        sample_interval: float = 1.0,
        source: Literal["dsm", "point_cloud"] = "dsm"
    ) -> LineMeasurement:
        """
        Measure line profile with chainage-based elevation sampling.

        Algorithm:
        1. Project vertices to UTM
        2. Create LineString, sample at regular intervals
        3. Query elevation at each sample point
        4. Compute: 2D/3D distance, slope, profile, min/max/avg

        Parameters:
            coordinates: List of (lon, lat) tuples
            sample_interval: Distance between samples in meters
            source: "dsm" or "point_cloud"

        Returns:
            LineMeasurement with full profile DataFrame:
            columns = [chainage, easting, northing, elevation,
                       segment_dist_2d, segment_dist_3d,
                       cumulative_dist_2d, cumulative_dist_3d,
                       slope_percent, slope_degrees]
        """
        # ── Step 1: Project to UTM ──
        coords_arr = np.array(coordinates)
        utm_coords, utm_epsg = crs_helper.lonlat_to_utm_array(coords_arr)

        # ── Step 2: Build LineString and sample ──
        line_utm = LineString(utm_coords)
        total_length_2d = line_utm.length

        # Sample points at regular intervals
        num_samples = max(int(total_length_2d / sample_interval), 2)
        chainages = np.linspace(0, total_length_2d, num_samples)

        sample_points = []
        for ch in chainages:
            pt = line_utm.interpolate(ch)
            sample_points.append((pt.x, pt.y, ch))

        sample_df = pd.DataFrame(
            sample_points, columns=["easting", "northing", "chainage"]
        )

        # ── Step 3: Query elevations ──
        if source == "point_cloud" and self.pc:
            elevations = self._query_pc_elevations_kdtree(
                sample_df["easting"].values,
                sample_df["northing"].values
            )
        else:
            elevations = await self._query_dsm_elevations(
                sample_df["easting"].values,
                sample_df["northing"].values,
                utm_epsg
            )

        sample_df["elevation"] = elevations

        # ── Step 4: Compute metrics (NaN-safe) ──
        # Segment distances
        de = np.diff(sample_df["easting"].values)
        dn = np.diff(sample_df["northing"].values)
        dz = np.diff(sample_df["elevation"].values)

        seg_2d = np.sqrt(de**2 + dn**2)
        seg_3d = np.sqrt(de**2 + dn**2 + dz**2)

        # Cumulative
        cum_2d = np.concatenate([[0], np.cumsum(seg_2d)])
        cum_3d = np.concatenate([[0], np.nancumsum(seg_3d)])

        # Slope per segment
        with np.errstate(divide='ignore', invalid='ignore'):
            slope_pct = np.where(seg_2d > 0, (dz / seg_2d) * 100, 0)
            slope_deg = np.degrees(np.arctan2(np.abs(dz), seg_2d))

        sample_df["segment_dist_2d"] = np.concatenate([[0], seg_2d])
        sample_df["segment_dist_3d"] = np.concatenate([[0], seg_3d])
        sample_df["cumulative_dist_2d"] = cum_2d
        sample_df["cumulative_dist_3d"] = cum_3d
        sample_df["slope_percent"] = np.concatenate([[0], slope_pct])
        sample_df["slope_degrees"] = np.concatenate([[0], slope_deg])

        # Elevation stats — use nan-safe functions
        elev = sample_df["elevation"].values
        valid_dz = dz[~np.isnan(dz)]
        gains = valid_dz[valid_dz > 0]
        losses = valid_dz[valid_dz < 0]

        # Overall slope
        overall_slope_pct = 0.0
        overall_slope_deg = 0.0
        start_elev = float(elev[0]) if not np.isnan(elev[0]) else 0.0
        end_elev = float(elev[-1]) if not np.isnan(elev[-1]) else 0.0
        if total_length_2d > 0 and not (np.isnan(elev[0]) or np.isnan(elev[-1])):
            overall_slope_pct = ((elev[-1] - elev[0]) / total_length_2d) * 100
            overall_slope_deg = np.degrees(np.arctan2(
                abs(elev[-1] - elev[0]), total_length_2d
            ))

        return LineMeasurement(
            length_2d=total_length_2d,
            length_3d=float(cum_3d[-1]) if not np.isnan(cum_3d[-1]) else float(cum_2d[-1]),
            slope_percent=float(overall_slope_pct),
            slope_degrees=float(overall_slope_deg),
            start_elevation=start_elev,
            end_elevation=end_elev,
            min_elevation=float(np.nanmin(elev)) if np.any(~np.isnan(elev)) else 0.0,
            max_elevation=float(np.nanmax(elev)) if np.any(~np.isnan(elev)) else 0.0,
            avg_elevation=float(np.nanmean(elev)) if np.any(~np.isnan(elev)) else 0.0,
            elevation_gain=float(np.sum(gains)) if len(gains) > 0 else 0.0,
            elevation_loss=float(np.abs(np.sum(losses))) if len(losses) > 0 else 0.0,
            delta_elevation=end_elev - start_elev,
            vertex_count=len(coordinates),
            profile=sample_df
        )

    # ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
    #  5C. POLYGON MEASUREMENT (Perimeter, Area 2D/3D)
    # ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━

    async def measure_polygon(
        self,
        coordinates: List[Tuple[float, float]],
        source: Literal["dsm", "point_cloud"] = "dsm",
        resolution: float = 0.5
    ) -> PolygonMeasurement:
        """
        Measure polygon: 2D/3D perimeter, 2D/3D area.

        Optimized algorithm (raster-grid based):
        ─────────────────────────────────────────
        1. Read DSM overview window covering polygon (single COG read)
        2. Mask with polygon boundary
        3. 3D surface area via gradient method:
           For each pixel: dA_3d = sqrt(1 + (dz/dx)² + (dz/dy)²) × pixel_area
        4. 3D perimeter: sample vertex elevations from overview data

        Parameters:
            coordinates: List of (lon, lat) polygon vertices (auto-closed)
            resolution: Target sampling resolution in meters
        """
        # ── Project to UTM ──
        coords_arr = np.array(coordinates)
        utm_coords, utm_epsg = crs_helper.lonlat_to_utm_array(coords_arr)

        if not np.array_equal(utm_coords[0], utm_coords[-1]):
            utm_coords = np.vstack([utm_coords, utm_coords[0]])

        polygon_utm = Polygon(utm_coords)

        # ── 2D Measurements (Shapely) ──
        area_2d = polygon_utm.area
        perimeter_2d = polygon_utm.length
        centroid = polygon_utm.centroid

        if source == "point_cloud" and self.pc:
            # Point cloud path: keep existing approach
            vertex_elevs = self._query_pc_elevations_kdtree(
                utm_coords[:, 0], utm_coords[:, 1]
            )
            interior_points = self._sample_polygon_grid(polygon_utm, resolution)
            interior_elevs = self._query_pc_elevations_kdtree(
                interior_points[:, 0], interior_points[:, 1]
            )
            all_z = np.concatenate([vertex_elevs[:-1], interior_elevs])
            valid = ~np.isnan(all_z) & (all_z > -9999)
            all_z = all_z[valid]

            perimeter_3d = 0.0
            for i in range(len(utm_coords) - 1):
                de = utm_coords[i + 1, 0] - utm_coords[i, 0]
                dn = utm_coords[i + 1, 1] - utm_coords[i, 1]
                dz = vertex_elevs[i + 1] - vertex_elevs[i]
                perimeter_3d += np.sqrt(de**2 + dn**2 + dz**2)

            area_3d, num_triangles = self._compute_tin_surface_area(
                np.concatenate([utm_coords[:-1, 0], interior_points[:, 0]])[valid],
                np.concatenate([utm_coords[:-1, 1], interior_points[:, 1]])[valid],
                all_z, polygon_utm
            )
        else:
            # ── DSM raster path: optimized overview read ──
            grid = self.dsm.read_polygon_overview(polygon_utm, resolution)
            elev = grid["elevations"]
            eff_res = grid["effective_res"]

            # 3D surface area via gradient
            elev_grid = np.where(grid["valid_mask"],
                                 grid["elev_grid"].astype(np.float64), np.nan)
            dy, dx = np.gradient(elev_grid, eff_res)
            cell_area_3d = np.sqrt(1 + dx**2 + dy**2) * grid["pixel_area"]
            area_3d = float(np.nansum(cell_area_3d[grid["valid_mask"]]))
            num_triangles = int(np.sum(grid["valid_mask"]) * 2)  # ~2 tri per pixel

            all_z = elev

            # Vertex elevations (sample from overview data)
            src = self.dsm._get_rasterio_ds()
            inv_tfm = ~grid["out_transform"]
            vertex_elevs = np.full(len(utm_coords), np.nan)
            oh, ow = grid["out_shape"]
            for i, (ex, ny) in enumerate(utm_coords):
                c, r = inv_tfm * (ex, ny)
                r, c = int(round(r)), int(round(c))
                if 0 <= r < oh and 0 <= c < ow:
                    val = float(grid["elev_grid"][r, c])
                    nodata = src.nodata
                    vertex_elevs[i] = val if (nodata is None or val != nodata) else np.nan

            # 3D perimeter
            perimeter_3d = 0.0
            for i in range(len(utm_coords) - 1):
                de = utm_coords[i + 1, 0] - utm_coords[i, 0]
                dn = utm_coords[i + 1, 1] - utm_coords[i, 1]
                dz = vertex_elevs[i + 1] - vertex_elevs[i]
                if np.isnan(dz):
                    dz = 0.0
                perimeter_3d += np.sqrt(de**2 + dn**2 + dz**2)

        return PolygonMeasurement(
            perimeter_2d=perimeter_2d,
            perimeter_3d=perimeter_3d,
            area_2d=area_2d,
            area_3d=area_3d,
            min_elevation=float(np.nanmin(all_z)) if len(all_z) > 0 else 0.0,
            max_elevation=float(np.nanmax(all_z)) if len(all_z) > 0 else 0.0,
            avg_elevation=float(np.nanmean(all_z)) if len(all_z) > 0 else 0.0,
            std_elevation=float(np.nanstd(all_z)) if len(all_z) > 0 else 0.0,
            vertex_count=len(coordinates),
            centroid_easting=centroid.x,
            centroid_northing=centroid.y,
            tin_triangles=num_triangles
        )

    # ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
    #  5D. VOLUME MEASUREMENT (Cut / Fill / Net)
    # ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━

    async def measure_volume(
        self,
        coordinates: List[Tuple[float, float]],
        reference: Literal["tin", "bestfit", "custom", "min", "max", "avg"] = "tin",
        custom_elevation: float = None,
        source: Literal["dsm", "point_cloud"] = "dsm",
        resolution: float = 0.5
    ) -> VolumeMeasurement:
        """
        Compute cut/fill volumes within polygon.

        Optimized algorithm (Pix4D-style raster-grid):
        ───────────────────────────────────────────────
        1. Read DSM at overview level matching resolution (single COG read)
        2. Mask with polygon → get all valid pixels + elevations
        3. Compute reference surface (vectorized):
           - scalar (min/max/avg/custom): broadcast
           - bestfit: least-squares plane on boundary vertices
           - tin: LinearNDInterpolator from boundary vertices
        4. Volume = Σ (elevation - reference) × pixel_area  (vectorized)
        5. 3D surface area via gradient: sqrt(1 + dz/dx² + dz/dy²) × pixel_area

        No Delaunay triangulation of the grid. No per-point queries.
        """
        # ── Step 1: Project & build polygon ──
        coords_arr = np.array(coordinates)
        utm_coords, utm_epsg = crs_helper.lonlat_to_utm_array(coords_arr)

        if not np.array_equal(utm_coords[0], utm_coords[-1]):
            utm_coords = np.vstack([utm_coords, utm_coords[0]])

        polygon_utm = Polygon(utm_coords)

        if source == "point_cloud" and self.pc:
            # Point cloud path: keep existing TIN-based approach
            return await self._measure_volume_pointcloud(
                utm_coords, utm_epsg, polygon_utm, coordinates,
                reference, custom_elevation, resolution
            )

        # ── Step 2: Read DSM at overview resolution (single read) ──
        grid = self.dsm.read_polygon_overview(polygon_utm, resolution)
        elev = grid["elevations"]
        px_e = grid["eastings"]
        px_n = grid["northings"]
        pixel_area = grid["pixel_area"]
        eff_res = grid["effective_res"]

        if len(elev) == 0:
            raise ValueError("No valid DSM data inside polygon")

        # ── Step 3: Boundary vertex elevations (from overview data) ──
        boundary_pts = utm_coords[:-1]
        inv_tfm = ~grid["out_transform"]
        oh, ow = grid["out_shape"]
        nodata = self.dsm._get_rasterio_ds().nodata

        boundary_elevs = np.full(len(boundary_pts), np.nan)
        for i, (ex, ny) in enumerate(boundary_pts):
            c, r = inv_tfm * (ex, ny)
            r, c = int(round(r)), int(round(c))
            if 0 <= r < oh and 0 <= c < ow:
                val = float(grid["elev_grid"][r, c])
                boundary_elevs[i] = val if (nodata is None or val != nodata) else np.nan

        # Fill any NaN boundary elevations with nearest valid
        nan_bnd = np.isnan(boundary_elevs)
        if np.any(nan_bnd) and not np.all(nan_bnd):
            from scipy.interpolate import NearestNDInterpolator
            nn = NearestNDInterpolator(boundary_pts[~nan_bnd], boundary_elevs[~nan_bnd])
            boundary_elevs[nan_bnd] = nn(boundary_pts[nan_bnd])

        # ── Step 4: Compute reference surface (vectorized) ──
        bestfit_params = None
        min_z = float(np.min(elev))
        max_z = float(np.max(elev))
        avg_z = float(np.mean(elev))

        if reference == "min":
            ref_vals = np.full_like(elev, min_z)
            ref_scalar = min_z
        elif reference == "max":
            ref_vals = np.full_like(elev, max_z)
            ref_scalar = max_z
        elif reference == "avg":
            ref_vals = np.full_like(elev, avg_z)
            ref_scalar = avg_z
        elif reference == "custom":
            if custom_elevation is None:
                raise ValueError("custom_elevation required")
            ref_vals = np.full_like(elev, custom_elevation)
            ref_scalar = custom_elevation
        elif reference == "bestfit":
            # Least-squares plane: z = a*E + b*N + c
            valid_bnd = ~np.isnan(boundary_elevs)
            A = np.column_stack([
                boundary_pts[valid_bnd, 0],
                boundary_pts[valid_bnd, 1],
                np.ones(np.sum(valid_bnd))
            ])
            coeffs, _, _, _ = np.linalg.lstsq(A, boundary_elevs[valid_bnd], rcond=None)
            a, b, c = coeffs
            ref_vals = a * px_e + b * px_n + c
            ref_scalar = float(np.mean(ref_vals))
            bestfit_params = {
                "a": float(a), "b": float(b), "c": float(c),
                "equation": f"z = {a:.6f}*E + {b:.6f}*N + {c:.4f}",
                "slope_ew_pct": float(a * 100),
                "slope_ns_pct": float(b * 100),
            }
        elif reference == "tin":
            # TIN interpolation from boundary vertices
            valid_bnd = ~np.isnan(boundary_elevs)
            if np.sum(valid_bnd) < 3:
                ref_vals = np.full_like(elev, avg_z)
                ref_scalar = avg_z
            else:
                interp = LinearNDInterpolator(
                    boundary_pts[valid_bnd], boundary_elevs[valid_bnd]
                )
                ref_vals = interp(px_e, px_n)
                # Fill NaN (concave polygon areas outside convex hull)
                nan_ref = np.isnan(ref_vals)
                if np.any(nan_ref):
                    nn = NearestNDInterpolator(
                        boundary_pts[valid_bnd], boundary_elevs[valid_bnd]
                    )
                    ref_vals[nan_ref] = nn(px_e[nan_ref], px_n[nan_ref])
                ref_scalar = float(np.mean(ref_vals))
        else:
            raise ValueError(f"Unknown reference method: {reference}")

        # ── Step 5: Vectorized cut/fill volume ──
        diff = elev - ref_vals
        cut_mask = diff > 0
        fill_mask = diff < 0

        cut_vol = float(np.sum(diff[cut_mask]) * pixel_area)
        fill_vol = float(np.abs(np.sum(diff[fill_mask])) * pixel_area)
        cut_area = float(np.sum(cut_mask) * pixel_area)
        fill_area = float(np.sum(fill_mask) * pixel_area)

        # ── Step 6: 3D surface area via gradient ──
        elev_grid = np.where(grid["valid_mask"],
                             grid["elev_grid"].astype(np.float64), np.nan)
        dy, dx = np.gradient(elev_grid, eff_res)
        cell_area_3d = np.sqrt(1 + dx**2 + dy**2) * pixel_area
        area_3d = float(np.nansum(cell_area_3d[grid["valid_mask"]]))

        return VolumeMeasurement(
            cut_volume=cut_vol,
            fill_volume=fill_vol,
            net_volume=cut_vol - fill_vol,
            reference_method=reference,
            reference_elevation=ref_scalar,
            area_2d=polygon_utm.area,
            area_3d=area_3d,
            min_elevation=min_z,
            max_elevation=max_z,
            avg_elevation=avg_z,
            grid_points=len(elev),
            tin_triangles=int(np.sum(grid["valid_mask"]) * 2),
            bestfit_plane=bestfit_params,
            cut_area=cut_area,
            fill_area=fill_area
        )

    async def _measure_volume_pointcloud(
        self,
        utm_coords, utm_epsg, polygon_utm, coordinates,
        reference, custom_elevation, resolution
    ):
        """Fallback volume computation for point cloud source (existing TIN approach)."""
        interior_pts = self._sample_polygon_grid(polygon_utm, resolution)
        vertex_elevs = self._query_pc_elevations_kdtree(
            utm_coords[:, 0], utm_coords[:, 1]
        )
        interior_elevs = self._query_pc_elevations_kdtree(
            interior_pts[:, 0], interior_pts[:, 1]
        )

        all_e = np.concatenate([utm_coords[:-1, 0], interior_pts[:, 0]])
        all_n = np.concatenate([utm_coords[:-1, 1], interior_pts[:, 1]])
        all_z = np.concatenate([vertex_elevs[:-1], interior_elevs])

        valid = ~np.isnan(all_z) & (all_z > -9999)
        all_e, all_n, all_z = all_e[valid], all_n[valid], all_z[valid]

        points_3d = np.column_stack([all_e, all_n, all_z])

        ref_z_per_point, ref_elev_scalar, bestfit_plane = (
            self._compute_reference_surface(
                all_e, all_n, all_z,
                utm_coords[:-1], vertex_elevs[:-1],
                reference, custom_elevation
            )
        )

        points_2d = np.column_stack([all_e, all_n])
        if len(points_2d) < 3:
            raise ValueError("Insufficient points for triangulation")

        tri = Delaunay(points_2d)
        cut_vol = fill_vol = area_3d_total = cut_area = fill_area = 0.0

        for simplex in tri.simplices:
            i0, i1, i2 = simplex
            p0, p1, p2 = points_3d[i0], points_3d[i1], points_3d[i2]
            cx = (p0[0] + p1[0] + p2[0]) / 3
            cy = (p0[1] + p1[1] + p2[1]) / 3
            if not polygon_utm.contains(Point(cx, cy)):
                continue
            area_2d_tri = 0.5 * abs(
                (p1[0]-p0[0])*(p2[1]-p0[1]) - (p2[0]-p0[0])*(p1[1]-p0[1])
            )
            v1, v2 = p1-p0, p2-p0
            area_3d_total += 0.5 * np.linalg.norm(np.cross(v1, v2))
            avg_z = (p0[2]+p1[2]+p2[2]) / 3.0
            avg_ref = (ref_z_per_point[i0]+ref_z_per_point[i1]+ref_z_per_point[i2]) / 3.0
            vol = area_2d_tri * (avg_z - avg_ref)
            if vol > 0:
                cut_vol += vol; cut_area += area_2d_tri
            else:
                fill_vol += abs(vol); fill_area += area_2d_tri

        return VolumeMeasurement(
            cut_volume=cut_vol, fill_volume=fill_vol,
            net_volume=cut_vol-fill_vol, reference_method=reference,
            reference_elevation=ref_elev_scalar,
            area_2d=polygon_utm.area, area_3d=area_3d_total,
            min_elevation=float(np.min(all_z)),
            max_elevation=float(np.max(all_z)),
            avg_elevation=float(np.mean(all_z)),
            grid_points=len(all_z), tin_triangles=len(tri.simplices),
            bestfit_plane=bestfit_plane,
            cut_area=cut_area, fill_area=fill_area
        )

    # ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
    #  6. INTERNAL ALGORITHMS
    # ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━

    def _sample_polygon_grid(
        self,
        polygon: Polygon,
        resolution: float
    ) -> np.ndarray:
        """
        Generate regular grid points inside polygon.
        Returns Nx2 array of (easting, northing).
        """
        minx, miny, maxx, maxy = polygon.bounds

        xs = np.arange(minx + resolution / 2, maxx, resolution)
        ys = np.arange(miny + resolution / 2, maxy, resolution)
        xx, yy = np.meshgrid(xs, ys)
        grid_points = np.column_stack([xx.ravel(), yy.ravel()])

        # Filter points inside polygon (fast vectorized containment)
        try:
            # Shapely ≥ 2.0: vectorized ufunc API (fastest)
            import shapely
            shapely.prepare(polygon)
            pts = shapely.points(grid_points)
            mask = shapely.contains(polygon, pts)
        except (ImportError, AttributeError):
            # Shapely < 2.0 fallback: shapely.vectorized (deprecated)
            try:
                from shapely.vectorized import contains
                mask = contains(polygon, grid_points[:, 0], grid_points[:, 1])
            except ImportError:
                # Last resort: per-point (slow but always works)
                mask = np.array([polygon.contains(Point(x, y))
                                 for x, y in grid_points])
        return grid_points[mask]

    def _compute_tin_surface_area(
        self,
        eastings: np.ndarray,
        northings: np.ndarray,
        elevations: np.ndarray,
        polygon: Polygon
    ) -> Tuple[float, int]:
        """
        Build Delaunay TIN and compute 3D surface area.

        Algorithm:
        ─────────
        For each triangle with vertices P0, P1, P2:
            AB = P1 - P0
            AC = P2 - P0
            area = 0.5 × |AB × AC|  (cross product magnitude)

        Only counts triangles whose centroid falls inside the polygon.
        """
        points_2d = np.column_stack([eastings, northings])

        if len(points_2d) < 3:
            return 0.0, 0

        tri = Delaunay(points_2d)
        total_area = 0.0
        valid_triangles = 0

        for simplex in tri.simplices:
            i0, i1, i2 = simplex

            # 3D vertices
            p0 = np.array([eastings[i0], northings[i0], elevations[i0]])
            p1 = np.array([eastings[i1], northings[i1], elevations[i1]])
            p2 = np.array([eastings[i2], northings[i2], elevations[i2]])

            # Check centroid inside polygon
            cx = (p0[0] + p1[0] + p2[0]) / 3
            cy = (p0[1] + p1[1] + p2[1]) / 3
            if not polygon.contains(Point(cx, cy)):
                continue

            # Cross product for 3D area
            v1 = p1 - p0
            v2 = p2 - p0
            cross = np.cross(v1, v2)
            area = 0.5 * np.linalg.norm(cross)

            total_area += area
            valid_triangles += 1

        return total_area, valid_triangles

    def _compute_reference_surface(
        self,
        all_e: np.ndarray,
        all_n: np.ndarray,
        all_z: np.ndarray,
        boundary_en: np.ndarray,
        boundary_z: np.ndarray,
        method: str,
        custom_elevation: float = None
    ) -> Tuple[np.ndarray, float, Optional[dict]]:
        """
        Compute reference elevation for each point based on method.

        Returns:
            (ref_z_per_point, scalar_ref_elevation, bestfit_plane_params)

        Methods:
        ────────
        "min"     → flat plane at min(z)
        "max"     → flat plane at max(z)
        "avg"     → flat plane at mean(z)
        "custom"  → flat plane at user value

        "bestfit" → Least-squares plane: z = ax + by + c
                     Solved via normal equations:
                     [Σx²  Σxy  Σx ] [a]   [Σxz]
                     [Σxy  Σy²  Σy ] [b] = [Σyz]
                     [Σx   Σy   n  ] [c]   [Σz ]

        "tin"     → Triangulated from boundary vertices only.
                     Reference z at any interior point is interpolated
                     from the TIN formed by boundary points.
                     This models "what if we stretched a surface across
                     the polygon edges" — common in stockpile volume.
        """
        n = len(all_e)
        bestfit_params = None

        if method == "min":
            ref_z = np.min(all_z)
            return np.full(n, ref_z), ref_z, None

        elif method == "max":
            ref_z = np.max(all_z)
            return np.full(n, ref_z), ref_z, None

        elif method == "avg":
            ref_z = np.mean(all_z)
            return np.full(n, ref_z), ref_z, None

        elif method == "custom":
            if custom_elevation is None:
                raise ValueError("custom_elevation required for 'custom' method")
            return np.full(n, custom_elevation), custom_elevation, None

        elif method == "bestfit":
            # Least-squares best-fit plane: z = ax + by + c
            # Using all points (could also use boundary only)
            A = np.column_stack([all_e, all_n, np.ones(n)])
            result, _, _, _ = np.linalg.lstsq(A, all_z, rcond=None)
            a, b, c = result

            ref_z_per_point = a * all_e + b * all_n + c
            ref_z_avg = float(np.mean(ref_z_per_point))

            bestfit_params = {
                "a": float(a), "b": float(b), "c": float(c),
                "equation": f"z = {a:.6f}*E + {b:.6f}*N + {c:.4f}",
                "slope_ew_pct": float(a * 100),
                "slope_ns_pct": float(b * 100),
                "dip_direction_deg": float(np.degrees(np.arctan2(b, a))),
                "dip_angle_deg": float(np.degrees(np.arctan(
                    np.sqrt(a**2 + b**2)
                )))
            }

            return ref_z_per_point, ref_z_avg, bestfit_params

        elif method == "tin":
            # TIN from boundary vertices only
            # Interpolate to get reference Z at interior points
            if len(boundary_en) < 3:
                # Fallback to average
                ref_z = np.mean(boundary_z)
                return np.full(n, ref_z), ref_z, None

            # Build interpolator from boundary points
            # LinearNDInterpolator uses Delaunay of boundary vertices
            interpolator = LinearNDInterpolator(
                boundary_en, boundary_z,
                fill_value=np.mean(boundary_z)  # fallback for extrapolation
            )

            ref_z_per_point = interpolator(
                np.column_stack([all_e, all_n])
            )

            # Handle any NaN from extrapolation
            nan_mask = np.isnan(ref_z_per_point)
            if np.any(nan_mask):
                # Use nearest-neighbor for points outside boundary TIN
                from scipy.interpolate import NearestNDInterpolator
                nn_interp = NearestNDInterpolator(boundary_en, boundary_z)
                ref_z_per_point[nan_mask] = nn_interp(
                    np.column_stack([all_e[nan_mask], all_n[nan_mask]])
                )

            return ref_z_per_point, float(np.mean(ref_z_per_point)), None

        else:
            raise ValueError(f"Unknown reference method: {method}")

    def _query_pc_elevations_kdtree(
        self,
        eastings: np.ndarray,
        northings: np.ndarray,
        k: int = 3,
        max_distance: float = 2.0
    ) -> np.ndarray:
        """
        Query point cloud elevations using KDTree nearest-neighbor.

        Algorithm:
        ─────────
        1. Query all points in bounding box from EPT
        2. Build KDTree (scipy) from point cloud XY
        3. For each query point, find k nearest neighbors
        4. IDW interpolation: z = Σ(z_i/d_i) / Σ(1/d_i)

        IDW (Inverse Distance Weighting) provides smooth interpolation
        without requiring a TIN, good for scattered point clouds.
        """
        # Get bounding box with buffer
        buffer = max_distance * 2
        bounds = (
            eastings.min() - buffer, northings.min() - buffer,
            eastings.max() + buffer, northings.max() + buffer
        )

        pc_df = self.pc.query_points_in_bounds(bounds)
        if pc_df.empty:
            return np.full(len(eastings), np.nan)

        # Build KDTree
        tree = KDTree(pc_df[["X", "Y"]].values)

        # Query k nearest neighbors for each point
        query_points = np.column_stack([eastings, northings])
        distances, indices = tree.query(query_points, k=k)

        # IDW interpolation
        elevations = np.zeros(len(eastings))
        pc_z = pc_df["Z"].values

        for i in range(len(eastings)):
            dists = distances[i] if k > 1 else [distances[i]]
            idxs = indices[i] if k > 1 else [indices[i]]

            # Check if nearest point is too far
            if dists[0] > max_distance:
                elevations[i] = np.nan
                continue

            # Handle exact match (distance = 0)
            if dists[0] < 1e-10:
                elevations[i] = pc_z[idxs[0]]
                continue

            # IDW: z = Σ(z_i / d_i^p) / Σ(1 / d_i^p), p=2
            weights = 1.0 / np.array(dists) ** 2
            z_vals = pc_z[np.array(idxs)]
            elevations[i] = np.average(z_vals, weights=weights)

        return elevations

    async def _query_dsm_elevations(
        self,
        eastings: np.ndarray,
        northings: np.ndarray,
        utm_epsg: int
    ) -> np.ndarray:
        """
        Query DSM elevations for an array of UTM coordinates.

        Since input data (DSM/EPT) is in UTM, we pass easting/northing
        directly — no reprojection needed.
        """
        eastings = np.asarray(eastings, dtype=float)
        northings = np.asarray(northings, dtype=float)

        # Efficient batch window read (single HTTP range request)
        if self.dsm.local_path:
            return self.dsm.query_rasterio_points_batch(eastings, northings)

        # Fallback: one-by-one
        elevations = np.zeros(len(eastings))
        for i in range(len(eastings)):
            try:
                elevations[i] = await self.dsm.get_point_elevation(
                    float(eastings[i]), float(northings[i])
                )
            except Exception:
                elevations[i] = np.nan

        return elevations
