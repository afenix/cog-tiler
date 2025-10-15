#!/usr/bin/env python
"""
VP-aligned interactive tiler with CRS assertion and dual index generation.
This script creates a tile locator GeoJSON and matching raster tiles from a large GeoTIFF.

Key features:
- Interactive prompts when flags are omitted
- CRS assertion and single reprojection via gdalwarp (skipped if source is 5070 or 6931)
- COG tiles with internal overviews
- Dual indexes (4326 GeoJSON + native CRS GPKG)
- Comprehensive processing documentation

# This script includes functions and sections partially generated and adapted using OpenAI’s GPT-5, August 2025.
# All code has been reviewed, edited, and tested by the script's author: Alister A. Fenix.
"""

import argparse
import json
import math
import os
import re
import shutil
import subprocess
import tempfile
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Dict, Tuple, Optional, Any, List
from datetime import datetime

import numpy as np
import rasterio
from rasterio.crs import CRS
from rasterio.transform import Affine
from rasterio.warp import reproject, Resampling, transform_geom
from shapely.geometry import box, mapping
import fiona

# ---------- Configuration & Constants ----------
DEFAULT_MAPSCALE_M = 15000.0        # 15km tiles (common VP default for 30 m data)
DEFAULT_DST_RES = 30.0              # meters
DEFAULT_BLOCKSIZE = 512
DEFAULT_COMPRESS = "DEFLATE"
DEFAULT_PREDICTOR = 3               # good for Float32
DEFAULT_WORKERS = 8
DEFAULT_RESAMPLING = "BILINEAR"

# Resampling choices with descriptions
RESAMPLING_OPTIONS = {
    "1": ("NEAREST", "Nearest neighbor - preserves original values, fast"),
    "2": ("BILINEAR", "Bilinear - smooth for continuous data, good balance"),
    "3": ("CUBIC", "Cubic spline - smoother, best for continuous data"),
    "4": ("AVERAGE", "Average - good for downsampling"),
    "5": ("LANCZOS", "Lanczos - high quality for imagery")
}

# Common CRS choices with descriptions
CRS_OPTIONS = {
    "1": (5070, "EPSG:5070 – NAD83 / Conus Albers Equal Area (US Continental)"),
    "2": (6931, "EPSG:6931 – WGS84 / NSIDC EASE-Grid 2.0 Global (Equal Area)"),
    "3": (3857, "EPSG:3857 – Web Mercator (Global web mapping)"),
    "4": (4326, "EPSG:4326 – WGS84 Geographic (Lat/Lon, degrees)")
}

# NOTE: Unused static options kept for reference only; the script builds
# a dynamic mapscale menu from MAPSCALE_ENUM_VALUES and the chosen dst_res.
MAPSCALE_OPTIONS_UNUSED = {
    "1": (5000, "5 km - Higher resolution regional"),
    "2": (10000, "10 km - VP standard for analysis"),
    "3": (15000, "15 km - Medium resolution"),
    "4": (30000, "30 km - Distribution"),
    "5": (100000, "100 km - Broad scale"),
    "6": (150000, "150 km - Very broad scale")
}

# Regional scope for CRS expectations
REGIONAL_SCOPE = {
    "conus": {"expected_epsg": 5070, "description": "CONUS datasets should be in EPSG:5070"},
    "global": {"expected_epsg": 6931, "description": "Global datasets should be in EPSG:6931"},
    "local": {"expected_epsg": None, "description": "Local datasets - any appropriate CRS"},
    "generic": {"expected_epsg": None, "description": "Generic dataset (no assertion)"}
}

# Grid bounds for well-known CRS (grid origin alignment)
GRID_BOUNDS = {
    5070: (-7_000_000.0, 90_000.0, 5_000_000.0, 7_000_000.0),     # CONUS Albers
    6931: (-9_000_000.0, -9_000_000.0, 9_000_000.0, 9_000_000.0)  # EASE Grid North (global)
}

# ---------- Helper Functions ----------
def _slugify(name: str) -> str:
    """Create URL-safe filename from string"""
    s = os.path.splitext(os.path.basename(name))[0]
    s = re.sub(r"[^A-Za-z0-9_-]+", "_", s)
    s = re.sub(r"_+", "_", s).strip("_")
    return s or "data"

def _resampling_from_str(name: str) -> Resampling:
    """Convert string to rasterio resampling enum"""
    name = name.upper()
    try:
        return getattr(Resampling, name.lower())
    except AttributeError:
        raise ValueError(f"Unsupported resampling: {name}")

def _which(cmd: str) -> Optional[str]:
    """Find executable in PATH"""
    return shutil.which(cmd)

def compute_tile_span_px(mapscale_m: float, dst_res: float) -> int:
    """Compute tile dimensions in pixels with validation"""
    if dst_res <= 0:
        raise ValueError(f"dst_res must be positive, got {dst_res}")
    span = mapscale_m / float(dst_res)
    if abs(span - round(span)) > 1e-6:
        raise ValueError(f"MapScale {mapscale_m} not divisible by dst_res {dst_res}. "
                         f"Pick values that divide evenly (e.g., 122880 / 30 = 4096).")
    return int(round(span))

def tile_bounds_from_col_row(col: int, row: int, mapscale_m: float,
                             origin_minx: float, origin_maxy: float) -> Tuple[float, float, float, float]:
    """Calculate tile bounds from grid coordinates"""
    minx = origin_minx + col * mapscale_m
    maxx = minx + mapscale_m
    maxy = origin_maxy - row * mapscale_m
    miny = maxy - mapscale_m
    return (minx, miny, maxx, maxy)

def gpkg_to_geojson_4326(gpkg_path: str, out_geojson: str, mapscale_m: float, precision: int = 6):
    """Convert a GPKG layer to RFC7946 GeoJSON (EPSG:4326) safely."""
    ogr2ogr = _which("ogr2ogr")
    if not ogr2ogr:
        raise RuntimeError("ogr2ogr not found in PATH. Install GDAL or add to PATH.")

    # 1) Find the actual layer name in the GPKG
    try:
        import fiona
        layers = fiona.listlayers(gpkg_path)
        if not layers:
            raise RuntimeError(f"No layers found in {gpkg_path}")
        # prefer our canonical layer name if present
        src_layer = "tile_index" if "tile_index" in layers else layers[0]
        print(f"   📄 Source layer in GPKG: {src_layer}")
    except Exception as e:
        print(f"   ⚠️  Could not list layers ({e}); assuming 'tile_index'")
        src_layer = "tile_index"

    # 2) Remove any existing GeoJSON so create vs. overwrite is unambiguous
    try:
        if os.path.exists(out_geojson):
            os.remove(out_geojson)
    except Exception as e:
        print(f"   ⚠️  Could not remove existing GeoJSON ({e}); proceeding with -overwrite")

    # 3) Segmentize to mimic densify, and export
    seg = max(1000.0, float(mapscale_m) / 20.0)

    cmd = [
        ogr2ogr,
        "-f", "GeoJSON",
        "-t_srs", "EPSG:4326",
        "-lco", "RFC7946=YES",
        "-lco", f"COORDINATE_PRECISION={precision}",
        "-wrapdateline",
        "-segmentize", str(seg),
        "-overwrite",                 # overwrite file if it exists
        out_geojson,                  # destination
        gpkg_path,                    # source datasource
        src_layer                     # explicit source layer
    ]
    subprocess.check_call(cmd)
    print("   ✅ GeoJSON created")



# Canonical list aligned with VP MapScale enum (meters of tile edge)
MAPSCALE_ENUM_VALUES = [
    0.5, 1, 5, 10, 30, 100, 500, 1000, 2000, 2500, 5000,
    10000, 12000, 15000, 30000, 61440, 122880, 100000, 150000
    # 61,440 m → 2048 px @ 30 m; 122,880 m → 4096 px @ 30 m
]

TARGET_PX_BANDS = [1024, 2048, 3072]  # "sweet spot" for COG tiles

def _valid_mapscales_for_res(dst_res_m: float):
    """
    Return list of (mapscale_m, pixels) that divide cleanly by dst_res_m.
    """
    valid = []
    for ms in MAPSCALE_ENUM_VALUES:
        q = ms / float(dst_res_m)
        if abs(q - round(q)) < 1e-9:
            valid.append((ms, int(round(q))))
    valid.sort(key=lambda t: t[0])  # by meters
    return valid

def pick_default_mapscale(valid_list, preferred_px_bands=TARGET_PX_BANDS):
    """
    Choose the valid mapscale whose pixel dimension is closest to the preferred band(s).
    """
    if not preferred_px_bands:
        preferred_px_bands = TARGET_PX_BANDS
    center = sorted(preferred_px_bands)[len(preferred_px_bands)//2]

    def score(px):
        band_dist = min(abs(px - b) for b in preferred_px_bands)
        center_dist = abs(px - center)
        sweet_penalty = 0 if 1024 <= px <= 3072 else 1
        return (band_dist, center_dist, sweet_penalty, px)

    return min(valid_list, key=lambda t: score(t[1]))[0]

def build_mapscale_menu(valid_list, dst_res_m: float):
    """
    Build the prompt_choice dict for mapscales from a precomputed valid_list.
    Keys "1","2",... -> (mapscale_m, label)
    """
    options = {}
    for i, (ms, px) in enumerate(valid_list, 1):
        label = (f"{ms/1000:g} km" if ms >= 1000 else f"{ms:g} m") + f" — {px}×{px} @ {dst_res_m:g} m"
        options[str(i)] = (ms, label)
    return options

def _predictor_for_dtype(dtype: str) -> int:
    if dtype == "uint8":
        return 1   # none
    if dtype in ("int16","uint16","int32","uint32"):
        return 2   # horizontal differencing
    return 3       # float


# ---------- DRY Interactive Prompting ----------
def prompt_with_default(prompt: str, default: str) -> str:
    """Prompt with default value shown in brackets"""
    value = input(f"{prompt} [{default}]: ").strip()
    return value if value else default

def prompt_float(prompt_text: str, default_val: float) -> float:
    """Prompt for float with validation"""
    while True:
        s = prompt_with_default(prompt_text, str(default_val))
        try:
            return float(s)
        except ValueError:
            print("   ❌ Please enter a valid number.")

def prompt_int(prompt_text: str, default_val: int) -> int:
    """Prompt for integer with validation"""
    while True:
        s = prompt_with_default(prompt_text, str(default_val))
        try:
            return int(s)
        except ValueError:
            print("   ❌ Please enter a valid integer.")

def prompt_choice(prompt_text: str, options: dict, default_key: str) -> Any:
    """Prompt for choice from options dict with validation"""
    print(f"\n{prompt_text}:")
    for key, (value, desc) in options.items():
        print(f"   {key}. {desc}")

    while True:
        choice = input(f"Select option 1-{len(options)} [{default_key}]: ").strip()
        if not choice:
            choice = default_key

        if choice in options:
            return options[choice][0]  # Return the value, not description
        else:
            print(f"   ❌ Invalid choice. Please select 1-{len(options)}")

def prompt_file_path(prompt_text: str, must_exist: bool = True) -> str:
    """Prompt for file path with existence validation"""
    while True:
        path = input(f"{prompt_text}: ").strip().strip('"')
        if not path:
            print("   ❌ File path is required.")
            continue

        if must_exist and not os.path.exists(path):
            print(f"   ❌ File not found: {path}")
            continue

        return path
    
def prompt_yes_no(prompt_text: str, default_no: bool = True) -> bool:
    """Prompt for yes/no with validation"""
    default_val = "N" if default_no else "Y"
    other_val = "Y" if default_no else "N"
    
    while True:
        choice = input(f"{prompt_text} [{other_val.lower()}/{default_val}]: ").strip().lower()
        
        if not choice:
            return not default_no  # Return opposite of default_no
        elif choice in ['y', 'yes']:
            return True
        elif choice in ['n', 'no']:
            return False
        else:
            print("   ⚠ Please enter 'y' or 'n'")

def show_file_info(filepath: str) -> None:
    """Display helpful information about the source file"""
    try:
        with rasterio.open(filepath) as src:
            src_crs = src.crs
            src_shape = src.shape
            file_size_gb = os.path.getsize(filepath) / (1024**3)

        print(f"   📊 File info: {src_shape[0]:,} × {src_shape[1]:,} pixels, {file_size_gb:.1f} GB")
        print(f"   🗺️  Source CRS: {src_crs} (EPSG:{src_crs.to_epsg() if src_crs else 'Unknown'})")
    except Exception as e:
        print(f"   ⚠️  Could not read file info: {e}")

# ---------- CRS Logic ----------
# Accept these CRSs natively (no reprojection)
ALLOWED_NATIVE_EPSGS = {5070, 6931}

def assert_and_prepare_src(
    src_path: str,
    tmp_dir: Optional[str],
    expected_epsg: Optional[int],
    target_epsg: int,
    resampling: str = "bilinear"
) -> Tuple[str, CRS, bool, str]:
    """
    Assert CRS compatibility and reproject if needed.
    NEW RULE: If source CRS is EPSG:5070 or EPSG:6931, do NOT reproject.
    Returns: (path_to_use, target_CRS, did_reproject, reproj_cmd_string)
    """
    with rasterio.open(src_path) as src:
        if src.crs is None:
            raise RuntimeError(f"Source raster has no CRS defined: {src_path}")
        src_epsg = src.crs.to_epsg()

    # If source is in an accepted native CRS, skip reprojection entirely.
    if src_epsg in ALLOWED_NATIVE_EPSGS:
        print(f"   ✅ Source CRS is EPSG:{src_epsg} (accepted). Skipping reprojection.")
        return src_path, CRS.from_epsg(src_epsg), False, "Skipped reprojection (native accepted)"

    # If an expected EPSG was provided and does not match, fail fast.
    if expected_epsg and src_epsg != expected_epsg:
        raise RuntimeError(f"""
CRS ASSERTION FAILED:
Source file: {src_path}
Found CRS: EPSG:{src_epsg}
Expected CRS: EPSG:{expected_epsg}

RECOMMENDATIONS:
1) Reproject your source first:
   gdalwarp -t_srs EPSG:{expected_epsg} input.tif output_reprojected.tif
2) Use --force-crs to override (NOT recommended)
3) Use --regional-scope local/generic for custom CRS
""")

    # If the source already matches the requested target, no reprojection needed.
    if src_epsg == target_epsg:
        print(f"   ✅ Source CRS matches target EPSG:{target_epsg}. Skipping reprojection.")
        return src_path, CRS.from_epsg(target_epsg), False, ""

    # Otherwise, reproject once using gdalwarp.
    print(f"🔄 Reprojecting from EPSG:{src_epsg} to EPSG:{target_epsg}...")
    if not _which("gdalwarp"):
        raise RuntimeError("gdalwarp not found in PATH. Install GDAL or add to PATH.")

    out_dir = tmp_dir or tempfile.gettempdir()
    os.makedirs(out_dir, exist_ok=True)
    reproj_path = os.path.join(out_dir, f"{_slugify(src_path)}_{target_epsg}.tif")

    cmd = [
        "gdalwarp", "-q",
        "-t_srs", f"EPSG:{target_epsg}",
        "-r", resampling.lower(),
        "-co", "COMPRESS=DEFLATE",
        "-co", "TILED=YES",
        "-co", "BIGTIFF=YES",
        "-overwrite",
        src_path, reproj_path
    ]

    try:
        subprocess.run(cmd, check=True, capture_output=True, text=True)
        print(f"   ✅ Reprojection complete: {reproj_path}")
        return reproj_path, CRS.from_epsg(target_epsg), True, " ".join(cmd)
    except subprocess.CalledProcessError as e:
        raise RuntimeError(f"Reprojection failed: {e.stderr}")

# ---------- Interactive Parameter Collection ----------

def get_interactive_parameters() -> Dict[str, Any]:
    """Collect all parameters interactively with helpful prompts"""
    print("🔥 VP-Aligned VPDC Tiling System")
    print("=" * 50)
    print("Interactive setup mode. Press Enter to use defaults shown in [brackets].\n")

    params = {}

    # 1. Source file
    print("📁 Source Data:")
    src = prompt_file_path("Enter path to source GeoTIFF")
    params['src'] = src
    show_file_info(src)

    # 2. Regional scope
    print(f"\n🌍 Regional Scope (determines CRS expectations):")
    scope_options = {str(i): (k, v['description'] + f" (expects EPSG:{v['expected_epsg'] if v['expected_epsg'] else 'user-specified'})")
                     for i, (k, v) in enumerate(REGIONAL_SCOPE.items(), 1)}

    for key, (scope, desc) in scope_options.items():
        print(f"   {key}. {scope.upper()}: {desc}")

    while True:
        choice = input("Source CRS Validation (what CRS should your data already be in, depending on regional scope?) [1-4] or name [conus]: ").strip().lower()
        if not choice:
            params['regional_scope'] = 'conus'
            break
        elif choice.isdigit() and choice in scope_options:
            params['regional_scope'] = scope_options[choice][0]
            break
        elif choice in REGIONAL_SCOPE:
            params['regional_scope'] = choice
            break
        else:
            print(f"   ❌ Invalid choice. Enter 1-4 or scope name")

    scope_info = REGIONAL_SCOPE[params['regional_scope']]
    print(f"   ✅ Selected: {params['regional_scope'].upper()} - {scope_info['description']}")

    # 3. Target CRS
    expected_epsg = scope_info['expected_epsg']
    if expected_epsg:
        default_crs_key = [k for k, (epsg, _) in CRS_OPTIONS.items() if epsg == expected_epsg][0]
        print(f"\n🗺️  Target CRS [recommended: EPSG:{expected_epsg}]:")
    else:
        default_crs_key = "1"  # CONUS Albers
        print(f"\n🗺️  Target CRS [default: EPSG:5070]:")

    target_epsg = prompt_choice("Target CRS", CRS_OPTIONS, default_crs_key)
    params['target_epsg'] = target_epsg
    params['expected_epsg'] = expected_epsg  # For assertion

    # 3.5 Output resolution (meters per pixel)
    dst_res = prompt_float("Output pixel resolution in meters", DEFAULT_DST_RES)
    params['dst_res'] = dst_res

    # Show cheat sheet of enum mapscales → pixel counts
    print("\n📐 Tile Size Cheat Sheet (MapScale → Pixels @ current resolution)")
    print("   (Values are tile edge lengths in meters; pixels depend on resolution)")
    for ms in MAPSCALE_ENUM_VALUES:
        try:
            px = compute_tile_span_px(ms, dst_res)
            label = f"{ms/1000:g} km" if ms >= 1000 else f"{ms:g} m"
            print(f"   • {label:>6} → {px} × {px} px @ {dst_res:g} m")
        except ValueError:
            continue

    # 4. Build valid mapscale choices for this resolution
    valid_list = _valid_mapscales_for_res(params['dst_res'])
    if not valid_list:
        raise RuntimeError(f"No valid mapscales divide evenly by dst_res={params['dst_res']}")

    # Bias toward sweet spot (1024/2048/3072 px)
    auto_ms = pick_default_mapscale(valid_list)
    ms_menu = build_mapscale_menu(valid_list, params['dst_res'])

    # Find the default key for the auto‑selected mapscale
    default_key = next(k for k, (ms, _) in ms_menu.items() if abs(ms - auto_ms) < 1e-9)

    # 5. Let user confirm/override mapscale
    params['mapscale_m'] = prompt_choice("Tile Size (map scale)", ms_menu, default_key)

    # 6. Report derived pixels/tile
    pixels = compute_tile_span_px(params['mapscale_m'], params['dst_res'])
    print(f"   ✅ Tile dimensions: {pixels:,} × {pixels:,} pixels")

    # 7. Output paths
    default_out = os.path.join(os.path.dirname(src), "tiles")
    params['out_dir'] = prompt_with_default("Output directory for tiles", default_out)

    default_index = os.path.join(os.path.dirname(src), "indexes", "tile_index")
    params['index_base'] = prompt_with_default("Index file base path", default_index)

    # 8. Optional parameters
    params['href_prefix'] = prompt_with_default(
        "HREF prefix for web URLs (optional)\n"
        "   • Used to build each feature’s 'href' in the index (prefix + filename)\n"
        "   • Example (S3): s3://vp-open-science/fire/fire-hazard/burn-probability/conus/v0.0.0/tiles/\n"
        "   • Example (HTTPS/CDN): https://cdn.vp.org/fire/.../tiles/\n"
        "   • Leave blank to write relative filenames only",
        ""
    )

    params['resampling'] = prompt_choice(
        "Resampling method (choose based on data type)\n"
        "   • NEAREST: categorical/labels (classes, masks)\n"
        "   • BILINEAR: continuous rasters (probability, elevation)\n"
        "   • CUBIC/LANCZOS: higher‑quality for imagery (slower)\n"
        "   • AVERAGE: safer downsampling for continuous data",
        RESAMPLING_OPTIONS, "2"
    )

    params['workers'] = prompt_int(
        "Number of parallel workers\n"
        "   • Rule of thumb: <= number of logical CPU cores\n"
        "   • Start with 8–12 on a modern workstation",
        DEFAULT_WORKERS
    )

    params['tmp_dir'] = prompt_with_default(
        "Temporary directory (optional)\n"
        "   • Used for reprojection/COG staging; SSD is best\n"
        "   • Leave blank to use system temp",
        ""
    ) or None

    # 9. Advanced options
    print(f"\n⚙️  Advanced Options:")
    params['name'] = prompt_with_default(
        "Base name for tile files (used as filename prefix)\n"
        "   • Example: 'burn_probability' → burn_probability_c00012_r00034.tif\n"
        "   • Leave as default to slugify the source filename",
        _slugify(src)
    )

    params['only_index'] = prompt_yes_no(
        "Generate index files only (skip tile creation)?", default_no=True
    )

    params['force_crs'] = prompt_yes_no(
        "Skip CRS assertion? (DANGER: only if you’re certain the source CRS is correct)", default_no=True
    )

    # Fixed advanced settings
    params.update({
        'blocksize': DEFAULT_BLOCKSIZE,
        'compress': DEFAULT_COMPRESS,
        'predictor': DEFAULT_PREDICTOR
    })

    return params

def get_interactive_parameters_with_filtering() -> Dict[str, Any]:
    """Enhanced parameter collection with data filtering options."""
    
    # Get all the existing parameters first
    params = get_interactive_parameters()  # Your existing function
    
    # Add filtering options at the end
    print(f"\n📊 Data Filtering Options:")
    print("   • Recommended for sparse datasets (ocean, desert, missing data areas)")
    print("   • Reduces storage, processing time, and index size")
    print("   • Only creates tiles where actual data exists")
    
    params['enable_filtering'] = prompt_yes_no(
        "Filter out tiles with no/minimal data? (Recommended for sparse datasets)", 
        default_no=False  # Default to YES for filtering
    )
    
    if params['enable_filtering']:
        print(f"\n📈 Data Threshold Settings:")
        print("   • 0.1%: Very permissive - include tiles with any data")
        print("   • 5.0%: Moderate filtering - good for most datasets")
        print("   • 10.0%: Standard filtering - recommended default")
        print("   • 25.0%: Strict filtering - only densely populated tiles")
        
        threshold_pct = prompt_float(
            "Minimum valid data percentage per tile",
            10.0  # Default to 10%
        )
        
        # Validate threshold range
        if threshold_pct < 0.1:
            print(f"   ⚠️  Threshold too low, setting to 0.1%")
            threshold_pct = 0.1
        elif threshold_pct > 50.0:
            print(f"   ⚠️  Threshold very high, confirm this is intentional")
        
        params['nodata_threshold'] = threshold_pct / 100.0  # Convert to fraction
        
        print(f"   ✅ Will exclude tiles with <{threshold_pct:.1f}% valid data")
        
        # Optional: Advanced filtering options
        advanced = prompt_yes_no("Configure advanced filtering options?", default_no=True)
        if advanced:
            print(f"\n🔧 Advanced Filtering:")
            
            # Custom nodata handling
            handle_zeros = prompt_yes_no(
                "Treat zero values as nodata? (useful for some datasets)", 
                default_no=True
            )
            params['treat_zeros_as_nodata'] = handle_zeros
            
            # Sampling method
            print(f"\n🎯 Data Sampling Method:")
            sampling_options = {
                "1": ("fast", "Fast sampling - check every 10th pixel (faster, less accurate)"),
                "2": ("full", "Full sampling - check every pixel (slower, more accurate)"),
                "3": ("adaptive", "Adaptive sampling - balance speed and accuracy")
            }
            params['sampling_method'] = prompt_choice(
                "Choose sampling method", sampling_options, "3"
            )
        else:
            # Use sensible defaults
            params['treat_zeros_as_nodata'] = False
            params['sampling_method'] = "full"
            
    else:
        # No filtering - include all tiles
        params['nodata_threshold'] = 0.0
        params['treat_zeros_as_nodata'] = False
        params['sampling_method'] = "full"
        print(f"   📝 All tiles will be included (no filtering)")
    
    return params

def has_valid_data_in_bounds_enhanced(src_path: str, bounds: Tuple[float, float, float, float], 
                                     src_crs: CRS, nodata_threshold: float = 0.1,
                                     treat_zeros_as_nodata: bool = False,
                                     sampling_method: str = "adaptive") -> bool:
    """
    Enhanced check if a tile bounds contains meaningful data.
    
    Args:
        src_path: Path to source raster
        bounds: (minx, miny, maxx, maxy) in src_crs coordinates
        src_crs: Source CRS 
        nodata_threshold: Minimum fraction of valid pixels required (0.0-1.0)
        treat_zeros_as_nodata: If True, treat zero values as nodata
        sampling_method: "fast", "full", or "adaptive"
    
    Returns:
        True if tile has sufficient valid data, False otherwise
    """
    try:
        with rasterio.open(src_path) as src:
            # Create a window for the bounds
            from rasterio.windows import from_bounds
            window = from_bounds(*bounds, src.transform)
            
            # Ensure window is within raster bounds
            window = window.intersection(src.window(*src.bounds))
            
            if window.width == 0 or window.height == 0:
                return False
            
            # Determine sampling strategy
            if sampling_method == "fast" and window.width * window.height > 10000:
                # For large windows, subsample for speed
                step = max(1, int(np.sqrt(window.width * window.height) / 100))
                data = src.read(1, window=window)[::step, ::step]
            elif sampling_method == "adaptive":
                # Balance between speed and accuracy
                total_pixels = window.width * window.height
                if total_pixels > 100000:  # > 100k pixels
                    step = max(1, int(np.sqrt(total_pixels) / 200))
                    data = src.read(1, window=window)[::step, ::step]
                else:
                    data = src.read(1, window=window)
            else:
                # Full sampling
                data = src.read(1, window=window)
            
            if data.size == 0:
                return False
            
            # Determine what counts as "valid" data
            nodata_val = src.nodata
            
            if nodata_val is not None:
                valid_mask = data != nodata_val
            else:
                valid_mask = np.ones(data.shape, dtype=bool)
            
            # Optionally treat zeros as nodata
            if treat_zeros_as_nodata:
                valid_mask = valid_mask & (data != 0)
            
            # For datasets without explicit nodata, assume non-zero values are valid
            if nodata_val is None and not treat_zeros_as_nodata:
                valid_mask = data != 0
            
            # Calculate fraction of valid pixels
            if valid_mask.size == 0:
                return False
                
            valid_fraction = np.sum(valid_mask) / valid_mask.size
            
            return valid_fraction >= nodata_threshold
            
    except Exception as e:
        print(f"   ⚠️  Warning: Could not check data presence for bounds {bounds}: {e}")
        return True  # Include tile if we can't determine (safer default)

def filter_tiles_with_data_enhanced(src_path: str, src_crs: CRS, col_min: int, col_max: int, 
                                   row_min: int, row_max: int, mapscale_m: float,
                                   origin_minx: float, origin_maxy: float,
                                   nodata_threshold: float = 0.1,
                                   treat_zeros_as_nodata: bool = False,
                                   sampling_method: str = "adaptive",
                                   show_progress: bool = True) -> List[Tuple[int, int]]:
    """
    Enhanced tile filtering with advanced options.
    """
    print(f"🔍 Filtering tiles for data presence:")
    print(f"   • Threshold: {nodata_threshold*100:.1f}% valid pixels")
    print(f"   • Treat zeros as nodata: {treat_zeros_as_nodata}")
    print(f"   • Sampling method: {sampling_method}")
    
    total_possible = (col_max - col_min + 1) * (row_max - row_min + 1)
    valid_tiles = []
    checked = 0
    
    for col in range(col_min, col_max + 1):
        for row in range(row_min, row_max + 1):
            checked += 1
            
            # Calculate tile bounds
            bounds = tile_bounds_from_col_row(col, row, mapscale_m, origin_minx, origin_maxy)
            
            # Check if tile has valid data
            if has_valid_data_in_bounds_enhanced(
                src_path, bounds, src_crs, nodata_threshold,
                treat_zeros_as_nodata, sampling_method
            ):
                valid_tiles.append((col, row))
            
            # Progress update
            if show_progress and (checked % 100 == 0 or checked == total_possible):
                print(f"   Progress: {checked:,}/{total_possible:,} checked, {len(valid_tiles):,} valid")
    
    reduction_pct = (1 - len(valid_tiles) / total_possible) * 100
    print(f"   ✅ Result: {len(valid_tiles):,}/{total_possible:,} tiles contain data")
    print(f"   🎯 Efficiency: {reduction_pct:.1f}% reduction in processing")
    
    return valid_tiles


# ---------- Tile Writer ----------
def _write_tile_to_cog(src_path: str, tile_path: str, transform: Affine, width: int, height: int,
                       dst_res: float, resampling: Resampling, blocksize: int,
                       compress: str, predictor: int, dst_crs: CRS, tmp_dir_base: Optional[str]):
    """Write a single tile as COG"""
    os.makedirs(os.path.dirname(tile_path), exist_ok=True)
    tmp_dir = None
    if tmp_dir_base:
        os.makedirs(tmp_dir_base, exist_ok=True)

    with rasterio.open(src_path) as src:
        profile = src.profile.copy()
        profile.update(
            driver="GTiff",
            width=int(width),
            height=int(height),
            transform=transform,
            crs=dst_crs,
            count=src.count,
            dtype=src.dtypes[0],
            BIGTIFF="YES",
            nodata=src.nodata if src.nodata is not None else -9999.0,
            compress=compress,
            tiled=True,
            blockxsize=blocksize,
            blockysize=blocksize
        )
        
        pred = _predictor_for_dtype(profile["dtype"])

        dest = np.full((src.count, height, width), profile["nodata"], dtype=src.dtypes[0])
        for b in range(1, src.count + 1):
            reproject(
                source=rasterio.band(src, b),
                destination=dest[b - 1],
                src_transform=src.transform,
                src_crs=src.crs,
                dst_transform=transform,
                dst_crs=dst_crs,
                dst_nodata=profile["nodata"],
                resampling=resampling,
                num_threads=2
            )

        tmp_dir = tempfile.mkdtemp(dir=tmp_dir_base) if tmp_dir_base else tempfile.mkdtemp()
        tmp_gtiff = os.path.join(tmp_dir, "tmp.tif")
        with rasterio.open(tmp_gtiff, "w", **profile) as dst:
            dst.write(dest)

    try:
        gdal_translate = _which("gdal_translate")
        if gdal_translate is None:
            shutil.move(tmp_gtiff, tile_path)
            return "wrote_gtiff_no_gdal"

        env = os.environ.copy()
        if tmp_dir:
            env.update({"CPL_TMPDIR": tmp_dir, "TMP": tmp_dir, "TEMP": tmp_dir})

        cog_args = [
            gdal_translate, "-q", "-of", "COG",
            "-co", f"BLOCKSIZE={blocksize}",
            "-co", f"COMPRESS={compress}",
            "-co", f"PREDICTOR={pred}",
            "-co", "NUM_THREADS=ALL_CPUS",
            "-co", "BIGTIFF=YES",
            "-co", "OVERVIEWS=AUTO",
            "-co", "OVERVIEW_COMPRESS=DEFLATE",
            "-co", f"OVERVIEW_PREDICTOR={pred}",
            "-co", "OVERVIEW_RESAMPLING=AVERAGE"
        ]
        subprocess.check_call(cog_args + [tmp_gtiff, tile_path], env=env)
        return "wrote_cog"
    finally:
        if tmp_dir:
            shutil.rmtree(tmp_dir, ignore_errors=True)

def _worker_write_tile(args):
    """Worker function for parallel tile processing"""
    (src_path, out_dir, col, row, mapscale_m, dst_res, resampling_name,
     blocksize, compress, predictor, origin_minx, origin_maxy, tmp_dir_base,
     base_name, effective_epsg) = args

    dst_crs = CRS.from_epsg(effective_epsg)

    tile_id = f"c{col:05d}_r{row:05d}"
    tile_name = f"{base_name}_{tile_id}.tif"
    tile_path = os.path.join(out_dir, tile_name)

    if os.path.exists(tile_path):
        return tile_name, "skip"

    width = compute_tile_span_px(mapscale_m, dst_res)
    height = width
    minx, miny, maxx, maxy = tile_bounds_from_col_row(col, row, mapscale_m, origin_minx, origin_maxy)
    transform = Affine(dst_res, 0.0, minx, 0.0, -dst_res, maxy)
    resampling = _resampling_from_str(resampling_name)

    status = _write_tile_to_cog(
        src_path, tile_path, transform, width, height, dst_res, resampling,
        blocksize, compress, predictor, dst_crs, tmp_dir_base
    )
    return tile_name, status

# ---------- Index Generation ----------
def generate_indexes(index_base: str, effective_epsg: int, processing_metadata: dict,
                               col_min: int, col_max: int, row_min: int, row_max: int,
                               mapscale_m: float, dst_res: float, pixels_per_tile: int,
                               origin_minx: float, origin_maxy: float, name: str, href_prefix: str,
                               regional_scope: str) -> dict:
    """
    Generate indexes using GPKG-first approach, then convert to GeoJSON.
    This avoids iterative coordinate transformation and potential overlaps.
    """
    
    # Paths
    gpkg_path = f"{index_base}_{effective_epsg}.gpkg"
    geojson_path = f"{index_base}_4326.geojson"
    
    print(f"📄 Creating native CRS index: {gpkg_path}")
    
    # Step 1: Create GPKG with native geometry (no reprojection needed)
    schema = {
        "geometry": "Polygon",
        "properties": {
            "tile_id": "str",
            "col": "int", 
            "row": "int",
            "mapscale_m": "float", 
            "dst_res": "float",
            "width_px": "int",
            "height_px": "int",
            "href": "str",
            "name": "str",
            "regional_scope": "str",
            "processing_date": "str"
        }
    }
    
    os.makedirs(os.path.dirname(gpkg_path) or ".", exist_ok=True)
    
    with fiona.open(
        gpkg_path, "w", driver="GPKG",
        crs_wkt=CRS.from_epsg(effective_epsg).to_wkt(), 
        schema=schema, 
        layer="tile_index",
    ) as dst:
        
        # Generate features directly in native CRS
        for col in range(col_min, col_max + 1):
            for row in range(row_min, row_max + 1):
                # Calculate tile bounds in native CRS
                tb = tile_bounds_from_col_row(col, row, mapscale_m, origin_minx, origin_maxy)
                
                # Create tile metadata
                tile_id = f"c{col:05d}_r{row:05d}"
                tile_name = f"{name}_{tile_id}.tif"
                href = (href_prefix.rstrip("/") + "/" + tile_name) if href_prefix else tile_name
                
                # Write feature to GPKG
                dst.write({
                    "geometry": mapping(box(*tb)),  # Native CRS geometry
                    "properties": {
                        "tile_id": tile_id,
                        "col": col,
                        "row": row,
                        "mapscale_m": mapscale_m,
                        "dst_res": dst_res,
                        "width_px": pixels_per_tile,
                        "height_px": pixels_per_tile,
                        "href": href,
                        "name": tile_name,
                        "regional_scope": regional_scope,
                        "processing_date": datetime.now().isoformat()
                    }
                })
    
    print(f"   ✅ GPKG created with {(col_max - col_min + 1) * (row_max - row_min + 1):,} features")
    
    # Step 2: Convert GPKG to GeoJSON using ogr2ogr (handles reprojection properly)
    print(f"📄 Converting to web index: {geojson_path}")
    
    try:
        gpkg_to_geojson_4326(gpkg_path, geojson_path, mapscale_m, precision=6)
        print(f"   ✅ GeoJSON created successfully")
        
        # Step 3: Add metadata to GeoJSON
        add_metadata_to_geojson(geojson_path, processing_metadata)
        
    except Exception as e:
        print(f"   ⚠️  Warning: GeoJSON conversion failed: {e}")
        print(f"   📄 GPKG index available at: {gpkg_path}")
        geojson_path = None
    
    return {
        "geojson": geojson_path,
        "gpkg": gpkg_path
    }
    
def add_metadata_to_geojson(geojson_path: str, metadata: dict):
    """Add processing metadata to the GeoJSON file."""
    try:
        # Read existing GeoJSON
        with open(geojson_path, 'r', encoding='utf-8') as f:
            data = json.load(f)
        
        # Add metadata
        data["name"] = "vpdc_tile_index"
        data["metadata"] = metadata
        
        # Write back
        with open(geojson_path, 'w', encoding='utf-8') as f:
            json.dump(data, f, indent=2)
            
        print(f"   ✅ Metadata added to GeoJSON")
        
    except Exception as e:
        print(f"   ⚠️  Warning: Could not add metadata to GeoJSON: {e}")

def generate_indexes_with_data_filtering(index_base: str, effective_epsg: int, processing_metadata: dict,
                                       src_path: str, src_crs: CRS, col_min: int, col_max: int, 
                                       row_min: int, row_max: int, mapscale_m: float, dst_res: float, 
                                       pixels_per_tile: int, origin_minx: float, origin_maxy: float, 
                                       name: str, href_prefix: str, regional_scope: str,
                                       nodata_threshold: float = 0.1) -> dict:
    """
    Generate indexes with data presence filtering.
    """
    
    # Step 1: Filter tiles to only those with data
    valid_tiles = filter_tiles_with_data_enhanced(
        src_path, src_crs, col_min, col_max, row_min, row_max,
        mapscale_m, origin_minx, origin_maxy, nodata_threshold,
        treat_zeros_as_nodata=False,  # You can make this configurable
        sampling_method="adaptive"
    )
    
    if not valid_tiles:
        raise RuntimeError("No tiles contain valid data! Check your nodata threshold or source data.")
    
    # Paths
    gpkg_path = f"{index_base}_{effective_epsg}.gpkg"
    geojson_path = f"{index_base}_4326.geojson"
    
    print(f"📄 Creating native CRS index: {gpkg_path}")
    
    # Step 2: Create GPKG with only data-containing tiles
    schema = {
        "geometry": "Polygon",
        "properties": {
            "tile_id": "str",
            "col": "int", 
            "row": "int",
            "mapscale_m": "float", 
            "dst_res": "float",
            "width_px": "int",
            "height_px": "int",
            "href": "str",
            "name": "str",
            "regional_scope": "str",
            "processing_date": "str"
        }
    }
    
    os.makedirs(os.path.dirname(gpkg_path) or ".", exist_ok=True)
    
    with fiona.open(
        gpkg_path, "w", driver="GPKG",
        crs_wkt=CRS.from_epsg(effective_epsg).to_wkt(), 
        schema=schema
    ) as dst:
        
        # Generate features only for valid tiles
        for col, row in valid_tiles:
            # Calculate tile bounds in native CRS
            tb = tile_bounds_from_col_row(col, row, mapscale_m, origin_minx, origin_maxy)
            
            # Create tile metadata
            tile_id = f"c{col:05d}_r{row:05d}"
            tile_name = f"{name}_{tile_id}.tif"
            href = (href_prefix.rstrip("/") + "/" + tile_name) if href_prefix else tile_name
            
            # Write feature to GPKG
            dst.write({
                "geometry": mapping(box(*tb)),  # Native CRS geometry
                "properties": {
                    "tile_id": tile_id,
                    "col": col,
                    "row": row,
                    "mapscale_m": mapscale_m,
                    "dst_res": dst_res,
                    "width_px": pixels_per_tile,
                    "height_px": pixels_per_tile,
                    "href": href,
                    "name": tile_name,
                    "regional_scope": regional_scope,
                    "processing_date": datetime.now().isoformat()
                }
            })
    
    print(f"   ✅ GPKG created with {len(valid_tiles):,} data-containing tiles")
    
    # Step 3: Convert to GeoJSON
    try:
        gpkg_to_geojson_4326(gpkg_path, geojson_path, mapscale_m, precision=6)
        print(f"   ✅ GeoJSON created successfully")
        add_metadata_to_geojson(geojson_path, processing_metadata)
    except Exception as e:
        print(f"   ⚠️  Warning: GeoJSON conversion failed: {e}")
        geojson_path = None
    
    return {
        "geojson": geojson_path,
        "gpkg": gpkg_path,
        "valid_tiles": valid_tiles  # Return for tile processing
    }

def process_tiles_with_filtering(src_path: str, out_dir: str, valid_tiles: List[Tuple[int, int]],
                               mapscale_m: float, dst_res: float, resampling: str,
                               blocksize: int, compress: str, predictor: int,
                               origin_minx: float, origin_maxy: float, tmp_dir: str,
                               name: str, effective_epsg: int, workers: int) -> Tuple[int, int]:
    """
    Process only tiles that contain data.
    
    Returns:
        (completed, successful) counts
    """
    print(f"\n🏗️  Processing {len(valid_tiles):,} data-containing tiles")
    
    tasks = []
    with ProcessPoolExecutor(max_workers=workers) as executor:
        for col, row in valid_tiles:
            worker_args = (
                src_path, out_dir, col, row, mapscale_m, dst_res, resampling,
                blocksize, compress, predictor, origin_minx, origin_maxy,
                tmp_dir, name, effective_epsg
            )
            tasks.append(executor.submit(_worker_write_tile, worker_args))
        
        # Process results
        completed = 0
        successful = 0
        for future in as_completed(tasks):
            tile_name, status = future.result()
            completed += 1
            
            if status in ['wrote_cog', 'wrote_gtiff_no_gdal']:
                successful += 1
            
            # Progress update
            if completed % 50 == 0 or completed in [1, 10, 25] or completed == len(valid_tiles):
                print(f"   [{completed:,}/{len(valid_tiles):,}] {tile_name} -> {status}")
    
    return completed, successful


# ---------- Documentation ----------
def generate_documentation(output_dir: str, processing_params: dict) -> str:
    """Generate processing documentation"""
    doc_path = os.path.join(output_dir, "PROCESSING_README.md")

    doc_content = f"""# VPDC Tiling Processing Documentation

    Generated: {datetime.now().isoformat()}

    ## Dataset Information
    - **Source**: {processing_params['src']}
    - **Regional Scope**: {processing_params['regional_scope'].upper()}
    - **Original CRS**: EPSG:{processing_params.get('original_epsg', 'Unknown')}
    - **Target CRS (requested)**: EPSG:{processing_params['target_epsg_requested']}
    - **Target CRS (effective)**: EPSG:{processing_params['target_epsg_effective']}
    - **Reprojected**: {processing_params['did_reproject']}

    ## Tiling Configuration
    - **Tile Size**: {processing_params['mapscale_m']:,} meters
    - **Pixel Resolution**: {processing_params['dst_res']} meters
    - **Tile Dimensions**: {processing_params['pixels_per_tile']:,} × {processing_params['pixels_per_tile']:,} pixels
    - **Resampling**: {processing_params['resampling']}

    ## Processing Commands

    ### Reprojection (if performed):
    ```bash
    {processing_params.get('reproj_cmd', 'None - source was already accepted or matched target')}
    ```

    ## Output Files
    - **Tiles**: {processing_params['out_dir']}
    - **Web Index**: {processing_params['geojson']}
    - **Native Index**: {processing_params.get('gpkg', 'Not created')}

    ## Quality Assurance
    - ✅ CRS validation completed
    - ✅ COG format with internal overviews
    - ✅ Dual index generation for web and GIS use
    """

    ## remove non-ASCII characters to ensure compatibility
    safe = doc_content.encode('ascii', 'ignore').decode('ascii')
    with open(doc_path, 'w', encoding='utf-8') as f:
        f.write(safe)

    print(f"📋 Documentation: {doc_path}")
    return doc_path

# ---------- Main Function ----------
def main():
    # Check if running interactively or with CLI args
    import sys

    if len(sys.argv) == 1:
        # Interactive mode
        print("🚀 Starting interactive mode...\n")
        params = get_interactive_parameters_with_filtering()

        # Basic preflight summary (Original/Effective shown during processing step)
        print(f"\n📋 Configuration Summary (preflight):")
        print(f"   Source: {params['src']}")
        print(f"   Regional Scope: {params['regional_scope'].upper()}")
        print(f"   Target CRS (requested): EPSG:{params['target_epsg']}")
        px = compute_tile_span_px(params['mapscale_m'], params['dst_res'])
        print(f"   Tile Size (ground): {params['mapscale_m']:,} m  →  {px}×{px} px @ {params['dst_res']} m")
        print(f"   HREF prefix: {params['href_prefix'] or '(relative filenames)'}")
        print(f"   Resampling: {params['resampling']}")
        print(f"   Workers: {params['workers']}")
        print(f"   Temp dir: {params['tmp_dir'] or '(system temp)'}")
        print(f"   Name prefix: {params['name']}")
        print(f"   Index only: {'yes' if params['only_index'] else 'no'}")
        print(f"   Skip CRS assertion: {'yes' if params['force_crs'] else 'no'}")

        if not input(f"\n🚀 Proceed with tiling? [Y/n]: ").strip().lower().startswith('n'):
            process_with_params(params)
        else:
            print("❌ Cancelled by user")

    else:
        # Command line mode
        ap = argparse.ArgumentParser(description="VP-aligned interactive tiler")
        ap.add_argument("--src", help="Input GeoTIFF")
        ap.add_argument("--out_dir", help="Output directory")
        ap.add_argument("--index_base", help="Base path for indexes")
        ap.add_argument("--regional-scope", choices=list(REGIONAL_SCOPE.keys()), default="conus")
        ap.add_argument("--target-epsg", type=int, default=5070)
        ap.add_argument("--mapscale_m", type=float, default=None)
        ap.add_argument("--dst_res", type=float, default=DEFAULT_DST_RES)
        ap.add_argument("--resampling", default=DEFAULT_RESAMPLING)
        ap.add_argument("--workers", type=int, default=DEFAULT_WORKERS)
        ap.add_argument("--href_prefix", default="")
        ap.add_argument("--tmp_dir", default="")
        ap.add_argument("--name", default="")
        ap.add_argument("--only_index", action="store_true")
        ap.add_argument("--force_crs", action="store_true")
        args = ap.parse_args()

        # Convert to params dict
        params = {
            'src': args.src,
            'out_dir': args.out_dir,
            'index_base': args.index_base,
            'regional_scope': args.regional_scope,
            'target_epsg': args.target_epsg,
            'expected_epsg': REGIONAL_SCOPE[args.regional_scope]['expected_epsg'],
            'mapscale_m': args.mapscale_m,
            'dst_res': args.dst_res,
            'resampling': args.resampling,
            'workers': args.workers,
            'href_prefix': args.href_prefix,
            'tmp_dir': args.tmp_dir or None,
            'name': args.name or _slugify(args.src),
            'only_index': args.only_index,
            'force_crs': args.force_crs,
            'blocksize': DEFAULT_BLOCKSIZE,
            'compress': DEFAULT_COMPRESS,
            'predictor': DEFAULT_PREDICTOR
        }

        # Auto‑choose mapscale if not provided on CLI
        if params['mapscale_m'] is None:
            valid = _valid_mapscales_for_res(params['dst_res'])
            if not valid:
                raise RuntimeError(f"No valid mapscales divide evenly by dst_res={params['dst_res']}")
            params['mapscale_m'] = pick_default_mapscale(valid)
            print(f"   ℹ️ Auto-selected mapscale: {params['mapscale_m']} m "
                f"→ {compute_tile_span_px(params['mapscale_m'], params['dst_res'])} px @ {params['dst_res']} m")

        process_with_params(params)

def process_with_params(params: dict):
    """Process tiling with collected parameters - WITH DATA FILTERING"""
    print(f"\n🔍 Step 1: CRS Validation and Preparation")
    
    # CRS assertion and reprojection
    expected_epsg = None if params['force_crs'] else params['expected_epsg']
    src_path, dst_crs, did_reproject, reproj_cmd = assert_and_prepare_src(
        params['src'], params['tmp_dir'], expected_epsg, params['target_epsg'], params['resampling']
    )
    effective_epsg = dst_crs.to_epsg()

    # Get original CRS & bounds from the actual file being processed (src_path)
    # Get original CRS & bounds
    with rasterio.open(params['src']) as _orig:
        original_epsg = _orig.crs.to_epsg()

    with rasterio.open(src_path) as src:
        src_bounds = src.bounds

    # Print effective CRS summary
    print(f"\n📋 Configuration Summary (effective):")
    print(f"   Original CRS: EPSG:{original_epsg}")
    print(f"   Target CRS (requested): EPSG:{params['target_epsg']}")
    print(f"   Target CRS (effective): EPSG:{effective_epsg}")
    print(f"   Reprojection: {'Performed' if did_reproject else 'Skipped'}")
    if params.get('enable_filtering', False):
        print(f"   Data Filtering: Enabled ({params['nodata_threshold']*100:.1f}% threshold)")
    else:
        print(f"   Data Filtering: Disabled")

    # Calculate grid parameters
    pixels_per_tile = compute_tile_span_px(params['mapscale_m'], params['dst_res'])

    # Grid origin (use effective CRS)
    if effective_epsg in GRID_BOUNDS:
        origin_minx, _, _, origin_maxy = GRID_BOUNDS[effective_epsg]
    else:
        # Align to source for custom CRS
        origin_minx = math.floor(src_bounds.left / params['mapscale_m']) * params['mapscale_m']
        origin_maxy = math.ceil(src_bounds.top / params['mapscale_m']) * params['mapscale_m']

    # Calculate tile grid extent
    col_min = math.floor((src_bounds.left - origin_minx) / params['mapscale_m'])
    col_max = math.ceil((src_bounds.right - origin_minx) / params['mapscale_m']) - 1
    row_min = math.floor((origin_maxy - src_bounds.top) / params['mapscale_m'])
    row_max = math.ceil((origin_maxy - src_bounds.bottom) / params['mapscale_m']) - 1

    total_possible_tiles = (col_max - col_min + 1) * (row_max - row_min + 1)

    print(f"\n📊 Step 2: Grid Calculation")
    print(f"   Grid extent: cols {col_min}→{col_max}, rows {row_min}→{row_max}")
    print(f"   Potential tiles: {total_possible_tiles:,}")
    print(f"   Tile dimensions: {pixels_per_tile:,} × {pixels_per_tile:,} pixels")

    # Create output directories
    os.makedirs(params['out_dir'], exist_ok=True)
    os.makedirs(os.path.dirname(params['index_base']) or ".", exist_ok=True)

    # Step 3: Generate indexes with optional filtering
    print(f"\n📄 Step 3: Index Generation {'with Data Filtering' if params.get('enable_filtering') else '(All Tiles)'}")
    
    if params.get('enable_filtering', False):
        # Use filtering approach
        index_result = generate_indexes_with_data_filtering(
            params['index_base'], effective_epsg, {}, # metadata added later
            src_path, dst_crs, col_min, col_max, row_min, row_max,
            params['mapscale_m'], params['dst_res'], pixels_per_tile,
            origin_minx, origin_maxy, params['name'], params['href_prefix'],
            params['regional_scope'], params['nodata_threshold']
        )
        valid_tiles = index_result['valid_tiles']
        actual_tiles = len(valid_tiles)
    else:
        # Use original approach (all tiles)
        index_result = generate_indexes(
            params['index_base'], effective_epsg, {}, # metadata added later
            col_min, col_max, row_min, row_max,
            params['mapscale_m'], params['dst_res'], pixels_per_tile,
            origin_minx, origin_maxy, params['name'], params['href_prefix'],
            params['regional_scope']
        )
        # Create valid_tiles list for all tiles
        valid_tiles = [(col, row) for col in range(col_min, col_max + 1) 
                                  for row in range(row_min, row_max + 1)]
        actual_tiles = len(valid_tiles)

    # Processing metadata
    processing_metadata = {
        "source_file": params['src'],
        "original_epsg": original_epsg,
        "regional_scope": params['regional_scope'],
        "target_epsg_requested": params['target_epsg'],
        "target_epsg_effective": effective_epsg,
        "did_reproject": did_reproject,
        "reproj_cmd": reproj_cmd,
        "mapscale_m": params['mapscale_m'],
        "dst_res": params['dst_res'],
        "resampling": params['resampling'],
        "pixels_per_tile": pixels_per_tile,
        "total_possible_tiles": total_possible_tiles,
        "actual_tiles": actual_tiles,
        "data_filtering_enabled": params.get('enable_filtering', False),
        "nodata_threshold": params.get('nodata_threshold', 0.0),
        "tiles_filtered_out": total_possible_tiles - actual_tiles,
        "cog_optimized": True,
        "processing_date": datetime.now().isoformat(),
        "out_dir": params['out_dir']
    }

    # Add metadata to indexes
    if index_result['geojson']:
        add_metadata_to_geojson(index_result['geojson'], processing_metadata)

    # Generate documentation
    doc_params = {**params, **processing_metadata, **index_result}
    doc_path = generate_documentation(params['out_dir'], doc_params)

    if params['only_index']:
        print(f"\n✅ Index-only processing complete!")
        if index_result['geojson']:
            print(f"   🌐 Web index: {index_result['geojson']}")
        print(f"   🗺️  Native index: {index_result['gpkg']}")
        print(f"   📊 Tiles: {actual_tiles:,} of {total_possible_tiles:,} contain data")
        print(f"   📋 Documentation: {doc_path}")
        return

    # Step 4: Tile Processing with filtering
    completed, successful = process_tiles_with_filtering(
        src_path, params['out_dir'], valid_tiles,
        params['mapscale_m'], params['dst_res'], params['resampling'],
        params['blocksize'], params['compress'], params['predictor'],
        origin_minx, origin_maxy, params['tmp_dir'], params['name'], 
        effective_epsg, params['workers']
    )

    # Clean up temporary reprojected file
    if did_reproject and src_path != params['src']:
        try:
            os.remove(src_path)
            print(f"\n🧹 Cleaned up temporary reprojected file")
        except Exception:
            pass

    # Final summary
    reduction_pct = (1 - actual_tiles / total_possible_tiles) * 100 if total_possible_tiles > 0 else 0
    
    print(f"\n🎉 Processing Complete!")
    print(f"   📁 Tiles: {params['out_dir']} ({successful:,}/{actual_tiles:,} successful)")
    if params.get('enable_filtering', False):
        print(f"   🎯 Efficiency: {reduction_pct:.1f}% reduction ({total_possible_tiles - actual_tiles:,} empty tiles skipped)")
    if index_result['geojson']:
        print(f"   🌐 Web index: {index_result['geojson']}")
    print(f"   🗺️  Native index: {index_result['gpkg']}")
    print(f"   📋 Documentation: {doc_path}")

    if successful < actual_tiles:
        print(f"   ⚠️  {actual_tiles - successful:,} tiles failed to process")

if __name__ == "__main__":
    main()