"""
    TraceBTB surveillance functions.
    Triage of new badger samples by location, before culture/sequencing.
    Created Oct 2026
    Copyright (C) Damien Farrell

"""

import os
import base64
from functools import lru_cache
import numpy as np
import pandas as pd
import geopandas as gpd
from shapely.geometry import Point

from tracebtb import core, tools

module_path = os.path.dirname(os.path.abspath(__file__))
data_path = os.path.join(module_path,'data')

IRISH_GRID = 'EPSG:29902'
WEB_MERCATOR = 'EPSG:3857'

#coordinate systems the user can enter a location in:
#label: (epsg, x label, y label, step, decimals to show)
INPUT_CRS = {
    'Irish Grid (EPSG:29902)': (IRISH_GRID, 'Easting', 'Northing', 1, 0),
    'ITM (EPSG:2157)': ('EPSG:2157', 'Easting', 'Northing', 1, 0),
    'Lat/Lon (EPSG:4326)': ('EPSG:4326', 'Longitude', 'Latitude', 0.001, 6),
}
DEFAULT_INPUT_CRS = 'Irish Grid (EPSG:29902)'

THRESHOLD = 2

GRID_COLS = ['count', 'n_herds', 'spat_disp', #'shannon_diversity',
             'goods_coverage', 'adj_goods_coverage']

# PM table settings. ASSUMPTION: same coordinate columns/CRS as the meta table
PM_X_COL = 'X_COORD'
PM_Y_COL = 'Y_COORD'
PM_CRS = IRISH_GRID
PM_COLUMNS = ['pm_id', 'Year', 'HERD_NO', 'result']


def empty_pm_table():
    """Empty badger PM table with the expected columns"""

    return gpd.GeoDataFrame(pd.DataFrame(columns=PM_COLUMNS),
                            geometry=gpd.GeoSeries([], crs=IRISH_GRID), crs=IRISH_GRID)

def load_sett_table(path):
    """
    Load the table of badger setts.
    """

    if not path or not os.path.exists(path):
        return empty_pm_table()
    df = pd.read_csv(path, dtype={'SETT': str})
    df['LAT'] = pd.to_numeric(df['LAT'], errors='coerce')
    df['LONG'] = pd.to_numeric(df['LONG'], errors='coerce')
    nocoords = df['LAT'].isnull() | df['LONG'].isnull()
    df = df[~nocoords].copy()
    gdf = gpd.GeoDataFrame(df, geometry=gpd.points_from_xy(df['LONG'], df['LAT']),
                           crs='EPSG:4326').to_crs(IRISH_GRID)
    return gdf.reset_index(drop=True)

def load_badger_pm_table(path=None):
    """
    Load the table of previous badger post mortem results (where badgers were
    taken from). Expects a csv with columns:
        SAMPLE, ID, SETT, YEAR, RESULT, LAT, LONG, County (plus others, kept as is)
    LAT/LONG are WGS84 decimal degrees. Returns a GeoDataFrame in Irish Grid
    (EPSG:29902) with standard columns pm_id, Year, HERD_NO (the sett number)
    and result, which the map hover and scoring use. If no file is given an
    empty table is returned so the app still runs.
    Rows without coordinates are dropped. Rows that fall outside the Ireland
    county boundaries (bad coordinates?) are kept but flagged in 'in_ireland'.
    """

    if not path or not os.path.exists(path):
        return empty_pm_table()
    df = pd.read_csv(path, dtype={'SETT': str, 'SAMPLE': str})
    df['LAT'] = pd.to_numeric(df['LAT'], errors='coerce')
    df['LONG'] = pd.to_numeric(df['LONG'], errors='coerce')
    nocoords = df['LAT'].isnull() | df['LONG'].isnull()
    if nocoords.any():
        print(f'badger PM table: dropped {nocoords.sum()} rows with no coordinates')
    df = df[~nocoords].copy()
    df = df.rename(columns={'SAMPLE': 'pm_id', 'YEAR': 'Year', 'SETT': 'HERD_NO',
                            'RESULT': 'result'})
    gdf = gpd.GeoDataFrame(df, geometry=gpd.points_from_xy(df['LONG'], df['LAT']),
                           crs='EPSG:4326').to_crs(IRISH_GRID)
    gdf['in_ireland'] = gdf.geometry.within(tools.ireland_mask)
    if (~gdf['in_ireland']).any():
        print(f"badger PM table: {(~gdf['in_ireland']).sum()} rows outside Ireland, check coordinates")
    return gdf.reset_index(drop=True)

def _nearby(gdf, pt, radius):
    """Subset of points gdf within radius (m) of pt, and nearest distance in km"""

    if gdf is None or len(gdf) == 0:
        return gdf, np.nan
    d = gdf.geometry.distance(pt)
    nearest = d.min() / 1000 if d.notnull().any() else np.nan
    return gdf[d <= radius], nearest

def get_location_context(pt, meta, grid, pm=None, radius=4000):
    """
    Gather everything we know about a location.
    Args:
        pt: shapely Point in Irish Grid (EPSG:29902)
        meta: geodataframe of sequenced isolates (all species)
        grid: hex grid with metrics (the 'ireland_grid' in the project file)
        pm: badger post mortem table (geodataframe)
        radius: local neighbourhood radius in metres
    Returns: dict
    """

    ctx = {'x': pt.x, 'y': pt.y, 'radius_m': radius,
           'in_ireland': bool(tools.ireland_mask.contains(pt))}

    #grid cell the point falls in
    cell = None
    if grid is not None and len(grid) > 0:
        hit = grid[grid.geometry.contains(pt)]
        if len(hit) > 0:
            cell = hit.iloc[0]
    ctx['grid_id'] = None if cell is None else cell.get('grid_id')
    ctx['County'] = None if cell is None else cell.get('County')
    for col in GRID_COLS:
        val = np.nan if cell is None else cell.get(col, np.nan)
        ctx[col] = float(val) if pd.notna(val) else np.nan

    #sequenced isolates nearby
    badger = meta[meta.Species == 'Badger']
    cattle = meta[meta.Species == 'Bovine']
    nb, ctx['nearest_badger_seq_km'] = _nearby(badger, pt, radius)
    nc, _ = _nearby(cattle, pt, radius)
    ctx['n_badger_seq_near'] = len(nb)
    ctx['n_cattle_seq_near'] = len(nc)

    #sequenced isolates within the grid cell itself (cell is None if outside the grid)
    if cell is not None:
        ctx['n_badger_seq'] = int(badger.geometry.within(cell.geometry).sum())
        ctx['n_cattle_seq'] = int(cattle.geometry.within(cell.geometry).sum())
    else:
        ctx['n_badger_seq'] = ctx['n_cattle_seq_cell'] = 0

    local = pd.concat([nb, nc])
    ctx['n_strains_local'] = local['short_name'].nunique() if 'short_name' in local else np.nan

    #badger PM records nearby
    npm, ctx['nearest_pm_km'] = _nearby(pm, pt, radius)
    ctx['n_pm'] = 0 if npm is None else len(npm)
    return ctx

def pm_adjustment(ctx):
    """
    PLACEHOLDER. How the PM records should change the score (points added to
    the 0-10 score, can be negative). e.g. many PM badgers nearby but few
    sequenced might raise priority. Not decided yet so no effect for now.
    """
    if ctx['n_badger_seq']==0:
        return 10
    return 0

def compute_priority(ctx):
    """
    Scoring for badger - separate cattle method?
    Currently: priority = 100 * (1 - adjusted Good's coverage of the grid cell),
    i.e. the worse sampled the area the higher the priority. Cells with too
    few isolates have undefined coverage and are treated as unsampled (0).
    Args:
        ctx: dict from get_location_context
    Returns: dict with score (0-100 or None), tier, reasons (list of str)
    """

    if ctx['grid_id'] is None:
        return {'score': None,
                'reasons': ['Location is outside the sampling grid (not on land in Ireland?)']}
    reasons = []
    adj = ctx['adj_goods_coverage']
    if pd.isna(adj):
        coverage = 0.0
        reasons.append(f"Grid cell {ctx['grid_id']} has only {int(ctx['count'])} sequenced "
                       "isolates. Coverage is undefined so treated as unsampled.")
    else:
        coverage = float(adj)
        reasons.append(f"Adjusted Good's coverage of grid cell {ctx['grid_id']} is {coverage:.2f}.")
    reasons.append(f"{ctx['n_badger_seq_near']} sequenced badgers and {ctx['n_cattle_seq_near']} "
                   f"sequenced cattle within {ctx['radius_m']/1000:g} km.")
    if ctx['n_pm']:
        reasons.append(f"{ctx['n_pm']} badger PM records within {ctx['radius_m']/1000:g} km.")
    score = 10 * (1 - coverage) + pm_adjustment(ctx)
    score = float(np.clip(score, 0, 10))
    if score > THRESHOLD:
        status = 'Yes'
    else:
        status = 'No'
    #tier = next(name for threshold, name in TIERS if score >= threshold)
    return {'score': score, 'status': status, 'reasons': reasons}
