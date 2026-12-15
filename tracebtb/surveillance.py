"""
    TraceBTB surveillance functions.
    Triage of new badger samples by location, before culture/sequencing.
    Created Oct 2026
    Copyright (C) Damien Farrell

"""

import os
from datetime import datetime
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

RECENT_YEARS = 3
THRESHOLD = 6.0

GRID_COLS = ['count', 'n_herds', 'spat_disp', #'shannon_diversity',
             'goods_coverage', 'adj_goods_coverage']

# PM table settings. ASSUMPTION: same coordinate columns/CRS as the meta table
PM_X_COL = 'X_COORD'
PM_Y_COL = 'Y_COORD'
PM_CRS = IRISH_GRID
PM_COLUMNS = ['pm_id', 'Year', 'HERD_NO', 'result']

SCORE_RADIUS = 10000 #m, local window for context counts and point coverage (~ one grid cell)
MIN_ISOLATES = 5
ADJ_K = 0.2
MAX_SCORE = 10       #scores run from 0 to MAX_SCORE

PM_RADIUS = 2000      #m, radius for the local badger PM positives
PM_PRIOR_N = 5        #pseudo-count for the displayed positive rate only
PM_RESULTS = ('positive', 'negative')

PM_LO = 0.5   #weight limits (to tune)
PM_HI = 1.5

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

def adjusted_goods_coverage(goods, n_herds, spat_disp, k=ADJ_K):
    """Adjusted Good's coverage, same formula as in tools.grid_metrics"""

    return goods * (1 - np.exp(-k * n_herds)) * spat_disp

def neighbourhood_metrics(pt, meta, radius=SCORE_RADIUS, min_isolates=MIN_ISOLATES,
                          strain_col='short_name'):
    """
    Sampling metrics for the circular window around a point. This is the point
    equivalent of the grid cell metrics so it avoids hard cell edges.
    Uses tools.calculate_goods_coverage and tools.calculate_spatial_dispersion
    (the window takes the place of the hex cell). All species are used, as
    for the grid.
    Args:
        pt: shapely Point in Irish Grid
        meta: geodataframe of sequenced isolates, needs HERD_NO and strain_col
        radius: window radius in metres
        min_isolates: below this goods coverage is not defined (NaN)
    Returns: dict
    """

    d = meta.geometry.distance(pt)
    local = meta[d <= radius].dropna(subset=[strain_col])
    out = {'score_radius_m': radius,
           'nearest_seq_km': d.min() / 1000 if d.notnull().any() else np.nan,
           'nbhd_isolates': len(local), 'nbhd_herds': local['HERD_NO'].nunique(),
           'nbhd_strains': local[strain_col].nunique(), 'nbhd_singletons': 0,
           'nbhd_goods_coverage': np.nan, 'nbhd_spat_disp': np.nan,
           'nbhd_adj_goods_coverage': np.nan}
    if len(local) == 0:
        return out
    counts = local[strain_col].value_counts()
    out['nbhd_singletons'] = int((counts == 1).sum())
    if len(local) >= min_isolates:
        goods = tools.calculate_goods_coverage(counts)
        disp = tools.calculate_spatial_dispersion(local, pt.buffer(radius))
        out['nbhd_goods_coverage'] = goods
        out['nbhd_spat_disp'] = disp
        out['nbhd_adj_goods_coverage'] = adjusted_goods_coverage(goods, out['nbhd_herds'], disp)
    return out

def _nearby(gdf, pt, radius):
    """Subset of points gdf within radius (m) of pt, and nearest distance in km"""

    if gdf is None or len(gdf) == 0:
        return gdf, np.nan
    d = gdf.geometry.distance(pt)
    nearest = d.min() / 1000 if d.notnull().any() else np.nan
    return gdf[d <= radius], nearest

def get_location_context(pt, meta, grid, pm=None, radius=SCORE_RADIUS, pm_radius=PM_RADIUS):
    """
    Gather everything we know about a location.
    Args:
        pt: shapely Point in Irish Grid (EPSG:29902)
        meta: geodataframe of sequenced isolates (all species)
        grid: hex grid with metrics (the 'ireland_grid' in the project file)
        pm: badger post mortem table (geodataframe)
        radius: local neighbourhood radius in metres, for the context counts and
            point coverage window (about the size of a grid cell)
        pm_radius: radius in metres for the badger PM positives
    Returns: dict
    """

    ctx = {'x': pt.x, 'y': pt.y, 'radius_m': radius,
           'in_ireland': bool(tools.ireland_mask.contains(pt))}
    # Grid cell the point falls in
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

    # Sequenced isolates nearby (within radius)
    badger = meta[meta.Species == 'Badger']
    cattle = meta[meta.Species == 'Bovine']
    nb, ctx['nearest_badger_seq_km'] = _nearby(badger, pt, radius)
    nc, _ = _nearby(cattle, pt, radius)
    ctx['n_badger_seq_near'] = len(nb)
    ctx['n_cattle_seq_near'] = len(nc)
    local = pd.concat([nb, nc])
    ctx['n_strains_local'] = local['short_name'].nunique() if 'short_name' in local else np.nan

    #previous 3 years sequencing
    ctx.update(recent_sequencing(pt, meta, radius=radius))

    # Sequenced isolates within the grid cell itself
    if cell is not None:
        ctx['n_badger_seq_cell'] = int(badger.geometry.within(cell.geometry).sum())
        ctx['n_cattle_seq_cell'] = int(cattle.geometry.within(cell.geometry).sum())
    else:
        ctx['n_badger_seq_cell'] = ctx['n_cattle_seq_cell'] = 0

    # Point-based coverage metrics, same window as the local counts
    ctx.update(neighbourhood_metrics(pt, meta, radius=radius))

    # Badger PM positives in the (smaller) PM radius
    ctx.update(pm_context(pm, pt, radius=pm_radius))
    return ctx

def pm_context(pm, pt, radius=PM_RADIUS, prior_n=PM_PRIOR_N):
    """
    Percentage of positive badger PMs within radius of pt. The local rate is
    shrunk towards the overall rate of the table, (pos + prior_n*base) / (n + prior_n),
    so a few badgers can't swing it. With no nearby badgers it equals the overall rate.
    Returns dict of pm_* keys for the ctx.
    """

    out = {'pm_radius_m': radius, 'pm_n_tested': 0, 'pm_n_positive': 0, 'pm_base_rate': np.nan,
           'pm_pos_rate_raw': np.nan, 'pm_pos_rate': np.nan}
    if pm is None or len(pm) == 0 or 'result' not in pm.columns:
        return out
    res = pm['result'].astype(str).str.strip().str.lower()
    keep = res.isin(PM_RESULTS)
    pm, res = pm[keep], res[keep]
    if len(pm) == 0:
        return out
    base = float((res == 'positive').mean())
    near = (pm.geometry.distance(pt) <= radius).values
    n, pos = int(near.sum()), int((res[near] == 'positive').sum())
    out.update({'pm_n_tested': n, 'pm_n_positive': pos, 'pm_base_rate': base,
                'pm_pos_rate_raw': pos / n if n else np.nan,
                'pm_pos_rate': (pos + prior_n * base) / (n + prior_n)})
    return out

def pm_tables(pm, pt, radius=PM_RADIUS):
    """
    PM derived tables aorund a point.
    """

    out = {}
    near = (pm.geometry.distance(pt) <= radius).values
    pm_near = pm[near]
    pos = pm_near[pm_near['result'].str.lower() == 'positive']
    per_year = pos.groupby('Year').size()

    if len(per_year):
        per_year = per_year.reindex(range(int(per_year.index.min()),
                                          int(per_year.index.max()) + 1),
                                    fill_value=0)   # keep empty years as zero
    out['pm_pos_by_year'] = per_year      # pd.Series indexed by year
    return out

def recent_sequencing(pt, meta, radius=SCORE_RADIUS, years=RECENT_YEARS, year_col='Year',
                      ref_year=None):
    """
    How recently has anything been sequenced around a point?
    Counts isolates (all species) within radius whose Year is in the last `years`
    calendar years counted back from ref_year, i.e. Year >= ref_year - years + 1.
    ref_year defaults to the latest Year in meta (the end of the sequencing data),
    NOT today's date, so a lag in sequencing doesn't make every area look stale.
    Isolates with no Year are not counted as recent. If meta has no usable Year
    data the counts are NaN and the rule can't fire.
    Returns: dict of recent_* keys for the ctx
    """

    out = {'recent_years': years, 'recent_ref_year': np.nan, 'recent_cutoff_year': np.nan,
           'recent_n': np.nan, 'last_seq_year': np.nan}
    if year_col not in meta.columns:
        return out
    yr = pd.to_numeric(meta[year_col], errors='coerce')
    if ref_year is None:
        ref_year = yr.max()
    if pd.isna(ref_year):
        return out
    cutoff = int(ref_year) - years + 1
    near = (meta.geometry.distance(pt) <= radius).values
    local_years = yr[near].dropna()
    out.update({'recent_ref_year': int(ref_year), 'recent_cutoff_year': cutoff,
                'recent_n': int((local_years >= cutoff).sum()),
                'last_seq_year': int(local_years.max()) if len(local_years) else np.nan})
    return out

#scoring functions. Each takes ctx (from get_location_context) and returns
#{'score': 0-100 priority, 'reasons': [str, ..]}. Add new ones to SCORERS
#and pass to compute_priority(ctx, scorer=...)

def score_point_coverage(ctx):
    """
    Priority from the adjusted Good's coverage in the window around the point.
    priority = 100 * (1 - adjusted coverage). A window with too few isolates has
    undefined coverage and is treated as unsampled (coverage 0).
    """

    n, r = ctx['nbhd_isolates'], ctx['score_radius_m'] / 1000
    adj = ctx['nbhd_adj_goods_coverage']
    if pd.isna(adj):
        coverage = 0.0
        reason = (f"Only {n} sequenced isolates within {r:g} km (minimum {MIN_ISOLATES}). "
                  "Coverage is undefined so treated as unsampled.")
    else:
        coverage = float(adj)
        reason = (f"Adjusted Good's coverage within {r:g} km is {coverage:.2f} "
                  f"({n} isolates, {ctx['nbhd_herds']} herds/setts, {ctx['nbhd_strains']} strains, "
                  f"{ctx['nbhd_singletons']} singletons).")
    return {'score': 10 * (1 - coverage), 'reasons': [reason]}

def score_grid_cell(ctx):
    """Priority from the adjusted Good's coverage of the grid cell containing the point"""

    adj = ctx['adj_goods_coverage']
    if pd.isna(adj):
        coverage = 0.0
        reason = (f"Grid cell {ctx['grid_id']} has only {int(ctx['count'])} sequenced "
                  "isolates. Coverage is undefined so treated as unsampled.")
    else:
        coverage = float(adj)
        reason = f"Adjusted Good's coverage of grid cell {ctx['grid_id']} is {coverage:.2f}."
    return {'score': 10 * (1 - coverage), 'reasons': [reason]}

def pm_adjustment(ctx, lo=PM_LO, hi=PM_HI):
    """
    Multiplier (lo to hi) from local badger PM prevalence: weight = local positive
    rate / overall positive rate of the PM table, limited to [lo, hi]. The local rate
    is shrunk towards the overall rate (see pm_context), so areas with few or no
    tested badgers get a weight close to 1. 1.0 if there is no PM data.
    Higher local prevalence raises the score.
    """

    base, rate = ctx.get('pm_base_rate', np.nan), ctx.get('pm_pos_rate', np.nan)
    if pd.isna(base) or base == 0 or pd.isna(rate):
        return 1.0
    return float(np.clip(rate / base, lo, hi))

def compute_priority(ctx, scorer=score_point_coverage, pm_adjust=True):
    """
    Priority for a location using a pluggable scoring function, optionally weighted
    by local badger PM positivity. RULE: if nothing has been sequenced within the
    window in the last RECENT_YEARS years the score is MAX_SCORE regardless of
    coverage or PM weighting.
    Args:
        ctx: dict from get_location_context
        scorer: function(ctx) -> {'score': 0-MAX_SCORE, 'reasons': [..]}, see SCORERS
        pm_adjust: apply the PM weighting if True
    Returns: dict with score (0-MAX_SCORE, or None if outside the grid), status
             ('YES' if score >= STATUS_THRESHOLD else 'NO', 'N/A' if no score),
             base_score (scorer output before the PM weighting and the rule),
             pm_weight, no_recent_seq (True if the rule fired), reasons, scorer name
    """

    if ctx['grid_id'] is None:
        return {'score': None, 'status': 'N/A', 'base_score': None, 'pm_weight': None,
                'no_recent_seq': None, 'scorer': scorer.__name__,
                'reasons': ['Location is outside the sampling grid (not on land in Ireland?)']}
    res = scorer(ctx)
    reasons = list(res['reasons'])
    r = f"{ctx['radius_m']/1000:g} km"
    reasons.append(f"{ctx['n_badger_seq_near']} sequenced badgers and "
                   f"{ctx['n_cattle_seq_near']} sequenced cattle within {r}.")

    #rule: nothing sequenced nearby in the last few years means top priority
    forced = pd.notna(ctx['recent_n']) and ctx['recent_n'] == 0
    if forced:
        last = ctx['last_seq_year']
        reasons.insert(0, f"No isolates sequenced within {r} since {ctx['recent_cutoff_year']} "
                          f"(last {ctx['recent_years']} years of data, to {ctx['recent_ref_year']}; "
                          f"latest here: {'none' if pd.isna(last) else int(last)}). "
                          f"Top priority.")

    #weight by local PM positivity (not applied when the rule fires or pm_adjust is off)
    w = pm_adjustment(ctx) if (pm_adjust and not forced) else 1.0
    pr = f"{ctx['pm_radius_m']/1000:g} km"
    if ctx['pm_n_tested']:
        msg = f"{ctx['pm_n_positive']}/{ctx['pm_n_tested']} badger PMs positive within {pr}"
    else:
        msg = f"No tested badger PMs within {pr}"
    if forced:
        msg += " (weighting not applied, top priority rule)."
    elif pm_adjust:
        msg += f", score weight x{w:.2f}."
    else:
        msg += " (PM weighting off)."
    reasons.append(msg)

    score = MAX_SCORE if forced else float(np.clip(res['score'] * w, 0, MAX_SCORE))
    status = 'YES' if score >= THRESHOLD else 'NO'
    return {'score': score, 'status': status, 'base_score': res['score'], 'pm_weight': w,
            'no_recent_seq': bool(forced), 'reasons': reasons, 'scorer': scorer.__name__}