#!/usr/bin/env python3

"""
    TraceBTB slide views.
    A simplified, large-font layout of the current dashboard selection, meant for
    presentations and case studies. It is its own panel app (see SlideView) that the
    launcher serves on a separate route and that the main dashboard opens in a new tab.
    Created Oct 2026
    Copyright (C) Damien Farrell
"""

import sys,os,time,uuid
from datetime import date
import platform
from datetime import datetime
import pickle
import glob,io
import json
import math
import pylab as plt
import numpy as np
import pandas as pd
import geopandas as gpd
import seaborn as sns

from bokeh.io import show, curdoc
from bokeh.plotting import figure
from bokeh.models import Range1d, CustomJS, TapTool, Div, ColumnDataSource, LabelSet, HoverTool
from bokeh.events import Tap
from bokeh.layouts import column
import panel as pn
import panel.widgets as pnw

pn.extension('tabulator')
pn.config.throttled = True

from tracebtb import core, tools, plotting, trees, bokeh_plot,  movement

module_path = os.path.dirname(os.path.abspath(__file__)) #path to module
data_path = os.path.join(module_path,'data')
logoimg = os.path.join(module_path, 'logo.png')
iconpath = os.path.join(module_path, 'icons')
home = os.path.expanduser("~")

configpath = os.path.join(home, '.config','tracebtb')


#--------------------------------------------------------------------------
# state shared between the main dashboard session and the slide tab
#--------------------------------------------------------------------------

#The slide tab is a new browser session so it can't see the dashboard's objects.
#The dashboard stores its current selection here (same server process), keyed by a token
#that is also in the url of the slide tab. Entries expire.
SLIDE_STATE = {}
STATE_MAX_AGE = 24 * 3600
STATE_MAX_ITEMS = 200

def new_token():
    return uuid.uuid4().hex

def register_selection(token, index, **options):
    """Store the current selection for the slide tab.
    Args:
        token: key, created once per dashboard session with new_token()
        index: index (sample names) of the selected samples
        options: display settings taken from the dashboard, so they don't need to be set again:
                 colorby (column), tiplabel (column), provider (map background),
                 threshold (snp column used for related isolates, e.g. 'snp5')
    """

    now = time.time()
    SLIDE_STATE[token] = dict(index=list(index), time=now, **options)
    for k in [k for k, v in SLIDE_STATE.items() if now - v['time'] > STATE_MAX_AGE]:
        del SLIDE_STATE[k]
    while len(SLIDE_STATE) > STATE_MAX_ITEMS:
        del SLIDE_STATE[min(SLIDE_STATE, key=lambda k: SLIDE_STATE[k]['time'])]
    return

#--------------------------------------------------------------------------
# settings
#--------------------------------------------------------------------------

#The slide fills the space it is given but not below this, where it stops being readable
MIN_W, MIN_H = 1000, 600
#colour-blind safe categorical colours that stay readable on white. Grey is for 'unknown'/'Other'
PALETTE = ['#0072B2', '#D55E00', '#009E73', '#E69F00', '#CC79A7',
           '#56B4E9', '#7B3294', '#8C510A', '#01665E', '#B2182B']
GREY = '#999999'
PANEL_TITLES = {'map': 'Selected herd(s)', 'related': 'Related isolates',
                'tree': 'Phylogeny', 'mst': 'Minimum spanning tree', 'timeline': 'Movement timeline',
                'overview': 'Location',
                'moves_in': 'Movements into the selected herd(s)',
                'zoom': 'Selected herd(s), zoomed',
                'strain_map': 'Dominant strains', 'strain_bar': 'Strain composition',
                'strain_time': 'Strains over time', 'relatives': 'Closest relatives',
                'snp_km': 'SNPs vs distance', 'footprint': 'Cluster footprint',
                'diversity': 'Local diversity'}

#the panels that describe the region around the herds
REGIONAL_PANELS = ['strain_map', 'strain_bar', 'strain_time', 'relatives', 'snp_km', 'footprint', 'diversity']

#names of the panel toggles where they differ from the figure titles
PANEL_LABELS = {'tree': 'Phylogeny / MST', 'overview': 'Overview map'}

#Cap on the number of samples drawn per panel. NOT ENABLED: None means no limit.
#Set to a number (e.g. 300) to switch it on, or per slide with config['max_samples'].
MAX_SAMPLES = None
#The tree is unreadable above this many tips so it shows a message instead
MAX_TREE_TIPS = 150
#the MST is unreadable above this many nodes
MAX_MST_NODES = 100
#most source herds drawn on the movements map
MAX_FLOWS = 150
CELL_CSS = ':host {min-width: 0; min-height: 0; overflow: hidden;}'
#fewest isolates in a region for the diversity estimate (as in the badger selection tool)
MIN_DIVERSITY_N = 5

DEFAULT_CONFIG = {
    'template': 'default',
    'title': '',                 #blank = built from the herd numbers
    'stats': True,               #the line of numbers under the title
    'titles': True,              #titles on the figures
    'moves_related': False,      #draw movements into the herds on the related isolates map
    'region_km': 20,             #radius of the region view around the herds (km)
    'centre_sep_km': 3,          #herds closer than this share one centre (their centroid)
    'notes': '',
    'font_scale': 1.4,           #multiplies all the font sizes and marker sizes
    'parcels': True,
    'legend': True,
    'parcel_labels': False,
    'max_samples': None,
    'tree_type': 'phylogeny',    #what the tree panel shows: 'phylogeny' or 'mst'
    'moves_years': None,         #only movements in the last n years on the movements map
    #these four come from the main dashboard (see register_selection), these are the fallbacks
    'colorby': 'short_name',
    'tiplabel': 'name',
    'provider': 'CartoDB Positron',
    'threshold': 'snp5',
}

def cap_selection(df, max_n=None):
    """Limit the number of rows drawn. Off unless a limit is given (see MAX_SAMPLES).
    Returns the (possibly smaller) frame and True if it was cut."""

    max_n = max_n or MAX_SAMPLES
    if max_n is None or len(df) <= max_n:
        return df, False
    return df.iloc[:max_n], True

#--------------------------------------------------------------------------
# templates
#--------------------------------------------------------------------------
#A template is a set of components (panels) and a function that places whichever of them
#are switched on on a 12 x 12 grid: (row0, row1, col0, col1). To add a template write a
#slots function, add a panel maker in SlideView.makers if it needs a new component, and
#add an entry to TEMPLATES.

#relative widths of the panels when they share a row
WEIGHTS = {'map': 5, 'tree': 4, 'related': 3, 'moves_in': 7, 'zoom': 5, 'overview': 3, 'timeline': 8,
           'notes': 4}

def place_row(names, rows, weights=WEIGHTS):
    """Share the 12 columns of a row between the panels in proportion to WEIGHTS"""

    if not names:
        return {}
    w = np.array([weights[n] for n in names], dtype=float)
    edges = np.round(np.cumsum(np.r_[0, w]) / w.sum() * 12).astype(int)
    return {n: (*rows, int(edges[i]), int(edges[i + 1])) for i, n in enumerate(names)}

def two_band_slots(panels, top_order):
    """The panels in top_order share the upper band. The lower band holds the timeline,
    with the overview map to its left and the notes to its right, if they are switched on.
    The timeline doesn't have to span the whole slide, which also keeps its long y-axis labels
    away from the maps above. Without a timeline the overview map joins the upper band
    instead, and notes (if any) get a short strip along the bottom."""

    top = [p for p in top_order if p in panels]
    bottom = [p for p in ['overview', 'timeline', 'notes'] if p in panels]
    rows = (8, 12)
    if 'timeline' not in panels:
        if 'overview' in panels:
            top.append('overview')
        bottom = ['notes'] if 'notes' in panels else []
        rows = (10, 12)
    slots = place_row(top, (0, rows[0]) if bottom else (0, 12))
    slots.update(place_row(bottom, rows))
    return slots

def default_slots(panels):
    """Map, tree and related isolates across the top, overview, timeline and notes along the bottom.
    The tree has a wide, full-height column to keep its labels apart."""

    return two_band_slots(panels, ['map', 'tree', 'related'])

def grid_slots(names, r0, r1, c0, c1):
    """Place panels in a block of the grid: stacked if the block is narrow (up to 3 panels),
    side by side if it is wide, in two columns for 4 or more"""

    n = len(names)
    if n == 0:
        return {}
    cut = lambda a, b, k: [int(v) for v in np.round(np.linspace(a, b, k + 1))]
    if n >= 4:
        left = (n + 1) // 2
        mid = (c0 + c1) // 2
        out = grid_slots(names[:left], r0, r1, c0, mid)
        out.update(grid_slots(names[left:], r0, r1, mid, c1))
        return out
    if c1 - c0 <= 6:
        e = cut(r0, r1, n)
        return {nm: (e[i], e[i + 1], c0, c1) for i, nm in enumerate(names)}
    e = cut(c0, c1, n)
    return {nm: (r0, r1, e[i], e[i + 1]) for i, nm in enumerate(names)}

def regional_slots(panels):
    """The strain map takes the left half; the other panels share the right half. Notes
    get a strip along the bottom."""

    notes = 'notes' in panels
    r1 = 10 if notes else 12
    content = [p for p in REGIONAL_PANELS + ['overview'] if p in panels]
    slots = {}
    rest = content
    if 'strain_map' in content:
        rest = [p for p in content if p != 'strain_map']
        slots['strain_map'] = (0, r1, 0, 6 if rest else 12)
    slots.update(grid_slots(rest, 0, r1, 6 if 'strain_map' in content else 0, 12))
    if notes:
        slots['notes'] = (10, 12, 0, 12)
    return slots

#default_on: the components switched on when the template is chosen (all of them if missing)
TEMPLATES = {
    'default': {'label': 'Default', 'components': ['map', 'related', 'tree', 'overview', 'timeline'],
                'slots': default_slots},
    'regional': {'label': 'Regional view',
                 'components': REGIONAL_PANELS + ['overview'],
                 'default_on': ['strain_map', 'strain_bar', 'strain_time', 'relatives'],
                 'slots': regional_slots},
}

#--------------------------------------------------------------------------
# helpers
#--------------------------------------------------------------------------

def keep_tips(tree, tips):
    """Copy of tree with only the given tips"""

    import copy
    new = copy.deepcopy(tree)
    for tip in new.get_terminals():
        if tip.name not in tips:
            new.prune(tip)
    return new

def as_labels(s):
    """Column as clean text labels (2019 not 2019.0, blanks as 'unknown')"""

    if pd.api.types.is_float_dtype(s) and (s.dropna() % 1 == 0).all():
        s = s.astype('Int64')
    s = s.astype(object).where(s.notna(), 'unknown')
    #plain object dtype: add_legend only draws a legend for dtype object (not pandas 'str')
    return s.astype(str).astype(object)

def style_figure(p, scale, title=None, drop_title=False):
    """Bigger fonts, no toolbar, for reading from a distance. drop_title removes any title."""

    from bokeh.models import Title
    if drop_title:
        p.title = None
        title = None
    if title is not None:
        if p.title is None:
            p.title = Title(text=title)    #figures made without a title have none to set
        else:
            p.title.text = title
    if p.title is not None:
        p.title.text_font_size = f'{18*scale:.0f}px'
        p.title.text_font_style = 'bold'
    p.toolbar_location = None
    #bokeh lines up the plot areas of plots in one layout by default, which squeezes the maps
    #to match the timeline's long y-axis labels. Each panel keeps its own area instead.
    p.frame_align = False
    for ax in p.axis:
        ax.major_label_text_font_size = f'{12*scale:.0f}px'
        ax.axis_label_text_font_size = f'{13*scale:.0f}px'
        ax.axis_label_text_font_style = 'normal'
    if len(p.legend) > 0:
        p.legend.label_text_font_size = f'{12*scale:.0f}px'
        p.legend.title_text_font_size = f'{13*scale:.0f}px'
        p.legend.glyph_height = p.legend.glyph_width = int(14*scale)
        p.legend.background_fill_alpha = 0.85
    return p

_COUNTIES_JSON = None      #county outlines as geojson, made on first use

def to_mercator(x, y, crs='EPSG:29902'):
    """Coordinates in crs to web mercator"""

    from pyproj import Transformer
    t = Transformer.from_crs(crs, 'EPSG:3857', always_xy=True)
    return t.transform(np.asarray(x, dtype=float), np.asarray(y, dtype=float))

#--------------------------------------------------------------------------
# the slide view
#--------------------------------------------------------------------------

class SlideView:
    """
    Slide layout of a selection from the main dashboard. Opened in its own browser
    tab at e.g. /slides?token=<token>, where the token identifies the selection that
    the dashboard stored with register_selection().
    Takes the same project data as the dashboards. Extra keyword args are ignored so
    it can be launched with the same arguments as them.
    """

    def __init__(self, meta, parcels=None, moves=None, lpis_cent=None, snpdist=None,
                 treefile=None, settings=None, **kwargs):

        self.meta = meta
        self.parcels = parcels
        self.moves = moves
        self.lpis_cent = lpis_cent
        self.snpdist = snpdist
        self.settings = settings or {}
        self.tree = self.load_tree(treefile)
        self.token = self.get_token()
        self.state = SLIDE_STATE.get(self.token)
        self.config = dict(DEFAULT_CONFIG)
        self.opts = {}               #display settings from the dashboard
        self.layout = self.setup_widgets()
        self.load_state()
        self.update()
        return

    @staticmethod
    def load_tree(treefile):
        if treefile is None or not os.path.exists(treefile):
            return None
        from Bio import Phylo
        return Phylo.read(treefile, "newick")

    @staticmethod
    def get_token():
        """Token from the page url (?token=...)"""

        args = pn.state.session_args or {}
        val = args.get('token', [b''])[0]
        return val.decode() if isinstance(val, bytes) else str(val)

    def show(self):
        return self.layout

    #widgets

    def setup_widgets(self):
        """Controls on the left, the slide on the right. The slide fills the space
        available, down to MIN_W x MIN_H."""

        sw = {'sizing_mode': 'stretch_width'}
        c = self.config
        self.template_input = pnw.Select(name='Template', value=c['template'],
                                         options={t['label']: k for k, t in TEMPLATES.items()}, **sw)
        self.title_input = pnw.TextInput(name='Title (blank = herd numbers)', **sw)
        self.notes_input = pnw.TextAreaInput(name='Notes (beside the timeline)', height=70, **sw)
        self.panels_input = pnw.CheckBoxGroup(name='Panels', inline=False)
        self.treetype_label = pn.pane.Markdown('Tree panel shows', margin=(0, 10, -8, 10))
        self.treetype_input = pnw.RadioButtonGroup(name='Tree panel shows', value=c['tree_type'],
                                                   options={'Phylogeny': 'phylogeny', 'MST': 'mst'},
                                                   button_type='default', **sw)
        self.fontscale_input = pnw.FloatSlider(name='Font size', value=c['font_scale'], start=0.8, end=2.5, step=0.1, **sw)
        self.parcels_input = pnw.Checkbox(name='Show parcels', value=c['parcels'])
        self.parcellabels_input = pnw.Checkbox(name='Parcel labels', value=c['parcel_labels'])
        self.legend_input = pnw.Checkbox(name='Show legend', value=c['legend'])
        self.stats_input = pnw.Checkbox(name='Show stats line', value=c['stats'])
        self.titles_input = pnw.Checkbox(name='Show figure titles', value=c['titles'])
        self.movesrel_input = pnw.Checkbox(name='Movements on related herds map', value=c['moves_related'])
        self.region_input = pnw.IntSlider(name='Region radius (km)', value=c['region_km'], start=5, end=40,
                                          step=5, **sw)
        self.set_panel_options()
        self.update_btn = pnw.Button(name='Update slide', button_type='primary', **sw)
        self.hide_btn = pnw.Button(name='Hide controls', button_type='light', **sw)
        self.exportall_input = pnw.Checkbox(name='Export all templates (as tabs)', value=False)
        self.download_btn = pnw.FileDownload(callback=self.export_html, filename='slide.html',
                                             label='Download as HTML', button_type='success', **sw)
        self.status_pane = pn.pane.Markdown('', **sw)
        self.template_input.param.watch(self.template_changed, 'value')
        self.update_btn.on_click(self.update)
        self.hide_btn.on_click(self.toggle_controls)

        self.controls = pn.Column(self.template_input, self.title_input,
                                  self.notes_input, self.panels_input, self.treetype_label,
                                  self.treetype_input, self.fontscale_input,
                                  self.parcels_input, self.parcellabels_input, self.legend_input,
                                  self.stats_input, self.titles_input, self.movesrel_input, self.region_input,
                                  self.update_btn, self.exportall_input,
                                  self.download_btn, self.status_pane, width=250)
        self.slide = pn.Column(sizing_mode='stretch_both', min_width=MIN_W, min_height=MIN_H)
        self.sidebar = pn.Column(self.hide_btn, self.controls, width=270)
        return pn.Row(self.sidebar, self.slide, sizing_mode='stretch_both')

    def set_panel_options(self):
        """Panel toggles for the chosen template (all switched on)"""

        t = TEMPLATES[self.template_input.value]
        comps = t['components']
        self.panels_input.options = {PANEL_LABELS.get(k, PANEL_TITLES[k]): k for k in comps}
        self.panels_input.value = list(t.get('default_on', comps))
        #options that only apply to some panels
        self.movesrel_input.visible = 'related' in comps
        self.region_input.visible = any(k in comps for k in REGIONAL_PANELS)
        #the phylogeny/MST switch only means something for templates with a tree panel
        self.treetype_input.visible = self.treetype_label.visible = 'tree' in comps
        return

    def template_changed(self, event=None):
        self.set_panel_options()
        self.update()
        return

    def toggle_controls(self, event=None):
        """Hide the controls to leave only the slide (for presenting)"""

        self.controls.visible = not self.controls.visible
        self.hide_btn.name = 'Hide controls' if self.controls.visible else 'Show controls'
        self.sidebar.width = 270 if self.controls.visible else 130
        return

    def load_state(self, event=None):
        """Read the selection stored for this token and the display settings the dashboard
        sent with it (colour by, tree labels, map background, related isolates level)"""

        self.state = SLIDE_STATE.get(self.token)
        self.opts = {}
        if self.state is None:
            return
        st = self.state
        cols = self.meta.columns
        if st.get('colorby') in cols:
            self.opts['colorby'] = st['colorby']
        if st.get('tiplabel') == 'name' or st.get('tiplabel') in cols:
            self.opts['tiplabel'] = st['tiplabel']
        if st.get('provider') in bokeh_plot.providers:
            self.opts['provider'] = st['provider']
        if st.get('threshold') in cols:
            self.opts['threshold'] = st['threshold']
        return

    def get_config(self):
        """Current settings: defaults, then the dashboard's, then the controls"""

        c = dict(self.config)
        c.update(self.opts)
        #text boxes: value_input is what has been typed so far, value only updates on Enter or
        #when leaving the box, so clicking Update straight after typing could miss it
        typed = lambda w: w.value_input if w.value_input is not None else w.value
        c.update({'template': self.template_input.value,
                  'title': typed(self.title_input), 'stats': self.stats_input.value,
                  'titles': self.titles_input.value, 'moves_related': self.movesrel_input.value,
                  'region_km': self.region_input.value,
                  'notes': typed(self.notes_input), 'panels': list(self.panels_input.value),
                  'tree_type': self.treetype_input.value,
                  'font_scale': self.fontscale_input.value, 'parcels': self.parcels_input.value,
                  'parcel_labels': self.parcellabels_input.value, 'legend': self.legend_input.value})
        if c['colorby'] not in self.meta.columns:
            c['colorby'] = 'Species' if 'Species' in self.meta.columns else self.meta.columns[0]
        return c

    #data

    def get_selected(self):
        """Selected samples from the stored selection"""

        if self.state is None:
            return None
        idx = self.meta.index.intersection(self.state['index'])
        return self.meta.loc[idx].copy()

    def get_related(self, sub, level):
        """All samples in the same cluster (at snp level e.g. 'snp5') as any selected sample"""

        if level not in self.meta.columns:
            return None
        snp_clusts = list(sub[level].dropna())
        return self.meta[self.meta[level].isin(snp_clusts)].copy()

    def set_colors(self, frames, col):
        """Give every frame the same colour for the same value. Values are text; if there
        are more than the palette holds the rarest are grouped as 'Other'."""

        for f in frames:
            f[col] = as_labels(f[col])
        counts = pd.concat([f[col] for f in frames]).value_counts()
        cats = [c for c in counts.index if c != 'unknown']
        if len(cats) > len(PALETTE):
            keep = cats[:len(PALETTE) - 1]
            for f in frames:
                f[col] = f[col].where(f[col].isin(keep + ['unknown']), 'Other')
            cats = keep + ['Other']
        cmap = {c: PALETTE[i] for i, c in enumerate([c for c in cats if c != 'Other'])}
        cmap['Other'] = cmap['unknown'] = GREY
        for f in frames:
            f['color'] = f[col].map(cmap)
        return cmap

    def herd_parcels(self, herds):
        """Parcels of the herds, coloured by herd (as in the main dashboard)"""

        if self.parcels is None:
            return None
        sp = self.parcels[self.parcels.SPH_HERD_N.isin(herds)].copy()
        if len(sp) == 0:
            return None
        cmap = 'tab20' if sp.SPH_HERD_N.nunique() <= 20 else None
        sp['color'], cm = tools.get_color_mapping(sp, 'SPH_HERD_N', cmap)
        return sp

    #panels. each returns a bokeh figure

    def fig(self, p, c, title=None):
        """Style a figure for the slide. No title if titles are switched off or none is given"""

        show = bool(c['titles']) and title is not None
        return style_figure(p, c['font_scale'], title if show else None, drop_title=not show)

    def map_panel(self, sub, parcels, c):
        fs = c['font_scale']
        p = bokeh_plot.plot_selection(sub, parcels if c['parcels'] else None, provider=c['provider'],
                                      col=c['colorby'], legend=c['legend'],
                                      legend_fontsize=int(12*fs), label_fontsize=int(12*fs),
                                      ms=int(11*fs), lw=1.5, labels=c['parcel_labels'] and c['parcels'],
                                      scalebar=True)
        return self.fig(p, c, PANEL_TITLES['map'])

    def zoom_panel(self, sub, parcels, c):
        """Just the selected herds, zoomed to their parcels, larger markers"""

        fs = c['font_scale']
        herds = list(sub.HERD_NO.dropna().unique())
        sp = None
        if parcels is not None and c['parcels']:
            sp = parcels[parcels.SPH_HERD_N.isin(herds)]
            if len(sp) == 0:
                sp = None
        p = bokeh_plot.plot_selection(sub, sp, provider=c['provider'], col=c['colorby'],
                                      legend=False, label_fontsize=int(12*fs),
                                      ms=int(14*fs), lw=3, labels=sp is not None, scalebar=True)
        #fit the view to the herds' land (or just the samples) with some margin
        if len(sub):
            if sp is not None:
                x0, y0, x1, y1 = sp.to_crs('EPSG:3857').total_bounds
            else:
                x0, y0, x1, y1 = sub.to_crs('EPSG:3857').total_bounds
            half = max(x1 - x0, y1 - y0, 600) / 2 * 1.3
            cx, cy = (x0 + x1) / 2, (y0 + y1) / 2
            p.x_range = Range1d(cx - half, cx + half)
            p.y_range = Range1d(cy - half, cy + half)
        return self.fig(p, c, PANEL_TITLES['zoom'])

    def related_panel(self, rel, sub, c):
        fs = c['font_scale']
        if rel is None:
            p = bokeh_plot.error_message('No SNP clusters available')
        else:
            p = bokeh_plot.plot_selection(rel, None, provider=c['provider'], col=c['colorby'],
                                          legend=False, ms=int(8*fs), lw=1, scalebar=True)
        #kept short because this is the narrowest panel
        title = f"Related: {c['threshold']}"
        if rel is not None:
            title += f" (n={len(rel)})"
            if c.get('moves_related'):
                g, n_all = self.get_flows(list(sub.HERD_NO.dropna().unique()), c)
                if not isinstance(g, str):
                    self.draw_flows(p, g, fs, legend=False)
                    title += ' + moves'
        return self.fig(p, c, title)

    def tree_panel(self, sub, c):
        fs = c['font_scale']
        if self.tree is None:
            p = bokeh_plot.error_message('No tree available')
        else:
            tips = [t.name for t in self.tree.get_terminals()]
            sub = sub[sub.index.isin(tips)]
            if len(sub) <= 1:
                p = bokeh_plot.error_message('Too few samples in the tree')
            elif len(sub) > MAX_TREE_TIPS:
                p = bokeh_plot.error_message(f'Too many samples for a tree ({len(sub)})')
            else:
                stree = keep_tips(self.tree, list(sub.index))
                p = bokeh_plot.plot_phylogeny(stree, sub, tip_size=int(10*fs), lw=2,
                                              font_size=f'{12*fs:.0f}px', labelcol=c['tiplabel'])
        return self.fig(p, c, PANEL_TITLES['tree'])

    def mst_panel(self, sub, c):
        """Minimum spanning tree of the selected samples from the SNP distances. Nodes are
        coloured as on the map and the edges are labelled with the SNP distance."""

        fs = c['font_scale']
        title = PANEL_TITLES['mst']
        if self.snpdist is None:
            return self.fig(bokeh_plot.error_message('No SNP distances available'), c, title)
        idx = [i for i in sub.index if i in self.snpdist.index]
        if len(idx) < 2:
            return self.fig(bokeh_plot.error_message('Too few samples for an MST'), c, title)
        if len(idx) > MAX_MST_NODES:
            return self.fig(bokeh_plot.error_message(f'Too many samples for an MST ({len(idx)})'), c, title)
        dm = self.snpdist.loc[idx, idx]
        d = sub.loc[idx].copy()
        try:
            p = bokeh_plot.plot_mst(dm, d, node_size=int(14*fs), show_edge_labels=True)
        except ImportError:
            #no graphviz layout available: same tree with a spring layout
            import networkx as nx
            G = nx.Graph()
            for i, row in dm.iterrows():
                for j, w in row.items():
                    G.add_edge(i, j, weight=w)
            T = nx.minimum_spanning_tree(G, algorithm='kruskal')
            p = bokeh_plot.plot_network(T, d, None, node_size=int(14*fs), show_edge_labels=True)
        for r in p.center:                       #edge labels are small by default
            if isinstance(r, LabelSet):
                r.text_font_size = f'{11*fs:.0f}px'
        return self.fig(p, c, title)

    def overview_panel(self, sub, c):
        """Small map of the whole island with the selected herds marked. Counties are drawn
        without a background map so it also works offline in the exported file."""

        fs = c['font_scale']
        from bokeh.models import GeoJSONDataSource
        global _COUNTIES_JSON
        if _COUNTIES_JSON is None:
            _COUNTIES_JSON = core.counties_gdf.to_json()
        p = bokeh_plot.init_figure(None, None)
        p.patches('xs', 'ys', source=GeoJSONDataSource(geojson=_COUNTIES_JSON),
                  line_width=1, line_color='#888888', fill_color='#eeeeee')
        x0, y0, x1, y1 = core.counties_gdf.total_bounds
        padx, pady = (x1 - x0) * 0.03, (y1 - y0) * 0.03
        p.x_range = Range1d(x0 - padx, x1 + padx)
        p.y_range = Range1d(y0 - pady, y1 + pady)
        #keep the true shape of the island whatever the shape of the cell
        p.match_aspect = True
        p.aspect_scale = 1
        pts = sub.dropna(subset=['HERD_NO']).drop_duplicates('HERD_NO').to_crs('EPSG:3857')
        pts = pts[~pts.geometry.is_empty]
        p.scatter(pts.geometry.x.values, pts.geometry.y.values, size=int(13*fs), color=PALETTE[1],
                  line_color='black', line_width=1.5)
        p.axis.visible = False
        p.grid.grid_line_color = None
        return self.fig(p, c, None)

    def timeline_panel(self, mov, sp, c):
        fs = c['font_scale']
        msp = movement.get_moves_spans(mov.reset_index()) if mov is not None else None
        if msp is None or len(msp) == 0:
            p = bokeh_plot.error_message('No movement data for these samples')
        else:
            cols = {} if sp is None else dict(zip(sp.SPH_HERD_N, sp.color))
            msp['color'] = msp.move_to.map(cols).fillna(GREY)
            p = bokeh_plot.plot_moves_timeline(msp, height=300)
            p.sizing_mode = 'stretch_both'
            p.xaxis.axis_label = None
        return self.fig(p, c, None)

    def get_flows(self, herds, c):
        """Animals moved into the herds, one row per source -> herd pair with the number of
        animals and the coordinates (web mercator). Returns (flows, n_pairs) or (message, 0)
        if there is nothing to draw. Only the largest MAX_FLOWS pairs are kept."""

        if self.moves is None or self.lpis_cent is None:
            return 'No movement data', 0
        m = self.moves[self.moves.move_to.isin(herds)].copy()
        if c.get('moves_years'):
            dates = pd.to_datetime(m.move_date)
            m = m[dates >= dates.max() - pd.DateOffset(years=int(c['moves_years']))]
        if len(m) == 0:
            return 'No recorded movements into these herds', 0
        v = movement.get_movement_vectors(m, self.lpis_cent)
        v = v.dropna(subset=['start_x', 'start_y', 'end_x', 'end_y'])
        v = v[v.move_from != v.move_to]
        if len(v) == 0:
            return 'No locations for the source herds', 0
        v['move_date'] = pd.to_datetime(v.move_date)
        g = (v.groupby(['move_from', 'move_to'])
              .agg(n=('move_from', 'size'), last=('move_date', 'max'), start_x=('start_x', 'first'),
                   start_y=('start_y', 'first'), end_x=('end_x', 'first'), end_y=('end_y', 'first'))
              .reset_index().sort_values('n', ascending=False))
        n_all = len(g)
        g = g.iloc[:MAX_FLOWS].copy()
        crs = str(getattr(self.lpis_cent, 'crs', None) or 'EPSG:29902')
        g['x0'], g['y0'] = to_mercator(g.start_x, g.start_y, crs)
        g['x1'], g['y1'] = to_mercator(g.end_x, g.end_y, crs)
        g['last'] = g['last'].dt.strftime('%Y-%m-%d')
        return g, n_all

    def draw_flows(self, p, g, fs, legend=True):
        """Draw the flows from get_flows on a map figure: a line per source herd, wider where
        more animals moved, an arrow head, the source herds sized by animals and the
        receiving herds as stars."""

        g = g.copy()
        g['width'] = (1.5 + 2.5 * np.log1p(g.n)) * fs / 1.4
        #arrow head part of the way along the line so it isn't hidden by the herd marker
        g['hx'] = g.x0 + 0.82 * (g.x1 - g.x0)
        g['hy'] = g.y0 + 0.82 * (g.y1 - g.y0)
        g['angle'] = np.arctan2(g.y1 - g.y0, g.x1 - g.x0) - np.pi / 2
        g['size'] = (7 + 4 * np.sqrt(g.n)) * fs / 1.4
        src = ColumnDataSource(g)
        r = p.segment('x0', 'y0', 'x1', 'y1', source=src, line_width='width',
                      line_color='#555555', line_alpha=0.6)
        p.scatter('hx', 'hy', source=src, marker='triangle', angle='angle', size='size',
                  color='#555555', alpha=0.8)
        #source herds, sized by the number of animals
        origins = g.groupby('move_from').agg(x=('x0', 'first'), y=('y0', 'first'), n=('n', 'sum')).reset_index()
        origins['size'] = (9 + 5 * np.sqrt(origins.n)) * fs / 1.4
        osrc = ColumnDataSource(origins)
        kw = lambda t: {'legend_label': t} if legend else {}
        p.scatter('x', 'y', source=osrc, size='size', color=PALETTE[0], alpha=0.85,
                  line_color='black', line_width=1, **kw('Source herd'))
        #the receiving herds
        dest = g.groupby('move_to').agg(x=('x1', 'first'), y=('y1', 'first'), n=('n', 'sum')).reset_index()
        dsrc = ColumnDataSource(dest)
        p.scatter('x', 'y', source=dsrc, size=int(20 * fs / 1.4), marker='star', color=PALETTE[1],
                  line_color='black', line_width=1.5, **kw('Selected herd'))
        p.add_tools(HoverTool(renderers=[r], tooltips=[('From', '@move_from'), ('To', '@move_to'),
                                                       ('Animals', '@n'), ('Last move', '@last')]))
        #label the largest sources and the selected herds
        top = origins.sort_values('n', ascending=False).iloc[:12]
        p.add_layout(LabelSet(x='x', y='y', text='move_from', source=ColumnDataSource(top),
                              text_font_size=f'{11*fs:.0f}px', x_offset=8, y_offset=4,
                              background_fill_color='white', background_fill_alpha=0.75))
        p.add_layout(LabelSet(x='x', y='y', text='move_to', source=dsrc, text_font_size=f'{12*fs:.0f}px',
                              text_font_style='bold', x_offset=10, y_offset=-18,
                              background_fill_color='white', background_fill_alpha=0.85))
        return origins

    def moves_in_panel(self, sub, c):
        """Animals moved into the selected herds (counts every animal moved in, not only
        those sampled). The same drawing can be added to the related isolates map."""

        fs = c['font_scale']
        herds = list(sub.HERD_NO.dropna().unique())
        g, n_all = self.get_flows(herds, c)
        if isinstance(g, str):
            return self.fig(bokeh_plot.error_message(g), c, PANEL_TITLES['moves_in'])
        p = bokeh_plot.init_figure(None, c['provider'])
        origins = self.draw_flows(p, g, fs)
        p.legend.location = 'top_left'
        p.axis.visible = False
        bokeh_plot.add_scalebar(p)
        title = PANEL_TITLES['moves_in'] + f': {int(g.n.sum())} animals from {len(origins)} herds'
        if n_all > MAX_FLOWS:
            title += f' (largest {MAX_FLOWS} shown)'
        return self.fig(p, c, title)

    #--------------------------------------------------------------------------
    # regional view: the area around the selected herds
    #--------------------------------------------------------------------------

    def meta_xy(self):
        """Irish grid x, y (metres) of every sample that has a location. Made once."""

        if getattr(self, '_xy', None) is None:
            g = self.meta.geometry
            ok = g.notna() & ~g.is_empty
            pts = gpd.GeoSeries(g[ok], crs=self.meta.crs).to_crs('EPSG:29902')
            self._xy = pd.DataFrame({'x': pts.x.values, 'y': pts.y.values}, index=g[ok].index)
        return self._xy

    def region_data(self, sub, c):
        """The region around the selected herds: everything sampled within region_km of a
        herd centre. A herd's centre is the mean of its isolate locations. Herds closer than
        centre_sep_km are merged into one centre (their centroid), so a cluster of neighbouring
        herds gives one circle and herds further apart each keep their own.
        Returns a dict (or None if the selection has no locations):
            region: isolates in the region (web mercator, with 'dist_km' and 'color'); strains
                    are short_name with cattle and badgers together
            centres: x, y (web mercator) and n_herds of each centre
            poly: the region outline (web mercator)
            km: radius used
        """

        from scipy.sparse.csgraph import connected_components
        from scipy.sparse import csr_matrix
        from scipy.spatial.distance import cdist
        km = float(c['region_km'])
        xy = self.meta_xy()
        have = sub.index.intersection(xy.index)
        if len(have) == 0:
            return None
        pts = xy.loc[have].copy()
        herd = sub.loc[have, 'HERD_NO'] if 'HERD_NO' in sub else pd.Series(have, index=have)
        pts['herd'] = herd.where(herd.notna(), pd.Series(have.astype(str), index=have))
        hc = pts.groupby('herd')[['x', 'y']].mean()
        #merge herds closer than centre_sep_km
        close = cdist(hc.values, hc.values) <= c['centre_sep_km'] * 1000
        nc, lab = connected_components(csr_matrix(close), directed=False)
        hc['grp'] = lab
        cen = hc.groupby('grp').agg(x=('x', 'mean'), y=('y', 'mean'), n_herds=('x', 'size'))
        #distance of every sample to the nearest centre
        d = cdist(xy[['x', 'y']].values, cen[['x', 'y']].values).min(axis=1)
        inside = xy.index[d <= km * 1000]
        region = self.meta.loc[inside].copy()
        region['dist_km'] = pd.Series(d / 1000, index=xy.index).loc[inside]
        region['selected'] = region.index.isin(sub.index)
        if 'short_name' not in region:
            return None
        region = region[region.short_name.notna()]
        #outline and mercator coordinates for drawing
        from shapely.ops import unary_union
        from shapely.geometry import Point
        poly = unary_union([Point(x, y).buffer(km * 1000) for x, y in zip(cen.x, cen.y)])
        poly = gpd.GeoSeries([poly], crs='EPSG:29902').to_crs('EPSG:3857').iloc[0]
        cx, cy = to_mercator(cen.x, cen.y)
        centres = pd.DataFrame({'x': cx, 'y': cy, 'n_herds': cen.n_herds.values})
        region = gpd.GeoDataFrame(region, geometry=region.geometry, crs=self.meta.crs).to_crs('EPSG:3857')
        self.set_colors([region], 'short_name')
        #same markers as the other maps (bovine circle, badger square ...)
        region['marker'] = (region.Species.map(bokeh_plot.speciesmarkers) if 'Species' in region
                            else pd.Series(index=region.index, dtype=object)).fillna('circle')
        return dict(region=region, centres=centres, poly=poly, km=km,
                    cen_xy=cen[['x', 'y']].values)

    @staticmethod
    def is_badger(df):
        return df.Species.astype(str).str.lower().str.contains('badger') if 'Species' in df else pd.Series(False, index=df.index)

    def region_title(self, reg, text):
        return f"{text} (n={len(reg['region'])})"

    def no_region(self, c, title):
        return self.fig(bokeh_plot.error_message('No locations for the selected herds'), c, title)

    def html_panel(self, c, title, body):
        """A table or text panel as a bokeh Div (so it also renders in the exported file)"""

        fs = c['font_scale'] / 1.4
        head = ''
        if c['titles'] and title:
            head = f'<div style="font-size:{25*fs:.0f}px;font-weight:700;margin-bottom:6px">{title}</div>'
        css = (f'<style>.sv td,.sv th{{padding:{3*fs:.0f}px {10*fs:.0f}px;text-align:left}} '
               f'.sv th{{border-bottom:2px solid #444}} .sv tr:nth-child(even){{background:#f3f3f3}}</style>')
        #the text is positioned absolutely inside the cell so its size doesn't push the grid rows
        #and columns around (it scrolls if it doesn't fit)
        return Div(text=f'{css}<div style="position:absolute;inset:0;overflow:auto;font-size:{17*fs:.0f}px;'
                        f'padding:4px 8px">{head}{body}</div>',
                   sizing_mode='stretch_both', styles={'position': 'relative'})

    def strain_order(self, region):
        """Strains in the region, most common first, 'Other' and 'unknown' last"""

        n = region.short_name.value_counts()
        return [s for s in n.index if s not in ('Other', 'unknown')] + [s for s in ('Other', 'unknown') if s in n.index]

    def strain_map_panel(self, reg, c):
        """1. Dominant strains: every isolate in the region coloured by strain (markers by species), the circle(s) the region is drawn from and the herd centres"""

        fs = c['font_scale']
        title = PANEL_TITLES['strain_map']
        if reg is None:
            return self.no_region(c, title)
        from bokeh.models import Label
        region = reg['region']
        p = bokeh_plot.init_figure(None, c['provider'])
        polys = list(reg['poly'].geoms) if hasattr(reg['poly'], 'geoms') else [reg['poly']]
        p.patches([list(q.exterior.coords.xy[0]) for q in polys], [list(q.exterior.coords.xy[1]) for q in polys],
                  fill_alpha=0, line_color='#444444', line_dash='dashed', line_width=2)
        tips = [('Isolate', '@isolate'), ('Strain', '@short_name'), ('Herd', '@HERD_NO'),
                ('Species', '@Species'), ('Year', '@Year'), ('Distance (km)', '@dist_km{0.0}')]
        for strain in self.strain_order(region):
            d = region[region.short_name == strain]
            src = ColumnDataSource(pd.DataFrame({'x': d.geometry.x.values, 'y': d.geometry.y.values,
                                                 'isolate': d.index.astype(str),
                                                 **{k: d[k].astype(str).values for k in
                                                    ['short_name', 'HERD_NO', 'Species', 'Year'] if k in d},
                                                 'dist_km': d.dist_km.values, 'marker': d.marker.values,
                                                 'color': d.color.values}))
            r = p.scatter('x', 'y', source=src, marker='marker', size=int(9 * fs), color='color', alpha=0.8,
                          line_color='black', line_width=0.5,
                          **({'legend_label': strain} if c['legend'] else {}))
            p.add_tools(HoverTool(renderers=[r], tooltips=[t for t in tips if t[1].strip('@{}').split('{')[0] in src.data]))
        p.scatter(reg['centres'].x, reg['centres'].y, marker='star', size=int(22 * fs), color='yellow',
                  line_color='black', line_width=2)
        p.add_layout(Label(x=8, y=8, x_units='screen', y_units='screen', text='\u25cf bovine   \u25a0 badger   \u25b2 deer   \u2605 herd centre',
                           text_font_size=f'{11*fs:.0f}px', background_fill_color='white', background_fill_alpha=0.8))
        p.axis.visible = False
        if c['legend'] and len(p.legend):
            p.legend.location = 'top_left'
        bokeh_plot.add_scalebar(p)
        #fit to the region
        x0, y0, x1, y1 = reg['poly'].bounds
        p.x_range = Range1d(x0, x1)
        p.y_range = Range1d(y0, y1)
        return self.fig(p, c, f"{title} within {reg['km']:g} km (n={len(reg['region'])})")

    def strain_bar_panel(self, reg, c):
        """2. Strain composition of the region, with the badger share of each strain"""

        fs = c['font_scale']
        title = PANEL_TITLES['strain_bar']
        if reg is None:
            return self.no_region(c, title)
        from bokeh.plotting import figure
        region = reg['region']
        order = self.strain_order(region)
        rows = []
        for s in order:
            d = region[region.short_name == s]
            rows.append((s, len(d), int(self.is_badger(d).sum()), d.color.iloc[0]))
        df = pd.DataFrame(rows, columns=['strain', 'n', 'badger', 'color'])
        df['label'] = [f'{n}' + (f' ({b} badger)' if b else '') for n, b in zip(df.n, df.badger)]
        p = figure(y_range=list(reversed(df.strain)), x_range=Range1d(0, df.n.max() * 1.6),
                   sizing_mode='stretch_both', tools='')
        src = ColumnDataSource(df)
        p.hbar(y='strain', right='n', height=0.75, color='color', source=src, line_color='black', line_width=0.5)
        p.add_layout(LabelSet(x='n', y='strain', text='label', source=src, x_offset=6, y_offset=-1,
                              text_baseline='middle', text_font_size=f'{12*fs:.0f}px'))
        p.xaxis.axis_label = 'isolates'
        p.ygrid.grid_line_color = None
        return self.fig(p, c, self.region_title(reg, title))

    def strain_time_panel(self, reg, c):
        """3. Isolates per year in the region, stacked by strain"""

        fs = c['font_scale']
        title = PANEL_TITLES['strain_time']
        if reg is None:
            return self.no_region(c, title)
        from bokeh.plotting import figure
        from bokeh.models import NumeralTickFormatter, SingleIntervalTicker
        region = reg['region'].copy()
        region['yr'] = pd.to_numeric(region.get('Year'), errors='coerce')
        region = region.dropna(subset=['yr'])
        if len(region) == 0:
            return self.fig(bokeh_plot.error_message('No year information'), c, title)
        order = self.strain_order(region)
        tab = region.pivot_table(index='yr', columns='short_name', values='color', aggfunc='size', fill_value=0)
        tab = tab.reindex(range(int(tab.index.min()), int(tab.index.max()) + 1), fill_value=0)
        names = {s: f's{i}' for i, s in enumerate(order)}
        yrs = tab.index.values
        src = ColumnDataSource(tab.rename(columns=names).reset_index(drop=True).assign(yr=yrs))
        cols = [region[region.short_name == s].color.iloc[0] for s in order]
        p = figure(sizing_mode='stretch_both', tools='')
        p.vbar_stack([names[s] for s in order], x='yr', width=0.8, color=cols, source=src,
                     line_color='black', line_width=0.4)
        p.xaxis.formatter = NumeralTickFormatter(format='0')
        p.xaxis.ticker = SingleIntervalTicker(interval=1 if len(tab) <= 6 else 2)
        p.yaxis.axis_label = 'isolates'
        p.xgrid.grid_line_color = None
        return self.fig(p, c, self.region_title(reg, title))

    def sel_distances(self, sub, reg):
        """For each region isolate that was not selected: the smallest SNP distance to any selected
        isolate, which selected isolate that is, and the distance in km between them.
        None if there are no SNP distances."""

        if self.snpdist is None:
            return None
        xy = self.meta_xy()
        sel = [i for i in sub.index if i in self.snpdist.index and i in xy.index]
        others = [i for i in reg['region'].index if i in self.snpdist.columns and i not in set(sub.index) and i in xy.index]
        if not sel or not others:
            return None
        d = self.snpdist.loc[sel, others]
        out = pd.DataFrame({'snps': d.min(axis=0), 'nearest': d.idxmin(axis=0)})
        a = xy.loc[out.nearest].values
        b = xy.loc[out.index].values
        out['km'] = np.sqrt(((a - b) ** 2).sum(axis=1)) / 1000
        return out

    def relatives_panel(self, sub, reg, c):
        """4. The closest relatives of the selected isolates (fewest SNPs) with where they are"""

        title = PANEL_TITLES['relatives']
        if self.snpdist is None:
            return self.html_panel(c, title, 'No SNP distances available')
        xy = self.meta_xy()
        sel = [i for i in sub.index if i in self.snpdist.index and i in xy.index]
        others = [i for i in self.snpdist.columns if i not in set(sub.index) and i in self.meta.index and i in xy.index]
        if not sel or not others:
            return self.html_panel(c, title, 'No relatives found')
        d = self.snpdist.loc[sel, others]
        best = pd.DataFrame({'snps': d.min(axis=0), 'nearest': d.idxmin(axis=0)})
        a = xy.loc[best.nearest].values
        b = xy.loc[best.index].values
        best['km'] = np.sqrt(((a - b) ** 2).sum(axis=1)) / 1000
        best = best.sort_values(['snps', 'km']).iloc[:6]
        m = self.meta.loc[best.index]
        col = lambda k: m[k].astype(str).values if k in m else [''] * len(m)
        body = ['<table class="sv"><tr><th>Isolate</th><th>Strain</th><th>Species</th><th>Herd</th><th>Year</th>'
                '<th>SNPs</th><th>km</th></tr>']
        yr = [y[:-2] if y.endswith('.0') else y for y in col('Year')]
        for i, (idx, r) in enumerate(best.iterrows()):
            body.append(f"<tr><td>{idx}</td><td>{col('short_name')[i]}</td><td>{col('Species')[i]}</td>"
                        f"<td>{col('HERD_NO')[i]}</td><td>{yr[i]}</td><td>{int(r.snps)}</td><td>{r.km:.1f}</td></tr>")
        body.append('</table><div style="color:#555;margin-top:6px">SNPs and km are to the nearest selected isolate.</div>')
        return self.html_panel(c, title, ''.join(body))

    def snp_km_panel(self, sub, reg, c):
        """5. SNP distance against geographic distance for the isolates in the region
        (each to its nearest selected isolate). Close in SNPs but far apart suggests spread over
        distance; the dashed line is the related-isolates threshold."""

        fs = c['font_scale']
        title = PANEL_TITLES['snp_km']
        if reg is None:
            return self.no_region(c, title)
        from bokeh.plotting import figure
        from bokeh.models import Span
        d = self.sel_distances(sub, reg)
        if d is None or len(d) == 0:
            return self.fig(bokeh_plot.error_message('No SNP distances for the region'), c, title)
        r = reg['region'].loc[d.index]
        df = pd.DataFrame({'km': d.km.values, 'snps': d.snps.values, 'color': r.color.values,
                           'marker': r.marker.values, 'isolate': d.index.astype(str),
                           'strain': r.short_name.values, 'nearest': d.nearest.astype(str).values})
        p = figure(sizing_mode='stretch_both', tools='')
        rr = p.scatter('km', 'snps', source=ColumnDataSource(df), marker='marker', size=int(9 * fs),
                       color='color', alpha=0.8, line_color='black', line_width=0.5)
        p.add_tools(HoverTool(renderers=[rr], tooltips=[('Isolate', '@isolate'), ('Strain', '@strain'),
                                                        ('Nearest selected', '@nearest'), ('SNPs', '@snps'),
                                                        ('km', '@km{0.0}')]))
        import re
        t = re.sub(r'\D', '', str(c['threshold']))
        if t:
            p.add_layout(Span(location=int(t), dimension='width', line_dash='dashed', line_color='#444444', line_width=2))
        p.xaxis.axis_label = 'distance to nearest selected isolate (km)'
        p.yaxis.axis_label = 'SNPs'
        return self.fig(p, c, self.region_title(reg, title))

    def footprint_panel(self, sub, rel, reg, c):
        """6. How far the selected herds' SNP cluster(s) reach"""

        title = PANEL_TITLES['footprint']
        if rel is None or len(rel) == 0:
            return self.html_panel(c, title, 'No SNP clusters available')
        from scipy.spatial import ConvexHull
        from scipy.spatial.distance import cdist
        xy = self.meta_xy()
        rel = rel.loc[rel.index.intersection(xy.index)]
        lev = c['threshold']
        rows = [('Cluster(s)', ', '.join(map(str, sorted(sub[lev].dropna().unique()))) if lev in sub else ''),
                ('Isolates', f'{len(rel)}'),
                ('Herds', f"{rel.HERD_NO.nunique()}" if 'HERD_NO' in rel else '')]
        if 'Species' in rel:
            rows.append(('Species', ', '.join(f'{n} {s.lower()}' for s, n in rel.Species.value_counts().items())))
        if 'Year' in rel and rel.Year.notna().any():
            y = pd.to_numeric(rel.Year, errors='coerce').dropna().astype(int)
            rows.append(('Years', f'{y.min()}' if y.min() == y.max() else f'{y.min()} - {y.max()}'))
        if len(rel) >= 2:
            pts = xy.loc[rel.index].values
            hull = pts
            area = None
            if len(rel) >= 3:
                try:
                    h = ConvexHull(pts)
                    hull, area = pts[h.vertices], h.volume / 1e6
                except Exception:
                    pass
            span = cdist(hull, hull).max() / 1000
            rows.append(('Widest span', f'{span:.1f} km'))
            if area is not None:
                rows.append(('Area (convex hull)', f'{area:,.0f} km\u00b2'))
            selpts = xy.loc[sub.index.intersection(xy.index)].values
            if len(selpts):
                far = cdist(pts, selpts).min(axis=1).max() / 1000
                rows.append(('Furthest from selected herds', f'{far:.1f} km'))
        if reg is not None:
            outside = len(rel.index.difference(reg['region'].index))
            rows.append((f"Outside the {reg['km']:g} km region", f'{outside} of {len(rel)}'))
        body = '<table class="sv">' + ''.join(f'<tr><th>{k}</th><td>{v}</td></tr>' for k, v in rows) + '</table>'
        return self.html_panel(c, f'{title} ({lev})', body)

    def diversity_panel(self, reg, c):
        """7. How well the region's strains have been sampled, worked out from the isolates in the
        region as in the badger selection tool (not from the grid): Good's coverage of the strain
        counts, adjusted for the number of herds and for how spread out the isolates are."""

        title = PANEL_TITLES['diversity']
        if reg is None:
            return self.html_panel(c, title, 'No locations for the selected herds')
        region = reg['region']
        n = len(region)
        counts = region.short_name.value_counts()
        if n < MIN_DIVERSITY_N:
            return self.html_panel(c, title, f'Only {n} isolates within {reg["km"]:g} km: too few to estimate '
                                             f'(minimum {MIN_DIVERSITY_N}), so treat the area as under-sampled.')
        goods = tools.calculate_goods_coverage(counts)
        H = region.HERD_NO.nunique() if 'HERD_NO' in region else 1
        herd_f = 1 - np.exp(-0.2 * H)
        #spread of the isolates: mean distance to the nearest centre against that of an even spread
        #over a circle of the same radius (2/3 of the radius); 1 = evenly spread
        from scipy.spatial.distance import cdist
        pts = self.meta_xy().loc[region.index].values
        mean_d = cdist(pts, reg['cen_xy']).min(axis=1).mean() / 1000
        disp = min(mean_d / (2 * reg['km'] / 3), 1.0)
        adj = goods * herd_f * disp
        p_ = counts / counts.sum()
        shannon = float(-(p_ * np.log(p_)).sum())
        rows = [('Isolates', f'{n}'), ('Herds', f'{H}'), ('Strains', f'{len(counts)}'),
                ('Strains seen once', f'{int((counts == 1).sum())}'),
                ('Most common strain', f'{counts.index[0]} ({counts.iloc[0] / n:.0%})'),
                ('Shannon diversity', f'{shannon:.2f}'),
                ("Good's coverage", f'{goods:.2f}'),
                ('Herd factor', f'{herd_f:.2f}'), ('Spread factor', f'{disp:.2f}'),
                ('Adjusted coverage', f'<b>{adj:.2f}</b>')]
        body = ('<table class="sv">' + ''.join(f'<tr><th>{k}</th><td>{v}</td></tr>' for k, v in rows) + '</table>'
                '<div style="color:#555;margin-top:6px">Low adjusted coverage: strains are likely still to be '
                'found here. High: the area is well sampled.</div>')
        return self.html_panel(c, f"{title} within {reg['km']:g} km", body)

    def notes_panel(self, c):
        import html as _html
        txt = _html.escape(c['notes']).replace('\n', '<br>')
        return Div(text=f'<div style="position:absolute;inset:0;overflow:auto;'
                        f'font-size:{18*c["font_scale"]/1.4:.0f}px;padding:6px 10px">{txt}</div>',
                   sizing_mode='stretch_both', styles={'position': 'relative'})

    #slide

    def header(self, sub, c, truncated):
        """Title and a line of numbers"""

        fs = c['font_scale']
        herds = list(sub.HERD_NO.dropna().unique())
        title = c['title'] or ('Herd ' + ', '.join(map(str, herds[:4])) + (' ...' if len(herds) > 4 else ''))
        bits = [f'{len(sub)} isolates', f'{len(herds)} herd(s)/sett(s)']
        if 'Species' in sub:
            bits.append(', '.join(f'{n} {s.lower()}' for s, n in sub.Species.value_counts().items()))
        if 'Year' in sub and sub.Year.notna().any():
            y = pd.to_numeric(sub.Year, errors='coerce').dropna().astype(int)
            bits.append(f'{y.min()}' if y.min() == y.max() else f'{y.min()}-{y.max()}')
        if 'short_name' in sub:
            bits.append(f'{sub.short_name.nunique()} strain(s)')
        if truncated:
            bits.append('(showing a subset)')
        html = f'<div style="font-size:{34*fs/1.4:.0f}px;font-weight:700;line-height:1.1">{title}</div>'
        h = 48
        if c['stats']:
            html += f'<div style="font-size:{18*fs/1.4:.0f}px;color:#444">{" &middot; ".join(bits)}</div>'
            h = 80
        h = int(h * fs / 1.4)
        #a bokeh Div (not a panel HTML pane) because that also renders in the exported html file
        div = Div(text=html, height=h, sizing_mode='stretch_width')
        return pn.pane.Bokeh(div, height=h, sizing_mode='stretch_width', margin=(5, 15))

    def build_slide(self, template, panels, sub, rel, c, truncated=False):
        """Build a slide from a template, the panels switched on, a selection and the
        related isolates. Returns a panel Column that fills the space available.
        Called on every update, so the figures are new each time (a bokeh figure can
        only be in one document)."""

        herds = list(sub.HERD_NO)
        mov = None
        if self.moves is not None and self.lpis_cent is not None and 'timeline' in panels:
            mov = tools.get_moves_bytag(sub, self.moves, self.lpis_cent)
            if mov is not None:
                herds.extend(mov.move_to)
        sp = self.herd_parcels(herds)
        panels = list(panels)
        if c['notes']:
            panels.append('notes')
        reg = None
        if any(p in panels for p in REGIONAL_PANELS):
            reg = self.region_data(sub, c)

        header = self.header(sub, c, truncated)
        gs = pn.GridSpec(sizing_mode='stretch_both', ncols=12, nrows=12, margin=(0, 5))
        makers = {'map': lambda: self.map_panel(sub, sp, c),
                  'zoom': lambda: self.zoom_panel(sub, sp, c),
                  'related': lambda: self.related_panel(rel, sub, c),
                  'tree': lambda: (self.mst_panel(sub, c) if c['tree_type'] == 'mst'
                                   else self.tree_panel(sub, c)),
                  'overview': lambda: self.overview_panel(sub, c),
                  'timeline': lambda: self.timeline_panel(mov, sp, c),
                  'moves_in': lambda: self.moves_in_panel(sub, c),
                  'strain_map': lambda: self.strain_map_panel(reg, c),
                  'strain_bar': lambda: self.strain_bar_panel(reg, c),
                  'strain_time': lambda: self.strain_time_panel(reg, c),
                  'relatives': lambda: self.relatives_panel(sub, reg, c),
                  'snp_km': lambda: self.snp_km_panel(sub, reg, c),
                  'footprint': lambda: self.footprint_panel(sub, rel, reg, c),
                  'diversity': lambda: self.diversity_panel(reg, c),
                  'notes': lambda: self.notes_panel(c)}
        slots = TEMPLATES[template]['slots'](panels)
        for name, (r0, r1, c0, c1) in slots.items():
            #min sizes of 0 so a cell keeps its share of the grid however big its content is
            gs[r0:r1, c0:c1] = pn.pane.Bokeh(makers[name](), sizing_mode='stretch_both',
                                             stylesheets=[CELL_CSS])
        return pn.Column(header, gs, sizing_mode='stretch_both', min_width=MIN_W, min_height=MIN_H)

    def prepare(self, c):
        """Selected and related samples, capped (if enabled) and coloured the same way.
        Returns None if there is no selection."""

        sub = self.get_selected()
        if sub is None or len(sub) == 0:
            return None
        rel = self.get_related(sub, c['threshold'])
        sub, truncated = cap_selection(sub, c['max_samples'])
        if rel is not None:
            rel, rt = cap_selection(rel, c['max_samples'])
            truncated = truncated or rt
        self.set_colors([sub] if rel is None else [sub, rel], c['colorby'])
        return sub, rel, truncated

    def update(self, event=None):
        """Rebuild the slide from the controls"""

        c = self.get_config()
        data = self.prepare(c)
        if data is None:
            self.slide.objects = [pn.pane.Markdown(
                '### No selection found\nOpen this page from the *Slide view* button in the main dashboard.')]
            return
        sub, rel, truncated = data
        self.status_pane.object = f'{len(sub)} samples'
        self.slide.objects = [self.build_slide(c['template'], c['panels'], sub, rel, c, truncated)]
        return

    def export_html(self):
        """Standalone html of the slide (map tiles still need internet when opened).
        With 'Export all templates' each template is a tab of the one file."""

        c = self.get_config()
        data = self.prepare(c)
        sio = io.StringIO()
        if data is None:
            return sio
        sub, rel, truncated = data
        if self.exportall_input.value:
            tabs = []
            for key, t in TEMPLATES.items():
                #the template being edited keeps its toggles, the others show all components
                panels = c['panels'] if key == c['template'] else t.get('default_on', t['components'])
                tabs.append((t['label'], self.build_slide(key, panels, sub, rel, c, truncated)))
            obj = pn.Tabs(*tabs, sizing_mode='stretch_both', min_width=MIN_W, min_height=MIN_H)
        else:
            obj = self.build_slide(c['template'], c['panels'], sub, rel, c, truncated)
        #resources='inline' is panel's (not bokeh's INLINE) so the panel models (header, tabs) are included
        obj.save(sio, resources='inline', title='TraceBTB slide')
        sio.seek(0)
        return sio