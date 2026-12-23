#!/usr/bin/env python3

"""
    TraceBTB epidemiological network logic (no GUI code in this module).

    Builds a network of isolates linked by a composite epidemiological
    score that combines genomic, spatial, movement and temporal evidence.

    Pipeline:
        EpiScore     - scores pairs of isolates. Heavy work (SNP gate, herd
                       coordinates, movement histories) is precomputed once.
                       Per-component scores are stored on every candidate edge,
                       so changing weights or thresholds never recomputes them.
        build_graph  - applies the hard filters (SNP cap, composite threshold,
                       hop limit, edge pruning) and returns a networkx Graph
                       containing only isolates that end up connected.
        NetworkLayout- node positions that stay stable as the threshold changes.

    Expected tables (same as the tracebtb project file):
        meta      - index = sample id; HERD_NO, Animal_ID, Species, Year,
                    geometry (EPSG:29902). Optional: any column used for colouring.
        snpdist   - square DataFrame, index/columns = sample ids
        moves     - tag, move_from, move_to, move_date, data_type (incl. 'Birth'),
                    birth_herd. May be None.
        lpis_cent - SPH_HERD_N, X_COORD, Y_COORD (herd centroids, EPSG:29902)

    Created Dec 2026
    Copyright (C) Damien Farrell
"""

import sys, os, time, re, uuid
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
import networkx as nx

from bokeh.plotting import figure
from bokeh.models import (ColumnDataSource, HoverTool, LabelSet, Span, ColorBar,
                          LinearColorMapper, BoxZoomTool)
from bokeh.transform import factor_cmap
from bokeh.palettes import Viridis256
import panel as pn
import panel.widgets as pnw

from tracebtb import tools, bokeh_plot

home = os.path.expanduser("~")
configpath = os.path.join(home, '.config','tracebtb')
module_path = os.path.dirname(os.path.abspath(__file__)) #path to module
data_path = os.path.join(module_path,'data')

LN2 = np.log(2)

#score components. Each is scaled 0-1 where 1 = strongest evidence of a link
COMPONENTS = ['snp', 'geo', 'move', 'time']

DEFAULT_WEIGHTS = {'snp': 0.45, 'geo': 0.15, 'move': 0.30, 'time': 0.10}

#evidence levels for the movement component (0-1)
#each isolate pair gets the strongest level that applies
MOVE_LEVELS = {
    'same herd': 1.0,             #sampled in the same herd
    'resident': 0.9,              #one animal lived in the other's herd
    'shared prior herd': 0.7,     #both animals passed through a common herd
    'herd-to-herd moves': 0.4,    #animals moved between the two herds (+0.08 per extra animal, max 0.8)
    'none': 0.0,
}

SCOLS = ['Species', 'Year', 'HERD_NO', 'County', 'short_name',
          'strain_name', 'snp5', 'CFU']

class EpiScore:
    """
    Composite epidemiological score between isolates.

    Each component is converted to a 0-1 score, then combined:
        score = sum(w_k * s_k) / sum(w_k)   (over the components available for the pair)

    Components
        snp   - 0.5 at `snp_half` SNPs, 1 at 0 SNPs (exponential decay)
        geo   - herd centroid distance, 0.5 at `geo_half` metres
        move  - strongest movement/shared-herd evidence (see MOVE_LEVELS)
        time  - sampling year difference, 0.5 at `time_half` years

    A hard SNP cap is applied before anything else, so distant pairs are never
    scored. It is a gate, not a component: it does not change the score.
    """

    def __init__(self, meta, snpdist, moves=None, lpis_cent=None,
                 weights=None, snp_half=5, geo_half=5000, time_half=2,
                 max_snp=20):
        """
        Args:
            max_snp: loosest SNP distance that will ever be considered. The
                     dashboard SNP slider can go up to this value.
        """

        self.meta = meta
        self.snpdist = snpdist
        self.moves = moves
        self.lpis_cent = lpis_cent
        self.weights = dict(DEFAULT_WEIGHTS if weights is None else weights)
        self.snp_half = snp_half
        self.geo_half = geo_half
        self.time_half = time_half
        self.max_snp = max_snp
        self._global_edges = None
        self.precompute()
        return

    # ------------------------------------------------------------------
    # precomputation
    # ------------------------------------------------------------------

    def precompute(self):
        """Herd coordinates, animal histories and herd-to-herd move counts."""

        meta = self.meta
        #herd coordinates: LPIS centroids first, mean of isolate coords as fallback
        self.herd_xy = {}
        if 'X_COORD' in meta.columns and 'Y_COORD' in meta.columns:
            m = meta.groupby('HERD_NO')[['X_COORD', 'Y_COORD']].mean()
            self.herd_xy.update({h: (r.X_COORD, r.Y_COORD) for h, r in m.iterrows()})
        if self.lpis_cent is not None:
            c = self.lpis_cent[['SPH_HERD_N', 'X_COORD', 'Y_COORD']].dropna()
            self.herd_xy.update(dict(zip(c.SPH_HERD_N, zip(c.X_COORD, c.Y_COORD))))

        #animal -> set of herds it has been in; herd-pair -> number of animals moved
        self.history = {}
        self.herd_moves = {}
        mv = self.moves
        if mv is not None and len(mv):
            cols = [c for c in ['tag', 'move_from', 'move_to', 'birth_herd'] if c in mv.columns]
            m = mv[cols].drop_duplicates()
            for tag, grp in m.groupby('tag'):
                herds = set(grp.move_to.dropna()) | set(grp.move_from.dropna())
                if 'birth_herd' in grp:
                    herds |= set(grp.birth_herd.dropna())
                self.history[tag] = herds
            real = m[m.move_from.notna() & m.move_to.notna() & (m.move_from != m.move_to)]
            for (a, b), n in real.groupby(['move_from', 'move_to']).tag.nunique().items():
                k = frozenset((a, b))
                self.herd_moves[k] = self.herd_moves.get(k, 0) + n
        self._evidence_cache = {}
        return

    def precompute_global(self):
        """
        Optional: score every pair of isolates within max_snp once.
        The dashboard then slices this table instead of rescoring for each
        selection. Worth doing on the server at start-up for large datasets.
        """

        self._global_edges = self.score_pairs(list(self.meta.index))
        return self._global_edges

    # ------------------------------------------------------------------
    # component scores
    # ------------------------------------------------------------------

    def _decay(self, x, half):
        return np.exp(-LN2 * np.asarray(x, dtype=float) / half)

    def movement_evidence(self, a, b):
        """
        Strongest movement evidence between two isolates (ids).
        Returns (score 0-1, label).
        """

        key = (a, b) if a <= b else (b, a)
        if key in self._evidence_cache:
            return self._evidence_cache[key]
        ra, rb = self.meta.loc[a], self.meta.loc[b]
        ha, hb = ra.HERD_NO, rb.HERD_NO
        ta, tb = ra.get('Animal_ID'), rb.get('Animal_ID')
        hista = self.history.get(ta, set())
        histb = self.history.get(tb, set())
        score, label = 0.0, 'none'
        if ha == hb:
            score, label = MOVE_LEVELS['same herd'], 'same herd'
        elif ha in histb or hb in hista:
            score, label = MOVE_LEVELS['resident'], 'resident'
        elif len(hista & histb) > 0:
            score, label = MOVE_LEVELS['shared prior herd'], 'shared prior herd'
        else:
            n = self.herd_moves.get(frozenset((ha, hb)), 0)
            if n > 0:
                score = min(MOVE_LEVELS['herd-to-herd moves'] + 0.08 * min(n, 5), 0.8)
                label = 'herd-to-herd moves'
        self._evidence_cache[key] = (score, label)
        return score, label

    def herd_distance(self, ha, hb):
        """Distance in metres between two herds (nan if unknown)."""

        if ha == hb:
            return 0.0
        pa, pb = self.herd_xy.get(ha), self.herd_xy.get(hb)
        if pa is None or pb is None:
            return np.nan
        return float(np.hypot(pa[0] - pb[0], pa[1] - pb[1]))

    # ------------------------------------------------------------------
    # pair scoring
    # ------------------------------------------------------------------

    def score_pairs(self, ids, max_snp=None):
        """
        Score all pairs among `ids` whose SNP distance is within max_snp.
        Returns a DataFrame with one row per pair (source, target) holding
        the raw measures, every component score and the composite 'score'.
        """

        max_snp = self.max_snp if max_snp is None else max_snp
        ids = [i for i in ids if i in self.snpdist.index]
        n = len(ids)
        cols = ['source', 'target', 'snp', 'geo_m', 'move_label', 'dyear',
                's_snp', 's_geo', 's_move', 's_time']
        if n < 2:
            return self.combine(pd.DataFrame(columns=cols))
        D = self.snpdist.loc[ids, ids].values.astype(float)
        i, j = np.triu_indices(n, 1)
        keep = D[i, j] <= max_snp  #hard SNP gate
        i, j = i[keep], j[keep]
        idx = np.array(ids, dtype=object)
        src, tgt = idx[i], idx[j]
        snp = D[i, j]

        herds = self.meta.loc[ids, 'HERD_NO'].values
        year = pd.to_numeric(self.meta.loc[ids, 'Year'], errors='coerce').values \
               if 'Year' in self.meta.columns else np.full(n, np.nan)
        geo = np.array([self.herd_distance(herds[a], herds[b]) for a, b in zip(i, j)])
        dyear = np.abs(year[i] - year[j])
        ev = [self.movement_evidence(a, b) for a, b in zip(src, tgt)]
        s_move = np.array([e[0] for e in ev])
        if not self.history and not self.herd_moves:
            s_move[:] = np.where(herds[i] == herds[j], 1.0, np.nan) #no moves table
        edges = pd.DataFrame({
            'source': src, 'target': tgt, 'snp': snp, 'geo_m': geo,
            'move_label': [e[1] for e in ev], 'dyear': dyear,
            's_snp': self._decay(snp, self.snp_half),
            's_geo': self._decay(geo, self.geo_half),
            's_move': s_move,
            's_time': self._decay(dyear, self.time_half),
        })
        return self.combine(edges)

    def combine(self, edges, weights=None):
        """
        (Re)compute composite score from stored component scores.
        Missing components (nan) are left out and the weights renormalised.
        """

        w = self.weights if weights is None else weights
        if len(edges) == 0:
            edges['score'] = []
            edges['evidence'] = []
            return edges
        S = edges[['s_' + c for c in COMPONENTS]].values
        W = np.array([w.get(c, 0) for c in COMPONENTS], dtype=float)
        ok = ~np.isnan(S)
        contrib = np.where(ok, S, 0) * W
        wsum = (ok * W).sum(axis=1)
        wsum[wsum == 0] = np.nan
        edges['score'] = contrib.sum(axis=1) / wsum
        #which component contributes most - used to colour edges
        names = np.array(['genomic', 'geographic', 'movement', 'temporal'])
        edges['evidence'] = names[np.nanargmax(np.where(wsum[:, None] > 0, contrib, -1), axis=1)]
        edges.loc[edges.s_move.fillna(0) >= 0.7, 'evidence'] = 'movement'
        return edges

    def edges_for(self, core_ids, max_snp=None, max_candidates=1500):
        """
        Candidate edges for a core selection.
        Candidates = core isolates + anything within max_snp of a core isolate
        (nearest first if there are more than max_candidates). All pairs among
        candidates are scored so that second-order links can be shown too.
        Returns (edges, candidate ids).
        """

        max_snp = self.max_snp if max_snp is None else max_snp
        core = [c for c in core_ids if c in self.snpdist.index]
        if len(core) == 0:
            return self.combine(pd.DataFrame(columns=['source', 'target', 'snp', 'geo_m',
                'move_label', 'dyear', 's_snp', 's_geo', 's_move', 's_time'])), []
        dmin = self.snpdist.loc[:, core].min(axis=1)
        near = dmin[dmin <= max_snp].sort_values()
        cands = list(dict.fromkeys(core + list(near.index)))
        if len(cands) > max_candidates:
            cands = list(dict.fromkeys(core + list(near.index[:max_candidates])))
        if self._global_edges is not None:
            cs = set(cands)
            g = self._global_edges
            e = g[g.source.isin(cs) & g.target.isin(cs) & (g.snp <= max_snp)].copy()
            return self.combine(e), cands
        return self.score_pairs(cands, max_snp), cands


# ----------------------------------------------------------------------
# graph construction
# ----------------------------------------------------------------------

def build_graph(edges, core_ids, threshold=0.5, snp_cap=10, hops=1,
                edge_mode='all', topk=3, keep_core=False, max_nodes=400):
    """
    Apply the hard filters to candidate edges and return a networkx Graph.

    Args:
        edges: candidate edge table from EpiScore (with 'score' and 'snp')
        threshold: minimum composite score to draw an edge
        snp_cap: maximum SNP distance to draw an edge
        hops: 1 = core + direct neighbours, 2 = neighbours of neighbours,
              0 = the whole connected component(s) touching the core
        edge_mode: 'all' edges passing the threshold, 'topk' strongest k edges
              per node, or 'backbone' (maximum spanning forest - no cycles)
        keep_core: keep unconnected core isolates as lone nodes
        max_nodes: safety limit, farthest nodes (by hops, then score) dropped
    Only isolates that have at least one edge are returned (apart from the
    core if keep_core is True). Node attribute 'core' marks the core.
    """

    core = set(core_ids)
    G = nx.Graph()
    if len(edges):
        e = edges[(edges.score >= threshold) & (edges.snp <= snp_cap)]
        e = e.sort_values('score', ascending=False)
        if edge_mode == 'topk':
            seen = {}
            rows = []
            for r in e.itertuples():
                if seen.get(r.source, 0) < topk or seen.get(r.target, 0) < topk:
                    rows.append(r.Index)
                    seen[r.source] = seen.get(r.source, 0) + 1
                    seen[r.target] = seen.get(r.target, 0) + 1
            e = e.loc[rows]
        for r in e.itertuples():
            G.add_edge(r.source, r.target, score=r.score, snp=r.snp, geo_m=r.geo_m,
                       move_label=r.move_label, evidence=r.evidence, dyear=r.dyear,
                       s_snp=r.s_snp, s_geo=r.s_geo, s_move=r.s_move, s_time=r.s_time)
        if edge_mode == 'backbone' and G.number_of_edges():
            G = nx.maximum_spanning_tree(G, weight='score')
    #restrict to the neighbourhood of the core
    seeds = [c for c in core if c in G]
    keep = set()
    dist = {}
    if seeds:
        if hops == 0:
            for s in seeds:
                keep |= nx.node_connected_component(G, s)
        else:
            dist = nx.multi_source_dijkstra_path_length(G, seeds, cutoff=hops, weight=lambda u, v, d: 1)
            keep = set(dist)
    H = G.subgraph(keep).copy()
    if H.number_of_nodes() > max_nodes:
        order = sorted(H.nodes, key=lambda n: (n not in core, dist.get(n, 99),
                       -max((d['score'] for _, _, d in H.edges(n, data=True)), default=0)))
        H = H.subgraph(order[:max_nodes]).copy()
    if keep_core:
        H.add_nodes_from(c for c in core if c not in H)
    for n in H.nodes:
        H.nodes[n]['core'] = n in core
        H.nodes[n]['hop'] = dist.get(n, 0 if n in core else -1)
    return H


def graph_stats(G, core_ids, n_candidates=0):
    """Summary numbers shown to the user."""

    core = set(core_ids)
    comps = list(nx.connected_components(G)) if G.number_of_nodes() else []
    return {
        'nodes': G.number_of_nodes(),
        'edges': G.number_of_edges(),
        'components': len(comps),
        'largest': max((len(c) for c in comps), default=0),
        'core_shown': len([n for n in G if n in core and G.degree(n) > 0]),
        'core_hidden': len([c for c in core if c not in G or G.degree(c) == 0]),
        'new_nodes': len([n for n in G if n not in core]),
        'candidates': n_candidates,
    }


# ----------------------------------------------------------------------
# layout
# ----------------------------------------------------------------------

class NetworkLayout:
    """
    Node positions that stay put when the threshold changes.
    Positions from the previous layout seed the next one and new nodes are
    placed beside their strongest neighbour, so the picture grows/shrinks
    instead of reshuffling.
    """

    def __init__(self, seed=1):
        self.seed = seed
        self.pos = {}
        return

    def reset(self):
        self.pos = {}

    def compute(self, G, mode='force', herd_xy=None, meta=None, stable=True):
        """
        mode: 'force' (spring layout weighted by score), 'kamada' (small graphs)
              or 'geographic' (herd locations, spread out within herds).
        stable: keep nodes placed by earlier calls fixed, only position new ones.
        """

        if G.number_of_nodes() == 0:
            return {}
        if mode == 'geographic':
            return self._geographic(G, herd_xy, meta)
        rng = np.random.default_rng(self.seed)
        init = {}
        for n in G.nodes:
            if n in self.pos:
                init[n] = np.array(self.pos[n], dtype=float)
        for n in G.nodes:
            if n in init:
                continue
            nb = [m for m in G.neighbors(n) if m in init]
            if nb:
                best = max(nb, key=lambda m: G[n][m]['score'])
                init[n] = init[best] + rng.normal(scale=0.05, size=2)
            else:
                init[n] = rng.uniform(-1, 1, size=2)
        if mode == 'kamada' and G.number_of_nodes() < 150 and G.number_of_edges():
            w = {(u, v): 1.0 / (0.05 + d['score']) for u, v, d in G.edges(data=True)}
            nx.set_edge_attributes(G, w, 'dist')
            pos = nx.kamada_kawai_layout(G, weight='dist')
        else:
            k = 1.2 / np.sqrt(max(G.number_of_nodes(), 1))
            placed = [n for n in G.nodes if n in self.pos]
            if stable and len(placed) == G.number_of_nodes():
                return {n: self.pos[n] for n in G.nodes}
            if stable and len(placed) >= 2:
                #only move the new nodes; existing ones stay exactly where they were
                pos = self._spring(G, init, k, 60, fixed=placed)
            else:
                pos = self._spring(G, init, k, 60 if self.pos else 150)
                pos = self._align(pos)
        self.pos.update({n: tuple(p) for n, p in pos.items()})
        return {n: self.pos[n] for n in G.nodes}

    def _spring(self, G, init, k, iterations, fixed=None):
        """Spring layout with a temporary hub weakly tied to each connected group,
        so separate groups stay near each other instead of drifting apart."""

        H = G.copy()
        hub = '__hub__'
        comps = list(nx.connected_components(G))
        if len(comps) > 1:
            for c in comps:
                top = max(c, key=lambda n: G.degree(n))
                H.add_edge(hub, top, score=0.15)
            init = dict(init)
            init[hub] = np.mean([init[n] for n in G.nodes], axis=0)
        pos = nx.spring_layout(H, pos=init, fixed=fixed, weight='score', k=k,
                               seed=self.seed, iterations=iterations)
        pos.pop(hub, None)
        return pos

    def _align(self, pos):
        """Scale and shift new positions so nodes already placed stay where they were."""

        common = [n for n in pos if n in self.pos]
        if len(common) < 2:
            return pos
        new = np.array([pos[n] for n in common])
        old = np.array([self.pos[n] for n in common])
        nc, oc = new.mean(axis=0), old.mean(axis=0)
        denom = ((new - nc) ** 2).sum()
        scale = ((new - nc) * (old - oc)).sum() / denom if denom > 0 else 1.0
        scale = scale if scale > 0 else 1.0
        return {n: (np.array(p) - nc) * scale + oc for n, p in pos.items()}

    def _geographic(self, G, herd_xy, meta):
        """Nodes at herd locations (EPSG:29902); isolates in one herd fanned out in a ring."""

        pos = {}
        byherd = {}
        for n in G.nodes:
            byherd.setdefault(meta.loc[n, 'HERD_NO'], []).append(n)
        for h, nodes in byherd.items():
            x, y = herd_xy.get(h, (np.nan, np.nan))
            if np.isnan(x):
                x, y = meta.loc[nodes[0], 'X_COORD'], meta.loc[nodes[0], 'Y_COORD']
            if len(nodes) == 1:
                pos[nodes[0]] = (x, y)
                continue
            r = 150 + 40 * len(nodes)
            for k, n in enumerate(nodes):
                a = 2 * np.pi * k / len(nodes)
                pos[n] = (x + r * np.cos(a), y + r * np.sin(a))
        return pos

EVIDENCE_COLORS = {'movement': '#e6550d', 'genomic': '#6b6b6b',
                   'geographic': '#2ca02c', 'temporal': '#9467bd'}
NODE_COLUMNS = ['sample', 'HERD_NO', 'Animal_ID', 'Species', 'Year', 'snp5', 'degree', 'hop', 'core']
EDGE_COLUMNS = ['source', 'target', 'score', 'snp', 'geo_km', 'move_label', 'evidence',
                's_snp', 's_geo', 's_move', 's_time']

# ----------------------------------------------------
# hand a selection from another dashboard to this one
# ----------------------------------------------------

#The network tab is a new browser session, so it cannot see the calling dashboard's
#objects. The dashboard stores its selection here (same server process), keyed by a
#token that is also in the url of the network tab. Entries expire.
NETWORK_STATE = {}
STATE_MAX_AGE = 24 * 3600
STATE_MAX_ITEMS = 200

card_style = {
    'background': '#f9f9f9',
    'border': '1px solid #bcbcbc',
    'padding': '5px',
    'margin': '5px',
    'box-shadow': '4px 4px 4px #bcbcbc'
}

stylesheet = """
.tabulator-cell {
    font-size: 12px;
}
.tabulator-col-title {
    font-size: 11px;
}
"""

def new_token():
    return uuid.uuid4().hex

def register_selection(token, index, **options):
    """Store the current selection for the network tab.
    Args:
        token: key, created once per dashboard session with new_token()
        index: index (sample names) of the selected isolates
        options: display settings from the calling dashboard:
                 colorby (column), threshold (snp column such as 'snp5', sets the
                 initial max SNPs slider)
    """

    now = time.time()
    NETWORK_STATE[token] = dict(index=list(index), time=now, **options)
    for k in [k for k, v in NETWORK_STATE.items() if now - v['time'] > STATE_MAX_AGE]:
        del NETWORK_STATE[k]
    while len(NETWORK_STATE) > STATE_MAX_ITEMS:
        del NETWORK_STATE[min(NETWORK_STATE, key=lambda k: NETWORK_STATE[k]['time'])]
    return

def get_token():
    """Token from the page url (?token=...)"""

    args = pn.state.session_args or {}
    val = args.get('token', [b''])[0]
    return val.decode() if isinstance(val, bytes) else str(val)


class NetworkDashboard():
    """Network of related isolates around a core selection"""

    def __init__(self, meta,  parcels=None, moves=None, lpis_cent=None, snpdist=None,
                 treefile=None, max_snp=25, **kwargs):
        """
        Args:
            max_snp: loosest SNP distance the SNP slider allows
        """

        self.meta = meta
        self.parcels = parcels
        self.moves = moves
        self.lpis_cent = lpis_cent
        self.snpdist = snpdist
        self.max_snp = max_snp
        self.core = []
        self.layout_engine = NetworkLayout()

        self.score = EpiScore(self.meta, self.snpdist, self.moves, self.lpis_cent,
                              max_snp=max_snp)
        #initial core: from the calling dashboard's selection (token), else a random cluster
        self.token = get_token()
        state = NETWORK_STATE.get(self.token)
        ids = [i for i in state['index'] if i in self.meta.index] if state else []
        self.layout = self.setup_widgets()
        if ids:
            sub = self.meta.loc[ids]
            self.apply_options(state)
        else:
            strain = self.meta.sample(1).iloc[0].snp5
            sub = self.meta[self.meta.snp5 == strain]
        self.update(sub=sub)
        return

    def apply_options(self, state):
        """Display settings sent by the calling dashboard"""

        if state.get('colorby') in self.colorby_input.options:
            self.colorby_input.value = state['colorby']
        t = str(state.get('threshold', ''))
        if t.startswith('snp') and t[3:].isdigit():
            self.snp_input.value = min(int(t[3:]), self.max_snp)
        return

    # ------------------------------------------------------------------
    # widgets
    # ------------------------------------------------------------------

    def setup_widgets(self):
        """Create widgets and layout"""

        w = 170
        self.edges = None       #candidate edges for the current core, with composite score
        self.raw_edges = None
        self.candidates = []
        self.G = None
        #search_widgets = self.search_widgets()
        self.network_pane = pn.pane.Bokeh(height=650, sizing_mode='stretch_both')
        self.hist_pane = pn.pane.Bokeh(height=200, sizing_mode='stretch_width')
        self.info_pane = pn.pane.Markdown('', styles={'font-size': '14px'})
        self.warn_pane = pn.pane.Markdown('', styles={'color': 'red'})

        #hard filters
        self.threshold_input = pnw.FloatSlider(name='Score threshold', value=0.5, start=0, end=1,
                                               step=0.01, width=w)
        self.snp_input = pnw.IntSlider(name='Max SNPs', value=10, start=0, end=self.max_snp,
                                       step=1, width=w)
        self.hops_input = pnw.Select(name='Show', options={'Core + direct links': 1,
                                     'Two steps out': 2, 'All connected': 0}, value=1, width=w)
        self.edgemode_input = pnw.Select(name='Edges', options={'All above threshold': 'all',
                                         'Strongest per isolate': 'topk',
                                         'Backbone (no cycles)': 'backbone'}, value='topk', width=w)
        self.topk_input = pnw.IntSlider(name='Strongest per isolate', value=3, start=1, end=10,
                                        width=w)
        self.keepcore_input = pnw.Checkbox(name='Keep unconnected core isolates', value=False)
        filters = pn.Column('### Filters', self.threshold_input, self.snp_input,
                            self.hops_input, self.edgemode_input, self.topk_input,
                            self.keepcore_input, width=w + 30, styles=card_style)

        #score weights - relative, normalised when combined
        self.weight_inputs = {}
        labels = {'snp': 'SNP distance', 'geo': 'Geographic', 'move': 'Movement / shared herd',
                  'time': 'Time (sampling year)'}
        for c in COMPONENTS:
            self.weight_inputs[c] = pnw.FloatSlider(name=labels[c], value=DEFAULT_WEIGHTS[c],
                                                    start=0, end=1, step=0.05, width=w)
        self.snphalf_input = pnw.IntSlider(name='SNP half-score (SNPs)', value=5, start=1, end=20, width=w)
        self.geohalf_input = pnw.FloatSlider(name='Geo half-score (km)', value=5, start=0.5, end=30,
                                             step=0.5, width=w)
        self.timehalf_input = pnw.FloatSlider(name='Time half-score (years)', value=2, start=0.5, end=10,
                                              step=0.5, width=w)
        self.weights_pane = pn.pane.Markdown('', styles={'font-size': '12px'})
        score_card = pn.Column('### Composite score', *self.weight_inputs.values(),
                               self.weights_pane, self.snphalf_input, self.geohalf_input,
                               self.timehalf_input, width=w + 30, styles=card_style)

        #display
        self.layoutmode_input = pnw.Select(name='Layout', options={'Force (by score)': 'force',
                                           'Kamada-Kawai (small)': 'kamada', 'Geographic map': 'geographic'},
                                           value='force', width=w)
        cols = [c for c in SCOLS if c in self.meta.columns]
        #cols += [c for c in self.cols if c and c not in cols]
        self.colorby_input = pnw.Select(name='Colour nodes by', options=cols,
                                        value='snp7' if 'snp7' in cols else cols[0], width=w)
        self.edgecolor_input = pnw.Select(name='Colour edges by', options={'Main evidence': 'evidence',
                                          'Score': 'score'}, value='evidence', width=w)
        self.labels_input = pnw.Checkbox(name='Show labels', value=False)
        self.stable_input = pnw.Checkbox(name='Keep existing nodes in place', value=True)
        self.relayout_btn = pnw.Button(name='Re-layout', width=w)
        self.provider_input = pnw.Select(name='Map provider', options=bokeh_plot.providers,
                                         value='CartoDB Positron', width=w)
        display = pn.Column('### Display', self.layoutmode_input, self.colorby_input,
                            self.edgecolor_input, self.labels_input, self.stable_input,
                            self.relayout_btn, self.provider_input,
                            width=w + 30, styles=card_style)

        #selection actions
        self.recentre_btn = pnw.Button(name='Recentre on clicked isolate', button_type='primary', width=w)
        self.expand_btn = pnw.Button(name='Shown isolates become core', button_type='primary', width=w)
        actions = pn.Column('### Core selection',
                            self.recentre_btn, self.expand_btn, width=w + 30, styles=card_style)

        #tables
        tab_kw = dict(show_index=False, disabled=True, page_size=50, stylesheets=[stylesheet],
                      sizing_mode='stretch_both')
        self.details_pane = pn.pane.DataFrame(sizing_mode='stretch_width')
        self.nodes_table = pnw.Tabulator(frozen_columns=['sample'], **tab_kw)
        self.edges_table = pnw.Tabulator(frozen_columns=['source'], **tab_kw)
        self.nodes_table.formatters = {}
        self.clicked = None

        #events
        for wd in [self.threshold_input, self.snp_input, self.hops_input, self.topk_input,
                   self.keepcore_input, self.edgecolor_input, self.labels_input,
                   self.colorby_input, self.provider_input]:
            wd.param.watch(self.update, 'value')
        self.edgemode_input.param.watch(self.update, 'value')
        self.layoutmode_input.param.watch(self.layout_changed, 'value')
        for wd in self.weight_inputs.values():
            wd.param.watch(self.weights_changed, 'value')
        for wd in [self.snphalf_input, self.geohalf_input, self.timehalf_input]:
            wd.param.watch(self.score_params_changed, 'value')
        self.relayout_btn.on_click(self.relayout)
        self.recentre_btn.on_click(self.recentre)
        self.expand_btn.on_click(self.expand_core)
        #self.prev_btn.on_click(self.back)
        #self.next_btn.on_click(self.forward)

        left = pn.Column(pn.Tabs( ('score', score_card),
                                 ('display', display), dynamic=False), width=w + 50)
        centre = pn.Column(pn.Row(self.info_pane, self.warn_pane),
                           self.network_pane, sizing_mode='stretch_both')
        right = pn.Column(pn.Row(filters, pn.Column(actions)),
                          pn.Tabs(('Details', pn.Column(self.details_pane)),
                                  ('Isolates', self.nodes_table),
                                  ('Edges', self.edges_table),
                                  ('Score distribution', self.hist_pane),
                                  dynamic=True, sizing_mode='stretch_both'),
                          width=520, sizing_mode='stretch_height')
        app = pn.Row(left, centre, right, max_width=2600, min_height=600)
        app.sizing_mode = 'stretch_both'
        return app

    # ------------------------------------------------------------------
    # core selection and scoring
    # ------------------------------------------------------------------

    def set_core(self, ids):
        """Set the core isolates and score all candidate edges around them."""

        self.core = [i for i in ids if i in self.snpdist.index]
        self.layout_engine.reset()
        self.clicked = None
        self.refresh_edges()
        return

    def refresh_edges(self):
        """Score candidate pairs for the current core (heavy step)."""

        self.score.snp_half = self.snphalf_input.value
        self.score.geo_half = self.geohalf_input.value * 1000
        self.score.time_half = self.timehalf_input.value
        self.raw_edges, self.candidates = self.score.edges_for(self.core, self.max_snp)
        self.warn_pane.object = ''
        if len(self.candidates) >= 1500:
            self.warn_pane.object = 'Candidate list truncated to the 1500 isolates nearest the core.'
        self.reweight()
        return

    def reweight(self):
        """Combine stored component scores with the current weights (cheap)."""

        w = {c: self.weight_inputs[c].value for c in COMPONENTS}
        tot = sum(w.values())
        if tot == 0:
            w = {c: 1 for c in COMPONENTS}
            tot = len(COMPONENTS)
        self.weights_pane.object = 'Effective weights: ' + ', '.join(
            f'{c} {100 * v / tot:.0f}%' for c, v in w.items())
        self.score.weights = w
        self.edges = self.score.combine(self.raw_edges.copy(), w)
        return

    def weights_changed(self, event=None):
        if self.raw_edges is None:
            return
        self.reweight()
        self.update()

    def score_params_changed(self, event=None):
        if self.raw_edges is None:
            return
        self.refresh_edges()
        self.update()

    def layout_changed(self, event=None):
        self.layout_engine.reset()
        self.update()

    def relayout(self, event=None):
        self.layout_engine.reset()
        self.update()

    # ------------------------------------------------------------------
    # update
    # ------------------------------------------------------------------

    def update(self, event=None, sub=None):
        """
        Redraw the network.
        Args:
            sub: new core selection (dataframe indexed by sample id). If omitted
                 the current core is used with the current filters.
        """

        if sub is not None:
            self.selected = sub
            self.set_core(list(sub.index))
        if len(self.core) == 0 or self.edges is None:
            return
        self.snp_cap = self.snp_input.value
        G = build_graph(self.edges, self.core, threshold=self.threshold_input.value,
                        snp_cap=self.snp_cap, hops=self.hops_input.value,
                        edge_mode=self.edgemode_input.value, topk=self.topk_input.value,
                        keep_core=self.keepcore_input.value)
        self.G = G
        mode = self.layoutmode_input.value
        pos = self.layout_engine.compute(G, mode, self.score.herd_xy, self.meta,
                                         stable=self.stable_input.value)
        self.pos = pos
        self.network_pane.object = self.plot_network(G, pos, mode)
        self.update_tables(G)
        self.update_histogram()
        st = graph_stats(G, self.core, len(self.candidates))
        self.info_pane.object = (f"**{len(self.core)} core isolates** | showing {st['nodes']} isolates "
            f"({st['new_nodes']} added), {st['edges']} links, {st['components']} groups | "
            f"{st['core_hidden']} core isolates have no links at this threshold")
        return

    def add_to_history(self):
        self.selected = self.meta.loc[self.core]
        super().add_to_history()

    def plot_network(self, G, pos, mode='force'):
        """Draw the graph as a bokeh figure"""

        col = self.colorby_input.value
        if mode == 'geographic':
            pos = bokeh_plot.transform_coords_to_mercator(pos) if pos else {}
            p = bokeh_plot.init_figure(provider=self.provider_input.value)
        else:
            p = figure(tools=['pan,wheel_zoom,reset,save', BoxZoomTool(match_aspect=True)],
                       active_scroll='wheel_zoom', match_aspect=True, sizing_mode='stretch_both')
            p.xaxis.visible = False
            p.yaxis.visible = False
            p.grid.grid_line_color = None
        p.toolbar.logo = None
        if G.number_of_nodes() == 0:
            p.title = 'No isolates linked at these settings. Lower the score threshold.'
            return p

        #edges - drawn first so nodes sit on top
        ed = [(u, v, d) for u, v, d in G.edges(data=True)]
        if ed:
            sc = np.array([d['score'] for _, _, d in ed])
            width = 1 + 5 * (sc - sc.min()) / max(sc.max() - sc.min(), 1e-9)
            if self.edgecolor_input.value == 'evidence':
                ecolor = [EVIDENCE_COLORS.get(d['evidence'], '#999999') for _, _, d in ed]
            else:
                mapper = LinearColorMapper(palette=Viridis256, low=float(self.threshold_input.value), high=1)
                ecolor = [Viridis256[int(np.clip((s - mapper.low) / (1 - mapper.low + 1e-9), 0, 1) * 255)] for s in sc]
            esrc = ColumnDataSource(dict(
                xs=[[pos[u][0], pos[v][0]] for u, v, _ in ed],
                ys=[[pos[u][1], pos[v][1]] for u, v, _ in ed],
                source=[u for u, _, _ in ed], target=[v for _, v, _ in ed],
                score=np.round(sc, 3), snp=[d['snp'] for _, _, d in ed],
                geo_km=np.round([d['geo_m'] / 1000 for _, _, d in ed], 1),
                move=[d['move_label'] for _, _, d in ed], evidence=[d['evidence'] for _, _, d in ed],
                width=width, color=ecolor))
            er = p.multi_line('xs', 'ys', source=esrc, line_width='width', line_color='color',
                              line_alpha=0.6, hover_line_color='black', hover_line_alpha=1)
            p.add_tools(HoverTool(renderers=[er], line_policy='nearest', tooltips=[
                ('link', '@source - @target'), ('score', '@score'), ('SNPs', '@snp'),
                ('distance km', '@geo_km'), ('movement', '@move'), ('main evidence', '@evidence')]))

        #nodes
        nodes = list(G.nodes)
        m = self.meta.loc[nodes]
        label = m[col].astype(str).where(m[col].notna(), 'unknown')
        cats = sorted(label.unique())
        palette = tools.get_color_mapping(pd.DataFrame({'c': cats}), 'c',
                                          'tab20' if len(cats) <= 20 else None)[0]
        deg = np.array([G.degree(n) for n in nodes])
        base = 10 if len(nodes) < 150 else 7
        isbadger = (m.Species == 'Badger').values if 'Species' in m else np.zeros(len(m), bool)
        core = np.array([G.nodes[n]['core'] for n in nodes])
        nsrc = ColumnDataSource(dict(
            x=[pos[n][0] for n in nodes], y=[pos[n][1] for n in nodes], sample=nodes,
            label=label.values, herd=m.HERD_NO.values, animal=m.get('Animal_ID', pd.Series('', index=m.index)).fillna('').values,
            species=m.get('Species', pd.Series('', index=m.index)).values,
            year=m.get('Year', pd.Series('', index=m.index)).astype(str).values,
            size=base + 2.5 * np.sqrt(deg), degree=deg,
            marker=np.where(isbadger, 'square', 'circle'),
            line_color=np.where(core, 'black', 'white'), line_width=np.where(core, 3, 1),
            hop=[G.nodes[n]['hop'] for n in nodes],
            core=['core' if c else 'added' for c in core]))
        nr = p.scatter('x', 'y', source=nsrc, size='size', marker='marker',
                       fill_color=factor_cmap('label', palette=palette, factors=cats),
                       line_color='line_color', line_width='line_width', fill_alpha=0.9,
                       hover_line_color='red', legend_field='label' if len(cats) <= 25 else None)
        p.add_tools(HoverTool(renderers=[nr], tooltips=[
            ('isolate', '@sample'), ('herd', '@herd'), ('animal', '@animal'), ('species', '@species'),
            ('year', '@year'), (col, '@label'), ('links', '@degree'), ('in selection', '@core')]))
        if self.labels_input.value:
            p.add_layout(LabelSet(x='x', y='y', text='sample', source=nsrc, text_font_size='8pt',
                                  x_offset=6, y_offset=6))
        if len(cats) <= 25 and p.legend:
            p.legend.location = 'top_left'
            p.legend.label_text_font_size = '9pt'
            p.legend.click_policy = 'hide'
            p.legend.title = col
        nsrc.selected.on_change('indices', lambda attr, old, new: self.node_clicked(nsrc, new))
        return p

    def node_clicked(self, source, indices):
        """Show details for the clicked isolate"""

        if not indices:
            return
        sample = source.data['sample'][indices[0]]
        self.clicked = sample
        row = self.meta.loc[sample].drop(['geometry'], errors='ignore')
        d = row.dropna().astype(str).to_frame('value')
        self.details_pane.object = d
        e = self.edge_frame(self.G)
        e = e[(e.source == sample) | (e.target == sample)].sort_values('score', ascending=False)
        self.edges_table.value = e
        return

    # ------------------------------------------------------------------
    # tables and plots
    # ------------------------------------------------------------------

    def edge_frame(self, G):
        rows = []
        for u, v, d in G.edges(data=True):
            rows.append(dict(source=u, target=v, score=round(d['score'], 3), snp=d['snp'],
                             geo_km=round(d['geo_m'] / 1000, 1) if pd.notna(d['geo_m']) else None,
                             move_label=d['move_label'], evidence=d['evidence'],
                             s_snp=round(d['s_snp'], 2), s_geo=round(d['s_geo'], 2),
                             s_move=round(d['s_move'], 2) if pd.notna(d['s_move']) else None,
                             s_time=round(d['s_time'], 2) if pd.notna(d['s_time']) else None))
        return pd.DataFrame(rows, columns=EDGE_COLUMNS)

    def update_tables(self, G):
        nodes = list(G.nodes)
        df = self.meta.loc[nodes].drop(columns='geometry', errors='ignore').copy()
        df['degree'] = [G.degree(n) for n in nodes]
        df['hop'] = [G.nodes[n]['hop'] for n in nodes]
        df['core'] = [G.nodes[n]['core'] for n in nodes]
        df['sample'] = nodes
        cols = [c for c in NODE_COLUMNS if c in df.columns]
        self.nodes_table.value = df[cols].sort_values('degree', ascending=False)
        self.edges_table.value = self.edge_frame(G).sort_values('score', ascending=False)
        return

    def update_histogram(self):
        """Distribution of candidate edge scores with the threshold marked"""

        e = self.edges
        p = figure(height=180, sizing_mode='stretch_width', toolbar_location=None,
                   title='Candidate link scores (within SNP cap)', x_range=(0, 1))
        if e is not None and len(e):
            s = e[e.snp <= self.snp_input.value].score.dropna()
            if len(s):
                h, edges = np.histogram(s, bins=25, range=(0, 1))
                p.quad(top=h, bottom=0, left=edges[:-1], right=edges[1:], fill_color='#4B7CC1',
                       line_color='white')
        p.add_layout(Span(location=self.threshold_input.value, dimension='height',
                          line_color='red', line_width=2))
        p.yaxis.axis_label = 'links'
        self.hist_pane.object = p
        return

    # ------------------------------------------------------------------
    # selection actions
    # ------------------------------------------------------------------

    def recentre(self, event=None):
        """Make the clicked isolate (and its linked isolates) the new core"""

        if self.clicked is None or self.G is None or self.clicked not in self.G:
            return
        ids = [self.clicked] + list(self.G.neighbors(self.clicked))
        self.update(sub=self.meta.loc[ids])
        self.add_to_history()

    def expand_core(self, event=None):
        """Everything currently shown becomes the core - grows the network outwards"""

        if self.G is None or self.G.number_of_nodes() == 0:
            return
        self.update(sub=self.meta.loc[list(self.G.nodes)])
        self.add_to_history()

    def quick_search(self, event=None, query=None):
        """Search and set as core"""

        if query is None:
            query = self.search_input.value
        if len(query) <= 1:
            return
        qs = [q.strip().lower() for q in query.split(',')]
        found = self.meta[self.meta.map(lambda x: any(q in str(x).lower() for q in qs)).any(axis=1)]
        if len(found) > 300 or len(found) == 0:
            self.warn_pane.object = f'{len(found)} isolates matched - need between 1 and 300.'
            return
        self.add_to_recent(query)
        self.update(sub=found)
        self.add_to_history()
        return

    def show(self):
        return self.layout
