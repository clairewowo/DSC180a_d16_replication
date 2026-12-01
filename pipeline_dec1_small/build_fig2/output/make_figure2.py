#!/usr/bin/env python3
"""Replicate the paper's map figure: predicted gene copies (cyanase, CO dehydrogenase, malate dehydrogenase) and
PRMT-CO2 across the Western English Channel for four weeks of 2008 (columns: March, June, September, December).

usage (in Figure2_Files):
  python3 make_figure2.py --inputs grid_inputs_2008.tsv --ec grid_ec.csv \
      --prmt PRMT_grid_2008/prmt_by_date.tsv --out figure2_replication
Options:
  --gene-scale shared|row   one colour bar for the three gene rows (as in the paper) or one per row (default row:
                            malate dehydrogenase barely varies, so a shared bar hides the cyanase and CODH patterns)
  --prmt-max X              PRMT colour range is -X..X (default: 99th percentile of |PRMT-CO2|, symmetric around 0)
  --outline                 draw a line around the cells where all 8 predictors are inside the L4 training range
  --support-row             add a 5th row: number of predictors outside the L4 training range per cell
  --mark-l4                 mark station L4 with a small star
Writes OUT.png and OUT.pdf, and prints per-week mean/min/max of every row.

Rows are cells x weeks with names "<date>_<lat>_<lon>" (from build_grid_inputs.py); cells missing from the
tables (land / masked) are drawn black, like the land in the paper's figure.
Colours follow the paper: genes blue -> green -> yellow -> red; PRMT-CO2 red = positive = relative capacity to
CONSUME CO2, blue = negative = relative capacity to ACCUMULATE CO2.
"""
import argparse
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize, TwoSlopeNorm

GENES = [('4.2.1.104', 'Cyanase'), ('1.2.99.2', 'CO\ndehydrogenase'), ('1.1.1.37', 'Malate\ndehydrogenase')]
MONTH = {'03': 'March', '06': 'June', '09': 'September', '12': 'December'}
L4_LAT, L4_LON = 50.25, -4.217


def regular_grid(lat, lon):
    """Index every cell on a regular lat/lon grid (steps taken from the data)."""
    def axis(v):
        u = np.unique(np.round(v, 4))
        step = np.median(np.diff(u))
        n = int(round((u.max() - u.min()) / step)) + 1
        return u.min(), step, n
    la0, dla, nla = axis(lat)
    lo0, dlo, nlo = axis(lon)
    ilat = np.round((lat - la0) / dla).astype(int)
    ilon = np.round((lon - lo0) / dlo).astype(int)
    lat_edges = la0 + (np.arange(nla + 1) - 0.5) * dla
    lon_edges = lo0 + (np.arange(nlo + 1) - 0.5) * dlo
    return ilat, ilon, (nla, nlo), lat_edges, lon_edges


def to_map(values, ilat, ilon, shape):
    m = np.full(shape, np.nan)
    m[ilat, ilon] = values
    return m


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--inputs', default='grid_inputs_2008.tsv')
    ap.add_argument('--ec', default='grid_ec.csv')
    ap.add_argument('--prmt', default='PRMT_grid_2008/prmt_by_date.tsv')
    ap.add_argument('--compound', default='CO2', help='PRMT column to map (default CO2)')
    ap.add_argument('--gene-scale', choices=['shared', 'row'], default='row')
    ap.add_argument('--prmt-max', type=float, default=None)
    ap.add_argument('--outline', action='store_true')
    ap.add_argument('--support-row', action='store_true')
    ap.add_argument('--mark-l4', action='store_true')
    ap.add_argument('--out', default='figure2_replication')
    a = ap.parse_args()

    inp = pd.read_csv(a.inputs, sep='\t', index_col=0)
    ec = pd.read_csv(a.ec, sep=None, engine='python', index_col=0)
    pr = pd.read_csv(a.prmt, sep=('\t' if a.prmt.endswith(('.tsv', '.txt')) else ','), index_col=0)
    if a.compound not in pr.columns:                    # notebook-style labels: 'CO2; Carbon dioxide'
        hit = [c for c in pr.columns if str(c).split(';')[0].strip() == a.compound]
        if len(hit) == 1:
            a.compound = hit[0]
    for t in (inp, ec, pr):
        t.index = t.index.astype(str)
    ec.columns = ec.columns.astype(str).str.strip()
    miss = [e for e, _ in GENES if e not in ec.columns]
    if miss: raise SystemExit(f'{a.ec} has no column(s) {miss}')
    if a.compound not in pr.columns: raise SystemExit(f'{a.prmt} has no column {a.compound!r}')
    rows = inp.index.intersection(ec.index).intersection(pr.index)
    if len(rows) < len(inp):
        print(f'NOTE: {len(inp) - len(rows)} input rows are missing from the EC or PRMT table')
    inp = inp.loc[rows]

    ilat, ilon, shape, lat_e, lon_e = regular_grid(inp['lat'].to_numpy(), inp['lon'].to_numpy())
    pos = pd.DataFrame({'ilat': ilat, 'ilon': ilon}, index=rows)
    weeks = sorted(inp['week'].unique())
    print('weeks:', weeks)

    panels = [(e, lbl, ec.loc[rows, e]) for e, lbl in GENES]
    short = str(a.compound).split(';')[0].strip()
    panels.append(('prmt', 'PRMT-CO$_2$' if short == 'CO2' else f'PRMT-{short}', pr.loc[rows, a.compound]))
    if a.support_row:
        panels.append(('support', 'Predictors outside\nL4 range', inp['n_vars_outside'].astype(float)))

    # colour scales
    g_all = pd.concat([p[2] for p in panels[:3]])
    norms = {}
    for e, _, v in panels[:3]:
        src = g_all if a.gene_scale == 'shared' else v
        norms[e] = Normalize(vmin=float(src.min()), vmax=float(src.max()))
    pmax = a.prmt_max or float(np.nanpercentile(np.abs(panels[3][2]), 99))
    norms['prmt'] = TwoSlopeNorm(vcenter=0.0, vmin=-pmax, vmax=pmax)
    if a.support_row:
        norms['support'] = Normalize(vmin=0, vmax=max(1, int(inp['n_vars_outside'].max())))
    cmaps = {e: 'Spectral_r' for e, _ in GENES}
    cmaps['prmt'] = 'RdBu_r'
    cmaps['support'] = 'YlOrBr'          # not Greys: its darkest shade would look like land

    nr, nc = len(panels), len(weeks)
    aspect = 1 / np.cos(np.radians(np.mean(lat_e)))
    fig, axes = plt.subplots(nr, nc, figsize=(3.1 * nc + 1.6, 2.0 * nr + 0.6), squeeze=False,
                             gridspec_kw=dict(wspace=0.04, hspace=0.12))
    summary = []
    for r, (key, label, vals) in enumerate(panels):
        mesh = None
        for c, w in enumerate(weeks):
            ax = axes[r, c]
            sel = inp['week'] == w
            m = to_map(vals[sel].to_numpy(float), pos.loc[sel, 'ilat'], pos.loc[sel, 'ilon'], shape)
            ax.set_facecolor('black')                                  # land / masked cells
            mesh = ax.pcolormesh(lon_e, lat_e, np.ma.masked_invalid(m), cmap=cmaps[key], norm=norms[key],
                                 shading='flat')
            if a.outline:
                ok = to_map((inp.loc[sel, 'n_vars_outside'] == 0).to_numpy(float),
                            pos.loc[sel, 'ilat'], pos.loc[sel, 'ilon'], shape)
                lat_c = (lat_e[:-1] + lat_e[1:]) / 2; lon_c = (lon_e[:-1] + lon_e[1:]) / 2
                ax.contour(lon_c, lat_c, np.nan_to_num(ok), levels=[0.5], colors='k', linewidths=0.6)
            if a.mark_l4:
                ax.plot(L4_LON, L4_LAT, marker='*', ms=6, mfc='white', mec='k', mew=0.5)
            ax.set_aspect(aspect)
            ax.set_xlim(lon_e[0], lon_e[-1]); ax.set_ylim(lat_e[0], lat_e[-1])
            ax.set_xticks([]); ax.set_yticks([])
            if r == 0:
                ax.set_title(MONTH.get(w[5:7], w), fontsize=12, fontweight='bold')
            if c == 0:
                ax.set_ylabel(label, fontsize=10, fontweight='bold', rotation=0, ha='right', va='center', labelpad=8)
            v = vals[sel]
            summary.append({'row': label.replace('\n', ' '), 'week': w, 'mean': v.mean(), 'min': v.min(), 'max': v.max()})
        cb = fig.colorbar(mesh, ax=axes[r, :].tolist(), fraction=0.025, pad=0.01)
        cb.ax.tick_params(labelsize=7)
        if key == 'prmt':
            cb.set_label('<- accumulating   consuming ->', fontsize=7)
        elif key == 'support':
            cb.set_label('n predictors', fontsize=7)
        else:
            cb.set_label('predicted copies\nper genome', fontsize=7)
    fig.suptitle('Predicted gene copies and PRMT-CO$_2$, Western English Channel, 2008 (replication)', fontsize=12)
    for ext in ('png', 'pdf'):
        fig.savefig(f'{a.out}.{ext}', dpi=200, bbox_inches='tight')
    print(pd.DataFrame(summary).round(3).to_string(index=False))
    print(f'PRMT colour range: -{pmax:.3g} .. {pmax:.3g}   gene scale: {a.gene_scale}')
    print(f'wrote {a.out}.png and {a.out}.pdf')


if __name__ == '__main__':
    main()