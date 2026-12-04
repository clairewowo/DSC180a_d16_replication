#!/usr/bin/env python3
"""Replicate the paper's Figure 4: PRMT maps of six metabolites across the Western English Channel in December 2009
(a TMAO, b phosphatidylethanolamine, c methanethiol, d phosphonoacetate, e acetate, f CO2).

usage (in build_fig4):
  python3 make_figure4.py --prmt ../build_fig3/PRMT_grid_all/prmt_by_year.zip --date 2009-12-07 \
      --mark-l4 --out figure4_replication
Options:
  --date D          week to map (default 2009-12-07, the only December 2009 week in the Figure 3 run)
  --clip-pct P      each panel's colour range is -X..X with X = the P-th percentile of |PRMT| (default 99);
                    cells beyond it saturate, as in the paper ("regions ... are sacrificed")
  --mark-l4         mark station L4 with a small star
Writes OUT.png and OUT.pdf, and prints mean/min/max of every metabolite.

The PRMT scores are read unchanged from the Figure 3 run (build_fig3/compute_prmt_fig3.py), so they share its
reference (mean of log2 abundances over all 40 dates x 1,646 cells, 2007-2010) and are comparable with Figure 3.
The paper maps a monthly average; the Figure 3 run has one week per month in 2009, so this is the week of
7 December 2009 (+/-3 days). Rows are "<date>_<lat>_<lon>"; cells missing from the table (land) are drawn black.
Colours follow Figure 2: red = positive = relative capacity to CONSUME, blue = negative = to ACCUMULATE.
"""
import argparse, zipfile
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

METS = [('Trimethylamine N-oxide', 'TMAO'), ('Phosphatidylethanolamine', 'Phosphatidylethanolamine'),
        ('Methanethiol', 'Methanethiol'), ('Phosphonoacetate', 'Phosphonoacetate'), ('Acetate', 'Acetate'),
        ('CO2', 'CO$_2$')]
L4_LAT, L4_LON = 50.25, -4.217


def regular_grid(lat, lon):
    """Index every cell on a regular lat/lon grid (steps taken from the data). Same as make_figure2.py."""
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


def read_prmt(path):
    """PRMT table from the Figure 3 zip (one TSV per year) or a single TSV."""
    if path.endswith('.zip'):
        with zipfile.ZipFile(path) as zf:
            return pd.concat([pd.read_csv(zf.open(n), sep='\t', index_col=0) for n in sorted(zf.namelist())])
    return pd.read_csv(path, sep='\t', index_col=0)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--prmt', default='../build_fig3/PRMT_grid_all/prmt_by_year.zip')
    ap.add_argument('--date', default='2009-12-07')
    ap.add_argument('--clip-pct', type=float, default=99)
    ap.add_argument('--mark-l4', action='store_true')
    ap.add_argument('--out', default='figure4_replication')
    a = ap.parse_args()

    pr = read_prmt(a.prmt)
    pr.index = pr.index.astype(str)
    miss = [c for c, _ in METS if c not in pr.columns]
    if miss: raise SystemExit(f'{a.prmt} has no column(s) {miss}')
    parts = pr.index.str.split('_')
    sel = parts.str[0] == a.date
    if not sel.any():
        raise SystemExit(f'{a.prmt} has no rows for {a.date}; dates in 2009: '
                         f'{sorted(d for d in parts.str[0].unique() if d.startswith("2009"))}')
    pr = pr[sel]
    lat = parts[sel].str[1].astype(float).to_numpy()
    lon = parts[sel].str[2].astype(float).to_numpy()
    print(f'{a.date}: {len(pr)} cells')

    ilat, ilon, shape, lat_e, lon_e = regular_grid(lat, lon)
    aspect = 1 / np.cos(np.radians(np.mean(lat_e)))
    fig, axes = plt.subplots(2, 3, figsize=(15, 6.4), gridspec_kw=dict(wspace=0.32, hspace=0.22))
    summary = []
    for k, (ax, (col, label)) in enumerate(zip(axes.ravel(), METS)):
        v = pr[col].to_numpy(float)
        vmax = float(np.nanpercentile(np.abs(v), a.clip_pct)) or 1.0
        ax.set_facecolor('black')                                      # land / masked cells
        mesh = ax.pcolormesh(lon_e, lat_e, np.ma.masked_invalid(to_map(v, ilat, ilon, shape)), cmap='RdBu_r',
                             norm=TwoSlopeNorm(vcenter=0.0, vmin=-vmax, vmax=vmax), shading='flat')
        if a.mark_l4:
            ax.plot(L4_LON, L4_LAT, marker='*', ms=7, mfc='white', mec='k', mew=0.5)
        ax.set_aspect(aspect)
        ax.set_xlim(lon_e[0], lon_e[-1]); ax.set_ylim(lat_e[0], lat_e[-1])
        ax.set_xticks([]); ax.set_yticks([])
        ax.set_title(f'({"abcdef"[k]}) {label}', fontsize=11, fontweight='bold', loc='left')
        cb = fig.colorbar(mesh, ax=ax, fraction=0.035, pad=0.02, extend='both')
        cb.ax.tick_params(labelsize=7)
        cb.set_label('<- accumulating   consuming ->', fontsize=7)
        summary.append({'metabolite': col, 'mean': v.mean(), 'min': v.min(), 'max': v.max(),
                        'colour range +/-': vmax, '% cells saturated': 100 * np.mean(np.abs(v) > vmax)})
    fig.suptitle(f'PRMT scores, Western English Channel, week of {a.date} (replication)', fontsize=12)
    for ext in ('png', 'pdf'):
        fig.savefig(f'{a.out}.{ext}', dpi=200, bbox_inches='tight')
    print(pd.DataFrame(summary).round(3).to_string(index=False))
    print(f'wrote {a.out}.png and {a.out}.pdf')


if __name__ == '__main__':
    main()
