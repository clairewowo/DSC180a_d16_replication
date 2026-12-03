#!/usr/bin/env python3
"""Compare our grid PRMT (compute_prmt.py, M_matrix_counts_v2) with the paper's S4 PRMT across the Western English
Channel for the four weeks of 2008: tests T1, T2, T3 for one compound (default CO2).

usage (from build_fig2/validate_grid/):
  python3 validate_grid_s4.py --prmt ../PRMT_grid_2008/prmt_by_date.tsv \
      --inputs ../build_inputs/grid_inputs_2008.tsv --s4-dir <folder with MAR/JUN/AUG/DEC_PRMTscores.txt> \
      --cache-dir validation_S4/s4_cache --outdir validation_S4
  The S4 files are read once and cached in --cache-dir (one .pkl per month); later runs reuse the cache and do
  not need --s4-dir. An existing cache from the earlier version of this script works as it is.

Steps
  1. S4 rows "2008-03-17T12:00:00.000Z,lat,lon" (the AUG file holds 2008-09-22) are paired with our weeks by date.
  2. The compound is matched by name on both sides (case and punctuation ignored; S4 writes ( ) [ ] as
     _LPR_ _RPR_ _LBK_ _RBK_).
  3. S4 is regridded onto our grid: the S4 cells inside each of our cells are averaged (S4 is finer), so each of
     our cells counts once. Cells that are land on either side are dropped.
  4. Both sides are re-referenced the same way: the compound minus its mean over the shared cell-weeks.
Tests
  T1 seasonal change   per cell, week B - week A, ours vs S4: Spearman across cells, % of cells with the same sign,
                       and the mean change on each side (does the whole box shift the same way?)
  T2 box mean          mean of each week after re-referencing, ours vs S4: same sign?
  T3 spatial pattern   within each week, Spearman across cells and % of cells with the same sign
  T1 and T3 are repeated on cells whose 8 predictors are all inside the L4 training range (n_vars_outside == 0).
Spearman = correlation of the RANKS of the cells on the two sides: +1 same order, 0 unrelated, -1 reversed; it ignores
scale (ours is ~100x S4) and any shift shared by every cell. Neighbouring cells are not independent, so no p-values.

Outputs in OUTDIR: metrics.tsv, summary.txt, maps_compare.png (our map vs S4, each z-scored, one column per week)
"""
import argparse, os, re, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

MONTH_FILES = {'MAR': 'MAR_PRMTscores.txt', 'JUN': 'JUN_PRMTscores.txt',
               'AUG': 'AUG_PRMTscores.txt', 'DEC': 'DEC_PRMTscores.txt'}
LABEL = re.compile(r'(\d{4}-\d{2}-\d{2})(?:T[\d:.]+Z?)?,\s*(-?[\d.]+),\s*(-?[\d.]+)')
MONTH_NAME = {'03': 'Mar', '06': 'Jun', '09': 'Sep', '12': 'Dec'}


def key(name):
    """Spelling-insensitive metabolite key."""
    name = str(name)
    for t in ('_LPR_', '_RPR_', '_LBK_', '_RBK_'):
        name = name.replace(t, '')
    return re.sub(r'[^A-Za-z0-9]+', '', name).lower()


def our_key(col):
    """Our names: 'CO2' or 'CO2 [C00011]' (compute_prmt adds the ID when two compounds share a name)."""
    return key(re.sub(r'\s*\[[CG]\d{5}\]$', '', str(col)).split(';')[0])


def find_column(columns, target, keyfn):
    hits = [c for c in columns if keyfn(c) == key(target)]
    if len(hits) != 1:
        sys.exit(f'compound {target!r}: {len(hits)} matching columns ({hits[:5]}); need exactly one')
    return hits[0]


def spearman(a, b):
    a, b = pd.Series(np.asarray(a, float)), pd.Series(np.asarray(b, float))
    ok = a.notna() & b.notna()
    if ok.sum() < 5 or a[ok].nunique() < 2 or b[ok].nunique() < 2:
        return np.nan
    return float(np.corrcoef(a[ok].rank(), b[ok].rank())[0, 1])


def sign_agree(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    ok = np.isfinite(a) & np.isfinite(b) & (a != 0) & (b != 0)
    return float(np.mean(np.sign(a[ok]) == np.sign(b[ok]))) if ok.any() else np.nan


def load_s4(s4_dir, cache_dir):
    os.makedirs(cache_dir, exist_ok=True)
    out = {}
    for m, fn in MONTH_FILES.items():
        cache = os.path.join(cache_dir, f'{m}.pkl')
        if os.path.exists(cache):
            out[m] = pd.read_pickle(cache)
            continue
        if not s4_dir:
            sys.exit(f'no cached {cache}: give --s4-dir')
        path = os.path.join(s4_dir, fn)
        if not os.path.exists(path):
            sys.exit(f'missing {path}')
        print(f'reading {path} (slow, once) ...', flush=True)
        df = pd.read_csv(path, sep='\t', index_col=0, encoding_errors='replace', low_memory=False)
        lab = df.index.astype(str).str.extract(LABEL)
        ok = lab.notna().all(axis=1).to_numpy()
        if not ok.any():
            sys.exit(f'{path}: no row labels like "2008-03-17T12:00:00.000Z,50.25,-4.21"; first: {df.index[0]!r}')
        df = df.loc[ok].apply(pd.to_numeric, errors='coerce').astype('float32')
        df.index = pd.MultiIndex.from_arrays([lab.loc[ok, 0].to_numpy(), lab.loc[ok, 1].astype(float).to_numpy(),
                                              lab.loc[ok, 2].astype(float).to_numpy()], names=['date', 'lat', 'lon'])
        df = df.loc[:, ~df.columns.duplicated()]
        df.to_pickle(cache)
        out[m] = df
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--prmt', default='../PRMT_grid_2008/prmt_by_date.tsv')
    ap.add_argument('--inputs', default='../build_inputs/grid_inputs_2008.tsv')
    ap.add_argument('--s4-dir', default=None)
    ap.add_argument('--cache-dir', default=None, help='S4 cache folder (default OUTDIR/s4_cache)')
    ap.add_argument('--compound', default='CO2')
    ap.add_argument('--outdir', default='validation_S4')
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    cache_dir = a.cache_dir or os.path.join(a.outdir, 's4_cache')

    # ours (only the needed column is kept)
    sep = '\t' if a.prmt.endswith(('.tsv', '.txt')) else ','
    header = pd.read_csv(a.prmt, sep=sep, index_col=0, nrows=0).columns
    ocol = find_column(header, a.compound, our_key)
    ours = pd.read_csv(a.prmt, sep=sep, index_col=0, usecols=[0, list(header).index(ocol) + 1])[ocol]
    ours.index = ours.index.astype(str)
    inp = pd.read_csv(a.inputs, sep='\t', index_col=0)
    inp.index = inp.index.astype(str)
    rows = ours.index.intersection(inp.index)
    if not len(rows):
        sys.exit('no common rows between --prmt and --inputs (expected names like 2008-03-17_50.250_-4.217)')
    ours, inp = ours.loc[rows], inp.loc[rows]
    weeks = sorted(inp['week'].unique())

    def axis(v):
        u = np.unique(np.round(v, 4))
        return u.min(), float(np.median(np.diff(u)))
    la0, dla = axis(inp['lat'].to_numpy())
    lo0, dlo = axis(inp['lon'].to_numpy())
    inp['ilat'] = np.round((inp['lat'] - la0) / dla).astype(int)
    inp['ilon'] = np.round((inp['lon'] - lo0) / dlo).astype(int)

    # S4: week pairing, compound column, regridding
    s4 = load_s4(a.s4_dir, cache_dir)
    scol = find_column(next(iter(s4.values())).columns, a.compound, key)
    parts, log = [], []
    for m, df in s4.items():
        d = pd.Timestamp(sorted(set(df.index.get_level_values(0)))[0])
        w = min(weeks, key=lambda x: abs((pd.Timestamp(x) - d).days))
        log.append(f'S4 {m} ({d.date()}) -> our week {w} ({abs((pd.Timestamp(w) - d).days)} days apart)')
        sub = pd.DataFrame({'v': df[scol].astype(float).to_numpy(),
                            'ilat': np.round((df.index.get_level_values(1) - la0) / dla).astype(int),
                            'ilon': np.round((df.index.get_level_values(2) - lo0) / dlo).astype(int)})
        agg = sub.groupby(['ilat', 'ilon'])['v'].mean()
        mine = inp[inp['week'] == w]
        idx = pd.MultiIndex.from_arrays([mine['ilat'], mine['ilon']])
        vals = agg.reindex(idx).to_numpy()
        parts.append(pd.Series(vals, index=mine.index))
    S = pd.concat(parts).dropna()
    shared = S.index.intersection(ours.index)
    o = ours.loc[shared].astype(float)
    s = S.loc[shared].astype(float)
    I = inp.loc[shared]
    o, s = o - o.mean(), s - s.mean()                            # same re-referencing on both sides
    wk = I['week']
    inr = (I['n_vars_outside'] == 0) if 'n_vars_outside' in I.columns else pd.Series(False, index=I.index)
    cell = I['ilat'].astype(str) + '_' + I['ilon'].astype(str)
    mn = lambda w: MONTH_NAME.get(w[5:7], w)

    met = []
    for w in weeks:                                              # T3
        sel = wk == w
        met.append(dict(test='T3 spatial', compare=mn(w), n=int(sel.sum()), spearman=spearman(o[sel], s[sel]),
                        sign_agree=sign_agree(o[sel], s[sel]), n_in_range=int((sel & inr).sum()),
                        spearman_in_range=spearman(o[sel & inr], s[sel & inr])))
    for i in range(len(weeks)):                                  # T1
        for j in range(i + 1, len(weeks)):
            wa, wb = weeks[i], weeks[j]
            A = pd.DataFrame({'o': o[wk == wa].values, 's': s[wk == wa].values, 'r': inr[wk == wa].values},
                             index=cell[wk == wa])
            B = pd.DataFrame({'o': o[wk == wb].values, 's': s[wk == wb].values}, index=cell[wk == wb])
            c = A.index.intersection(B.index)
            do, ds, r = B.loc[c, 'o'] - A.loc[c, 'o'], B.loc[c, 's'] - A.loc[c, 's'], A.loc[c, 'r']
            met.append(dict(test='T1 change', compare=f'{mn(wb)}-{mn(wa)}', n=len(c), spearman=spearman(do, ds),
                            sign_agree=sign_agree(do, ds), n_in_range=int(r.sum()),
                            spearman_in_range=spearman(do[r], ds[r]), ours=float(do.mean()), S4=float(ds.mean())))
    for w in weeks:                                              # T2
        bo, bs = float(o[wk == w].mean()), float(s[wk == w].mean())
        met.append(dict(test='T2 box mean', compare=mn(w), n=int((wk == w).sum()), ours=bo, S4=bs,
                        sign_agree=float(np.sign(bo) == np.sign(bs))))
    preds = [p for p in ['MO2', 'MNT', 'MPO', 'MCH', 'MKD', 'MTM', 'MSL', 'MLD'] if p in I.columns]
    base = []
    for p in preds:                                              # baseline: within-week Spearman, mean over weeks
        rs_s4 = [spearman(I.loc[wk == w, p], s[wk == w]) for w in weeks]
        rs_o = [spearman(I.loc[wk == w, p], o[wk == w]) for w in weeks]
        rs_s4 = [r for r in rs_s4 if np.isfinite(r)]; rs_o = [r for r in rs_o if np.isfinite(r)]
        base.append(dict(predictor=p, S4=float(np.mean(rs_s4)) if rs_s4 else np.nan,
                         ours=float(np.mean(rs_o)) if rs_o else np.nan))
        met.append(dict(test='baseline S4 vs predictor', compare=p, n=len(s), spearman=base[-1]['S4']))
        met.append(dict(test='baseline ours vs predictor', compare=p, n=len(o), spearman=base[-1]['ours']))
    base = pd.DataFrame(base)
    cols = ['test', 'compare', 'n', 'spearman', 'sign_agree', 'n_in_range', 'spearman_in_range', 'ours', 'S4']
    Mt = pd.DataFrame(met).reindex(columns=cols)
    Mt.round(3).to_csv(os.path.join(a.outdir, 'metrics.tsv'), sep='\t', index=False)

    t1 = Mt[Mt.test == 'T1 change']; t2 = Mt[Mt.test == 'T2 box mean']; t3 = Mt[Mt.test == 'T3 spatial']
    lines = [f'Grid PRMT vs paper S4: compound {a.compound} (ours: {ocol!r}, S4: {scol!r})',
             f'ours: {a.prmt}',
             *log,
             f'{len(shared)} shared cell-weeks ({len(shared) / len(rows):.0%} of ours); '
             f'{int(inr.sum())} of them with all predictors inside the L4 training range', '',
             'T2 box mean per week (after re-referencing; same sign = same direction relative to the 4-week average):',
             t2[['compare', 'ours', 'S4', 'sign_agree']].round(3).to_string(index=False),
             f'  same sign in {int(t2.sign_agree.sum())}/{len(t2)} weeks', '',
             'T1 change between weeks (ours/S4 = mean change over the box; spearman = spatial pattern of the change):',
             t1[['compare', 'ours', 'S4', 'sign_agree', 'spearman', 'spearman_in_range']].round(3).to_string(index=False), '',
             'T3 spatial pattern within each week:',
             t3[['compare', 'spearman', 'sign_agree', 'spearman_in_range', 'n_in_range']].round(3).to_string(index=False), '',
             'Baseline: Spearman of each predictor with PRMT-' + a.compound + ' within each week (mean over weeks).',
             'If S4 tracks a predictor about as well as it tracks our PRMT (T3), agreement could be a shared driver;',
             'if S4 tracks none of them, its spatial pattern comes from inputs we do not have.',
             (base.rename(columns={'S4': 'S4_vs_predictor', 'ours': 'ours_vs_predictor'}).round(3).to_string(index=False)
              if len(base) else '  (no predictor columns in --inputs)'), '',
             'Spearman: correlation of the ranks of the cells on the two sides (+1 same order, 0 unrelated, -1 reversed);',
             'it ignores scale and any shift shared by every cell. sign_agree: share of cells (T1, T3) or weeks (T2)',
             'with the same sign. No p-values: neighbouring cells are not independent, and there are only 4 weeks.']
    text = '\n'.join(lines)
    print(text)
    open(os.path.join(a.outdir, 'summary.txt'), 'w').write(text + '\n')

    # maps: ours vs S4, each z-scored over all its shared cell-weeks
    zo, zs = (o - o.mean()) / o.std(), (s - s.mean()) / s.std()
    nla, nlo = int(I['ilat'].max()) + 1, int(I['ilon'].max()) + 1
    lat_e = la0 + (np.arange(nla + 1) - 0.5) * dla
    lon_e = lo0 + (np.arange(nlo + 1) - 0.5) * dlo
    lim = float(np.nanpercentile(np.abs(np.concatenate([zo, zs])), 99))
    fig, ax = plt.subplots(2, len(weeks), figsize=(3.2 * len(weeks) + 1, 5), squeeze=False)
    for r_, (lab, z) in enumerate((('Copernicus', zo), ('paper S4 (regridded)', zs))):
        for c_, w in enumerate(weeks):
            sel = wk == w
            g = np.full((nla, nlo), np.nan)
            g[I.loc[sel, 'ilat'], I.loc[sel, 'ilon']] = z[sel]
            axx = ax[r_, c_]
            axx.set_facecolor('black')
            mesh = axx.pcolormesh(lon_e, lat_e, np.ma.masked_invalid(g), cmap='RdBu_r', norm=TwoSlopeNorm(0, -lim, lim))
            axx.set_aspect(1 / np.cos(np.radians(np.mean(lat_e)))); axx.set_xticks([]); axx.set_yticks([])
            if r_ == 0: axx.set_title(mn(w), fontsize=12, fontweight='bold')
            if c_ == 0: axx.set_ylabel(lab, fontsize=10)
    cb = fig.colorbar(mesh, ax=ax.ravel().tolist(), fraction=0.02)
    cb.set_label(f'PRMT-{a.compound} (z-score per side)\n<- accumulating   consuming ->')
    fig.suptitle(f'PRMT-{a.compound}: Our Replication (Copernicus) vs Larsen et al. (S4), '
                 'Western English Channel 2008')
    fig.savefig(os.path.join(a.outdir, 'maps_compare.png'), dpi=180, bbox_inches='tight')
    plt.close(fig)
    print(f'\nwrote {a.outdir}/metrics.tsv, summary.txt, maps_compare.png')


if __name__ == '__main__':
    main()