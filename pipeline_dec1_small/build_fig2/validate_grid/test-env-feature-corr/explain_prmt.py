#!/usr/bin/env python3
"""What drives our grid PRMT? Predictor importance, Order and enzyme drivers of one metabolite, metabolite ranking.

usage (from build_fig2/; paths as in the README):
  python3 explain_prmt.py --inputs build_inputs/grid_inputs_2008.tsv --orders grid_pred_orders.tsv \
      --equations ../final_map_training/MAP_V6_8vars_max15_auto15/MAP_equations_retrained_PySR.tsv \
      --clip-ranges ../final_map_training/MAP_V6_8vars_max15_auto15/order_ranges_fit_dates.tsv \
      --s1 ../get_EC/S1_EC_by_24Orders_matrix.txt --M ../get_M/M_matrix_counts_v2/M.tsv \
      --compounds ../get_M/M_matrix_counts_v2/compounds.tsv --apply-map ../final_map_training/apply_map.py \
      --outdir explain_prmt
PRMT is recomputed exactly as compute_prmt.py does (quantile normalisation, log2(x + 0.001), minus the mean over
all cell-weeks, x M), so no large PRMT file is read.

Outputs (OUTDIR), for the focus compound (default CO2, KEGG C00011):
  predictor_importance.tsv  permutation importance: shuffle ONE predictor across the cells of each week, rerun
                            MAP -> genes -> PRMT, and measure how much PRMT-<focus> changes
                            (1 - Spearman(original, shuffled): 0 = predictor irrelevant, ~1 = everything depends on it),
                            plus the plain Spearman between the predictor and PRMT-<focus> (pooled and within weeks)
                            and which Orders' equations use the predictor (directly or through parent Orders)
  order_drivers.tsv         Spearman between each Order's predicted abundance and PRMT-<focus>
  enzyme_drivers.tsv        PRMT-<focus> = sum over enzymes of (fold-change x M); each enzyme's share of the
                            variance of PRMT-<focus> (shares sum to 1; negative = works against the total),
                            its M weight, and the Orders that carry it (from S1)
  metabolite_ranking.tsv    every metabolite: SD across cell-weeks, number of enzymes (n_ECs), SD per enzyme,
                            seasonal share (fraction of variance between weeks), correlation with PRMT-<focus>
  summary.txt               the top rows of each table (also printed)
"""
import argparse, importlib.util, os, re, sys
import numpy as np, pandas as pd

COFACTORS = {'C00001', 'C00002', 'C00003', 'C00004', 'C00005', 'C00006', 'C00008', 'C00009', 'C00010',
             'C00013', 'C00020', 'C00080'}   # H2O ATP NAD+ NADH NADPH NADP+ ADP Pi CoA PPi AMP H+


def load_module(path):
    spec = importlib.util.spec_from_file_location('apply_map', path)
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m


def quantile_normalise(X):
    order = np.argsort(X, axis=1, kind='stable')
    ref = np.take_along_axis(X, order, axis=1).mean(axis=0)
    out = np.empty_like(X)
    np.put_along_axis(out, order, np.broadcast_to(ref, X.shape), axis=1)
    return out


def fold_changes(EC):
    G = np.log2(quantile_normalise(EC) + 1e-3)
    return G - G.mean(axis=0, keepdims=True)


def rank(v):
    return pd.Series(v).rank().to_numpy()


def spearman(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    if np.std(a) == 0 or np.std(b) == 0:
        return np.nan
    return float(np.corrcoef(rank(a), rank(b))[0, 1])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for k in ('inputs', 'orders', 'equations', 'clip_ranges', 's1', 'M', 'compounds', 'apply_map'):
        ap.add_argument('--' + k.replace('_', '-'), required=True)
    ap.add_argument('--focus', default='C00011', help='KEGG compound ID to explain (default C00011 = CO2)')
    ap.add_argument('--model', choices=['map', 'nonann'], default='map')
    ap.add_argument('--repeats', type=int, default=3, help='shuffles per predictor (averaged)')
    ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--outdir', default='explain_prmt')
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    A = load_module(a.apply_map)
    rng = np.random.default_rng(a.seed)

    inp = pd.read_csv(a.inputs, sep='\t', index_col=0); inp.index = inp.index.astype(str)
    orders_obs = pd.read_csv(a.orders, sep='\t', index_col=0); orders_obs.index = orders_obs.index.astype(str)
    rows = inp.index.intersection(orders_obs.index)
    inp, orders_obs = inp.loc[rows], orders_obs.loc[rows]
    wk = inp['week'].to_numpy()

    eqt = pd.read_csv(a.equations, sep='\t', dtype=str).fillna('')
    col = 'MAP_equation' if a.model == 'map' else 'nonANN_equation'
    eq = pd.DataFrame({'abbrev': eqt['abbrev'], 'equation': eqt[col]})
    taxa = list(eqt['taxon'])
    rg = pd.read_csv(a.clip_ranges, sep='\t', index_col=0)
    clip = {ab: (float(rg.loc[t, 'min']), float(rg.loc[t, 'max'])) for ab, t in zip(eqt['abbrev'], taxa)}
    preds = sorted({n for t in eq['equation'] for n in A.compile_equation(t)[1]} - set(eqt['abbrev']))
    print(f'{len(rows)} cell-weeks; predictors used by the {a.model} equations: {preds}')

    S1 = pd.read_csv(a.s1, sep='\t', index_col=0); S1.index = S1.index.astype(str).str.strip()
    M = pd.read_csv(a.M, sep='\t', index_col=0); M.index = M.index.astype(str)
    comp = pd.read_csv(a.compounds, sep='\t').set_index('compound')
    ecs = [e for e in S1.index if e in M.index]
    S1e = S1.loc[ecs, taxa].to_numpy(float)                      # ECs x Orders
    Mm = M.loc[ecs].to_numpy(float)                              # ECs x compounds
    if a.focus not in M.columns:
        sys.exit(f'{a.focus} is not a column of M')
    fi = list(M.columns).index(a.focus)
    fname = str(comp.loc[a.focus, 'name']) if a.focus in comp.index else a.focus

    def orders_from(env_df):
        env = {c: env_df[c].to_numpy(float) for c in preds}
        vals, _ = A.predict(eq, env, None, 'predicted', clip=clip)
        P = np.column_stack([vals[ab] for ab in eqt['abbrev']])
        s = P.sum(axis=1, keepdims=True); s[s == 0] = np.nan
        return 100 * P / s

    def prmt_focus(P):
        D = fold_changes(np.nan_to_num(P / 100) @ S1e.T)
        return D @ Mm[:, fi], D

    P0 = orders_from(inp)
    chk = np.nanmax(np.abs(P0 - orders_obs[taxa].to_numpy(float)))
    print(f'MAP rerun vs grid_pred_orders.tsv: max |difference| {chk:.2g} (should be ~0)')
    y0, D0 = prmt_focus(P0)

    # ---- predictor importance ----
    direct = {ab: set(A.compile_equation(t)[1]) for ab, t in zip(eq['abbrev'], eq['equation'])}
    def vars_of(ab, seen=()):
        out = direct[ab] & set(preds)
        for p in (direct[ab] & set(direct)) - {ab} - set(seen):
            out |= vars_of(p, seen + (ab,))
        return out
    users = {p: [t for ab, t in zip(eqt['abbrev'], taxa) if p in vars_of(ab)] for p in preds}
    imp = []
    for p in preds:
        drops = []
        for _ in range(a.repeats):
            sh = inp.copy()
            for w in np.unique(wk):                               # shuffle within each week: keeps the season
                idx = np.where(wk == w)[0]
                sh.iloc[idx, sh.columns.get_loc(p)] = sh[p].to_numpy()[rng.permutation(idx)]
            y1, _ = prmt_focus(orders_from(sh))
            drops.append(1 - spearman(y0, y1))
        within = np.nanmean([spearman(inp[p].to_numpy()[wk == w], y0[wk == w]) for w in np.unique(wk)])
        imp.append(dict(predictor=p, permutation_importance=float(np.mean(drops)),
                        spearman_pooled=spearman(inp[p], y0), spearman_within_week=float(within),
                        n_orders_using=len(users[p]), orders_using=', '.join(users[p])))
        print(f'  {p}: permutation importance {np.mean(drops):.3f}')
    imp = pd.DataFrame(imp).sort_values('permutation_importance', ascending=False)
    imp.round(3).to_csv(os.path.join(a.outdir, 'predictor_importance.tsv'), sep='\t', index=False)

    # ---- Order drivers ----
    od = pd.DataFrame({'order': taxa,
                       'spearman_with_focus': [spearman(P0[:, j], y0) for j in range(len(taxa))],
                       'mean_pct': P0.mean(axis=0), 'sd_pct': P0.std(axis=0)}).sort_values(
        'spearman_with_focus', key=lambda s: -s.abs())
    od.round(3).to_csv(os.path.join(a.outdir, 'order_drivers.tsv'), sep='\t', index=False)

    # ---- enzyme drivers: variance decomposition of PRMT-focus ----
    nz = np.where(Mm[:, fi] != 0)[0]
    C = D0[:, nz] * Mm[nz, fi]                                     # contribution of each enzyme
    yc = y0 - y0.mean()
    share = ((C - C.mean(axis=0)) * yc[:, None]).mean(axis=0) / yc.var()
    carriers = []
    for k in nz:
        w = S1e[k] / S1e[k].sum() if S1e[k].sum() > 0 else S1e[k]
        top = np.argsort(-w)[:3]
        carriers.append(', '.join(f'{taxa[t]} {100 * w[t]:.0f}%' for t in top if w[t] > 0.05))
    ed = pd.DataFrame({'EC': [ecs[k] for k in nz], 'M_weight': Mm[nz, fi], 'variance_share': share,
                       'sd_contribution': C.std(axis=0), 'main_carriers_in_S1': carriers}
                      ).sort_values('variance_share', ascending=False)
    ed.round(4).to_csv(os.path.join(a.outdir, 'enzyme_drivers.tsv'), sep='\t', index=False)

    # ---- metabolite ranking ----
    Pall = D0 @ Mm                                                  # all metabolites
    sd = Pall.std(axis=0)
    nec = (Mm != 0).sum(axis=0)
    weeks = np.unique(wk)
    means = np.vstack([Pall[wk == w].mean(axis=0) for w in weeks])
    counts = np.array([(wk == w).sum() for w in weeks])[:, None]
    between = ((means - Pall.mean(axis=0)) ** 2 * counts).sum(axis=0) / len(wk)
    var = Pall.var(axis=0); var[var == 0] = np.nan
    yr = rank(y0)
    corr = np.array([np.corrcoef(rank(Pall[:, j]), yr)[0, 1] if sd[j] > 0 else np.nan for j in range(Pall.shape[1])])
    mr = pd.DataFrame({'compound': M.columns,
                       'name': [str(comp.loc[c, 'name']) if c in comp.index else c for c in M.columns],
                       'n_ECs': nec, 'sd': sd, 'sd_per_enzyme': sd / np.maximum(nec, 1),
                       'seasonal_share': between / var, 'spearman_with_focus': corr,
                       'cofactor': [c in COFACTORS for c in M.columns]})
    mr = mr.sort_values('sd', ascending=False)
    mr.round(4).to_csv(os.path.join(a.outdir, 'metabolite_ranking.tsv'), sep='\t', index=False)

    # ---- summary ----
    sel = mr[(~mr.cofactor) & (mr.n_ECs >= 5)]
    lines = [f'Drivers of PRMT-{fname} ({a.focus}) on the grid ({len(rows)} cell-weeks, model={a.model})', '',
             'Predictor importance (permutation within weeks: 1 - Spearman(original, shuffled)):',
             imp[['predictor', 'permutation_importance', 'spearman_within_week', 'spearman_pooled', 'n_orders_using']
                 ].round(3).to_string(index=False), '',
             f'Orders most associated with PRMT-{fname} (Spearman):',
             od.head(8).round(3).to_string(index=False), '',
             f'Enzymes explaining most of the variance of PRMT-{fname} ({len(nz)} enzymes touch it):',
             ed.head(12).round(3).to_string(index=False), '',
             'Metabolites with the largest PRMT spread (cofactors excluded, >= 5 enzymes):',
             sel.head(15)[['name', 'n_ECs', 'sd', 'seasonal_share', 'spearman_with_focus']].round(3).to_string(index=False), '',
             'Metabolites with the strongest seasonal signal (cofactors excluded, >= 5 enzymes):',
             sel.sort_values('seasonal_share', ascending=False).head(15)[
                 ['name', 'n_ECs', 'sd', 'seasonal_share', 'spearman_with_focus']].round(3).to_string(index=False)]
    text = '\n'.join(lines)
    print('\n' + text)
    open(os.path.join(a.outdir, 'summary.txt'), 'w').write(text + '\n')


if __name__ == '__main__':
    main()