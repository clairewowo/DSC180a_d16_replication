#!/usr/bin/env python3
"""Evaluate MAP / non-ANN equations to get a predicted community vector per date.

usage:
  python3 apply_map.py EQUATIONS.tsv TABLE.tsv OUT.tsv [--model map|nonann] [--parents predicted|observed]
                       [--clip-ranges order_ranges_fit_dates.tsv]

EQUATIONS.tsv  written by train_map_pysr.py (columns: taxon, abbrev, nonANN_equation, MAP_equation, ...)
TABLE.tsv      training_table_by_date.tsv (date index, environmental predictors, observed Order columns)
OUT.tsv        predicted community: one row per date, one column per Order, each row sums to 100.
               Also written next to it: OUT_scores.tsv (per-date Bray-Curtis similarity) and
               OUT_order_r.tsv (per-Order correlation of predicted vs observed across dates).

How it works
  1. Each equation is parsed (numbers, names, + - * / ** only; nothing else is executed).
  2. Equations are evaluated in dependency order: an Order whose equation uses other Orders
     (MAP) is evaluated after those Orders.
  3. --parents predicted (default, the honest setting): children use the PREDICTED values of
     their parent Orders. --parents observed: children use the OBSERVED values, which is how
     the equations were fitted; useful only to see how much in-sample fit depends on that.
  4. Negative values are clipped to 0, non-finite values (e.g. divide by zero) are set to 0
     and reported, then each date's 24 values are rescaled to sum to 100.
  5. Observed Orders are rescaled to sum to 100 the same way, and the weighted Bray-Curtis
     similarity = sum_i min(predicted_i, observed_i)  (0-100) is computed per date. A
     leave-one-out mean-community baseline (the mean of the OTHER dates' observed vectors)
     is scored the same way, so you can see whether the model beats "predict the average".
"""
import argparse, ast, os, sys
import numpy as np
import pandas as pd

_BINOPS = (ast.Add, ast.Sub, ast.Mult, ast.Div, ast.Pow)
_ALLOWED = (ast.Expression, ast.BinOp, ast.UnaryOp, ast.USub, ast.UAdd, ast.Load) + _BINOPS


def compile_equation(text):
    """Parse one equation; allow only numbers, names, + - * / ** and parentheses."""
    tree = ast.parse(text.strip().replace('^', '**'), mode='eval')
    names = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Name):
            names.add(node.id)
        elif isinstance(node, ast.Constant):
            if not isinstance(node.value, (int, float)):
                raise ValueError(f'non-numeric constant in equation: {text}')
        elif not isinstance(node, _ALLOWED):
            raise ValueError(f'unsupported syntax ({type(node).__name__}) in equation: {text}')
    return compile(tree, '<equation>', 'eval'), names


def evaluation_order(parents):
    """Topological order of Orders given {abbrev: [parent abbrevs]}; error on a cycle."""
    order, done, todo = [], set(), list(parents)
    while todo:
        ready = [a for a in todo if all(p in done for p in parents[a])]
        if not ready:
            raise ValueError('equations contain a cycle (or depend on one) among: ' + ', '.join(todo))
        for a in ready:
            order.append(a)
            done.add(a)
        todo = [a for a in todo if a not in done]
    return order


def predict(eq, env, obs_raw=None, parents='predicted', clip=None, clipped=None):
    """eq: DataFrame with columns abbrev, equation. env: {name: array}. Returns ({abbrev: array}, {abbrev: n_nonfinite}).
    clip: optional {abbrev: (lo, hi)}; each Order's value is limited to that range (before it feeds child Orders).
    clipped: optional dict that is filled with {abbrev: number of values changed by the clip}."""
    n = len(next(iter(env.values())))
    abbrevs = list(eq['abbrev'])
    comp, par = {}, {}
    for a, text in zip(eq['abbrev'], eq['equation']):
        if not str(text).strip():
            sys.exit(f'ERROR: empty equation for {a}')
        comp[a], names = compile_equation(str(text))
        unknown = names - set(env) - set(abbrevs)
        if unknown:
            sys.exit(f'ERROR: equation for {a} uses {sorted(unknown)}, which are neither columns of the table nor Order abbreviations')
        par[a] = sorted(names & set(abbrevs))
    values, nonfinite = {}, {}
    for a in evaluation_order(par):
        ns = dict(env)
        for p in par[a]:
            ns[p] = obs_raw[p] if parents == 'observed' else values[p]
        try:
            with np.errstate(all='ignore'):
                v = np.asarray(eval(comp[a], {'__builtins__': {}}, ns), dtype=float)
        except ZeroDivisionError:
            v = np.full(n, np.nan)
        v = np.broadcast_to(v, (n,)).copy()
        bad = ~np.isfinite(v)
        if bad.any():
            nonfinite[a] = int(bad.sum())
            v[bad] = 0.0
        v = np.clip(v, 0.0, None)
        if clip and a in clip:
            lo, hi = clip[a]
            w = np.clip(v, lo, hi)
            if clipped is not None:
                clipped[a] = int(np.sum(w != v))
            v = w
        values[a] = v
    return values, nonfinite


def normalise(df):
    """Rescale each row to sum to 100 (rows that sum to 0 become NaN)."""
    s = df.sum(axis=1)
    return 100.0 * df.div(s.where(s > 0), axis=0)


def safe_corr(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    if len(a) < 3 or np.ptp(a) == 0 or np.ptp(b) == 0:   # constant (exactly equal values) -> undefined
        return np.nan
    return float(np.corrcoef(a, b)[0, 1])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('equations'); ap.add_argument('table'); ap.add_argument('out')
    ap.add_argument('--model', choices=['map', 'nonann'], default='map')
    ap.add_argument('--parents', choices=['predicted', 'observed'], default='predicted')
    ap.add_argument('--clip-ranges', default=None,
                    help='TSV (taxon, min, max) such as order_ranges_fit_dates.tsv from the trainer: every predicted Order is '
                         'limited to the range it had on the fitted dates, so a pole or extrapolation cannot explode')
    ap.add_argument('--eq-col', default=None, help='equation column to use (default: MAP_equation or nonANN_equation)')
    args = ap.parse_args()

    col = args.eq_col or ('MAP_equation' if args.model == 'map' else 'nonANN_equation')
    eqt = pd.read_csv(args.equations, sep='\t', dtype=str).fillna('')
    for c in ('taxon', 'abbrev', col):
        if c not in eqt.columns:
            sys.exit(f'ERROR: {args.equations} has no column {c!r} (columns: {list(eqt.columns)})')
    eq = pd.DataFrame({'taxon': eqt['taxon'], 'abbrev': eqt['abbrev'], 'equation': eqt[col]})
    tab = pd.read_csv(args.table, sep='\t', index_col=0)
    tab.index = tab.index.astype(str)

    # environmental columns actually used by the equations
    abbrevs = set(eq['abbrev'])
    used = set()
    for text in eq['equation']:
        used |= compile_equation(str(text))[1]
    used -= abbrevs
    missing = sorted(used - set(tab.columns))
    if missing:
        sys.exit(f'ERROR: equations use {missing} but the table only has {list(tab.columns)}')
    nan_cols = [c for c in sorted(used) if tab[c].isna().any()]
    if nan_cols:
        sys.exit(f'ERROR: missing values in predictor columns {nan_cols}; fill or drop those dates first')
    env = {c: tab[c].to_numpy(float) for c in used}

    have_obs = all(t in tab.columns for t in eq['taxon'])
    if args.parents == 'observed' and not have_obs:
        sys.exit('ERROR: --parents observed needs the observed Order columns in the table')
    obs_raw = {a: tab[t].to_numpy(float) for a, t in zip(eq['abbrev'], eq['taxon'])} if have_obs else None
    if not env:   # every equation is a constant
        env = {'_n': np.zeros(len(tab))}

    clip, clipped = None, {}
    if args.clip_ranges:
        rg = pd.read_csv(args.clip_ranges, sep='\t', index_col=0)
        miss = [t for t in eq['taxon'] if t not in rg.index]
        if miss: sys.exit(f'ERROR: {args.clip_ranges} has no range for {miss}')
        clip = {a: (float(rg.loc[t, 'min']), float(rg.loc[t, 'max'])) for a, t in zip(eq['abbrev'], eq['taxon'])}
    values, nonfinite = predict(eq, env, obs_raw, args.parents, clip, clipped)
    raw = pd.DataFrame({t: values[a] for a, t in zip(eq['abbrev'], eq['taxon'])}, index=tab.index)
    P = normalise(raw)
    if P.isna().any().any():
        print('WARNING: some dates had an all-zero predicted community; their similarity is NaN')
    P.round(6).to_csv(args.out, sep='\t', index_label='date')

    print(f'model={args.model}  parents={args.parents}  dates={len(tab)}  Orders={len(eq)}')
    if args.clip_ranges:
        hit = {a: k for a, k in clipped.items() if k}
        print('clip to fitted range: ' + (', '.join(f'{a} {k} values' for a, k in hit.items()) if hit else 'no value needed clipping'))
    if nonfinite:
        print('WARNING: non-finite values replaced by 0 for', {a: f'{k} dates' for a, k in nonfinite.items()})
    const = [t for t in raw.columns if raw[t].std() < 1e-9]   # raw values: renormalising would make constants vary
    if const:
        print(f'{len(const)} Orders get the same predicted value on every date (no environmental signal): {const}')

    if not have_obs:
        print('No observed Order columns in the table, so nothing to score. Wrote', args.out)
        return
    O = normalise(tab[list(eq['taxon'])])
    sim = np.minimum(P.to_numpy(), O.to_numpy()).sum(axis=1)
    n = len(O)
    if n >= 2:
        base = (O.to_numpy().sum(axis=0) - O.to_numpy()) / (n - 1)       # mean of the other dates
        sim_base = np.minimum(base, O.to_numpy()).sum(axis=1)
    else:
        sim_base = np.full(n, np.nan)
    scores = pd.DataFrame({'bray_curtis_model': sim, 'bray_curtis_baseline_loo': sim_base}, index=tab.index)
    stem = os.path.splitext(args.out)[0]
    scores.round(3).to_csv(stem + '_scores.tsv', sep='\t', index_label='date')
    # raw values (not renormalised): rescaling to 100 would give a constant equation a spurious r
    orr = pd.Series({t: safe_corr(raw[t], tab[t]) for t in raw.columns}, name='pearson_r')
    orr.round(3).to_csv(stem + '_order_r.tsv', sep='\t', index_label='taxon')

    print(f'mean Bray-Curtis similarity (0-100):  model {np.nanmean(sim):.1f}   |   leave-one-out mean-community baseline {np.nanmean(sim_base):.1f}')
    print(f'dates where model beats baseline: {int(np.sum(sim > sim_base))}/{n}')
    med = np.nanmedian(orr) if orr.notna().any() else float('nan')
    print(f'per-Order r (predicted vs observed across dates): median {med:.2f}, '
          f'{int(np.sum(orr > 0.3))} Orders above 0.3, {int(orr.isna().sum())} undefined (constant)')
    if args.parents == 'observed':
        print('NOTE: --parents observed feeds observed Orders into the equations, so this is an in-sample '
              'diagnostic, not a prediction score.')
    print(f'wrote {args.out}, {stem}_scores.tsv, {stem}_order_r.tsv')


if __name__ == '__main__':
    main()