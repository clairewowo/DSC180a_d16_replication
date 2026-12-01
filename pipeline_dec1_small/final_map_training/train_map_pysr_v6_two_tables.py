#!/usr/bin/env python3
r"""Retrain MAP (Larsen, Field & Gilbert 2012) with PySR instead of Eureqa, from two ready-made tables.

Inputs (nothing else is read: no OTU/read table, no sample sheet, no in-situ or satellite files):
  --abundance  V6 relative abundances of the 24 MAP Orders by sampling date
               (24 Orders x dates, or dates x Orders; fractions or percentages)
  --env        Copernicus NW-Shelf (NEMO-ERSEM) values at L4 by sampling date, i.e. the output of
               build_copernicus_features_v6.py: one row per date, columns MO2, MNT, MPO, ...

Procedure (mirrors the paper):
  Stage 0  Join the two tables on date. y = abundance of the 24 Orders (each date rescaled to sum to 100
           over the 24 Orders, the paper's convention); X = the chosen Copernicus predictors.
  Stage 1  "non-ANN": for each Order, symbolic regression y_k = f(X) with operators + - * / only (what Eureqa
           used here), choosing the equation on PySR's accuracy/complexity Pareto front by held-out error on a
           date-blocked validation split.
  Stage 2  "MAP": refit each Order allowing the OTHER Orders (observed) as candidate inputs in addition to X.
           Build the parent graph of the chosen equations; if it has a cycle, replace equations in the cycle
           by their Stage-1 version until the graph is a DAG.
  Output   MAP_equations_retrained_PySR.tsv (taxon, abbrev, nonANN_equation, MAP_equation, MAP_parents,
           nonANN_r, MAP_r), training_table_by_date.tsv (predictors + observed Orders, for apply_map.py),
           fit_details.json.  The r values are IN-SAMPLE; judge the model with held-out dates.

Run:
  pip install pysr pandas numpy        # the first PySR run also installs Julia (~5 min)
  python3 train_map_pysr_v6_two_tables.py --abundance V6_24orders_by_date_relabund.tsv --env L4_matched_copernicus_V6_by_sampling_date.tsv --quick    # smoke test
  python3 train_map_pysr_v6_two_tables.py --abundance V6_24orders_by_date_relabund.tsv --env L4_matched_copernicus_V6_by_sampling_date.tsv            # real run

Options: --vars default|paper|8vars|all|A,B,C   which Copernicus columns to use as predictors
             default = MNT,MPO,MO2,MCH,MSL,MLD (the six used in the earlier runs)
             paper   = MO2,MNT,MPO,MCH,MKD (the paper's variables that Copernicus has, plus attenuation as a light stand-in)
             8vars   = MO2,MNT,MPO,MCH,MKD,MTM,MSL,MLD
             all     = every 3-character column in the table
         --exclude-dates D1,D2   dates left OUT OF FITTING (e.g. an outlier such as 2003-08-04). They stay in
                                 training_table_by_date.tsv, so apply_map.py still scores them.
         --auto-exclude PCT      rule-based version: leave out of fitting every date on which a NON-dominant Order
                                 (not one of the --n-dominant, default 5, most abundant Orders) exceeds PCT percent
                                 (e.g. 15). Combined with --exclude-dates; the dates and reasons are printed.
         The run also writes order_ranges_fit_dates.tsv (min/max of every Order over the fitted dates), which
         apply_map.py --clip-ranges uses to keep predictions inside the range seen in training.
         --niterations N (default 60), --maxsize N (default 25), --seed N, --procs N (parallel),
         --quick (5 iterations, max size 12: smoke test only), --stage1-only, --outdir DIR (default MAP_V6_PySR)
"""
import argparse, os, re, sys, json
import numpy as np, pandas as pd

MAP_ORDERS = {  # paper's 24 Orders -> abbreviation (from Nat Methods Supp. Table 1)
 'Actinomycetales':'act','Alteromonadales':'alt','Bacillales':'bac','Burkholderiales':'bur',
 'Cyanobacteria':'cya','Desulfobacterales':'des','Enterobacteriales':'ent','Flavobacteriales':'fla',
 'Legionellales':'leg','Methylophilales':'met','Oceanospirillales':'oce','Opitutales':'opi',
 'Planctomycetales':'pla','Prochlorales':'pro','Pseudomonadales':'pse','Rhizobiales':'rhi',
 'Rhodobacterales':'rho','Rhodospirillales':'rhs','Rickettsiales':'ric','Sphingobacteriales':'spb',
 'Sphingomonadales':'sph','Verrucomicrobiales':'ver','Vibrionales':'vib','Xanthomonadales':'xan'}

# Predictor names must be exactly 3 characters (the parent-detection regex in fit_all relies on it)
# and must not collide with the lowercase Order abbreviations above.
PRESETS = {
 'default': ['MNT', 'MPO', 'MO2', 'MCH', 'MSL', 'MLD'],
 'paper':   ['MO2', 'MNT', 'MPO', 'MCH', 'MKD'],
 '8vars':   ['MO2', 'MNT', 'MPO', 'MCH', 'MKD', 'MTM', 'MSL', 'MLD'],
}


def load_abundance(path):
    """Order relative abundances by date. Either orientation works (Orders as rows or as columns).
    Each date is rescaled to sum to 100 over the 24 Orders, so fractions and percentages end up identical."""
    raw = pd.read_csv(path, sep='\t', index_col=0)
    if sum(o in raw.index for o in MAP_ORDERS) > sum(o in raw.columns for o in MAP_ORDERS):
        raw = raw.T                                                  # Orders were rows: transpose to dates x Orders
    raw.index = pd.to_datetime(raw.index).strftime('%Y-%m-%d')
    y = raw.apply(pd.to_numeric, errors='coerce')
    if y.isna().any().any():
        print(f'WARNING: {int(y.isna().sum().sum())} non-numeric/missing abundance values treated as 0')
        y = y.fillna(0.0)
    y = y.groupby(level=0).mean()                                    # average replicates sharing a date
    missing = [o for o in MAP_ORDERS if o not in y.columns]
    if missing: print('WARNING: no abundance column for', missing, '- set to 0')
    for o in missing: y[o] = 0.0
    y = y[list(MAP_ORDERS)]
    s = y.sum(axis=1)
    if (s <= 0).any(): print('dropping dates with an all-zero community:', list(y.index[s <= 0])); y = y[s > 0]; s = s[s > 0]
    print(f'abundance table: {len(y)} dates ({y.index.min()} to {y.index.max()}); original row sums {s.min():.4g}-{s.max():.4g}; rescaled to sum to 100')
    return 100 * y.div(y.sum(axis=1), axis=0)


def load_env(path):
    """Copernicus values by date (one row per date, one column per variable)."""
    e = pd.read_csv(path, sep='\t', index_col=0)
    e.index = pd.to_datetime(e.index).strftime('%Y-%m-%d')
    e = e.apply(pd.to_numeric, errors='coerce')
    return e.groupby(level=0).mean()


def resolve_vars(spec, env):
    spec = spec.strip()
    if spec.lower() in PRESETS: names = PRESETS[spec.lower()]
    elif spec.lower() == 'all': names = [c for c in env.columns if len(c) == 3]
    else: names = [v.strip() for v in spec.split(',') if v.strip()]
    missing = [v for v in names if v not in env.columns]
    if missing: sys.exit(f'ERROR: --vars {missing} are not columns of the Copernicus table (it has {list(env.columns)})')
    bad = [v for v in names if len(v) != 3 or v in MAP_ORDERS.values()]
    if bad: sys.exit(f'ERROR: predictor names must be exactly 3 characters and differ from the Order abbreviations: {bad}')
    if not names: sys.exit('ERROR: no predictors selected')
    return names


def build_training_table(abundance_path, env_path, vars_spec):
    y = load_abundance(abundance_path)
    env = load_env(env_path)
    names = resolve_vars(vars_spec, env)
    no_env = [d for d in y.index if d not in env.index]
    if no_env: print(f'WARNING: {len(no_env)} abundance dates have no row in the Copernicus table and are dropped: {no_env}')
    common = [d for d in y.index if d in env.index]
    if not common: sys.exit('ERROR: the two tables share no dates (check that both use the same sampling dates)')
    X = env.loc[common, names]
    ok = X.notna().all(axis=1)
    if (~ok).any(): print(f'WARNING: dropping {int((~ok).sum())} dates with a missing predictor: {list(X.index[~ok])}')
    keep = X.index[ok]
    X, y = X.loc[keep], y.loc[keep]
    print(f'training table: {len(X)} dates ({X.index.min()} to {X.index.max()}), predictors {names}')
    cc = X.corr().abs()
    hi = [(a, b, cc.loc[a, b]) for i, a in enumerate(cc.columns) for b in cc.columns[i + 1:] if cc.loc[a, b] > 0.9]
    if hi: print('NOTE: highly correlated predictors (|r| > 0.9):', ', '.join(f'{a}-{b} {r:.2f}' for a, b, r in hi))
    return X, y


def pysr_model(niterations, maxsize, seed, procs):
    from pysr import PySRRegressor
    return PySRRegressor(
        niterations=niterations, binary_operators=['+', '-', '*', '/'], unary_operators=[],
        maxsize=maxsize, populations=15, population_size=33,
        model_selection='best',             # Pareto-front choice: high accuracy, modest complexity
        elementwise_loss='L2DistLoss()',    # squared error, as Eureqa's default
        parsimony=0.001, constraints={'/': (-1, 9)},   # keep denominators simple-ish
        random_state=seed, deterministic=(procs == 0),
        parallelism=('serial' if procs == 0 else 'multiprocessing'), **({'procs': procs} if procs > 0 else {}),
        progress=False, verbosity=0, temp_equation_file=True, delete_tempfiles=True)

def select_by_validation(model, Xtr, ytr, Xva, yva):
    """Among Pareto-front equations, pick the one with lowest validation MSE
    (ties -> simpler). Returns (equation_string, complexity, val_mse, row index)."""
    eqs = model.equations_
    best = None
    for i, row in eqs.iterrows():
        try:
            pred = model.predict(Xva, index=i)
            mse = float(np.mean((pred - yva) ** 2))
        except Exception:
            continue
        if not np.isfinite(mse): continue
        key = (mse, row['complexity'])
        if best is None or key < best[0]: best = (key, i)
    if best is None:                      # no candidate could be scored: fall back to the last (most complex) equation
        i = eqs.index[-1]
        return str(eqs.loc[i, 'equation']), int(eqs.loc[i, 'complexity']), float('nan'), i
    i = best[1]; row = eqs.loc[i]
    return str(row['equation']), int(row['complexity']), best[0][0], i

def date_blocks(index, k=5):
    """Assign dates to k folds by cycling through time, so every fold spans the whole record."""
    order = np.argsort(pd.to_datetime(index)); folds = np.empty(len(index), int)
    folds[order] = np.arange(len(index)) % k
    return folds

def to_py(eq, names):
    """PySR prints x0,x1.. unless variable_names given; we pass names, so just normalise."""
    return eq.replace('^', '**')

def fit_all(X, y, feature_sets, args, stage):
    results = {}
    folds = date_blocks(X.index, 5)
    for order, ab in MAP_ORDERS.items():
        feats = feature_sets[order]
        Xf = X[feats].values; yf = y[order].values
        tr, va = folds != 0, folds == 0          # 80/20 date-blocked split for Pareto selection
        m = pysr_model(args.niterations, args.maxsize, args.seed, args.procs)
        m.fit(Xf[tr], yf[tr], variable_names=feats)
        eq, cx, vmse, idx = select_by_validation(m, Xf[tr], yf[tr], Xf[va], yf[va])
        pred_all = m.predict(Xf, index=idx)
        r = np.corrcoef(pred_all, yf)[0, 1] if (np.std(pred_all) > 0 and np.std(yf) > 0) else float('nan')   # nan if either side is constant (e.g. Prochlorales)
        results[order] = dict(abbrev=ab, equation=to_py(eq, feats), complexity=cx, val_mse=vmse,
                              r_all=float(r), parents=sorted(set(re.findall(r'\b[A-Za-z][A-Za-z0-9]{2}\b', eq)) & set(feats)))
        print(f'[{stage}] {order:20s} cx={cx:2d} valMSE={vmse:8.3f} r={r:5.2f}  {eq[:90]}', flush=True)
    return results

def break_cycles(res2, res1):
    """Replace stage-2 equations by stage-1 ones until the Order graph is acyclic."""
    ab2name = {v['abbrev']: k for k, v in res2.items()}
    changed = True
    while changed:
        changed = False
        parents = {k: [ab2name[p] for p in v['parents'] if p in ab2name] for k, v in res2.items()}
        # find a cycle by DFS
        state = {}; cyc = None
        def dfs(n, path):
            nonlocal cyc
            state[n] = 1
            for p in parents[n]:
                if state.get(p) == 1: cyc = p; return True
                if state.get(p) is None and dfs(p, path + [p]): return True
            state[n] = 2; return False
        for n in res2:
            if state.get(n) is None and dfs(n, [n]): break
        if cyc:
            print(f'cycle through {cyc}: reverting it to its stage-1 equation'); res2[cyc] = dict(res1[cyc]); changed = True
    return res2

def write_equations(res1, res2, path):
    with open(path, 'w') as f:
        f.write('taxon\tabbrev\tnonANN_equation\tMAP_equation\tMAP_parents\tnonANN_r\tMAP_r\n')
        for o, ab in MAP_ORDERS.items():
            r1 = res1[o]; r2 = (res2 or res1)[o]
            f.write(f"{o}\t{ab}\t{r1['equation']}\t{r2['equation']}\t{','.join(r2['parents'])}\t{r1['r_all']:.3f}\t{r2['r_all']:.3f}\n")

def train_map(X, y, args, label=''):
    """Fit stage 1 (non-ANN) and, unless args.stage1_only, stage 2 (MAP) on the rows of X / y.
    Returns (res1, res2); res2 is None for stage-1-only. Used by main() and by cv_map.py."""
    sim = list(X.columns)
    res1 = fit_all(X, y, {o: sim for o in MAP_ORDERS}, args, 'stage1' + label)
    res2 = None
    if not args.stage1_only:
        XY = X.join(y.rename(columns=MAP_ORDERS))           # other Orders (observed) as candidate inputs
        feats = {o: sim + [ab for oo, ab in MAP_ORDERS.items() if oo != o] for o in MAP_ORDERS}
        res2 = fit_all(XY, y, feats, args, 'stage2' + label)
        res2 = break_cycles(res2, res1)
    return res1, res2

def parse_dates(text, index):
    """Comma-separated dates -> list, each checked against the table's dates."""
    dates = [d.strip() for d in (text or '').split(',') if d.strip()]
    try: dates = [pd.Timestamp(d).strftime('%Y-%m-%d') for d in dates]
    except Exception: sys.exit(f'ERROR: could not read --exclude-dates {text!r}; use YYYY-MM-DD,YYYY-MM-DD')
    unknown = [d for d in dates if d not in index]
    if unknown: sys.exit(f'ERROR: --exclude-dates {unknown} are not dates in the training table')
    return dates

def auto_exclude(y, pct, n_dominant=5):
    """Dates on which a non-dominant Order exceeds pct percent. -> (dominant Orders, {date: [(Order, value)]})."""
    dom = list(y.mean().nlargest(n_dominant).index)
    minor = [o for o in y.columns if o not in dom]
    out = {}
    for d in y.index:
        hit = [(o, float(y.loc[d, o])) for o in minor if y.loc[d, o] > pct]
        if hit: out[d] = hit
    return dom, out

def order_ranges(y):
    """min / max of every Order over the given (fitted) dates."""
    return pd.DataFrame({'min': y.min(), 'max': y.max()})

def main():
    ap = argparse.ArgumentParser(description='Retrain MAP with PySR from a V6 abundance table and a Copernicus table.')
    ap.add_argument('--abundance', required=True, help='V6 Order relative-abundance table (TSV)')
    ap.add_argument('--env', required=True, help='Copernicus values at L4 by sampling date (TSV from build_copernicus_features_v6.py)')
    ap.add_argument('--vars', default='default', help="default | paper | 8vars | all | comma-separated column names (e.g. MO2,MNT,MPO,MCH)")
    ap.add_argument('--niterations', type=int, default=60); ap.add_argument('--maxsize', type=int, default=25)
    ap.add_argument('--seed', type=int, default=0); ap.add_argument('--procs', type=int, default=0)
    ap.add_argument('--quick', action='store_true', help='smoke test: 5 iterations, max size 12')
    ap.add_argument('--stage1-only', action='store_true')
    ap.add_argument('--auto-exclude', type=float, default=0.0, help='exclude from fitting dates where a non-dominant Order exceeds this percent (0 = off)')
    ap.add_argument('--n-dominant', type=int, default=5, help='number of most abundant Orders that are never used to trigger --auto-exclude')
    ap.add_argument('--exclude-dates', default='', help='comma-separated dates left out of fitting (they are still scored by apply_map.py)')
    ap.add_argument('--outdir', default='MAP_V6_PySR')
    args = ap.parse_args()
    if args.quick: args.niterations = 5; args.maxsize = 12
    print(f'settings: niterations={args.niterations} maxsize={args.maxsize} seed={args.seed}' + ('  (QUICK smoke test)' if args.quick else ''))

    X, y = build_training_table(args.abundance, args.env, args.vars)
    os.makedirs(args.outdir, exist_ok=True)
    X.join(y).to_csv(os.path.join(args.outdir, 'training_table_by_date.tsv'), sep='\t', index_label='date')
    sim = list(X.columns)
    excl = parse_dates(args.exclude_dates, list(X.index))
    if args.auto_exclude > 0:
        dom, auto = auto_exclude(y, args.auto_exclude, args.n_dominant)
        print(f'--auto-exclude {args.auto_exclude:g}%: dominant Orders (never trigger the rule) = {dom}')
        for d, hits in auto.items(): print(f'  {d}: ' + ', '.join(f'{o} {v:.1f}%' for o, v in hits))
        excl = sorted(set(excl) | set(auto))
    fit_dates = [d for d in X.index if d not in excl]
    if excl: print(f'excluded from fitting: {excl}  -> fitting on {len(fit_dates)} of {len(X)} dates (all {len(X)} stay in training_table_by_date.tsv)')
    res1, res2 = train_map(X.loc[fit_dates], y.loc[fit_dates], args)
    order_ranges(y.loc[fit_dates]).rename_axis('taxon').round(6).to_csv(os.path.join(args.outdir, 'order_ranges_fit_dates.tsv'), sep='\t')
    args.excluded_from_fit = excl
    out = os.path.join(args.outdir, 'MAP_equations_retrained_PySR.tsv')
    write_equations(res1, res2, out)
    json.dump(dict(stage1=res1, stage2=res2, predictors=sim, args=vars(args)), open(os.path.join(args.outdir, 'fit_details.json'), 'w'), indent=1, default=str)
    print('wrote', out)
    print('evaluate with: python3 apply_map.py', out, os.path.join(args.outdir, 'training_table_by_date.tsv'), 'predictions.tsv')

if __name__ == '__main__':
    main()