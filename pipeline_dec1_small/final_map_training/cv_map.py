#!/usr/bin/env python3
"""Cross-validate the MAP retraining procedure on held-out dates (Larsen et al. 2015 / 2012 style).

For every fold the SAME procedure used for the final model is repeated on the training dates only
(train_map from train_map_pysr_v6_two_tables.py: non-ANN stage, then MAP stage), the held-out dates are
predicted from their Copernicus values alone (MAP parents are PREDICTED, never observed), and the predicted
24-Order community is scored with the weighted Bray-Curtis similarity (0-100) against the observed community.
Baseline = the mean observed community of the training dates, scored on the same held-out dates.

usage (same folder as train_map_pysr_v6_two_tables.py and apply_map.py):
  python3 cv_map.py --abundance V6_24orders_by_date_relabund.tsv --env L4_matched_copernicus_V6_by_sampling_date.tsv \
      --vars 8vars --maxsize 15 --exclude-dates 2003-08-04 --outdir CV_8vars_max15
  add --quick for a smoke test (5 iterations, maxsize 12).

Folds:  --cv loyo (default)    leave one calendar year out (2003..2008 -> 6 folds); stricter than the paper
        --cv interleaved --k 3 hold out every k-th date through time (like the paper's interleaved split)
--auto-exclude PCT: rule-based exclusion (see the trainer): in every fold, training dates on which a non-dominant Order
        (not among the --n-dominant most abundant of that fold's training dates) exceeds PCT percent are left out of fitting.
--clip: limit every predicted Order to its min/max over the fold's fitted dates (as apply_map.py --clip-ranges does).
--exclude-dates: left out of FITTING in every fold, but still SCORED when they land in a held-out fold; the summary
        reports the scores with and without them.
Each fold is saved in OUTDIR/fold_<name>/ (equations + fit_details.json); rerunning resumes from finished folds
(--no-resume to refit everything).

Outputs in OUTDIR: cv_scores_by_date.tsv, cv_per_order_r.tsv, oof_pred_map.tsv, oof_pred_nonann.tsv,
                   cv_summary.txt (also printed).
Reference: the paper reports held-out weighted Bray-Curtis ~74 (satellite/model inputs) and ~89 (in situ).
"""
import argparse, importlib.util, json, os, sys
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import apply_map as A


def load_trainer(path):
    if not os.path.exists(path):
        sys.exit(f'ERROR: trainer script {path} not found (use --trainer to point at your copy)')
    spec = importlib.util.spec_from_file_location('trainer', path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def make_folds(index, scheme, k):
    """-> {fold name: [held-out dates]}."""
    dates = pd.to_datetime(index)
    if scheme == 'loyo':
        return {f'Y{y}': list(index[dates.year == y]) for y in sorted(set(dates.year))}
    order = np.argsort(dates.values)
    ids = np.empty(len(index), int)
    ids[order] = np.arange(len(index)) % k
    return {f'I{j}': list(index[ids == j]) for j in range(k)}


def predict_community(res, T, Xte, ranges=None):
    """res: {order: {'equation': ...}} -> (rescaled-to-100 predictions, raw non-negative predictions)."""
    eq = pd.DataFrame({'abbrev': [T.MAP_ORDERS[o] for o in T.MAP_ORDERS],
                       'equation': [res[o]['equation'] for o in T.MAP_ORDERS]})
    env = {c: Xte[c].to_numpy(float) for c in Xte.columns}
    clip = None
    if ranges is not None:
        clip = {T.MAP_ORDERS[o]: (float(ranges.loc[o, 'min']), float(ranges.loc[o, 'max'])) for o in T.MAP_ORDERS}
    values, nonfinite = A.predict(eq, env, None, 'predicted', clip=clip)
    raw = pd.DataFrame({o: values[T.MAP_ORDERS[o]] for o in T.MAP_ORDERS}, index=Xte.index)
    return A.normalise(raw), raw


def fit_or_load(T, args, Xtr, ytr, fold_dir):
    f_json = os.path.join(fold_dir, 'fit_details.json')
    cfg = dict(vars=list(Xtr.columns), niterations=args.niterations, maxsize=args.maxsize, seed=args.seed,
               stage1_only=bool(args.stage1_only), train_dates=list(Xtr.index))
    if args.resume and os.path.exists(f_json):
        d = json.load(open(f_json))
        if d.get('config') == cfg:
            print(f'  fold already fitted with identical settings: loading {f_json}')
            return d['stage1'], d['stage2']
        print(f'  existing {f_json} was made with different settings or dates: refitting this fold')
    res1, res2 = T.train_map(Xtr, ytr, args, label=f' {os.path.basename(fold_dir)}')
    os.makedirs(fold_dir, exist_ok=True)
    T.write_equations(res1, res2, os.path.join(fold_dir, 'MAP_equations_retrained_PySR.tsv'))
    json.dump(dict(stage1=res1, stage2=res2, predictors=list(Xtr.columns), config=cfg),
              open(f_json, 'w'), indent=1, default=str)
    return res1, res2


def boot_ci(diff, n=5000, seed=0):
    rng = np.random.default_rng(seed)
    diff = np.asarray(diff, float)
    m = rng.choice(diff, size=(n, len(diff)), replace=True).mean(axis=1)
    return float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--abundance', required=True)
    ap.add_argument('--env', required=True)
    ap.add_argument('--vars', default='default')
    ap.add_argument('--trainer', default=os.path.join(HERE, 'train_map_pysr_v6_two_tables.py'))
    ap.add_argument('--cv', choices=['loyo', 'interleaved'], default='loyo')
    ap.add_argument('--k', type=int, default=3, help='number of folds for --cv interleaved')
    ap.add_argument('--exclude-dates', default='')
    ap.add_argument('--auto-exclude', type=float, default=0.0)
    ap.add_argument('--n-dominant', type=int, default=5)
    ap.add_argument('--clip', action='store_true')
    ap.add_argument('--niterations', type=int, default=60); ap.add_argument('--maxsize', type=int, default=25)
    ap.add_argument('--seed', type=int, default=0); ap.add_argument('--procs', type=int, default=0)
    ap.add_argument('--quick', action='store_true')
    ap.add_argument('--stage1-only', action='store_true')
    ap.add_argument('--no-resume', dest='resume', action='store_false')
    ap.add_argument('--outdir', default='CV_MAP')
    args = ap.parse_args()
    if args.quick:
        args.niterations, args.maxsize = 5, 12
    os.makedirs(args.outdir, exist_ok=True)

    T = load_trainer(args.trainer)
    X, y = T.build_training_table(args.abundance, args.env, args.vars)
    manual = T.parse_dates(args.exclude_dates, list(X.index))
    excl = list(manual)                                   # dates the rule flags on ALL dates (used for reporting only)
    if args.auto_exclude > 0:
        dom, auto = T.auto_exclude(y, args.auto_exclude, args.n_dominant)
        print(f'--auto-exclude {args.auto_exclude:g}% on all dates: dominant Orders = {dom}')
        for d, hits in auto.items(): print(f'  {d}: ' + ', '.join(f'{o} {v:.1f}%' for o, v in hits))
        excl = sorted(set(excl) | set(auto))
    folds = make_folds(X.index, args.cv, args.k)
    print(f'{len(X)} dates, {len(folds)} folds ({args.cv}); excluded from fitting: {excl or "none"}; '
          f'niterations={args.niterations} maxsize={args.maxsize} seed={args.seed}; clip={args.clip}')

    rows, oof = [], {'nonann': [], 'map': []}
    oof_raw = {'nonann': [], 'map': []}
    for name, test in folds.items():
        train_all = [d for d in X.index if d not in test]
        fold_excl = set(manual)
        if args.auto_exclude > 0:                         # the rule sees the training dates only
            fold_excl |= set(T.auto_exclude(y.loc[train_all], args.auto_exclude, args.n_dominant)[1])
        train = [d for d in train_all if d not in fold_excl]
        print(f'\n=== fold {name}: train on {len(train)} dates (left out of fitting: {sorted(set(train_all) - set(train)) or "none"}), '
              f'test on {len(test)} ({test[0]} .. {test[-1]})')
        res1, res2 = fit_or_load(T, args, X.loc[train], y.loc[train], os.path.join(args.outdir, f'fold_{name}'))
        base = y.loc[train].mean(axis=0).to_numpy()
        O = y.loc[test].to_numpy()
        ranges = T.order_ranges(y.loc[train]) if args.clip else None
        preds = {'nonann': predict_community(res1, T, X.loc[test], ranges)}
        if res2 is not None:
            preds['map'] = predict_community(res2, T, X.loc[test], ranges)
        for key, (P, raw) in preds.items():
            oof[key].append(P)
            oof_raw[key].append(raw)
        sim = {key: np.minimum(P.to_numpy(), O).sum(axis=1) for key, (P, _) in preds.items()}
        sim_base = np.minimum(base[None, :], O).sum(axis=1)
        for i, d in enumerate(test):
            rows.append({'date': d, 'fold': name, 'excluded_from_fit': d in excl,
                         'bc_map': sim['map'][i] if 'map' in sim else np.nan,
                         'bc_nonann': sim['nonann'][i], 'bc_baseline': sim_base[i]})
        print(f'  mean BC on held-out dates: ' + '  '.join(f'{k} {v.mean():.1f}' for k, v in sim.items()) +
              f'  baseline {sim_base.mean():.1f}')

    sc = pd.DataFrame(rows).set_index('date').sort_index()
    sc.round(3).to_csv(os.path.join(args.outdir, 'cv_scores_by_date.tsv'), sep='\t')
    out = []
    P_all = {k: pd.concat(v).sort_index() for k, v in oof.items() if v}
    R_all = {k: pd.concat(v).sort_index() for k, v in oof_raw.items() if v}
    for k, v in P_all.items():
        v.round(6).to_csv(os.path.join(args.outdir, f'oof_pred_{k}.tsv'), sep='\t', index_label='date')

    def block(title, d):
        out.append(title)
        fold_means = d.groupby('fold')[['bc_map', 'bc_nonann', 'bc_baseline']].mean()
        out.append(fold_means.round(1).to_string())
        out.append(f'  ALL held-out dates (n={len(d)}):  MAP {d.bc_map.mean():.1f}   non-ANN {d.bc_nonann.mean():.1f}   '
                   f'baseline (mean of training dates) {d.bc_baseline.mean():.1f}')
        for col, label in (('bc_map', 'MAP'), ('bc_nonann', 'non-ANN')):
            if d[col].notna().any():
                diff = d[col] - d.bc_baseline
                lo, hi = boot_ci(diff.dropna())
                out.append(f'  {label} minus baseline: mean {diff.mean():+.1f}  (bootstrap 95% CI over dates {lo:+.1f} to {hi:+.1f}; '
                           f'ignores date autocorrelation, so optimistic)   beats baseline on {int((diff > 0).sum())}/{len(diff)} dates')
        out.append('')

    out.append(f'MAP cross-validation: scheme={args.cv}, predictors={list(X.columns)}, niterations={args.niterations}, '
               f'maxsize={args.maxsize}, seed={args.seed}, excluded from fitting (all-dates rule view)={excl or "none"}, '
               f'auto_exclude={args.auto_exclude:g}, clip={args.clip}')
    out.append('Parents are predicted, never observed. Paper reference: held-out BC ~74 (SIM inputs), ~89 (in situ).\n')
    block('All held-out dates', sc)
    if excl:
        block(f'Excluding {excl} from the scores', sc[~sc.excluded_from_fit])

    obs = y.loc[sc.index]
    rr = {}
    for k, raw in R_all.items():
        rr[f'r_{k}'] = {o: A.safe_corr(raw[o], obs[o]) for o in T.MAP_ORDERS}
    rr = pd.DataFrame(rr)
    rr.insert(0, 'mean_obs_pct', obs.mean().round(2))
    rr.round(3).to_csv(os.path.join(args.outdir, 'cv_per_order_r.tsv'), sep='\t', index_label='taxon')
    out.append('Per-Order Pearson r, held-out predictions pooled over all folds (NaN = constant prediction):')
    out.append(rr.sort_values('mean_obs_pct', ascending=False).round(2).to_string())
    for col in [c for c in rr.columns if c.startswith('r_')]:
        out.append(f'  {col}: median {np.nanmedian(rr[col]):.2f}, {int((rr[col] > 0.3).sum())} Orders above 0.3')
    text = '\n'.join(out)
    print('\n' + text)
    open(os.path.join(args.outdir, 'cv_summary.txt'), 'w').write(text + '\n')
    print(f'\nwrote {args.outdir}/cv_summary.txt, cv_scores_by_date.tsv, cv_per_order_r.tsv, oof_pred_*.tsv')


if __name__ == '__main__':
    main()