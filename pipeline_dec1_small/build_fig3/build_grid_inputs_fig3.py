#!/usr/bin/env python3
"""
Same as build_grid_inputs in the build_fig2 folder but for ALL of the times. 
Build the MAP input table for every Copernicus grid cell of the WEC box, for the paper's four 2008 weeks.

Same predictor definitions as build_copernicus_features_updated.py (the script that made the L4 training table):
same files and variables, same depth treatment (--depth, default mean over the file's depth levels), same
+/-3-day window mean around each date. The only difference: every ocean cell gets its own value instead of
the mean of the 4 cells nearest L4.

usage (on DSMLP, conda env copernicus):
  python3 build_grid_inputs.py --indir <folder with the NWS_*.nc files> \
      --train-table L4_matched_copernicus_V6_by_sampling_date_test2.tsv --out grid_inputs_2008.tsv
Options: --dates PATH_TO_LIST_OF_DATES   --vars MO2,MNT,...   --depth mean|surface|10m
         --halfwindow 3   --ncells 4 (only for the L4 sanity check)

Output (one row per cell x week; index = "<date>_<lat>_<lon>"), ready for apply_map.py:
  week, lat, lon, dist_L4_km, the predictors, n_vars_outside (how many predictors fall outside the L4 training range)
  Cells where any predictor is missing (land / mask) are dropped and counted.
Also printed:
  - per week and predictor, the % of cells below / above the L4 training range (MAP is extrapolating there;
    apply_map.py --clip-ranges keeps the predicted Orders in range, but say in the write-up how much of the map this is)
  - L4 sanity check: the mean of the --ncells cells nearest L4 vs the training-table row for the same date
    (should agree closely if the depth and window settings match the ones used for training).
"""
import argparse, os, sys
import numpy as np, pandas as pd, xarray as xr

L4_LAT, L4_LON = 50.25, -4.217
VARS = {   # same as build_copernicus_features_updated.py
 'MO2': ('NWS_BGC_O2_daily_WEC.nc',    'o2'),
 'MNT': ('NWS_BGC_NO3_daily_WEC.nc',   'no3'),
 'MPO': ('NWS_BGC_PO4_daily_WEC.nc',   'po4'),
 'MCH': ('NWS_BGC_CHL_daily_WEC.nc',   'chl'),
 'MKD': ('NWS_BGC_KD_daily_WEC.nc',    'attn'),
 'MPY': ('NWS_BGC_PHYC_daily_WEC.nc',  'phyc'),
 'MDI': ('NWS_BGC_DIATO_daily_WEC.nc', 'diato'),
 'MDN': ('NWS_BGC_DINO_daily_WEC.nc',  'dino'),
 'MNA': ('NWS_BGC_NANO_daily_WEC.nc',  'nano'),
 'MPI': ('NWS_BGC_PICO_daily_WEC.nc',  'pico'),
 'MPP': ('NWS_BGC_PP_daily_WEC.nc',    'nppv'),
 'MSP': ('NWS_BGC_SPCO2_daily_WEC.nc', 'spco2'),
 'MPH': ('NWS_BGC_PH_daily_WEC.nc',    'ph'),
 'MTM': ('NWS_PHY_T_daily_WEC.nc',     'thetao'),
 'MSL': ('NWS_PHY_S_daily_WEC.nc',     'so'),
 'MLD': ('NWS_PHY_MLD_daily_WEC.nc',   'mlotst'),
}
EIGHT = ['MO2', 'MNT', 'MPO', 'MCH', 'MKD', 'MTM', 'MSL', 'MLD']




def hav_km(lat, lon, lat0=L4_LAT, lon0=L4_LON):
    p = np.pi / 180
    a = (np.sin((lat - lat0) * p / 2) ** 2
         + np.cos(lat0 * p) * np.cos(lat * p) * np.sin((lon - lon0) * p / 2) ** 2)
    return 2 * 6371 * np.arcsin(np.sqrt(a))


def window_fields(path, var, depth, dates, half):
    """-> {date: 2-D DataArray (latitude, longitude)}: +/-half-day mean, depth treated as in training."""
    ds = xr.open_dataset(path)
    if var not in ds.data_vars:
        sys.exit(f'{path}: variable {var!r} not found; this file has {list(ds.data_vars)}')
    da = ds[var]
    if 'depth' in da.dims:
        if depth == 'mean':      da = da.mean('depth', skipna=True)
        elif depth == 'surface': da = da.sel(depth=da.depth.min())
        else:                    da = da.sel(depth=10.0, method='nearest')
    day = pd.DatetimeIndex(da['time'].values).normalize()   # training compared calendar days
    out = {}
    for d in dates:
        sel = (day >= d - pd.Timedelta(days=half)) & (day <= d + pd.Timedelta(days=half))
        if not sel.any():
            sys.exit(f'{path}: no days within +/-{half} of {d.date()} (file covers {day.min().date()} to {day.max().date()})')
        out[d] = da.isel(time=np.where(sel)[0]).mean('time', skipna=True).load()
    return out


def on_grid(f, ref):
    """Put field f on the latitude/longitude grid of ref (identical grids pass through unchanged)."""
    if (f.latitude.size == ref.latitude.size and f.longitude.size == ref.longitude.size
            and np.allclose(f.latitude, ref.latitude) and np.allclose(f.longitude, ref.longitude)):
        return f.assign_coords(latitude=ref.latitude, longitude=ref.longitude)
    print('  NOTE: grid differs from the first variable; taking the nearest cell (tolerance 0.05 deg)')
    return f.reindex(latitude=ref.latitude, longitude=ref.longitude, method='nearest', tolerance=0.05)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--indir', default='.')
    ap.add_argument('--train-table', required=True,
                    help='the L4 Copernicus table used for training (L4_matched_copernicus_V6_..._test2.tsv) or training_table_by_date.tsv')
    ap.add_argument('--dates', default='all_weeks.txt')
    ap.add_argument('--vars', default=','.join(EIGHT))
    ap.add_argument('--depth', default='mean', choices=['mean', 'surface', '10m'],
                    help='MUST be the setting used to build the training table (that script defaults to mean)')
    ap.add_argument('--halfwindow', type=int, default=3)
    ap.add_argument('--ncells', type=int, default=4, help='cells averaged for the L4 sanity check (as in training)')
    ap.add_argument('--out', default='grid_inputs_2008.tsv')
    a = ap.parse_args()


    names = [v.strip() for v in a.vars.split(',') if v.strip()]
    bad = [v for v in names if v not in VARS]
    if bad: sys.exit(f'unknown --vars {bad}; known: {list(VARS)}')
    with open(a.dates) as f:
        dates = [pd.Timestamp(line.strip()) for line in f if line.strip()]
    train = pd.read_csv(a.train_table, sep='\t', index_col=0)
    train.index = pd.to_datetime(train.index).strftime('%Y-%m-%d')
    miss = [v for v in names if v not in train.columns]
    if miss: sys.exit(f'{a.train_table} has no column(s) {miss}')
    lo, hi = train[names].min(), train[names].max()

    fields, ref = {}, None
    for v in names:
        fn, var = VARS[v]
        p = os.path.join(a.indir, fn)
        if not os.path.exists(p): sys.exit(f'missing {p}')
        print(f'{v} <- {fn}:{var}')
        fv = window_fields(p, var, a.depth, dates, a.halfwindow)
        if ref is None: ref = next(iter(fv.values()))
        fields[v] = {d: on_grid(f, ref) for d, f in fv.items()}

    LAT, LON = np.meshgrid(ref.latitude.values, ref.longitude.values, indexing='ij')
    lat, lon = LAT.ravel(), LON.ravel()
    dist = hav_km(lat, lon)
    frames = []
    print(f'\ngrid {ref.latitude.size} x {ref.longitude.size} = {lat.size} cells; '
          f'lat {lat.min():.2f}..{lat.max():.2f}, lon {lon.min():.2f}..{lon.max():.2f}')
    for d in dates:
        ds = d.strftime('%Y-%m-%d')
        df = pd.DataFrame({'week': ds, 'lat': lat.round(4), 'lon': lon.round(4), 'dist_L4_km': dist.round(2)})
        for v in names:
            df[v] = fields[v][d].values.ravel()
        ok = df[names].notna().all(axis=1)
        df = df[ok].copy()
        df.index = [f'{ds}_{la:.3f}_{lo_:.3f}' for la, lo_ in zip(df.lat, df.lon)]
        out_lo, out_hi = df[names].lt(lo), df[names].gt(hi)
        df['n_vars_outside'] = (out_lo | out_hi).sum(axis=1)
        print(f'\n=== {ds}: {len(df)} ocean cells ({int((~ok).sum())} dropped: missing predictor)')
        print('  % of cells outside the L4 training range (below / above):')
        print('  ' + '  '.join(f'{v} {100*out_lo[v].mean():.0f}/{100*out_hi[v].mean():.0f}' for v in names))
        print(f'  cells with every predictor in range: {100*(df.n_vars_outside == 0).mean():.0f}%')
        # sanity check at L4: nearest ncells, as in training
        near = df.nsmallest(a.ncells, 'dist_L4_km')
        if ds in train.index:
            row = train.loc[ds, names]
            rel = (near[names].mean() - row) / row.abs().replace(0, np.nan)
            print(f'  L4 check ({a.ncells} nearest cells, {near.dist_L4_km.min():.1f}-{near.dist_L4_km.max():.1f} km) '
                  f'vs training row {ds}, relative difference:')
            print('  ' + '  '.join(f'{v} {100*r:+.1f}%' for v, r in rel.items()))
            if (rel.abs() > 0.02).any():
                print('  WARNING: >2% difference; check that --depth / --halfwindow match the training table')
        else:
            print(f'  ({ds} is not a row of the training table: L4 check skipped)')
        frames.append(df)

    out = pd.concat(frames)
    out.index.name = 'cell_week'
    out.to_csv(a.out, sep='\t', float_format='%.6g')
    print(f'\nwrote {a.out}: {len(out)} rows (cells x weeks), columns {list(out.columns)}')
    print('next: python3 apply_map.py <MAP_equations_retrained_PySR.tsv> ' + a.out +
          ' grid_pred_orders.tsv --model map --clip-ranges <order_ranges_fit_dates.tsv>')


if __name__ == '__main__':
    main()