#!/usr/bin/env python3
"""Build the L4 predictor table (Copernicus NW-Shelf reanalysis) used to train MAP.

Input:  the NWS_*_daily_WEC.nc files written by fetch_copernicus_nws_wec-newtimes.sh (daily means 2003-2008,
        depth 0-10 m, Western English Channel box).
Output: one row per L4 sampling date, one column per variable (MO2, MNT, MPO, MCH, MKD, MTM, MSL, MLD, plus
        8 extra variables not used by MAP). For each variable: mean over depth (0, 3, 10 m), mean of the
        --ncells ocean cells nearest L4 (default 4), then mean over +/- --halfwindow days (default 3) around
        each sampling date.

usage (from copernicus_data/; this is how the table used for MAP was made):
  python3 build_copernicus_features_updated.py --indir copernicus_output_03-08 \
      --abundance-table ../final_map_training/V6_24orders_by_date_relabund_test2.tsv \
      --out L4_matched_copernicus_V6_by_sampling_date_test2.tsv
  The output is passed to train_map_pysr_v6_two_tables.py and cv_map.py with --env.
  build_grid_inputs.py repeats the same steps for every grid cell (it checks that its 4 cells nearest L4
  reproduce this table).

Options: --depth {mean,surface,10m} (default mean)   --ncells K (default 4)   --halfwindow N (default 3)
         --abundance-table FILE  take the sampling dates from this Order-abundance table (dates as rows or columns)
         --out FILE              output name (default L4_matched_copernicus_V6_by_sampling_date.tsv with
                                 --abundance-table, otherwise L4_matched_copernicus_by_sampling_date.tsv)
Without --abundance-table the dates come from the 2009-2010 V4 sample sheet under --root (older workflow).
"""
import argparse, os
import numpy as np, pandas as pd, xarray as xr

L4_LAT, L4_LON = 50.25, -4.217          # Station L4 (50 15'N, 4 13'W)

# short name -> (file, variable). Names are EXACTLY 3 characters on purpose:
# train_map_pysr.py finds an equation's parents with the regex \b[A-Za-z][A-Za-z0-9]{2}\b,
# and they must not collide with the lowercase Order abbreviations (act, alt, ...).
VARS = {
 'MO2': ('NWS_BGC_O2_daily_WEC.nc',    'o2'),
 'MNT': ('NWS_BGC_NO3_daily_WEC.nc',   'no3'),
 'MPO': ('NWS_BGC_PO4_daily_WEC.nc',   'po4'),
 'MCH': ('NWS_BGC_CHL_daily_WEC.nc',   'chl'),
 'MKD': ('NWS_BGC_KD_daily_WEC.nc',    'attn'),   # this dataset's only variable is called attn, not kd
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

def hav_km(lat, lon, lat0, lon0):
    p = np.pi / 180
    a = (np.sin((lat - lat0) * p / 2) ** 2
         + np.cos(lat0 * p) * np.cos(lat * p) * np.sin((lon - lon0) * p / 2) ** 2)
    return 2 * 6371 * np.arcsin(np.sqrt(a))

def daily_series(path, var, depth, ncells):
    ds = xr.open_dataset(path)
    if var not in ds.data_vars:
        raise SystemExit(f'{path}: variable {var!r} not found; this file has {list(ds.data_vars)}')
    da = ds[var]
    if 'depth' in da.dims:
        if depth == 'mean':      da = da.mean('depth', skipna=True)
        elif depth == 'surface': da = da.sel(depth=da.depth.min())
        else:                    da = da.sel(depth=10.0, method='nearest')
    da = da.load()
    valid = da.notnull().any('time')                    # ocean (non-masked) cells
    LAT, LON = xr.broadcast(da.latitude, da.longitude)
    dist = xr.apply_ufunc(hav_km, LAT, LON, L4_LAT, L4_LON).where(valid)
    # the ncells nearest valid cells (L4 sits ~10 km offshore; coast cells are NaN)
    flat = dist.values.ravel(); keep = np.argsort(np.where(np.isnan(flat), np.inf, flat))[:ncells]
    mask = np.zeros(flat.shape, bool); mask[keep] = True
    mask = xr.DataArray(mask.reshape(dist.shape), coords=dist.coords, dims=dist.dims)
    s = da.where(mask).mean(['latitude', 'longitude'], skipna=True).to_series()
    s.index = pd.DatetimeIndex(s.index).normalize()
    dmin = float(dist.where(mask).min()); dmax = float(dist.where(mask).max())
    return s, (dmin, dmax)

def window_mean(s, dates, half):
    out = {}
    for d in dates:
        w = s[(s.index >= d - pd.Timedelta(days=half)) & (s.index <= d + pd.Timedelta(days=half))]
        out[d] = w.mean() if w.notna().any() else np.nan
    return pd.Series(out)

def sampling_dates(root):
    rep = os.path.join(root, '08_L4_2009-2010_replication')
    md = pd.read_csv(os.path.join(rep, '02_qiita_1240_tables', 'qiita_1240_sample_info.txt'),
                     sep='\t', index_col=0, dtype=str)
    return sorted(set(md['collection_timestamp'].str[:10].dropna()))

def abundance_dates(path):
    """Sampling dates from a TSV of Order abundances; the dates may be the column labels or the row labels."""
    raw = pd.read_csv(path, sep='\t', index_col=0)
    import warnings
    for labels in (raw.columns, raw.index):
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')                    # Order names can't be parsed as dates: that is expected
            parsed = pd.to_datetime(pd.Index(labels), errors='coerce')
        if parsed.notna().all():
            return sorted(set(parsed.strftime('%Y-%m-%d')))
    raise SystemExit(f'{path}: neither the column labels nor the row labels are all dates')

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--indir', default='.')
    ap.add_argument('--root', default='.', help='Larsen2015_ISMEJ_data folder (for sampling dates)')
    ap.add_argument('--depth', default='mean', choices=['mean', 'surface', '10m'])
    ap.add_argument('--ncells', type=int, default=4, help='average the K nearest ocean cells')
    ap.add_argument('--halfwindow', type=int, default=3)
    ap.add_argument('--abundance-table', default=None,
                    help='take the sampling dates from this Order-abundance TSV (e.g. the V6 table) instead of the V4 sample sheet')
    ap.add_argument('--out', default=None,
                    help='output file (default: ..._V6_... name with --abundance-table, otherwise the original V4 name)')
    a = ap.parse_args()
    if a.out is None:
        a.out = ('L4_matched_copernicus_V6_by_sampling_date.tsv' if a.abundance_table
                 else 'L4_matched_copernicus_by_sampling_date.tsv')

    dates = pd.to_datetime(abundance_dates(a.abundance_table) if a.abundance_table else sampling_dates(a.root))
    print(f'{len(dates)} sampling dates, {dates.min().date()} to {dates.max().date()}')
    cols = {}
    for name, (fn, var) in VARS.items():
        p = os.path.join(a.indir, fn)
        if not os.path.exists(p): print(f'MISSING {fn}; skipping {name}'); continue
        s, (d0, d1) = daily_series(p, var, a.depth, a.ncells)
        cols[name] = window_mean(s, dates, a.halfwindow)
        print(f'{name} <- {var:7s} cells {d0:4.1f}-{d1:4.1f} km from L4, '
              f'{cols[name].notna().sum()}/{len(dates)} dates, mean {cols[name].mean():.4g}')
        if cols[name].notna().sum() < len(dates):
            print(f'  WARNING: {name} is empty on {len(dates) - cols[name].notna().sum()} dates; '
                  f'the file covers {s.index.min().date()} to {s.index.max().date()}')
    df = pd.DataFrame(cols); df.index = df.index.strftime('%Y-%m-%d'); df.index.name = 'date'
    df.to_csv(a.out, sep='\t')
    print('wrote', a.out, df.shape)
    print('max |corr| between predictors (collinearity check):')
    c = df.corr().abs().where(~np.eye(df.shape[1], dtype=bool))
    print(c.stack().sort_values(ascending=False).iloc[:20:2].round(2).to_string())

if __name__ == '__main__':
    main()