#!/usr/bin/env python3
"""
THIS IS SIMILAR TO compute_prmt.py IN THE PRMT FOLDER BUT MODIFIED TO TAKE A ZIP FILE AS INPUT (EC CSV IS MADE FROM CONCATENATES CSVS TOGETHER SINCE SAVING IT TO ONE CSV FILE TAKES TOO MUCH DISK SPACE). PRMT SCORES ARE SAVED IN A SIMILAR FORMAT (ZIP FILE). also narrows down to the metabolites of interest in fig 3

Predict PRMT (Larsen et al. 2015, Eq. 7) from a table of predicted EC abundances and the matrix M.

usage:
  python3 compute_prmt.py --ec ec.zip --M M_matrix/M.tsv --compounds M_matrix/compounds.tsv \
      --outdir PRMT_L4
Then check the result against the paper's S4 grids with verify_prmt.py (kept separate on purpose).

Steps:
  1. EC table (dates x ECs, = predicted Order abundances @ S1^T): quantile-normalise across dates, then log2:
     g' = log2(X + pseudo)  (the paper's "normalized and log2 transformed" metagenomes).
  2. Paper Eq. 7:  C(x,y) = M (g'_x - g'_y)  = PRMT of sample x relative to sample y. Here y is a reference
     profile (--reference): the mean of g' over all dates (default, 'meanlog'), the log of the mean counts
     ('logmean'), or one date (e.g. --reference 2008-03-17). PRMT = (g'_x - g'_ref) @ M  (dates x compounds).
     With the default signed M (substrate +1, product -1) a NEGATIVE score means increased relative production.
Writes prmt_by_date.tsv (columns = KEGG compound names) and prmt_compounds.tsv (compound ID <-> name).
"""
import argparse, os, sys
import numpy as np
import pandas as pd
import zipfile


def quantile_normalise(X):
    """X: samples x features. Each sample's sorted values are replaced by the mean sorted profile."""
    order = np.argsort(X, axis=1, kind='stable')
    srt = np.take_along_axis(X, order, axis=1)
    ref = srt.mean(axis=0)
    out = np.empty_like(X)
    np.put_along_axis(out, order, np.broadcast_to(ref, X.shape), axis=1)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--ec', required=True, help='dates x ECs table (zip file)')
    ap.add_argument('--M', required=True, help='M.tsv from build_M.py')
    ap.add_argument('--compounds', required=True, help='compounds.tsv from build_M.py')
    ap.add_argument('--outdir', default='PRMT_L4')
    ap.add_argument('--pseudo', type=float, default=1e-3, help='added before the log (default 0.001)')
    ap.add_argument('--reference', default='meanlog',
                    help="reference sample y in Eq. 7: meanlog | logmean | a date present in the EC table")
    ap.add_argument('--no-quantile', action='store_true', help='skip quantile normalisation')
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    with zipfile.ZipFile(a.ec) as zf:
        ec = pd.concat(
            [pd.read_csv(zf.open(name), sep='\t', index_col=0) for name in sorted(zf.namelist())]
        )
    ec.index = ec.index.astype(str)
    M = pd.read_csv(a.M, sep='\t', index_col=0)
    M.index = M.index.astype(str)
    comp = pd.read_csv(a.compounds, sep='\t').set_index('compound')

    common = [e for e in ec.columns if e in M.index]
    print(f'EC table: {ec.shape[0]} dates x {ec.shape[1]} ECs; M: {M.shape[0]} ECs x {M.shape[1]} compounds')
    print(f'ECs in both: {len(common)}  (EC table only: {ec.shape[1] - len(common)}, M only: {M.shape[0] - len(common)})')
    if not common:
        sys.exit('ERROR: no EC labels in common; check that both use labels like 1.1.1.1')
    X = ec[common].to_numpy(float)
    if (X < 0).any():
        sys.exit('ERROR: negative values in the EC table')
    if not a.no_quantile:
        X = quantile_normalise(X)
    G = np.log2(X + a.pseudo)                               # g' for every date
    if a.reference == 'meanlog':
        ref = G.mean(axis=0, keepdims=True)
    elif a.reference == 'logmean':
        ref = np.log2(X.mean(axis=0, keepdims=True) + a.pseudo)
    elif a.reference in ec.index:
        ref = G[list(ec.index).index(a.reference)][None, :]
    else:
        sys.exit(f'ERROR: --reference must be meanlog, logmean or one of the dates in the EC table; got {a.reference!r}')
    Y = G - ref                                            # g'_x - g'_y
    P = Y @ M.loc[common].to_numpy(float)
    names = [str(comp.loc[c, 'name']) if c in comp.index else c for c in M.columns]
    names = [n if names.count(n) == 1 else f'{n} [{c}]' for n, c in zip(names, M.columns)]   # keep names unique
    prmt = pd.DataFrame(P, index=ec.index, columns=names)
    prmt.index.name = 'date'

    
    out_zip = os.path.join(a.outdir, 'prmt_by_year.zip')
    mets = ['Trimethylamine N-oxide', 'Phosphatidylethanolamine', 'Methanethiol', 'Phosphonoacetate', 'Acetate', 'CO2'] 
    prmt = prmt[mets]
    with zipfile.ZipFile(out_zip, 'w', zipfile.ZIP_DEFLATED) as zf:
        for y, sub in prmt.groupby(prmt.index.str[:4]):
            zf.writestr(f'prmt_{y}.tsv', sub.to_csv(sep='\t', float_format='%.6g'))
            print(f'  {y}: {len(sub)} rows')
    
    #prmt.to_csv(os.path.join(a.outdir, 'prmt_by_date.tsv'), sep='\t', float_format='%.6g')
    
    pd.DataFrame({'compound': M.columns, 'name': names}).to_csv(
        os.path.join(a.outdir, 'prmt_compounds.tsv'), sep='\t', index=False)
    print(f'PRMT: {prmt.shape[0]} dates x {prmt.shape[1]} compounds -> {a.outdir}/prmt_by_date.tsv')
    if 'CO2' in prmt.columns:
        print('CO2 PRMT across our dates: min %.3f  max %.3f  (negative = production)' %
              (prmt['CO2'].min(), prmt['CO2'].max()))


if __name__ == '__main__':
    main()