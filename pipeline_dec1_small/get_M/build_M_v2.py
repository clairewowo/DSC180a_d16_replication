#!/usr/bin/env python3
"""Build the EC x metabolite matrix M used for PRMT (Larsen et al. 2015, Step 5).

M[ec, compound] = signed weight of that compound in the reactions the enzyme catalyses:
  substrate -> +1,  product -> -1 (default), on both sides (or not involved) -> 0.
This follows the paper's convention, where a NEGATIVE PRMT score means increased relative production
(accumulation). --product-sign +1 flips it (product +1, substrate -1).
Rows follow the EC order of S1 (S1_EC_by_24Orders_matrix.txt) so that  EC_pred @ M  lines up.

usage:
  python3 build_M.py --kegg-dir 04_KEGG_reaction_maps \
      --s1 02_paper_supplements/S1_EC_by_24Orders_matrix.txt --outdir M_matrix
Options:
  --norm {none,l1,reactions}   how each EC row is scaled (default none = raw counts, as in the paper's wording;
                               l1: row / sum|row|; reactions: divided by the number of reactions of the EC)
  --unsigned                   count every reaction a compound takes part in as +1 (no substrate/product sign)
  --product-sign {-1,1}        sign given to products (default -1, the paper's convention)
  --drop C00001,C00080         compound IDs to leave out (e.g. water, H+)
  --ec-list FILE               keep only the ECs listed in FILE (first column; e.g. the 1,042 ECs of S3)
  --ec-alias OLD=NEW1,NEW2;... an S1 EC that has NO reactions in the KEGG files (an old, transferred EC number) borrows the
                               reactions of the listed ECs. Default: 1.2.99.2=1.2.5.3,1.2.7.4 (carbon-monoxide
                               dehydrogenase, a CO2 enzyme named in the paper's Figure, was split into these two).
                               Pass --ec-alias "" to turn it off. ECs that do have reactions are never aliased.

Paper (Methods, Eq. 7): "We calculate M by using a database such as the KEGG reactions to determine the counts of
compounds involved in reactions dictated by the enzymes". The text does not say whether substrates and products get
opposite signs, so both versions are available: signed (default) and --unsigned.

Where the signs come from: link_reaction_compound.tsv only says WHICH compounds are in a reaction,
not their role, so the role is read from the equation in list_reaction.tsv
("left <=> right": left = substrates, right = products, as KEGG writes it).
Compound names in the equation are matched to IDs through list_compound.tsv.
Writes M.tsv, compounds.tsv, ec_report.tsv and prints a summary.
"""
import argparse, os, re, sys
from collections import defaultdict
import numpy as np
import pandas as pd

COEF = re.compile(r'^(?:\([^)]*\)|\d*[nm]?)\s+')       # "2 ", "n ", "(n+1) ", "(m+n) "


def read_tsv_lines(path):
    with open(path, encoding='utf-8', errors='replace') as fh:
        for line in fh:
            line = line.rstrip('\n')
            if line.strip():
                yield line


def load_compounds(path):
    """-> ({id: [names]}, {name: id} using first names first; ambiguous names are dropped)."""
    names = {}
    for line in read_tsv_lines(path):
        cid, _, rest = line.partition('\t')
        names[cid.strip()] = [n.strip() for n in rest.split(';') if n.strip()]
    first, other = {}, defaultdict(set)
    for cid, ns in names.items():
        if ns:
            first.setdefault(ns[0], set()).add(cid)
        for n in ns[1:]:
            other[n].add(cid)
    lookup = {}
    for n, ids in other.items():
        if len(ids) == 1:
            lookup[n] = next(iter(ids))
    for n, ids in first.items():                         # first names win over synonyms
        if len(ids) == 1:
            lookup[n] = next(iter(ids))
    return names, lookup


def parse_side(side, lookup):
    ids, unknown = [], []
    for term in side.split(' + '):
        term = term.strip()
        t = COEF.sub('', term, count=1).strip()
        if t in lookup:
            ids.append(lookup[t])
        elif term in lookup:
            ids.append(lookup[term])
        else:
            unknown.append(term)
    return ids, unknown


def load_reactions(path, lookup, rxn_compounds):
    """-> {rxn: (substrates, products)}, and counts of unmatched terms."""
    out, n_unknown, n_terms, bad = {}, 0, 0, []
    for line in read_tsv_lines(path):
        rid, _, rest = line.partition('\t')
        rid = rid.strip()
        eq = next((p for p in reversed(rest.split('; ')) if '<=>' in p), None)
        if eq is None:
            bad.append(rid)
            continue
        left, right = eq.split('<=>', 1)
        s, us = parse_side(left, lookup)
        p, up = parse_side(right, lookup)
        # a term the name lookup missed may still be identifiable: the reaction's linked compounds
        # that were not matched on either side are role-less, so they are simply left out.
        n_terms += len(s) + len(p) + len(us) + len(up)
        n_unknown += len(us) + len(up)
        out[rid] = (s, p)
    return out, n_unknown, n_terms, bad


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--kegg-dir', required=True)
    ap.add_argument('--s1', required=True, help='S1 EC x Order matrix; its first column (EC_Annot) defines the rows')
    ap.add_argument('--outdir', default='M_matrix')
    ap.add_argument('--norm', choices=['l1', 'reactions', 'none'], default='none')
    ap.add_argument('--unsigned', action='store_true', help='count every reaction a compound takes part in as +1, whatever its role')
    ap.add_argument('--product-sign', type=int, choices=[-1, 1], default=-1)
    ap.add_argument('--drop', default='', help='comma-separated compound IDs to exclude, e.g. C00001,C00080')
    ap.add_argument('--ec-list', default=None)
    ap.add_argument('--ec-alias', default='1.2.99.2=1.2.5.3,1.2.7.4',
                    help='OLD=NEW1,NEW2;OLD2=NEW3 : ECs without KEGG reactions borrow the reactions of NEW ECs ("" = off)')
    a = ap.parse_args()
    alias = {}
    for item in a.ec_alias.split(';'):
        if item.strip():
            old, _, new = item.partition('=')
            alias[old.strip()] = [e.strip() for e in new.split(',') if e.strip()]
    os.makedirs(a.outdir, exist_ok=True)
    k = lambda f: os.path.join(a.kegg_dir, f)

    cnames, lookup = load_compounds(k('list_compound.tsv'))
    link_rc = defaultdict(set)
    for line in read_tsv_lines(k('link_reaction_compound.tsv')):
        r, c = line.split('\t')[:2]
        link_rc[r.replace('rn:', '')].add(c.replace('cpd:', ''))
    rxns, n_unk, n_terms, bad = load_reactions(k('list_reaction.tsv'), lookup, link_rc)
    print(f'reactions with a parsed equation: {len(rxns)}  (no equation found: {len(bad)})')
    print(f'equation terms not matched to a compound ID: {n_unk}/{n_terms} ({100 * n_unk / max(n_terms, 1):.1f}%)')

    ec_rxn = defaultdict(set)
    for line in read_tsv_lines(k('link_ec_reaction.tsv')):
        e, r = line.split('\t')[:2]
        ec_rxn[e.replace('ec:', '')].add(r.replace('rn:', ''))

    s1 = pd.read_csv(a.s1, sep='\t', usecols=[0], dtype=str)
    ecs = list(s1.iloc[:, 0].str.strip())
    if a.ec_list:
        keep = set(pd.read_csv(a.ec_list, sep='\t', header=None, dtype=str).iloc[:, 0].str.strip())
        ecs = [e for e in ecs if e in keep]
    drop = {c.strip() for c in a.drop.split(',') if c.strip()}

    for old, new in alias.items():
        if old not in ecs:
            print(f'--ec-alias: {old} is not among the S1 ECs kept; alias ignored')
        elif ec_rxn.get(old):
            print(f'--ec-alias: {old} already has reactions in the KEGG files; alias ignored')
        else:
            n = len({r for e in new for r in ec_rxn.get(e, ()) if r in rxns})
            print(f'--ec-alias: {old} (no KEGG reactions) takes the {n} reactions of {",".join(new)}')
            if n == 0:
                print(f'  WARNING: {",".join(new)} have no reactions in these KEGG files either')

    rows, rep = {}, []
    for ec in ecs:
        src = alias[ec] if (ec in alias and not ec_rxn.get(ec)) else [ec]
        rs = sorted({r for e in src for r in ec_rxn.get(e, ()) if r in rxns})
        vec = defaultdict(float)
        for r in rs:
            s, p = rxns[r]
            if a.unsigned:                                 # plain counts: compound involved in the reaction -> +1
                for c in set(s) | set(p):
                    if c not in drop:
                        vec[c] += 1.0
                continue
            net = defaultdict(float)
            for c in p: net[c] += a.product_sign
            for c in s: net[c] -= a.product_sign
            for c, v in net.items():                       # compound on both sides nets out to 0
                if v != 0 and c not in drop:
                    vec[c] += np.sign(v)   # sign = product_sign for products, the opposite for substrates
        if a.norm == 'reactions' and rs:
            vec = {c: v / len(rs) for c, v in vec.items()}
        elif a.norm == 'l1':
            tot = sum(abs(v) for v in vec.values())
            vec = {c: v / tot for c, v in vec.items()} if tot > 0 else {}
        rows[ec] = dict(vec)
        status = ('partial EC (contains "-")' if '-' in ec else
                  'reactions but no usable compounds' if (rs and not vec) else
                  f'ok (via alias {",".join(src)})' if (src != [ec] and vec) else
                  'no reactions in KEGG files' if not rs else
                  'reactions but no usable compounds' if not vec else 'ok')
        rep.append((ec, len(rs), len(vec), status))

    M = pd.DataFrame.from_dict(rows, orient='index').reindex(ecs).fillna(0.0)
    M = M.loc[:, (M != 0).any(axis=0)].sort_index(axis=1)
    M.index.name = 'EC_Annot'
    M.to_csv(os.path.join(a.outdir, 'M.tsv'), sep='\t', float_format='%.6g')
    pd.DataFrame({'compound': M.columns,
                  'name': [cnames.get(c, [''])[0] for c in M.columns],
                  'n_ECs': (M != 0).sum(axis=0).values,
                  'net_sign_sum': np.sign(M).sum(axis=0).values}).to_csv(
        os.path.join(a.outdir, 'compounds.tsv'), sep='\t', index=False)
    rp = pd.DataFrame(rep, columns=['EC', 'n_reactions', 'n_compounds', 'status'])
    rp.to_csv(os.path.join(a.outdir, 'ec_report.tsv'), sep='\t', index=False)

    print(f'M: {M.shape[0]} ECs x {M.shape[1]} compounds -> {a.outdir}/M.tsv')
    print(rp['status'].value_counts().to_string())
    top = pd.read_csv(os.path.join(a.outdir, 'compounds.tsv'), sep='\t').sort_values('n_ECs', ascending=False).head(8)
    print('compounds touched by the most ECs (candidates for --drop):')
    print(top[['compound', 'name', 'n_ECs']].to_string(index=False))
    co2 = 'C00011'
    print(f'CO2 ({co2}) in M: {co2 in M.columns}' + (f', {int((M[co2] != 0).sum())} ECs '
          '(the paper says 30 enzymes contribute to PRMT-CO2)' if co2 in M.columns else ''))
    for ec, name in (('4.2.1.104', 'cyanase'), ('1.2.99.2', 'CO dehydrogenase'), ('1.1.1.37', 'malate dehydrogenase')):
        if ec not in M.index:
            print(f'  {name} {ec}: not a row of M (not in S1 / --ec-list)')
        else:
            w = M.loc[ec, co2] if co2 in M.columns else 0
            print(f'  {name} {ec}: {int((M.loc[ec] != 0).sum())} compounds, CO2 weight {w:g}')


if __name__ == '__main__':
    main()