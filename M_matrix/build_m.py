"""Build the PRMT environmental metabolomic matrix M (metabolite x EC).

Follows Larsen et al. 2011 (Microb Inform Exp 1:4, Fig. 1) with these choices:
  - compounds come from the KEGG EQUATION (C/G numbers); stoichiometry ignored
  - substrates -1, products +1; a compound on both sides of a reaction -> 0
  - reaction direction from KGML maps; a reaction is reversible if ANY map
    says reversible or the irreversible maps disagree on direction;
    reversible reactions contribute 0 (forward and reverse cancel)
  - only reactions drawn on the Metabolism maps in kgml_reactions.tsv
  - water, nucleoside di/triphosphates and common cofactors are removed
    (list below, or --exclude FILE); glycan G-numbers are kept as their own rows
  - per-metabolite normalisation: positive entries scaled to sum to +1,
    negative entries scaled to sum to -1

Usage (Python >= 3.9, standard library only), run in the folder holding the
download outputs (ec_status.tsv, ec_reaction.tsv, reaction_equations.tsv,
reaction_direction.tsv):
    python3 build_M.py [--in-dir .] [--out-dir .] [--exclude FILE]
                       [--compound-names list_compound.tsv]
    python3 build_M.py --self-test      # rebuilds Larsen 2011 Fig. 1D

Outputs (in --out-dir):
    M.csv                   metabolites (rows) x ECs (columns), normalised
    M_raw.csv               same shape, summed signs before normalisation
    M_long.csv              non-zero entries: compound, name, ec, raw, normalised
    excluded_compounds.csv  the exclusion list actually used
    reaction_log.csv        per (ec, reaction): what happened to it and why
    build_summary.csv       counts dropped / kept at each step
PRMT is then c = M . (g_x - g_y) with g ordered like M's columns.
"""
import argparse
import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path

# (KEGG ID, name) - names checked against KEGG list/compound on 2026-11-30.
DEFAULT_EXCLUDE = [
    ("C00001", "H2O"),
    ("C00002", "ATP"), ("C00008", "ADP"),
    ("C00044", "GTP"), ("C00035", "GDP"),
    ("C00063", "CTP"), ("C00112", "CDP"),
    ("C00075", "UTP"), ("C00015", "UDP"),
    ("C00081", "ITP"), ("C00104", "IDP"),
    ("C00131", "dATP"), ("C00206", "dADP"),
    ("C00286", "dGTP"), ("C00361", "dGDP"),
    ("C00458", "dCTP"), ("C00705", "dCDP"),
    ("C00459", "dTTP"), ("C00363", "dTDP"),
    ("C00460", "dUTP"), ("C01346", "dUDP"),
    ("C00003", "NAD+"), ("C00004", "NADH"),
    ("C00006", "NADP+"), ("C00005", "NADPH"),
    ("C00016", "FAD"), ("C01352", "FADH2"),
    ("C00061", "FMN"), ("C01847", "Reduced FMN"),
    ("C00010", "CoA"),
    ("C00080", "H+"),
    ("C00009", "Orthophosphate"), ("C00013", "Diphosphate"),
]


# ---------------------------------------------------------------- core logic
def signed_entries(left, right, orientation, exclude):
    """Return {compound: -1/+1} for one reaction.

    left/right: lists of compound IDs as written in the equation.
    orientation: 'forward' (left = substrates) or 'backward'.
    """
    subs, prods = (left, right) if orientation == "forward" else (right, left)
    out = {}
    for c in set(subs) | set(prods):
        if c in exclude:
            continue
        v = (c in prods) - (c in subs)          # both sides -> 0
        if v:
            out[c] = v
    return out


def sum_per_ec(per_reaction):
    """per_reaction: iterable of (ec, {compound: sign}) -> {(compound, ec): sum}"""
    raw = defaultdict(int)
    for ec, entries in per_reaction:
        for c, v in entries.items():
            raw[(c, ec)] += v
    return {k: v for k, v in raw.items() if v != 0}


def normalise_per_metabolite(raw):
    """Positive entries in each metabolite row sum to +1, negatives to -1."""
    pos, neg = defaultdict(float), defaultdict(float)
    for (c, _), v in raw.items():
        if v > 0:
            pos[c] += v
        else:
            neg[c] += -v
    return {(c, ec): (v / pos[c] if v > 0 else v / neg[c])
            for (c, ec), v in raw.items()}


def orient(left, right, kgml_orientations):
    """Decide which equation side holds the substrates.

    kgml_orientations: list of (substrates, products) from irreversible maps.
    Returns 'forward', 'backward', or None if it cannot be decided or maps disagree.
    """
    L, R = set(left), set(right)
    calls = set()
    for s, p in kgml_orientations:
        s, p = set(s), set(p)
        fwd = bool(s & L or p & R) and not (s & R or p & L)
        bwd = bool(s & R or p & L) and not (s & L or p & R)
        calls.add("forward" if fwd else "backward" if bwd else None)
    return calls.pop() if len(calls) == 1 else None


# ---------------------------------------------------------------- self-test
def self_test():
    """Larsen et al. 2011 Fig. 1: panels A (reactions) -> C (raw) -> D (normalised)."""
    reactions = [("a", "C1", "C2"), ("a", "C1", "C3"), ("b", "C3", "C1"),
                 ("c", "C2", "C3"), ("d", "C3", "C2"), ("e", "C2", "C4"),
                 ("f", "C1", "C5"), ("f", "C3", "C5")]
    per = [(ec, signed_entries([s], [p], "forward", set())) for ec, s, p in reactions]
    raw = sum_per_ec(per)
    M = normalise_per_metabolite(raw)
    ecs, cps = "abcdef", ["C1", "C2", "C3", "C4", "C5"]
    panel_c = [[-2, 1, 0, 0, 0, -1], [1, 0, -1, 1, -1, 0], [1, -1, 1, -1, 0, -1],
               [0, 0, 0, 0, 1, 0], [0, 0, 0, 0, 0, 2]]
    panel_d = [[-0.66, 1, 0, 0, 0, -0.33], [0.5, 0, -0.5, 0.5, -0.5, 0],
               [0.5, -0.33, 0.5, -0.33, 0, -0.33], [0, 0, 0, 0, 1, 0],
               [0, 0, 0, 0, 0, 1]]
    for i, c in enumerate(cps):
        for j, e in enumerate(ecs):
            assert raw.get((c, e), 0) == panel_c[i][j], ("panel C", c, e)
            # figure prints 2/3 as 0.66 (truncated), so allow 0.01
            assert abs(M.get((c, e), 0) - panel_d[i][j]) <= 0.01, ("panel D", c, e)
    # orientation and exclusion checks
    assert orient(["C00024", "C00010"], ["C00033"], [(["C00033"], ["C00024"])]) == "backward"
    assert orient(["A"], ["B"], [(["A"], ["B"]), (["B"], ["A"])]) is None
    assert signed_entries(["X", "C00001"], ["Y", "X"], "forward", {"C00001"}) == {"Y": 1}
    print("OK self-test: Larsen 2011 Fig. 1 panels C and D reproduced; orientation checks pass")


# ---------------------------------------------------------------- I/O
def read_tsv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def parse_side(s):
    """'1:C00024;2:C00031;?:junk' -> (['C00024','C00031'], n_unparsed)"""
    ids, bad = [], 0
    for term in filter(None, s.split(";")):
        coef, _, cid = term.partition(":")
        if coef == "?":
            bad += 1
        else:
            ids.append(cid)
    return ids, bad


def parse_orientations(s):
    """'C00024>C00033|C00036;C00022>C00074' -> [(['C00024'],['C00033']), ...]"""
    out = []
    for o in filter(None, s.split("|")):
        a, _, b = o.partition(">")
        out.append((a.split(";") if a else [], b.split(";") if b else []))
    return out


def write_matrix(path, M, rows, cols, names):
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["compound", "name"] + cols)
        for c in rows:
            w.writerow([c, names.get(c, "")] +
                       [f"{M[(c, e)]:.6g}" if (c, e) in M else "0" for e in cols])


def build(in_dir, out_dir, exclude_file, names_file):
    i, o = Path(in_dir), Path(out_dir)
    o.mkdir(parents=True, exist_ok=True)
    summary = []
    note = lambda step, n, detail="": summary.append((step, n, detail))

    # exclusion list
    if exclude_file:
        rows = read_tsv(exclude_file) if exclude_file.endswith(".tsv") else \
            list(csv.DictReader(open(exclude_file, newline="")))
        excl = [(r["compound"], r.get("name", "")) for r in rows]
    else:
        excl = DEFAULT_EXCLUDE
    exclude = {c for c, _ in excl}
    with open(o / "excluded_compounds.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["compound", "name"])
        w.writerows(excl)

    names = {}
    if names_file:
        for line in open(names_file):
            cid, _, nm = line.rstrip("\n").partition("\t")
            names[cid.removeprefix("cpd:")] = nm.split(";")[0]

    # step 1: enzyme columns
    status = read_tsv(i / "ec_status.tsv")
    note("input ECs", len(status))
    for st, n in sorted(Counter(r["status"] for r in status).items()):
        note(f"  status={st}", n)
    keep_ec = {r["ec"] for r in status
               if r["status"] in ("ok", "transferred") and int(r["n_reactions"]) > 0}
    note("ECs with >=1 KEGG reaction", len(keep_ec))

    # EC -> reactions (deduplicated per input EC)
    ec_rxn = defaultdict(set)
    for r in read_tsv(i / "ec_reaction.tsv"):
        if r["ec_input"] in keep_ec:
            ec_rxn[r["ec_input"]].add(r["reaction"])

    eqs = {r["reaction"]: r for r in read_tsv(i / "reaction_equations.tsv")}
    direc = {r["reaction"]: r for r in read_tsv(i / "reaction_direction.tsv")}

    # steps 2-5: per (ec, reaction)
    log, per, outcome = [], [], Counter()
    rxn_outcome = {}
    for ec in sorted(ec_rxn):
        for rid in sorted(ec_rxn[ec]):
            eq, d = eqs.get(rid), direc.get(rid)
            if rid not in rxn_outcome:
                if eq is None or eq.get("parse_problem") == "not_returned":
                    res = ("dropped", "no equation downloaded", None)
                elif d is None:
                    res = ("dropped", "not on a Metabolism map", None)
                else:
                    left, b1 = parse_side(eq["left"])
                    right, b2 = parse_side(eq["right"])
                    if int(d["n_reversible"]) > 0:
                        res = ("zero", "reversible on >=1 map", None)
                    else:
                        o_ = orient(left, right, parse_orientations(d["irreversible_orientations"]))
                        if o_ is None:
                            res = ("zero", "irreversible but maps disagree or "
                                           "KGML compounds not in equation -> reversible", None)
                        else:
                            ent = signed_entries(left, right, o_, exclude)
                            why = f"irreversible ({o_})"
                            if b1 or b2:
                                why += f"; {b1 + b2} unparsed term(s) skipped"
                            if not ent:
                                res = ("zero", why + "; no compounds left after exclusion", None)
                            else:
                                res = ("used", why, ent)
                rxn_outcome[rid] = res
            kind, why, ent = rxn_outcome[rid]
            outcome[(kind, why.split(";")[0])] += 1
            log.append((ec, rid, kind, why, eqs.get(rid, {}).get("equation", "")))
            if kind == "used":
                per.append((ec, ent))

    note("(EC, reaction) pairs", len(log))
    for (kind, why), n in sorted(outcome.items()):
        note(f"  {kind}", n, why)
    rx_glycan = {rid for rid, (k, _, ent) in rxn_outcome.items()
                 if k == "used" and any(c.startswith("G") for c in ent)}
    note("used reactions containing glycan IDs (kept as own rows)", len(rx_glycan))

    # steps 6-8
    raw = sum_per_ec(per)
    M = normalise_per_metabolite(raw)
    cps = sorted({c for c, _ in raw})
    ecs = sorted({e for _, e in raw}, key=lambda e: [int(x) for x in e.split(".")])
    note("ECs dropped: all reactions zero/dropped", len(keep_ec) - len(ecs))
    note("M rows (metabolites)", len(cps), f"{sum(c.startswith('G') for c in cps)} glycan IDs")
    note("M columns (ECs)", len(ecs))
    note("M non-zero entries", len(M))

    write_matrix(o / "M.csv", M, cps, ecs, names)
    write_matrix(o / "M_raw.csv", raw, cps, ecs, names)
    with open(o / "M_long.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["compound", "name", "ec", "raw", "normalised"])
        for (c, e) in sorted(M):
            w.writerow([c, names.get(c, ""), e, raw[(c, e)], f"{M[(c, e)]:.6g}"])
    with open(o / "reaction_log.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["ec", "reaction", "outcome", "reason", "equation"])
        w.writerows(log)
    with open(o / "build_summary.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["step", "n", "detail"])
        w.writerows(summary)

    # sanity: every metabolite row sums to 0, +1 or -1 within each sign
    pos, neg = defaultdict(float), defaultdict(float)
    for (c, _), v in M.items():
        (pos if v > 0 else neg)[c] += v
    for c in cps:
        assert c not in pos or abs(pos[c] - 1) < 1e-9, c
        assert c not in neg or abs(neg[c] + 1) < 1e-9, c
    print(f"OK M: {len(cps)} metabolites x {len(ecs)} ECs, {len(M)} non-zero; "
          f"see build_summary.csv")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--in-dir", default=".")
    ap.add_argument("--out-dir", default=".")
    ap.add_argument("--exclude", help="CSV/TSV with a 'compound' column (and optional 'name')")
    ap.add_argument("--compound-names", help="KEGG list/compound TSV to add names")
    ap.add_argument("--self-test", action="store_true")
    a = ap.parse_args()
    if a.self_test:
        self_test()
        sys.exit(0)
    self_test()          # always check the core logic before building
    build(a.in_dir, a.out_dir, a.exclude, a.compound_names)