"""Download KEGG reaction records (with C-number equations) for a list of ECs.

Usage (Python >= 3.9, standard library only):
    python3 fetch_kegg_reactions.py <enzyme_list.txt> <out_dir>

<enzyme_list.txt>: one EC per line (e.g. 1.1.1.1); entries containing '-' are
kept in ec_status.tsv but cannot map to reactions.

Writes (all under <out_dir>):
    enzyme_list.txt         copy of the input list
    raw/link_enzyme_reaction.tsv, raw/link_reaction_pathway.tsv,
    raw/info_*.txt, raw/DOWNLOAD_DATE.txt   (KEGG release info for methods)
    raw/enzyme/*.txt        KEGG ENZYME flat files for ECs with no linked reaction
    raw/reaction/*.txt      KEGG REACTION flat files, 10 entries per file (API maximum)
    ec_status.tsv           per input EC: status, transferred-to ECs, n reactions
    ec_reaction.tsv         EC -> reaction pairs used (after following transfers)
    reaction_equations.tsv  one row per reaction: equation and parsed sides

Re-running skips batches already on disk. KEGG REST is for academic use;
requests are spaced out to be polite to the server.
"""
import re
import sys
import time
import urllib.request
from pathlib import Path

API = "https://rest.kegg.jp"
PAUSE_S = 0.5
BATCH = 10


def fetch(url, retries=3):
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                return r.read().decode()
        except Exception as e:  # network hiccup or 403 rate limit
            if attempt == retries - 1:
                raise
            time.sleep(5 * (attempt + 1))
    return ""


def get_batched(ids, outdir, prefix):
    """Fetch flat-file entries in batches of 10; one file per batch."""
    outdir.mkdir(parents=True, exist_ok=True)
    ids = sorted(ids)
    for i in range(0, len(ids), BATCH):
        chunk = ids[i:i + BATCH]
        path = outdir / f"{prefix}_{i // BATCH:05d}.txt"
        if path.exists() and path.stat().st_size > 0:
            continue
        txt = fetch(f"{API}/get/" + "+".join(chunk))
        path.write_text(txt)
        time.sleep(PAUSE_S)
    entries = {}
    for path in sorted(outdir.glob(f"{prefix}_*.txt")):
        for block in path.read_text().split("///"):
            # reaction: "ENTRY  R00010 ..."; enzyme: "ENTRY  EC 3.6.3.14 ..."
            m = re.search(r"^ENTRY\s+(?:EC\s+)?(\S+)", block, re.M)
            if m:
                entries[m.group(1)] = block.strip("\n")
    return entries


def field(block, name):
    """Return a flat-file field, joining continuation lines."""
    out, on = [], False
    for line in block.splitlines():
        if line.startswith(name.ljust(12)) or line.rstrip() == name:
            on = True
            out.append(line[12:].strip())
        elif on and line.startswith(" " * 12):
            out.append(line[12:].strip())
        elif on:
            break
    return " ".join(out)


def parse_side(side):
    """'2 C00031 + n C00001' -> [('2','C00031'), ('n','C00001')]"""
    terms = []
    for t in side.split(" + "):
        t = t.strip()
        m = re.match(r"^(?:(\S+)\s+)?([CG]\d{5})(?:\(.*\))?$", t)
        if m:
            terms.append((m.group(1) or "1", m.group(2)))
        else:
            terms.append(("?", t))
    return terms


def setup(ec_list, out_dir):
    """Copy the EC list and fetch the whole-database link files once."""
    d = Path(out_dir)
    (d / "raw").mkdir(parents=True, exist_ok=True)
    (d / "enzyme_list.txt").write_text(Path(ec_list).read_text())
    once = {
        "raw/link_enzyme_reaction.tsv": "link/reaction/enzyme",
        "raw/link_reaction_pathway.tsv": "link/pathway/reaction",
        "raw/info_reaction.txt": "info/reaction",
        "raw/info_enzyme.txt": "info/enzyme",
    }
    for rel, endpoint in once.items():
        p = d / rel
        if not (p.exists() and p.stat().st_size > 0):
            p.write_text(fetch(f"{API}/{endpoint}"))
            time.sleep(PAUSE_S)
    stamp = d / "raw/DOWNLOAD_DATE.txt"
    if not stamp.exists():
        stamp.write_text(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()) + "\n")
    return d


def main(ec_list, out_dir):
    d = setup(ec_list, out_dir)
    ecs = [l.strip() for l in (d / "enzyme_list.txt").read_text().splitlines() if l.strip()]
    complete = sorted({e for e in ecs if "-" not in e})

    links = {}
    for line in (d / "raw/link_enzyme_reaction.tsv").read_text().splitlines():
        ec, rn = line.split("\t")
        links.setdefault(ec.removeprefix("ec:"), set()).add(rn.removeprefix("rn:"))

    # ECs with no reaction: fetch their ENZYME entry to see if transferred/deleted
    missing = [e for e in complete if e not in links]
    enz = get_batched([f"ec:{e}" for e in missing], d / "raw/enzyme", "enzyme")
    status = {}
    for e in ecs:
        if "-" in e:
            status[e] = ("incomplete_ec", [])
        elif e in links:
            status[e] = ("ok", [])
        else:
            block = enz.get(e, "")
            name = field(block, "NAME")
            entry_line = next((l for l in block.splitlines() if l.startswith("ENTRY")), "")
            if not block:
                status[e] = ("not_in_kegg", [])
            elif "Transferred to" in name:
                targets = re.findall(r"\d+\.\d+\.\d+\.\d+", name)
                status[e] = ("transferred", targets)
            elif "Obsolete" in entry_line or "Deleted" in name:
                status[e] = ("deleted", [])
            else:
                status[e] = ("no_reaction_in_kegg", [])

    ec_rn = []
    for e in ecs:
        st, targets = status[e]
        if st == "ok":
            ec_rn += [(e, e, r) for r in sorted(links[e])]
        elif st == "transferred":
            for t in targets:
                ec_rn += [(e, t, r) for r in sorted(links.get(t, ()))]

    rns = sorted({r for _, _, r in ec_rn})
    rxn = get_batched([f"rn:{r}" for r in rns], d / "raw/reaction", "reaction")

    with open(d / "ec_status.tsv", "w") as f:
        f.write("ec\tstatus\ttransferred_to\tn_reactions\n")
        for e in ecs:
            st, targets = status[e]
            n = sum(1 for a, _, _ in ec_rn if a == e)
            f.write(f"{e}\t{st}\t{','.join(targets)}\t{n}\n")

    with open(d / "ec_reaction.tsv", "w") as f:
        f.write("ec_input\tec_kegg\treaction\n")
        for row in ec_rn:
            f.write("\t".join(row) + "\n")

    n_generic = n_glycan = n_missing = 0
    with open(d / "reaction_equations.tsv", "w") as f:
        f.write("reaction\tequation\tleft\tright\thas_glycan\thas_generic_coef\tparse_problem\n")
        for r in rns:
            block = rxn.get(r)
            if block is None:
                n_missing += 1
                f.write(f"{r}\t\t\t\t\t\tnot_returned\n")
                continue
            eq = field(block, "EQUATION")
            left, _, right = eq.partition(" <=> ")
            L, R = parse_side(left), parse_side(right)
            fmt = lambda side: ";".join(f"{c}:{cid}" for c, cid in side)
            glycan = any(cid.startswith("G") for _, cid in L + R)
            generic = any(not c.isdigit() for c, _ in L + R)
            problem = "unparsed_term" if any(c == "?" for c, _ in L + R) else ""
            n_generic += generic
            n_glycan += glycan
            f.write(f"{r}\t{eq}\t{fmt(L)}\t{fmt(R)}\t{int(glycan)}\t{int(generic)}\t{problem}\n")

    counts = {}
    for st, _ in status.values():
        counts[st] = counts.get(st, 0) + 1
    print(f"OK {len(ecs)} ECs {counts}; {len(rns)} reactions requested, "
          f"{len(rxn)} returned, {n_missing} missing; "
          f"{n_glycan} with glycan IDs, {n_generic} with non-integer coefficients")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit("usage: python3 fetch_kegg_reactions.py <enzyme_list.txt> <out_dir>")
    main(sys.argv[1], sys.argv[2])