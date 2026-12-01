"""Download KEGG reference-reaction KGML (rnXXXXX) for Metabolism pathways and
extract reaction reversibility and substrate -> product direction.

Usage (Python >= 3.9, standard library only):
    python3 fetch_kegg_kgml.py <out_dir> [--include-global]

By default the 'Global and overview maps' (011xx/012xx) and 'Chemical
structure transformation maps' (010xx) are skipped: they re-draw reactions
already in the specific maps. Use --include-global to keep them.

Writes (all under <out_dir>):
    raw/br08901.txt              KEGG pathway hierarchy (source of the Metabolism list)
    raw/kgml/rnXXXXX.xml         one KGML file per pathway
    raw/KGML_DOWNLOAD_DATE.txt
    metabolism_pathways.tsv      map, category, name, kgml_status
    kgml_reactions.tsv           one row per (map, reaction): type, substrates, products
    reaction_direction.tsv       one row per reaction, summarised across maps:
                                 n_maps, n_reversible, n_irreversible,
                                 irreversible orientations seen, conflict flag

Re-running skips files already on disk.
"""
import argparse
import time
import urllib.error
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

API = "https://rest.kegg.jp"
PAUSE_S = 0.5
SKIP_BY_DEFAULT = {"Global and overview maps", "Chemical structure transformation maps"}


def fetch(url, retries=3):
    """Return text, or None on 404 (map has no reference-reaction KGML)."""
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                return r.read().decode()
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None
            if attempt == retries - 1:
                raise
        except Exception:
            if attempt == retries - 1:
                raise
        time.sleep(5 * (attempt + 1))


def metabolism_maps(br_text, include_global):
    """Parse br08901: A = top class, B = category, C = 'NNNNN  Name'."""
    maps, top, cat = [], None, None
    for line in br_text.splitlines():
        if line.startswith("A"):
            top = line[1:].strip()
        elif line.startswith("B"):
            cat = line[1:].strip()
        elif line.startswith("C") and top == "Metabolism":
            num, _, name = line[1:].strip().partition("  ")
            if include_global or cat not in SKIP_BY_DEFAULT:
                maps.append((num.strip(), cat, name.strip()))
    return maps


def ids(elem_list):
    """KGML names look like 'cpd:C00024' or 'cpd:C00031 gl:G10505'."""
    out = []
    for e in elem_list:
        for tok in e.get("name", "").split():
            out.append(tok.split(":", 1)[-1])
    return sorted(set(out))


def main(out_dir, include_global):
    d = Path(out_dir)
    kdir = d / "raw/kgml"
    kdir.mkdir(parents=True, exist_ok=True)

    br = d / "raw/br08901.txt"
    if not (br.exists() and br.stat().st_size > 0):
        br.write_text(fetch(f"{API}/get/br:br08901"))
    stamp = d / "raw/KGML_DOWNLOAD_DATE.txt"
    if not stamp.exists():
        stamp.write_text(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()) + "\n")

    maps = metabolism_maps(br.read_text(), include_global)

    status = {}
    for num, _, _ in maps:
        path, missing = kdir / f"rn{num}.xml", kdir / f"rn{num}.404"
        if path.exists() and path.stat().st_size > 0:
            status[num] = "ok"
            continue
        if missing.exists():
            status[num] = "no_kgml"
            continue
        txt = fetch(f"{API}/get/rn{num}/kgml")
        if txt is None or not txt.strip():
            missing.write_text("")
            status[num] = "no_kgml"
        else:
            path.write_text(txt)
            status[num] = "ok"
        time.sleep(PAUSE_S)

    with open(d / "metabolism_pathways.tsv", "w") as f:
        f.write("map\tcategory\tname\tkgml_status\n")
        for num, cat, name in maps:
            f.write(f"map{num}\t{cat}\t{name}\t{status[num]}\n")

    rows, per_rxn = [], {}
    n_parse_err = 0
    for num, _, _ in maps:
        if status[num] != "ok":
            continue
        try:
            root = ET.parse(kdir / f"rn{num}.xml").getroot()
        except ET.ParseError:
            n_parse_err += 1
            continue
        for rx in root.iter("reaction"):
            rtype = rx.get("type", "")
            subs = ids(rx.findall("substrate"))
            prods = ids(rx.findall("product"))
            # one KGML element can carry several reactions: 'rn:R00431 rn:R00726'
            for tok in rx.get("name", "").split():
                rid = tok.split(":", 1)[-1]
                rows.append((f"map{num}", rid, rtype, subs, prods))
                per_rxn.setdefault(rid, []).append((num, rtype, subs, prods))

    with open(d / "kgml_reactions.tsv", "w") as f:
        f.write("map\treaction\ttype\tsubstrates\tproducts\n")
        for m, rid, rtype, subs, prods in rows:
            f.write(f"{m}\t{rid}\t{rtype}\t{';'.join(subs)}\t{';'.join(prods)}\n")

    n_conflict = 0
    with open(d / "reaction_direction.tsv", "w") as f:
        f.write("reaction\tn_maps\tn_reversible\tn_irreversible\t"
                "irreversible_orientations\ttype_conflict\torientation_conflict\n")
        for rid in sorted(per_rxn):
            obs = per_rxn[rid]
            n_rev = sum(t == "reversible" for _, t, _, _ in obs)
            n_irr = sum(t == "irreversible" for _, t, _, _ in obs)
            orients = sorted({f"{';'.join(s)}>{';'.join(p)}"
                              for _, t, s, p in obs if t == "irreversible"})
            type_conf = int(n_rev > 0 and n_irr > 0)
            # same reaction drawn irreversible in opposite directions on different maps
            pairs = {(frozenset(s), frozenset(p))
                     for _, t, s, p in obs if t == "irreversible"}
            orient_conf = int(any((p, s) in pairs for s, p in pairs))
            n_conflict += type_conf or orient_conf
            f.write(f"{rid}\t{len({m for m, *_ in obs})}\t{n_rev}\t{n_irr}\t"
                    f"{'|'.join(orients)}\t{type_conf}\t{orient_conf}\n")

    n_ok = sum(s == "ok" for s in status.values())
    print(f"OK {len(maps)} Metabolism maps ({n_ok} with KGML, "
          f"{len(maps) - n_ok} without, {n_parse_err} unparseable); "
          f"{len(per_rxn)} reactions, {n_conflict} with direction conflicts across maps")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("out_dir")
    ap.add_argument("--include-global", action="store_true",
                    help="also download global/overview and chemical-structure maps")
    a = ap.parse_args()
    main(a.out_dir, a.include_global)