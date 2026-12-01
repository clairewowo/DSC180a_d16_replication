# PRMT Step 5: building the EC × metabolite matrix M

This documents how the environmental metabolomic matrix **M** for PRMT
(Predicted Relative Metabolic Turnover) was built from KEGG: the sources,
the steps, the directory layout, every decision, and what has and has not
been verified.

## 1. Sources

| What | Reference |
|---|---|
| Paper being replicated | Larsen PE, Scott N, Post AF, Field D, Knight R, Hamada Y, Gilbert JA. *Satellite remote sensing data can be used to model marine microbial metabolite turnover.* ISME J 2015; 9:166–179. doi:10.1038/ismej.2014.107 (PMC4274419) |
| Original PRMT method | Larsen PE, Collart FR, Field D, et al. *Predicted Relative Metabolomic Turnover (PRMT): determining metabolic turnover from a coastal marine metagenomic dataset.* Microb Inform Exp 2011; 1:4. doi:10.1186/2042-5783-1-4 (PMC3348665) |
| Database | KEGG REST API, `https://rest.kegg.jp` (academic use). Release info and download dates are saved in `raw/` (see §3). |

### What the method papers specify (read from the full texts and Figure 1 of the 2011 paper)

- **Enzyme counts:** `EAC_i = log2(N_seq,i)`, then quantile-normalised across samples (nEAC).
- **PRMT:** `c_(x,y) = M (g_x − g_y)`. Here `g` is the nEAC vector and `M` is metabolites × ECs (m × n). The 2015 paper describes M the other way round, as EC × metabolites.
- **Signs:** product = +1, substrate = −1, stoichiometry ignored. Each EC's column is the sum over its reactions (2011 Fig. 1C).
- **Normalisation is per metabolite:** within each metabolite row, inputs sum to +1 and outputs to −1 (2011 Fig. 1D). *This differs from the course instruction "normalise per EC".*
- **Reversible reactions** are included in both directions, so they cancel to 0.
- **Excluded:** water, nucleotide di/triphosphates and "all ubiquitous cofactors". The exact list is **not given** in the paper.
- **Reactions** come only from KEGG "Metabolism" pathways; the 2011 paper used 156 pathways, listed in its Table S1, which we have not seen.
- **Score interpretation:** positive = relatively greater consumption; negative = relatively greater accumulation. The scores do not predict net production.
- **The 2015 supplementary material does not appear to include M.** The main text lists E (Table 1), the genomes used (Table 2), the 1,042 overlapping enzymes (Table 3), the PRMT scores (Table 4), and the 30 enzymes contributing to CO₂ (Supp. Fig. 2). The supplementary files themselves were not opened.

## 2. Steps taken

1. **Looked at the five KEGG files first provided** (`list_reaction`, `link_reaction_compound`, `list_enzyme`, `list_compound`, `link_ec_reaction`). They have two gaps. `link_reaction_compound` has no substrate/product side. `list_reaction` gives equations with compound **names**, not IDs. And neither has direction, reversibility or pathways (see §6).
2. **Read the method** in both papers. The 2011 equations exist only as images, so they were read from the images on PMC.
3. **Downloaded reaction equations with C-numbers** for the enzyme list (`kegg_download.py`).
4. **Downloaded the KEGG map files (KGML)** for the Metabolism pathways to get reversibility and substrate → product direction (`kgml.py`).
5. **Built M** (`build_M.py`). It runs a self-test that reproduces 2011 Fig. 1 C and D first.
6. **Computed PRMT scores** in a notebook: `log2(E / mean(E)) @ M.T` on the ECs that E and M share (see §5).
7. **Downloaded name lookups** for compound (C) and glycan (G) IDs.

### Enzyme list (input)

`enzyme_list.txt` has **1,715 ECs**, the same number the 2015 paper reports. The counts below come from the KEGG files downloaded on 2026-11-30 during development; the server run may differ slightly (see `ec_status.tsv`).

| Group | n |
|---|---|
| Incomplete ECs (e.g. `1.1.1.-`): cannot map to reactions | 147 |
| Complete ECs with ≥1 reaction linked directly | 1,343 (→ 2,877 reactions) |
| Complete ECs with no direct link: looked up individually (renumbered, deleted, or no reaction) | 225 |

## 3. Directory

The scripts were run in one folder on the server.

```
.
├── enzyme_list.txt            input: 1,715 ECs, one per line
├── kegg_download.py           step 3 (developed as fetch_kegg_reactions.py)
├── kgml.py                    step 4 (developed as fetch_kegg_kgml.py)
├── build_M.py                 step 5
│
├── ec_status.tsv              per input EC: ok / transferred / incomplete_ec / deleted /
│                              no_reaction_in_kegg / not_in_kegg; transferred_to; n_reactions
├── ec_reaction.tsv            EC → reaction pairs (ec_input, ec_kegg after renumbering, reaction)
├── reaction_equations.tsv     per reaction: KEGG equation with C/G numbers, parsed left/right
│                              sides (coef:ID), has_glycan, has_generic_coef, parse_problem
├── metabolism_pathways.tsv    Metabolism maps used, their category and whether KGML exists
├── kgml_reactions.tsv         per (map, reaction): reversible/irreversible, KGML substrates, products
├── reaction_direction.tsv     per reaction across maps: n_maps, n_reversible, n_irreversible,
│                              irreversible orientations, type_conflict, orientation_conflict
│
├── M.csv                      M, normalised: compounds (rows) × ECs (columns) ← used for PRMT
├── M_raw.csv                  same shape, summed signs before normalisation (≈ 2011 Fig. 1C)
├── M_long.csv                 non-zero entries only: compound, name, ec, raw, normalised
├── excluded_compounds.csv     the exclusion list actually used
├── reaction_log.csv           every (EC, reaction): used / zero / dropped and why
├── build_summary.csv          counts kept/dropped at every step (for the methods table)
│
├── list_compound.tsv          (optional) KEGG compound names, C-numbers
├── list_glycan.tsv            KEGG glycan names, G-numbers
├── glycan_names.csv           same, as CSV: id, name (first name), all_names
│
└── raw/                       untouched KEGG downloads (do not edit; keep for provenance)
    ├── DOWNLOAD_DATE.txt, KGML_DOWNLOAD_DATE.txt
    ├── info_reaction.txt, info_enzyme.txt       KEGG release info
    ├── link_enzyme_reaction.tsv                 all EC → reaction links
    ├── link_reaction_pathway.tsv                all reaction → map links (reference / cross-check)
    ├── br08901.txt                              KEGG pathway hierarchy (source of the Metabolism list)
    ├── reaction/  reaction_*.txt                 full KEGG REACTION entries, 10 per file
    ├── enzyme/    enzyme_*.txt                   KEGG ENZYME entries for ECs with no direct link
    └── kgml/      rnXXXXX.xml (or .404)          one KGML file per Metabolism map
```

Both download scripts skip files that already exist, so an interrupted run can be resumed by running the same command again.

**Commands**

```bash
python3 kegg_download.py enzyme_list.txt .
python3 kgml.py .
python3 build_M.py --compound-names list_compound.tsv
```

## 4. Decisions

### Following the paper

| # | Decision | Why |
|---|---|---|
| D1 | Substrate −1, product +1; ignore stoichiometric coefficients | 2011 Fig. 1C; "stoichiometry … not considered" |
| D2 | Sum signs over all of an EC's reactions | 2011 Fig. 1C |
| D3 | **Normalise per metabolite**: within each row, positives → sum +1, negatives → sum −1 | 2011 Fig. 1D. *Differs from the course step's "normalise per EC".* |
| D4 | Reversible reactions contribute 0 | Paper includes both directions, which cancel |
| D5 | Only reactions on KEGG **Metabolism** maps | 2011 Methods |
| D6 | Skip "Global and overview maps" (011xx/012xx) and "Chemical structure transformation maps" (010xx) | They re-draw reactions from the specific maps. Leaves **172** maps (paper: 156; KEGG has changed). `kgml.py --include-global` keeps all 194. |
| D7 | Renumbered ECs are followed to the new EC's reactions; columns keep the **original** EC label | So M lines up with the abundance table |
| D8 | Incomplete ECs (`x.x.x.-`) are excluded | No reactions in KEGG |

### Our choices (the paper does not specify these)

| # | Decision | Alternatives considered |
|---|---|---|
| D9 | **Compounds come from the KEGG equation**, minus our own exclusion list | Take only KGML "main" compounds, which drops most cofactors automatically, but the selection is KEGG's and undocumented, and CO₂ may be dropped |
| D10 | **Direction comes from KGML.** Find KGML's substrate in the equation: on the left, keep as written; on the right, flip. | Use left/right as written (arbitrary). Example: R00229 is written acetate → acetyl-CoA, but KGML has acetyl-CoA → acetate |
| D11 | **Reversible if any map says reversible, or the irreversible maps disagree on direction.** Irreversible only if every map agrees. An irreversible reaction whose KGML compounds cannot be found in the equation is also treated as reversible. | Majority vote across maps; prefer one map |
| D12 | **Glycan G-numbers kept as their own rows** | Drop them; map G → C. Consequence: a molecule with both IDs (trehalose: C01083 and G00293) can appear as two rows. In the 7-EC test the only glycan reaction (R06103) was not on any Metabolism map, so this had no effect there. |
| D13 | **Zeros in E: `log2(x + 1)`**, with a sensitivity analysis on ECs present in every sample | Keep only ECs present in all samples; floor value. *Caveat: +1 is only sensible for counts. For relative abundances use a much smaller pseudocount or filter.* |
| D14 | Exclusion list: 33 compounds (below). **AMP and CO₂ kept**: the paper excludes only di/triphosphates, and CO₂ is a target metabolite in the 2015 paper. | Any other list must be reported |

**Excluded compounds (D14).** All IDs were checked against KEGG `list/compound` on 2026-11-30.

| Group | IDs |
|---|---|
| Water | C00001 H2O |
| Nucleoside triphosphates / diphosphates | C00002 ATP, C00008 ADP, C00044 GTP, C00035 GDP, C00063 CTP, C00112 CDP, C00075 UTP, C00015 UDP, C00081 ITP, C00104 IDP, C00131 dATP, C00206 dADP, C00286 dGTP, C00361 dGDP, C00458 dCTP, C00705 dCDP, C00459 dTTP, C00363 dTDP, C00460 dUTP, C01346 dUDP |
| Redox cofactors | C00003 NAD+, C00004 NADH, C00006 NADP+, C00005 NADPH, C00016 FAD, C01352 FADH2, C00061 FMN, C01847 reduced FMN |
| Other | C00010 CoA, C00080 H+, C00009 orthophosphate, C00013 diphosphate |

## 5. PRMT scores (notebook)

```
g    = log2(E[shared] / E[shared].mean(axis=0))    # dates × ECs
PRMT = g @ M[shared].T                             # dates × compounds
```

- `shared` = ECs present in both E and M, in M's column order. ECs only in E are ignored. ECs only in M are skipped, which is the same as assuming no change.
- Compounds with no non-zero entry among the shared ECs are dropped, so a score of 0 is never mistaken for "no change".
- **This simplifies the paper's procedure.** The reference here is the arithmetic mean across dates and there is no quantile normalisation. The 2011 paper quantile-normalises log2 counts and uses the mean of the logged values as the reference. Report this.
- Names: C-numbers from `list_compound.tsv`, G-numbers from `glycan_names.csv` (first name). Columns are labelled "ID name" because names are not unique.

## 6. Why the original five files were not enough

They can give an "as-written" M: equation sides by name, matched to IDs through `link_reaction_compound` + `list_compound`. They cannot give:

- direction or reversibility, since every equation is written `<=>`;
- the Metabolism-pathway filter;
- reactions for renumbered ECs;
- glycan IDs (`link_reaction_compound` has C-numbers only; e.g. trehalose G00293 in R06103 is missing).

Name-to-ID matching was never tested.

## 7. Verification

**Done**
- `build_M.py` self-test: reproduces 2011 Fig. 1 panel C exactly and panel D within 0.01 (the figure prints 2/3 as 0.66). It runs before every build.
- End-to-end run of all three scripts on 7 ECs (1.1.1.-, 3.2.1.28, 6.2.1.13, 2.7.1.1, 4.1.2.13, 3.6.3.14, 1.1.1.1):
  - Trehalase (3.2.1.28) gives trehalose −1 and glucose +1; hexokinase (2.7.1.1) gives glucose −1.
  - 3.6.3.14 → 7.1.2.2 was followed. Its only reaction (R00086: ATP + H₂O → ADP + phosphate) is entirely excluded compounds, so the EC drops out.
  - 6.2.1.13 drops out because both of its reactions are reversible.
  - 22 of 50 (EC, reaction) pairs were dropped as "not on a Metabolism map". None of them is linked to a Metabolism map in KEGG's full `link/pathway/reaction` either, so the drop is genuine.
- KGML parsing checked on real files: R00229 is irreversible C00024 → C00033; multi-reaction entries (`rn:R00431 rn:R00726`) are split; missing maps (HTTP 404) are recorded.

**Not done / to do**
- [ ] Full 1,715-EC run checked: read `build_summary.csv`.
- [ ] Breakdown of why ECs are missing from M (diagnostic snippet given in chat; uses `reaction_log.csv` + `ec_status.tsv`).
- [ ] Notebook PRMT code has not been tested; check one compound by hand.
- [ ] Compare the CO₂ row of M (C00011 in `M_long.csv`) with the 30 enzymes in 2015 Supp. Fig. 2.
- [ ] Compare scores with 2015 Supp. Table 4, if obtainable.
- [ ] Sensitivity analyses: majority-vote reversibility (D11); only ECs present in every sample (D13).

## 8. Known limitations

- **KEGG has changed since 2011/2014.** Map count (172 vs 156), reactions and EC numbers differ, so expect a similar, not identical, M. The 2015 paper reports 1,715 ECs and 2,893 metabolites.
- **9 of 172 maps have no reference-reaction KGML.** These are map00190 (oxidative phosphorylation), 00195 (photosynthesis), 00196 (photosynthesis – antenna proteins), 00121, 00533, 00511, 00542, 00543 and 01052. Reactions only on those maps get no direction and are dropped. Photosynthesis is relevant for marine samples.
- **214 reactions have direction conflicts across maps** (full KGML set). Under D11 they count as reversible (0).
- **Losing ECs is expected.** They drop out through incomplete/deleted ECs, reactions on no Metabolism map, all-reversible reactions (the 2011 paper notes ~70% of its reactions were reversible), or all-excluded compounds.
- **The exclusion list is our choice** (D14); the paper does not give one.
- **Score interpretation** (positive = consumption) is the authors' definition. It does not follow directly from the algebra and does not predict net production.

## 9. Corrections made during development

- Kept on record for transparency.
- An early explanation described R00229 as producing AMP + diphosphate. From the IDs (C00008, C00009), it produces **ADP + orthophosphate**.
- `kegg_download.py` initially read KEGG enzyme entries (`ENTRY  EC 3.6.3.14`) as ID "EC". This would have marked every renumbered EC as `not_in_kegg`. It was fixed before the server run.
- One explanation of the 7-EC test garbled which ECs dropped out. The correct ones are 6.2.1.13 and 3.6.3.14 (§7); 1.1.1.1 was kept.
