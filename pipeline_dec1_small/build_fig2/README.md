# Replicating Larsen et al. 2015 (ISME J): predicted community, metagenome and PRMT maps for the Western English Channel

This pipeline reproduces the paper's map figure (predicted gene copies of cyanase, CO dehydrogenase and
malate dehydrogenase, plus PRMT-CO2, for four weeks of 2008) with substitute inputs:

| Paper | This replication |
|---|---|
| Eureqa symbolic regression | PySR (operators + - * /, max size 15, L2 loss) |
| 13 model/satellite variables | 8 Copernicus NW-Shelf reanalysis variables (MO2, MNT, MPO, MCH, MKD, MTM, MSL, MLD) |
| 24 training samples | 72 monthly V6 samples at station L4, 2003-2008 |

Exact numbers are not expected to match the paper; the aim is the same seasonal and spatial patterns, with honest validation.

## Pipeline overview

```
Copernicus .nc ──> L4 predictor table ──> MAP equations (PySR) ──> predicted community at L4 (24 Orders)
                                                                         │ x S1 (EC copies per Order)
                                                                         v
                 KEGG reactions ──> M (EC x metabolite)              predicted metagenome at L4 ──> PRMT at L4
                                          │
Grid:  Copernicus .nc ──> grid inputs ──> MAP ──> grid metagenome ──> grid PRMT ──> Figure 2
                                                                            │
                                               paper's S4 PRMT ──> comparison (seasonal + spatial)
```

## Repository layout

```
copernicus_data/        step 1-2   download Copernicus fields, build the L4 predictor table
final_map_training/     step 3-5   train MAP, cross-validate, predict the L4 community
get_EC/                 step 6     predicted metagenome at L4 (also holds S1)
get_M/                  step 7     EC x metabolite matrix M (also holds the KEGG files)
PRMT/                   step 8     PRMT at L4
build_fig2/             step 9-13  grid inputs, grid community, grid metagenome, grid PRMT, Figure 2
build_fig2/validate_grid/  step 14 comparison of our grid PRMT-CO2 with the paper's (S4)
```

Files marked **(not in repo)** are larger than GitHub allows and are listed in `.gitignore`; rerun the step shown to
regenerate them.

## Environment

```bash
conda activate copernicus                                    # python, pandas, numpy, xarray, matplotlib, pysr
export JULIA_DEPOT_PATH="$HOME/.julia:/opt/julia"            # needed before any PySR run (steps 3-4)
```

Inputs not produced by this pipeline (included in the repo):
- `final_map_training/V6_24orders_by_date_relabund_test2.tsv`: V6 relative abundances of the 24 MAP Orders, 72 dates (2003-2008)
- `get_EC/S1_EC_by_24Orders_matrix.txt`: the paper's Supplementary Table S1 (EC copies per genome of each Order)
- `get_M/04_KEGG_reaction_maps/`: KEGG `list_compound.tsv`, `list_reaction.tsv`, `link_reaction_compound.tsv`,
  `link_ec_reaction.tsv` (and `list_enzyme.tsv`, not used by the scripts)

Input not in the repo (too large): the paper's Supplementary S4 PRMT scores, four files
`MAR_PRMTscores.txt`, `JUN_PRMTscores.txt`, `AUG_PRMTscores.txt` (holds 2008-09-22), `DEC_PRMTscores.txt`
(5,904 grid cells x 2,893 metabolites each, ~190 MB), used only in step 14.

How to get them:
1. Download the supplementary information of Larsen et al. 2015, ISME J 9:166-179,
   doi:10.1038/ismej.2014.107. It is available from the article's page on the journal site (Supplementary
   information section) and from the open-access copy in the WHOI repository, https://hdl.handle.net/1912/7223
   (the item's files include the article, figure legends, Figures S1-S3 and the supplementary data archives).
   S4 (all PRMT scores) is the zip archive of PRMT score grids, (ismej2014107x8.zip).
2. Unzip it outside the repo, e.g. next to it:
   ```bash
   mkdir -p S4_extracted && unzip <S4 zip file> -d S4_extracted
   ls S4_extracted/S4-AllPRMTscores     # MAR_PRMTscores.txt  JUN_PRMTscores.txt  AUG_PRMTscores.txt  DEC_PRMTscores.txt
   ```
3. Pass that folder to step 14 with `--s4-dir`. Each file has one header row (metabolite names, with `( ) [ ]`
   written as `_LPR_ _RPR_ _LBK_ _RBK_`) and one row per grid cell, labelled like
   `2008-03-17T12:00:00.000Z,50.25,-4.21` (date, latitude, longitude).

All commands below start from the repository root.

---

## 1. Download Copernicus data (`copernicus_data/`)

```bash
cd copernicus_data
bash fetch_copernicus_nws_wec-newtimes.sh     # needs a Copernicus Marine account (copernicusmarine login)
```
Downloads daily 2003-2008 NW-Shelf reanalysis fields (products NWSHELF_MULTIYEAR_BGC_004_011 and _PHY_) for the
Western English Channel box (48.5-50.7 N, 7.6-1.6 W) into `copernicus_output_03-08/`: 16 `NWS_*_daily_WEC.nc`
files **(not in repo)**. The light-attenuation variable is called `attn`.

## 2. L4 predictor table (`copernicus_data/`)

```bash
cd copernicus_data
python3 build_copernicus_features_updated.py --indir copernicus_output_03-08 \
    --abundance-table ../final_map_training/V6_24orders_by_date_relabund_test2.tsv \
    --out L4_matched_copernicus_V6_by_sampling_date_test2.tsv
```
For every V6 sampling date: mean over depth (0, 3, 10 m) of the 4 ocean cells nearest L4, averaged over +/-3 days.
The same table is copied into `final_map_training/` for steps 3-4.

## 3. Train MAP (`final_map_training/`)

```bash
cd final_map_training
python3 train_map_pysr_v6_two_tables.py --abundance V6_24orders_by_date_relabund_test2.tsv \
    --env L4_matched_copernicus_V6_by_sampling_date_test2.tsv --vars 8vars --maxsize 15 --seed 0 \
    --auto-exclude 15 --outdir MAP_V6_8vars_max15_auto15
```
- Stage 1 (non-ANN): one equation per Order from the 8 predictors.
- Stage 2 (MAP): the other Orders are also allowed as inputs; dependency cycles are reverted to stage 1.
- `--auto-exclude 15` leaves out of fitting the 4 dates where a minor Order exceeds 15% (2003-06-09, 2003-08-04,
  2007-03-26, 2008-10-27). Without it, three Orders' equations fit single outliers through division poles.

Outputs in `MAP_V6_8vars_max15_auto15/`: `MAP_equations_retrained_PySR.tsv`, `training_table_by_date.tsv`,
`order_ranges_fit_dates.tsv`, `fit_details.json`.

## 4. Cross-validate MAP (`final_map_training/`)

```bash
cd final_map_training
python3 cv_map.py --abundance V6_24orders_by_date_relabund_test2.tsv \
    --env L4_matched_copernicus_V6_by_sampling_date_test2.tsv --vars 8vars --maxsize 15 --seed 0 \
    --auto-exclude 15 --clip --outdir CV_8vars_max15_auto15
```
Leave-one-year-out: the whole training procedure is repeated on 5 years and scored on the held-out year (parents
predicted, never observed). Evaluation only; nothing here feeds later steps.

Result (`CV_8vars_max15_auto15/cv_summary.txt`), weighted Bray-Curtis similarity on held-out dates:
**MAP 78.4, non-ANN 79.0, mean-community baseline 73.3** (paper: ~74 with model/satellite inputs).
Skill comes mainly from Rickettsiales, Rhodobacterales, Flavobacteriales, Oceanospirillales, Rhodospirillales and
Desulfobacterales; most minor Orders are predicted as roughly constant.

## 5. Predicted community at L4 (`final_map_training/`)

```bash
cd final_map_training
python3 apply_map.py MAP_V6_8vars_max15_auto15/MAP_equations_retrained_PySR.tsv \
    MAP_V6_8vars_max15_auto15/training_table_by_date.tsv APPLY_MAP_PREDICTIONS_FINAL/pred_final.tsv \
    --model map --clip-ranges MAP_V6_8vars_max15_auto15/order_ranges_fit_dates.tsv
```
`pred_final.tsv`: 72 dates x 24 Orders (rows sum to 100), plus `pred_final_scores.tsv` and `pred_final_order_r.tsv`
(in-sample; the honest score is step 4). `--clip-ranges` keeps each Order inside the range it had on the fitted dates.

## 6. Predicted metagenome at L4 (`get_EC/`)

`EC_by_taxa.ipynb`: predicted Orders x S1, i.e. `EC[date, ec] = sum over Orders (abundance x copies per genome)`.
Input `../final_map_training/APPLY_MAP_PREDICTIONS_FINAL/pred_final.tsv` and `S1_EC_by_24Orders_matrix.txt`;
output `enzyme_count_matrix_MAPfinal.csv` (72 dates x ECs).

## 7. Build M (`get_M/`)

```bash
cd get_M
python3 build_M_v2.py --kegg-dir 04_KEGG_reaction_maps \
    --s1 ../get_EC/S1_EC_by_24Orders_matrix.txt --outdir M_matrix_counts_v2
```
For each S1 EC, its KEGG reactions are read from the reaction equations: substrate +1, product -1, summed over the
EC's reactions (raw counts; a compound on both sides cancels). EC 1.2.99.2 (CO dehydrogenase, an old EC number with
no reactions in current KEGG) takes the reactions of 1.2.5.3 and 1.2.7.4 (`--ec-alias`, on by default).

Outputs in `M_matrix_counts_v2/`: `M.tsv` (ECs x compounds), `compounds.tsv` (ID, name, number of ECs),
`ec_report.tsv` (status of every EC).

## 8. PRMT at L4 (`PRMT/`)

```bash
cd PRMT
python3 compute_prmt.py --ec ../get_EC/enzyme_count_matrix_MAPfinal.csv \
    --M ../get_M/M_matrix_counts_v2/M.tsv --compounds ../get_M/M_matrix_counts_v2/compounds.tsv \
    --outdir PRMT_L4_MAPfinal_v2
```
Paper Eq. 7: the EC table is quantile-normalised, log2-transformed, the mean over all dates is subtracted, and the
result is multiplied by M. Output `PRMT_L4_MAPfinal_v2/prmt_by_date.tsv` (dates x metabolites).

**Positive = relative capacity to consume the metabolite; negative = relative capacity to produce / accumulate it.**
At L4, PRMT-CO2 is negative in spring (March-May) and positive in autumn and winter (September-December).

## 9. Grid inputs (`build_fig2/build_inputs/`)

```bash
cd build_fig2/build_inputs
python3 build_grid_inputs.py --indir ../../copernicus_data/copernicus_output_03-08 \
    --train-table ../../final_map_training/L4_matched_copernicus_V6_by_sampling_date_test2.tsv \
    --out grid_inputs_2008.tsv
```
Same predictor definitions as step 2, but every ocean cell gets its own value, for the paper's weeks 2008-03-17,
06-23, 09-22 and 12-08 (+/-3 days): 1,646 ocean cells x 4 weeks = 6,584 rows.
Checks printed: the 4 cells nearest L4 reproduce the training table to 0.0%; only 14-25% of cells have all 8
predictors inside the L4 training range (offshore cells are an extrapolation; column `n_vars_outside`).

## 10. Predicted community on the grid (`build_fig2/`)

```bash
cd build_fig2
python3 ../final_map_training/apply_map.py \
    ../final_map_training/MAP_V6_8vars_max15_auto15/MAP_equations_retrained_PySR.tsv \
    build_inputs/grid_inputs_2008.tsv grid_pred_orders.tsv --model map \
    --clip-ranges ../final_map_training/MAP_V6_8vars_max15_auto15/order_ranges_fit_dates.tsv
```
`grid_pred_orders.tsv`: 6,584 cell-weeks x 24 Orders. About 24-29% of the predictions for the dominant Orders are
clipped to their training range. ("Nothing to score" is expected: there are no observations on the grid.)

## 11. Predicted metagenome on the grid (`build_fig2/`)

`build_grid_ec.ipynb`: `grid_pred_orders.tsv / 100` x `../get_EC/S1_EC_by_24Orders_matrix.txt` -> `grid_ec.csv`
**(not in repo)**. Dividing by 100 gives gene copies per genome (about 0-1) for the gene maps; it does not affect PRMT.

## 12. PRMT on the grid (`build_fig2/`)

```bash
cd build_fig2
python3 ../PRMT/compute_prmt.py --ec grid_ec.csv --M ../get_M/M_matrix_counts_v2/M.tsv \
    --compounds ../get_M/M_matrix_counts_v2/compounds.tsv --outdir PRMT_grid_2008
```
Same method as step 8; the reference is now the mean over all cells and weeks. Output
`PRMT_grid_2008/prmt_by_date.tsv` **(not in repo)**: rows are cell-weeks (`<date>_<lat>_<lon>`), columns metabolites.

## 13. Figure 2 (`build_fig2/output/`)

```bash
cd build_fig2/output
python3 make_figure2.py --inputs ../build_inputs/grid_inputs_2008.tsv --ec ../grid_ec.csv \
    --prmt ../PRMT_grid_2008/prmt_by_date.tsv --mark-l4 --out figure2_replication
```
Output `figure2_replication.png` / `.pdf`. Columns: March, June, September, December 2008. Rows: cyanase
(EC 4.2.1.104), CO dehydrogenase (1.2.99.2), malate dehydrogenase (1.1.1.37), PRMT-CO2 (red = consuming,
blue = accumulating). Land is black; the star is L4.
Options: `--gene-scale shared` (one colour bar for the genes, as in the paper), `--outline` and `--support-row`
(show where predictors are outside the L4 training range), `--compound NAME` (map another metabolite).

## 14. Compare with the paper's PRMT (`build_fig2/validate_grid/`)

```bash
cd build_fig2/validate_grid
python3 validate_grid_s4.py --prmt ../PRMT_grid_2008/prmt_by_date.tsv \
    --inputs ../build_inputs/grid_inputs_2008.tsv \
    --s4-dir <folder with the four S4 files> --cache-dir validation_S4/s4_cache --outdir validation_S4
```
The first run reads the four S4 files (slow) and caches them in `validation_S4/s4_cache/` **(not in repo)**; later
runs reuse the cache and do not need `--s4-dir`.

What it does:
1. Pairs each S4 file with our week by date (the "AUG" file is 2008-09-22).
2. Puts S4 on our grid: S4 is stored on a 0.05 deg grid of points, so every S4 point is assigned to the Copernicus
   cell containing it and the points in each cell are averaged (median 2 per cell); land on either side is dropped.
   All 6,584 of our cell-weeks are covered.
3. Re-references both sides the same way (PRMT-CO2 minus its mean over the shared cell-weeks), because the two
   use different references and scales (ours is ~100x larger).
4. Tests:
   - **T2, seasonal (box mean per week):** is the average over the box positive or negative in the same weeks?
   - **T1, seasonal change:** between each pair of weeks, does the box shift the same way (mean change, % of cells
     with the same sign), and does the spatial pattern of the change agree (Spearman across cells)?
   - **T3, spatial pattern within each week:** Spearman across cells and % of cells with the same sign.
   - T1 and T3 are repeated on the cells with all 8 predictors inside the L4 training range.
   - **Baseline:** Spearman of each predictor with PRMT-CO2 within each week, for S4 and for ours: does the paper's
     spatial pattern follow any of our inputs?

   Spearman = correlation of the ranks of the cells on the two sides (+1 same order, 0 unrelated, -1 reversed); it
   ignores scale and any shift shared by every cell. No p-values are reported (neighbouring cells are not
   independent, and there are only 4 weeks).

Outputs in `validation_S4/`:
- `maps_compare.png`: our PRMT-CO2 (top row, Copernicus inputs) above the paper's (bottom row, S4 regridded), one
  column per week, each side z-scored so both share one blue (accumulating) to red (consuming) scale
- `metrics.tsv`: every test as a table; `summary.txt`: the same, readable, with the week pairing and coverage

Results (PRMT-CO2):
- **Seasonal trend matches:** both show relative accumulation in March and consumption in September and December
  (T2: same sign in 3 of 4 weeks; June differs, ours accumulating, the paper about neutral), and the box-wide
  shift from March to December has the same sign in 95% of cells (T1). Only 4 weeks: suggestive, not conclusive.
- **Spatial pattern does not match:** within-week Spearman -0.20 to +0.05 (T3), no better in the cells inside the L4
  training range.
- **Baseline:** the paper's PRMT-CO2 is unrelated to all 8 of our predictors (|rho| <= 0.11), so its spatial
  structure comes from inputs we do not have (its own model/satellite fields). Ours follows chlorophyll
  (rho = -0.75) and mixed-layer depth (rho = +0.73): lower (accumulating) in productive, shallow-mixed coastal water,
  higher (consuming) in deeply mixed offshore water.

---

## Known limitations

- MAP is trained at one coastal station; most of the map lies outside its training conditions (step 9), and
  predictions there are clipped (step 10).
- Gene copies are per genome (about 0-1); the paper's 0-9 scale uses an unstated normalisation. Compare patterns, not values.
- PRMT is relative genetic potential (gene copies), not measured enzyme activity or metabolite concentration; its
  sign follows KEGG's reaction direction.
- PRMT magnitudes differ from the paper's S4 values (different reference and M weighting); the comparison in
  step 14 therefore uses ranks, signs and re-referenced values only.
- Our predictions reproduce the paper's seasonal direction of PRMT-CO2 but not its spatial pattern within weeks,
  most likely because the environmental inputs were substituted (step 14).

## Not in the repository

Regenerate with the step shown:

| File | Step |
|---|---|
| `copernicus_data/copernicus_output_03-08/*.nc` | 1 |
| `build_fig2/grid_ec.csv` | 11 |
| `build_fig2/PRMT_grid_2008/` | 12 |
| `build_fig2/validate_grid/validation_S4/s4_cache/` | 14 (needs the S4 files) |
| the paper's S4 files (`*_PRMTscores.txt`) | paper supplementary material |