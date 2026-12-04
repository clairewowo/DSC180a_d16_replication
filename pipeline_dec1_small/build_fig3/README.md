# Building figure 3

Figure 3 is a time series of PRMT scores of selected metabolites from 2007 to 2010. Here is the final result: 

![Results](fig3.png)


## Overview
This builds on the pipeline from figure 2 at step 9. Since this applies MAP on data from 2009-2010 where we don't have the 16s data, part of the output is inferred. 

Note: I was not paying close attention and accidentally applied this on 2003-2007 data as well, hence the naming mismatch from the targeted dates of 2007-2010. Halfway through the pipeline, I filter to after 2007, so the filenames are not completely matched with what they actually contian. 

| Step | What it does | Output |
|---|---|---|
| 9 | Build grid inputs, apply MAP | `grid_map_output_2009_2010_pred_orders.tsv`, `grid_map_output_2003_2008.tsv` |
| 10 | Build grid inputs for Copernicus 2003-2008 and apply MAP | `grid_map_output_2003_2008_pred_orders.tsv`, `grid_map_output_2009_2010_pred_orders.tsv` |
| 11 | Build the enzyme count (EC) matrix | `ec_inputs_by_year.zip` |
| 12 | Build the PRMT grid from the EC matrix | `PRMT_grid_all/prmt_by_year.zip` |
| 13 | Produce the final figure | figure3.pdf, figure3.png |

## Copernicus from 2009-2010
First download Copernicus data from 2009 to 2010 before proceeding with the pipeline

```bash
conda activate copernicus
cd build_fig3/copernicus_2009-2010
bash fetch_copernicus_2009-2010.sh copernicus_data_2009_2010
cd ..
```

This creates `build_fig3/copernicus_2009-2010/copernicus_data_2009_2010/`.

## Step 9
Build grid inputs from copernicus data, for both 2003-2008 and 2009-2010 data.
I made another mistake here: `weeks_2009_2010.txt` was meant to contain monthly data so these grids contain more information than they should. Later they are filtered out

```bash
cd build_fig3
python3 build_grid_inputs_fig3.py \
    --indir copernicus_2009-2010/copernicus_data_2009_2010 \
    --train-table ../final_map_training/L4_matched_copernicus_V6_by_sampling_date_test2.tsv \
    --out grid_inputs_2009_2010.tsv \
    --dates weeks_2009_2010.txt

python3 build_grid_inputs_fig3.py --indir ../copernicus_data/copernicus_output_03-08 \
    --train-table ../final_map_training/L4_matched_copernicus_V6_by_sampling_date_test2.tsv \
    --out grid_inputs_2003_2008.tsv
```

## Step 10
Apply the MAP equations on both datasets

```bash
python ../final_map_training/apply_map.py \
    ../final_map_training/MAP_V6_8vars_max15_auto15/MAP_equations_retrained_PySR.tsv \
    grid_inputs_2003_2008.tsv \
    grid_map_output_2003_2008_pred_orders.tsv \
    --model map

python ../final_map_training/apply_map.py \
    ../final_map_training/MAP_V6_8vars_max15_auto15/MAP_equations_retrained_PySR.tsv \
    grid_inputs_2009_2010.tsv \
    grid_map_output_2009_2010_pred_orders.tsv \
    --model map
```

## Step 11
Run the notebook `build_grid_ec.ipynb`.

- Combines the 2003-2008 data with the 2009-2010 data.
- Filters out years before 2007.
- Samples one day from each month in 2009-2010
- The EC matrix is split by year and saved into a `.zip` file (`ec_inputs_by_year.zip`, this is gitignored because it is too large)

## Step 12: Build the PRMT grid

Builds the PRMT grid from the enzyme count matrix. It takes the zip from step 11 as input. The output is also a zip, like step 11, with one CSV per year.

From `build_fig3/`:

```bash
python3 compute_prmt_fig3.py \
    --ec ec_inputs_by_year.zip \
    --M ../get_M/M_matrix_counts_v2/M.tsv \
    --compounds ../get_M/M_matrix_counts_v2/compounds.tsv \
    --outdir PRMT_grid_all
```

## Step 13: Final figure
Run the notebook `build_fig3.ipynb`. This produces the final figure.

## Files not in the repo (too large)
These are excluded because of their size and must be regenerated or obtained separately:

- `pipeline_dec1_small/build_fig3/ec_inputs_by_year.zip` (made in step 11)
- `pipeline_dec1_small/build_fig3/copernicus_2009-2010/copernicus_data_2009_2010` (downloaded in step 9a)
- `pipeline_dec1_small/build_fig3/PRMT_grid_all/prmt_by_year.zip` (made in step 12)

