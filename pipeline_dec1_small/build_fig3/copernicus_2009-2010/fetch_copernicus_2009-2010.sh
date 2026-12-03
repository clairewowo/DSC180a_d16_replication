#!/bin/bash
# Fetch the Copernicus Marine NW-Shelf reanalysis (NEMO-ERSEM, 7 km) for the
# Larsen 2015 Western English Channel box, Jan 2003 - Dec 2008.
# This is the direct successor of the Met Office/PML POLCOMS-ERSEM "MRCS" run
# whose Godiva2 feed supplied the paper's 13 "SIM" variables.
#
# REQUIRES a free Copernicus Marine account (https://data.marine.copernicus.eu/register)
# and the toolbox:   pip install copernicusmarine     then once:   copernicusmarine login
#
# usage: bash fetch_copernicus_nws_wec.sh [outdir]
set -u
OUT=${1:-.}; mkdir -p "$OUT"
N=50.80; S=48.45; W=-7.56; E=-1.46; T0=2009-01-01; T1=2010-12-31
BGC=NWSHELF_MULTIYEAR_BGC_004_011
PHY=NWSHELF_MULTIYEAR_PHY_004_009

sub() { # sub <dataset_id> <outfile> <var> [<var> ...]
  ds=$1; out=$2; shift 2; vars=(); for v in "$@"; do vars+=(--variable "$v"); done
  [ -s "$OUT/$out" ] && { echo "skip $out"; return; }
  copernicusmarine subset --dataset-id "$ds" "${vars[@]}" \
    --minimum-longitude $W --maximum-longitude $E --minimum-latitude $S --maximum-latitude $N \
    --start-datetime "${T0}T00:00:00" --end-datetime "${T1}T23:59:59" \
    --minimum-depth 0 --maximum-depth 10 \
    --output-directory "$OUT" --output-filename "$out" --force-download
}

# --- Biogeochemistry, daily means (SIM analogues: O2, NO3, PO4, chl, light; plus
#     phytoplankton groups, primary production, pCO2, pH which the paper did not have)
sub cmems_mod_nws_bgc-o2_my_7km-3D_P1D-m           NWS_BGC_O2_daily_WEC.nc      o2
sub cmems_mod_nws_bgc-no3_my_7km-3D_P1D-m          NWS_BGC_NO3_daily_WEC.nc     no3
sub cmems_mod_nws_bgc-po4_my_7km-3D_P1D-m          NWS_BGC_PO4_daily_WEC.nc     po4
sub cmems_mod_nws_bgc-chl_my_7km-3D_P1D-m          NWS_BGC_CHL_daily_WEC.nc     chl
sub cmems_mod_nws_bgc-kd_my_7km-3D_P1D-m           NWS_BGC_KD_daily_WEC.nc      attn
sub cmems_mod_nws_bgc-phyc_my_7km-3D_P1D-m         NWS_BGC_PHYC_daily_WEC.nc    phyc
sub cmems_mod_nws_bgc-pft_my_7km-3D-diato_P1D-m    NWS_BGC_DIATO_daily_WEC.nc   diato
sub cmems_mod_nws_bgc-pft_my_7km-3D-dino_P1D-m     NWS_BGC_DINO_daily_WEC.nc    dino
sub cmems_mod_nws_bgc-pft_my_7km-3D-nano_P1D-m     NWS_BGC_NANO_daily_WEC.nc    nano
sub cmems_mod_nws_bgc-pft_my_7km-3D-pico_P1D-m     NWS_BGC_PICO_daily_WEC.nc    pico
sub cmems_mod_nws_bgc-pp_my_7km-3D_P1D-m           NWS_BGC_PP_daily_WEC.nc      nppv
sub cmems_mod_nws_bgc-spco2_my_7km-2D_P1D-m        NWS_BGC_SPCO2_daily_WEC.nc   spco2
sub cmems_mod_nws_bgc-ph_my_7km-3D_P1D-m           NWS_BGC_PH_daily_WEC.nc      ph

# --- Physics, daily means
sub cmems_mod_nws_phy-t_my_7km-3D_P1D-m            NWS_PHY_T_daily_WEC.nc       thetao
sub cmems_mod_nws_phy-s_my_7km-3D_P1D-m            NWS_PHY_S_daily_WEC.nc       so
sub cmems_mod_nws_phy-mld_my_7km-2D_P1D-m          NWS_PHY_MLD_daily_WEC.nc     mlotst

echo "If a dataset-id above is rejected, list the current ids with:"
echo "  copernicusmarine describe --contains $BGC --include-datasets | grep dataset_id"
echo "  copernicusmarine describe --contains $PHY --include-datasets | grep dataset_id"
