# Forcing data

To change the automatically configured data and output directories, change the value of `Carbonanigans.forcing_dir`, `Carbonanigans.restoring_dir`, `Carbonanigans.staging_dir`, `Carbonanigans.bgc_dir`, and `Carbonanigans.output_dir`.
They are `Ref`s, so you set them like

```julia
Carbonanigans.bgc_dir[] = "~/bgc_data/"
```

`staging_dir` is only needed when you have a slow `forcing_dir`, so that data can be asynchronously loaded to a faster drive before it is needed.

## Normally...

When you first load this package it creates the directories `data/forcing_data`, `data/climatology`, `data/caches` and `output/<USER>/output` under the directory julia was started in, and looks for the physics spin-up's checkpoints in `data/spinups`.
These environment variables, read when the package is loaded, move them:

| Variable | Sets | Default |
|---|---|---|
| `CARBONANIGANS_DATA_DIR` | the directory holding `forcing_data`, `climatology`, the biogeochemical inputs and the download caches | `data` |
| `CARBONANIGANS_OUTPUT_DIR` | the output root: output goes to `<root>/<USER>/output` | `output` |
| `CARBONANIGANS_RESTART_DIR` | the physics spin-up's checkpoints (`Carbonanigans.OMIP_RESTART_DIR[]`) | `<data>/spinups` |
| `CARBONANIGANS_STAGING_DIR` | a fast drive to stage forcing data to (`Carbonanigans.staging_dir[]`) | `<data>/staging` |

On a shared machine, point `CARBONANIGANS_DATA_DIR` at one copy of the data so that it is downloaded once.
When you run the model for the first time it will try to download the whole JRA55 surface dataset, which is around 700 GiB, so it is probably best to arrange for this before running, with `scripts/download_forcing.jl`.

Repeat-year (1990) forcing is much smaller; to use it pass `jra55_dataset = RepeatYearJRA55()`.
It is also small enough to be fully loaded into GPU memory on an H100 if you pass `backend_size = 2920` (one year of 3-hourly records), which gives a meaningful speed-up.

## What is downloaded and what is not

Downloaded on first use, into the directories above:

| Data | For |
|---|---|
| JRA55-do | the atmosphere, radiation, rivers and icebergs |
| World Ocean Atlas | the salinity restoring and the initial temperature and salinity |
| SeaWiFS chlorophyll | the light attenuation |
| the ORCA meshes and bathymetry | the grids |
| ECCO4 sea ice | the initial sea ice (needs NASA Earthdata credentials: `ECCO_USERNAME` and `ECCO_PASSWORD`) |
| CESM2's CMIP6 aerosol deposition (6.2 GB, from NCAR) | the dust and bioavailable iron of a biogeochemistry with `Fe` |
| the Mauna Loa CO₂ record | `MaunaLoaCO₂` |

The Global Carbon Budget's atmospheric CO₂ record (`GCBCO₂`) is in this repository.

With a biogeochemistry, `forced_ocean_simulation` also downloads, into `Carbonanigans.bgc_dir[]`, the inputs which
have no source of their own, from the [Carbonanigans v0.0.1 forcing data](https://doi.org/10.5281/zenodo.24958800)
record on Zenodo, which describes how each was made and what to cite:

| File | What it is |
|---|---|
| `bgc_init.nc` (10 GB) | the initial biogeochemical fields: the [Unified BGC](https://roms-tools.readthedocs.io/en/latest/datasets_overview.html#unified-bgc-dataset) dataset of ROMS-Tools with World Ocean Atlas 2023 oxygen and nutrients, GLODAPv2.2016b's preindustrial DIC, and the per-kg fields put on a volume with the model's reference density (1026 kg m⁻³) |
| `r2o_river_inputs_1901_2024_p_total_alk_gems_poc_arctic/` (2 GB, from `rivers.tar`) | the corrected river loads, built from [RivR2O](https://zenodo.org/records/14889524), IMAGE-GNM and GEMS-GLORI by the three scripts of `scripts/rivers`, whose README lists every change |
| `sediment_iron/sediment_iron_all_depths.jld2` | the sedimentary iron source after Moore and Braucher (2008), on the ORCA1 grid |

A file which is already there is not downloaded again, whatever is in it: an older `bgc_init.nc` in
`Carbonanigans.bgc_dir[]` is used as it is.

The OAEMIP examples (`examples/preindustrial_spinup`, `examples/historical`) need more, which their READMEs list: the
physics spin-up they reset to (`Carbonanigans.OMIP_RESTART_DIR[]`; a record of it and of the states of the runs
themselves is coming soon), and for
the stages after 2019 ERA5 (from the Copernicus Climate Data Store, with its credentials) and the ERA5 → JRA55-do
correction file (downloaded from the forcing data record).

## Staging

If `forcing_dir` is on a slow drive, pass `staging = true` to [`forced_ocean_simulation`](@ref) and set `CARBONANIGANS_STAGING_DIR` to a fast one, such as a compute node's local disk (although this has given minimal performance gain).
