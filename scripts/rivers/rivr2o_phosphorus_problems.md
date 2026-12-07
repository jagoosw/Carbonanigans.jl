# Problems with RivR2O's river phosphorus (DIP)

11 November 2026. RivR2O is the river load product the BGC spin-up takes its river inputs from (Lacroix et al.,
zenodo.org/records/14889524; yearly 0.5° files, `data/r2o_river_inputs_1901_2024/`). The model's PO₄ input is
RivR2O's DIP, as RivR2O recommends. This note records what is wrong with that DIP field, how each problem was
established, what we now use instead, and what is still open.

The other variables (DIC, DOC, POC, DIN) were not examined beyond what is said under "Not examined".

## Summary

RivR2O's DIP is the river phosphorus load of IMAGE-GNM (Beusen et al. 2016), with three problems:

1. **The loads are on the wrong river mouths.** All but the first few rivers carry another river's phosphorus.
2. **A spurious ramp in time** on the mouths that RivR2O's carbon list has and its phosphorus list lacks: 0.88 Tg P
   yr⁻¹ by 1985–1995 where about 0.09 is intended.
3. **The load is IMAGE-GNM's total phosphorus, used as dissolved inorganic.** It is about three to four times the
   phosphate measured at river mouths and three to five times published estimates of river DIP.

Problems 1 and 2 are bugs and are corrected in `data/r2o_river_inputs_1901_2024_p_rerouted`, which still puts all of
IMAGE-GNM's load into PO₄. Problem 3 is addressed in `data/r2o_river_inputs_1901_2024_p_split`, which divides that load
into PO₄, DOP and POP (see "What we use now").

| River PO₄ (Tg P yr⁻¹) | RivR2O's DIP as published | ours: IMAGE-GNM's load at its own mouths |
|---|---|---|
| global, 1985–1995 | 4.49 | 3.49 |
| global, 1905 | 2.47 | 2.21 |
| north of 60° N, 1985–1995 | 0.75 | 0.13 |

## How it was noticed

The model's surface PO₄ is too high on the Siberian shelf, in the Sea of Okhotsk and in Hudson Bay. RivR2O puts 13 %
of the global river phosphorus north of 65° N. Dividing the DIP at the large Arctic mouths by the rivers' discharge
gave phosphate concentrations of 1 to 19 µM where the ArcticGRO measurements are 0.1 to 0.6 µM.

## Problem 1: the loads are on the wrong mouths

RivR2O's list of phosphorus exports (`riverexports_list_P.csv` on the Zenodo record; our copy is
`data/image_gnm/rivr2o_riverexports_list_P.csv`) has 11,097 rows. The values are IMAGE-GNM's basin loads of 1900 in
IMAGE-GNM's basin order: 10,565 of the first 10,570 agree with IMAGE-GNM's `Pload.tab` to four figures, and the
Amazon is 299,934.437 in both. But only 10,570 rows have coordinates, and those coordinates are IMAGE-GNM's mouth
coordinates with its 527 endorheic basins taken out. The basins were removed from the coordinates and not from the
values, so row *i*'s load, which is basin *i*'s, is given the mouth of a basin further down the list. The offset
grows from 0 at the top to 527.

- Only the first rows are on their own mouths: 346 of the 2,188 Gg P yr⁻¹ in the list (the Amazon and the Congo).
- The yearly grids inherit it. Each cell carries the time series of the basin whose load was put there.
- The loads of the last 527 basins have no coordinates and are not in the grids (1 Gg P yr⁻¹ in all), and the
  endorheic basins' loads (2 Gg) are on ocean mouths.

| Mouth | DIP as published (Gg P yr⁻¹, 1985–1995) | rerouted | whose load it held |
|---|---|---|---|
| Changjiang | 23 | 181 | |
| Mississippi | 0 | 59 | |
| Danube | 21 | 66 | |
| Amur | 181 | 23 | the Changjiang's |
| Kolyma | 66 | 5.5 | the Danube's |
| Yenisei | 65 | 17 | the Paraná's |
| Zambezi | 85 | 6 | the Ganges' |
| Nile | 59 | 8 | the Mississippi's |

The "whose load" column is from the independent review (see "Provenance"); the before and after values are from our
rerouting.

This is why RivR2O's implied phosphate concentration had no relation to the measured one (rank correlation −0.03
over 174 measurements) and why the model's largest river phosphorus inputs were at clean Arctic and African rivers.

## Problem 2: a ramp on the carbon-only mouths

RivR2O's carbon and nitrogen list holds a different set of mouths (5,983) from its phosphorus list. On the mouths
that only the carbon list has, the DIP in the yearly files is

    labile DOP × (0.5 + (year − 1900) / 10),   flat after 2000

where the labile DOP is the labile DOC at C:P 2583. The ratio of DIP to labile DOP on those cells is 2.58 in 1920,
5.61 in 1950, 9.55 in 1990 and 10.5 from 2000 on. The RivR2O description says the labile DOP is added to the DIP,
which would be a ratio of 1. It looks like a running sum over the five-yearly steps.

- 56 Gg P yr⁻¹ in 1901, 878 Gg in 1985–1995, 988 Gg in 2024; the intended value is about 92 Gg throughout.
- It is the origin of the "second Amazon" (211 Gg P yr⁻¹ at 51.75° W, 1.25° S, the Amazon's mouth in the carbon list).
- Most of the published rise in global DIP over the century that is not IMAGE-GNM's own comes from this ramp.

## Problem 3: total phosphorus used as dissolved inorganic

IMAGE-GNM's mouth load is, in its own readme, the "accumulated phosphorus load from all input sources": weathering,
wastewater, aquaculture, surface runoff from agricultural and natural land (erosion) and allochthonous organic
matter. That is total phosphorus, dissolved inorganic plus organic plus particulate. RivR2O labels it DIP and
recommends it as the ocean model's phosphate.

- IMAGE-GNM's load at its own mouths is 3.3 times the measured phosphate flux (median over the matched rivers).
- Measured total P is 3.3 times phosphate in the 17 GEMS-GLORI rivers that report both.
- IMAGE-GNM's global load is 2.2 Tg P yr⁻¹ in 1900 and 3.5 in 1985–1995. Published river DIP is about 0.5
  preindustrial and 1.1 to 1.5 modern (Compton et al. 2000, Lacroix et al. 2020, Global NEWS 2; these three figures
  are as reported by the review and were not checked against the papers).
- The RivR2O page says its DIP is the average of IMAGE-GNM and Lacroix et al. (2020). The files do not show an
  average: the values are IMAGE-GNM's.

We do not know whether using total P as bioavailable P was RivR2O's intention.

## What RivR2O's phosphorus consists of

RivR2O has one phosphorus variable, DIP. It has no DOP variable, no particulate phosphorus and no total phosphorus.

- **DIP = IMAGE-GNM's load + the labile DOP.** The labile DOP is the labile DOC at C:P 2583 (0.2 Tg P yr⁻¹). At the P
  list's mouths the published DIP exceeds IMAGE-GNM's load by 0.94 to 1.04 of the cell's labile DOP in every year
  checked, so it is added once there; the ramp is only on the mouths the P list lacks.
- **The DOP the model loaded is not in RivR2O.** The RivR2O protocol routes the river POC to "marine DOC and associated
  nutrients (DON, DOP)", and NumericalOcean made that DOP from the POC at the model's C:P of 117: 2.47 Tg P yr⁻¹. It
  is computed from carbon and is additional to the DIP, not a part of it.
- IMAGE-GNM's load already includes organic and particulate phosphorus (its sources include allochthonous organic
  matter and surface runoff), so that DOP, and the labile DOP too, count phosphorus that the load already holds.

## Evidence against measurements

Measured phosphate fluxes: 168 entries for 133 rivers in GEMS-GLORI (Meybeck & Ragu 2012, doi:10.1594/PANGAEA.804574;
the phosphate column is labelled µg/l but holds mg P/l) and the six ArcticGRO rivers (flow-weighted soluble
reactive P, 2003–2019). Each is matched to the cell with the most P within 100 km (250 km for rivers above 100 km³
yr⁻¹), the field averaged over the entry's sampling years.

| | RivR2O as published | IMAGE-GNM at its own mouths × 0.3 |
|---|---|---|
| median of field ÷ measured | 2.46 | 1.15 |
| quartiles | 0.66 and 13.4 | 0.47 and 2.86 |
| within a factor 2 | 40 of 174 | 70 of 174 |
| rank correlation of the load with the measured load | +0.42 | +0.65 |
| rank correlation of the concentration with the measured | −0.03 | +0.46 |

| River (Gg P yr⁻¹) | measured | RivR2O as published | IMAGE-GNM own mouth × 0.3 |
|---|---|---|---|
| Kolyma | 1.2 | 67.7 | 1.6 |
| Yukon | 2.0 | 38.6 | 1.3 |
| Mackenzie | 1.2 | 21.5 | 1.2 |
| Yenisei | 5.0 | 63.4 | 4.1 |
| Zambezi | 1.1 | 113.1 | 2.0 |
| Amazon | 145 | 274 | 80.9 |
| Mississippi | 76.5 | 23.4 | 18.0 |
| Rhine | 34.6 | 3.4 | 6.5 |

The 0.3 is only for this comparison. It is the reciprocal of the 3.3 above, so the agreement of the medians is by
construction; the correlations and the per-river values are not.

## What we use now

`scripts/reroute_rivr2o_phosphorus.jl` writes `data/r2o_river_inputs_1901_2024_p_rerouted`: copies of RivR2O's
yearly files with only the DIP changed.

- Each load is moved from the cell its listed coordinates gave it to its basin's own IMAGE-GNM mouth. Every load is
  alone on its 0.5° cell, so the move is exact, and RivR2O's own yearly values to 2024 are kept.
- The loads of endorheic basins are dropped.
- On the carbon-only mouths the DIP is set to the labile DOP.

Runs take it with `RIVER_P=rerouted` (scripts/bgc_iron_sweep.sbatch; the run directory gets `_rivp_rerouted`).

**The baseline is `data/r2o_river_inputs_1901_2024_p_total`** (`scripts/image_gnm_river_phosphorus.jl`;
`RIVER_P=total`), built directly from IMAGE-GNM and not from RivR2O's DIP: IMAGE-GNM's load at IMAGE-GNM's own
mouths, interpolated between its five-yearly values (held after 2000), the endorheic basins left out, all of it into
PO₄, and no river DOP or POP. 3.49 Tg P yr⁻¹ in 1985–1995 (0.13 north of 60° N) and 2.21 in 1905. The load being of
all phosphorus forms, nothing is added beside it: not the DOP from the river POC (2.47 Tg P yr⁻¹, which made 6.96 in
all as published) and not RivR2O's labile DOP (0.2). It needs no fraction of ours; it treats all of the river
phosphorus as available phosphate, about 3.3 times the measured phosphate flux, and is what PISCES and HAMOCC supply
in total (3.7). The river POC's carbon, which the DOP brought in at the model's C:P, goes to DIC instead, so the
rivers' carbon is unchanged. The other variables are RivR2O's.

`scripts/reroute_rivr2o_phosphorus.jl` gets nearly the same field by moving RivR2O's own yearly values back to their
mouths (`..._p_rerouted`, 3.50 Tg P yr⁻¹ in 1985–1995 with the labile DOP left out); it keeps RivR2O's values to 2024
and its treatment of the other inputs as published, and is not the baseline.

As a sensitivity case, `scripts/split_rivr2o_phosphorus.jl` also writes `data/r2o_river_inputs_1901_2024_p_split`, which
addresses problem 3: the rerouted load, being of all phosphorus forms, is divided into the model's three pools.

| 1985–1995 (Tg P yr⁻¹) | as published | split |
|---|---|---|
| PO₄ | 4.49 (all of the DIP) | 1.18 (0.32 of the rerouted load) |
| DOP | 2.47 (the river POC at C:P 117) | 0.48 (0.13) |
| POP | none | 2.03 (0.55) |
| all phosphorus | 6.96 | 3.69 |

- The fractions are the shares of IMAGE-GNM's sources summed over the globe in 1985–1995 (weathering, wastewater and
  aquaculture; allochthonous organic matter; surface runoff). In 1900–1910 they are 0.34, 0.22 and 0.44; `FRACTIONS`
  in the script sets them. They are the same at every mouth.
- The DOP no longer comes from the river POC. As published, the DIP (all forms) and that DOP together counted the
  organic and particulate phosphorus twice.
- The river POC's carbon (112 Tg C yr⁻¹) is not added elsewhere: the DOP and POP loads carry 114 Tg C yr⁻¹ at the
  model's C:P of 117, though at the phosphorus list's mouths.
- `scripts/bgc_spinup.jl` reads directories named `..._p_total` or `..._p_split` this way (PO₄ from DIP, DOP from DOP,
  POP from POP). `scripts/launch_river_test.sh` repeats the best run of sweep 20 with the total files, or with
  `split` or `rerouted` as its argument.

Neither has been run on the cluster yet. NumericalOcean's file reading and load building were checked locally on the
split files (1.18, 0.48 and 2.03 Tg P yr⁻¹); the model itself was not run.

Two earlier corrections are superseded and should not be used: the concentration cap
(`scripts/correct_rivr2o_phosphorus.jl`) and the measured-flux-or-trend adjustment
(`plotting/river_phosphorus_adjustment.jl`). Both were fitted to the misplaced field.

## Still open

- **How much of the load is phosphate.** The split uses 0.32. A constant dissolved share of about a third is supported by the
  measurements (0.30) and by IMAGE-GNM's own source budget (0.32: weathering, wastewater and aquaculture as a share
  of all sources, 1985–1995), but neither is strong. Splitting each basin by its own sources fits the measurements
  worse than a constant (48 against 70 of 174 within a factor 2).
- **The river POP's fate.** With the split, 2.0 Tg P yr⁻¹ enters as sinking POP at the river mouths. How much of it
  the model buries on the shelves and how much it remineralises there has not been looked at.
- **The GloFAS file.** The phosphate concentrations in `data/glofas_v4_rivers_daily_w_rivr2o.nc` were derived from
  the published DIP and carry problems 1 and 2.

## Not examined

- Whether the carbon and nitrogen list has the same misalignment. It has its own coordinates and nothing suggested
  it, but it was not tested as the phosphorus list was.
- DIN. If it is built from IMAGE-GNM's nitrogen load through the same list it may share problem 1.
- 64 cells of the carbon fields drain to the Caspian (16 Tg C yr⁻¹, 2 % of river carbon); our mapping sends them to
  the nearest ocean cell.

## To report to the RivR2O authors

1. `riverexports_list_P.csv`: 11,097 values against 10,570 coordinates; the values are in IMAGE-GNM's full basin
   order, the coordinates in the order with the endorheic basins removed.
2. The DIP on mouths present only in the C and N list grows as labile DOP × (0.5 + (year − 1900)/10) to 2000.
3. The DIP is IMAGE-GNM's total P load; the description says an average of IMAGE-GNM and Lacroix et al. (2020).

## Provenance

- Problems 1 and 2 were found by an independent review (a second Claude agent) on 11 November 2026 and its two
  checks were rerun here: the list against IMAGE-GNM's files, and the ramp's ratio by year.
- IMAGE-GNM: Beusen et al. (2016), data at doi:10.17026/dans-zgs-9k9m, in `data/image_gnm/`.
- Scripts: `scripts/reroute_rivr2o_phosphorus.jl` (the fix and its tables), `plotting/river_phosphorus_products.jl`
  (the comparison with measurements), `plotting/river_inputs_map.jl` (maps of the four inputs, published, ours and
  the difference), `plotting/river_phosphorus_image_map.jl`, `plotting/image_gnm.jl` (the split by sources).
