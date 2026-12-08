> This note is the README of the river directory the OAEMIP historical runs read
> (`r2o_river_inputs_1901_2024_p_total_alk_gems_poc_arctic`), copied here with the three scripts that build it
> from RivR2O as published. The scripts are as they were run from the OAEMIP repository's root, so the paths they
> and this note name (`scripts/...`, `notes/rivr2o_phosphorus_problems.md`, `data/...`) are that repository's: here
> the scripts and the note are in this directory, and `transient_river_fluxes` (src/transient_rivers.jl) gives the
> loads to the model at their dates. The river files themselves are not in this repository.

# River inputs: every change from RivR2O as published

Written 2026-11-13. This directory is a **test** set of river inputs, not the model's default (the default is
`r2o_river_inputs_1901_2024_p_total`). It holds one file per year, `rivr2o_riverinputs_<year>.nc`, 1901–2024, on
RivR2O's half-degree grid, loads per cell per year.

Source: RivR2O v13 (Lacroix et al., zenodo 14889524), `r2o_river_inputs_1901_2024`. The scripts named below are in
the OAEMIP repository; running the three in order rebuilds this directory from the published files (they rewrite the
`.nc` files only, not this note).

## Summary (1990)

| Variable | Published | Here | Changed by |
|---|---|---|---|
| DIP (Tg P yr⁻¹) | 4.49 | 3.49 | step 1 |
| DOP, POP (Tg P yr⁻¹) | not in the files | 0 (new variables) | step 1 |
| DIC (Tg C yr⁻¹) | 523.9 | 487.6 | step 2 (7 rivers) |
| Alk (Tmol yr⁻¹) | not in the files (the protocol sets alkalinity = DIC: 43.6) | 38.0 (new variable) | step 2 |
| POC (Tg C yr⁻¹) | 112.2 | 94.8 | step 3 (pan-Arctic rivers) |
| DOC_l, DOC_sl, DIN | — | unchanged, except negative values set to zero | step 1 |

## Step 1: phosphorus, and negative loads (`scripts/image_gnm_river_phosphorus.jl` → `..._p_total`)

1. **DIP replaced.** RivR2O's DIP is IMAGE-GNM's total P load of 11,097 basins laid on 10,570 mouth coordinates in
   the wrong order (only the Amazon and Congo are right), with a ramp on other mouths and a labile DOP added
   (`notes/rivr2o_phosphorus_problems.md`). Here DIP is IMAGE-GNM's river P load (Beusen et al. 2016) at IMAGE-GNM's
   own mouths: 3.49 Tg P yr⁻¹ in 1985–1995 (0.13 north of 60° N), against 4.49 (0.75 north of 60° N) as published.
   It is the load of all phosphorus forms, interpolated between IMAGE-GNM's five-yearly values and held after 2000;
   endorheic basins are left out.
2. **DOP and POP added as zeros.** All river phosphorus is in DIP, so the model reads PO₄ from DIP and no river
   organic or particulate phosphorus.
3. **Negative loads set to zero** in DIC, DOC_l, DOC_sl, POC and DIN. RivR2O's linear anthropogenic perturbation
   overshoots zero in a few cells: DIC, DOC_l and POC in 1901–1904 (−0.15, −0.10, −0.09 Tg C in 1901), DOC_sl in
   2016–2024 (−1.28 Tg C in 2024), DIN up to 1994 (−0.06 Tg N at most). Nothing in the carbon of 1985–1995 changes.

## Step 2: alkalinity, and the DIC of seven rivers (`scripts/gems_river_alkalinity.jl` → `..._p_total_alk_gems`)

4. **New variable `Alk`** (10⁶ mol yr⁻¹). RivR2O gives no alkalinity; its protocol says alkalinity = DIC, mole for
   mole, which is 43.6 Tmol yr⁻¹ against about 27–36 measured and wrong by factors of 2–4 at single rivers.
   - At 82 river mouths matched to the GEMS-GLORI database (Meybeck & Ragu 2012): the measured bicarbonate
     concentration × discharge (median of a river's records; actual discharge), the same in every year. 41 mouths
     were placed by hand, 41 matched automatically under conservative tests (a DIC cell within 60 km, not claimed by
     another river, DIC within a factor 3 of the measured flux, no second candidate cell within 100 km).
   - At every other mouth: 0.871 × that year's DIC in moles (0.871 = measured alkalinity ÷ DIC summed over the
     matched mouths).
   - Result: 38.0 Tmol yr⁻¹ globally (18.1 measured, 19.9 scaled). Largest changes: Amazon 0.53 of DIC, Congo 0.26,
     Orinoco 0.40; Mississippi 2.5 ×, St Lawrence 4.4 ×, Salween 3.5 ×.
5. **DIC scaled down at seven rivers** whose 1985–1995 DIC is more than 3 × their measured bicarbonate export, to
   that export, by the same factor in every year. RivR2O's land models give arid and dammed rivers the carbon of
   their whole basin.

   | River | DIC before (Tg C yr⁻¹) | After | Factor |
   |---|---|---|---|
   | Congo | 13.39 | 3.53 | 0.264 |
   | Nile | 8.88 | 0.01 | 0.001 |
   | Shatt al Arab | 7.29 | 1.83 | 0.251 |
   | Niger | 4.99 | 1.15 | 0.230 |
   | Indus | 3.87 | 1.01 | 0.261 |
   | Yana | 3.43 | 0.12 | 0.034 |
   | Orange | 2.41 | 0.28 | 0.117 |

   36 Tg C yr⁻¹ of 524 removed in 1985–1995.

## Step 3: Arctic POC (`scripts/arctic_river_poc.jl` → this directory)

6. **POC of the pan-Arctic rivers scaled to the measured export.** RivR2O has 21.8 Tg C yr⁻¹ there against 4.4
   measured. Each river's POC is multiplied in every year by measured export ÷ RivR2O's POC over the measured years,
   2012–2019 (ArcticGRO: Behnke et al. 2023, PNAS 120, e2209883120), so RivR2O's history is kept and only its level
   is corrected.

   | River | RivR2O 2012–2019 (Gg C yr⁻¹) | Measured | Factor |
   |---|---|---|---|
   | Ob | 2566 | 615 | 0.240 from 1950; 0.479 before |
   | Yenisey | 6269 | 227 | 0.036 from 1950; 0.479 before |
   | Lena | 1829 | 875 | 0.479 |
   | Kolyma | 435 | 158 | 0.363 |
   | Yukon | 610 | 575 | 0.942 |
   | Mackenzie | 2295 | 656 | 0.286 |
   | other pan-Arctic rivers (1377 cells) | 8538 | 1449 | 0.170 |

   - The Ob and Yenisey are dammed (1956–1972), and their measured export includes the reservoirs' trapping, so
     their own factor applies from 1950 and the undammed Lena's before. The change at 1950 is a step.
   - Pan-Arctic here: mouths north of 66° N, the White Sea, the Bering Sea 60–66° N, Hudson Bay and Strait.
   - Pan-Arctic POC: 1901 19.0 → 6.8, 1990 21.8 → 4.4 Tg C yr⁻¹.

## Unchanged from RivR2O

- The placement of DIC, DOC_l, DOC_sl, POC and DIN: checked, and on the right river mouths (they do not have the
  DIP's misalignment).
- DOC_l, DOC_sl and DIN values (but for the negative ones), and DIC and POC everywhere not listed above.

## How the model reads this directory (`scripts/bgc_spinup.jl`)

PO₄ from DIP; no river DOP or POP; DIC from DIC + DOC_l + DOC_sl + POC (all organic carbon enters as DIC at the
mouth); alkalinity from `Alk`, because the directory's name contains `_alk_` (in any other directory, alkalinity = DIC).

## Known limits

- Global alkalinity (38.0) is still above the published 27–36 Tmol yr⁻¹: the factor for unmatched rivers (0.871) is
  set by the big rivers; from the small matched rivers alone it would be 0.59–0.77 (about 31.5–35 Tmol in total).
- The Nile's DIC and alkalinity are near zero in every year, right for the dammed river and too low before the dams.
- The Congo's DIC is set to its bicarbonate; a blackwater river carries dissolved CO₂ beside it, so this undershoots.
- The Salween's measured bicarbonate (3474 µM) looks high and was not checked.
- 168 GEMS-GLORI rivers with bicarbonate could not be matched safely (among them the Po, Elbe, Neva, Don) and get
  0.871 × DIC.
- About 20 Tg C yr⁻¹ of DIC on desert coasts with no real river (Western Sahara, Libya, Oman) is left as published.
- The pan-Arctic mask and the "other rivers" factor are ours; the papers' own watershed definition was not available.
- GEMS-GLORI's values and the hand-placed mouths were not checked against other sources.
