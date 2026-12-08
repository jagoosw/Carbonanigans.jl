# Reconstructed Global Carbon Budget atmospheric CO₂

`gcb_co2_reconstructed_monthly.txt` and `gcb_co2_reconstructed_annual.txt` are a reconstruction of the global-mean
atmospheric xCO₂ (ppm, dry air) which the Global Carbon Budget gives its models, from January 1750. They are not the
official file. They are built from the sources below, which are not in this repository:

- 1980 on: NOAA's annual global mean, and for the monthly file NOAA's global trend (deseasonalised) and monthly mean
  (with the seasonal cycle);
- 1959--1979: the Scripps Mauna Loa annual mean less 0.235 ppm, and for the monthly file its seasonally adjusted
  monthly values less the same;
- 1957--1958: the Global Carbon Budget input file's values;
- 1750--1956: integrated backwards from the input file's 1956 value with the historical atmospheric growth G of the
  Global Carbon Budget 2025 workbook (GtC yr⁻¹, at 2.124 GtC ppm⁻¹), C(y − 1) = C(y) − (G(y) + G(y + 1)) / 2;
- the monthly file before 1959: the annual values, taken at mid-year, interpolated.

| Period | Source | Terms |
|---|---|---|
| 1980 on | NOAA Global Monitoring Laboratory, globally averaged marine surface CO₂ (`co2_mm_gl.txt`, `co2_annmean_gl.txt`): Lan, X., Tans, P. and Thoning, K. W., Trends in globally-averaged CO₂ determined from NOAA Global Monitoring Laboratory measurements, https://doi.org/10.15138/9N0H-ZH07 | produced by NOAA, not subject to copyright in the United States; NOAA asks to be cited |
| 1959--1979 | Scripps CO₂ program, Mauna Loa monthly in situ record (`monthly_in_situ_co2_mlo.csv`), less 0.235 ppm: Keeling, C. D. et al. (2001), Exchanges of atmospheric CO₂ and ¹³CO₂ with the terrestrial biosphere and oceans from 1978 to 2000, SIO Reference Series 01-06, https://scrippsco2.ucsd.edu | CC BY 4.0 |
| 1750--1956 | Joos and Spahni (2008), doi:10.1073/pnas.0707386105, recovered from the historical atmospheric growth of the Global Carbon Budget 2025 workbook: Friedlingstein, P. et al. (2025), https://doi.org/10.18160/GCP-2025 | CC BY 4.0 |
| 1956--1958 | three annual values (314.45, 314.90, 315.21 ppm) of the atmospheric CO₂ given to the models of the Global Carbon Budget 2025: Friedlingstein, P. et al. (2026), Global Carbon Budget 2025, Earth Syst. Sci. Data, 18, 3211--3288, https://doi.org/10.5194/essd-18-3211-2026 (Sect. 2.4.1, 2.5.1). The 1956 value sets the level of the earlier years, and the 0.235 ppm taken from the Scripps record is the mean difference from the same series over 1959--1979 | the paper is CC BY 4.0; its annual input file (TRENDY v15) is distributed to the modelling groups and states no licence |
