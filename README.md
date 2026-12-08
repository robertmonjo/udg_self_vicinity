# Self-vicinity resolves gas-rich ultra-diffuse galaxies in modified gravity

Code and data behind *Self-vicinity resolves gas-rich ultra-diffuse galaxies in modified gravity* (R. Monjo). Six isolated gas-rich ultra-diffuse galaxies (UDGs) are compared, one outer rotation-curve point each, with four predictions of their circular speed: Newtonian baryons, Milgromian dynamics (MOND), hyperconical modified gravity (HMG) and a cold dark matter (LCDM) halo. HMG and LCDM have one global parameter each, the vicinity-scale factor `s` and the halo-to-baryon mass ratio `f`. The likelihood of `s` has two basins, `s < 1` and `s >= 1`, and both are fitted.

Every literature value and numerical setting is declared in [`parameters.json`](parameters.json) with its unit and the reference it comes from. Nothing else is written into the code except universal constants, unit conversions and the constants that define the HMG model.

## Running it

```bash
pip install -r requirements.txt
python verify_results.py
```

That runs the fits into `outputs/`, checks every file against its counterpart in `tables/`, which is what the paper quotes, and redraws the figure into `figures/`. The fits use the Python standard library only; numpy and matplotlib are needed for the figure. The scripts also run on their own from inside `scripts/`:

```bash
cd scripts
python fit_models.py          # every number of the paper -> ../outputs/
python make_figure.py         # Fig. 1 -> ../figures/
python parameters.py          # every input with its unit and source
```

## What each script does

| Script | Result |
|---|---|
| `udg_models.py` | the sample, the four models, the velocity-space chi-square and the one-parameter fits |
| `fit_models.py` | Table 1, the two HMG basins with their one-sided 95 per cent limits, the per-galaxy speeds and the abundance-matching haloes, for the six UDGs and for the three whose observed speed exceeds the Newtonian one |
| `make_figure.py` | Fig. 1: reduced chi-square of HMG against `s` and of LCDM against `f`, for both samples |
| `parameters.py` | reads `parameters.json` |

## The models

Each galaxy enters through its outer radius `r_sys`, the observed circular speed `v_obs` there with its asymmetric interval, and the Newtonian speed `v_N = (G M_bar / r_sys)^(1/2)` at the same radius. The code computes `v_N` from `M_bar` and `r_sys` and rounds it to 1 km/s, the resolution at which Monjo (2026) tabulates it; Newton, HMG and LCDM use the rounded value. `G` follows from CODATA 2018 and a solar mass of 1.98847e30 kg.

```
Newton   v = v_N
MOND     g = g_N / (1 - exp(-sqrt(g_N / a0))),       g_N = G M_bar / r_sys^2
HMG      g = sqrt(g_N'^2 + g_N' 2 c H0 cos(gamma_s) / gamma_s),   g_N' = v_N^2 / r_sys
         sin^2 gamma_s = sin^2(pi/3) + [1 - sin^2(pi/3)] |(2 v_N^2 - eps^2 v_H^2) / (2 v_N^2 + eps^2 v_H^2)|
         eps^2 = M_bar / [(4 pi / 3) (s r_sys)^3 rho_vac] + 1/6,   v_H = H0 r_sys,   rho_vac = 3 H0^2 / (8 pi G),   H0 = 1/t0
LCDM     v^2 = v_N^2 + G M_NFW(< r_sys) / r_sys,     M_200c = f M_bar
```

In HMG the Hubble constant is the inverse age of the Universe, `H0 = 1/t0` with `t0 = 13.797 Gyr` (Planck 2018). Monjo (2026) used `H0 = 70 km/s/Mpc`; setting `hmg.t0` to 13.968 Gyr in `parameters.json` reproduces that choice. The MOND relation is that of McGaugh, Lelli & Schombert (2016). The NFW halo, of mass `M_200c` at 200 times the critical density for `h = 0.7`, takes its concentration from Dutton & Maccio (2014), and the cosmologically expected `f` is the sample mean of the halo masses that the stellar-to-halo mass relation of Moster, Naab & White (2013) assigns to the stellar masses. The chi-square divides each residual `v - v_obs` by the upper or the lower error of `v_obs` according to its sign. HMG and the best-fit LCDM halo have one fitted parameter; Newton, MOND and the cosmological halo have none.

The HMG scan in `s` covers both sides of `s = 1`. The reciprocal basin `s < 1` has an interior minimum. The outer basin `s >= 1` decreases towards its limit as `s -> infinity`, where `eps^2 = 1/6`; that limit is evaluated exactly. Each basin carries a one-sided 95 per cent limit, `Delta chi^2 = 2.71` above its minimum: a lower limit on `1/s` in the reciprocal basin and on `s` in the outer one.

## Data

`data/gas_rich_udgs.csv` is the sample of Monjo (2026), MNRAS 549, 2136, Table 1: the six isolated UDGs of Mancera Pina et al. (2020), MNRAS 495, 3636, with the outer circular speed of AGC 114905 from Mancera Pina et al. (2022), MNRAS 512, 3230. Baryonic masses include helium as `M_gas = 1.33 M_HI`. The file holds measured quantities only and carries the meaning and unit of every column in its header. The `v_obs` intervals are those of Monjo (2026), so that every result compares directly with that paper; for AGC 122966 and AGC 219533 that table lists `+5/-6` and `+6/-5` km/s, where Mancera Pina et al. (2019, 2020) give `+6/-5` and `+5/-6` km/s.

## Outputs

`tables/` holds every result as the paper quotes it:

| File | Content |
|---|---|
| `model_comparison.csv` | chi-square, degrees of freedom, reduced chi-square and fitted parameter of every model, for both samples |
| `model_comparison_rows.tex` | the body of Table 1 |
| `hmg_basins.csv` | best `s`, minimum chi-square and one-sided 95 per cent limit of each HMG basin |
| `velocities.csv` | per-galaxy circular speed at `r_sys` for every model |
| `cosmological_halo.csv` | per-galaxy halo mass and `f` from abundance matching |

`figures/` holds Fig. 1. `verify_results.py` writes its run to `outputs/`, which is not tracked.

## Citation

Please cite the paper. The outer-radius test that this one extends is Monjo (2026), MNRAS 549, 2136, doi:10.1093/mnras/stag965, with its code at doi:10.5281/zenodo.19321452.

## Licence

The code and the tables derived here are released under the MIT licence, see [`LICENSE`](LICENSE). The values in `data/` are published measurements and remain under the terms of the papers that report them.
