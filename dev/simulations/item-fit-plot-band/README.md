# Band of item_fit_plot() and the test of item_fit()

Developer material, not part of the built package (`dev/` is in `.Rbuildignore`).

**Status: finished (2026-12-30).** Evidence for the default band of `item_fit_plot()` (`dev/decisions.md`,
entry 62).

## Question

`item_fit_plot()` shows the mean residuals of an item in bins of cases, with a band from the datasets that
also give the p-value of Q1 in `item_fit()`. Which band should be the default: how often does an item of a
correct model have a point outside, and how often do the band and Q1 disagree about an item?

## Design

- Data: generator, seeds rule and model of `../item-fit-reference/common.R`; one factor, 6 items, N = 300.
  Four cells: continuous items and ordinal items with three categories, each with a correct model and
  with a curved relation of the last item to the factor (`quadratic`).
- 60 datasets per cell with continuous and 40 with ordinal items; the settings of `item_fit()`: 10 bins, 5
  plausible values, 120 simulated datasets to which the model is fitted again.
- The curve of an item holds its 10 mean residuals, each averaged over the plausible values, for the
  observed data and for every simulated dataset.
- Level 95%. With a correct model all 6 items are evaluated, otherwise the curved item only.

| Band | Definition |
|---|---|
| `erl` | simultaneous over the 10 bins, extreme rank length envelope, `.global_envelope()`; the default of `item_fit_plot()` |
| `studentized` | simultaneous, mean -+ u SD per bin (Myllymäki & Mrkvička, 2024, Eq. 13 and 14, p. 38) |
| `pointwise` | 2.5% and 97.5% quantiles (type 6) of each bin |

The studentized envelope was included because Myllymäki et al. (2017, Section 5) describe scaled envelopes as
an alternative if only a small number of simulations, such as 99, is possible, and recommend about 2500 for
the rank envelope.

## Results

`summary.csv`: share of items that Q1 rejects at p <= .05 and that have at least one point outside the band.

| Cell | Item tests | Q1 | `erl` | `studentized` | `pointwise` |
|---|---|---|---|---|---|
| continuous, correct | 360 | .044 | .053 | .061 | .383 |
| ordinal, correct | 240 | .025 | .046 | .058 | .412 |
| continuous, curved | 60 | .217 | .383 | .283 | .750 |
| ordinal, curved | 40 | .075 | .225 | .175 | .575 |

Share of items for which the band and Q1 come to the same decision (`agree`):

| Cell | `erl` | `studentized` | `pointwise` |
|---|---|---|---|
| continuous, correct | .958 | .933 | .661 |
| ordinal, correct | .946 | .933 | .604 |
| continuous, curved | .833 | .833 | .467 |
| ordinal, curved | .800 | .850 | .500 |

- About 40% of the items of a correct model have a point outside the pointwise band.
- Both simultaneous bands are near their level. Neither always agrees with Q1, which sums over the bins.
- The studentized band is smoother (`uneven`) but 13 to 15% wider, and here it found the curved item less often.

## Limitations

- Small: the items of a dataset are dependent, and with 40 to 60 curved items the standard error of a share is up
  to .08. The study is enough to rule out the pointwise band as the default, not to rank the simultaneous ones.
- One model, one sample size, one kind of misfit, complete data, one group.

## Files and run

- `curves.R` computes the curves, `run.R` runs the cells, `summarise.R` writes `summary.csv`.
  `results/curves_*.rds` is not tracked.
- The scripts use `load_all()` and the generator of `../item-fit-reference/`, and internal functions of
  `item_fit()`.

```sh
Rscript dev/simulations/item-fit-plot-band/run.R _cont_ 60 4
Rscript dev/simulations/item-fit-plot-band/run.R _ord_ 40 6
Rscript dev/simulations/item-fit-plot-band/summarise.R
```

Stored run: 2026-12-30, Windows desktop computer, R 4.6.2, lavaan 0.7.4, code of commit da12a2f, 10 processes in total
(two to three per cell, all cells at once), about 11 minutes for each ordinal cell. It was made with a
prototype of these scripts; the functions and seeds are the same, and names and comments were changed afterwards.
