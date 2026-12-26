# Category labels in `lavPredict(newdata = )`

Developer material, not part of the built package (`dev/` is in `.Rbuildignore`).

`factor_scores()` re-scores the cases without a finite ML estimate with EBM through
`lavaan::lavPredict(newdata = )`. lavaan 0.7-4 numbers the categories of an ordinal item
that it finds in `newdata`. The development version (0.7-4.3537; upstream commit 5e80114
of 2026-12-13, issue 665 of yrosseel/lavaan) matches the values of `newdata` to the
category labels of the fitted data, and stops for a value that is not a label. lavDiag
passed lavaan's internal codes 1..K. This is not a simulation study: it runs
`factor_scores()` on 21 fixed data sets with both versions of lavaan, before and after the
change of `dev/decisions.md`, entry 38.

## Question

For which codings of the categories does the re-scoring fail or give wrong scores with the
development version of lavaan, and does passing the ordinal items as ordered factors with
the labels of the fitted data repair it without changing a result with lavaan 0.7-4?

## Design

- **Data sets** (`recoding.R`, seeds fixed): ordinal items with a standardized loading of
  0.7, N = 300 (two groups: 600), WLSMV, `std.lv = TRUE`.

  | Data sets | Model | Categories stored as |
  |---|---|---|
  | `c1`, `c0`, `c2`, `nc`, `neg`, `dec` | one factor, six items, three categories | numbers 1, 2, 3; 0, 1, 2; 2, 3, 4; 1, 3, 7; -1, 0, 1; 0.5, 1, 1.5 |
  | `fac`, `pipe` | the same data | ordered factors with the labels low, mid, high; `a\|b`, c, d |
  | `rev`, `perm` | the same data | ordered factors with the levels 3, 2, 1: items 2, 4 and 6 (`rev`), all items (`perm`) |
  | `mixk1`, `mixk0`, `mixkm` | one factor, items with two, three and four categories | from 1; from 0; items 1, 3 and 5 from 0, the others from 1 |
  | `f3c1`, `f3c0` | three factors, four items each | from 1; from 0 |
  | `mg1`, `mg0` | one factor, two groups | from 1; from 0 |
  | `mixed1`, `mixed0` | a factor with three ordinal items and a factor with three continuous items | from 1; from 0 |
  | `miss1`, `miss0` | one factor, 15 missing values per item, `missing = "pairwise"` | from 1; from 0 |

- **Call:** `factor_scores(fit, se = TRUE, flag_column = TRUE, workers = 1)`, the default
  rule for extreme scores.
- **Reference:** `lavaan::lavPredict(fit, method = "EBM", se = "standard")` for the data
  of the model. It uses no `newdata`, so it does not depend on how lavaan reads `newdata`.
- **Recorded per data set** (one row of the CSV): the labels in `lavaan::varTable()`, the
  number of re-scored cases, the largest absolute difference between the re-scored cases
  and the reference (`max_diff_score`, `max_diff_se`; `NA` when no case was re-scored), the
  sum of the absolute finite scores and standard errors of all cases (`digest`, 15
  significant digits) and the warnings of `factor_scores()`. The warning of `model_info()`
  that the labels of `pipe` cannot be read is left out.
- **Four runs:** lavaan 0.7-4 and 0.7-4.3537, each with the source of lavDiag before the
  change (`origin/main`, commit 399a18c) and after it.

## How to run

From the repository root; `<source>` is the source of lavDiag to load (`.` for the working
tree, or an export of another commit), `<library>` a library that holds the other version
of lavaan (`dev/simulations/lavaan-versions/README.md` shows how to make one without
changing the main library; the development version was installed there from a clone of
https://github.com/yrosseel/lavaan with `R CMD INSTALL --library=<library>`).

```sh
Rscript dev/simulations/newdata-labels/recoding.R <source> <out.csv> [out.rds]
R_LIBS=<library> Rscript dev/simulations/newdata-labels/recoding.R <source> <out.csv> [out.rds]
```

One run takes about a minute and starts no parallel workers. With the third argument the
whole output of `factor_scores()` is saved, so that two runs can be compared with
`identical()`; these files are not tracked.

## Results

All numbers are in `results/<before|after>_<version of lavaan>.csv`; the `.log` files
are the printed output of the runs.

| Source of lavDiag | lavaan | Re-scored as the reference | Re-scoring failed with a warning | Re-scored, but not as the reference |
|---|---|---|---|---|
| before | 0.7-4 | 21 | 0 | 0 |
| before | 0.7-4.3537 | 7 | 12 | 2 |
| after | 0.7-4 | 21 | 0 | 0 |
| after | 0.7-4.3537 | 21 | 0 | 0 |

- **Before, lavaan 0.7-4:** every data set is re-scored, and the re-scored cases equal the
  reference exactly (`max_diff_score` and `max_diff_se` are 0).
- **Before, lavaan 0.7-4.3537:**
  - Re-scoring fails in `c0`, `c2`, `nc`, `neg`, `dec`, `pipe`, `mixk0`, `mixkm`, `f3c0`,
    `mg0`, `mixed0` and `miss0`: `factor_scores()` warns that the re-scoring failed (the
    message of `lav_predict_recode_ordered()` is in the column `warning`) and returns the
    ML scores, `n_rescored` is 0.
  - It works in `c1`, `mixk1`, `f3c1`, `mg1`, `mixed1` and `miss1`, where the labels are
    the codes, and in `fac`: when the labels are not numbers, lavaan takes numeric values
    in `newdata` as codes.
  - In `rev` and `perm` there is no warning and 16 cases are re-scored, but with the scores
    of other response patterns: the code 1 is the first category, which has the label
    "3", and lavaan takes it for the category with the label "1", the third one. The
    largest difference from the reference is 1.76 in the scores and 0.13 in the standard
    errors (`rev`), and 3.67 and 0.0009 (`perm`); the latent variables have variance 1.
- **After, both versions:** every data set is re-scored without a warning, and the
  re-scored cases equal the reference exactly. The number of re-scored cases and the
  digest of each data set are those of lavaan 0.7-4 before the change, in all 21 data
  sets and for both versions of lavaan. The whole output of `factor_scores()` (saved with
  the third argument of the script, not tracked) is `identical()` to that of lavaan 0.7-4
  before the change in 21 of 21 data sets, for both versions.

## Limitations

- 21 data sets with a fixed seed each; the errors do not depend on chance, but other
  kinds of labels than those listed are not covered. From the code of lavaan, a
  character item with ten or more categories named "1" to "10" should behave like `rev`
  (its labels are sorted as text: "1", "10", "2"); this was not run.
- The tracked digest compares sums, to 15 significant digits. The comparison of the whole
  output rests on files that are not tracked; a rerun reproduces them.
- The development version of lavaan is a moving target. The run used 0.7-4.3537 (commit
  8552f76 of yrosseel/lavaan); a later version may read `newdata` differently again.
- Multilevel models and `lavPredict(type = )` other than factor scores are outside what
  `factor_scores()` does.

## What is tracked

`recoding.R`, this README and `results/` (four CSV files, four logs).

## Notes on the stored run

- 2026-12-25, Windows 11, R 4.6.2. lavaan 0.7-4 from CRAN in the main library; lavaan
  0.7-4.3537 installed from the GitHub repository into a library of its own and put first
  with `R_LIBS`.
- "Before" is an export of `origin/main` (commit 399a18c) in a directory outside the
  repository, "after" the working tree of the pull request.
