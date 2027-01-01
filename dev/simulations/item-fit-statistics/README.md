# Which statistic for the fit of single items?

Developer material, not part of the built package (`dev/` is in `.Rbuildignore`).

**Status:** run on 2026-12-31 and 2027-01-01; the results are below. Two candidates for a new test follow from them
(`dev/decisions.md`, entry 101); the study `../item-fit-confirm/` decides between them and the present test.

## Question

`item_fit()` tests every item with Q1: residuals at 5 plausible values, cases ordered by the model-implied value, 10 equal
bins, the sum of the squared standardized bin means, averaged over the 5 draws. The p-value comes from datasets that are
simulated from the fitted model and fitted again (`../item-fit-reference/`).

A small local pilot suggested that

- statistics computed from the posterior distribution of the latent variable, without random draws, or with a few smooth
  components instead of 10 bins find more items with misfit;
- all statistics flag items that follow the model when the factor is skewed.

The study compares the candidates on the same datasets: level, power, and what they do when another assumption of the model
is wrong. It covers one-factor models only.

## Candidates

One factor $\eta \sim N(0, 1)$, items $j = 1, \dots, J$, estimated parameters. A continuous item has the mean
$\mu_j(x) = \nu_j + \lambda_j x$ and the variance $v_j(x) = \theta_{jj}$. An ordinal item with categories $1, \dots, K$ has
$P(y \le c \mid x) = \Phi(a_c(x))$, $a_c(x) = (\tau_{jc} - \lambda_j x) / \sqrt{\theta_{jj}}$, and $\mu_j$ and $v_j$ are the
mean and variance of the category number.

- **Posterior:** nodes $x_q = -6, -5.9, \dots, 6$ with weights $\varphi_q \propto \phi(x_q)$. Case $i$ has the weights
  $w_{iq} \propto \varphi_q \prod_j p(y_{ij} \mid x_q)$, with sum 1.
- **Sums over the cases:** $M_q = \sum_i w_{iq}$, $D_q = \sum_i w_{iq} (y_{ij} - \mu_j(x_q))$, $V_q = M_q v_j(x_q)$.
- **Bins:** $s_{qb}$ is the share of the interval $x_q \pm .05$ in bin $b$ of $B$ equiprobable bins of $N(0, 1)$.
- **Score for a shift of the latent response:** $g_{ij}(x) = (y_{ij} - \mu_j(x)) / \theta_{jj}$ for a continuous item and
  $`[\phi(a_{c-1}(x)) - \phi(a_c(x))] / (\sqrt{\theta_{jj}} \, P(y = c \mid x))`$ with $c = y_{ij}$ for an ordinal one.
- **Why the posterior:** the score of the observed data is the posterior expectation of the score of the complete data, in which
  $\eta$ is known (Glas, 1999, Eq. 5, p. 275). $\sum_i \sum_q w_{iq} h(x_q) g_{ij}(x_q)$ is therefore the score for a deviation of the
  item curve in the direction $h$.
- **Smooth components:** orthonormal Hermite polynomials $h_2$, $h_3$, $h_4$ (quadratic, cubic, quartic).

| Name | Statistic | Source |
|---|---|---|
| `pv5` | the current one: Q1 with 10 bins, mean over 5 draws from the posterior | Chalmers & Ng (2017) |
| `pv30` | the same with 30 draws | |
| `chi_post` | $\sum_b (\sum_q D_q s_{qb})^2 / \sum_q V_q s_{qb}$, 10 bins | type of Stone (2000) |
| `rmsd_post` | $\sqrt{\sum_q \varphi_q (D_q / M_q)^2}$ | RMSD with a bootstrap: Köhler, Robitzsch & Hartig (2020) |
| `cvm_post` | $\sum_q \varphi_q (N^{-1/2} \sum_{r \le q} D_r)^2$, a cumulative sum as in the Cramér-von Mises test | |
| `S2`, `S23`, `S234` | $(u - m)' C^{-1} (u - m)$ for the components 2; 2 and 3; 2 to 4 of $u_k = N^{-1/2} \sum_i \sum_q w_{iq} h_k(x_q) g_{ij}(x_q)$ | score tests of the item curve: Glas (1999) |
| `S2a`, `S23a` | the same after the part of $u$ that is explained by $l_k = N^{-1/2} \sum_i \sum_q w_{iq} h_k(x_q)$ is taken out by linear regression: $l_3$ (skewness of the factor) for `S2a`, $l_3$ and $l_4$ (kurtosis) for `S23a`; corrected for leverage, see "Design" | |
| `rmsd_a` | root mean square of the mean residuals $r_b = \sum_q D_q s_{qb} / \sum_q M_q s_{qb}$ in 20 bins, after the part explained by $l_3$ and $l_4$ is taken out; corrected for leverage | |

The mean $m$, the covariance $C$ and the regressions come from the datasets of the reference. For comparison only:

- `sx2`, `sx2_chisq` (part 1, ordinal items): S-X2 with a simulated critical value and with the chi-square distribution.
  Observed and expected counts of the categories are compared by sum score, without the lowest and the highest score.
  - Two categories, Orlando & Thissen (2000, Eq. 13, p. 54; p. 56): neighbouring scores are merged from the lowest one
    upwards and from the highest one downwards until both expected counts are at least 1 in every group.
  - More categories, Kang & Chen (2008, Eq. 5 and 6, p. 394; p. 396): with $Z = K - 1$ and the highest sum score $F$,
    persons with a score below $Z$ join the group of $Z$, those with a score above $F - Z$ the group of $F - Z$. Within a group,
    neighbouring categories are merged until every expected count is at least 1. The paper does not say in which order; we
    begin with the smallest expected count and merge it with the neighbour that has the smaller one.
  - The degrees of freedom are the sum over the groups of the categories left minus 1, minus $K$ item parameters. Scores
    without persons are left out. An item without degrees of freedom has the p-value 1.
- `best` (part 1, conditions with one misfitting item): the standardized squared score in the direction of the true misfit,
  $h_2$ (quadratic; the same as `S2`), $\min(x, \text{size})$ (ceiling), $h_3$ (cubic) and $\sin 4x$ (wave). It shows how much
  could be found if the kind of misfit were known.

## Design

Loadings are evenly spaced from .5 to .8, and the factor is $N(0, 1)$, as in `../item-fit-reference/`. The 30 designs cross
4, 6 and 12 items, five item types and N = 300 and 1000. The types are continuous (`cont`), three equally frequent categories
(`ord`), two categories with 80 / 20% (`ord2s`), five with 10 / 20 / 40 / 20 / 10% (`ord5`) and five skewed ones with
40 / 30 / 15 / 10 / 5% (`ord5s`). The model fitted has one factor and linear items (ML, for ordinal items WLSMV).

| Condition | Data | Items with misfit |
|---|---|---|
| `correct` | the model | none |
| `quadratic` | a quadratic part of 2% (`cont`) or 15% (ordinal types) of the systematic variance | last |
| `ceiling` | flat above 1.25 (`cont`) or .5 (ordinal types) | last |
| `cubic` | $\lambda x + a h_3(x)$, $a$ = size of the quadratic part above | last |
| `wave` | $\lambda x + b \sin 4x$, SD of the nonlinear part $2a$ (in the pilot no statistic saw a wave of size $a$) | last |
| `twobad` | `quadratic` in two items | last two |
| `skewf1`, `skewf2` | the factor is a standardized chi-square variable with skewness 1 and 2 (8 and 2 df) | none |
| `corerr` | the errors of items 1 and 2 correlate .3 | none |
| `t5err`, `skewerr` | `cont` only: errors from a t distribution (5 df) and from a chi-square distribution (8 df) | none |
| `skewquad` | the factor of `skewf1` and the misfit of `quadratic` | last |

- **Part 1, critical values from the correct model:** all conditions of every design, 1000 datasets with `correct` and 300
  with every other condition (114,600). The critical value is the 95% quantile of the same item with the correct model. This
  needs no simulated reference, so it is fast, but no analysis of real data could do it.
- **Part 2, the reference of `item_fit()`:** 99 datasets from the fitted model for every dataset, each fitted again.
  `correct`: all 30 designs, 200 datasets. `quadratic`, `ceiling`, `skewf1`, `skewquad`: `cont`, `ord` and `ord5`, 100
  datasets (13,200 in all). For the quadratic forms and the adjusted statistics, mean, covariance and regression come from
  all 100 datasets, the observed one included, so that the 100 are exchangeable when the model is correct. The current
  statistic is calculated with six sets of five draws, which shows how much its p-value depends on the seed.
- **Correction for leverage:** if the factor is skewed, $l_3$ of the observed dataset is far from that of the others (6 to 11
  SD in a trial with N = 1000). The observed dataset then pulls the regression towards itself, and its residual is too
  small. The quadratic forms of `S2a` and `S23a` are therefore divided by $1 - h_i$ and `rmsd_a` by $\sqrt{1 - h_i}$, with the
  leverage $h_i = 1/n_0 + (l_i - \bar l)' [\sum (l - \bar l)(l - \bar l)']^{-1} (l_i - \bar l)$, sums and mean over the $n_0$
  datasets of the regression. For `S2a` and `S23a` this gives the same ranking as judging each of the 100 datasets by a
  regression on the other 99 with its prediction error (`check.R`), and the 100 stay exchangeable. Datasets that are not in
  the regression (part 1, all conditions but `correct`) have $1 + h_i$ instead. `S2`, `S23` and `S234` need no factor,
  because without $l$ the leverage is $1/n_0$ for every dataset.
- **Datasets that cannot be analyzed** (a category is missing, no convergence, improper solution, error) are counted in
  `failures.csv` and not replaced. A dataset of the reference is drawn again and counted (`redrawn`).
- **Standard errors** (`*_se`) come from the variation between datasets. In part 1 they do not contain the error of the
  critical values, which are estimated from up to 1000 datasets.
- **Seeds:** one per dataset, used for all its steps. The results do not depend on the workers or on the chunks.

## Rules, written before the run

The results of a small local pilot were known when these rules were written, and the maintainer has not decided on them yet.

1. Level (part 2, `correct`): a candidate stays if its rate is at most .075 in every design and between .04 and .06 on
   average over the designs. (With four items and 200 datasets the standard error of a rate is about .008, so .075 is about
   3 standard errors above .05.)
2. Power: among those, the candidate with the highest mean power for the misfitting item over all cells with one misfitting
   item (parts 1 and 2 separately), provided that it is in no cell more than .10 below the current statistic.
3. Wrong assumptions: the rate for items that follow the model is reported for every condition. An adjusted statistic can
   replace its unadjusted form (`S2a` for `S2`, `S23a` for `S23`, `rmsd_a` for `rmsd_post`) only if it brings the rate with
   `skewf1` below that of the current statistic and costs less than .05 of mean power. Whether it should is a question of
   what the test is about, an item under the whole model, with a normal factor, or an item compared with the others. The
   maintainer decides it, with the rates of `skewquad` for the misfitting item and for the others. (An earlier version of
   this rule also asked for a better rank of the misfitting item in `skewquad`. It was dropped before the run, after trials
   with 8 to 40 datasets.)
4. Candidates whose mean power differs by less than .02 count as equal; then the simpler one is preferred, in the order
   `rmsd_post`, `chi_post`, `cvm_post`, `S2`, `S23`, `S234`.

`skewquad` has a misfitting item, but it does not count as a cell with one misfitting item in rules 2 to 4, because the factor
is wrong as well.

## Results

Run on GitHub on 2026-12-31 and 2027-01-01 (runs 53049204292 and 53049207572, commit 9f601f8, R 4.6.2, lavaan 0.7-4, Linux).
Of the 114,600 and 13,200 datasets, 279 and 8 could not be analyzed (`failures.csv`): improper solutions with two skewed
categories and, with five skewed categories and a ceiling, a category without answers. All rates were computed again from
the raw files with separate code and are the same. Tables below are means over the designs; the Monte Carlo error of a mean
over 30 designs is about .005, that of a single rate up to .03 (part 1) and .05 (part 2).

### Power at the exact 5% level (part 1)

Rate of the misfitting item (`results_part1/p1_rates.csv`), `now` = `pv5`:

| | now | `pv30` | `chi_post` | `rmsd_post` | `cvm_post` | `S2` | `S23` | `S234` | `best` |
|---|---|---|---|---|---|---|---|---|---|
| quadratic | .45 | .59 | .67 | .63 | .64 | .69 | .66 | .64 | .69 |
| ceiling | .47 | .62 | .81 | .86 | .83 | .85 | .85 | .85 | .84 |
| cubic | .18 | .28 | .41 | .48 | .45 | .23 | .58 | .57 | .61 |
| wave | .25 | .33 | .49 | .60 | .57 | .15 | .30 | .39 | .53 |
| **all four** | .34 | .45 | .59 | .64 | .62 | .48 | .60 | .61 | .67 |
| 4 items | .17 | .28 | .46 | .52 | .50 | .44 | .52 | .53 | .50 |
| 6 items | .30 | .44 | .58 | .64 | .61 | .47 | .59 | .61 | .67 |
| 12 items | .54 | .64 | .75 | .77 | .75 | .52 | .67 | .70 | .83 |
| it has the smallest p-value | .45 | .54 | .71 | .75 | .72 | .57 | .69 | .70 | .75 |
| largest loss against now in one of 120 cells | – | .06 | .03 | .19 | .05 | .94 | .93 | .90 | – |

- Every statistic from the posterior distribution finds the misfitting item more often than the current one. The gain is
  largest in short scales.
- The smooth tests `S2`, `S23` and `S234` are the best for smooth curves but do not see waves.
- S-X², ordinal items only: .28 with simulated critical values (now .32, `chi_post` .61, `cvm_post` .64, `rmsd_post` .65).
  Its level with the chi-square distribution is .047 to .065.
- Items that follow the model next to one misfitting item are flagged at .03 to .08.

### 99 refitted datasets (part 2)

`results_part2/p2_rates.csv`; `correct` in 30 designs, the other conditions in 18:

| | now | `pv30` | `chi_post` | `rmsd_post` | `cvm_post` | `S2` | `S23` | `S234` | `S2a` | `S23a` | `rmsd_a` |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `correct`, mean | .049 | .047 | .046 | .044 | .045 | .048 | .043 | .039 | .047 | .042 | .043 |
| `correct`, highest design | .058 | .062 | .059 | .055 | .056 | .065 | .056 | .054 | .065 | .058 | .056 |
| `quadratic` and `ceiling`, misfitting item | .58 | .74 | .82 | .81 | .80 | .84 | .79 | .74 | .75 | .69 | .71 |
| it has the smallest p-value | .67 | .78 | .84 | .84 | .83 | .85 | .84 | .82 | .74 | .73 | .74 |
| `skewf1`, items that follow the model | .21 | .33 | .39 | .43 | .39 | .47 | .43 | .41 | .05 | .08 | .09 |
| `skewquad`, misfitting item | .72 | .88 | .95 | .93 | .94 | .96 | .93 | .91 | .58 | .54 | .51 |
| `skewquad`, it has the smallest p-value | .60 | .61 | .64 | .52 | .62 | .58 | .55 | .52 | .62 | .54 | .53 |
| `skewquad`, the other items | .18 | .30 | .35 | .42 | .36 | .40 | .39 | .42 | .09 | .13 | .11 |

The lowest rates with the correct model, .012 to .018, belong to `S23`, `S234` and the adjusted statistics with 4 items of two
skewed categories and N = 300.

**Plausible values drawn again** (`results_part2/p2_seeds.csv`): with another set of 5 draws for the same data, the current
statistic changes its verdict on the misfitting item in .20 of the datasets with `quadratic` or `ceiling`.

### Factor or errors that are not normal (part 1)

Items that follow the model, flagged at the critical value of the correct model:

| | now | `chi_post` | `rmsd_post` | `cvm_post` | `S2` | `S23` | `S2a` | `S23a` | `rmsd_a` | S-X² (ordinal) |
|---|---|---|---|---|---|---|---|---|---|---|
| factor with skewness 1 | .19 | .36 | .34 | .35 | .39 | .37 | .06 | .11 | .12 | .06 |
| factor with skewness 2 | .46 | .69 | .67 | .70 | .68 | .73 | .10 | .24 | .32 | .11 |
| $t_5$ errors (continuous) | .05 | .07 | .11 | .07 | .08 | .10 | .08 | .12 | .08 | – |
| skewed errors (continuous) | .05 | .06 | .07 | .06 | .07 | .07 | .07 | .07 | .06 | – |
| one pair of correlated errors | .05 | .06 | .06 | .07 | .06 | .08 | .06 | .09 | .07 | .05 |
| two misfitting items | .06 | .09 | .09 | .10 | .09 | .09 | .19 | .17 | .15 | .07 |

- **A skewed factor is the main problem, also of the current statistic.** The worst design has 4 continuous items and N = 1000:
  with skewness 1, .59 of the items that follow the model are flagged now, and .73 to .81 by the new statistics.
- The adjusted statistics solve most of it, but not without cost: with two misfitting items they flag more of the others, and
  with 99 datasets they lose about .10 of power.
- Heavy tails or skewness of the errors matter little, except for $t_5$ errors with 4 items and N = 1000: `rmsd_post`, `S23`,
  `S234` and `S23a` then flag .20 to .23 of the items that follow the model.

### The rules applied

1. **Level:** `S234` fails by little (mean .039). The others pass; no rate of any design is above .065.
2. **Power:** two candidates are in no cell of either part more than .10 below the current statistic and have a high mean power:
   `cvm_post` is ahead in part 1 (.62 against .59) and `chi_post` in part 2 (.82 against .80). `rmsd_post` has the highest mean
   in part 1 (.64) but fails in one cell (12 items, five skewed categories, N = 300, `quadratic`: .51 against .70). `S2` has the
   highest mean in part 2 (.84) but fails in part 1, where it does not see cubic curves and waves; `S23` fails there as well.
3. **Adjusted forms:** all three bring the rate with `skewf1` below that of the current statistic. Their cost is .03 in part 1
   but .09 to .10 in part 2, so with 99 datasets none meets the rule.
4. Over both parts `chi_post` and `cvm_post` count as equal.

So the rules replace the current statistic by `chi_post` or `cvm_post`, but they do not solve the problem of the skewed factor.

### Not planned: the largest deviation of the curve

After the run, the stored mean residuals $r_1, \dots, r_{20}$ were used for a further statistic, `max20` = the largest
$|r_b - m_b| / s_b$, with mean $m_b$ and SD $s_b$ from the datasets with the correct model (`fs_max()`,
`results_part1/p1_unplanned.csv`). An item is flagged exactly if its curve leaves the band $`m_b \pm c\, s_b`$, so a plot with this
band would always agree with the test. `max20_a` is the same after the regression on $l_3$ and $l_4$.

| | now | `cvm_post` | `max20` | `max20_a` |
|---|---|---|---|---|
| quadratic | .45 | .64 | .62 | .58 |
| ceiling | .47 | .83 | .90 | .88 |
| cubic | .18 | .45 | .49 | .45 |
| wave | .25 | .57 | .73 | .73 |
| **all four** | .34 | .62 | .69 | .66 |
| largest loss against now in one cell | – | .05 | .05 | .06 |
| factor with skewness 1, items that follow the model | .19 | .35 | .33 | .14 |
| factor with skewness 2, items that follow the model | .46 | .70 | .68 | .40 |
| two misfitting items, the others | .06 | .10 | .09 | .13 |

The statistic was chosen with these data, so new data have to confirm it. Its level and power with 99 refitted datasets are not
known, because the simulated datasets of part 2 were not stored.

**Added on 2027-01-01:** the critical values of the true model are too favourable for `max20`. In the pilot of
`../item-fit-confirm/`, whose reference comes from the fitted model, it finds the misfitting item about as often as
`chi_post` (.47 and .48 with N = 300; with the critical values of the true model .58 and .50 in the same designs). The reason
is given there. Part 1 is slightly too favourable for the other statistics from the posterior distribution as well, but only
with ordinal items: in the conditions that both parts share (`quadratic` and `ceiling`) they have .03 to .06 less power in
part 2. For the current statistic the two parts agree.

## How to run

From the repository root. Settings are environment variables, described in the headers of the scripts. Only lavaan is needed;
lavDiag is not used.

```sh
Rscript dev/simulations/item-fit-statistics/check.R                             # checks of the code, under a minute
SIM_CELLS=^p1_ SIM_PLAN=table Rscript dev/simulations/item-fit-statistics/chunk_plan.R   # lists the cells
SIM_OUT=results_local SIM_CELL=p1_one06_ord_N300 SIM_FROM=1 SIM_TO=50 SIM_WORKERS=4 \
  Rscript dev/simulations/item-fit-statistics/run_chunk.R                       # a trial: 50 datasets per condition
SIM_OUT=results_local SIM_DATASETS=50 Rscript dev/simulations/item-fit-statistics/summarise.R
```

On GitHub with `.github/workflows/item-fit-study.yaml`; the steps and limits are described in
`../item-fit-reference/README.md`, "Running on GitHub Actions". The parts are run separately, 30 and 132 jobs. `datasets` is
the largest number per cell and condition and must be 1000 for part 1: the default of the workflow, 300, would cut the
datasets with the correct model.

```sh
gh workflow run item-fit-study.yaml --ref <branch> -f study=item-fit-statistics -f cells='^p1_' -f datasets=1000 \
  -f chunk=1000 -f lavaan=cran -f out=results_part1
gh workflow run item-fit-study.yaml --ref <branch> -f study=item-fit-statistics -f cells='^p2_' -f datasets=1000 \
  -f chunk=100 -f lavaan=cran -f out=results_part2
```

| File | Content |
|---|---|
| `common.R` | cells, data, statistics and analysis of one dataset; uses the generator, the fit and Q1 of `../item-fit-reference/` |
| `check.R` | checks of the code: plain loops, lavaan, numerical derivatives, all response patterns, workers |
| `chunk_plan.R`, `run_chunk.R` | the study in chunks |
| `summarise.R` | puts the chunks together, writes the tables, prints the main rates and the numbers for the rules |
| `<out>/p1_rates.csv`, `<out>/p2_rates.csv` | rates by design, condition and statistic (columns: header of `summarise.R`) |
| `<out>/p1_unplanned.csv` | `max20` and `max20_a`, added after the run |
| `<out>/p2_seeds.csv` | the current statistic with six sets of draws |
| `<out>/timing.csv`, `<out>/failures.csv` | seconds and versions; datasets that were not analyzed |

The files with the results of single datasets (`<out>/chunks/*.rds`) are not tracked (`dev/decisions.md`, entry 24). Those of the
stored run are in `simulation-results/item-fit-statistics/` of the main checkout. `common.R` has changed since then: `fs_max()` is
new, and `fs_forms()` was split into functions without a change of its results. `summarise.R` therefore says that the chunks were
computed with another version of the code; it gives the same `p1_rates.csv`.

## Limits

- One factor, complete data, one group, and models without correlated errors.
- One size for each kind of misfit, and at most two misfitting items.
- p-values from 99 datasets are multiples of .01. This costs all candidates of part 2 some power.
- With a skewed factor the scores $l$ of the data lie far from those of the reference, so the regression of the adjusted
  statistics is extrapolated. With 99 datasets their p-values then depend much on the random numbers: in a check with
  $l_3$ about 5 standard deviations away, `S2a` of one item had .08 with one reference and .24 with another.
