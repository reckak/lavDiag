# lavDiag (development version)

### Tests of equality constraints: `constraint_tests()`

* New function `constraint_tests()`. It tests every set of parameters that a model holds equal, for
  example the loadings and intercepts of a multi-group model with `group.equal`, or parameters with
  the same label. `modification_indices()` does not list these parameters.
* Each set has one score test, also with three or more groups, so the result does not depend on
  pairs of groups with the first one. The p-values are corrected for multiple testing (Holm by default).
  Fits with robust standard errors or a scaled test use the scaled statistic.
* The column `epv` contains the values that the parameters are expected to have if only this set
  were released, by group or by parameter.
* `free` tests releases of your choice instead: each element of the list is one release with one joint
  test, for example `free = list(c("x3 ~ 1", "x7 ~ 1"), "visual =~ x3")`. A data frame with the columns
  `parameter`, `group` and `release` also releases parameters in some groups only. Parameters that are not
  released stay equal to each other.
* `refit = TRUE` also fits the model without the equalities of each row and adds the chi-square
  difference test (`x2_refit`, `p_refit`, `p_refit_adjusted`) and the estimates of the refitted model
  (`est_refit`). Use it if a parameter changes much after its release, because the score test and `epv`
  only extrapolate from the fitted model. For MLR and MLM fits the difference test uses the method
  `"satorra.2000"` of `lavaan::lavTestLRT()`, as in `compare_fit()`.
* Sets whose release gives a model that is not identified have no test, with a warning. The same
  holds if `lavaan::lavTestScore()` is numerically inaccurate, which can happen with variables
  on very different scales. A fit with an estimate at a bound is an error.

### Plot of the tests of equality constraints: `constraint_plot()`

* New function `constraint_plot()`. It shows the sets of equal parameters with the smallest p-values of
  `constraint_tests()`: the test statistics with the critical value of one test (`y = "x2"`), or the expected
  value of every group or parameter minus the common estimate (`y = "epv"`), which shows which group
  differs and in which direction. Filled points are significant after the correction for multiple testing.
* If the tests have different degrees of freedom, the plot shows the chi-square value with 1 degree of
  freedom that has the same p-value, so that all tests can be compared with one line. The title of the axis
  says so.
* `free` and `refit` work as in `constraint_tests()`. With `refit = TRUE` the plot shows the chi-square differences
  or the estimates of the refitted models.
* `interactive = TRUE` returns an HTML widget with tooltips, as in `modification_plot()`.
* `alpha` sets the significance level of the dashed line and of the filled points (default `1 - level`).

### Fit of single items: `item_fit()`

* New function `item_fit()`. It tests for every item, and in multi-group models for every
  group, whether the responses follow the item curve of the model. The observed and expected values of
  the item are compared in bins of its latent variable, given the answers of every case to all items of this
  latent variable. The p-values are corrected for multiple testing (Holm by default, within each group).
* `test = "sum"` (default) adds up the squared residuals of the bins. `test = "max"` takes the largest standardized
  residual and always agrees with the band of `item_fit_plot()`. Neither needs to fit the model again, so the result is
  there within seconds.
* In simulations both tests kept their level, also with two groups, equality constraints, missing values, and continuous and ordinal
  items together. With 200 cases they find little. The help page has a table with the power by size and shape of the misfit.
* Items that nearly all cases are expected to answer alike are not tested (`NA`, with a warning).
* A skewed latent variable lets the test flag many items that follow the model. `item_fit()` tests the skewness of every
  latent variable and warns with the estimate; all results are in the attribute `lavdiag_item_fit_skewness`.
* The column `rmsd` contains the distance between the observed and the model curve in the units of the item. It serves to compare
  items of the same kind within one model and sample. It is smaller than the true distance, is above 0 also for items that
  follow the model, and has no cutoff.
* Models with cross-loadings, with correlated residuals of items of the same latent variable, or with fewer than three items of a
  latent variable still get an older test, with a message: the statistic Q1 with datasets that are simulated from the
  model and to which the model is fitted again. This is temporary. The arguments `n_sim`, `n_bins`, `n_draws`, `plan`, `workers`,
  `cluster` and `progress` are only used for these models.
* New function `item_fit_plot()`. It shows where an item deviates: the mean residuals of the item in
  the bins, one panel per item and group, with the p-values above. By default the band covers all bins of a
  panel at once (`band = "simultaneous"`); `band = "pointwise"` covers one bin at a time. With `test = "sum"` the band and the
  p-value can disagree. `common_x = TRUE` gives all panels the same x axis, for
  items with the same response scale.

### Fit of single persons: `person_fit()`

* New function `person_fit()`. It tests for every person whether the answers fit the model. The
  distance (`d2`, the squared residual-based Mahalanobis distance) is large if the answers of a person
  contradict each other according to the model, for example because of careless answers, not if the
  person has extreme factor values.
* With continuous indicators the p-values come from the chi-square distribution. With ordinal and mixed
  indicators a person is compared with persons simulated from the model: by default with those with similar
  factor scores (`reference = "conditional"`), so that persons are treated equally whatever their
  scores, or with all of them (`reference = "marginal"`), which finds more careless persons if the items
  have few or skewed categories, but is not equally strict at all scores. The function measures this for
  the model with the simulated persons and warns, with the numbers, if it is marked.
* `refit = TRUE` fits the model again without the persons with p-values up to 0.01 and tests all persons
  with the new estimates, until the flags settle. Careless persons distort the estimates and so hide
  themselves: with 30% of them, one fit found about half and fitting again more than 80% in simulations. The
  column `removed` shows without whom the model was fitted.
* The p-values are not corrected for the number of persons by default, because a correction would cost
  most of the power; `p_adjust` changes this. A flag gives no reason and is no ground for removing a
  person. See the help page.
* The function warns if the model treats items with at most 10 different values as continuous, because the
  chi-square distribution does not fit if they are ordinal.
* New function `person_fit_plot()`. It shows which answers of a person do not fit: every answer next to what
  the model expects given the other answers of the same person. `type = "detail"` has one panel per person, with
  the probabilities of the answers as colors or heights (`probability`) and filled points for answers outside the
  95% range (`range` chooses its definition for ordinal items). `type = "overview"` has one row per person and one
  column per item, colored by the deviation from the expected answer; `show_observed`, `show_expected` and
  `bold_observed` choose the numbers in it. For the plot, the result of `person_fit()` keeps **the answers of all
  persons**, their factor scores and the estimates in the attribute `lavdiag_person_fit_model`.
* `person_fit_plot(type = "scatter")` shows everybody who was tested as a point, after Yuan and Hayashi (2010). The higher
  the point, the more unusual the answers; the further to the right, the more extreme the factor scores, over all factors at
  once. Two dashed lines (`level`) separate persons with unusual answers, persons with extreme scores, which are no misfit,
  persons with both, and all others. The 10 persons with the smallest p-values are red; `n` and `persons` choose others. Their
  rows in the data are next to the points in the static version and only in the tooltips of the interactive one; `show_rid`
  changes this.
* `person_fit_plot(interactive = TRUE)` returns an HTML widget with tooltips (needs the package ggiraph). They show
  the probability of every category with the observed one in bold or, for continuous items, the observed and the
  expected answer and the probabilities of a lower and a higher one. In the overview they show the difference
  between the observed and the expected answer, in the units of the item and in standard deviations, and in the scatter
  plot the distances with their p-values and the scores on the single factors. `labels` adds the labels of the items
  (scatter plot: of the factors) and, from data imported with haven, those of the categories.

### Precision of factor scores and sum scores: `score_precision()`

* New function `score_precision()`. It shows for every value of a factor how precisely a factor score and the
  sum (or mean) of the items measure it, from the estimates of the model: information, standard error on
  the scale of the factor, conditional reliability, and the share of the information that the sum keeps. For the sum
  it also gives the expected points and their standard error. It works for continuous, ordinal and mixed items and for
  several groups.
* The precision of the scores as a whole is printed above the table: the squared correlation of each score with the
  factor, and the reliability of the sum score (Green & Yang, 2009). If factors are correlated, regression and EBM
  scores also use the items of the other factors. Their squared correlation with the factor is in a column of its own,
  `r2_all_items`. The curves and `r2_factor` are for the items of the factor, as in ML and Bartlett scores.
* New function `score_precision_plot()`. It shows the standard errors of both scores over the factor.
  `secondary = "reliability"` or `"information"` adds an axis on the right that reads the same curves on that scale.
* The curves take the model as right and its parameters as known, which favors factor scores somewhat, most of
  all in small samples; see the help page. Factors whose items also load on another factor, and ordinal items with
  residual covariances, are not supported.

### Modification indices with p-values and power: `modification_indices()`

* New function `modification_indices()`. It returns the modification indices and expected
  parameter changes (EPC) of `lavaan::modindices()` as a tibble and adds p-values, p-values
  corrected for multiple testing (Holm by default, within each group), and standard errors
  and confidence limits of the EPC.
* It also adds the power of each test to detect a misspecification of the size `delta`, and
  the decision that Saris, Satorra and van der Veld (2009) derive from significance, power
  and the size of the EPC. The defaults of `delta` (0.4 for loadings, 0.1 for regressions
  and covariances) and of `high_power` (0.75) are their suggestions.
* `level` is the confidence level of the limits and `alpha` the significance level of the tests
  behind the power and the decision (default `1 - level`), so one can change without the other.
* All added columns use the scaled index (`mi_scaled`) if lavaan returns it, that is for fits
  with robust standard errors or a scaled test. The power therefore differs from
  `lavaan::modindices(power = TRUE)` for such fits, which uses the unscaled index. For ULS
  and DWLS fits without either, the added columns except `delta` are `NA`, with a warning.

### Plot of the largest modification indices: `modification_plot()`

* New function `modification_plot()`. It shows the parameters with the largest modification
  indices (`y = "mi"`), with the critical value of one test as a dashed line, or with the
  largest absolute standardized expected parameter changes (`y = "epc"`), with confidence
  intervals and marks at `delta`. All numbers are those of `modification_indices()`.
* Filled points are significant after the correction for multiple testing. The correction
  covers all parameters of the table, not only the `n_max` that are shown. Multi-group models
  have one panel per group.
* `level` is the confidence level of the intervals and `alpha` the significance level of the
  dashed line and of the filled points (default `1 - level`).
* The y axis always includes zero. `abbreviate = TRUE` or a number of characters shortens long
  names of variables in the labels.
* For ULS and DWLS fits without robust standard errors or a scaled test, the plot shows no
  critical value, no intervals and no significance, with the warning of
  `modification_indices()`.

### Path diagram with modification indices: `plot_cfa_mi()`

* New function `plot_cfa_mi()`. It draws the diagram of `plot_cfa()` and adds the modification
  indices of the model as further lines, with the numbers of `modification_indices()`. The color
  shows the sign of the expected parameter change, the width its index or its standardized size.
* Three controls above the diagram choose what is shown. Positions, zoom and changes made with the mouse stay.
  * *Model*: the lines of the model are shown, faded, or hidden. Faded lines are dashed, have one width and no values.
  * *Added lines*: the index, the standardized expected change, the equality constraints, or none.
  * *Nonsignificant*: these lines are hidden, shown, or shown with their values.
* Indices that are significant after the correction for multiple testing are opaque and have their
  value on the line. The others are pale. Tooltips show the p-values, the
  change with its confidence interval, the power and the decision.
* For models with equality constraints, the choice *Constraints* shows the results of `constraint_tests()` on
  the lines of the equal parameters. The color shows whether the value in this group is expected to be higher or
  lower than the common estimate if the set were free, the width the test statistic, and the value on
  significant lines the expected difference. `constraints = FALSE` skips these tests.
* The text below the diagram explains the lines, the correction for multiple testing and which
  parameters `op` selected.
* `level` is also the confidence level of the intervals of the model, in the tooltips and, with `ci = TRUE`,
  on the lines. `alpha` is the significance level of the indices and of the tests of equal parameters
  (default `1 - level`), so a stricter one does not widen these intervals.
* It accepts all arguments of `plot_cfa()`, whose interface and results do not change. A layout that was
  saved with the button *R code* works in both functions.

### Comparison of models: `compare_fit()`

* New function `compare_fit()`. It puts the fit of two or more models in one tibble, for example of the
  models of a measurement invariance analysis: chi-square test, CFI, TLI, RMSEA, SRMR, AIC, BIC, the largest
  absolute residual correlation and the number of significant ones. `lavaan::lavTestLRT()` tests the
  difference between nested models. For MLR and MLM fits it uses the method `"satorra.2000"`, not lavaan's
  default, which rejected too many correct models in simulations with heavy-tailed data.
* Each model is compared with the previous one or with the first one (`reference`). The rows keep the
  order of the arguments.
* All models get the same variant of CFI, TLI and RMSEA (robust, scaled or standard), given in the column
  `variant`.
* Models that differ in the data, the variables, the estimator, the treatment of missing values, the mean
  structure or the fixed covariates are an error. Models that are not nested have no chi-square difference test.

### `hopper_plot()`: significant pairs, zero on the y axis, order of the groups

* **The plot of `hopper_plot()` looks different from the one in version 0.1.0**, also with the
  default arguments. The pairs that are shown and their residual correlations are the same.
  * Points are filled if the residual of the pair is significant after the correction for
    multiple testing, and open otherwise. The p-values are those of `resid_cor()`, corrected for
    all pairs of the group.
  * A caption says what the filled points mean, with the method of correction and the number of
    tests.
  * The y axis always includes zero.
  * The panels of a multi-group model are in the order of the groups in the model, not in
    alphabetical order.
  * The points are a little smaller.
* New argument `p_adjust` (default `"holm"`): the method of correction, as in `resid_cor()`.
  `level` now also sets the significance level of the points, `1 - level`.
* New argument `abbreviate` for short names of the variables, as in `modification_plot()`.
* The argument `sep` has no effect any more.
* `resid_qq()` now also shows the panels of a multi-group model in the order of the groups in the
  model. Nothing else in this plot changes.

### Interactive plots with tooltips: `hopper_plot()`, `modification_plot()`, `resid_qq()`

* New argument `interactive`. `TRUE` returns an HTML widget instead of a `ggplot2` object. A
  tooltip at each point shows the full names of the variables, the group and the rounded
  statistics of `resid_cor()` or `modification_indices()`, with a reference band also its median
  and limits. The abbreviations in the tooltips are explained on the left below the plot. The
  default, `FALSE`, returns a `ggplot2` object as before.
* New argument `labels` for the labels of the variables in the tooltips: a data frame whose
  columns have the attribute `"label"` (as in data imported with haven), or a named character
  vector.
* The interactive version needs the package ggiraph, which is only suggested.
* The *p* in the captions of the three plots is italic, as APA style asks for, also in the static
  plots. The text of the captions does not change.

### `plot_cfa()`: tree as the default, curved covariances, variances, intercepts and tabs for groups

* **The default diagram of `plot_cfa()` looks different now.** It is the usual tree of a CFA, with the
  factors in one row above their items. `layout = "auto"` gives the former arrangement. Models
  without latent variables keep it by default.
* New argument `layout`. The default `"tree"` draws the usual path diagram: items in one row in the order of the
  model, factors above them, factors of a higher order and observed predictors in further rows.
  `"circle"` puts the variables on a circle, and a data frame with `id`, `x` and `y` sets the
  coordinates. `"auto"` uses the same algorithm as before.
* New argument `direction` for the tree: the items are below the factors (`"down"`), above them
  (`"up"`), or to the right or left of them.
* New argument `curvature` for the arcs of the covariances, separately for those between latent
  variables (`factors`) and all others (`residuals`). These arcs are symmetric.
* New argument `variances`. `"loops"` draws the variances as double-headed arrows from a variable to
  itself. `"nodes"` draws the residual variances as circles, which the residual covariances then
  connect; the variances of exogenous variables stay loops.
* New argument `intercepts`. `TRUE` draws the intercepts as triangles that contain "1", except those that the
  model fixes to 0. `part_labels = c(intercept = "")` empties the triangles.
* New argument `covariances`. `FALSE` leaves out the covariances between different variables.
* New argument `groups`. `"tabs"` returns one diagram for all groups of a multi-group model, with a
  tab for each group. Positions, zoom and pan stay when the group changes, and a node that is
  moved in one group moves in all others too. The default `"separate"` returns one diagram per
  group, as before.
* New argument `colors`: two colors for the lines of positive and of negative loadings, regressions
  and covariances, e.g. `c("steelblue4", "firebrick")`. Both are black by default.
* New usual sizes, which fit the grid of *Show grid*: latent variables are circles of 100 units, whatever their label is, observed variables
  boxes of at least 100 x 50, and residuals circles of at least 50. In the layout `"tree"`, all variables are on the grid, so the
  distances changed a little. In `"auto"`, they are larger by a quarter, as the nodes need more room.
* New argument `text_fit`: what changes if a text does not fit into a node of the usual size, the node (`"grow"`) or the font
  (`"shrink"`). By default, observed variables and residuals grow, and latent variables and intercepts keep their size, e.g.
  `text_fit = c(latent = "grow")` for long labels of factors.
* A variable that is moved with the mouse takes its residual and its intercept along. Several nodes
  can be moved together: select them with Shift and a click, or draw a rectangle around them while
  you hold Shift.
* The values of loadings and regressions are at the middle of the visible line. They were closer to
  its start, which was most apparent on short lines, where a variable could even cover them.
* Values that would overlap move apart along their lines, to the closest free place. All others stay where they were.
* Covariances are solid lines with two arrowheads, no longer dashed. Dashed lines are only in `plot_cfa_mi()`, for
  lines of the model that do not show results.
* A thin frame shows where the drawing area ends.
* Lines can be edited with the mouse too: drag a value to move it along its line (with stops at 0.1, 0.25, 0.5, 0.75 and
  0.9), a line to change its
  curvature or to let it lean to one of its ends, and the loop of a variance to move it around the variable. A double click restores the
  line. The diagram looks the same as before until something is dragged.
* The start and the end of a line can be dragged along the border of the variable, with stops in the middle of each
  side and at the corners of a box, and every 45 degrees on circles and ellipses. The places stay when the variable, the group or the view changes, and they are part of the SVG file and of the R
  code: `edges` in a list for `layout` has the optional columns `from_angle` and `to_angle`.
* The look of single elements can be changed by hand, also in `plot_cfa_mi()`. A click on a variable, a residual, an
  intercept or a line opens the panel *Override global settings*. It changes the label,
  shape, size, font, border and fill of nodes, several of them together if you like, and the color, width and
  opacity of lines. The value of a line can be hidden or get another font, background or angle, but it stays the
  estimate of the model. With `export = FALSE`, there is no panel.
  * These changes come before `node_labels`, `node_style` and the other arguments, and stay when the group or the
    view changes. They are part of the SVG file and of the R code.
  * `nodes` and `edges` in a list for `layout` have new optional columns for them, e.g.
    `list(nodes = data.frame(id = "x1", fill = "gold"))`. `nodes` then needs no coordinates.
* In trees to the right or left, the arrows of the loadings end in the middle of the side of the boxes. Before, they
  pointed to the center, so the outer ones ended at the upper or lower side of wide boxes. This also holds for the
  added loadings of `plot_cfa_mi()`, and for layouts that were saved as R code from such a tree before.
* In the same trees, covariances and regressions between boxes of one column, such as residual covariances, all start
  and end in the middle of the free side. Before, they left close boxes at the upper and lower side. The arcs are
  higher, longer ones more than shorter ones, and pass beside the boxes between their ends. An arc that is dragged to the
  other side changes its ends too. Loops and intercepts of these boxes make room for the arcs.
* Curves have no limits: the argument `curvature` takes any number from 0, `curvature` and `skew` of single
  lines in a list for `layout` any number, and a line can be dragged as far as you like.
* New arguments `stars` and `ci`. `TRUE` adds stars for the significance and the confidence interval to
  the values of loadings, weights, regressions, covariances, loops of variances and intercepts, with an
  explanation below the diagram. `star_levels` sets the significance levels of the stars, and `level` the
  confidence level of these intervals and of those in the tooltips. Both also take the operators of the
  parameters that get them, e.g. `stars = c("=~", "~"), ci = "=~"`.
* New argument `value_size`: the font size of the values on the lines, e.g. for small windows. In
  `plot_cfa_mi()` it applies to the values of the added lines too.
* New arguments `digits`, the number of decimal places in the diagram (0 to 4, default 2), and `drop_leading_zero`, which writes
  `.56` instead of `0.56`, for all numbers or by operator, e.g. `drop_leading_zero = c("=~", "~~")`. They
  apply to values on lines and in nodes, to confidence intervals, and in `plot_cfa_mi()` to the added lines. Tooltips have at
  least two decimal places and keep the zero.
* New arguments for the same values, also in both functions: `value_style` (`"bold"`, `"italic"` or `"bold.italic"`),
  `value_background`, the opacity of the white background, from 1 (opaque, as before) to 0 (none), and `value_angle`, an
  angle in degrees or `"along"` for values that are parallel to their lines and never upside down.
* New argument `value_place`: the values of residual variances (`variances = "nodes"`) can be on their arrows instead of in
  the circles, with stars, intervals and all settings of other values, and those of intercepts in the triangles instead of
  on the arrows. New argument `part_labels`: the text in nodes whose value is on the arrow, by default `"e"` for
  residuals and `"1"` for intercepts; `""` leaves them empty. The traditional form of a path diagram is
  `plot_cfa(fit, variances = "nodes", intercepts = TRUE, value_place = "line")`.
  A function gives each node its own label. Both arguments also work in `plot_cfa_mi()`.
* New argument `node_labels`: own labels of the variables, e.g. `c(visual = "Visual\nability", x1 = "Cubes")`,
  or a function such as `toupper`. They are not abbreviated. Tooltips, warnings and the R code of the layout keep
  the names of the model. Own labels can have `*italic*` and `**bold**` text, `~subscripts~` and `^superscripts^`.
* New argument `node_style`: shape (circle, ellipse or box), size, font (size, style and color), border and colors of latent variables,
  observed variables, residuals and intercepts, e.g.
  `list(latent = list(shape = "ellipse", width = 140, height = 70), observed = list(font_size = 20))`. In
  the layouts `"tree"` and `"circle"` large nodes get more distance.
* The tooltips of the variables say *Resid. Var* for endogenous variables and *Var* for all others, not *(Resid.) Var*
  for both.
* A click or a drag beside a circle, in the corner of the square around it, no longer hits the circle.
* New argument `scale_lines`. It says whether the width, the opacity, both (as before) or neither shows the
  size of the estimates, for all lines or by operator, e.g. `c("=~" = "both", "~~" = "none")`.
* The help page said that the width and opacity of the lines show the standardized estimates. They show the
  displayed ones, so with `standardized = "none"` they depend on the units of the variables.
* New button *Center* in both functions. It centers the diagram and zooms so that everything that is shown just
  fits into the window, also after changes with the mouse. The diagram then follows changes of the window size until
  you move or zoom it.
* New argument `export`. `TRUE`, the default, adds buttons for editing the diagram and saving it with all
  changes made with the mouse (`FALSE` was the default in earlier development versions):
  * *Add text* and *Add arrow* insert annotations, and *Select all nodes* selects all variables, residuals and intercepts, see below.
  * *Reset layout* brings back the arrangement in which the diagram was drawn; *Undo reset* takes this back. Looks, edited values and
    annotations stay.
  * *Show grid* turns a grid on and off to which variables, curves, the ends of lines and values snap when they are
    moved. The grid is not saved. The new argument `grid` sets its units: `c(step = 10, major = 5)` are lines every 10
    units (25 by default), every fifth one darker (every fourth by default).
  * *SVG* saves it as a vector graphic, which visNetwork cannot do.
  * *R code* shows its layout as R code. `layout` accepts the list in this code, so an edited diagram
    can be reproduced in a script. The list can also be written by hand, e.g. to change the curvature
    of a single line.
* The values in the diagram can be edited: a click on a line, a residual or an intercept opens the panel, whose field *Value* takes any
  text, also with Markdown. The panel warns before the first edit, and a red note below the diagram says that there are edited
  values and shows which. The SVG does not mark them. The element `values` of a list for `layout` saves the texts, e.g.
  `layout = list(values = data.frame(edge = "f =~ x1", text = "0.70^a^"))`, with the column `group` for several groups.
* Text boxes can be added to the diagram with the button *Add text* and edited like variables: text with Markdown,
  alignment, size (the text is broken into lines at a given width), shape, font, border and fill. They are in the SVG, and the
  element `texts` of a list for `layout` saves them, e.g. `layout = list(texts = data.frame(text = "A *note*", x = 0, y = 100))`.
* Arrows that are no part of the model can be added with the button *Add arrow*. Their ends and curvature can be dragged, and color, width,
  opacity, type of the line and heads can be changed. The element `arrows` of a list for `layout` saves them, e.g.
  `layout = list(arrows = data.frame(from_x = 0, from_y = 100, to_x = 0, to_y = 30))`.
* Arrows can be linked with a text box, with the button *Add arrow* in its panel or by dragging their start onto it. They then start
  at the border of the box and follow it. In `layout`, the column `from_text` has the row of the text box.
* Several nodes that are selected with Shift or with the button *Select all nodes* can be lined up one below the other or side by side with
  two buttons in the panel. The button *Reset position* moves selected nodes back to the place where they were drawn.
* The pointer is a hand over everything that can be moved, also over variables, residuals and intercepts.
* **The coordinates are now reproducible.** They were random and differed between two calls with the
  same model. `set.seed()` therefore no longer changes them, and `plot_cfa()` no longer uses random
  numbers of the session.
* The common layout of a multi-group model now takes the paths of all groups into account, not only
  those of the first group.
* With `layout = "auto"`, only the positions and sizes of the nodes differ from version
  0.1.0, apart from the bug fixes below (arrows of regressions, variables that a group does not have,
  tooltips).
* New dependency: `htmlwidgets`, which visNetwork requires anyway.

### Reference band for residual correlations: `resid_reference()`, `hopper_plot()`

* New function `resid_reference()`. It compares the `n_max` largest absolute
  residual correlations (Bentler type) with those that a correct model
  produces by sampling error alone, and returns for each rank the observed
  value, the median and a pointwise and a simultaneous upper limit, and the
  p-value of a joint test of all ranks (a one-sided global envelope test,
  Myllymäki & Mrkvička, 2024). The reference is drawn from the asymptotic
  distribution of the residuals (Maydeu-Olivares & Shi, 2017) without
  refitting the model. In multi-group models the test is joint over all
  groups.
* The table also has the p-value of the largest residual alone, `p_largest`, and the caption of
  `hopper_plot()` gives both p-values if there is a reference. In simulations the joint test had more power
  if the misfit was spread over many pairs, for example with omitted cross-loadings, and the largest residual
  if one residual covariance was omitted. `p_value`, the p-value of the joint test, is the one that agrees
  with the band. Choose one of the two before you look at the results, or compare each with half the level:
  using whichever is significant rejected up to 8.6% of the correct models at the level 5%.
* `hopper_plot()` gets the arguments `reference = c("none", "robust",
  "normal")`, `band = c("simultaneous", "pointwise")`, `level`, `n_draws` and
  `seed`, which add this reference to the plot as a shaded band with a dashed
  median, and `cutoff`, which draws a horizontal guide line (for example at
  0.10) with or without a band. The default is `reference = "none"`.
* The reference is based on `n_draws = 10000` simulated vectors of residuals by
  default, in `resid_reference()`, `hopper_plot()` and `resid_qq()` (below). The
  limits and p-values vary a little between runs; `seed` makes them reproducible.
* `reference = "robust"` does not assume normal data and covers continuous,
  ordinal, mixed and incomplete data. In simulations it kept the nominal level
  and was conservative for non-normal continuous data, especially in large
  models.
  `reference = "normal"` is classical normal theory with the expected
  information matrix at the fitted model, whatever information matrix or
  robust ML estimator the fit uses. It is valid for normal continuous data only;
  with heavy tails it rejects most correct models. The help page of
  `resid_reference()` describes the evidence, the limitations and the supported
  models.
* New last argument `information = c("expected", "observed")` of
  `resid_reference()` and `hopper_plot()`: the type of information matrix that
  `reference = "robust"` uses for ML fits. The default is now the expected
  information for every fit. **This changes the results** compared with earlier
  development versions for models that lavaan fits with the observed information
  (`estimator = "MLR"`, `missing = "ml"`): their limits are lower, most of all in
  small samples with many indicators. The observed information made the limits too
  high in simulations with correct models. `information = "observed"` gives the
  previous results. Other fits, the residuals and the standard errors and
  z-statistics of `resid_cor()` do not change.
* With missing values and `missing = "ml"`, the expected information assumes that
  the values are missing completely at random (Savalei & Rosseel, 2022).
  `resid_reference()` and `hopper_plot()` therefore warn (class
  `lavdiag_mcar_warning`), with `reference = "robust"` as well as `"normal"`;
  compare the result with `reference = "robust", information = "observed"`.
* If the requested reference is not available for a model, the error of
  `resid_reference()` and `hopper_plot()` gives the reason and a call that works for this
  model, or says that the model has no reference. To save time, the search for this call
  leaves out the last check of a reference, the comparison of its standard errors with those
  of lavaan. In rare cases, for example with variables in very different units, the
  recommended call can therefore still stop at this check.

### Reference band for the Q-Q plot of residual z-statistics: `resid_qq()`

* `resid_qq()` gets the arguments `reference = c("none", "robust", "normal")`,
  `level`, `n_draws`, `seed` and `information`. With a reference, the plot shows
  where the lowest and the highest 10% of the points of each group would lie if the
  model were correct: a shaded band per tail, a dashed line for the median and, in
  the caption, the p-value of a joint test of these points (two-sided global
  envelope test, Myllymäki & Mrkvička, 2024). The reference is the one of
  `resid_reference()`. The default `reference = "none"` gives the same plot as
  before.
* The mean of the points of a group is removed before the comparison. In simulations a
  test of all points without this step rejected up to a third of the correct models
  with 30 ordinal indicators. With `reference = "robust"` the test kept the nominal
  level; it was conservative for heavy-tailed data. The help page describes the
  evidence and the limitations. For a single omitted residual covariance,
  `hopper_plot()` had more power.
* `reference = "normal"` is available in `resid_qq()` only for ML fits without missing
  values whose standard errors are not robust and use the expected information matrix
  (lavaan's default for complete data). It is an error for fits with robust standard
  errors (such as `estimator = "MLR"`), with missing values (`missing = "ml"`) or with
  the observed information matrix (`information = "observed"`, and `missing = "ml"`
  even if no value is missing), because the z-statistics of these fits do not match
  this reference: in simulations with 30 normal indicators it rejected up to 49% of
  the correct models. `hopper_plot()` and `resid_reference()` (with its default
  `plot = "hopper"`) still accept it. As in these functions, the error names a call that
  works for the model, if there is one.
* New last argument `plot = c("hopper", "qq")` of `resid_reference()`. With
  `plot = "qq"` it returns the numbers that `resid_qq()` draws for the same arguments
  and the same `seed`: one row per point of the Q-Q plot with its coordinates, the
  median, the limits of the points in the two tails, and the p-value of the test. The
  default `"hopper"` returns the table of the largest residual correlations, as before.

### Less computing time for residuals: `resid_cor()`, `resid_corrplot()`

* `resid_cor()` no longer lets `lavaan::lavResiduals()` compute summary statistics that
  lavDiag does not use. In our timings with 30 indicators it took about 40% less time, for
  example 5.6 instead of 9.7 seconds with 5% missing values and `missing = "ml"`.
  `resid_qq()`, `hopper_plot()` and `resid_reference()` use these residuals and are faster
  as well. The results do not change.
* `resid_corrplot()` requests only the residuals, which it draws, and no standard errors.
  It now takes hardly any time for large models, and it works for models fitted with
  `se = "bootstrap"`, for which it stopped with an error of lavaan.

### p-values of residual correlations: `resid_cor()`

* The table of `resid_cor()` has two new columns after `z`: `p_value`, the two-sided p-value
  of the z-statistic, and `p_adjusted`, the same p-value corrected for multiple testing.
  The other columns and their values do not change.
* New last argument `p_adjust`: the method of the correction, one of those of
  `stats::p.adjust()`. The default is `"holm"`; `"none"` turns the correction off. In
  multi-group models the p-values are corrected within each group.

### Types of residuals: `resid_cor()`, `resid_corrplot()`

* The argument `type` of `resid_cor()` and `resid_corrplot()` now takes `"cor.bentler"`
  (the default, as before), `"cor.bollen"`, `"cor"` and `"raw"`. Three of the five values
  that were listed before never worked: `"cor.sample"`, `"cov"` and `"cov.sample"` are not
  types of `lavaan::lavResiduals()` in any version of lavaan on CRAN that has this function
  (0.6-3 to 0.7-4), so every call with them stopped with lavaan's error `unknown argument
  for type`. They are removed. A call with one of them now stops with an error of lavDiag
  that names the values that work; for `"cov"` it recommends `"raw"`.
* New value `"raw"`: residual covariances, the observed minus the model-implied
  covariances. The table of `resid_cor()` keeps its columns for every type, so these
  residuals are in `cor` and `abs_cor` too. `resid_corrplot()` draws them on their own
  scale, not as correlations.
* New value `"cor.bollen"`: residual correlations for which the observed and the
  model-implied covariance matrix are each turned into a correlation matrix of its own
  (for `"cor.bentler"` both are divided by the observed standard deviations). `"cor"`, as
  before, is the short name of lavaan for `"cor.bollen"`, and for `"cor.bentler"` if the
  model was fitted with `mimic = "EQS"`.
* The results of the calls that worked before (`"cor.bentler"` and `"cor"`) do not change.
  `hopper_plot()`, `resid_qq()` and `resid_reference()` use the Bentler type and are not
  affected.
* Any other value of `type` stops with an error that names the argument and the values
  that work.
* The help page of `resid_cor()` now describes the order of the rows as it is: by
  decreasing absolute residual, in multi-group models within each group, with the groups
  in the alphabetical order of their labels. It said that the rows were sorted by pair.
  The order itself did not change.

### Residuals of models with covariates: `resid_cor()`, `resid_corrplot()`, `resid_qq()`, `hopper_plot()`

* These functions now support models fitted with `conditional.x = TRUE`, the default of lavaan for
  ordinal items with exogenous covariates. Before, they stopped with errors such as "'data' must be of a
  vector type, was 'NULL'". `compare_fit()` supports them too.
* For these models `resid_cor()` has a new column `kind`. The rows `"correlation"` (or `"covariance"`) are residuals
  of two variables given the covariates; the rows `"slope"` are residuals of the slopes of a variable on
  a covariate, which can show an omitted direct effect. The tables of other models are unchanged.
* `hopper_plot()` and `resid_qq()` show both kinds and say so below the plot. `resid_corrplot()` shows the
  variables without the covariates.
* `resid_reference()` and the reference bands are still not available for these models. The error now
  recommends to refit the model with `conditional.x = FALSE`.

### Plausible values: `plausible_values()`

* New function `plausible_values()`. It draws plausible values: random draws
  from the posterior distribution of the latent variables given each case's
  responses, with the model parameters fixed at their estimates (Mislevy,
  1991). Under a correct model a plausible value and the responses have the
  joint distribution of the latent variable and the responses, which point
  scores do not have; this makes plausible values suitable for diagnostics
  of item curves, especially for short ordinal scales.
* Continuous indicators: exact draws from the normal posterior (mean and SD
  of lavaan's regression scores and their standard errors). Ordinal and
  mixed indicators: a Gibbs sampler with data augmentation (Albert & Chib,
  1993), one chain per group for all cases, with `burnin` (default 100) and
  `thin` (default 30). Supports one or several groups, the `"delta"` and
  `"theta"` parameterizations, residual covariances and missing data; cases
  with every indicator missing get `NA`.
* The result has the layout of `factor_scores()` with a column `.draw`, one
  block of rows per draw, the class `lavdiag_plausible_values` and the
  attribute `lavdiag_pv_meta`. `seed` makes the draws reproducible without
  changing the random number generator of the session.
* `augment()` and `prepare()` accept one draw as `data`
  (`augment(fit, data = pv[pv$.draw == 1, ])`); `augment()` refuses a table
  with several draws. Results of existing functions are unchanged.
* `item_data()` gets the arguments `scores = c("ml", "pv")`, `n_draws = 5`
  and `seed = NULL`. With `scores = "pv"` (or a `plausible_values()` table
  as `data`) the empirical curves are fitted to plausible values: one GAM
  per draw, item and group, all in one parallel map. `original_data` holds
  every case once per draw, with an integer column `.draw` after `.group`;
  the metrics are pooled over the draws (`n_eff` counts the cases of one
  draw); the empirical curves in `new_data` are pooled over the draws by
  Rubin's rules (Rubin, 1987) on one latent grid that spans the
  intersection of the ranges of the draws (if the ranges of a latent
  variable do not overlap in some group, `new_data` is `NULL`, with a
  warning). GAM failures and separation are
  reported once per call with the number of draws concerned; a curve is
  pooled over the draws in which its GAM was fitted. The metadata record
  `scores`, `n_draws` and `seed`. `item_plot()` shows the points of the
  first draw and the pooled curves. The default `scores = "ml"` gives the
  same results as before (except for the bug fix below).
* `item_data()` with factor scores warns once when more than 5% of the cases
  had no finite ML score and were re-scored with EBM (read from the
  attribute of the `factor_scores()` table): the empirical curves and the
  metrics can then show misfit that is not in the data, which
  `scores = "pv"` avoids. Printing a `factor_scores()` table adds its second
  line above the same share (before: above a fifth of the cases), and the
  line now points to `plausible_values()` and `item_data(scores = "pv")`.
  The share of 5% comes from the calibration simulation in
  `dev/simulations/extreme_share.R`.
* `prepare()` accepts `grid_range` (passed through `...`): a data frame
  with the columns `.gid`, `.latent_var`, `lower` and `upper` that fixes the
  range of the latent grid of some latent variables in some groups. Without
  it the grids span the range of the factor scores, as before.

### Minimum version of lavaan

* lavDiag now requires lavaan 0.7-4 or later; it named no minimum version before. With
  older versions of lavaan, parts of the package did not work:
  * With lavaan before 0.7-3, the references of `hopper_plot()`, `resid_qq()` and
    `resid_reference()` stopped with an error for every model. They read an item of
    `lavaan::lavTech()` that these versions do not have.
  * lavaan 0.6 has no standard errors for the ML factor scores of ordinal indicators.
    `factor_scores()` returned `NA` for them and, with a warning, replaced its default rule
    for extreme scores by `"mad"`, which re-scores other cases.
  * lavaan 0.6 has no standard errors for the residuals of models with ordinal and
    continuous indicators together, so that `resid_qq()` stopped for these models.

  The tests of lavDiag pass completely with lavaan 0.7-4 only. Nothing changes for users of
  lavaan 0.7-4.
* `factor_scores()` no longer checks whether lavaan can score in parallel, and no longer
  warns that it cannot: every version of lavaan that lavDiag now accepts can.

### Bug fixes

* `plot_cfa()`: the arrows of regressions pointed from the outcome to the predictor. For `y ~ x` the
  arrow now points from `x` to `y`. **This changes the diagram of every model with regressions, in
  every layout.** The values, labels and tooltips were right and stay the same.
* `plot_cfa()`: if the groups of a model have different variables (`group: 1`, `group: 2` in the model
  syntax), the diagram of a group also showed the variables that only other groups have, as nodes
  without connections. They are no longer drawn there.
* `plot_cfa()`: group labels with characters such as `<` and `&` are shown as they are in the title.
* `plot_cfa()`, `plot_cfa_mi()`: after the size of the window or of the viewer had changed, the diagram was
  no longer centered and could be cut off. It is now fitted to the new size. If you have zoomed or moved the
  view, the zoom and the point in the middle stay.
* `plot_cfa()`: the tooltip of an edge often did not appear when the pointer was on its value, above all
  for curved covariances, or it was that of another edge. It also did not open again after the pointer
  had touched it. The value under the pointer, otherwise the nearest line, now decides. Parameters
  without a standard error or test had no tooltip at all, for example loadings fixed to 1 and
  covariances of exogenous covariates; it now shows what lavaan gives for them.
* `plot_cfa()`: the indicators of a composite (formative factor, `f <~ x1 + x2 + x3`) were drawn
  without a connection to it. Arrows with the value and a tooltip now point from the indicators to
  the composite, in every layout. The widths of all arrows are on a common scale, so those of the
  other arrows of such a model can change too. In the tree, the composite stands below the middle of
  its indicators unless it also has items (`=~`); on the circle, its indicators follow it.
* `plot_cfa()` stopped with an error if lavaan gave no standard errors: for models fitted with
  `se = "none"`, and with standardized estimates for models that are not identified. The diagram
  now shows the estimates, and the tooltips leave out the standard error, the confidence interval
  and the test. The tooltips of the variables then also show the variances and intercepts, which
  were left out where a confidence interval was missing.
* `factor_scores()`: the re-scoring of cases without a finite ML score
  (`correct_extremes = TRUE`, the default) did not work with the development
  version of lavaan (0.7-4.3537, which becomes the release after 0.7-4) unless
  the ordinal items were coded 1, ..., K or had labels that are not numbers.
  From that version on, `lavaan::lavPredict(newdata = )` matches the values of
  an ordinal item to the categories of the fitted data by their labels, and
  lavDiag passed lavaan's internal codes 1, ..., K. For items coded 0, 1, 2,
  for example, lavaan stopped, and `factor_scores()` warned that the re-scoring
  had failed and returned the ML scores. For ordered factors whose labels are
  the numbers 1, ..., K in another order (`factor(x, levels = 3:1, ordered =
  TRUE)`, as for a reverse-keyed item), there was no error: the cases got the
  scores of other response patterns. The ordinal items now go to lavaan as
  ordered factors with the labels of the fitted data, which both versions read
  correctly. Nothing changes with lavaan 0.7-4: `factor_scores()` returns the
  same values as before.
* `item_data()`: the empirical curves on the latent grids (`new_data`, drawn
  by `item_plot()`) of items fitted with `mgcv::betar()`, the default family
  of continuous items, were wrong. Every mgcv extended family has a
  `getTheta()` function, and the grid was scored as if the GAM were an
  ordered-categorical one, with the precision parameter of the Beta family
  as a cut point; the curve also depended on which Beta GAM had been fitted
  last. The grid is now scored with the same GAM and transformation as the
  cases (`original_data`, which were right, as were the metrics). For the
  same reason `item_data(fam_ord = mgcv::betar())` stopped with `could not
  find function "pred_ocat"`; it now works.

# lavDiag 0.2.0

### Parallel processing (CRAN archival, #16)

* lavDiag no longer starts `parallel::detectCores() - 1` local workers, which
  overused CPUs on shared machines and got version 0.1.0 archived on CRAN.
  The default number of workers in `factor_scores()`, `prepare()` and
  `item_data()` is now `parallelly::availableCores(omit = 1)`, which respects
  `mc.cores`/`MC_CORES`, `_R_CHECK_LIMIT_CORES_`, job schedulers (e.g. Slurm)
  and cgroups. A larger `workers` value is reduced to
  `parallelly::availableCores()` with a warning. One worker means sequential
  processing. 'parallelly' is a new direct dependency; it was already
  required by 'future'.
* `plan = "auto"` (the default, also used by `augment()`) now uses a parallel
  plan that you have set with `future::plan()` as is, instead of replacing it
  with `multisession` during the call. When the current plan is sequential,
  which is the default, lavDiag still uses `multisession` with the number of
  workers above. lavDiag cannot tell an explicit
  `future::plan(future::sequential)` from the default plan; to run
  sequentially, pass `plan = "sequential"`.
* `item_data()` and `prepare()` compute the factor scores once, before they
  set their plan, and `item_data()` uses its plan for `prepare()` too. At most
  one pool of workers runs at a time, and `plan = "sequential"` starts no
  workers for the factor scores either.
* `plan = "cluster"` now uses an existing cluster in `item_data()` and
  `prepare()`. Both functions reject worker counts and host names supplied
  as `cluster` before scoring. This prevents `future` from starting extra
  local workers outside the CPU limit.
* These changes affect speed and the number of R processes only; results are
  unchanged.

### Package citation

* `citation("lavDiag")` now reports the installed package version.

### Factor scores: `factor_scores()` replaces `lavPredict_parallel()`

* New function `factor_scores()`. It computes the factor scores with one
  `lavaan::lavPredict()` call and returns them, with the observed variables,
  in one tibble whose columns and column types are the same for every model
  (continuous, ordinal or mixed indicators; one group or several): `.rid`,
  `.gid`, `.group`, the factor scores, `.se_<latent>` (with `se = TRUE`), the
  observed variables, `.fs_corrected` (with `flag_column = TRUE`) and
  `.fs_metric` (with `diagnostics = TRUE`). Every column is a plain integer,
  character, double or logical vector. `lavPredict_parallel()` put the scores
  before or after the items, returned them as `lavaan.matrix` or numeric and
  added the group column in different places, depending on the model and on
  the number of workers.
* `factor_scores()` keeps the re-scoring of extreme and non-finite ML scores
  of models with ordinal indicators (`correct_extremes`, `extreme_rule`,
  `extreme_by`, `extreme_k`, `fallback_method`). What is the same for all
  rows is no longer a column: the attribute `lavdiag_fs_meta` holds the
  method, the rule, the threshold and the number of re-scored cases, and
  printing the table shows a note such as "57 of 301 cases had extreme or
  non-finite ML factor scores and were re-scored with EBM" above it. The
  column `.fs_rule` and the attribute `fs_n_corrected` are gone.
* Models with ordinal indicators are scored in parallel by lavaan itself
  (`lavaan::lavPredict(parallel = )`, lavaan 0.7) instead of in chunks passed
  as `newdata`. With the same number of workers this was 10-25% faster in our
  timings on Windows, and about twice as fast for data with many repeated
  response patterns; the scores are identical. `workers` sets the number of
  workers (at most `parallelly::availableCores()`); by default workers are
  started only for data with at least 1000 distinct response patterns. The
  scoring no longer uses 'future': a plan set with `future::plan()`, and the
  `plan` argument of `item_data()` and `prepare()`, apply to the GAM fits
  and the grids only. With a lavaan version without parallel scoring, the
  scores are computed sequentially. The base package 'parallel' is now
  imported.
* `se = TRUE` now gives standard errors for models with ordinal indicators
  too, with any number of workers (they come from lavaan and are `NA` where
  lavaan returns none). Re-scored cases get the standard errors of the
  fallback method.
* New rule `extreme_rule = "se"`, now the default (`"auto"`). A response
  pattern with every indicator of a factor in its lowest or its highest
  category has no ML factor score: the likelihood is monotone, and lavaan
  returns `NA` or the value at which its optimizer stopped, with a standard
  error of tens or hundreds of latent standard deviations. `"se"` flags a
  case when the standard error of a score exceeds `extreme_k` (4)
  model-implied standard deviations of the latent variable; other cases stay
  below about three. Before, `"auto"` meant `"mad"`, a robust z-score of
  the scores themselves (or `"z_by_se"` when standard errors were
  available, which for models with ordinal indicators happened only with
  `se = TRUE`, one worker and lavaan 0.7). `"mad"` never flagged a case
  that has an ML estimate, but it missed many that have none, and these kept
  the arbitrary values where the optimizer stopped. **This changes results**
  for models with ordinal indicators: more cases get EBM scores, and with
  them their predictions in `augment()`, the data of the GAMs of
  `item_data()` and the grids of `prepare()`. In a three-factor model of x1-x9
  of `HolzingerSwineford1939` cut into three categories, `"se"` re-scores
  170 of 301 cases, exactly those with an all-extreme pattern on a factor,
  where `"mad"` re-scored 110 of them; with five categories, 93 instead of
  57; under `parameterization = "theta"`, `"mad"` re-scored 102 cases of
  the same model and `"se"` again 170, so the scores no longer depend on the
  parameterization. In the two-group mixed fixture one case more is
  re-scored (408 to 409 of 1200), and in the other test models the same
  cases as before. The GAM of `x9` in that three-factor model, which mgcv
  could not fit (see "Bug fixes"), is now fitted (R^2 0.95).
  The re-scored cases do not depend on `se`. `extreme_rule = "mad"` gives
  the former results. The rule needs lavaan's standard errors, which for
  ordinal models are computed per response pattern: with 8000 distinct
  patterns, scoring took 44 s instead of 28 s sequentially and 16.5 s
  instead of 11 s with four workers; with 623 patterns the difference was
  0.2-0.3 s. An explicit `extreme_rule = "z_by_se"` now works for
  ordinal models with any number of workers; in the chunked computation it
  had no standard errors and flagged only non-finite scores.
* When more than a fifth of the cases were re-scored, printing the table of
  `factor_scores()` adds a line saying that the scores mix two methods and
  that `method = "EBM"` scores all cases with one.
* `transform = TRUE` no longer reorders the rows of multi-group models. With
  `return_type = "data"`, `lavPredict_parallel()` returned the groups in
  alphabetical order of their labels when `transform = TRUE` and in the order
  of the model otherwise.
* Warnings of `lavaan::lavPredict()` are no longer suppressed.
* `lavPredict_parallel()` is deprecated. It now calls `factor_scores()` and
  returns its table (for multi-group models with `return_type = "list"`, the
  default, a list with one such table per group), so the columns and their
  order differ from version 0.1.0; in particular `.group` replaces the group
  variable of `return_type = "data"`. `chunk_size`, `progress`, `distinct`
  and `distinct_threshold` are ignored with a warning, as is a parallel
  `plan`; `plan = "sequential"` means `workers = 1`. `type` can no longer be
  passed through `...`: for predictions other than factor scores, call
  `lavaan::lavPredict()`.
* `augment()`, `prepare()` and `item_data()` use `factor_scores()` and take
  its result as `data`; the tables of `lavPredict_parallel()` of version
  0.1.0 are still accepted. Their results are unchanged, except for the
  standard errors of factor scores described under "Bug fixes: factor-score
  standard errors".

### Changes in output

* `item_data()` now stores its metadata (items, latent variables, loadings,
  value maps, column prefixes) in the attribute `lavdiag_item_meta` instead of
  the element `meta`, so printing the result no longer fills the console with
  them. The result has class `lavdiag_item_data`; it is still a list with the
  elements `original_data`, `metrics` and `new_data`, and its `print()` method
  shows these three. Read the metadata with `attr(x, "lavdiag_item_meta")`
  instead of `x$meta`. `item_plot()` reads the attribute and still accepts
  results of older versions with the element `meta`. Results are unchanged.

### Bug fixes

* `item_data()` no longer stops when mgcv cannot fit the GAM of one item. It
  stopped with the mgcv error "inner loop 1; can't correct step size" for the
  three-factor ordinal model of the nine Holzinger-Swineford items cut into
  three categories: the factor scores separated the categories of `x9` for
  all cases but one, and the ordered-categorical GAM then has no finite
  estimate (the curve would be a step function). The separation came from
  the arbitrary ML scores that the former default `extreme_rule = "mad"`
  kept for cases without an ML estimate; with the new default `"se"` (see
  above) this model fits, but the same can happen in other data. `item_data()` now
  gives one warning that names such items (and groups) with mgcv's message.
  Their empirical curves (`e_est_yhat_*`, `e_lwr_yhat_*`, `e_upr_yhat_*` in
  `original_data` and `e_est_<item>_<latent>` etc. in `new_data`) and their
  agreement metrics are `NA`; the model-based curves and the other items are
  computed as before. Results of models that did not stop are unchanged.
* `item_data()` now warns when the factor scores (almost) determine the
  responses to an ordinal or binary item although mgcv fitted its GAM: the
  empirical curve is then close to a step function, and with complete
  separation the fit has no finite estimate (the same model and scores as
  above with `parameterization = "theta"` "converge" with a cut point near
  270). The
  warning names the items (and groups) for which the GAM gives the observed
  category a fitted probability of 1 (within 1e-8) for more than half of the
  cases, with that share. This threshold is a rule of thumb. The results are
  not changed: the curves and metrics of these items are returned as before,
  but their agreement with the model-based curve says little about model
  fit, because the factor scores mostly reflect the item itself.
* `prepare()` no longer hides errors. It runs the continuous and ordinal
  branches only for indicator types present in the model, and an error in a
  branch stops it with the original error message instead of "Neither
  continuous nor ordinal branch succeeded". Previously, a failing branch of a
  mixed model was silently left out of the result.
* `augment()` and `item_data()` no longer fail for models with ordinal items
  when the factor scores are computed by a single worker (for example on a
  machine with two CPU cores, and on CRAN with the fix above). With one
  worker, `lavPredict_parallel()` returned other columns for these models
  than with several workers; `factor_scores()` returns the same columns in
  every case.
* `item_data()` now works with binary items. With `fam_ord = "ocat"` (the
  default), or `fam_cont = "ocat"`, an item with two observed categories in a
  group stopped the call with the mgcv error "not enough finite derivatives",
  because `mgcv::ocat()` needs at least three categories. Such items are now
  fitted with `binomial(link = "logit")`, which is the two-category case of
  the `ocat` model. Results for items with three or more categories are
  unchanged.
* `item_data()` no longer fails with the mgcv error "A term has fewer unique
  covariate combinations than specified maximum degrees of freedom" when the
  factor scores of a latent variable take fewer than 10 distinct values in a
  group, as with a factor measured by three binary items (at most 8 response
  patterns). The smooth of such a latent variable now uses a basis dimension
  `k` equal to the number of distinct scores (the mgcv default is 10), or a
  linear term with two or fewer, and `item_data()` warns. When each score
  belongs to a single response pattern, the score determines the item
  responses, so the empirical curves are unstable and of limited use. Results
  are unchanged when every latent variable has at least 10 distinct scores.
* `item_plot()` now orders the panels as `sort` and `sort_dir` request. With
  `show_metrics = TRUE` (the default), the panels were always in alphabetical
  order of the item names, and `sort = "none"` did not keep the order of
  `items`. When sorting, items without metrics are now drawn last instead of
  being left out of the plot. In multi-group plots, the group columns now
  follow the order of the groups in the model (as in
  `lavaan::lavInspect(fit, "group.label")`) instead of the alphabetical order
  of the group labels. The plotted curves, points and metric values are
  unchanged.
* The default `fallback_method` of `lavPredict_parallel()` is now `"EBM"`
  instead of `c("EMB", "EBM")`. lavaan has no method `"EMB"`, so every
  correction of extreme factor scores first called
  `lavaan::lavPredict(method = "EMB")`, which failed with an "unknown method"
  error, and then used `"EBM"`; the documentation said that `"EMB"` was tried
  first. In `lavPredict_parallel()`, `fallback_method = "EMB"` still works,
  with a deprecation warning, and means `"EBM"`; `factor_scores()` accepts
  `"EBM"` only. Results are unchanged.
* The documentation of `item_data(data = )` now says what the argument
  accepts: the output of `factor_scores()`. It described raw data, which
  `item_data()` cannot use because the empirical curves need the factor
  scores.
* Factor scores of models with ordinal items no longer fail with "Can't
  subset `.data` outside of a data mask context" for data with 50,000 or
  more rows, or with `lavPredict_parallel(distinct = "always")`. lavaan now
  scores each distinct response pattern once, and `distinct` is ignored.
* `resid_cor()`, and with it `resid_qq()` and `hopper_plot()`, no longer
  use `.data$` inside `dplyr::select()` and `dplyr::relocate()`, which
  tidyselect 1.2.0 deprecated with a warning and a later version may turn
  into an error. Results are unchanged.

### Bug fixes: factor-score standard errors (results change)

* The standard errors of factor scores of models with continuous indicators
  only now belong to the scores they are reported with. The scores are
  lavaan's ML (Bartlett) scores, but `lavPredict_parallel()` took the
  standard errors from a second `lavaan::lavPredict()` call without `method`,
  that is, from regression scores, which have smaller standard errors.
  `factor_scores()` gets scores and standard errors from one call. This
  changes the `.se_<latent>` columns of `augment()`, `prepare()` and
  `item_data()` (and of `lavPredict_parallel(se = TRUE)`) for these models:
  in the three-factor CFA of `HolzingerSwineford1939` from 0.475, 0.332 and
  0.328 to 0.606, 0.356 and 0.403 (visual, textual, speed). Factor scores,
  predictions, residuals, their standard errors and confidence intervals,
  and the curves and metrics of `item_data()` are unchanged.

### Bug fixes: ordinal indicators (results change)

* Model-implied category probabilities of ordinal indicators now follow
  the lavaan model under both parameterizations:
  P(Y = c | eta) = Phi((tau_c - nu - lambda' eta) / sqrt(theta)) -
  Phi((tau_{c-1} - nu - lambda' eta) / sqrt(theta)), with the threshold
  parameters tau and the residual variance theta of the latent response y*.
  This changes, for ordinal items, the `.pr_*`, `.yhat_*`, `.resid_*`,
  `.se_yhat_*` and `.yhat_lwr_*`/`.yhat_upr_*` columns of `augment()`, the
  `m_est_*`/`m_lwr_*`/`m_upr_*` curves of `prepare()`, and the model curves and
  agreement metrics of `item_data()`. Three errors are corrected:
  - Under `parameterization = "delta"` (the default in lavaan for WLSMV), the
    residual standard deviation of y* was taken as 1 instead of sqrt(theta),
    where theta = 1 - lambda^2 psi in a one-factor model. The probability
    curves were too flat, and the model no longer reproduced the observed
    category proportions (for example .368/.312/.321 instead of the observed
    .349/.356/.296 for x1 of `HolzingerSwineford1939` cut into three
    categories).
  - Thresholds were taken from `lavInspect(fit, "th")`, the model-implied
    standardized thresholds, instead of the threshold parameters. This was
    wrong under `parameterization = "theta"` and in multi-group models with
    free latent means, intercepts or scale factors.
  - In multi-group models, the delta-method standard errors of `augment()`
    used the parameter covariances of the first group for every group, and
    they were all `NA` when parameters were constrained equal across groups
    (`group.equal`). Under `"theta"`, `prepare()` ignored the sampling
    variance of free residual variances.

  The delta-method standard errors now include every parameter the
  prediction depends on. Under `"delta"`, that includes the factor variances
  and covariances, regression coefficients among latent variables and scale
  factors that determine theta. In one-factor models of x1-x3 of the
  `HolzingerSwineford1939` example above, expected scores on the 1-3 scale
  changed by up to 0.15 in a single-group model and by up to 0.46 in a model
  with two groups (`group = "school"`).
* Ordinal indicators that are outcomes of a regression, which lavaan
  represents by phantom latent variables, now give an error in `augment()` and
  `prepare()` instead of silently wrong predictions. An ordinal item with a
  non-positive residual variance (Heywood case) gets `NA` predictions with a
  warning instead of a residual standard deviation of 1.
* `augment()` now passes `vcov_type` to the ordinal branch as well; before,
  the ordinal SEs/CIs ignored it. `vcov_type` is the `type` argument of
  `lavaan::vcov()`, which accepts `"free"` and `"user"` (both give the same
  SEs of predictions). The documentation no longer suggests `"sandwich"`,
  which lavaan rejects: the kind of standard errors (e.g., robust) is set
  when the model is fitted. If `lavaan::vcov()` fails, the error message now
  includes the reason given by lavaan.
* Ordinal items keep the codes of your data. lavaan stores an ordinal item as
  the numbers 1, ..., K of its categories, and lavDiag reported everything on
  that scale, so items coded 0, 1, 2 came back as 1, 2, 3. Now the observed
  ordinal columns of `factor_scores()` and `augment()`, the expected
  scores E(Y) with their CIs and residuals (`augment()`), the model-based
  curves (`prepare()`) and the model-based and empirical predictions and
  category values of `item_data()` and `item_plot()` use the numeric codes of
  the data the model was fitted to. For items coded 0, 1, 2 these values are
  1 lower than before (residuals and standard errors are unchanged); for
  binary items coded 0/1, E(Y) is now P(Y = 1). With unequally spaced codes
  (e.g. 0, 1, 5), E(Y) is the probability-weighted mean of these codes, not
  of 1, ..., K. Items coded 1, ..., K and items whose categories have
  non-numeric labels (ordered factors such as `"low"`, `"mid"`, `"high"`)
  give the same results as before. The probability columns of `augment()`
  are named after the codes too (`.pr_X0__y1` for code 0 of item `y1`).
  `model_info()` has two new elements, `ov_ordinal_levels` (the category
  labels, from `lavaan::varTable()`) and `ov_ordinal_scores` (the values
  used). `augment()` now stops with an error when `data` holds values of an
  ordinal item that are not among its codes.
* `factor_scores()` with `correct_extremes = TRUE` (the default) re-scores
  rows whose ML factor scores are not finite; `lavPredict_parallel()` of
  version 0.1.0 did not. The ML scores from
  lavaan are `NA` (or infinite) for response patterns in which every indicator
  of a factor is in its lowest or highest category. The extreme-score metric of
  these rows was `NA`, so they were never flagged, although they are the rows
  the correction is meant for. They now get the scores of the fallback method
  (`"EBM"`), are marked in `.fs_corrected`, and `diagnostics = TRUE` reports their
  `.fs_metric` as `Inf`; rows with all indicators missing keep `NA`. This
  changes results: these cases had `NA` factor scores and predictions in
  `augment()`, were left out of the GAM fits and metrics of `item_data()`, and
  were dropped from `item_plot()` with the ggplot2 warning "Removed rows
  containing missing values". In a CFA of x1-x9 of `HolzingerSwineford1939`
  cut into three categories, 3 of 301 cases are affected; in a simulated
  two-factor model with four 4-category items per factor, 15 of 500; with
  three binary items for one factor of a simulated two-group model, 229 of
  2000.

# lavDiag 0.1.0

* **Initial CRAN release.**
* Provides diagnostics and visualization tools for latent variable models fitted with `lavaan` or `blavaan`.

### Core functionality
* `augment()` — augments fitted models with predicted values, residuals, SEs, and CIs (continuous, ordinal, or mixed indicators).
* `prepare()` — constructs model-based item curves and latent grids for continuous/ordinal indicators.
* `lavPredict_parallel()` — robust, parallel wrapper for `lavaan::lavPredict()` with automatic handling of ordinal data.

### Item-level diagnostics
* `item_data()` — extracts model-based and empirical item-level information for plotting or inspection.
* `item_plot()` — visualizes empirical vs. model-implied item curves, including confidence intervals.

### Residual diagnostics
* `resid_cor()` — computes residual (co)relations and z-statistics.
* `resid_corrplot()` — visualizes residual correlations using `corrplot`.
* `resid_qq()` — draws Q–Q plots of residual correlation z-statistics.
* `hopper_plot()` — plots the largest absolute residual correlations of a fitted model (per group in multi-group models).

### Model summaries and utilities
* `parameter_estimates()` — enhanced extraction of standardized parameter estimates with robust SEs.
* `model_info()` — extracts compact model metadata (grouping, variables, parameterization, etc.).
