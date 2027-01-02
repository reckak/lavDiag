#' Interactive CFA/SEM diagram via visNetwork
#'
#' @description
#' Builds interactive confirmatory factor analysis (CFA) or structural equation
#' model (SEM) diagram(s) for a selected type of estimates:
#' \itemize{
#'   \item `"none"` – raw (unstandardized) estimates,
#'   \item `"std.all"` – fully standardized estimates,
#'   \item `"std.lv"` – standardized by latent variances.
#' }
#' For multi-group models, one interactive widget is produced per group, or one
#' widget with a tab for each group; for single-group models, a single widget is
#' returned.
#'
#' @details
#' The diagram visualizes all latent and observed variables and connects them
#' according to the fitted model. Arrows point from factors to their indicators,
#' from the indicators of a composite (formative factor, \code{<~}) to the composite,
#' and from predictors to outcomes; covariances have two arrowheads. Edge thickness and opacity show the size of the
#' displayed estimate, see *Size of the estimates*. Tooltips on edges display parameter estimates,
#' confidence intervals, and significance tests. Tooltips on nodes summarize
#' variances (residual variances of endogenous variables), intercepts, thresholds (if categorical), and optionally
#' \eqn{R^2} values. Confidence intervals, standard errors and tests are left out where
#' lavaan gives none, for example with \code{se = "none"} or in a model that is not identified.
#'
#' The function relies on stable summaries from
#' \code{\link{model_info}()} and \code{\link{parameter_estimates}()}, and uses
#' internal helpers (e.g., \code{.fnum()}, \code{.ci()}) for compact formatting.
#'
#' @section Layouts:
#' * `"tree"` (default) puts the items in one row and the factors in the rows next to it, factors of a
#'   higher order further away. Items follow the order of the model and stand next to the first
#'   factor that they measure; a factor stands at the middle of all its indicators, or as close
#'   to it as the other factors allow. Observed variables that measure no factor, such as
#'   predictors and the indicators of composites, have their own row beyond the factors. The
#'   model must have latent variables; for a model without them, such as a path model, the default
#'   is `"auto"`.
#'   In a tree to the right or left, the arrows of the loadings end in the middle of the side of a box, and arcs
#'   between boxes of the same column start and end in the middle of the free side. If such an arc is bent to the other
#'   side, its ends move there too. Everywhere else, lines point to the center of a variable and end where they meet
#'   its border.
#' * `"circle"` puts the variables on a circle, each factor followed by its items and each
#'   composite by its indicators.
#' * `"auto"` places connected variables close to each other (`igraph::layout_nicely()`). The
#'   random start of the algorithm is fixed, so repeated calls give the same picture;
#'   `set.seed()` has no effect on it, and the random numbers of the session are not changed.
#' * A data frame with the columns `id` (names of all variables of the model), `x` and `y` sets
#'   the coordinates. The y axis points down: a larger `y` is further down. Other columns are
#'   ignored.
#' * A list sets positions and lines, starting from one of the other layouts. See *Buttons, and saving an edited
#'   diagram*.
#'
#' Nodes can be moved with the mouse in every layout. A variable takes its residual and its
#' intercept along, but not the variables it is connected with. A residual or an intercept can
#' also be moved alone and then keeps its new place next to the variable.
#'
#' To move several nodes together, select them while you hold the Shift key: click them one by one
#' (a second click removes a node again), or draw a rectangle around them from an empty place. The
#' selected nodes have a blue outline. Then drag one of them, with or without Shift. A click without
#' Shift ends the selection.
#'
#' @section Editing the lines with the mouse:
#' What can be dragged is highlighted under the pointer:
#' * The value of a line moves along the line, with stops at 0.1, 0.25, 0.5, 0.75 and 0.9 of its visible part. Values
#'   that would overlap have moved apart already, to the closest free place on their lines; the others stay in the
#'   middle. They do so again after each change, but never move one that you have placed yourself.
#' * The line itself changes its curvature. Close to a straight line, it becomes straight. Moved
#'   along its direction, it leans to one of its ends; close to the middle, it becomes symmetric.
#' * The start or the end of a line moves along the border of its variable, with stops in the middle of each
#'   side and at the corners of a box, and every 45 degrees on circles and ellipses. This holds for all lines between
#'   two variables or their residuals, but not for the short arrows of residuals and intercepts. The place
#'   stays the same if the variable is moved or gets another size. A straight line runs behind the variable if its end is
#'   moved to the far side.
#' * The loop of a variance moves around its variable, in steps of 5 degrees.
#'
#' A click selects a line. It then has small circles at both ends, and one on the line that changes the curvature
#' too, which helps with short lines that are mostly covered by their value. Where the ends of several lines are close
#' together, or on very short lines, only the ends of the selected line can be dragged. A double click restores a line.
#' On a touch screen, tap a line to select it before you drag it.
#'
#' The color, width and value of a line can be changed too, see *Changing the look of single elements*.
#'
#' As with moved variables, all changes with the mouse are only in the displayed diagram, and a new call of
#' `plot_cfa()` starts again, unless you save them.
#'
#' @section Changing the look of single elements:
#' A click on a variable, a residual, an intercept or a line opens the panel *Override global settings*, whose fields
#' change this element at once. An empty field stands for the setting of all elements of the kind, which it shows in
#' gray; *Reset* empties all of them.
#' * Variables: label, shape, width, height, font, border and fill, as in *Look of the variables*. Residuals and
#'   intercepts have the same fields, as far as `node_style` allows them, and a label if their value is on the
#'   line (`value_place`). Select several nodes with Shift to change them together, except for the label. The panel
#'   opens when you release the key. The button *Select all nodes* selects all of them, see *Lining up several nodes*.
#' * Lines, loops and the arrows of residuals and intercepts: color, width, opacity (0 to 1), and the value, if the
#'   line has one: size and style of the font, background and angle as in *Look of the values*, and whether it is
#'   shown. The button *along* turns it along its line.
#' * Values: the text of a value on a line, or of the one inside a residual or an intercept (`value_place`). See *Editing the
#'   values*.
#'
#' If the size of a variable changes, the font adapts, unless you set its size, and its residual, intercept and loop
#' follow the border. Other variables stay where they are. A double click on a line restores its look too. The changes
#' hold for all groups of `groups = "tabs"`, except for the text of values.
#'
#' A click on an empty place, *Close* or Escape closes the panel. In the fields for numbers, the arrow keys change the
#' value. With `export = FALSE`, there is no panel, because its changes could not be saved, and a click on a node
#' only highlights it. Changes in a list given as `layout` are shown in any case.
#'
#' @section Lining up several nodes:
#' Select nodes with a click while you hold down Shift, by dragging a rectangle with Shift from an empty place, or with the button
#' *Select all nodes*, which selects all variables, residuals and intercepts that are shown. A second click on the button, or a click
#' on an empty place, ends the selection. The button leaves out text boxes and arrows, so that the Delete key cannot remove them
#' by mistake; add them with Shift.
#'
#' All selected nodes move together. With two or more, the panel has two more buttons:
#' * *Line up vertically* puts them one below the other: their centers get the same horizontal position.
#' * *Line up horizontally* puts them side by side: their centers get the same vertical position.
#'
#' The common place is the middle between the outermost of them, or the closest line of the grid if it is shown. The distances
#' in the other direction do not change, so nodes can overlap afterwards. Residuals and intercepts follow their variables. They are lined up
#' themselves only if their variable is not selected. Text boxes are lined up too, but arrows stay where they are.
#'
#' The button *Reset position* of the panel moves the selected nodes, also a single one, back to the place where they were drawn.
#' Residuals and intercepts go along with their variable. One that is selected itself goes back to its place beside the variable, wherever
#' the variable is now. The look does not change, just as *Reset* does not change the place. The button *Reset layout* above the
#' diagram does this for everything, see *Buttons, and saving an edited diagram*.
#'
#' @section Editing the values:
#' The field *Value* of the panel shows the value as it is in the diagram, with its stars and interval, and you can replace it by any
#' text, also with several lines and the marks of Markdown that labels have (*Look of the variables*). At the first
#' attempt, the panel warns that the value will no longer follow the estimates of the model. An
#' emptied field, *Reset* and a double click on the line bring the estimate back; to hide a value, use *Show the value*.
#'
#' As long as a value is edited, a red note below the diagram says so, also with `export = FALSE`. Its button
#' *Show which* marks the edited values. The note is not a part of the diagram, so **an SVG file does not show which values were
#' edited**. The tooltips always have the estimates.
#'
#' A text belongs to the group in which it was typed. If a longer text is inside a residual, its circle grows, but it does
#' not move.
#'
#' @section Text boxes and arrows:
#' Text boxes and arrows are annotations and no part of the model: no line, value or layout depends on them. They lie above
#' the diagram, text boxes above arrows. You can move them like variables, also together with these after a selection
#' with Shift, and a click opens the panel. *Reset* restores the usual look, but keeps text, place and form. *Delete* and the Delete
#' or Backspace key remove the selected annotations, never variables.
#'
#' The button *Add text* puts a text box into the middle of the window, and you can type at once. The panel has these fields:
#' * *Text*, with several lines and the marks of Markdown that labels have (*Look of the variables*). A double click on a box also
#'   starts to edit it. A box that is left without a text disappears.
#' * *Align*: left (default), center or right.
#' * *Width* and *Height*: without them, a box fits its text. With a width, the text is broken into lines at spaces, and only
#'   longer words are broken too. The height is the smallest one: the box gets higher if the text needs it, and
#'   circles get larger.
#' * *Shape*, font, border and fill. Without changes, a box has neither a border nor a fill, so that it hides nothing. A color for
#'   the border is enough to draw it; *none* beside the color takes the fill away again.
#'
#' The button *Add arrow* inserts an arrow. Drag its ends, or the whole arrow at any other place. The small circle in the middle of a selected
#' arrow, or beside a short one, changes its curvature. The ends are not attached to variables: they stay if you move a
#' variable, unless you select the arrow too. The panel changes color, width, opacity, the type of the line, and which ends have a head. Explain in the caption
#' of a figure what such arrows mean, because they look similar to the paths of the model.
#'
#' The start of an arrow can be linked with a text box. It then always is at the border of the box, in the direction of the arrow, also if you move or change
#' the box, and its tip stays where it is. The panel of a text box has the buttons *Add arrow* for a linked arrow, as often as you need it, and *Delete
#' arrow* for the last one. As long as the box is selected, the tips of its arrows have small circles that can be dragged. You can also drag the start of any arrow
#' onto a text box to link it, which a thick outline shows, and away from it to release it. If a linked arrow is moved as a whole, only its tip
#' moves. Deleting a text box deletes its arrows.
#'
#' With `groups = "tabs"`, all tabs show the same annotations, and so do all views of [plot_cfa_mi()]. Of separate diagrams, each has
#' its own new ones, and all show those in `layout`. With `export = FALSE`, annotations in `layout` are drawn, but cannot be
#' changed.
#'
#' @section Buttons, and saving an edited diagram:
#' *Center* centers the diagram and zooms so that everything that is shown just fits into the window, also after
#' changes with the mouse. Small diagrams are enlarged to 150% at most. Only the view changes. The diagram then
#' follows changes of the window size until you move or zoom it.
#'
#' The other buttons are left out with `export = FALSE`.
#'
#' *Add text* and *Add arrow* insert an annotation, see *Text boxes and arrows*. *Select all nodes* selects the nodes of the model,
#' see *Lining up several nodes*.
#'
#' *Reset layout* brings back the arrangement in which the diagram was drawn, also if it comes from `layout`: the places of the
#' variables, residuals and intercepts in all groups, and curvature, ends, loops and the places of values of all lines. Looks, edited
#' values, text boxes and arrows stay. The button then reads *Undo reset* and restores the arrangement before, until you
#' move something again. It cannot be used if nothing was moved.
#'
#' *Show grid* turns a grid behind the diagram on and off. By default, its lines are 25 units apart, every
#' fourth one darker; the argument `grid` changes both. In the layout `"tree"`, the middles of all variables are on this default grid, and with
#' the usual sizes their borders too. Lines that would be too close to each other at a low zoom are
#' not drawn, but things still snap to them.
#' While it is shown, what you move snaps to it, and everything else stays:
#' * Variables, text boxes and the start of an arrow snap to the lines of the grid, and so does an end of an arrow that you drag. Selected nodes keep their distances when they are moved together.
#' * The middle of a symmetric curve snaps to the next line of the grid, so several arcs can get the same height. If the
#'   curve leans to one end, the point that you drag snaps to the next crossing of two lines.
#' * The ends of lines snap to the places where the grid crosses the border of the variable, and values to those where
#'   it crosses their line. The stops without the grid (for ends, values, and straight and symmetric lines) come
#'   first when they are close. Loops keep their steps of 5 degrees.
#'
#' The grid is not saved, but the places are.
#'
#' *SVG* saves the diagram as a vector graphic, e.g. for an article. The file contains the complete
#' diagram as it is shown, with all changes made with the mouse, at any zoom, but without the heading
#' and the text below.
#' With tabs, it is the group that is shown. Text stays text, so it can be edited, e.g. in Inkscape;
#' it is set in Arial or a similar font. If the viewer of your editor does not save files, open the
#' diagram in a web browser.
#'
#' *R code* shows the current layout as R code. Copy it to your
#' script and draw the diagram with `layout = my_layout`. Keep the other arguments of the call, also
#' `node_labels`, `node_style`, `text_fit`, `value_place` and `part_labels`, which are not part of the code. The code is a list with these elements, all of them optional:
#' * `type`: the layout to start from, `"tree"`, `"circle"`, `"auto"`, or `"table"` if `nodes`
#'   contains all variables. Without it, the default layout is used.
#' * `nodes`: a data frame with `id`, `x` and `y`. Besides the variables, `id` can be a residual, e.g.
#'   `"x1 ~~ x1"`, or an intercept, e.g. `"x1 ~1"`. Without a row, or with `NA` as `x` and `y`, a variable stays at its
#'   default place, and a residual or an intercept follows its variable. Further columns change the look of single
#'   nodes: `label` (with Markdown as in `node_labels`), and `shape`, `width`, `height`, `font_size`, `font_color`,
#'   `font_style`, `border_width`, `fill` and `border` with the meaning that they have in `node_style`. If you give any of them, `x` and `y` can be left out. `NA` stands
#'   for the global setting.
#' * `edges`: a data frame with `edge`, the parameter in the syntax of lavaan (`"f =~ x1"`,
#'   `"y ~ x"`, `"x1 ~~ x2"`), and any of these columns, where `NA` stands for the default:
#'     * `curvature`, 0 for a straight line. Seen from the start of the line, positive values bend it to
#'       the left and negative ones to the right. A covariance starts at the variable that is named first.
#'       There is no limit: at 1, the arc is half as high as the distance between the variables, at 3 one
#'       and a half times as high.
#'     * `skew`: negative values let the curve lean to the start of the line, positive ones to its end. At
#'       -0.5 and 0.5, the curve is pulled to the place above the start or the end, further out beyond it.
#'       The default 0 is a symmetric curve. Without effect on straight lines.
#'     * `label`, the position of the value on the visible part of the line, from 0 (start) to 1
#'       (end). The default 0.5 is its middle. The arrow of a residual or an intercept (`"x1 ~~ x1"`, `"x1 ~1"`) starts
#'       at its node. Without effect on loops.
#'     * `angle` of the loop of a variance (`"x1 ~~ x1"`) in degrees: 0 is right of the variable, 90
#'       above it.
#'     * `from_angle` and `to_angle`: the places where the line starts and ends on the borders of its variables, in
#'       degrees like `angle`. 0, 90, 180 and 270 are the middles of the right, upper, left and lower side, and 45 is
#'       the upper right corner of a box, whatever its width and height are. A line starts at the factor
#'       (`"f =~ x1"`), at the predictor, which is on the right in `"y ~ x"`, at the indicator of a composite, and at
#'       the variable that is named first in a covariance. If a covariance ends at a residual, the angle is that at
#'       the circle of the residual. For variances and intercepts, both columns are ignored with a warning. The
#'       curvature is measured between these places.
#'     * `color`, `width` and `opacity` (0 to 1) of the line.
#'     * `font_size`, `font_style`, `background` (0 to 1) and `value_angle` of the value, with the meaning of the
#'       arguments `value_size`, `value_style`, `value_background` and `value_angle`. The column `value_angle` can
#'       contain numbers and `"along"`; `angle` is that of a loop. `value = FALSE` hides the value.
#' * `values`: a data frame with texts that replace values: `edge`, the parameter as in `edges`, `text` (with Markdown, `"\n"` starts a
#'   new line), and for models with several groups `group`, the label of the group. The text is where the value is, on a
#'   line or in a node. `NA` stands for the estimate.
#' * `texts`: a data frame with text boxes: `text` (with Markdown, `"\n"` starts a new line), `x` and `y`, the middle of the box in the units of
#'   `nodes`, and any of these columns, where `NA` stands for the usual look: `align` (`"left"`, `"center"` or `"right"`), and
#'   `shape`, `width`, `height`, `font_size`, `font_color`, `font_style`, `border_width`, `border` and `fill` as in `nodes`.
#'   Later boxes lie above earlier ones.
#' * `arrows`: a data frame with arrows that are no part of the model: `from_x`, `from_y`, `to_x` and `to_y`, the places of both ends in the
#'   units of `nodes`, or `from_text` instead of `from_x` and `from_y` for an arrow that starts at a text box: the number of its row in `texts`
#'   (`NA` for all other arrows). Any of these columns can be added, where `NA` stands for the usual look: `curvature`, `color`, `width` and `opacity` as in
#'   `edges`, `line_type` (`"solid"`, `"dashed"` or `"dotted"`) and `heads` (`"end"`, `"both"`, `"start"` or `"none"`).
#'
#' The list can be written or changed by hand, and used for a similar model: names and groups that the model
#' does not have are ignored with a warning. The same holds for columns that a residual or an intercept cannot have, such as
#' the label of a residual whose value is in the node.
#'
#' @section Look of the variables:
#' `node_labels` replaces the abbreviated names in the diagram. These labels are never abbreviated, and
#' `"\n"` starts a new line. The tooltips, the text below the diagram, the R code
#' of the layout and all warnings keep the names of the model. A function gets the names of all variables, latent
#' and observed, and returns their labels, e.g. `toupper`.
#'
#' These labels, those of `part_labels`, and those that you type in the panel or give in a list for `layout`, can contain a few marks of
#' Markdown: `*italic*`, `**bold**`, `***both***`, `~subscript~` and `^superscript^`, also one inside another, as in
#' `"**F~1~**"`. Subscripts and superscripts contain no spaces. A mark without a partner is shown as it is, e.g. in
#' `"a * b"`. A backslash before `*`, `~` or `^` shows this character; in R code, type it twice, e.g. `"p\\*"`. Other
#' Markdown and HTML are plain text. The abbreviated names have no marks.
#'
#' `node_style` is a list with the elements `latent`, `observed`, `residual` (with `variances = "nodes"`)
#' and `intercept` (with `intercepts = TRUE`). Each of them is a list with any of these elements; all others keep
#' the usual look:
#' * `shape`: `"circle"`, `"ellipse"` or `"box"`. Latent variables and residuals are circles, observed variables
#'   are boxes. Intercepts are always triangles.
#' * `width`, `height`: the drawn size without the border, in the units of the diagram. The lines of the grid
#'   are 25 units apart by default. A circle has one size, given by either of them. Triangles have only a `width`.
#' * `font_size`, `font_color`, `font_style`: without effect in empty nodes (`part_labels`). The style is `"plain"`, `"bold"`,
#'   `"italic"` or `"bold.italic"`. Marks in a label add to it: `*x*` stays italic in an italic label.
#' * `border_width`: by default 1.5. Like all borders, it has the same width on the screen at every zoom. 0 draws no
#'   border.
#' * `fill`, `border`: colors, by default white and black. All colors can be colors of R or hexadecimal codes;
#'   transparency is ignored.
#'
#' What was changed for a single element, by hand or in a list given as `layout`, comes before `node_labels`,
#' `node_style`, `colors`, `scale_lines` and the arguments for the values, and these before the usual look. The tree and the circle make
#' room for large nodes only if the arguments make them large, not the changes of single elements.
#'
#' Usual sizes (width x height) and fonts:
#'
#' | | circle | ellipse | box | font |
#' |:--|:--|:--|:--|:--|
#' | `latent` | 100 | 120 x 70 | 100 x 60 | 40 |
#' | `observed` | 70 | 120 x 60 | 100 x 50 | 30 |
#' | `residual` | 50 | 60 x 36 | 50 x 30 | 16 for its value, 20 for a label |
#'
#' Triangles are 37 units wide with a font of 16, or 63 units with a font of 13 if they contain the value.
#'
#' `text_fit` decides what happens if a label or a value in a node needs more room. With `"grow"`, the node gets larger
#' and the font stays. With `"shrink"`, the node keeps exactly its usual size and the font gets smaller, so long labels need a line break
#' to be readable. By default, boxes of observed variables and residuals grow, and latent variables, which then all have
#' the same size, and intercepts do not. This also applies to texts that are changed by hand.
#'
#' A `width`, `height` or `font_size` that you give is exact. In a given `width` or `height`, the font gets smaller if
#' the text needs it. If you give only one of them, the other one is the usual one, and only boxes still grow in its direction. With a
#' `font_size`, text can stick out of nodes that do not grow.
#'
#' The layouts `"tree"` and `"circle"` give large nodes more distance, so that they do not overlap. The layout
#' `"auto"` and given coordinates keep the places of the variables, so large nodes can overlap there.
#'
#' @section Size of the estimates:
#' The width and the opacity of loadings, weights, regressions and covariances grow with the square of
#' the displayed estimate, from the smallest to the largest one of the diagram. With
#' `standardized = "std.all"`, a wide line is a strong relationship. Raw estimates
#' (`standardized = "none"`) depend on the units of the variables, and so do the widths: a wide line
#' can simply mean that a variable is measured in small units.
#'
#' `scale_lines` turns this off for the width, the opacity or both, for all lines or by operator. Lines
#' without a scaled width have the width 2, those without a scaled opacity are opaque. The other lines
#' do not change.
#'
#' @section Stars and confidence intervals:
#' With `stars` and `ci`, the values on the lines, loops and arrows of intercepts also show the
#' significance and the confidence interval of the estimate, e.g. `0.55***` with `[0.41, 0.69]` below it.
#' A text below the diagram explains both. They belong to the displayed estimates: with
#' `standardized`, the p-values and intervals are those of the standardized estimates. The p-values are not
#' corrected for multiple testing.
#'
#' Both can be limited to some kinds of parameters, e.g. `stars = c("=~", "~"), ci = "=~"`. A value of
#' another kind then has no stars, however small its p-value is. The text below the
#' diagram then names the kinds that have them. The tooltips do not depend on this choice.
#'
#' Fixed parameters have neither stars nor an interval. Values inside nodes have no room for them: by default those of
#' residual variances (`variances = "nodes"`), and those of intercepts with `value_place = "node"`. The tooltips show
#' the interval and the p-value. With `value_place = c(residual = "line")`, the values of residual variances are on their
#' arrows and have both.
#' Intervals need space, so `layout = "tree"` suits them better than `"auto"`, and arrows of intercepts can
#' be longer than without them. Values that still overlap can be moved with the mouse.
#'
#' If the values are too small to read, for example in a small window, use a larger `value_size`. The
#' variables keep their distances, so there is not always room for large values. With intervals, this happens between
#' neighboring loadings of the tree as soon as the values are larger than the default; `direction = "right"`
#' has room for them. Numbers inside nodes keep their size.
#'
#' @section Decimal places:
#' `digits` applies to all numbers in the diagram: estimates and intervals on lines, loops and arrows, and values in
#' nodes. The tree makes room for more than two decimal places. The tooltips show as many, but at least two.
#'
#' `drop_leading_zero` leaves out the zero before the decimal point, so that 0.56 becomes .56 and -0.25
#' becomes -.25. In APA style, this is customary for statistics that cannot be larger than 1 in absolute value, such as
#' correlations, and usual for standardized loadings. Raw estimates keep the zero. With
#' `standardized = "std.all"`, for example, `drop_leading_zero = c("=~", "~~")` applies to loadings, (residual)
#' variances and covariances, but not to intercepts. The tooltips always keep the zero.
#'
#' @section Look of the values:
#' These arguments apply to all values on lines, loops and arrows of intercepts, and of residuals if `value_place` puts
#' their values there. Single ones can be changed in the panel *Override global settings*.
#' * `value_size` and `value_style`: size and style of the font.
#' * `value_background`: the opacity of the white background, which hides the line behind the number. With 0, there is
#'   none, and the line runs through the number.
#' * `value_angle`: 0 is horizontal, and positive numbers turn the values counterclockwise. `"along"` makes each value
#'   parallel to its line at the place where it is, also when the line or the value is moved. It is never upside
#'   down, so its direction does not show the direction of the arrow. Beside a vertical line, it reads from bottom to
#'   top. Loops stay horizontal with `"along"`.
#'
#' Values that would overlap move apart whatever their angle and background are.
#'
#' @section Curvature:
#' In the tree, covariances and regressions between variables of the same row are arcs with the
#' curvature 0.35, on the side of the row that is free of loadings. In trees to the right or left, arcs that end at the
#' sides of boxes are a little higher, so that they pass beside wider boxes and their values have room. All other lines
#' are straight.
#' In the other layouts, covariances are slightly curved if `curvature` is `NULL`.
#'
#' `curvature` sets the arcs of the covariances: `factors` those between two latent variables,
#' `residuals` all others (including those of observed predictors). A component that is not
#' given keeps its default. At 1, an arc is half as high as the distance between its ends, and there
#' is no upper limit. Covariances between variables of different rows of the tree, and all
#' covariances in the other layouts, are bent away from the center of the graph. Loadings and
#' regressions are never changed. With 0, a line in the tree can run behind the variables
#' between its ends.
#'
#' @section Variances, covariances and intercepts:
#' The tooltips of the variables always show their variances (*Var*), or residual variances (*Resid. Var*) if they are
#' endogenous, and their intercepts. Three
#' arguments control what is drawn:
#' * `variances = "loops"` draws each variance as a double-headed arrow from the variable to
#'   itself. `variances = "nodes"` draws residual variances as circles that contain the value,
#'   with an arrow to the variable. Only endogenous variables have a residual: indicators of a
#'   factor and outcomes of a regression. The variances of all other variables stay loops.
#'   Residual covariances then connect the circles; an end without a circle stays at the
#'   variable.
#' * `covariances = FALSE` leaves out the covariances between different variables. The positions
#'   and widths of everything else stay the same.
#' * `intercepts = TRUE` draws intercepts and means as triangles that contain "1"; the value is on the arrow by
#'   default.
#'   Intercepts that the model fixes to 0, such as the means of factors in most models and the
#'   intercepts of ordinal items, are not drawn. The thresholds of ordinal items are only in the
#'   tooltips. The model needs a mean structure.
#'
#' `value_place` says where the values of these nodes are: `"node"`, inside the circle or triangle, or `"line"`, on the
#' arrow. On the arrow, a value is like those of all other lines, with stars, interval, the look from the arguments for
#' values, and a place that can be moved. The nodes then contain the text from `part_labels`: by default the traditional
#' "e" and "1", or nothing with `""`. It can be one text for all nodes, or a function that gets the names of the variables
#' whose residuals (or intercepts) are drawn, observed ones first, each in the order of the model, and returns one text
#' for each. The function gets the names of all groups together, so the labels are the same in all of them.
#' Both arguments have no effect without the nodes.
#'
#' All values follow `standardized`. The arrows of variances and intercepts have a constant
#' width and are always black.
#'
#' @section Groups:
#' All groups of a multi-group model have the same layout, and the widths of the arrows are on a
#' common scale, so the groups can be compared. Variables that the model of a group does not
#' contain are not drawn in that group. A data frame given as `layout` must contain the
#' variables of all groups.
#'
#' With `groups = "tabs"`, one diagram shows the groups in turn. The tabs above it change the
#' group; with the keyboard, use the arrow keys, Home and End. The positions of the nodes, the
#' zoom and the visible part of the diagram stay the same, and a node or a line that was changed
#' in one group is the same in all others. The separate diagrams of `groups = "separate"`
#' start with the same layout, but nodes are moved in each of them independently.
#'
#' @param fit A fitted \code{lavaan} or \code{blavaan} model object.
#' @param standardized Either a logical scalar or one of
#'   \code{c("none", "std.all", "std.lv")}.
#'   If \code{TRUE}, equivalent to \code{"std.all"}; default is \code{"none"}.
#' @param include_r2 Logical; if \code{TRUE}, include \eqn{R^2} values for
#'   dependent variables in node tooltips (computed from raw estimates via
#'   \code{\link[lavaan]{parameterEstimates}(rsquare = TRUE)}). Default \code{TRUE}.
#' @param layout Positions of the variables: `"tree"` (default), `"circle"`, `"auto"`, a data
#'   frame with the columns `id`, `x` and `y`, or a list from the button *R code*. If it is not
#'   given and the model has no latent variables, `"auto"` is used. See *Layouts*.
#' @param direction Direction from the factors to the items in the tree: `"down"` (default),
#'   `"up"`, `"right"` or `"left"`. Ignored with a warning in the other layouts. In trees to the right or left, the
#'   loadings and the arcs between boxes of the same column end in the middle of the sides of the boxes.
#' @param curvature Curvature of the covariances, 0 (straight line) or larger: `NULL` (default),
#'   one number for all covariances, or a named vector with `factors` and/or `residuals`, e.g.
#'   `c(factors = 0.5, residuals = 0.2)`. See *Curvature*.
#' @param variances How to draw (residual) variances: `"none"` (default, only in the tooltips),
#'   `"loops"` or `"nodes"`. See *Variances, covariances and intercepts*.
#' @param covariances Logical; draw the covariances between different variables? Default `TRUE`.
#' @param intercepts Logical; draw the intercepts? Default `FALSE`.
#' @param groups How to show the groups of a multi-group model: `"separate"` (default), one
#'   diagram for each group, or `"tabs"`, one diagram with a tab for each group. Without effect
#'   for single-group models. See *Groups*.
#' @param colors Two colors for the lines of positive and of negative estimates, in this order or
#'   with the names `positive` and `negative`. They apply to loadings, weights of composites,
#'   regressions and covariances. Any color of R (see [grDevices::colors()]) or hexadecimal code;
#'   transparency is ignored, because it shows the size of the estimate. Default
#'   `c("black", "black")`.
#' @param export Logical; add buttons that insert text boxes and arrows, select all nodes, reset the layout, show a grid and save the diagram,
#'   with all changes made with the mouse, as an SVG file and its layout as R code? Default `TRUE`. The button *Center* does not depend
#'   on it. See *Buttons, and saving an edited diagram*.
#' @param scale_lines How the lines show the size of the estimates: `"both"` (default, width and opacity),
#'   `"width"`, `"opacity"` or `"none"`. One value for all lines, or a vector with the operators `"=~"`,
#'   `"~"`, `"~~"` and `"<~"` as names, e.g. `c("=~" = "both", "~~" = "none")`; operators that are not
#'   named keep `"both"`. See *Size of the estimates*.
#' @param stars Mark significant estimates with stars after the value? `FALSE` (default), `TRUE` for all
#'   values on lines, or the operators of the parameters that get stars: `"=~"` (loadings), `"<~"` (weights of
#'   composites), `"~"` (regressions), `"~~"` (covariances and loops of variances) and `"~1"` (intercepts).
#'   Operators that the diagram does not have are ignored. See *Stars and confidence intervals*.
#' @param star_levels Significance levels of the stars, different numbers between 0 and 1. An estimate
#'   gets one star for each level that its p-value is below. Default `c(0.05, 0.01, 0.001)`.
#' @param ci Show the confidence intervals below the values? `FALSE` (default), `TRUE`, or a vector of
#'   operators as in `stars`, e.g. `"=~"` for the loadings only.
#' @param level Confidence level of the intervals, on the lines and in the tooltips. Default `0.95`.
#' @param digits Number of decimal places of the numbers in the diagram, from 0 to 4. Default `2`. The tooltips have at
#'   least two. See *Decimal places*.
#' @param drop_leading_zero Leave out the zero before the decimal point, e.g. `.56` instead of `0.56`? `FALSE`
#'   (default), `TRUE`, or a vector of operators as in `stars`; `"~~"` includes all (residual) variances, also in
#'   their nodes. See *Decimal places*.
#' @param value_size Font size of the values on lines, loops and arrows of intercepts, a positive number.
#'   Default `14`; the names of observed variables have the size 30. It grows and shrinks with the
#'   diagram. Numbers inside nodes (`value_place`) do not change.
#' @param value_style Font style of these values: `"plain"` (default), `"bold"`, `"italic"` or `"bold.italic"`.
#' @param value_background Opacity of the white background of these values, from 0 (none) to 1 (opaque, default).
#' @param value_angle Angle of these values: a number of degrees from -180 to 180, counterclockwise (default `0`,
#'   horizontal), or `"along"` for values that are parallel to their lines. The text is never upside down, so its
#'   direction does not show the direction of the arrow. See *Look of the values*.
#' @param value_place Where the values of residual variances (`variances = "nodes"`) and of intercepts are: `"node"`, inside
#'   their nodes, or `"line"`, on their arrows. One value for both, or a vector with the names `residual` and/or
#'   `intercept`; what is not named keeps its default. Default `c(residual = "node", intercept = "line")`. See
#'   *Variances, covariances and intercepts*.
#' @param part_labels What is in these nodes if the value is on the arrow: a vector or list with the names `residual`
#'   and/or `intercept`, each one text for all nodes, or a function that turns the names of their variables into texts,
#'   e.g. `list(residual = function(x) paste0("e~", seq_along(x), "~"), intercept = "")`. What is not named keeps its
#'   default, `c(residual = "e", intercept = "1")`; `""` is an empty node. The marks are those of `node_labels`.
#'   Labels for nodes that contain their value are ignored with a warning.
#' @param node_labels Own labels of the variables: `NULL` (default, abbreviated names), a named character vector
#'   or list, e.g. `c(visual = "Visual ability", x1 = "Cubes")`, or a function that turns the names into labels,
#'   e.g. `toupper`. They can contain `*italic*`, `**bold**`, `~subscript~` and `^superscript^`. Variables that are not named keep the default; unknown names are ignored with a warning. See
#'   *Look of the variables*.
#' @param node_style Shape, size, font and colors of the variables, residuals and intercepts: `NULL` (default) or
#'   a list with any of the elements `latent`, `observed`, `residual` and `intercept`, each a list with any of
#'   `shape`, `width`, `height`, `font_size`, `font_color`, `font_style`, `border_width`, `fill` and `border`. See
#'   *Look of the variables*.
#' @param grid Units of the grid that the button *Show grid* shows: a vector with `step`, the distance of its lines in
#'   units of the diagram, and/or `major`, how many of these small units make a large one (every `major`-th line is
#'   darker). Whole numbers of at least 1; what is not named keeps its default, `c(step = 25, major = 4)`. Without
#'   effect with `export = FALSE`.
#' @param text_fit What changes if a text does not fit into a node of the usual size: `"grow"` makes the node larger,
#'   `"shrink"` the font smaller. One value for all nodes, or a vector with any of the names `latent`, `observed`,
#'   `residual` and `intercept`; what is not named keeps its default. See *Look of the variables*.
#'
#' @return
#' A list of \pkg{visNetwork} \code{htmlwidget}s:
#' \itemize{
#'   \item length 1 for single-group models, and for multi-group models with
#'     `groups = "tabs"`,
#'   \item one element per group for other multi-group models.
#' }
#'
#' @seealso
#' \code{\link{plot_cfa_mi}} for the diagram with modification indices,
#' \code{\link{model_info}}, \code{\link{parameter_estimates}}
#'
#' @examples
#' \donttest{
#' HS.model <- '
#'   visual  =~ x1 + x2 + x3
#'   textual =~ x4 + x5 + x6
#'   speed   =~ x7 + x8 + x9
#' '
#' fit <- lavaan::cfa(
#'   HS.model,
#'   data = lavaan::HolzingerSwineford1939
#' )
#' plot_cfa(fit, standardized = "std.all")
#'
#' # Factors on the left, items on the right, flatter arcs between the factors
#' plot_cfa(fit, standardized = "std.all", direction = "right",
#'          curvature = c(factors = 0.2))
#'
#' # Connected variables close to each other, instead of rows
#' plot_cfa(fit, standardized = "std.all", layout = "auto")
#'
#' # Colors for positive and negative values
#' plot_cfa(fit, standardized = "std.all", colors = c("steelblue4", "firebrick"))
#'
#' # Stars and 90% confidence intervals in a larger font; only the loadings show their size by width
#' # and opacity
#' plot_cfa(fit, standardized = "std.all", stars = TRUE, ci = TRUE, level = 0.9, value_size = 18,
#'          direction = "right", scale_lines = c("~~" = "none"))
#'
#' # Move variables and lines with the mouse, then save the diagram with the button "SVG", or its
#' # layout with the button "R code". The button "Show grid" shows a finer grid here
#' plot_cfa(fit, grid = c(step = 10, major = 5))
#'
#' # The saved code, here shortened to what was changed
#' my_layout <- list(
#'   type  = "tree",
#'   edges = data.frame(edge = c("visual ~~ textual", "speed =~ x9"),
#'                      curvature = c(0.5, NA), label = c(NA, 0.7), to_angle = c(NA, 180))
#' )
#' plot_cfa(fit, layout = my_layout)
#'
#' # Another look for one factor and one line, as saved after changes in the panel
#' my_layout <- list(
#'   nodes = data.frame(id = "visual", label = "Visual\nability", shape = "ellipse", width = 150,
#'                      fill = "lightsteelblue"),
#'   edges = data.frame(edge = "visual =~ x2", color = "firebrick", width = 6, opacity = 1,
#'                      font_style = "bold", value_angle = "along")
#' )
#' plot_cfa(fit, layout = my_layout)
#'
#' # Annotations, as saved after the buttons "Add text" and "Add arrow"; the text is broken at the
#' # given width
#' my_layout <- list(
#'   texts = data.frame(text = "**Note.** The items *x7* to *x9* are speed tests.", x = 450, y = 110,
#'                      width = 230, align = "center", border = "gray"),
#'   arrows = data.frame(from_text = 1, to_x = 450, to_y = 25, line_type = "dashed")
#' )
#' plot_cfa(fit, layout = my_layout)
#'
#' # Own labels; "\n" starts a new line. Circles grow with long labels instead of a smaller font
#' plot_cfa(fit, node_labels = c(visual = "Visual\nability", x1 = "Cubes", x2 = "Paper\nfolding"),
#'          text_fit = c(latent = "grow"))
#'
#' # Bold and italic text, subscripts and superscripts; bold values along their lines
#' plot_cfa(fit, node_labels = c(visual = "**F~1~**", textual = "*Verbal*\nability", x1 = "x~1~^2^"),
#'          value_style = "bold", value_angle = "along", value_background = 0.6)
#'
#' # Names in capital letters, factors as colored ellipses, smaller boxes with a wide border
#' plot_cfa(fit, node_labels = toupper, node_style = list(
#'   latent   = list(shape = "ellipse", width = 140, height = 70, fill = "lightsteelblue"),
#'   observed = list(width = 80, height = 40, font_style = "italic", border_width = 3)
#' ))
#'
#' # Complete path diagram with residual variances and intercepts
#' fit <- lavaan::cfa(
#'   HS.model,
#'   data = lavaan::HolzingerSwineford1939,
#'   meanstructure = TRUE
#' )
#' plot_cfa(fit, variances = "nodes", intercepts = TRUE)
#'
#' # The traditional form: "e" and "1" in the nodes, all values on the arrows, also with stars
#' plot_cfa(fit, variances = "nodes", intercepts = TRUE, value_place = "line", stars = TRUE)
#'
#' # Standardized estimates with three decimal places and without the zero before the point
#' plot_cfa(fit, standardized = "std.all", ci = "=~", digits = 3, drop_leading_zero = c("=~", "~~"))
#'
#' # Residuals with numbers as subscripts, and the values of the intercepts in the triangles
#' plot_cfa(fit, variances = "nodes", intercepts = TRUE,
#'          value_place = c(residual = "line", intercept = "node"),
#'          part_labels = list(residual = function(x) paste0("*e*~", seq_along(x), "~")))
#'
#' # Two groups in one diagram, with a tab for each group
#' fit <- lavaan::cfa(
#'   HS.model,
#'   data = lavaan::HolzingerSwineford1939,
#'   group = "school"
#' )
#' plot_cfa(fit, standardized = "std.all", groups = "tabs")
#' }
#'
#' @export
plot_cfa <- function(fit,
                     standardized = "none",
                     include_r2 = TRUE,
                     layout = "tree",
                     direction = "down",
                     curvature = NULL,
                     variances = "none",
                     covariances = TRUE,
                     intercepts = FALSE,
                     groups = "separate",
                     colors = c("black", "black"),
                     export = TRUE,
                     scale_lines = "both",
                     stars = FALSE,
                     star_levels = c(0.05, 0.01, 0.001),
                     ci = FALSE,
                     level = 0.95,
                     digits = 2,
                     drop_leading_zero = FALSE,
                     value_size = 14,
                     value_style = "plain",
                     value_background = 1,
                     value_angle = 0,
                     value_place = c(residual = "node", intercept = "line"),
                     part_labels = c(residual = "e", intercept = "1"),
                     node_labels = NULL,
                     node_style = NULL,
                     grid = c(step = 25, major = 4),
                     text_fit = c(latent = "shrink", observed = "grow", residual = "grow",
                                  intercept = "shrink")) {
  .plot_cfa(fit, standardized = standardized, include_r2 = include_r2, layout = layout,
            direction = direction, curvature = curvature, variances = variances,
            covariances = covariances, intercepts = intercepts, groups = groups,
            colors = colors, export = export, scale_lines = scale_lines, stars = stars,
            star_levels = star_levels, ci = ci, level = level, digits = digits,
            drop_leading_zero = drop_leading_zero, value_size = value_size,
            value_style = value_style, value_background = value_background, value_angle = value_angle,
            value_place = value_place, part_labels = part_labels,
            node_labels = node_labels, node_style = node_style, grid = grid,
            text_fit = text_fit, layout_given = !missing(layout), direction_given = !missing(direction),
            labels_given = !missing(part_labels))
}

#' Diagrams of plot_cfa() and plot_cfa_mi()
#'
#' @param fit,standardized,include_r2,layout,direction,curvature,variances,covariances,intercepts,groups,colors,export,scale_lines,stars,star_levels,ci,level,digits,drop_leading_zero,value_size,value_style,value_background,value_angle,value_place,part_labels,node_labels,node_style,grid,text_fit
#'   Arguments of [plot_cfa()], with the same defaults: `plot_cfa_mi()` passes on only those that
#'   the user gives.
#' @param layout_given,direction_given,labels_given Did the user give these arguments?
#' @param mi Result of `.mi_layer()`: the lines of the modification indices and the tests of the
#'   equality constraints, or `NULL` for `plot_cfa()`.
#' @return See [plot_cfa()].
#' @noRd
#' @keywords internal
.plot_cfa <- function(fit,
                      standardized = "none",
                      include_r2 = TRUE,
                      layout = "tree",
                      direction = "down",
                      curvature = NULL,
                      variances = "none",
                      covariances = TRUE,
                      intercepts = FALSE,
                      groups = "separate",
                      colors = c("black", "black"),
                      export = TRUE,
                      scale_lines = "both",
                      stars = FALSE,
                      star_levels = c(0.05, 0.01, 0.001),
                      ci = FALSE,
                      level = 0.95,
                      digits = 2,
                      drop_leading_zero = FALSE,
                      value_size = 14,
                      value_style = "plain",
                      value_background = 1,
                      value_angle = 0,
                      value_place = c(residual = "node", intercept = "line"),
                      part_labels = c(residual = "e", intercept = "1"),
                      node_labels = NULL,
                      node_style = NULL,
                      grid = c(step = 25, major = 4),
                      text_fit = c(latent = "shrink", observed = "grow", residual = "grow",
                                   intercept = "shrink"),
                      layout_given = !missing(layout),
                      direction_given = !missing(direction),
                      labels_given = !missing(part_labels),
                      mi = NULL) {
  # Before anything is assigned to `layout` and `direction`
  force(layout_given)
  force(direction_given)
  force(labels_given)

  # -- Basic checks ------------------------------------------------------------
  if (!inherits(fit, "lavaan")) {
    stop("`fit` must be a lavaan-compatible object.")
  }

  # Normalize standardized argument
  if (is.logical(standardized)) {
    std_type <- if (isTRUE(standardized)) "std.all" else "none"
  } else {
    std_type <- match.arg(standardized, c("none", "std.all", "std.lv"))
  }

  # Arguments of the layout
  given <- annotations <- NULL
  if (is.list(layout) && !is.data.frame(layout)) {
    given  <- .check_layout_list(layout)
    annotations <- given[c("texts", "arrows")]
    layout <- given$type
    layout_given <- !is.null(layout)
    if (is.null(layout)) layout <- "tree"
    if (layout == "table") {
      layout <- stats::setNames(given$nodes[c("name", "x", "y")], c("id", "x", "y"))
      # Without the residuals and intercepts
      layout <- layout[!grepl("~", layout$id, fixed = TRUE), ]
    }
  }
  if (!is.data.frame(layout) &&
      (!is.character(layout) || length(layout) != 1L ||
       !layout %in% c("tree", "circle", "auto"))) {
    rlang::abort(paste0(
      "`layout` must be \"tree\", \"circle\", \"auto\", a data frame with the columns ",
      "id, x and y, or a list with the elements type, nodes, edges, values, texts and arrows."
    ))
  }
  direction <- match.arg(direction, c("down", "up", "right", "left"))
  curvature <- .check_curvature(curvature)

  # What is drawn besides the paths
  variances <- match.arg(variances, c("none", "loops", "nodes"))
  .check_flag(covariances, "covariances")
  .check_flag(intercepts, "intercepts")
  groups <- match.arg(groups, c("separate", "tabs"))
  colors <- .check_colors(colors)
  .check_flag(export, "export")
  scale_lines <- .check_scale_lines(scale_lines)
  stars <- .check_ops(stars, "stars")
  star_levels <- .check_star_levels(star_levels)
  ci <- .check_ops(ci, "ci")
  .mi_check_share(level, "level")
  numbers <- .check_numbers(digits, drop_leading_zero)
  .check_value_size(value_size)
  value_look <- .check_value_look(value_style, value_background, value_angle)
  if (numbers$digits > 2L) value_look$is_long <- TRUE
  value_place <- .check_value_place(value_place)
  part_labels <- .check_part_labels(part_labels, labels_given)
  node_style <- .add_text_fit(text_fit, .check_node_style(node_style))
  grid <- .check_grid(grid)

  # -- Model info --------------------------------------------------------------
  info <- model_info(fit)
  own_labels <- .check_node_labels(node_labels, c(info$latent_variables, info$observed_variables))

  if (is.data.frame(layout)) {
    layout <- .check_layout_table(layout, c(info$latent_variables, info$observed_variables))
  }
  if (identical(layout, "tree") && length(info$latent_variables) == 0L) {
    if (layout_given) {
      rlang::abort(paste0(
        "`layout = \"tree\"` needs a model with latent variables. ",
        "Use `layout = \"auto\"` for this model."
      ))
    }
    layout <- "auto"
  }
  if (direction_given && !identical(layout, "tree")) {
    rlang::warn("`direction` is ignored, because it applies only to `layout = \"tree\"`.")
  }

  side_ends <- identical(layout, "tree") && direction %in% c("right", "left")

  # -- Meanstructure check (intercepts availability) ---------------------------
  meanstr <- tryCatch(lavaan::lavInspect(fit, "meanstructure"),
                      error = function(e) NA)
  has_intercepts <- isTRUE(meanstr)
  if (!has_intercepts) {
    warning("Model was not fitted with meanstructure = TRUE; intercepts will not be shown. ",
            "Refit the model with meanstructure = TRUE if you need intercepts.")
  }

  # -- Estimates: only one type (raw or standardized) --------------------------
  pe <- .complete_estimates(parameter_estimates(fit, level = level, standardized = std_type))
  extras <- .value_extras(pe, stars, star_levels, ci)

  if (!is.null(given)) {
    group_labels <- if (!isTRUE(info$is_single_group)) as.character(info$group_labels)
    texts <- .match_values(given$values, pe, group_labels)
    given <- .match_layout(given, c(info$latent_variables, info$observed_variables), pe, mi$table, value_place)
    .check_override_circles(given$overrides, info$latent_variables, node_style)
  }

  # -- R2 (compute from raw PE regardless of chosen display type) --------------
  r2 <- NULL
  if (isTRUE(include_r2)) {
    pe_raw <- parameter_estimates(fit, standardized = "none")
    r2 <- pe_raw |>
      dplyr::filter(.data$op == "r2") |>
      dplyr::transmute(group = .data$group,
                       id    = .data$lhs,
                       r2    = stringr::str_c("<i>R\u00B2</i> = ", .fnum(.data$est, numbers$tooltip))) |>
      dplyr::distinct()
  }

  # If single group, enforce group column to 1
  if (isTRUE(info$is_single_group)) {
    pe$group <- 1L
    if (!is.null(r2)) r2$group <- 1L
  }

  # -- Labels, shapes and sizes of the variables -------------------------------
  variables <- c(info$latent_variables, info$observed_variables)
  looks <- .variable_looks(info$latent_variables, info$observed_variables, own_labels, node_style)
  # Without changes, the data of the diagram stay what they were
  has_style <- length(own_labels) > 0L || length(node_style) > 0L

  nodes <- tidyr::expand_grid(
    group = seq_len(info$n_groups),
    id    = variables
  ) |>
    dplyr::arrange(.data$group, .data$id) |>
    dplyr::mutate(latent = .data$id %in% info$latent_variables)
  row <- match(nodes$id, looks$id)
  nodes$label <- looks$label[row]
  nodes$shape <- looks$shape[row]
  nodes$font.size <- looks$font[row]
  if (has_style) {
    nodes <- .add_style(nodes, ifelse(nodes$latent, "latent", "observed"), looks[row, ], node_style)
  } else {
    # Circles of one size, and boxes that grow. Without a maximum, vis.js does not break the label into lines.
    nodes$widthConstraint.minimum  <- .least_text(looks$least_x[row], TRUE)
    nodes$heightConstraint.minimum <- .least_text(looks$least_y[row], !nodes$latent)
    nodes$color.background <- "white"
    nodes$color.border     <- "black"
  }

  # Variables that the model of a group does not contain are not drawn there
  if (!isTRUE(info$is_single_group)) {
    nodes <- dplyr::semi_join(nodes, .group_variables(fit, variables), by = c("group", "id"))
  }

  # -- (Residual) variances ----------------------------------------------------
  sigma <- .named_variances(pe) |>
    dplyr::mutate(sigma = stringr::str_c(
      "<i>", .data$name, "</i> = ", .est_ci(.data$est, .data$ci.lower, .data$ci.upper, numbers$tooltip)
    )) |>
    dplyr::select("group", id = "lhs", "sigma")

  # -- Intercepts (if available) -----------------------------------------------
  nu <- NULL
  if (has_intercepts) {
    nu <- pe |>
      dplyr::filter(.data$op == "~1") |>
      dplyr::mutate(nu = stringr::str_c(
        "<i>Int</i> = ", .est_ci(.data$est, .data$ci.lower, .data$ci.upper, numbers$tooltip)
      )) |>
      dplyr::select("group", id = "lhs", "nu")
  }

  # -- Thresholds (categorical) -----------------------------------------------
  tau <- NULL
  if (isTRUE(info$is_categorical)) {
    tau <- pe |>
      dplyr::filter(.data$op == "|") |>
      dplyr::group_by(.data$group, id = .data$lhs) |>
      dplyr::summarise(
        tau = stringr::str_c(.fnum(.data$est, numbers$tooltip), collapse = ", "),
        .groups = "drop"
      ) |>
      dplyr::mutate(tau = stringr::str_c("Thresholds: ", .data$tau))
  }

  # -- Join node info & build tooltips -----------------------------------------
  nodes <- nodes

  if (!is.null(r2)) {
    nodes <- dplyr::left_join(nodes, r2, by = c("group", "id"))
  }
  nodes <- dplyr::left_join(nodes, sigma, by = c("group", "id"))

  if (!is.null(nu)) {
    nodes <- dplyr::left_join(nodes, nu, by = c("group", "id"))
  }
  if (!is.null(tau)) {
    nodes <- dplyr::left_join(nodes, tau, by = c("group", "id"))
  }

  nodes <- nodes |>
    dplyr::rowwise() |>
    dplyr::mutate(
      title = {
        # Pick whatever of these columns exist:
        parts <- dplyr::c_across(dplyr::any_of(c("sigma", "nu", "tau", "r2")))
        parts <- parts[!is.na(parts) & nzchar(parts)]
        paste(parts, collapse = "<br>")
      }
    ) |>
    dplyr::ungroup()

  # -- Edges -------------------------------------------------------------------
  edges <- pe |>
    # Arrows go from `from` to `to`: factor to indicator, predictor (right of `~`) to outcome,
    # and indicator (right of `<~`) to composite
    dplyr::transmute(from = ifelse(.data$op %in% c("~", "<~"), .data$rhs, .data$lhs),
                     to   = ifelse(.data$op %in% c("~", "<~"), .data$lhs, .data$rhs),
                     group = .data$group,
                     op    = .data$op,
                     est   = .data$est,
                     ci.lower = .data$ci.lower,
                     ci.upper = .data$ci.upper,
                     se = .data$se,
                     z  = .data$z,
                     pvalue = .data$pvalue) |>
    dplyr::filter(.data$from != .data$to, .data$op %in% c("=~", "<~", "~", "~~")) |>
    dplyr::mutate(
      arrows = ifelse(.data$op == "~~", "to;from", "to"),
      hidden = FALSE,
      smooth = dplyr::if_else(.data$op == "~~", TRUE, FALSE),
      width  = .rescale(.data$est^2, endpoints = c(1, 5)),
      `color.opacity` = .rescale(.data$width, endpoints = c(0.2, 1)),
      # Estimates that do not exist are shown as such, e.g. standardized ones with a negative variance
      label  = dplyr::coalesce(.value_text(.data$est, .data$op, numbers), format(.data$est)),
      length = dplyr::if_else(.data$op %in% c("=~", "<~"), 150L, 50L)
    ) |>
    tibble::as_tibble()
  edges$title <- .estimate_title(edges, "Coef", numbers$tooltip)
  # After the common scale, so that one kind of lines does not change the others
  edges$width[!scale_lines[edges$op] %in% c("both", "width")] <- 2
  edges$`color.opacity`[!scale_lines[edges$op] %in% c("both", "opacity")] <- 1

  # -- Hidden helper edges to keep adjacent indicators aligned -----------------
  hidden <- edges |>
    dplyr::filter(.data$op == "=~") |>
    dplyr::group_by(.data$from, .data$group) |>
    dplyr::transmute(
      from   = .data$to,
      to     = dplyr::lead(.data$from),
      group  = .data$group,
      hidden = TRUE,
      width  = 1,
      smooth = FALSE
    ) |>
    tidyr::drop_na() |>
    dplyr::ungroup()

  edges <- dplyr::bind_rows(edges, hidden)

  # -- Variances and intercepts to be drawn --------------------------------------
  parts <- .diagram_parts(
    pe,
    variances = variances,
    zero      = if (intercepts && has_intercepts) .zero_intercepts(fit)
  ) |>
    .label_parts(value_place, part_labels, c(info$observed_variables, info$latent_variables), numbers)

  # -- Layout: one for all panels, from the edges of all groups -----------------
  coords <- .compute_layout(
    observed  = info$observed_variables,
    latent    = info$latent_variables,
    edges     = .union_edges(edges),
    layout    = layout,
    direction = direction,
    parts     = parts,
    looks     = looks,
    sizes     = .part_sizes(node_style, parts),
    has_wide  = .has_wide_parts(parts, extras),
    value_half = .value_half(.has_wide_parts(parts, extras), length(extras$stars) > 0L, value_size, numbers$digits),
    longer     = .longer_by(numbers$digits),
    wide_paths = "=~" %in% extras$ci
  )
  nodes <- dplyr::left_join(nodes, coords[c("id", "x", "y")], by = "id")

  curve <- function(edges, start = NULL, end = NULL, beyond = NULL) {
    .set_curvature(edges, coords, info$latent_variables, curvature,
                   tree = identical(layout, "tree"), start = start, end = end, beyond = beyond)
  }
  edges <- curve(edges)
  if (side_ends) edges <- .add_side_ends(edges, coords)

  # Dropped only here, so that the positions and widths do not depend on it
  if (!covariances) edges <- edges[!edges$op %in% "~~", ]

  if (nrow(parts) > 0L) {
    full  <- .add_parts(nodes, edges, parts, coords, info$latent_variables, curve,
                        wide = .has_wide_parts(parts, extras), value_size = value_size,
                        style = node_style,
                        arc_ends = if (side_ends && !is.null(mi$lines)) .mi_arc_ends(mi$lines, parts, coords),
                        has_stars = length(extras$stars) > 0L, numbers = numbers)
    nodes <- full$nodes
    edges <- full$edges
  }
  # Shapes of the nodes with values, which have no room for more
  op <- .node_op(nodes)
  with_value <- unique(nodes$shape[op %in% c("~~", "~1")[value_place == "node"]])
  caption <- NULL
  if (!is.null(extras)) {
    edges$label <- .extend_values(edges, extras, numbers)
    caption <- .extras_caption(edges, extras, level, with_value)
  }
  # From the default places, like the arcs of the model; only loops and intercepts depend on them
  mi_edges <- if (!is.null(mi$lines)) {
    .mi_edges(mi$lines, nodes, edges, coords, info$latent_variables, curvature,
              tree = identical(layout, "tree"), group_labels = info$group_labels)
  }
  if (side_ends && !is.null(mi_edges)) mi_edges <- .add_side_ends(mi_edges, coords)
  if (!is.null(given)) {
    nodes <- .move_nodes(nodes, given,
                         .override_shifts(nodes, given$overrides, looks, names(own_labels), node_style, value_place,
                                          numbers$digits))
  }
  edits <- if (!is.null(given)) .edits_data(given$edits, info$latent_variables)
  texts <- if (!is.null(given)) .shown_texts(texts, nodes, edges, value_place, group_labels)

  # Black is the color of the network (.vis_network())
  if (any(colors != "#000000")) {
    is_path <- edges$op %in% c("=~", "<~", "~") | (edges$op %in% "~~" & edges$from != edges$to)
    sign <- ifelse(edges$est < 0, "negative", "positive")
    edges$`color.color` <- ifelse(is_path & !is.na(sign), colors[sign], "#000000")
  }
  if (!is.null(mi)) edges <- .mi_add_edges(edges, mi_edges, mi$data$y)
  if (!is.null(mi) && !is.null(caption)) {
    mi$data$caption <- paste0(mi$data$caption, "<br>Values of the model: ", caption)
  }
  if (!is.null(mi$constraints)) {
    equal <- .mi_add_constraints(edges, nodes, mi$constraints, info$group_labels, with_value, numbers)
    edges <- equal$edges
    mi$data$constraints <- c(list(index = !is.null(mi$lines)), equal$data)
  }

  # Without these columns, the values have the size 14 of vis.js and the border of .vis_network(). With
  # two lines, the white border around the text of one line would cover the line above it.
  if (value_size != 14) edges$`font.size` <- value_size
  two_lines <- grepl("\n", edges$label, fixed = TRUE)
  if (value_size != 14 || any(two_lines)) {
    edges$`font.strokeWidth` <- ifelse(two_lines, 2, 10) * value_size / 14
  }

  # -- Nest per-group and prepare panel labels ---------------------------------
  nested_nodes <- nodes |>
    dplyr::group_by(.data$group) |>
    tidyr::nest(.key = "nodes")

  nested_edges <- edges |>
    dplyr::group_by(.data$group) |>
    tidyr::nest(.key = "edges")

  nested <- dplyr::left_join(nested_nodes, nested_edges, by = "group") |>
    dplyr::mutate(
      main = {
        tlabel <- switch(std_type,
                         "none"    = "Raw estimates",
                         "std.all" = "Standardized (std.all)",
                         "std.lv"  = "Standardized (std.lv)")
        if (isTRUE(info$is_single_group)) {
          tlabel
        } else {
          grp <- factor(.data$group,
                        levels = seq_len(info$n_groups),
                        labels = info$group_labels)
          stringr::str_c(tlabel, ", ", grp)
        }
      }
    ) |>
    dplyr::ungroup()

  # -- Build and return all panels --------------------------------------------
  overrides <- .override_data(given$overrides, nodes, names(own_labels), node_style, value_place,
                              panel = export, digits = numbers$digits, texts = texts, annotations = annotations)
  if (groups == "tabs" && !isTRUE(info$is_single_group)) {
    widgets <- list(.vis_tabs(
      nested$nodes, nested$edges,
      titles = nested$main, labels = info$group_labels[nested$group], edits = edits,
      values = value_look, grid = grid
    ))
  } else {
    widgets <- purrr::pmap(nested[c("nodes","edges","main")], .vis_network, edits = edits,
                           has_looks = length(overrides$looks) > 0L || length(overrides$texts) > 0L,
                           values = value_look, grid = grid)
  }
  if (is.null(mi) && !is.null(caption)) {
    widgets <- lapply(widgets, htmlwidgets::onRender, .js_caption(), data = list(caption = caption))
  }
  widgets <- lapply(seq_along(widgets), function(i) {
    # A diagram of its own shows the texts of its group
    if (length(overrides$texts) > 0L && length(widgets) > 1L) overrides$group <- group_labels[nested$group[i]]
    htmlwidgets::onRender(widgets[[i]], .js_override(), data = overrides)
  })
  if (!is.null(mi)) widgets <- lapply(widgets, htmlwidgets::onRender, .js_mi(), data = mi$data)
  widgets <- lapply(widgets, function(widget) {
    widget |>
      htmlwidgets::onRender(.js_svg()) |>
      htmlwidgets::onRender(.js_center())
  })
  if (export) {
    data <- list(
      type   = if (is.data.frame(layout)) "table" else layout,
      placed = I(paste(given$attached$id, given$attached$op,
                       ifelse(given$attached$op == "~~", given$attached$id, "")) |> trimws())
    )
    if (!is.null(mi)) data$both <- I(.mi_in_model(mi$lines, pe))
    # With tabs, the browser knows which group is shown
    labels <- if (length(widgets) > 1L) as.character(info$group_labels[nested$group]) else ""
    widgets <- Map(function(widget, label) {
      htmlwidgets::onRender(widget, .js_export(), data = c(data, label = label))
    }, widgets, labels, USE.NAMES = FALSE)
  }
  widgets
}
