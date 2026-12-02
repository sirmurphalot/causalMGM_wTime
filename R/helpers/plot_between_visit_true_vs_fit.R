###############################################################################
# plot_between_visit_true_vs_fit()
#
# River-type comparison of the BETWEEN-visit structure: one vertical column of
# nodes per visit, with the same node heights in every column. Two panels,
# stacked:
#   Top:    the TRUE between-visit edges (lagged and autoregressive).
#   Bottom: the ESTIMATED between-visit edges from a fitted rCausalMGM graph
#           (e.g. fit$graph.min from mgmpcCV), compared against the truth.
# Within-visit edges are NOT drawn here (see plot_within_visit_true_vs_fit()).
#
# HOW EDGES ARE DRAWN
#   A between-visit edge joins a node in one column to a node in the next
#   column, so it runs left to right as an S-shaped curve. Both ends of each
#   curve are horizontal, so the arrowhead points into the later visit.
#   Autoregressive edges (same variable) are straight horizontal lines.
#
# HOW EDGES ARE WEIGHTED
#   rCausalMGM graphs store no coefficients, so for the fitted graph we refit
#   each child on ALL of its estimated parents (within-visit and between-visit
#   together), so the between-visit coefficients are not contaminated by the
#   within-visit ones.
#   Strength of an edge = SD (across patients) of that parent's contribution
#   to the child's linear predictor:
#     * continuous -> continuous: the regression coefficient on the standardized
#       data, so it keeps its sign (blue +, red -). For the truth it equals
#       sim$edges$weight_obs.
#     * any edge with a categorical end: the sign is not meaningful (category
#       coding is arbitrary), so it is unsigned and drawn in grey.
#   Line width is the strength, on one scale for both panels (no legend for
#   it), so a fitted edge drawn thicker than its true counterpart really was
#   estimated as stronger.
#
# HOW THE FIT IS COMPARED WITH THE TRUTH (bottom panel, line style)
#   solid      = correct (true edge, same direction)
#   dot-dash   = reversed (true adjacency, wrong direction)
#   dashed     = undirected (true adjacency, left unoriented; no arrowhead)
#   dotted     = extra (no such adjacency in the truth)
#   two-dash   = true edge the fit MISSED: drawn in the bottom panel in its sign
#                colour, at its true width, with no arrowhead
#
# ARGUMENTS
#   sim        output of simulate_causal_data()
#   fit_graph  a PC-type rCausalMGM graph, e.g. fit$graph.min or fit$graph.1se.
#              Its cross-visit edges must join consecutive visits and point
#              forward in time.
#   save_path  where the PNG is written (missing folders are created)
#   col_gap    horizontal distance between visit columns (data units)
#   node_gap   inches by which each curve stops short of a node centre; raise
#              it if arrowheads hide under the nodes, lower it if they float
#   width_in, height_in  size of the saved figure (inches)
#
# RETURNS (invisibly) a list:
#   plot          the ggplot object
#   true_edges    one row per true between-visit edge, with its strength, how
#                 the fit treated it (fit_status), and the estimated strength
#                 when the fit got it right (est_strength)
#   fitted_edges  one row per estimated between-visit edge, with its estimated
#                 strength and its status versus the truth
#
# REQUIRES ggplot2 (loaded) and nnet (a recommended package that ships with R).
###############################################################################
plot_between_visit_true_vs_fit <- function(
  sim,
  fit_graph,
  save_path = here::here("outputs", "trueBetweenVisit_vs_fitGraph.png"),
  col_gap   = 3,
  node_gap  = 0.17,
  width_in  = 9,
  height_in = 12
) {

  ## ==========================================================================
  ## 0. Bookkeeping
  ## ==========================================================================
  n_visits <- length(sim$within_visit)
  vars     <- rownames(sim$within_visit[[1]])
  p        <- length(vars)

  ## Node names in simulator order: X1_v1, ..., Xp_v1, X1_v2, ...
  node_names <- unlist(sim$tiers, use.names = FALSE)
  var_of     <- setNames(rep(vars, times = n_visits), node_names)
  visit_of   <- setNames(rep(seq_len(n_visits), each = p), node_names)
  is_cat     <- setNames(
    sim$var_info$type[match(vars, sim$var_info$variable)] == "categorical",
    vars)

  pos_col       <- "#2166AC"                        # positive
  neg_col       <- "#B2182B"                        # negative
  undirected_lt <- "44"                             # dash pattern, no arrowhead

  ## Nodes sit in a column per visit, top to bottom in variable order (X1 top).
  node_y <- setNames(rev(seq_len(p)), vars)

  ## ==========================================================================
  ## 1. Parse the fitted graph
  ## ==========================================================================
  ## rCausalMGM stores edges as strings such as "X1_v1 --> X4_v2"
  ## (node, edge type, node). A PC-type graph has only "-->" and "---".
  stopifnot("fit_graph has no edges" = length(fit_graph$edges) > 0)
  parts <- do.call(rbind, strsplit(fit_graph$edges, " "))
  fe <- data.frame(from = parts[, 1], type = parts[, 2], to = parts[, 3],
                   stringsAsFactors = FALSE)
  stopifnot(
    "fit_graph has node names that are not in sim" =
      all(c(fe$from, fe$to) %in% node_names),
    "only PC-type graphs (edge types --> and ---) are supported" =
      all(fe$type %in% c("-->", "---")))

  ## Strength of every fitted directed edge: refit each child on ALL of its
  ## estimated parents, then take the SD of each parent's contribution.
  fe$strength <- rep(NA_real_, nrow(fe))
  fe$signed   <- rep(FALSE, nrow(fe))
  for (ch in unique(fe$to[fe$type == "-->"])) {
    pa_all <- fe$from[fe$type == "-->" & fe$to == ch]
    X  <- sim$data[pa_all]                  # parents (data.frame, keeps factors)
    y  <- sim$data[[ch]]
    mm <- model.matrix(~ ., data = X)       # intercept + parent columns
    ## attr "assign": 0 for the intercept, j for columns of the j-th parent
    ## (a categorical parent gets several dummy columns with the same j).
    term_of_col <- attr(mm, "assign")

    if (is.numeric(y)) {
      ## Continuous child: least-squares fit (qr.coef gives NA if aliased).
      B <- matrix(qr.coef(qr(mm), y), nrow = 1)
    } else {
      ## Categorical child: multinomial logit (binary children included).
      ## "mm - 1" because mm already contains the intercept column.
      mfit <- nnet::multinom(y ~ mm - 1, trace = FALSE)
      B <- coef(mfit)                       # (categories - 1) x ncol(mm)
      if (is.null(dim(B))) B <- matrix(B, nrow = 1)   # binary case
    }
    B[is.na(B)] <- 0

    for (pa in pa_all) {
      cols <- which(term_of_col == match(pa, pa_all))
      row  <- which(fe$from == pa & fe$to == ch & fe$type == "-->")
      if (is.numeric(y) && is.numeric(sim$data[[pa]])) {
        ## continuous -> continuous: the (signed) coefficient itself
        fe$strength[row] <- B[1, cols]
        fe$signed[row]   <- TRUE
      } else {
        ## SD of this parent's contribution, root-mean-square over logits
        contrib <- mm[, cols, drop = FALSE] %*% t(B[, cols, drop = FALSE])
        fe$strength[row] <- sqrt(mean(apply(contrib, 2, var)))
      }
    }
  }

  ## Keep only between-visit edges (ends at different visits).
  fb <- fe[visit_of[fe$from] != visit_of[fe$to], , drop = FALSE]
  rownames(fb) <- NULL
  ## An undirected edge has no direction, so write it earlier-visit first.
  swap <- fb$type == "---" & visit_of[fb$from] > visit_of[fb$to]
  tmp        <- fb$from[swap]
  fb$from[swap] <- fb$to[swap]
  fb$to[swap]   <- tmp
  stopifnot(
    "between-visit edges must join consecutive visits" =
      all(visit_of[fb$to] - visit_of[fb$from] == 1),
    "between-visit edges must point forward in time" =
      all(fb$type == "---" | visit_of[fb$to] > visit_of[fb$from]))

  ## ==========================================================================
  ## 2. True between-visit edges and their strength
  ## ==========================================================================
  te <- sim$edges[sim$edges$type != "within", , drop = FALSE]
  rownames(te) <- NULL
  te$strength <- rep(NA_real_, nrow(te))
  te$signed   <- rep(FALSE, nrow(te))

  for (k in seq_len(nrow(te))) {
    pa_var <- te$from_var[k]
    ch_var <- te$to_var[k]

    ## SD of the number the parent passes to its children (its "signal" in
    ## the simulator): 1 for a standardized continuous parent; for a
    ## categorical parent, the SD of its level scores across patients.
    ## Category labels are "c1", "c2", ... so sub() recovers the index.
    if (is_cat[[pa_var]]) {
      cat_idx <- as.integer(sub("^c", "",
                                as.character(sim$data[[te$from[k]]])))
      sd_sig  <- sd(sim$discrete_params$level_scores[[pa_var]][cat_idx])
    } else {
      sd_sig <- 1
    }

    if (!is_cat[[ch_var]]) {
      ## Continuous child: contribution = weight_obs * signal.
      te$strength[k] <- te$weight_obs[k] * sd_sig
      te$signed[k]   <- !is_cat[[pa_var]]
      if (!te$signed[k]) te$strength[k] <- abs(te$strength[k])
    } else {
      ## Categorical child: the parent shifts the log-odds of category k
      ## versus the reference (first observed) category by
      ##   weight * signal * (slope_k - slope_ref).
      ## Summarize over categories exactly as for the fitted model above.
      lev   <- as.integer(sub("^c", "", levels(sim$data[[te$to[k]]])))
      slope <- sim$discrete_params$cat_slopes[[ch_var]]
      dw    <- slope[lev[-1]] - slope[lev[1]]
      te$strength[k] <- abs(te$weight[k]) * sd_sig * sqrt(mean(dw^2))
    }
  }

  ## ==========================================================================
  ## 3. Compare the fitted edges with the truth
  ## ==========================================================================
  true_key <- paste(te$from, te$to, sep = "|")
  fwd_key  <- paste(fb$from, fb$to, sep = "|")
  rev_key  <- paste(fb$to, fb$from, sep = "|")
  adjacent_in_truth <- fwd_key %in% true_key | rev_key %in% true_key

  fb$status <- ifelse(!adjacent_in_truth, "extra",
               ifelse(fb$type == "---", "undirected",
               ifelse(fwd_key %in% true_key, "correct", "reversed")))

  ## How the fit treated each TRUE edge.
  te$fit_status <- rep("missed", nrow(te))
  te$fit_status[true_key %in% fwd_key[fb$type == "-->"]] <- "correct"
  te$fit_status[true_key %in% rev_key[fb$type == "-->"]] <- "reversed"
  te$fit_status[true_key %in%
                  c(fwd_key, rev_key)[rep(fb$type == "---", 2)]] <- "undirected"
  ## Estimated strength next to the true one, for correctly oriented edges.
  te$est_strength <- fb$strength[match(true_key,
                                       ifelse(fb$status == "correct",
                                              fwd_key, NA))]

  ## ==========================================================================
  ## 4. One table of everything to draw
  ## ==========================================================================
  top_label <- "True between-visit relationships"
  bot_label <- sprintf("Estimated between-visit relationships (%s)",
                       fit_graph$algorithm)
  panel_levels <- c(top_label, bot_label)

  ## One strength scale for both panels (drives the line width).
  all_s <- abs(c(te$strength, fb$strength))
  max_s <- if (any(is.finite(all_s))) max(all_s, na.rm = TRUE) else 1

  n_t <- nrow(te)
  n_f <- nrow(fb)
  missed <- te$fit_status == "missed"
  n_m <- sum(missed)

  ## rep() everywhere so that empty sets still give valid (0-row) tables.
  ## `mag` is the strength (absolute value); the width scale turns it into a
  ## line width, so the same value means the same width in both panels.
  E <- rbind(
    data.frame(panel = rep(top_label, n_t), layer = rep("directed", n_t),
               from = te$from, to = te$to,
               sgn = ifelse(!te$signed, "unsigned",
                            ifelse(te$strength > 0, "positive", "negative")),
               mag = abs(te$strength),
               lt = rep("true", n_t), stringsAsFactors = FALSE),
    data.frame(panel = rep(bot_label, n_f),
               layer = ifelse(fb$type == "-->", "directed", "undirected"),
               from = fb$from, to = fb$to,
               sgn = ifelse(fb$type == "---" | !fb$signed | is.na(fb$strength),
                            "unsigned",
                            ifelse(fb$strength > 0, "positive", "negative")),
               mag = ifelse(is.na(fb$strength), 0, abs(fb$strength)),
               lt = fb$status, stringsAsFactors = FALSE),
    data.frame(panel = rep(bot_label, n_m), layer = rep("undirected", n_m),
               from = te$from[missed], to = te$to[missed],
               sgn = ifelse(!te$signed[missed], "unsigned",
                            ifelse(te$strength[missed] > 0, "positive", "negative")),
               mag = abs(te$strength[missed]),
               lt = rep("missed", n_m), stringsAsFactors = FALSE)
  )

  ## ==========================================================================
  ## 5. Curve geometry (cubic Bezier curves from column to column)
  ## ==========================================================================
  ## Scale from data units to inches along x (the only axis the curves need).
  ## coord_cartesian() below does not force equal x and y scales.
  panel_w_in <- width_in - 0.4
  in_per_x   <- panel_w_in / (n_visits * col_gap)
  g_x        <- node_gap / in_per_x        # node_gap inches, in x data units

  E$x0 <- unname(col_gap * visit_of[E$from])
  E$y0 <- unname(node_y[var_of[E$from]])
  E$x1 <- unname(col_gap * visit_of[E$to])
  E$y1 <- unname(node_y[var_of[E$to]])

  ## Each curve starts and ends horizontally, so the arrowhead points into the
  ## later visit. The control points sit half a column in from each end.
  E$sx0 <- E$x0 + g_x                       # start, just clear of the node
  E$sx1 <- E$x1 - g_x                       # end, just short of the node
  half  <- (E$sx1 - E$sx0) / 2
  E$c1x <- E$sx0 + half                     # control point after the start
  E$c1y <- E$y0
  E$c2x <- E$sx1 - half                     # control point before the end
  E$c2y <- E$y1

  ## Points along each curve:
  ## B(s) = (1-s)^3 P0 + 3(1-s)^2 s C1 + 3(1-s) s^2 C2 + s^3 P1.
  n_pts <- 40
  id <- rep(seq_len(nrow(E)), each = n_pts)
  s  <- rep(seq(0, 1, length.out = n_pts), times = nrow(E))
  bez <- function(p0, c1, c2, p1) {
    (1 - s)^3 * p0[id] + 3 * (1 - s)^2 * s * c1[id] +
      3 * (1 - s) * s^2 * c2[id] + s^3 * p1[id]
  }
  paths <- data.frame(
    id    = id,
    panel = factor(E$panel[id], levels = panel_levels),
    layer = E$layer[id], sgn = E$sgn[id], mag = E$mag[id], lt = E$lt[id],
    x = bez(E$sx0, E$c1x, E$c2x, E$sx1),
    y = bez(E$y0,  E$c1y, E$c2y, E$y1),
    stringsAsFactors = FALSE)

  ## ==========================================================================
  ## 6. Nodes and labels (shared by both panels)
  ## ==========================================================================
  node_grid <- data.frame(
    var  = rep(vars, times = n_visits),
    x    = col_gap * rep(seq_len(n_visits), each = p),
    y    = rep(unname(node_y[vars]), times = n_visits),
    type = rep(ifelse(unname(is_cat[vars]), "categorical", "continuous"),
               times = n_visits))
  col_labels <- data.frame(x = col_gap * seq_len(n_visits),
                           y = p + 0.9,
                           label = sprintf("Visit %d", seq_len(n_visits)))
  ## Blank layer so that both panels exist even if one has no edges.
  panel_frame <- data.frame(panel = factor(panel_levels, levels = panel_levels),
                            x = col_gap, y = 1)

  ## Legend keys. ggplot draws a key for a legend entry only when some layer
  ## holds that value, so these off-panel rows supply every entry, including
  ## ones this fit does not use. They sit outside the plot window (clipped, so
  ## never visible) and are excluded from the legend that they do not belong to.
  key_x <- -100
  key_dir <- data.frame(lt = c("correct", "reversed", "extra"),
                        x = key_x, xend = key_x + 0.5,
                        y = key_x, yend = key_x, stringsAsFactors = FALSE)
  key_undir <- data.frame(lt = c("undirected", "missed"),
                          x = key_x, xend = key_x + 0.5,
                          y = key_x, yend = key_x, stringsAsFactors = FALSE)
  key_col <- data.frame(sgn = c("positive", "negative", "unsigned"),
                        x = key_x, xend = key_x + 0.5,
                        y = key_x, yend = key_x, stringsAsFactors = FALSE)
  key_arrow <- arrow(length = unit(0.12, "inches"), type = "closed")

  ## Key for a line style: a sample of the line, with a solid arrowhead unless
  ## the style is undirected. The arrowhead is drawn on its own so the dash
  ## pattern does not break it up.
  key_line <- function(data, params, size) {
    lwd <- data$linewidth * ggplot2::.pt
    line <- grid::segmentsGrob(0.05, 0.5, 0.95, 0.5,
                               gp = grid::gpar(col = "grey20", lwd = lwd,
                                               lty = data$linetype,
                                               lineend = "butt"))
    if (data$linetype %in% c(undirected_lt, "twodash")) return(line)
    head <- grid::segmentsGrob(0.8, 0.5, 0.95, 0.5, arrow = key_arrow,
                               gp = grid::gpar(col = "grey20", fill = "grey20",
                                               lwd = lwd, lty = "solid"))
    grid::grobTree(line, head)
  }

  ## ==========================================================================
  ## 7. Build the plot
  ## ==========================================================================
  g <- ggplot() +
    geom_blank(data = panel_frame, aes(x = x, y = y)) +
    geom_segment(data = key_dir,
                 aes(x = x, y = y, xend = xend, yend = yend, linetype = lt),
                 colour = "grey20", linewidth = 1.2, key_glyph = key_line,
                 show.legend = c(linetype = TRUE, colour = FALSE,
                                 linewidth = FALSE)) +
    geom_segment(data = key_undir,
                 aes(x = x, y = y, xend = xend, yend = yend, linetype = lt),
                 colour = "grey20", linewidth = 1.2, key_glyph = key_line,
                 show.legend = c(linetype = TRUE, colour = FALSE,
                                 linewidth = FALSE)) +
    geom_segment(data = key_col,
                 aes(x = x, y = y, xend = xend, yend = yend, colour = sgn),
                 linetype = "solid", linewidth = 1.6, arrow = key_arrow,
                 show.legend = c(colour = TRUE, linetype = FALSE,
                                 linewidth = FALSE)) +
    ## Undirected estimates and missed true edges: no arrowheads.
    ## The legend keys come from the key_* layers above, so these draw none.
    geom_path(data = paths[paths$layer == "undirected", ],
              aes(x = x, y = y, group = id, colour = sgn,
                  linewidth = mag, linetype = lt),
              show.legend = FALSE) +
    ## Directed edges: arrowhead at the effect (the later visit).
    geom_path(data = paths[paths$layer == "directed", ],
              aes(x = x, y = y, group = id, colour = sgn,
                  linewidth = mag, linetype = lt),
              arrow = arrow(length = unit(0.12, "inches"), type = "closed"),
              show.legend = FALSE) +
    geom_point(data = node_grid, aes(x = x, y = y, fill = type),
               shape = 21, size = 11, colour = "grey30") +
    geom_text(data = node_grid, aes(x = x, y = y, label = var), size = 4.5) +
    geom_text(data = col_labels, aes(x = x, y = y, label = label),
              size = 5.5, fontface = "bold") +
    scale_colour_manual(
      name   = "Colour = sign",
      values = c(positive = pos_col, negative = neg_col, unsigned = "grey35"),
      limits = c("positive", "negative", "unsigned"),
      labels = c(positive = "positive (blue)",
                 negative = "negative (red)",
                 unsigned = "grey: no sign (categorical end)")) +
    scale_linewidth(
      range  = c(0.5, 6.5) / ggplot2::.pt,
      limits = c(0, max_s),
      guide  = "none") +
    scale_linetype_manual(
      name   = "Line style (bottom)",
      values = c(true = "solid", correct = "solid", reversed = "1343",
                 undirected = undirected_lt, extra = "13", missed = "twodash"),
      limits = c("correct", "reversed", "undirected", "extra", "missed"),
      na.value = "solid",                      # the top panel's "true" edges
      labels = c(correct    = "correct direction",
                 reversed   = "direction reversed",
                 undirected = "adjacent, no direction",
                 extra      = "not in the truth",
                 missed     = "true edge, missed by fit")) +
    scale_fill_manual(values = c(continuous = "#DCE9F5",
                                 categorical = "#FBE3C8"),
                      guide = "none") +
    guides(colour   = guide_legend(order = 1,
                                   override.aes = list(linewidth = 1.6)),
           linetype = guide_legend(order = 2,
                                   override.aes = list(linewidth = 1.2,
                                                       colour = "grey20"))) +
    facet_wrap(~ panel, ncol = 1) +
    coord_cartesian(xlim = c(0.5 * col_gap, (n_visits + 0.5) * col_gap),
                    ylim = c(0.5, p + 1.4), expand = FALSE) +
    labs(
      title    = "Between-visit structure: truth (top) vs. fitted graph (bottom)",
      subtitle = paste0(
        "Node fill: blue = continuous, orange = categorical.")
    ) +
    theme_void() +
    theme(
      strip.text      = element_text(size = 16, margin = margin(b = 6)),
      plot.title      = element_text(size = 18, face = "bold", hjust = 0.5),
      plot.subtitle   = element_text(size = 12, hjust = 0.5),
      legend.position = "bottom",
      legend.box      = "horizontal",
      legend.direction = "vertical",
      legend.spacing.x = unit(1.5, "cm"),
      legend.key.width = unit(2.4, "cm"),
      legend.text     = element_text(size = 12),
      legend.title    = element_text(size = 12, face = "bold"),
      plot.margin     = margin(10, 10, 10, 10)
    )

  ## ==========================================================================
  ## 8. Save, summarize, return
  ## ==========================================================================
  dir.create(dirname(save_path), showWarnings = FALSE, recursive = TRUE)
  ggsave(save_path, plot = g, width = width_in, height = height_in,
         dpi = 130, bg = "white")

  cat("Estimated between-visit edges, by agreement with the truth:\n")
  print(table(factor(fb$status,
                     levels = c("correct", "reversed", "undirected", "extra"))))
  cat(sprintf("True between-visit edges missed: %d of %d\n", n_m, n_t))

  invisible(list(plot = g, true_edges = te, fitted_edges = fb))
}
