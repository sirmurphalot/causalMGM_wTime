###############################################################################
# plot_within_visit_true_vs_fit()
#
# River-type comparison of the WITHIN-visit structure: one circle of nodes per
# visit, with each variable at the same angle on every circle. Two panels,
# stacked:
#   Top:    the TRUE within-visit edges at each visit.
#   Bottom: the ESTIMATED within-visit edges from a fitted rCausalMGM graph
#           (e.g. fit$graph.min from mgmpcCV), drawn as directed arrows and
#           compared against the truth.
# Between-visit (lagged / autoregressive) edges are NOT drawn here.
#
# HOW EDGES ARE DRAWN
#   A within-visit edge joins two nodes on the SAME circle, so it is drawn as
#   an arc. Each arc bulges to the LEFT of its direction of travel (from the
#   cause to the effect), so an edge and its reverse bulge to opposite sides
#   and do not sit on top of each other. The arrowhead sits at the effect.
#
# HOW EDGES ARE WEIGHTED (same scale in both panels)
#   rCausalMGM graphs store no coefficients, so for the fitted graph we refit
#   each child on ALL of its estimated parents (including parents from the
#   previous visit; leaving those out would let the within-visit coefficients
#   absorb the carry-over from the last visit).
#   Strength of an edge = SD (across patients) of that parent's contribution
#   to the child's linear predictor:
#     * continuous -> continuous: this is just the regression coefficient on
#       the standardized data, so it keeps its sign (blue +, red -). For the
#       truth it equals sim$edges$weight_obs.
#     * any edge with a categorical end: the sign is not meaningful (category
#       coding is arbitrary), so it is unsigned and drawn in grey. For a
#       categorical child the contribution is on the log-odds scale (each
#       category vs. the first one), summarized as a root-mean-square.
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
#   fit_graph  a PC-type rCausalMGM graph, e.g. fit$graph.min or fit$graph.1se
#   save_path  where the PNG is written (missing folders are created)
#   col_gap    horizontal distance between visit circles (data units)
#   bulge      how far an arc bulges sideways, as a fraction of its chord length
#   node_gap   inches by which each arc stops short of a node centre; raise it
#              if arrowheads hide under the nodes, lower it if they float
#   width_in, height_in  size of the saved figure (inches)
#
# RETURNS (invisibly) a list:
#   plot          the ggplot object
#   true_edges    one row per true within-visit edge, with its strength, how
#                 the fit treated it (fit_status), and the estimated strength
#                 when the fit got it right (est_strength)
#   fitted_edges  one row per estimated within-visit edge, with its estimated
#                 strength and its status versus the truth
#
# REQUIRES ggplot2 (loaded) and nnet (a recommended package that ships with
# R). Like simulate_causal_data(), it defines no functions inside itself.
###############################################################################
plot_within_visit_true_vs_fit <- function(
  sim,
  fit_graph,
  save_path = here::here("outputs", "trueWithinVisit_vs_fitGraph.png"),
  col_gap   = 3,
  bulge     = 0.18,
  node_gap  = 0.17,
  width_in  = 9,
  height_in = 10
) {

  ## ==========================================================================
  ## 0. Bookkeeping
  ## ==========================================================================
  n_visits <- length(sim$within_visit)
  vars     <- rownames(sim$within_visit[[1]])
  p        <- length(vars)

  ## Node names in simulator order: X1_v1, ..., Xp_v1, X1_v2, ...
  ## (sim$tiers lists each visit's nodes in variable order.)
  node_names <- unlist(sim$tiers, use.names = FALSE)
  var_of     <- setNames(rep(vars, times = n_visits), node_names)
  visit_of   <- setNames(rep(seq_len(n_visits), each = p), node_names)
  is_cat     <- setNames(
    sim$var_info$type[match(vars, sim$var_info$variable)] == "categorical",
    vars)

  pos_col  <- "#2166AC"                             # positive
  neg_col  <- "#B2182B"                             # negative
  undirected_lt <- "44"                             # dash pattern, no arrowhead

  ## Nodes sit on a circle, as in plot_causal_data_example(): variable j is at
  ## angle ang[j], starting at the top and going counter-clockwise.
  circle_r <- 1
  ang      <- pi / 2 + 2 * pi * (seq_len(p) - 1) / p

  ## ==========================================================================
  ## 1. Parse the fitted graph
  ## ==========================================================================
  ## rCausalMGM stores edges as strings such as "X1_v2 --> X4_v2"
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

  ## Keep only within-visit edges (both ends at the same visit).
  fw <- fe[visit_of[fe$from] == visit_of[fe$to], , drop = FALSE]
  rownames(fw) <- NULL

  ## ==========================================================================
  ## 2. True within-visit edges and their strength
  ## ==========================================================================
  te <- sim$edges[sim$edges$type == "within", , drop = FALSE]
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
      ## Summarize over categories exactly as for the fitted model below.
      lev   <- as.integer(sub("^c", "", levels(sim$data[[te$to[k]]])))
      slope <- sim$discrete_params$cat_slopes[[ch_var]]
      dw    <- slope[lev[-1]] - slope[lev[1]]
      te$strength[k] <- abs(te$weight[k]) * sd_sig * sqrt(mean(dw^2))
    }
  }

  ## ==========================================================================
  ## 3. Estimated strength of each fitted (directed) within-visit edge
  ## ==========================================================================
  fw$strength <- rep(NA_real_, nrow(fw))
  fw$signed   <- rep(FALSE, nrow(fw))

  children <- unique(fw$to[fw$type == "-->"])
  for (ch in children) {
    ## ALL estimated parents of this child, including previous-visit ones.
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

    within_pa <- fw$from[fw$type == "-->" & fw$to == ch]
    for (pa in within_pa) {
      cols <- which(term_of_col == match(pa, pa_all))
      row  <- which(fw$from == pa & fw$to == ch & fw$type == "-->")
      if (is.numeric(y) && is.numeric(sim$data[[pa]])) {
        ## continuous -> continuous: the (signed) coefficient itself
        fw$strength[row] <- B[1, cols]
        fw$signed[row]   <- TRUE
      } else {
        ## SD of this parent's contribution, root-mean-square over logits
        contrib <- mm[, cols, drop = FALSE] %*% t(B[, cols, drop = FALSE])
        fw$strength[row] <- sqrt(mean(apply(contrib, 2, var)))
      }
    }
  }

  ## ==========================================================================
  ## 4. Compare the fitted edges with the truth
  ## ==========================================================================
  true_key <- paste(te$from, te$to, sep = "|")
  fwd_key  <- paste(fw$from, fw$to, sep = "|")
  rev_key  <- paste(fw$to, fw$from, sep = "|")
  adjacent_in_truth <- fwd_key %in% true_key | rev_key %in% true_key

  fw$status <- ifelse(!adjacent_in_truth, "extra",
               ifelse(fw$type == "---", "undirected",
               ifelse(fwd_key %in% true_key, "correct", "reversed")))

  ## How the fit treated each TRUE edge.
  te$fit_status <- rep("missed", nrow(te))
  te$fit_status[true_key %in% fwd_key[fw$type == "-->"]] <- "correct"
  te$fit_status[true_key %in% rev_key[fw$type == "-->"]] <- "reversed"
  te$fit_status[true_key %in%
                  c(fwd_key, rev_key)[rep(fw$type == "---", 2)]] <- "undirected"
  ## Estimated strength next to the true one, for correctly oriented edges.
  te$est_strength <- fw$strength[match(true_key,
                                       ifelse(fw$status == "correct",
                                              fwd_key, NA))]

  ## ==========================================================================
  ## 5. One table of everything to draw
  ## ==========================================================================
  top_label <- "True within-visit graph"
  bot_label <- sprintf("Estimated within-visit graph (%s)", fit_graph$algorithm)
  panel_levels <- c(top_label, bot_label)

  ## One strength scale for both panels (drives the line width).
  all_s <- abs(c(te$strength, fw$strength))
  max_s <- if (any(is.finite(all_s))) max(all_s, na.rm = TRUE) else 1

  n_t <- nrow(te)
  n_f <- nrow(fw)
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
               layer = ifelse(fw$type == "-->", "directed", "undirected"),
               from = fw$from, to = fw$to,
               sgn = ifelse(fw$type == "---" | !fw$signed | is.na(fw$strength),
                            "unsigned",
                            ifelse(fw$strength > 0, "positive", "negative")),
               mag = ifelse(is.na(fw$strength), 0, abs(fw$strength)),
               lt = fw$status, stringsAsFactors = FALSE),
    data.frame(panel = rep(bot_label, n_m), layer = rep("undirected", n_m),
               from = te$from[missed], to = te$to[missed],
               sgn = ifelse(!te$signed[missed], "unsigned",
                            ifelse(te$strength[missed] > 0, "positive", "negative")),
               mag = abs(te$strength[missed]),
               lt = rep("missed", n_m), stringsAsFactors = FALSE)
  )

  ## ==========================================================================
  ## 6. Arc geometry (quadratic Bezier curves between nodes on the circles)
  ## ==========================================================================
  ## Vertical limits of each panel, in data units (the circles plus room for
  ## the visit labels above them).
  y_lim <- c(-1.5, 1.8)

  ## Scale from data units to inches. coord_fixed() gives x and y one shared
  ## scale, so the tighter of the width and height limits sets it.
  panel_w_in  <- width_in - 0.4
  panel_h_in  <- (height_in - 2.6) / 2             # title, legend, 2 strips
  in_per_unit <- min(panel_w_in / (n_visits * col_gap),
                     panel_h_in / diff(y_lim))

  ## Centre of each node: its visit's circle, offset by the variable's angle.
  node_xy <- function(node) {
    k <- match(var_of[node], vars)
    data.frame(x = unname(col_gap * visit_of[node] + circle_r * cos(ang[k])),
               y = unname(circle_r * sin(ang[k])))
  }
  a0 <- node_xy(E$from)
  a1 <- node_xy(E$to)
  E$x0 <- a0$x;  E$y0 <- a0$y                       # parent (start)
  E$x1 <- a1$x;  E$y1 <- a1$y                       # child (end)

  ## Control point: the chord's midpoint pushed to the LEFT of the direction of
  ## travel. A Bezier's apex lies halfway to its control point, so the factor 2
  ## makes the arc bulge by bulge * chord length.
  dx <- E$x1 - E$x0
  dy <- E$y1 - E$y0
  E$cx <- (E$x0 + E$x1) / 2 - 2 * bulge * dy
  E$cy <- (E$y0 + E$y1) / 2 + 2 * bulge * dx

  ## Stop each end node_gap inches short of its node centre, along the arc
  ## (so the arrowhead stays visible).
  g_units <- node_gap / in_per_unit
  u0x <- E$cx - E$x0
  u0y <- E$cy - E$y0
  u1x <- E$cx - E$x1
  u1y <- E$cy - E$y1
  E$sx0 <- E$x0 + g_units * u0x / sqrt(u0x^2 + u0y^2)
  E$sy0 <- E$y0 + g_units * u0y / sqrt(u0x^2 + u0y^2)
  E$sx1 <- E$x1 + g_units * u1x / sqrt(u1x^2 + u1y^2)
  E$sy1 <- E$y1 + g_units * u1y / sqrt(u1x^2 + u1y^2)

  ## Points along each curve: B(s) = (1-s)^2 P0 + 2(1-s)s C + s^2 P1.
  n_pts <- 40
  id <- rep(seq_len(nrow(E)), each = n_pts)
  s  <- rep(seq(0, 1, length.out = n_pts), times = nrow(E))
  paths <- data.frame(
    id    = id,
    panel = factor(E$panel[id], levels = panel_levels),
    layer = E$layer[id], sgn = E$sgn[id], mag = E$mag[id], lt = E$lt[id],
    x = (1 - s)^2 * E$sx0[id] + 2 * (1 - s) * s * E$cx[id] + s^2 * E$sx1[id],
    y = (1 - s)^2 * E$sy0[id] + 2 * (1 - s) * s * E$cy[id] + s^2 * E$sy1[id],
    stringsAsFactors = FALSE)

  ## ==========================================================================
  ## 7. Nodes and labels (shared by both panels)
  ## ==========================================================================
  node_grid <- data.frame(
    var  = rep(vars, times = n_visits),
    x    = col_gap * rep(seq_len(n_visits), each = p) +
           circle_r * rep(cos(ang), times = n_visits),
    y    = circle_r * rep(sin(ang), times = n_visits),
    type = rep(ifelse(unname(is_cat[vars]), "categorical", "continuous"),
               times = n_visits))
  col_labels <- data.frame(x = col_gap * seq_len(n_visits),
                           y = circle_r + 0.45,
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
  ## 8. Build the plot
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
    ## Directed edges: arrowhead at the effect.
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
    coord_fixed(xlim = c(0.5 * col_gap, (n_visits + 0.5) * col_gap),
                ylim = y_lim, expand = FALSE) +
    labs(
      title    = "Within-visit structure: truth (top) vs. fitted graph (bottom)",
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
  ## 9. Save, summarize, return
  ## ==========================================================================
  dir.create(dirname(save_path), showWarnings = FALSE, recursive = TRUE)
  ggsave(save_path, plot = g, width = width_in, height = height_in,
         dpi = 130, bg = "white")

  cat("Estimated within-visit edges, by agreement with the truth:\n")
  print(table(factor(fw$status,
                     levels = c("correct", "reversed", "undirected", "extra"))))
  cat(sprintf("True within-visit edges missed: %d of %d\n",
              n_m, n_t))

  invisible(list(plot = g, true_edges = te, fitted_edges = fw))
}
