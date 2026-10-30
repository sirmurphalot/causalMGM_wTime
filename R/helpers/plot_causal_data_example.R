# Plot the output of simulate_causal_data(): the true within-visit graphs and the
# correlations in the simulated data, one column per visit.
## Author: AC Murph

# Requires ggplot2.
#
# Layout: 2 rows x (number of visits) columns.
#   Top row:    true within-visit graph at each visit (directed arrows).
#   Bottom row: correlations among the simulated variables at each visit
#               (undirected lines).
# Node positions are computed once and reused in every panel, so each variable
# sits in the same place in all six graphs.

plot_causal_data_example <- function(
  sim,
  cor_cutoff = 0.15,
  save_path  = here::here("outputs", "trueGraphs_vs_simulatedData_withinVisit.png")
) {
  # cor_cutoff: correlations with |r| below this are not drawn in the bottom row.
  # save_path:  where the PNG is written. Missing folders are created.

  n_visits <- length(sim$within_visit)
  vars     <- rownames(sim$within_visit[[1]])
  p        <- length(vars)

  pos_col <- "#2166AC"                                # positive
  neg_col <- "#B2182B"                                # negative

  ## ---- Fixed node positions, shared by all panels --------------------------
  ## Variables sit evenly on a circle, in the order of `vars`.
  angle   <- pi / 2 + 2 * pi * (seq_len(p) - 1) / p
  node_r  <- min(0.12, 0.4 * sin(pi / p))             # node radius, plot units
  disc    <- sim$var_info$type[match(vars, sim$var_info$variable)] == "categorical"
  nodes   <- data.frame(var  = vars,
                        x    = cos(angle),
                        y    = sin(angle),
                        type = ifelse(disc, "categorical", "continuous"))

  ## Each node is a circle drawn as a polygon, so its radius is exact in plot
  ## units and arrows can stop at its border.
  theta   <- seq(0, 2 * pi, length.out = 61)
  circles <- do.call(rbind, lapply(seq_len(p), function(i) {
    data.frame(var  = vars[i],
               type = nodes$type[i],
               x    = nodes$x[i] + node_r * cos(theta),
               y    = nodes$y[i] + node_r * sin(theta))
  }))

  ## Panel titles, in the order they appear on the page (top row first).
  dag_label <- sprintf("Visit %d\ntrue within-visit graph", seq_len(n_visits))
  cor_label <- sprintf("Visit %d\ndata correlations", seq_len(n_visits))
  panel_levels <- c(dag_label, cor_label)

  ## ---- Top row: directed edges of the true within-visit graphs --------------
  max_w <- max(abs(unlist(sim$within_visit)))         # for scaling arrow widths

  dag_edges <- do.call(rbind, lapply(seq_len(n_visits), function(t) {
    W   <- sim$within_visit[[t]]
    idx <- which(W != 0, arr.ind = TRUE)              # (cause, effect) pairs
    fx  <- nodes$x[idx[, 1]]; fy <- nodes$y[idx[, 1]]
    tx  <- nodes$x[idx[, 2]]; ty <- nodes$y[idx[, 2]]
    len <- sqrt((tx - fx)^2 + (ty - fy)^2)
    ux  <- (tx - fx) / len;   uy <- (ty - fy) / len
    w   <- W[idx]
    data.frame(panel = dag_label[t],
               x     = fx + node_r * ux,
               y     = fy + node_r * uy,
               xend  = tx - node_r * ux,
               yend  = ty - node_r * uy,
               sgn   = ifelse(w > 0, "positive", "negative"),
               width = (1 + 3 * abs(w) / max_w) / .pt)
  }))
  dag_edges$panel <- factor(dag_edges$panel, levels = panel_levels)

  ## ---- Bottom row: correlations from the simulated data at each visit -------
  ## Factors are turned into integer codes with data.matrix(); this is fine
  ## for two-level variables but the codes of a 3+ level variable are arbitrary.
  cor_edges <- do.call(rbind, lapply(seq_len(n_visits), function(t) {
    dat <- data.matrix(sim$data[, sim$tiers[[t]], drop = FALSE])
    colnames(dat) <- vars
    R   <- cor(dat, use = "pairwise.complete.obs")
    pr  <- which(upper.tri(R) & abs(R) >= cor_cutoff, arr.ind = TRUE)
    r   <- R[pr]
    data.frame(panel = cor_label[t],
               x     = nodes$x[pr[, 1]],
               y     = nodes$y[pr[, 1]],
               xend  = nodes$x[pr[, 2]],
               yend  = nodes$y[pr[, 2]],
               sgn   = ifelse(r > 0, "positive", "negative"),
               width = 8 * abs(r) / .pt)
  }))
  cor_edges$panel <- factor(cor_edges$panel, levels = panel_levels)

  ## Blank layer so that every panel exists even if it has no edges.
  panel_frame <- data.frame(panel = factor(panel_levels, levels = panel_levels),
                            x = 0, y = 0)

  ## ---- Build the plot ------------------------------------------------------
  ## Layers without a `panel` column (the nodes and labels) are drawn in every
  ## panel at the same coordinates.
  g <- ggplot() +
    geom_blank(data = panel_frame,
                        aes(x = x, y = y)) +
    geom_segment(data = cor_edges,
                          aes(x = x, y = y, xend = xend, yend = yend,
                                       colour = sgn, linewidth = width)) +
    geom_segment(data = dag_edges,
                          aes(x = x, y = y, xend = xend, yend = yend,
                                       colour = sgn, linewidth = width),
                          arrow = arrow(length = grid::unit(0.08, "inches"),
                                                 angle = 20, type = "closed")) +
    geom_polygon(data = circles,
                          aes(x = x, y = y, group = var, fill = type),
                          colour = "grey30", linewidth = 0.5) +
    geom_text(data = nodes,
                       aes(x = x, y = y, label = var), size = 4.5) +
    scale_colour_manual(values = c(positive = pos_col, negative = neg_col),
                                 guide = "none") +
    scale_linewidth_identity() +
    scale_fill_manual(values = c(continuous = "#DCE9F5",
                                          categorical = "#FBE3C8"),
                               guide = "none") +
    facet_wrap(~ panel, nrow = 2) +
    coord_fixed(xlim = c(-1.4, 1.4), ylim = c(-1.4, 1.4), expand = FALSE) +
    labs(
      title    = "Simulated data: true graphs (top) vs. data correlations (bottom)",
      subtitle = paste("Node fill: blue = continuous, orange = categorical.",
                       "Blue = positive, red = negative.\n",
                       "Width scales with |weight| (top) or |r| (bottom).")
    ) +
    theme_void() +
    theme(
      strip.text    = element_text(size = 16, margin = margin(b = 6)),
      plot.title    = element_text(size = 18, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 13, hjust = 0.5),
      plot.margin   = margin(10, 10, 10, 10)
    )

  ## ---- Save ----------------------------------------------------------------
  dir.create(dirname(save_path), showWarnings = FALSE, recursive = TRUE)
  ggsave(save_path, plot = g, width = 11.5, height = 7.7, dpi = 130, bg = "white")

  invisible(g)
}