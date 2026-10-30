# River-type version of the same figure: one column of nodes per visit, with
# the same node heights in every column. Two panels, stacked (2 x 1).
#   Top:    the TRUE relationships between consecutive visits (lagged and
#           autoregressive edges), weighted by their coefficient.
#   Bottom: the data correlations between the same pairs of nodes in
#           consecutive visits, truncated at |r| >= cor_cutoff.
plot_causal_data_river <- function(
  sim,
  cor_cutoff = 0.15,
  save_path  = here::here("outputs", "trueRiverGraph_vs_simulatedData.png")
) {
  # cor_cutoff: correlations with |r| below this are not drawn in the bottom plot.
  # save_path:  where the PNG is written. Missing folders are created.

  n_visits <- length(sim$within_visit)
  vars     <- rownames(sim$within_visit[[1]])
  p        <- length(vars)

  pos_col <- "#2166AC"                                # positive
  neg_col <- "#B2182B"                                # negative
  off     <- 0.04                                     # gap between node and line end

  ## ---- Fixed node positions: the same heights in every visit column --------
  node_y <- setNames(rev(seq_len(p)), vars)           # X1 at the top
  disc   <- sim$var_info$type[match(vars, sim$var_info$variable)] == "categorical"
  node_type <- setNames(ifelse(disc, "categorical", "continuous"), vars)

  node_grid <- do.call(rbind, lapply(seq_len(n_visits), function(t) {
    data.frame(var  = vars,
               x    = t,
               y    = unname(node_y[vars]),
               type = unname(node_type[vars]))
  }))

  col_labels <- data.frame(x     = seq_len(n_visits),
                           y     = p + 0.9,
                           label = sprintf("Visit %d", seq_len(n_visits)))

  top_label    <- "True relationships between visits\n(lagged and autoregressive)"
  bot_label    <- sprintf("Data correlations between visits (|r| >= %s)", cor_cutoff)
  panel_levels <- c(top_label, bot_label)

  ## ---- Top: true edges between consecutive visits --------------------------
  ## sim$edges has one row per true edge; keep the ones that cross visits.
  lag_edges <- sim$edges[sim$edges$type != "within", , drop = FALSE]
  max_w <- if (nrow(lag_edges)) max(abs(lag_edges$weight)) else 1

  top_edges <- data.frame(
    panel = top_label,
    x     = lag_edges$from_visit + off,
    y     = unname(node_y[lag_edges$from_var]),
    xend  = lag_edges$to_visit - off,
    yend  = unname(node_y[lag_edges$to_var]),
    sgn   = ifelse(lag_edges$weight > 0, "positive", "negative"),
    width = (0.5 + 6 * abs(lag_edges$weight) / max_w) / .pt
  )
  top_edges$panel <- factor(top_edges$panel, levels = panel_levels)

  ## ---- Bottom: data correlations between consecutive visits ----------------
  ## Factors are turned into integer codes with data.matrix(); see the note in
  ## plot_causal_data_example().
  cor_edges <- do.call(rbind, lapply(seq_len(n_visits - 1), function(t) {
    dat   <- data.matrix(sim$data[, c(sim$tiers[[t]], sim$tiers[[t + 1]])])
    R     <- cor(dat, use = "pairwise.complete.obs")
    block <- R[seq_len(p), p + seq_len(p), drop = FALSE]   # visit t x visit t+1
    pr    <- which(abs(block) >= cor_cutoff, arr.ind = TRUE)
    r     <- block[pr]
    data.frame(panel = bot_label,
               x     = t + off,
               y     = unname(node_y[vars[pr[, 1]]]),
               xend  = t + 1 - off,
               yend  = unname(node_y[vars[pr[, 2]]]),
               sgn   = ifelse(r > 0, "positive", "negative"),
               width = 8 * abs(r) / .pt)
  }))
  cor_edges$panel <- factor(cor_edges$panel, levels = panel_levels)

  ## Blank layer so that both panels exist even if one has no lines.
  panel_frame <- data.frame(panel = factor(panel_levels, levels = panel_levels),
                            x = 1, y = 1)

  ## ---- Build the plot ------------------------------------------------------
  ## Layers without a `panel` column (nodes, labels) appear in both panels.
  g <- ggplot() +
    geom_blank(data = panel_frame,
                        aes(x = x, y = y)) +
    geom_curve(data = cor_edges,
                        aes(x = x, y = y, xend = xend, yend = yend,
                                     colour = sgn, linewidth = width),
                        curvature = -0.25) +
    geom_curve(data = top_edges,
                        aes(x = x, y = y, xend = xend, yend = yend,
                                     colour = sgn, linewidth = width),
                        curvature = -0.25) +
    geom_point(data = node_grid,
                        aes(x = x, y = y, fill = type),
                        shape = 21, size = 11, colour = "grey30") +
    geom_text(data = node_grid,
                       aes(x = x, y = y, label = var), size = 4.5) +
    geom_text(data = col_labels,
                       aes(x = x, y = y, label = label),
                       size = 5.5, fontface = "bold") +
    scale_colour_manual(values = c(positive = pos_col, negative = neg_col),
                                 guide = "none") +
    scale_linewidth_identity() +
    scale_fill_manual(values = c(continuous = "#DCE9F5",
                                          categorical = "#FBE3C8"),
                               guide = "none") +
    facet_wrap(~ panel, ncol = 1) +
    coord_cartesian(xlim = c(0.5, n_visits + 0.5),
                             ylim = c(0.5, p + 1.4), expand = FALSE) +
    labs(
      title    = "Simulated data: true between-visit relationships (top)\nvs. data correlations (bottom)",
      subtitle = paste("Node fill: blue = continuous, orange = categorical.",
                       "Blue = positive, red = negative.\n",
                       "Width scales with |coefficient| (top) or |r| (bottom).")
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
  ggsave(save_path, plot = g, width = 9, height = 12, dpi = 130, bg = "white")

  invisible(g)
}
