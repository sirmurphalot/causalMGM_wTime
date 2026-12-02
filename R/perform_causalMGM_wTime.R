# Playing with the Causal MGM package and seeing whether I can add a time axis.
## Author: AC Murph
## October 2026
library(ggplot2)
library(rCausalMGM)
source(here::here("R", "source_helpers.R"))
source_helpers()

# Simulate causal data with a time index.
# Simulate 500 patients, 8 variables, 3 visits.
# Wide-transform the longitudinal data, and define constraints on the causal graph so that time is obeyed.  
sim <- simulate_causal_data(n_patients = 500, n_vars = 8, n_visits = 3,
                              seed = 42)

str(sim$data)                 # 500 rows x 24 columns (8 vars x 3 visits)
sim$var_info                  # which variables are categorical, etc.
table(sim$edges$type)         # how many within / lagged / autoregressive
sim$changes[sim$changes$change != "persisted", ]   # what changed over time
sim$tiers                     # node names grouped by visit
plot_causal_data_example(sim)
plot_causal_data_river(sim)

## ---- Sanity check: regression recovers the true weights -------------------
dat   <- sim$data
tiers <- unname(sim$tiers)       # list: visit-1 names, visit-2 names, visit-3 names

## Forbid every edge between visits 2+ apart, in BOTH directions
forbidden <- list()
for (a in seq_along(tiers)) for (b in seq_along(tiers)) {
  if (b - a >= 2) {
    for (x in tiers[[a]]) for (y in tiers[[b]]) {
      forbidden[[length(forbidden) + 1]] <- c(x, y)   # early -> late
      forbidden[[length(forbidden) + 1]] <- c(y, x)   # late -> early
    }
  }
}

## Require each variable's carry-over edge: X_v(t) -> X_v(t+1)
## (assumes names like "X3_v2", where tier t is visit t, as in sim$tiers)
required <- list()
for (a in seq_len(length(tiers) - 1)) {
  for (x in tiers[[a]]) {
    y <- sub("_v[0-9]+$", paste0("_v", a + 1), x)   # "X3_v1" -> "X3_v2"
    required[[length(required) + 1]] <- c(x, y)
  }
}
kn <- createKnowledge(tiers = tiers, forbidden = forbidden, required = required)
# kn <- createKnowledge(tiers = tiers, forbidden = forbidden)

## Input checks (createKnowledge does none)
tier_of  <- setNames(rep(seq_along(tiers), lengths(tiers)), unlist(tiers))
req_from <- vapply(required, `[`, character(1), 1)
req_to   <- vapply(required, `[`, character(1), 2)
req_key  <- paste(req_from, req_to)
forb_key <- vapply(forbidden, paste, character(1), collapse = " ")

stopifnot(
  "required name not in data"           = all(c(req_from, req_to) %in% names(dat)),
  "required edge is also forbidden"     = !any(req_key %in% forb_key),
  "required edge goes backward in time" = all(tier_of[req_from] < tier_of[req_to])
)
print(kn)

# Fit into rCausalMGM.
fit <- mgmpcCV(dat, knowledge = kn)
g   <- fit$graph.min

## Output checks: both lines should print zero rows
tier_of <- setNames(rep(seq_along(tiers), lengths(tiers)), unlist(tiers))
e   <- do.call(rbind, strsplit(g$edges, " "))   # columns: node, edge type, node
gap <- tier_of[e[, 3]] - tier_of[e[, 1]]
print(e[abs(gap) >= 2, , drop = FALSE])                          # edges spanning 2+ visits
print(e[gap != 0 & !(gap > 0 & e[, 2] == "-->"), , drop = FALSE]) # cross-visit edges not pointing forward
print(fit)

plot_within_visit_true_vs_fit(sim, g)
plot_between_visit_true_vs_fit(sim, g)
# Transform longitudinal data into something interpretable by rCausalMGM.

# Analyze results.