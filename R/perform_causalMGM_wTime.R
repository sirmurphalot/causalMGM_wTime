# Playing with the Causal MGM package and seeing whether I can add a time axis.
## Author: AC Murph
## October 2026
library(ggplot2)
source(here::here("R", "source_helpers.R"))
source_helpers()

# Simulate causal data with a time index.

## Simulate 500 patients, 8 variables, 3 visits.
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
## Find a continuous node whose parents are all continuous, regress it on
## its true parents, and compare with the truth. With latent_sd = 0 the
## estimates should be close to adjacency_observed (closer for more
## patients).
found <- FALSE
for (node in rev(names(sim$data))) {
  pa <- rownames(sim$adjacency)[sim$adjacency[, node] != 0]
  if (is.numeric(sim$data[[node]]) && length(pa) > 0 &&
      all(vapply(sim$data[pa], is.numeric, logical(1)))) {
    found <- TRUE
    break
  }
}
if (found) {
  d   <- sim$data[c(node, pa)]
  fit <- lm(d[[1]] ~ ., data = d[-1])
  print(cbind(estimated = coef(fit)[-1],
              true      = sim$adjacency_observed[pa, node]))
}

## ---- Analysis with rCausalMGM and visit tiers (NOT TESTED HERE) -----------
# install.packages("rCausalMGM")
library(rCausalMGM)
kn  <- createKnowledge(tiers = unname(sim$tiers))  # visit 1 < visit 2 < ...
fit <- mgmpcCV(sim$data, knowledge = kn)          # MGM + PC-Stable, tuned by CV
print(fit)

# Transform longitudinal data into something interpretable by rCausalMGM.

# Wide-transform the longitudinal data, and define constraints on the causal graph so that time is obeyed.  

# Feed data into rCausalMGM methods.

# Analyze results.