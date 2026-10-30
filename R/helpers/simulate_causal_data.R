###############################################################################
#  simulate_causal_data.R
#
#  PURPOSE
#  -------
#  Simulate mixed-type (continuous + categorical) longitudinal PANEL data:
#  the SAME patients measured at several visits. The data are generated from
#  a known causal graph, so you can check how well a causal discovery method
#  (for example rCausalMGM with time tiers) recovers the truth.
#
#  THE MODEL IN WORDS
#  ------------------
#  * There are `n_vars` clinical variables (X1, X2, ...). Each one is measured
#    at every visit, so the "unrolled" graph has n_vars * n_visits nodes,
#    named like "X3_v2" (= variable X3 at visit 2).
#
#  * Three kinds of causal edges exist:
#      1. WITHIN-visit edges    X1_v2 -> X4_v2  (same visit, different variables)
#      2. AUTOREGRESSIVE edges  X1_v1 -> X1_v2  (a variable persists over time)
#      3. LAGGED cross edges    X2_v1 -> X5_v2  (previous visit, different var)
#    Edges never point backward in time, and lagged edges reach only ONE visit
#    ahead (visit t-1 -> visit t).
#
#  * The within-visit graph is allowed to CHANGE from visit to visit: edges
#    can disappear, new edges can appear, and surviving edges can change
#    strength. This is the "graph over time" a method should recover.
#    (The lagged / autoregressive edges are kept the same for every pair of
#    consecutive visits, to keep things simple.)
#
#  * Every node gets its own random noise ("structural noise"), so the
#    observed data obey the causal Markov property for the true graph.
#    (This fixes the main problem we found in the CausalDrift generator,
#    which only added measurement noise at the very end.)
#
#  * Categorical children are drawn from a multinomial-logit model.
#    Categorical PARENTS influence their children only through the category
#    that was actually observed, so no hidden continuous value "leaks"
#    through to the children. That keeps the observed data faithful to the
#    DAG, which matters because thresholding a hidden continuous variable
#    would act like measurement error and break conditional independences.
#
#  * Optionally (latent_sd > 0), each patient gets a persistent hidden trait
#    for each variable. That trait affects the variable at EVERY visit, so it
#    is an UNMEASURED COMMON CAUSE of X_v1, X_v2, X_v3. Use this setting to
#    see how PC-type methods (which assume no hidden confounders) behave,
#    and to test FCI-type methods (which allow them).
#
#  REQUIREMENTS
#  ------------
#  Base R only (no packages). R >= 4.0 (for the named messages in stopifnot).
#
#  ARGUMENTS
#  ---------
#  n_patients        Number of patients (rows of the output data).
#  n_vars            Number of distinct variables measured at each visit.
#  n_visits          Number of visits (time points = tiers). 1 = cross-sectional.
#  var_names         Optional character vector of variable names (length n_vars).
#  prop_discrete     Fraction of variables that are categorical (rounded).
#  discrete_levels   Allowed numbers of categories; each categorical variable
#                    picks one of these at random (e.g. c(2, 3)).
#  p_within          Probability of a within-visit edge between two variables,
#                    at visit 1, among pairs allowed by the causal order.
#  p_lagged          Probability of a lagged edge Xi_v(t-1) -> Xj_v(t), i != j.
#  coef_range        Range of absolute edge weights (signs are random).
#  ar_range          Range of autoregressive weights (always positive).
#                    Use c(0, 0) to switch autoregression off.
#  p_edge_lost       At each new visit: chance an existing within-visit edge
#                    disappears.
#  p_edge_gained     At each new visit: chance an absent (but allowed)
#                    within-visit edge appears.
#  strength_drift_sd At each new visit: SD of the (log-scale) multiplicative
#                    change in the strength of surviving within-visit edges.
#                    Set p_edge_lost = p_edge_gained = strength_drift_sd = 0
#                    for a graph that does not change over time.
#  noise_sd          SD of the structural noise for continuous variables
#                    (before rescaling). Larger = weaker signal.
#  latent_sd         SD of persistent hidden patient traits (0 = none).
#  seed              Optional random seed, for reproducible results.
#
#  RETURNS  a list with:
#  ---------------------
#  data               data.frame: one row per patient, one column per node.
#                     Continuous columns are numeric, categorical are factors.
#  edges              data.frame listing every true edge (the ground truth).
#  adjacency          weighted adjacency matrix of the unrolled DAG,
#                     rows = cause, columns = effect ("mechanism" scale).
#  adjacency_observed same, but weights into continuous children are rescaled
#                     to the scale of the observed (standardized) data.
#  within_visit       list with one n_vars x n_vars weight matrix per visit.
#  lagged             n_vars x n_vars matrix of edges from visit t-1 to t
#                     (diagonal = autoregressive weights). Same for every t.
#  changes            data.frame: within-visit edges that persisted, appeared,
#                     or disappeared between consecutive visits.
#  tiers              list of node names per visit (for createKnowledge()).
#  var_info           data.frame describing each variable.
#  discrete_params    parameters of the categorical mechanisms.
#  latent_effects     matrix of hidden patient traits (NULL if latent_sd = 0).
#  settings           the arguments that were used.
###############################################################################
simulate_causal_data <- function(n_patients        = 500,
                                  n_vars            = 10,
                                  n_visits          = 3,
                                  var_names         = NULL,
                                  prop_discrete     = 0.3,
                                  discrete_levels   = c(2, 3),
                                  p_within          = 0.2,
                                  p_lagged          = 0.05,
                                  coef_range        = c(0.4, 1.0),
                                  ar_range          = c(0.3, 0.7),
                                  p_edge_lost       = 0.2,
                                  p_edge_gained     = 0.03,
                                  strength_drift_sd = 0.2,
                                  noise_sd          = 1,
                                  latent_sd         = 0,
                                  seed              = NULL) {

  ## ==========================================================================
  ## STEP 0. Check the inputs
  ## ==========================================================================
  ## stopifnot() stops with the given message if a condition is FALSE.
  ## We use && (not &) because each condition must be a single TRUE/FALSE.
  stopifnot(
    "n_patients must be at least 10"            = n_patients >= 10,
    "n_vars must be at least 2"                 = n_vars >= 2,
    "n_visits must be at least 1"               = n_visits >= 1,
    "prop_discrete must be between 0 and 1"     = prop_discrete >= 0 && prop_discrete <= 1,
    "discrete_levels must be whole numbers >= 2" =
      all(discrete_levels >= 2) && all(discrete_levels == round(discrete_levels)),
    "p_within must be a probability"            = p_within >= 0 && p_within <= 1,
    "p_lagged must be a probability"            = p_lagged >= 0 && p_lagged <= 1,
    "p_edge_lost must be a probability"         = p_edge_lost >= 0 && p_edge_lost <= 1,
    "p_edge_gained must be a probability"       = p_edge_gained >= 0 && p_edge_gained <= 1,
    "coef_range must be c(low, high) with 0 < low <= high" =
      length(coef_range) == 2 && coef_range[1] > 0 && coef_range[1] <= coef_range[2],
    "ar_range must be c(low, high) with 0 <= low <= high" =
      length(ar_range) == 2 && ar_range[1] >= 0 && ar_range[1] <= ar_range[2],
    "strength_drift_sd must be >= 0"            = strength_drift_sd >= 0,
    "noise_sd must be > 0"                      = noise_sd > 0,
    "latent_sd must be >= 0"                    = latent_sd >= 0
  )

  ## ==========================================================================
  ## STEP 1. Set the seed, short names, and bookkeeping for the nodes
  ## ==========================================================================
  if (!is.null(seed)) set.seed(seed)

  ## Default variable names X1, X2, ..., then check they are usable.
  if (is.null(var_names)) var_names <- paste0("X", seq_len(n_vars))
  stopifnot("var_names must contain n_vars unique names" =
              length(var_names) == n_vars && !anyDuplicated(var_names))

  M  <- n_patients          # number of patients (rows)
  p  <- n_vars              # number of variables per visit
  Tn <- n_visits            # number of visits
  n_nodes <- p * Tn         # number of nodes in the unrolled graph

  ## Every node in the unrolled graph is a (variable, visit) pair.
  ## Nodes are numbered visit by visit:
  ##   nodes 1..p        = all variables at visit 1,
  ##   nodes p+1..2p     = all variables at visit 2, and so on.
  ## So node number (t - 1) * p + j is "variable j at visit t".
  node_var   <- rep(seq_len(p), times = Tn)   # variable index of each node
  node_visit <- rep(seq_len(Tn), each = p)    # visit index of each node
  node_names <- paste0(var_names[node_var], "_v", node_visit)  # e.g. "X3_v2"

  ## ==========================================================================
  ## STEP 2. Decide which variables are categorical, and how many levels
  ## ==========================================================================
  ## A variable keeps its type at every visit (if X3 is categorical at
  ## visit 1, it is categorical at all visits).

  n_disc <- round(prop_discrete * p)          # how many categorical variables
  is_discrete <- rep(FALSE, p)                # start with all continuous
  if (n_disc > 0) {
    ## sample.int(p, n_disc) picks n_disc distinct variable indices at random.
    is_discrete[sample.int(p, n_disc)] <- TRUE
  }

  ## Number of categories for each categorical variable (NA for continuous).
  ## R GOTCHA: sample(x, ...) behaves differently when x has length 1
  ## (sample(3, ...) samples from 1:3!). Indexing with sample.int() avoids it.
  n_levels <- rep(NA_integer_, p)
  if (n_disc > 0) {
    pick <- sample.int(length(discrete_levels), n_disc, replace = TRUE)
    n_levels[is_discrete] <- as.integer(discrete_levels[pick])
  }

  ## ==========================================================================
  ## STEP 3. Parameters of the categorical mechanisms
  ## ==========================================================================
  ## For each categorical variable with K levels we draw three small vectors.
  ## They are fixed for the whole simulation, so a category "means the same
  ## thing" at every visit.
  ##
  ##  level_scores  (length K): how this variable acts as a PARENT. When a
  ##                patient is in category k, children receive the number
  ##                level_scores[k] (times the edge weight). Scores are
  ##                centered and scaled to RMS 1, so a categorical parent has
  ##                roughly the same "size" as a standardized continuous one.
  ##                (For 2 levels the scores are exactly -1 and +1.)
  ##
  ##  cat_slopes    (length K): how this variable responds as a CHILD. The
  ##                parents' combined push `eta` raises the log-odds of
  ##                category k by eta * cat_slopes[k]. Also centered, RMS 1.
  ##
  ##  cat_intercepts (length K): baseline log-odds of each category, so the
  ##                categories are not all equally common. Centered.

  level_scores   <- vector("list", p)   # empty list, one slot per variable
  cat_slopes     <- vector("list", p)
  cat_intercepts <- vector("list", p)

  # This is weird probabilistically, but ultimately as long as these are fixed I'm not 
  # sure if it matters.
  for (j in which(is_discrete)) {       # loop over categorical variables only
    K <- n_levels[j]

    s <- rnorm(K)                       # random raw scores
    s <- s - mean(s)                    # center them (mean 0)
    s <- s / sqrt(mean(s^2))            # scale them (root-mean-square 1)
    level_scores[[j]] <- s

    w <- rnorm(K)                       # same recipe for the response slopes
    w <- w - mean(w)
    w <- w / sqrt(mean(w^2))
    cat_slopes[[j]] <- w

    b0 <- rnorm(K, mean = 0, sd = 0.5)  # mild baseline imbalance
    cat_intercepts[[j]] <- b0 - mean(b0)
  }

  ## ==========================================================================
  ## STEP 4. A fixed causal order of the variables WITHIN a visit
  ## ==========================================================================
  ## Within one visit, an edge Xi -> Xj is only allowed if Xi comes before Xj
  ## in this order. That guarantees each visit's graph has no cycles.
  ## The order is the same at every visit (a simplification: an edge can
  ## appear or disappear over time, but never reverse direction).

  # This is to prevent cycles within a single visit's graph.
  # The ordering can really be anything -- we just establish one here
  # for the purpose of avoiding simulating a cycle.
  # Note that p is the number of variables within single visit 
  # (not total number after expanding for time)
  causal_order  <- sample.int(p)        # e.g. c(4, 1, 7, ...): 4 is earliest
  rank_in_order <- integer(p)
  rank_in_order[causal_order] <- seq_len(p)   # rank_in_order[j] = position of j

  ## allowed_within[i, j] is TRUE when Xi precedes Xj (so Xi -> Xj is allowed).
  ## outer(a, b, "<") builds the matrix of all comparisons a[i] < b[j].
  allowed_within <- outer(rank_in_order, rank_in_order, "<")

  ## ==========================================================================
  ## STEP 5. Within-visit graphs, one per visit, with drift over time
  ## ==========================================================================
  ## Each graph is stored as a p x p WEIGHT matrix W:
  ##   W[i, j] = 0  means no edge Xi -> Xj,
  ##   W[i, j] != 0 means an edge, and the value is its strength (+ or -).

  within_list <- vector("list", Tn)     # will hold one matrix per visit

  ## ---- Visit 1: draw a random DAG ------------------------------------------
  W1 <- matrix(0, nrow = p, ncol = p, dimnames = list(var_names, var_names))

  ## matrix(runif(p * p), p, p) < p_within  is a random TRUE/FALSE matrix in
  ## which each entry is TRUE with probability p_within. Combining it with
  ## allowed_within keeps only edges that respect the causal order.
  
  # This part is the initial DAG, drawn according to sparsity param p_within.
  # The allowed_within stuff is all according to causal direction + no cycles
  # implying structure on the matrix-graph.
  new_edge <- allowed_within & (matrix(runif(p * p), p, p) < p_within)
  n_new    <- sum(new_edge)             # number of edges drawn

  # IF we add a new edge, THEN:
  ## Weight = random sign (+1 or -1) times a magnitude inside coef_range.
  ## Indexing a matrix with a TRUE/FALSE matrix fills the TRUE cells in order.
  W1[new_edge] <- sample(c(-1, 1), n_new, replace = TRUE) *
                  runif(n_new, coef_range[1], coef_range[2])
  within_list[[1]] <- W1

  # At this point, we have our initial causal structure.  We now need to define how this
  # drifts over time.
  ## ---- Visits 2, 3, ...: start from the previous graph and let it drift -----
  ## R GOTCHA: if Tn were 1, `2:Tn` would be c(2, 1) and the loop would run
  ## anyway. The if() guard prevents that.
  if (Tn >= 2) {
    for (t in 2:Tn) {
      W_prev  <- within_list[[t - 1]]   # graph at the previous visit
      W_new   <- W_prev                 # start as an exact copy
      present <- W_prev != 0            # TRUE where an edge existed before

      ## (a) Some existing edges DISAPPEAR (graph-level drift).
      lose <- present & (matrix(runif(p * p), p, p) < p_edge_lost)
      W_new[lose] <- 0

      ## (b) Surviving edges CHANGE STRENGTH (graph-preserving drift).
      ## Multiplying by exp(normal noise) changes the size but never the sign.
      keep <- present & !lose
      W_new[keep] <- W_prev[keep] * exp(rnorm(sum(keep), 0, strength_drift_sd))

      ## (c) Some absent-but-allowed edges APPEAR (graph-level drift).
      gain   <- allowed_within & !present &
                (matrix(runif(p * p), p, p) < p_edge_gained)
      n_gain <- sum(gain)
      W_new[gain] <- sample(c(-1, 1), n_gain, replace = TRUE) *
                     runif(n_gain, coef_range[1], coef_range[2])

      within_list[[t]] <- W_new
    }
  }
  names(within_list) <- paste0("visit", seq_len(Tn))

  ## ==========================================================================
  ## STEP 6. Edges from one visit to the next (lagged + autoregressive)
  ## ==========================================================================
  ## lag_W[i, j] is the weight of Xi at visit t-1 -> Xj at visit t.
  ## Because time already orders these edges, ANY direction is allowed here
  ## (Xi_v1 -> Xj_v2 and Xj_v1 -> Xi_v2 can both exist).
  ## The diagonal lag_W[j, j] is the autoregressive edge Xj_v(t-1) -> Xj_v(t).
  ## This one matrix is reused for every pair of consecutive visits.

  # Might need to return to this after testing.  I'm not sure how to interpret 
  # a node completely changing its causal direction when a step forward in time 
  # happens, then potentially swapping back when we return to the within-visit 
  # scenario.  

  lag_W <- matrix(0, nrow = p, ncol = p, dimnames = list(var_names, var_names))
  if (Tn >= 2) {
    cross <- matrix(runif(p * p), p, p) < p_lagged   # random lagged edges
    diag(cross) <- FALSE                             # self-edges handled below
    n_cross <- sum(cross)
    lag_W[cross] <- sample(c(-1, 1), n_cross, replace = TRUE) *
                    runif(n_cross, coef_range[1], coef_range[2])

    ## Autoregressive weights: positive, so a variable tends to stay similar
    ## from one visit to the next (as clinical measurements usually do).
    diag(lag_W) <- runif(p, ar_range[1], ar_range[2])
  }

  ## ==========================================================================
  ## STEP 7. Assemble the full "unrolled" adjacency matrix
  ## ==========================================================================
  ## A is n_nodes x n_nodes, rows = cause, columns = effect. It is made of
  ## p x p blocks:
  ##   - diagonal block (t, t)       = within-visit graph at visit t
  ##   - block (t-1, t)              = lagged/autoregressive edges
  ##   - every other block           = 0 (no backward edges, no 2-visit lags)

  A <- matrix(0, nrow = n_nodes, ncol = n_nodes,
              dimnames = list(node_names, node_names))
  for (t in seq_len(Tn)) {
    idx_t <- (t - 1) * p + seq_len(p)           # node numbers of visit t
    A[idx_t, idx_t] <- within_list[[t]]
    if (t >= 2) {
      idx_prev <- (t - 2) * p + seq_len(p)      # node numbers of visit t-1
      A[idx_prev, idx_t] <- lag_W
    }
  }

  ## Safety check: every edge must go "forward" in the overall causal order
  ## (earlier visit first; within a visit, earlier causal rank first).
  ## If this ever fails, the graph would have a cycle and the simulation
  ## below would be invalid.
  topo_position <- (node_visit - 1) * p + rank_in_order[node_var]
  nz <- which(A != 0, arr.ind = TRUE)           # (row, col) of every edge
  stopifnot("internal error: an edge violates the causal order" =
              all(topo_position[nz[, 1]] < topo_position[nz[, 2]]))

  ## ==========================================================================
  ## STEP 8. Hidden patient traits (optional unmeasured confounding)
  ## ==========================================================================
  ## U[m, j] is a hidden, persistent trait of patient m for variable j. It is
  ## added to variable j at EVERY visit, so it is a common cause of
  ## Xj_v1, Xj_v2, ... that the analysis never sees.
  ## We always draw U (even if latent_sd = 0) so that the rest of the random
  ## numbers are identical whatever latent_sd is. That lets you compare runs
  ## with and without confounding on otherwise identical data.
  U <- matrix(rnorm(M * p), nrow = M, ncol = p,
              dimnames = list(NULL, var_names))

  ## ==========================================================================
  ## STEP 9. Generate the data, node by node, in causal order
  ## ==========================================================================
  ## We visit nodes so that every parent is generated before its children:
  ## all of visit 1 (in causal_order), then all of visit 2, and so on.
  ##
  ## `signal` holds, for each node, the number its CHILDREN will see:
  ##   - continuous node:  its (standardized) value,
  ##   - categorical node: level_scores[category] for each patient.
  ## Because of this, a child's combined input is always just
  ##   eta = signal[, parents] %*% weights,
  ## whatever the parents' types are.

  signal   <- matrix(NA_real_, nrow = M, ncol = n_nodes,
                     dimnames = list(NULL, node_names))
  out_cols <- vector("list", n_nodes)   # the observed columns, built one by one
  names(out_cols) <- node_names

  A_obs <- A   # will hold weights rescaled to the observed data scale

  for (t in seq_len(Tn)) {
    for (j in causal_order) {
      node    <- (t - 1) * p + j                # node number of "Xj at visit t"
      parents <- which(A[, node] != 0)          # node numbers of its parents

      ## ---- Combined push from the parents ("linear predictor") -------------
      eta <- rep(0, M)                          # no parents -> no push
      if (length(parents) > 0) {
        ## (patients x parents) matrix times (parents) weight vector.
        ## drop = FALSE keeps a 1-column matrix a matrix when there is only
        ## one parent (otherwise R would silently turn it into a vector).
        eta <- as.vector(signal[, parents, drop = FALSE] %*% A[parents, node])
      }

      ## Add the hidden patient trait (zero if latent_sd = 0).
      eta <- eta + latent_sd * U[, j]

      if (!is_discrete[j]) {
        ## ---- CONTINUOUS node: linear-Gaussian structural equation ----------
        ## value = push from parents + its own independent noise
        x <- eta + rnorm(M, mean = 0, sd = noise_sd)

        ## Standardize to mean 0, SD 1 across patients. Rescaling a variable
        ## does not change any (conditional) independence, so the causal
        ## structure is unaffected. It keeps values on a stable scale across
        ## visits, and it prevents an artifact where variance simply grows
        ## along the causal order (which some algorithms can exploit, making
        ## benchmarks look better than they should).
        sd_pre <- sd(x)
        x <- (x - mean(x)) / sd_pre

        ## Children see the standardized value.
        signal[, node]    <- x
        out_cols[[node]]  <- x

        ## Because we divided by sd_pre, the effective weight of each parent
        ## on THIS standardized variable is (weight / sd_pre). Record it, so
        ## that e.g. lm(child ~ parents) can be compared with the truth.
        A_obs[, node] <- A[, node] / sd_pre

      } else {
        ## ---- CATEGORICAL node: multinomial-logit structural equation -------
        K <- n_levels[j]

        ## "Utility" (log-odds score) of each category for each patient:
        ##   util[m, k] = intercept[k] + eta[m] * slope[k]
        ## outer(eta, slope) gives the M x K matrix eta[m] * slope[k];
        ## the intercepts are repeated down every row with byrow = TRUE.
        util <- outer(eta, cat_slopes[[j]]) +
                matrix(cat_intercepts[[j]], nrow = M, ncol = K, byrow = TRUE)

        ## Softmax: turn utilities into probabilities that sum to 1 per row.
        ## Subtracting each row's maximum first avoids numerical overflow in
        ## exp() and does not change the probabilities. (apply() returns one
        ## maximum per row; R recycles that length-M vector down the columns,
        ## so every entry in row m has the m-th maximum subtracted.)
        util <- util - apply(util, 1, max)
        prob <- exp(util)
        prob <- prob / rowSums(prob)

        ## Draw one category per patient from its probabilities.
        ## Method: cumulative probabilities + one uniform number per patient.
        ## E.g. probs (0.2, 0.5, 0.3) -> cumulative (0.2, 0.7, 1.0); a uniform
        ## u = 0.65 exceeds 1 threshold (0.2) -> category 2.
        cum <- prob
        for (k in 2:K) cum[, k] <- cum[, k - 1] + prob[, k]
        u <- runif(M)
        cat_idx <- 1 + rowSums(cum[, 1:(K - 1), drop = FALSE] < u)

        ## Children see the score of the observed category (not eta!).
        ## This is what keeps the observed data faithful to the DAG.
        signal[, node] <- level_scores[[j]][cat_idx]

        ## Store as a factor with labels c1, c2, ... (rCausalMGM treats
        ## factor columns as categorical). droplevels() removes a category
        ## that happened never to occur, since empty levels can upset some
        ## software.
        f <- factor(paste0("c", cat_idx), levels = paste0("c", seq_len(K)))
        f <- droplevels(f)
        if (nlevels(f) < 2) {
          warning(node_names[node], " ended up with a single category; ",
                  "consider more patients or a different seed.")
        }
        out_cols[[node]] <- f
        ## (For categorical children the weights stay on the log-odds
        ## "mechanism" scale, so A_obs is left unchanged for this column.)
      }
    }
  }

  ## Turn the list of columns into a data.frame. Columns are in node order
  ## (X1_v1, X2_v1, ..., Xp_v1, X1_v2, ...), NOT causal order, so the column
  ## order gives an algorithm no hint about the true causal order.
  ## check.names = FALSE keeps our names exactly as they are.
  sim_data <- as.data.frame(out_cols, check.names = FALSE)

  ## ==========================================================================
  ## STEP 10. Ground-truth tables that are easy to read and to score against
  ## ==========================================================================

  ## ---- 10a. Edge list: one row per true edge ---------------------------------
  ## `nz` (from Step 7) has one row per edge: column 1 = cause, 2 = effect.
  edges <- data.frame(
    from         = node_names[nz[, 1]],
    to           = node_names[nz[, 2]],
    from_var     = var_names[node_var[nz[, 1]]],
    to_var       = var_names[node_var[nz[, 2]]],
    from_visit   = node_visit[nz[, 1]],
    to_visit     = node_visit[nz[, 2]],
    weight       = A[nz],        # strength on the mechanism scale
    weight_obs   = A_obs[nz],    # strength on the observed-data scale
    stringsAsFactors = FALSE
  )
  ## Label each edge by kind: same visit -> "within"; same variable across
  ## visits -> "autoregressive"; otherwise -> "lagged".
  edges$type <- ifelse(edges$from_visit == edges$to_visit, "within",
                ifelse(edges$from_var == edges$to_var, "autoregressive",
                       "lagged"))
  ## Sort for readability: by the visit of the effect, then kind, then names.
  edges <- edges[order(edges$to_visit, edges$type, edges$from, edges$to), ]
  rownames(edges) <- NULL

  ## ---- 10b. How the within-visit graph changed between visits ---------------
  ## For each consecutive pair of visits, list every within-visit edge as
  ## "persisted" (in both), "appeared" (only in the later visit), or
  ## "disappeared" (only in the earlier visit), with its weight before/after.
  changes <- data.frame(from = character(0), to = character(0),
                        visits = character(0), change = character(0),
                        weight_before = numeric(0), weight_after = numeric(0),
                        stringsAsFactors = FALSE)
  if (Tn >= 2) {
    for (t in 2:Tn) {
      W_before <- within_list[[t - 1]]
      W_after  <- within_list[[t]]
      for (status in c("persisted", "appeared", "disappeared")) {
        if (status == "persisted")   sel <- W_before != 0 & W_after != 0
        if (status == "appeared")    sel <- W_before == 0 & W_after != 0
        if (status == "disappeared") sel <- W_before != 0 & W_after == 0
        idx <- which(sel, arr.ind = TRUE)       # (row, col) of selected cells
        if (nrow(idx) > 0) {
          changes <- rbind(changes, data.frame(
            from          = var_names[idx[, 1]],
            to            = var_names[idx[, 2]],
            visits        = paste0("v", t - 1, " -> v", t),
            change        = status,
            weight_before = W_before[idx],
            weight_after  = W_after[idx],
            stringsAsFactors = FALSE))
        }
      }
    }
  }
  rownames(changes) <- NULL

  ## ---- 10c. Tiers: node names grouped by visit -------------------------------
  ## This is exactly the structure rCausalMGM::createKnowledge(tiers = ...)
  ## expects: a list of character vectors, earliest tier first.
  tiers <- vector("list", Tn)
  for (t in seq_len(Tn)) tiers[[t]] <- node_names[node_visit == t]
  names(tiers) <- paste0("visit", seq_len(Tn))

  ## ---- 10d. One row of information per variable ------------------------------
  var_info <- data.frame(
    variable       = var_names,
    type           = ifelse(is_discrete, "categorical", "continuous"),
    n_levels       = n_levels,
    causal_rank    = rank_in_order,          # 1 = earliest within a visit
    ## unname(): diag() of a matrix with dimnames returns a NAMED vector, and
    ## data.frame() would quietly turn those names into row names.
    autoregressive = unname(diag(lag_W)),    # weight of Xj_v(t-1) -> Xj_v(t)
    stringsAsFactors = FALSE
  )

  ## Name the categorical-parameter lists by variable (continuous = NULL).
  names(level_scores)   <- var_names
  names(cat_slopes)     <- var_names
  names(cat_intercepts) <- var_names

  ## ==========================================================================
  ## STEP 11. Return everything in one list
  ## ==========================================================================
  list(
    data               = sim_data,
    edges              = edges,
    adjacency          = A,
    adjacency_observed = A_obs,
    within_visit       = within_list,
    lagged             = lag_W,
    changes            = changes,
    tiers              = tiers,
    var_info           = var_info,
    discrete_params    = list(level_scores   = level_scores,
                              cat_slopes     = cat_slopes,
                              cat_intercepts = cat_intercepts),
    latent_effects     = if (latent_sd > 0) latent_sd * U else NULL,
    settings           = list(n_patients = n_patients, n_vars = n_vars,
                              n_visits = n_visits, prop_discrete = prop_discrete,
                              discrete_levels = discrete_levels,
                              p_within = p_within, p_lagged = p_lagged,
                              coef_range = coef_range, ar_range = ar_range,
                              p_edge_lost = p_edge_lost,
                              p_edge_gained = p_edge_gained,
                              strength_drift_sd = strength_drift_sd,
                              noise_sd = noise_sd, latent_sd = latent_sd,
                              seed = seed)
  )
}