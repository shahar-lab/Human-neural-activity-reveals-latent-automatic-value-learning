run_cluster_perm_eeg <- function(
    data,
    y_var = "eeg",
    predictors,
    subject_var = "subject",
    electrode_var = "electrode",
    time_var = "time",
    coords,
    time_min = 0,
    time_max = 1,
    min_trials = 10,
    cluster_forming_p = 0.05,
    n_perm = 5000
) {
  
  library(dplyr)
  library(tidyr)
  library(tibble)
  
  cat("\n========================================\n")
  cat("Cluster Permutation Analysis\n")
  cat("========================================\n")
  cat("Time window:", time_min, "-", time_max, "s\n")
  cat("Predictors:", paste(predictors, collapse = ", "), "\n")
  cat("Permutations:", n_perm, "\n")
  cat("Cluster-forming p:", cluster_forming_p, "\n\n")
  
  # ================================
  # Restrict time window
  # ================================
  cat("[1/4] Filtering data by time window...\n")
  data <- data %>%
    filter(.data[[time_var]] >= time_min,
           .data[[time_var]] <= time_max)
  
  subjects <- sort(unique(data[[subject_var]]))
  cat("      Found", length(subjects), "subjects\n")
  
  # ================================
  # Build neighbors
  # ================================
  cat("[2/4] Building electrode neighbors...\n")
  coords_use <- coords %>%
    filter(label %in% unique(data[[electrode_var]]))
  
  dist_mat <- as.matrix(dist(coords_use[, c("x","y","z")]))
  rownames(dist_mat) <- coords_use$label
  colnames(dist_mat) <- coords_use$label
  
  radius <- 40  # 40 mm radius (coordinates are in mm)
  
  neighbors <- lapply(coords_use$label, function(ch) {
    coords_use$label[dist_mat[ch, ] <= radius & dist_mat[ch, ] > 0]
  })
  names(neighbors) <- coords_use$label

  avg_neighbors <- mean(sapply(neighbors, length))
  cat("      Using", nrow(coords_use), "electrodes, radius =", radius, "mm\n")
  cat("      Average neighbors per electrode:", round(avg_neighbors, 1), "\n")
  if (avg_neighbors < 1)
    stop("ERROR: radius too small — most electrodes have no neighbors. Check coordinate units.")
  
  # ================================
  # Subject-level regression
  # ================================
  cat("[3/4] Running subject-level regressions...\n")
  fit_subject_model <- function(df) {
    
    y <- df[[y_var]]
    X <- df[predictors]
    
    ok <- is.finite(y)
    for (p in predictors) ok <- ok & is.finite(df[[p]])
    
    if (sum(ok) < min_trials)
      return(rep(NA_real_, length(predictors)))
    
    y <- y[ok]
    X <- X[ok, , drop = FALSE]
    
    # z-score predictors within subject
    Xz <- scale(X)
    if (any(!is.finite(Xz)))
      return(rep(NA_real_, length(predictors)))
    
    fit <- lm(y ~ Xz)
    coef(fit)[-1]
  }
  
  betas_subj <- data %>%
    group_by(
      .data[[subject_var]],
      .data[[electrode_var]],
      .data[[time_var]]
    ) %>%
    summarise(
      b = list(fit_subject_model(pick(all_of(c(y_var, predictors))))),
      .groups = "drop"
    )
  
  # Extract individual predictor betas from the list column
  for (i in seq_along(predictors)) {
    betas_subj[[predictors[i]]] <- vapply(betas_subj$b, `[`, numeric(1), i)
  }
  
  betas_subj <- betas_subj %>%
    select(-b)
  
  n_electrodes <- length(unique(betas_subj[[electrode_var]]))
  n_times <- length(unique(betas_subj[[time_var]]))
  cat("      Completed:", n_electrodes, "electrodes x", n_times, "time points\n")
  
  # ================================
  # Standardize each subject's beta matrix by its SD
  # ================================
  standardize_subject_betas <- function(df, beta_col) {
    beta_sd <- sd(df[[beta_col]], na.rm = TRUE)
    if (is.na(beta_sd) || beta_sd == 0) {
      df[[beta_col]] <- NA_real_
    } else {
      df[[beta_col]] <- df[[beta_col]] / beta_sd
    }
    df
  }
  
  # ================================
  # Core cluster permutation engine
  # ================================
  cluster_test_one_predictor <- function(beta_col, pred_idx, n_pred) {
    
    cat("\n[4/4] Testing predictor", pred_idx, "/", n_pred, ":", beta_col, "\n")
    cat("      Standardizing betas...\n")
    
    # Standardize betas within each subject
    betas_standardized <- betas_subj %>%
      group_by(.data[[subject_var]]) %>%
      group_modify(~ standardize_subject_betas(.x, beta_col)) %>%
      ungroup()
    
    betas_long <- betas_standardized %>%
      select(
        subject = all_of(subject_var),
        electrode = all_of(electrode_var),
        time = all_of(time_var),
        beta = all_of(beta_col)
      )
    
    electrodes <- sort(unique(betas_long$electrode))
    times <- sort(unique(betas_long$time))
    
    # ---------- observed t-map ----------
    t_map <- betas_long %>%
      group_by(electrode, time) %>%
      summarise(
        n = sum(is.finite(beta)),
        t = mean(beta, na.rm = TRUE) /
          (sd(beta, na.rm = TRUE) / sqrt(n)),
        .groups = "drop"
      )
    
    df0 <- round(median(t_map$n, na.rm = TRUE) - 1)
    t_thr <- qt(1 - cluster_forming_p / 2, df = df0)
    
    t_mat <- t_map %>%
      select(-n) %>%
      pivot_wider(names_from = time, values_from = t) %>%
      arrange(electrode) %>%
      select(-electrode) %>%
      as.matrix()
    
    rownames(t_mat) <- electrodes
    colnames(t_mat) <- times
    
    # ---------- cluster finder ----------
    find_clusters <- function(t_mat) {
      
      E <- nrow(t_mat); Tn <- ncol(t_mat)
      supra <- abs(t_mat) >= t_thr
      supra[is.na(supra)] <- FALSE
      sign_mat <- sign(t_mat)
      
      visited <- matrix(FALSE, E, Tn)
      cid_mat <- matrix(0L, E, Tn)
      cid <- 0L
      
      for (e in seq_len(E)) for (t in seq_len(Tn)) {
        if (visited[e,t] || !supra[e,t]) next
        
        cid <- cid + 1L
        stack <- list(c(e,t))
        visited[e,t] <- TRUE
        cid_mat[e,t] <- cid
        
        while (length(stack)) {
          cur <- stack[[1]]
          stack <- stack[-1]
          ee <- cur[1]; tt <- cur[2]
          
          for (tt2 in c(tt-1, tt+1)) {
            if (tt2 >= 1 && tt2 <= Tn &&
                !visited[ee,tt2] &&
                supra[ee,tt2] &&
                sign_mat[ee,tt2] == sign_mat[ee,tt]) {
              visited[ee,tt2] <- TRUE
              cid_mat[ee,tt2] <- cid
              stack[[length(stack)+1]] <- c(ee,tt2)
            }
          }
          
          ch <- rownames(t_mat)[ee]
          for (nb in neighbors[[ch]]) {
            ee2 <- which(rownames(t_mat) == nb)
            if (!visited[ee2,tt] &&
                supra[ee2,tt] &&
                sign_mat[ee2,tt] == sign_mat[ee,tt]) {
              visited[ee2,tt] <- TRUE
              cid_mat[ee2,tt] <- cid
              stack[[length(stack)+1]] <- c(ee2,tt)
            }
          }
        }
      }
      cid_mat
    }
    
    cid_obs <- find_clusters(t_mat)
    
    obs_clusters <- tibble()
    for (cid in unique(cid_obs[cid_obs > 0])) {
      idx <- which(cid_obs == cid, arr.ind = TRUE)
      obs_clusters <- bind_rows(
        obs_clusters,
        tibble(
          cluster_id = cid,
          mass = sum(abs(t_mat[idx])),
          n_points = nrow(idx)
        )
      )
    }
    
    cat("      Found", nrow(obs_clusters), "observed clusters\n")
    cat("      Running", n_perm, "permutations...\n")
    
    # ---------- permutations via sign-flipping ----------
    # Under H0 (no effect), betas are symmetric around 0
    # Flipping signs at subject level preserves exchangeability
    beta_wide <- betas_long %>%
      pivot_wider(names_from = c(electrode, time), values_from = beta) %>%
      arrange(subject)
    
    beta_mat <- as.matrix(beta_wide[,-1])
    beta_mat[is.na(beta_mat)] <- 0
    
    max_mass_null <- numeric(n_perm)
    
    # Store the electrode/time mapping from beta_wide columns for reshaping permuted values
    beta_colnames <- colnames(beta_mat)
    # Parse column names: format is "electrode_time"
    col_mapping <- tibble(col = beta_colnames) %>%
      mutate(
        # Split on last underscore (electrode names may have underscores)
        electrode = sub("_[^_]+$", "", col),
        time = as.numeric(sub(".*_", "", col))
      )
    
    for (p in seq_len(n_perm)) {
      # Print progress every 500 permutations
      if (p %% 500 == 0 || p == n_perm) {
        cat("\r      Permutation", p, "/", n_perm, "         ")
        flush.console()
      }
      
      # Randomly flip sign for each subject (entire row together)
      flip <- sample(c(-1, 1), nrow(beta_mat), replace = TRUE)
      beta_perm <- beta_mat * flip
      
      # Recompute t-values from sign-flipped betas
      t_perm <- colMeans(beta_perm) /
        apply(beta_perm, 2, sd) *
        sqrt(nrow(beta_perm))
      
      # Reshape t_perm back to electrode x time matrix
      t_perm_df <- col_mapping %>%
        mutate(t = t_perm) %>%
        select(electrode, time, t) %>%
        pivot_wider(names_from = time, values_from = t) %>%
        arrange(electrode)
      
      t_mat_perm <- as.matrix(t_perm_df[,-1])
      rownames(t_mat_perm) <- t_perm_df$electrode
      # Match column order to original t_mat
      t_mat_perm <- t_mat_perm[rownames(t_mat), colnames(t_mat), drop = FALSE]
      
      cid_perm <- find_clusters(t_mat_perm)
      
      max_mass_null[p] <- if (max(cid_perm) == 0) 0 else
        max(sapply(unique(cid_perm[cid_perm > 0]),
                   function(i) sum(abs(t_mat_perm[cid_perm == i]))))
    }
    
    cat("\n      Permutations complete.\n")
    
    obs_clusters <- obs_clusters %>%
      mutate(p_perm = sapply(mass, function(m) mean(max_mass_null >= m)))
    
    sig_clusters <- sum(obs_clusters$p_perm < 0.05)
    cat("      Significant clusters (p < 0.05):", sig_clusters, "\n")
    
    list(
      t_mat = t_mat,
      t_thr = t_thr,
      clusters = obs_clusters,
      cid_obs = cid_obs,
      times = times,
      null = max_mass_null
    )
  }
  
  # ================================
  # Run for all predictors
  # ================================
  n_pred <- length(predictors)
  results <- lapply(seq_along(predictors), function(i) {
    cluster_test_one_predictor(predictors[i], i, n_pred)
  })
  names(results) <- predictors
  
  # Attach betas_subj for downstream plotting
  results$betas_subj <- betas_subj
  
  cat("\n========================================\n")
  cat("Analysis complete!\n")
  cat("========================================\n\n")

  results
}

compute_betas_subj <- function(
    data,
    y_var = "eeg",
    predictors,
    subject_var = "subject",
    electrode_var = "electrode",
    time_var = "time",
    time_min = 0,
    time_max = 1,
    min_trials = 10
) {

  library(dplyr)
  library(tidyr)
  library(tibble)

  cat("\n========================================\n")
  cat("Subject-Level Regression (no permutation)\n")
  cat("========================================\n")
  cat("Time window:", time_min, "-", time_max, "s\n")
  cat("Predictors:", paste(predictors, collapse = ", "), "\n\n")

  # ================================
  # Restrict time window
  # ================================
  cat("[1/2] Filtering data by time window...\n")
  data <- data %>%
    filter(.data[[time_var]] >= time_min,
           .data[[time_var]] <= time_max)

  subjects <- sort(unique(data[[subject_var]]))
  cat("      Found", length(subjects), "subjects\n")

  # ================================
  # Subject-level regression
  # ================================
  cat("[2/2] Running subject-level regressions...\n")
  fit_subject_model <- function(df) {

    y <- df[[y_var]]
    X <- df[predictors]

    ok <- is.finite(y)
    for (p in predictors) ok <- ok & is.finite(df[[p]])

    if (sum(ok) < min_trials)
      return(rep(NA_real_, length(predictors)))

    y <- y[ok]
    X <- X[ok, , drop = FALSE]

    # z-score predictors within subject
    Xz <- scale(X)
    if (any(!is.finite(Xz)))
      return(rep(NA_real_, length(predictors)))

    fit <- lm(y ~ Xz)
    coef(fit)[-1]
  }

  betas_subj <- data %>%
    group_by(
      .data[[subject_var]],
      .data[[electrode_var]],
      .data[[time_var]]
    ) %>%
    summarise(
      b = list(fit_subject_model(pick(all_of(c(y_var, predictors))))),
      .groups = "drop"
    )

  # Extract individual predictor betas from the list column
  for (i in seq_along(predictors)) {
    betas_subj[[predictors[i]]] <- vapply(betas_subj$b, `[`, numeric(1), i)
  }

  betas_subj <- betas_subj %>%
    select(-b)

  n_electrodes <- length(unique(betas_subj[[electrode_var]]))
  n_times <- length(unique(betas_subj[[time_var]]))
  cat("      Completed:", n_electrodes, "electrodes x", n_times, "time points\n")

  cat("\n========================================\n")
  cat("Subject-level regression complete!\n")
  cat("========================================\n\n")

  betas_subj
}
