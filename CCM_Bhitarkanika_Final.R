# Required packages
suppressPackageStartupMessages({
  library(rEDM)
  library(tidyverse)
  library(purrr)
  library(ggplot2)
})

# Example image path (your uploaded example — kept here so you can inspect/compare)
#example_plot_path <- "/mnt/data/CCM2_Vemban.png"
#cat("Example plot (for style reference):", example_plot_path, "\n\n")

# -------------------- 0) Input (replace name if needed) -------------------
raw <- Bhitarkanika_Data3
stopifnot(is.data.frame(raw))
cat("Column names in `raw`:\n"); print(names(raw))

# -------------------- 1) Pick columns (explicit names used here) ----------
# change these if your column names differ
idx_plankton <- "PtBhitarkanika"
idx_sal      <- "Sal_Bhitarkanika"
idx_tem      <- "Tem_Bhitarkanika"

dat_in <- raw[, c(idx_plankton, idx_sal, idx_tem), drop = FALSE]
names(dat_in) <- c("Plankton", "Salinity", "Temperature")

# ensure numeric
num_ok <- vapply(dat_in, is.numeric, TRUE)
if (!all(num_ok)) stop("Selected columns must be numeric. Non-numeric: ",
                       paste(names(dat_in)[!num_ok], collapse = ", "))

# ---------------- 2) Clean NAs (linear interpolation) ---------------------
fill_na_linear <- function(x) {
  x <- as.numeric(x)
  n <- length(x); idx <- seq_len(n)
  good <- !is.na(x)
  if (all(!good)) stop("A selected column has all NA values.")
  if (sum(good) == 1) return(rep(x[good][1], n))
  approx(x = idx[good], y = x[good], xout = idx, method = "linear", rule = 2)$y
}
dat <- as.data.frame(lapply(dat_in, fill_na_linear))
stopifnot(all(colSums(is.na(dat)) == 0))
N <- nrow(dat)
cat("\nVariables used (after cleaning):\n"); print(names(dat))

# Add Time column for rEDM
DF <- cbind(Time = seq_len(N), dat)

# ---------------- 3) EmbedDimension: choose E per variable -----------------
lib_end    <- max(3, floor(0.7 * N))
pred_start <- lib_end + 1
pred_end   <- N
lib_string <- paste("1", lib_end)
pred_string <- paste(pred_start, pred_end)

maxE <- 10   # broad but safe upper bound
vars <- colnames(dat)           # c("Plankton","Salinity","Temperature")

embed_results <- map_dfr(vars, function(varname) {
  ed <- EmbedDimension(
    dataFrame = DF,
    lib = lib_string,
    pred = pred_string,
    maxE = maxE,
    Tp = 1,
    columns = varname,
    target = varname,
    showPlot = FALSE,
    noTime = FALSE
  )
  ed$variable <- varname
  ed
})

E_best_tbl <- embed_results %>%
  group_by(variable) %>%
  summarise(E_best = E[which.max(rho)], rho_best = max(rho, na.rm = TRUE), .groups = "drop")

E_map <- setNames(as.integer(E_best_tbl$E_best), E_best_tbl$variable)
cat("\nChosen E per variable:\n"); print(E_best_tbl)
# Optional: plot EmbedDimension results (one plot per variable)
ggplot(embed_results, aes(x = E, y = rho)) +
  geom_line() + geom_point() +
  facet_wrap(~ variable, scales = "free_y") +
  labs(title = "EmbedDimension: rho vs E in Bhitarkanika Estuary", y = expression(rho), x = "E") +
  theme_minimal()

# Save embed results
#write.csv(embed_results, "EmbedDimension_all.csv", row.names = FALSE)
#write.csv(E_best_tbl, "EmbedDimension_best_E.csv", row.names = FALSE)

# ---------------- 4) Pairwise CCM matrix & linear Pearson correlation -----
# Choose a common E for matrix run (use max of best Es or user choice)
E_common <- max(E_map, na.rm = TRUE)
E_common

# Use largest feasible library (N - E_common) for matrix
L_full <- max(N - E_common, 5)
libSizes_str_matrix <- paste(L_full, L_full, 1)

vars <- colnames(dat)
m <- length(vars)
ccm_matrix <- matrix(NA_real_, nrow = m, ncol = m, dimnames = list(vars, vars))
corr_matrix <- matrix(NA_real_, nrow = m, ncol = m, dimnames = list(vars, vars))

# compute Pearson correlation matrix (no lag)
for (i in seq_along(vars)) {
  for (j in seq_along(vars)) {
    if (i == j) {
      corr_matrix[i, j] <- NA_real_
    } else {
      corr_matrix[i, j] <- cor(dat[[vars[i]]], dat[[vars[j]]], use = "complete.obs", method = "pearson")
    }
  }
}

# compute pairwise CCM (average rho across resamples) for each unordered pair,
# then fill matrix entries as tutorial convention: row = target/influencer, col = source/influenced
pairs <- combn(vars, 2, simplify = TRUE)
for (k in seq_len(ncol(pairs))) {
  v1 <- pairs[1, k]; v2 <- pairs[2, k]
  # run CCM both directions at identical lib size
  out <- tryCatch(
    rEDM::CCM(
      dataFrame = DF,
      E = E_common,
      Tp = 0,
      columns = v1,
      target = v2,
      libSizes = libSizes_str_matrix,
      sample = 200,
      random = TRUE,
      showPlot = FALSE
    ),
    error = function(e) NULL
  )
  if (is.null(out)) next
  # rEDM::CCM returns a data.frame-like with columns named "v1:v2" and "v2:v1"
  rho_v1_from_v2 <- mean(as.data.frame(out)[[paste0(v1, ":", v2)]], na.rm = TRUE)  # v2 -> v1 mapping stored in column name reversed
  rho_v2_from_v1 <- mean(as.data.frame(out)[[paste0(v2, ":", v1)]], na.rm = TRUE)
  # fill matrix as per tutorial: entry[row = target, col = source] = rho(target : source)
  ccm_matrix[v2, v1] <- rho_v1_from_v2
  ccm_matrix[v1, v2] <- rho_v2_from_v1
}
diag(ccm_matrix) <- NA_real_

# print & save matrices
cat("\nCCM matrix (rows = influencer/target, cols = influenced/columns) E_common =", E_common, " L =", L_full, "\n")
print(round(ccm_matrix, 4))
cat("\nLinear Pearson correlation matrix (no lag):\n")
print(round(corr_matrix, 4))

#write.csv(as.data.frame(ccm_matrix), "CCM_matrix.csv", row.names = TRUE)
#write.csv(as.data.frame(corr_matrix), "Pearson_correlation_matrix.csv", row.names = TRUE)

# ---------------- 5) CCM convergence curves for chosen causes -> Plankton -
causes <- c("Salinity", "Temperature")
effect <- "Plankton"

ccm_one <- function(cause_name, effect_name, E_cause, lib_increments = 15, reps = 200) {
  max_lib <- floor(0.9 * N)
  lib_sizes_vec <- unique(round(seq(10, max_lib, length.out = lib_increments)))
  libSizes_str <- paste(min(lib_sizes_vec), max(lib_sizes_vec),
                        max(1, unique(diff(lib_sizes_vec))[1]))
  res <- tryCatch(
    CCM(
      dataFrame = DF,
      E = E_cause,
      Tp = 0,
      tau = 1,
      columns = cause_name,
      target = effect_name,
      libSizes = libSizes_str,
      sample = reps,
      random = TRUE,
      embedded = FALSE,
      showPlot = FALSE
    ),
    error = function(e) NULL
  )
  if (is.null(res)) return(NULL)
  out <- as.data.frame(res)
  names(out)[1:3] <- c("LibSize", "rho_cause_from_effect", "rho_effect_from_cause")
  out %>% mutate(cause = cause_name, effect = effect_name, E = E_cause)
}

ccm_results <- map_dfr(causes, ~ ccm_one(.x, effect, E_map[.x], lib_increments = 15, reps = 200))

# summarize best
summary_best <- ccm_results %>%
  group_by(cause, effect) %>%
  slice_max(order_by = rho_cause_from_effect, n = 1, with_ties = FALSE) %>%
  arrange(desc(rho_cause_from_effect))
cat("\nBest rho (cause -> Plankton):\n"); print(summary_best %>% select(cause, E, LibSize, rho_cause_from_effect))
#write.csv(summary_best, "CCM_best_rho_per_cause.csv", row.names = FALSE)

# ---------------- 6) Prepare data for plotting -----------------------------
# prepare facet labels with E
E_by_cause <- tibble(cause = names(E_map), E = as.integer(E_map[names(E_map)]))

facet_df <- tibble(cause = causes, effect = effect) %>%
  left_join(E_by_cause, by = "cause") %>%
  mutate(facet_label = paste0(cause, " : ", effect, " (E = ", E, ")"))

# long format
ccm_long <- ccm_results %>%
  select(cause, effect, LibSize, rho_cause_from_effect, rho_effect_from_cause, E) %>%
  pivot_longer(cols = c(rho_cause_from_effect, rho_effect_from_cause),
               names_to = "direction_key", values_to = "rho") %>%
  mutate(direction = recode(direction_key,
                            rho_cause_from_effect = "Parameter → Plankton",
                            rho_effect_from_cause = "Plankton → Parameter")) %>%
  left_join(facet_df %>% select(cause, facet_label), by = "cause")

# compute dashed (Pearson) per cause
corr_df <- tibble(
  cause = causes,
  corr = c(
    cor(dat$Salinity,     dat$Plankton, use = "complete.obs", method = "pearson"),
    cor(dat$Temperature,  dat$Plankton, use = "complete.obs", method = "pearson")
  )
) %>% left_join(facet_df %>% select(cause, facet_label), by = "cause")

# color palette
dir_colors <- c("Parameter → Plankton" = "#1F77B4", "Plankton → Parameter" = "#D62728")

# ---------------- 7) Plot: styled like your example ------------------------
p_twosolid <- ggplot(ccm_long, aes(x = LibSize, y = rho, color = direction, group = interaction(cause, direction))) +
  # dashed Pearson line per facet (horizontal)
  geom_hline(data = corr_df, aes(yintercept = corr), inherit.aes = FALSE,
             linetype = "dashed", linewidth = 0.9, color = "black") +
  geom_line(linewidth = 1.3) +
  geom_point(size = 2, alpha = 0.9) +
  facet_wrap(~ facet_label, scales = "free_y", ncol = 3) +
  scale_color_manual(values = dir_colors, name = "Direction") +
  labs(
    title = "CCM Plot in Bhitarkanika Estuary",
    subtitle = "Solid: CCM cross-map skill (ρ) in both directions · Dashed: Pearson(Parameter, Plankton)",
    x = "Library Size",
    y = expression("Cross-map skill, " * rho)
  ) +
  theme_classic(base_size = 14) +
  theme(
    strip.background = element_rect(fill = "white", color = "grey70"),
    strip.text = element_text(face = "bold", size = 12),
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    plot.subtitle = element_text(size = 12, hjust = 0.5),
    legend.position = "top",
    legend.title = element_text(face = "bold"),
    legend.text = element_text(size = 12)
  )

# print and save
print(p_twosolid)
#ggsave("CCM_bidirectional_vembanad_style.png", plot = p_twosolid, width = 12, height = 5.5, dpi = 300, bg = "white")

# ---------- 5) Surrogate testing using rEDM::SurrogateData() ----------
# Using rEDM manual: SurrogateData(ts, method = c("random_shuffle","ebisuzaki","seasonal"), num_surr, T_period, alpha)
# See manual for details (SurrogateData preserves PSD for 'ebisuzaki', etc.). :contentReference[oaicite:1]{index=1}

# We'll generate B surrogates (columns) per cause using SurrogateData, then compute CCM rho for each surrogate
B <- 100   # number of surrogates (500 recommended; reduce if too slow)
surrogate_methods <- c("ebisuzaki", "random_shuffle", "seasonal")  # seasonal requires T_period

# choose libSizes for final test (largest LibSize used above)
Lmax <- max(ccm_results$LibSize, na.rm = TRUE)
libSizes_str_final <- paste(Lmax, Lmax, 1)

# helper to compute mean rho at Lmax from CCM output (cause:effect)
ccm_rho_mean_from_CCMresult <- function(ccm_out_df, cause, effect) {
  # rEDM CCM returns column named paste0(cause, ":", effect)
  colname <- paste0(cause, ":", effect)
  if (!colname %in% names(ccm_out_df)) {
    # try older naming: "<cause>:<effect>"
    stop("CCM output missing expected column: ", colname)
  }
  mean(as.numeric(ccm_out_df[[colname]]), na.rm = TRUE)
}

# wrapper: compute single rho mean for a DF (use sample reps=100 to average)
ccm_rho_mean <- function(dataFrame, cause, effect, E_use, libSizes_str, reps = 100) {
  out <- rEDM::CCM(
    dataFrame = dataFrame,
    E         = E_use,
    Tp        = 0,
    columns   = cause,
    target    = effect,
    libSizes  = libSizes_str,
    sample    = reps,
    random    = TRUE,
    showPlot  = FALSE
  )
  as.numeric(mean(as.data.frame(out)[[paste0(cause, ":", effect)]], na.rm = TRUE))
}

# perform surrogate test for one cause, one method
surrogate_test_for_cause <- function(cause, method = c("ebisuzaki", "random_shuffle", "seasonal"),
                                     B = 100, E_use = NULL, T_period = 1, alpha = 0, reps = 50) {
  method <- match.arg(method)
  ts <- DF[[cause]]
  # get surrogate matrix: each column a surrogate series
  if (method == "seasonal") {
    surr_mat <- SurrogateData(ts, method = method, num_surr = B, T_period = T_period, alpha = alpha)
    # SurrogateData returns a matrix with columns = surrogates
  } else {
    surr_mat <- SurrogateData(ts, method = method, num_surr = B)
  }
  # observed rho
  rho_obs <- ccm_rho_mean(DF, cause, effect, E_use, libSizes_str_final, reps = reps)
  # compute rhos for each surrogate: replace column in DF and run CCM at Lmax (faster: use reps smaller)
  rhos_surr <- numeric(B)
  for (b in seq_len(B)) {
    surr_df <- DF
    surr_df[[cause]] <- as.numeric(surr_mat[, b])
    rhos_surr[b] <- ccm_rho_mean(surr_df, cause, effect, E_use, libSizes_str_final, reps = max(20, floor(reps/2)))
    if (b %% 50 == 0) message("  generated and tested surrogate ", b, "/", B, " (", method, ") for ", cause)
  }
  p_one_sided <- mean(rhos_surr >= rho_obs, na.rm = TRUE)   # one-sided p (rho_surrogate >= obs)
  tibble(Parameter = cause,
         Method = method,
         E = E_use,
         LibSize = Lmax,
         rho_observed = rho_obs,
         rho_surr_mean = mean(rhos_surr, na.rm = TRUE),
         p_value_one_sided = p_one_sided)
}

# Run surrogate tests for all causes and methods (this can take time: B*#causes CCM runs)
# If runtime is a problem: reduce B (e.g., 200) or reduce reps in ccm_rho_mean
surrogate_results <- map_dfr(causes, function(ca) {
  map_dfr(surrogate_methods, function(meth) {
    # For seasonal surrogate, try to detect a plausible T_period (e.g., if daily data with monthly cycle)
    T_period_guess <- 1
    if (meth == "seasonal") T_period_guess <- 12   # try 12 as default seasonal period (modify if you know periodicity)
    surrogate_test_for_cause(ca, method = meth, B = B, E_use = E_map[ca], T_period = T_period_guess, reps = 50)
  })
})

cat("\nSurrogate test results (one-sided p-values):\n")
print(surrogate_results)
