# S6.5, S6.7-S6.10. Source from the extracted software root.
scripts <- "computational/scripts"
data_dir <- "computational/data"
source(file.path(scripts, "estimator_functions.R"))
source(file.path(scripts, "em_repaired.R"))
cfg <- dget(file.path(scripts, "estimation_settings.R"))
records <- read.csv(file.path(data_dir, "feature_manifest.csv"))
samples <- read.csv(file.path(data_dir, "sample_metadata.csv"))
animals <- read.csv(file.path(data_dir, "animals.csv"))
X <- as.matrix(read.csv(file.path(data_dir, "processed_feature_responses.csv"),
                        row.names=1, check.names=FALSE))
X <- X[, samples$sample_id, drop=FALSE]

regional_signal <- function(features, weights=rep(1, length(features)), mean_log=FALSE) {
    stopifnot(length(features) > 0L, !anyDuplicated(features), length(weights) == length(features))
    x <- X[features, , drop=FALSE]
    if (mean_log) stopifnot(all(x > 0), all(weights == 1))
    y <- if (mean_log) colMeans(log(x)) else colSums(x * weights)
    out <- matrix(NA_real_, length(cfg$nodes), nrow(animals),
                  dimnames=list(cfg$nodes, animals$subject_id))
    out[cbind(samples$region, samples$subject_id)] <- y
    stopifnot(all(is.finite(out)))
    out
}

# Omit one animal or a pair. reference_signal fixes the identity-to-fold map
# for changed signals. For the alternative fold construction use seed 1025.
variant_graph <- function(signal, age, omitted, reference_signal=signal, seed=1015L) {
    cohort <- animals$subject_id[animals$age == age]
    stopifnot(length(omitted) %in% 1:2, !anyDuplicated(omitted), all(omitted %in% cohort))
    ids <- setdiff(cohort, omitted)
    ref <- prepare_selector_input(reference_signal[, ids, drop=FALSE], ids, cfg)
    fit <- prepare_selector_input(signal[, ids, drop=FALSE], ids, cfg)
    folds <- grouped_folds(ref$subject_ids, cfg$cv_folds, seed)
    folds <- folds[match(fit$subject_ids, ref$subject_ids)]
    attr(folds, "subject_ids") <- fit$subject_ids
    adj <- matrix(FALSE, 10, 10, dimnames=list(cfg$nodes, cfg$nodes))
    for (v in seq_along(cfg$nodes)) {
        z <- select_dependencies(fit$original_data, v, folds, cfg)
        for (j in seq_along(z$dep.name)) {
            u <- z$dep.name[j]
            coefficient <- abs(z$coefficient[j]) * sd(signal[u, ids]) / sd(signal[v, ids])
            adj[u, v] <- z$relative_lambda != 1 && is.finite(coefficient) &&
                         coefficient > cfg$standardized_coefficient_cutoff
        }
    }
    edges <- do.call(rbind, lapply(1:10, function(i) cbind(i, setdiff(1:10, i))))
    which(adj[edges]) - 1L
}

# Refit any candidate in the K=2:50, four-seed sweep using the original
# idopNetwork initializer. Returned fields include posterior, BIC and labels.
candidate_partition <- function(k, seed) {
    spec <- readRDS(file.path(data_dir, "primary_initial.rds"))
    pooled <- vapply(spec$regions, function(v) {
        columns <- samples$region == v & samples$age %in% c("AD", "EA", "MA")
        rowMeans(X[spec$features, columns, drop=FALSE])
    }, numeric(length(spec$features)))
    with_seed(seed, do.call(fun_clu_repaired, c(list(data=pooled, k=k), spec$settings)))
}
