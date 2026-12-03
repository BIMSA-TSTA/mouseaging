# Regional dependency-selection functions used in Supplement S1.

assert <- function (ok, msg) 
if (!isTRUE(ok)) stop(msg, call. = FALSE)

with_seed <- function (seed, expr) 
{
    had <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    if (had) 
        old <- get(".Random.seed", envir = .GlobalEnv)
    kind <- RNGkind()
    on.exit({
        do.call(RNGkind, as.list(kind))
        if (had) assign(".Random.seed", old, envir = .GlobalEnv) else if (exists(".Random.seed", envir = .GlobalEnv, 
            inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
    }, add = TRUE)
    set.seed(as.integer(seed))
    force(expr)
}

grouped_folds <- function (subject_ids, k, seed) 
{
    ids <- sort(unique(as.character(subject_ids)))
    k <- min(as.integer(k), length(ids))
    assert(k >= 3L, "Fewer than three distinct subjects in this fit; CV is undefined.")
    allocation <- with_seed(seed, sample(rep(seq_len(k), length.out = length(ids))))
    allocation[match(as.character(subject_ids), ids)]
}

cv_glmnet_checked <- function (..., label) 
{
    convergence_warnings <- character()
    model <- withCallingHandlers(glmnet::cv.glmnet(...), warning = function(w) {
        msg <- conditionMessage(w)
        if (grepl("converg|error code", msg, ignore.case = TRUE)) 
            convergence_warnings <<- c(convergence_warnings, msg)
    })
    assert(model$glmnet.fit$jerr == 0L && length(convergence_warnings) == 0L, paste0(label, " full/CV path did not converge cleanly. ", 
        paste(unique(convergence_warnings), collapse = " | ")))
    model
}

adaptive_training_path <- function (x, y, ids, cfg, ratios) 
{
    x <- as.matrix(x)
    keep <- vapply(seq_len(ncol(x)), function(j) length(unique(x[, j])) > 1L, logical(1))
    cols <- colnames(x)[keep]
    x <- x[, keep, drop = FALSE]
    base <- list(columns = cols, mean = if (ncol(x)) colMeans(x) else numeric(), sd = if (ncol(x)) apply(x, 
        2, sd) else numeric(), intercept = mean(y), train_ids = ids)
    if (length(unique(y)) < 2L || !ncol(x)) 
        return(c(base, list(fit = NULL, lambda = rep(NA_real_, length(ratios)), penalty = numeric())))
    u <- sort(unique(ids))
    assert(length(u) >= 3L, "Adaptive CV needs at least three distinct training animals.")
    inner <- match(ids, u)
    inner <- (inner - 1L)%%min(cfg$cv_folds, length(u)) + 1L
    if (ncol(x) == 1L) 
        x <- cbind(x, FORCED_ZERO_COLUMN = 0)
    ridge <- cv_glmnet_checked(x, y, label = "Training-fold ridge", alpha = 0, foldid = inner, type.measure = "mse", 
        grouped = FALSE, standardize = TRUE)
    br <- abs(as.numeric(coef(ridge, s = "lambda.1se"))[-1L])
    penalty <- 1/pmax(br, cfg$ridge_floor)
    seed_path <- glmnet::glmnet(x, y, alpha = 1, penalty.factor = penalty, standardize = TRUE, thresh = 1e-10, 
        maxit = 100000000L)
    assert(seed_path$jerr == 0L, "Training-fold seed LASSO path failed.")
    lambda <- seed_path$lambda[1] * ratios
    fit <- glmnet::glmnet(x, y, alpha = 1, lambda = lambda, penalty.factor = penalty, standardize = TRUE, 
        thresh = 1e-10, maxit = 100000000L)
    assert(fit$jerr == 0L && ncol(fit$beta) == length(ratios), "Training-fold LASSO path failed or truncated.")
    c(base, list(fit = fit, lambda = lambda, penalty = penalty, ridge_lambda = ridge$lambda.1se, inner_fold = inner, 
        ridge_coef = br))
}

adaptive_path_predict <- function (model, x) 
{
    if (is.null(model$fit)) 
        return(matrix(model$intercept, nrow(x), length(model$lambda)))
    z <- x[, model$columns, drop = FALSE]
    if (ncol(z) == 1L) 
        z <- cbind(z, FORCED_ZERO_COLUMN = 0)
    as.matrix(predict(model$fit, newx = z))
}

select_dependencies_repaired <- function (M, target, foldid, cfg) 
{
    y <- as.numeric(M[target, ])
    x <- t(M[-target, , drop = FALSE])
    target_name <- rownames(M)[target]
    ids <- attr(foldid, "subject_ids")
    if (is.null(ids)) 
        ids <- colnames(M)
    assert(length(ids) == length(y) && !anyNA(ids), "Adaptive CV requires explicit subject IDs.")
    assert(all(vapply(split(foldid, ids), function(z) length(unique(z)) == 1L, logical(1))), "Repeated animal observations occur in different outer folds.")
    assert(length(unique(foldid)) >= 3L, "Adaptive CV needs at least three outer folds.")
    ratios <- exp(seq(0, log(1e-04), length.out = 60L))
    loss <- matrix(NA_real_, length(y), length(ratios))
    models <- list()
    for (f in sort(unique(foldid))) {
        tr <- foldid != f
        va <- !tr
        model <- adaptive_training_path(x[tr, , drop = FALSE], y[tr], ids[tr], cfg, ratios)
        loss[va, ] <- (adaptive_path_predict(model, x[va, , drop = FALSE]) - y[va])^2
        models[[as.character(f)]] <- model
    }
    uloss <- do.call(rbind, lapply(split(seq_along(ids), ids), function(ii) colMeans(loss[ii, , drop = FALSE])))
    cvm <- colMeans(uloss)
    se <- apply(uloss, 2, sd)/sqrt(nrow(uloss))
    best <- which.min(cvm)
    assert(all(is.finite(cvm)) && all(is.finite(se)), "Nonfinite outer validation errors.")
    chosen <- if (cfg$lambda_rule == "lambda.1se") 
        which(cvm <= cvm[best] + se[best])[1L]
    else best
    full <- adaptive_training_path(x, y, ids, cfg, ratios)
    vals <- if (is.null(full$fit)) 
        numeric()
    else as.matrix(coef(full$fit))[-1L, chosen]
    take <- is.finite(vals) & vals != 0 & names(vals) != "FORCED_ZERO_COLUMN"
    list(ind.name = target_name, dep.name = names(vals)[take], coefficient = unname(vals[take]), lambda = full$lambda[chosen], 
        cv_mse = cvm[chosen], relative_lambda = ratios[chosen], outer_models = models, full_model = full, 
        foldid = foldid, subject_ids = ids, cv_table = data.frame(relative_lambda = ratios, mse = cvm, 
            se = se, selected = seq_along(ratios) == chosen), rule = "training-only adaptive path; equal-animal out-of-fold MSE; largest lambda within one SE of minimum")
}

select_dependencies <- function (M, target, foldid, cfg) 
{
    select_dependencies_repaired(M, target, foldid, cfg)
}

prepare_selector_input <- function (M, ids, cfg) 
{
    M <- as.matrix(M)
    ids <- as.character(ids)
    stopifnot(identical(rownames(M), cfg$nodes), identical(colnames(M), ids), !anyDuplicated(ids), ncol(M) >= 
        3L, all(is.finite(M)), all(M >= 0))
    ord <- order(colSums(M), seq_len(ncol(M)))
    X <- M[, ord, drop = FALSE]
    hi <- log10(colSums(X) + 1)
    stopifnot(length(unique(hi)) >= 3L, diff(range(hi)) > 0)
    list(original_data = X, subject_ids = ids[ord], sample_order = ord)
}


read_module_signals <- function(data_dir) {
    rows <- read.csv(file.path(data_dir, "module_signals.csv"), stringsAsFactors=FALSE)
    lapply(split(rows, rows$module), function(tab) {
        nodes <- unique(tab$region)
        animals <- unique(tab$subject_id)
        mat <- matrix(NA_real_, length(nodes), length(animals), dimnames=list(nodes, animals))
        mat[cbind(tab$region, tab$subject_id)] <- tab$response
        stopifnot(!anyNA(mat), length(mat) == nrow(tab))
        mat
    })
}
