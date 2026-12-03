script_argument <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- sub("^--file=", "", script_argument[1])
release <- normalizePath(file.path(dirname(script_path), "../.."), winslash = "/")
arguments <- commandArgs(TRUE)
stopifnot(length(arguments) %% 2L == 0L)
options <- as.list(arguments[seq.int(2L, length(arguments), by = 2L)])
names(options) <- sub("^--", "", arguments[seq.int(1L, length(arguments), by = 2L)])
stopifnot(setequal(names(options), c("module", "age", "omit", "output")))
stopifnot(requireNamespace("glmnet", quietly = TRUE), requireNamespace("jsonlite", quietly = TRUE))
source(file.path(release, "computational/scripts/estimator_functions.R"))
configuration <- dget(file.path(release, "computational/scripts/estimation_settings.R"))
signals <- read_module_signals(file.path(release, "computational/data"))
animals <- read.csv(file.path(release, "computational/data/animals.csv"))
expected <- jsonlite::fromJSON(file.path(release, "research/source_ensemble/PANEL_FITS.json"), simplifyVector = FALSE)
one_value <- function(value) as.character(unlist(value)[1])
selected <- Filter(function(record) {
    (options$module == "all" || one_value(record$module) == options$module) &&
    (options$age == "all" || one_value(record$age) == options$age) &&
    (options$omit == "all" || one_value(record$omitted) == options$omit)
}, expected)
stopifnot(length(selected) > 0L)
results <- list()
for (record in selected) {
    module <- one_value(record$module)
    age <- one_value(record$age)
    omitted <- one_value(record$omitted)
    ids <- as.character(animals$subject_id[animals$age == age & animals$subject_id != omitted])
    signal <- signals[[module]]
    prepared <- prepare_selector_input(signal[, ids, drop = FALSE], ids, configuration)
    folds <- grouped_folds(prepared$subject_ids, configuration$cv_folds,
                           configuration$network_seed + 1009L)
    attr(folds, "subject_ids") <- prepared$subject_ids
    adjacency <- matrix(0L, 10L, 10L, dimnames = list(configuration$nodes, configuration$nodes))
    coefficient_rows <- list()
    for (target_index in seq_along(configuration$nodes)) {
        target <- configuration$nodes[target_index]
        relation <- select_dependencies(prepared$original_data, target_index, folds, configuration)
        for (index in seq_along(relation$dep.name)) {
            predictor <- relation$dep.name[index]
            standardized <- abs(relation$coefficient[index]) *
                sd(prepared$original_data[predictor, ]) / sd(prepared$original_data[target, ])
            retained <- relation$relative_lambda != 1 && is.finite(standardized) &&
                standardized > configuration$standardized_coefficient_cutoff
            adjacency[predictor, target] <- as.integer(retained)
            coefficient_rows[[length(coefficient_rows) + 1L]] <- list(
                source = predictor, target = target, coefficient = relation$coefficient[index],
                standardized_abs = standardized, relative_lambda = relation$relative_lambda,
                retained = retained)
        }
    }
    edge_pairs <- do.call(rbind, lapply(seq_len(10L), function(index) cbind(index, setdiff(seq_len(10L), index))))
    edge_indices <- which(adjacency[edge_pairs] == 1L) - 1L
    expected_edges <- as.integer(unlist(record$edge_indices))
    results[[length(results) + 1L]] <- list(
        module = module, age = age, omitted = omitted, training_ids = prepared$subject_ids,
        foldid = as.integer(folds), edge_indices = edge_indices,
        matches_supplied_graph = identical(sort(edge_indices), sort(expected_edges)),
        coefficients = coefficient_rows)
    cat(module, age, omitted, length(edge_indices), "edges\n")
}
output <- list(source_graphs = results,
               all_graphs_match = all(vapply(results, function(result) result$matches_supplied_graph, logical(1))),
               environment = list(R = as.character(getRversion()),
                                  glmnet = as.character(packageVersion("glmnet"))))
dir.create(dirname(options$output), recursive = TRUE, showWarnings = FALSE)
jsonlite::write_json(output, options$output, auto_unbox = TRUE, pretty = TRUE, digits = 17)
stopifnot(output$all_graphs_match)
