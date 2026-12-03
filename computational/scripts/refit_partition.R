# Rebuild the 14-module fit from the 46 reference animals using the published
# seed-101 initialization. The integer component labels have a fixed naming key.
args <- commandArgs(trailingOnly=FALSE)
script <- sub("^--file=", "", grep("^--file=", args, value=TRUE)[1])
scripts <- dirname(normalizePath(script))
data <- file.path(dirname(scripts), "data")
source(file.path(scripts, "em_repaired.R"))
spec <- readRDS(file.path(data, "primary_initial.rds"))
read_data <- function(name) read.csv(file.path(data, name), check.names=FALSE)
responses <- read_data("processed_feature_responses.csv")
metadata <- read_data("sample_metadata.csv")
manifest <- read_data("feature_manifest.csv")
reference <- metadata[metadata$age %in% c("AD", "EA", "MA"), ]
stopifnot(length(unique(reference$subject_id)) == 46, !anyDuplicated(responses$feature_id),
          !anyDuplicated(reference$sample_id), setequal(responses$feature_id, spec$features))
values <- as.matrix(responses[match(spec$features, responses$feature_id), -1])
pooled <- vapply(spec$regions, function(region) {
    samples <- reference$sample_id[reference$region == region]
    stopifnot(length(samples) == 46, all(samples %in% colnames(values)))
    rowMeans(values[, samples, drop=FALSE])
}, numeric(nrow(values)))
rownames(pooled) <- spec$features
fit <- do.call(fun_clu_repaired, c(list(data=pooled, k=14L, initial.pars=spec$initial), spec$settings))
expected <- manifest$module[match(spec$features, manifest$feature_id)]
stopifnot(fit$converged, identical(unname(spec$component_names[fit$labels]), expected),
          abs(fit$BIC-spec$BIC) < 1e-4)
cat(sprintf("Reproduced %d feature assignments in 14 modules; BIC %.9f (saved %.9f).\n",
            length(expected), fit$BIC, spec$BIC))
