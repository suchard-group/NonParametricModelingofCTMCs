#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)

usage <- function() {
  cat(
    "Usage:\n",
    "  Rscript code/benchmarks/simulation_gp/summarize_simulation_diagnostics.R \\\n",
    "    --exact code/benchmarks/results/simulationGP_exact/simulation_GP_exact.log \\\n",
    "    --approx code/benchmarks/results/simulationGP_approximate/simulation_GP_approximate.log \\\n",
    "    --output code/benchmarks/results/simulation_gp_diagnostics.csv\n",
    "\nOptions:\n",
    "  --burnin 0.1   Fraction of samples to discard from the start.\n",
    sep = ""
  )
}

get_arg <- function(flag, default = NULL, required = FALSE) {
  idx <- match(flag, args)
  if (is.na(idx)) {
    if (required) {
      usage()
      stop("Missing required argument: ", flag, call. = FALSE)
    }
    return(default)
  }
  if (idx == length(args)) {
    stop("Missing value after ", flag, call. = FALSE)
  }
  args[[idx + 1]]
}

exact_log <- get_arg("--exact", required = TRUE)
approx_log <- get_arg("--approx", required = TRUE)
output <- get_arg("--output", default = "simulation_gp_diagnostics.csv")
burnin <- as.numeric(get_arg("--burnin", default = "0.1"))

if (!requireNamespace("coda", quietly = TRUE)) {
  stop("Package 'coda' is required. Install it with install.packages('coda').", call. = FALSE)
}

read_beast_log <- function(path) {
  if (!file.exists(path)) {
    stop("Log file not found: ", path, call. = FALSE)
  }
  df <- read.table(
    path,
    header = TRUE,
    sep = "\t",
    comment.char = "#",
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  numeric_cols <- vapply(df, is.numeric, logical(1))
  df[, numeric_cols, drop = FALSE]
}

drop_burnin <- function(df, fraction) {
  if (fraction < 0 || fraction >= 1) {
    stop("--burnin must be in [0, 1).", call. = FALSE)
  }
  n_drop <- floor(nrow(df) * fraction)
  if (n_drop == 0) {
    return(df)
  }
  df[(n_drop + 1):nrow(df), , drop = FALSE]
}

diagnose <- function(label, path) {
  raw <- read_beast_log(path)
  post <- drop_burnin(raw, burnin)

  monitored_names <- grep(
    "^(host\\.model\\.|logRates|hyperScaleExp1$|hyperLengthExp1$)",
    names(post),
    value = TRUE
  )
  if (length(monitored_names) == 0) {
    stop("No monitored rate or hyperparameter columns found in ", path, call. = FALSE)
  }

  monitored <- post[, monitored_names, drop = FALSE]
  ess <- coda::effectiveSize(monitored)
  length_col <- "hyperLengthExp1"
  if (!length_col %in% names(post)) {
    stop("Missing hyperLengthExp1 in ", path, call. = FALSE)
  }
  length_trace <- post[[length_col]]

  data.frame(
    chain = label,
    log_file = normalizePath(path, mustWork = FALSE),
    burnin_fraction = burnin,
    total_samples = nrow(raw),
    post_burnin_samples = nrow(post),
    monitored_parameters = length(monitored_names),
    min_ess = unname(min(ess, na.rm = TRUE)),
    median_ess = unname(stats::median(ess, na.rm = TRUE)),
    hyperLengthExp1_mean = mean(length_trace),
    hyperLengthExp1_median = stats::median(length_trace),
    hyperLengthExp1_sd = stats::sd(length_trace),
    hyperLengthExp1_q025 = unname(stats::quantile(length_trace, 0.025)),
    hyperLengthExp1_q975 = unname(stats::quantile(length_trace, 0.975)),
    stringsAsFactors = FALSE
  )
}

summary_df <- rbind(
  diagnose("exact", exact_log),
  diagnose("approximate", approx_log)
)

dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
write.csv(summary_df, output, row.names = FALSE)
print(summary_df)
cat("Wrote:", output, "\n")
