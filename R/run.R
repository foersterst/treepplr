# Exported Functions ----------------------------------------------------------------

#' Run a TreePPL sampler
#'
#' @description
#' `tp_run()` executes a compiled TreePPL sampler on the given data, saves the
#' raw JSON output to disk, prints a run summary and, when a parser is available
#' for the model/method combination, imports the output to the current R session.
#'
#' @param sampler A TreePPL sampler (class `tppls`), produced by [tp_sampler()].
#' @param data Path to the input data, produced by [tp_data()].
#' @param dir Path to the directory where the output is saved. If `NULL`, uses
#'   [tp_tempdir()].
#' @param filename Name of the output file, without extension. With more
#'   than one run, the run number is appended (e.g., `out1.json`, `out2.json`).
#' @param n_runs Number of independent runs of the sampler.
#' @param n_processes Number of parallel processes used when `n_runs > 1`. It is
#'   capped at `n_runs`.
#' @param options Runtime options, as a named list, or `NULL` for none. See
#'   `tp_treeppl_options("runtime")` for all supported options. Names are
#'   written without `--`, and underscores are converted to hyphens (e.g.,
#'   `subsample_size = 10` becomes `--subsample-size 10`). Compile options are
#'   not allowed here; pass them to [tp_sampler()] instead.
#' @param verbose Logical. Print a run summary on completion?
#' @param progress Logical. Show a progress bar while the sampler runs? The
#'   bar counts the lines that TreePPL writes, so it is exact for SMC and
#'   importance sampling (one line per sweep), and for MCMC compiled with
#'   `incremental_printing = TRUE` (one line per iteration). In the other
#'   cases a spinner shows the runs that are complete. Progress needs one
#'   background process per run.
#'
#' @details
#' Name every argument, as in `tp_run(sampler, data, options = opts)`. An
#' argument given without a name is matched by its position, so it can go to
#' `dir` or to `filename` and not to the argument you meant.
#'
#' Previous output files with the same `filename` in `dir` are deleted
#' before running.
#'
#' If the model belongs to a category without an available parser (e.g.
#' `"host-repertoire-evolution"`, `"tree-inference"`), or if the inference
#' method is neither SMC nor MCMC, no parsing is attempted: a message points to
#' the output directory and the paths of the raw output files are returned.
#'
#' @return If a parser is available, a workable R object (usually a tidy data frame,
#' a list, or an object of class `phylo`, depending on the model).
#'
#' @export
#'
#' @examples
#' \dontrun{
#' # SMC
#' sampler <- tp_sampler(model = "coin", method = "smc-bpf")
#' data_path <- tp_data(data_input = "coin")
#' result <- tp_run(sampler, data_path, n_runs = 2, options = list(particles = 2000))
#'
#' # MCMC, reusing a set of options
#' opts <- list(iterations = 2000)
#' sampler <- tp_sampler(model = "coin", method = "mcmc-naive")
#' result <- tp_run(sampler, data_path, options = opts)
#' }
tp_run <- function(
  sampler,
  data,
  dir = NULL,
  filename = "out",
  n_runs = 1,
  n_processes = 3,
  options = NULL,
  verbose = TRUE,
  progress = interactive()
) {
  start <- Sys.time()

  data <- data$data_path

  if (!methods::is(sampler, "tpSampler")) {
    cli::cli_abort("{.arg sampler} must be a sampler created by {.fn tp_sampler}.")
  }
  if (!is.null(dir) && !(is.character(dir) && length(dir) == 1 && !is.na(dir))) {
    # `dir` comes before `options` in the signature, so it takes an argument
    # that was given without a name.
    cli::cli_abort(c(
      "{.arg dir} must be a single path or {.code NULL}.",
      if (is.list(dir)) {
        c("i" = "To give the options of the run, name them: {.code options = }.")
      }
    ))
  }
  if (!(is.character(filename) && length(filename) == 1 && !is.na(filename))) {
    cli::cli_abort(c(
      "{.arg filename} must be a single string.",
      if (is.list(filename)) {
        c("i" = "To give the options of the run, name them: {.code options = }.")
      }
    ))
  }
  if (!.is_count(n_runs)) {
    cli::cli_abort("{.arg n_runs} must be a single positive whole number.")
  }
  if (!.is_count(n_processes)) {
    cli::cli_abort("{.arg n_processes} must be a single positive whole number.")
  }

  opts <- .list_to_options(options, method = sampler$method)
  if (length(opts$compile) > 0) {
    cli::cli_abort(c(
      "Compile options can't be given to {.fn tp_run}: {.arg {names(opts$compile)}}.",
      "i" = "Pass them to {.fn tp_sampler} instead."
    ))
  }

  dir <- tp_tempdir(dir)
  output_paths <- .output_paths(dir, filename, n_runs)

  .run_sampler(
    exe_path = sampler$exe_path,
    data = data,
    args = .options_to_string(opts$runtime),
    output_paths = output_paths,
    n_processes = n_processes,
    progress = isTRUE(progress),
    expected = .expected_lines(sampler, opts$runtime)
  )

  model <- sampler$model
  model_path <- sampler$model_path
  method <- sampler$method

  if (verbose) {
    .print_run_summary(
      model = model,
      method = method,
      dir = dir,
      files = basename(output_paths),
      elapsed = difftime(Sys.time(), start)
    )
  }

  .parse_output(output_paths, model = model_path, method = method, dir = dir)
}

# Helper Functions ------------------------------------------------------------------

#' Count the lines written to a file since the last check
#'
#' @description
#' `.count_new_lines()` counts the newline bytes that a file gained after
#' `offset`. It reads the new bytes only, so the cost does not grow with the
#' size of the file. TreePPL outputs can be very large.
#'
#' @param path Path to the file. It does not have to exist yet.
#' @param offset Position of the last byte that was read, in bytes.
#'
#' @return A list with the number of new lines (`lines`) and the new position
#'   (`offset`).
#' @noRd
.count_new_lines <- function(path, offset) {
  size <- file.size(path)
  if (is.na(size) || size <= offset) {
    return(list(lines = 0L, offset = offset))
  }

  con <- file(path, "rb")
  on.exit(close(con), add = TRUE)
  if (offset > 0) seek(con, offset)
  bytes <- readBin(con, what = "raw", n = size - offset)

  list(lines = sum(bytes == as.raw(10L)), offset = size)
}

#' Number of lines that one run of a sampler writes
#'
#' @description
#' `.expected_lines()` gives the number of lines that TreePPL writes for one
#' run, which is the total of the progress bar. SMC and importance sampling
#' write one line per sweep. MCMC writes one line per iteration, but only when
#' the sampler was compiled with `incremental_printing = TRUE`; without it the
#' whole output is one line, written at the end.
#'
#' @param sampler A sampler made by [tp_sampler()].
#' @param runtime The runtime options of the run, as a named list.
#'
#' @return A single number, or `NA` when the number of lines is not known
#'   before the run.
#' @noRd
.expected_lines <- function(sampler, runtime) {
  if (startsWith(sampler$method, "mcmc")) {
    if (!isTRUE(sampler$compile_opt$incremental_printing)) {
      return(NA_real_)
    }
    iterations <- runtime$iterations
    return(if (is.null(iterations)) NA_real_ else as.numeric(iterations))
  }

  sweeps <- runtime$sweeps
  if (is.null(sweeps)) 1 else as.numeric(sweeps)
}

#' Check for a single positive whole number
#'
#' @param x Object to check.
#'
#' @return `TRUE` if `x` is a single, non-missing, positive whole number;
#'   `FALSE` otherwise.
#' @noRd
.is_count <- function(x) {
  is.numeric(x) && length(x) == 1 && !is.na(x) && x >= 1 && x == round(x)
}

#' Prepare the output files of a TreePPL run
#'
#' @description
#' `.output_paths()` deletes previous output files named after `filename`
#' (`<name>.json` or `<name><number>.json`) in `dir`, and returns the paths of
#' the new output files: `<name>.json` for a single run, or `<name>1.json`, ...,
#' `<name><n_runs>.json` otherwise. Other files in `dir` are never touched.
#'
#' @param dir Path to the output directory, ending with a file separator (as
#'   returned by [tp_tempdir()]).
#' @param filename Name of the output file, without extension.
#' @param n_runs Number of runs.
#'
#' @return A character vector of `n_runs` file paths.
#' @noRd
.output_paths <- function(dir, filename, n_runs) {
  json_files <- list.files(dir, pattern = "\\.json$", full.names = TRUE)
  is_stale <- sub("[0-9]*\\.json$", "", basename(json_files)) == filename
  file.remove(json_files[is_stale])

  run_ids <- if (n_runs == 1) "" else seq_len(n_runs)
  paste0(dir, filename, run_ids, ".json")
}

#' Run a sampler and show the progress
#'
#' @description
#' `.run_progress()` starts one background process per output file and watches
#' them. It counts the lines that the runs write, and shows a progress bar
#' when the total is known. Otherwise it shows a spinner with the number of
#' runs that are complete. [future::cluster] is used, and not
#' [future::multisession], because multisession with one worker runs in the
#' main process, where the runs can't be watched.
#'
#' @param run_once Function that runs the sampler once. It takes the path of
#'   the output file and returns the exit status.
#' @param output_paths Paths of the output files, one per run.
#' @param n_processes Maximum number of parallel processes.
#' @param expected Number of lines that one run writes, or `NA` when it is not
#'   known.
#'
#' @return The exit statuses of the runs.
#' @noRd
.run_progress <- function(run_once, output_paths, n_processes, expected) {
  old_plan <- future::plan(
    future::cluster,
    workers = min(n_processes, length(output_paths))
  )
  on.exit(future::plan(old_plan), add = TRUE)

  runs <- lapply(output_paths, function(path) {
    future::future(run_once(path), seed = TRUE)
  })

  n_runs <- length(runs)
  n_done <- 0L
  counted <- is.finite(expected) && expected > 1
  total <- if (counted) expected * n_runs else NA
  offsets <- rep(0, n_runs)
  lines <- rep(0L, n_runs)

  bar <- cli::cli_progress_bar(
    format = if (counted) {
      paste0(
        "{cli::pb_spin} Sampling | ",
        "{prettyNum(cli::pb_current, big.mark = ',')}",
        "/{prettyNum(cli::pb_total, big.mark = ',')} ",
        "{cli::pb_bar} {cli::pb_percent} | ETA {cli::pb_eta}"
      )
    } else {
      "{cli::pb_spin} Sampling | {n_done}/{n_runs} run{?s} complete | {cli::pb_elapsed}"
    },
    total = total,
    clear = FALSE,
    .envir = environment()
  )

  repeat {
    done <- vapply(runs, future::resolved, logical(1))
    n_done <- sum(done)

    if (counted) {
      for (i in seq_len(n_runs)) {
        if (file.exists(output_paths[i])) {
          new <- .count_new_lines(output_paths[i], offsets[i])
          offsets[i] <- new$offset
          lines[i] <- lines[i] + new$lines
        }
      }
      cli::cli_progress_update(set = min(sum(lines), total), id = bar)
    } else {
      cli::cli_progress_update(id = bar, .envir = environment())
    }

    if (all(done)) break
    Sys.sleep(0.2)
  }
  cli::cli_progress_done(id = bar)

  vapply(runs, future::value, integer(1))
}

#' Execute a compiled TreePPL sampler
#'
#' @description
#' `.run_sampler()` runs the executable once per output path, writing the
#' standard output of each run to its file. Several runs are executed in
#' parallel with [future::multisession]; the previous future plan is restored on
#' exit. `LD_LIBRARY_PATH` is emptied for these commands, as in `.tpplc()`.
#'
#' @param exe_path Path to the compiled executable.
#' @param data Path to the input data.
#' @param args String with the runtime options.
#' @param output_paths Paths of the output files, one per run.
#' @param n_processes Maximum number of parallel processes.
#' @param progress Logical. Show the progress of the runs?
#' @param expected Number of lines that one run writes, used for the progress
#'   bar. `NA` when it is not known.
#'
#' @return The exit statuses of the runs (invisibly). Throws an error if any run
#'   failed.
#' @noRd
.run_sampler <- function(exe_path, data, args, output_paths, n_processes,
                         progress = FALSE, expected = NA) {
  run_once <- function(output_path) {
    system2(
      command = exe_path,
      args = c(shQuote(data), args),
      env = "LD_LIBRARY_PATH=",
      stdout = output_path
    )
  }

  if (progress) {
    status <- .run_progress(run_once, output_paths, n_processes, expected)
  } else if (length(output_paths) == 1) {
    status <- run_once(output_paths)
  } else {
    old_plan <- future::plan(
      future::multisession,
      workers = min(n_processes, length(output_paths))
    )
    on.exit(future::plan(old_plan), add = TRUE)
    status <- future.apply::future_vapply(output_paths, run_once, integer(1))
  }

  failed <- basename(output_paths[status != 0L])
  if (length(failed) > 0) {
    cli::cli_abort("TreePPL run failed for output file{?s} {.file {failed}}.")
  }

  invisible(status)
}

#' Parse the output of a TreePPL run
#'
#' @description
#' `.parse_output()` summarises the output of a tree-inference model with
#' [tp_summarise_trees()], and parses the output of any other model with
#' [tp_parse_smc()] (SMC and importance sampling) or [tp_parse_mcmc()] (MCMC).
#' For any other inference method, it tells where the output is and returns the
#' file paths.
#'
#' @param files Paths of the output files.
#' @param model The model used to compile the sampler. Models that are not in
#'   [tp_model_library()] (e.g., custom code) are parsed from the method alone.
#' @param method The inference method.
#' @param dir Path to the output directory, shown in the message when no parser
#'   is available.
#'
#' @return A tidy data frame, a list of tree summaries, or `files` if no parser
#'   is available.
#' @noRd
.parse_output <- function(files, model, method, dir) {
  model_name <- sub("\\.tppl$", "", basename(model))

  if (startsWith(model_name, "tree_inference")) {
    cli::cli_warn(c(
      "Summarised the sampled trees with the maximum a posteriori (MAP) topology, with median node ages.",
      "i" = "For other summaries (e.g. MCC, mean node ages, burn-in), use {.fn tp_summarise_trees}."
    ))
    return(tp_summarise_trees(trees = files, method = "MAP", heights = "median"))
  }

  if (startsWith(method, "smc") || startsWith(method, "is")) {
    return(tp_parse_smc(files, model = model, exclude = "tree"))
  }

  if (startsWith(method, "mcmc")) {
    return(tp_parse_mcmc(files, model = model, exclude = "tree"))
  }

  cli::cli_inform(c(
    "No parser is available for the method {.val {method}}.",
    "i" = "The raw output is in {.file {dir}}."
  ))
  invisible(files)
}

# Printing Methods ------------------------------------------------------------------

#' Print the summary of a TreePPL run
#'
#' @param model The model used to compile the sampler.
#' @param method The inference method.
#' @param dir Path to the output directory.
#' @param files Names of the output files.
#' @param elapsed A `difftime` with the elapsed time.
#'
#' @return `NULL`, invisibly. Called for its side effect of printing to the
#'   console.
#' @noRd
.print_run_summary <- function(model, method, dir, files, elapsed) {
  cli::cli_h2("Analysis Summary")
  cli::cli_alert_success("Completed")
  cli::cli_dl(c(
    "Elapsed time" = format(round(elapsed, digits = 2)),
    "Model" = "{model}",
    "Method" = "{method}",
    "Output directory" = "{.val {dir}}",
    "Output file(s)" = "{.val {files}}"
  ))
}
