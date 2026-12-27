#' @section Reproducibility evidence:
#' Extracted from 'fastbiodiv' 1.2.0 with verified bit-identical extraction
#' parity (`max|Delta| == 0`, `1T == NT`) on Windows x86-64 with C++17 / OpenMP
#' (GCC 14.3.0).
#' @keywords internal
"_PACKAGE"

#' @useDynLib fastcons, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @importFrom terra terraOptions
#' @importFrom sf st_crs
NULL

# Internal boolean env-var parser (rejects "", "false", "0", "no", "off")
.fc_env_truthy <- function(val) {
  v <- tolower(trimws(as.character(val)[1L]))
  nzchar(v) && !(v %in% c("false", "0", "no", "off"))
}

# Internal PSOCK worker detector (zero parallel::: usage; CL-19)
.fc_is_psock_worker <- function() {
  if (.fc_env_truthy(Sys.getenv("ESMVERSE_PSOCK_WORKER", ""))) return(TRUE)
  args <- commandArgs()
  any(grepl("RSOCK", args, fixed = TRUE)) || any(startsWith(args, "MASTER="))
}

# Internal CRAN- & PSOCK-safe OpenMP thread resolver:
# - Always clamps to 1L inside PSOCK workers (prevents nested OpenMP oversubscription).
# - Caps at <= 2L under _R_CHECK_LIMIT_CORES_ unless NOT_CRAN == "true".
.fc_resolve_threads <- function(n_threads = 1L) {
  if (!is.numeric(n_threads) || length(n_threads) != 1L || !is.finite(n_threads) ||
      n_threads < 1 || n_threads != floor(n_threads)) {
    stop("`n_threads` must be a single positive integer.", call. = FALSE)
  }
  nt <- as.integer(n_threads)
  if (.fc_is_psock_worker()) {
    return(1L)
  }
  if (.fc_env_truthy(Sys.getenv("_R_CHECK_LIMIT_CORES_", "")) &&
      !identical(Sys.getenv("NOT_CRAN"), "true")) {
    nt <- min(nt, 2L)
  }
  nt
}

#' Check OpenMP Support in `fastcons`
#'
#' @return Logical scalar indicating whether OpenMP multithreading is compiled in.
#' @references
#' Dagum, L. & Menon, R. (1998). OpenMP: An industry standard API for shared-memory
#' programming. *IEEE Computational Science and Engineering*, 5(1), 46-55.
#' <https://doi.org/10.1109/99.660313>.
#'
#' Eddelbuettel, D. & François, R. (2011). Rcpp: Seamless R and C++ integration.
#' *Journal of Statistical Software*, 40(8), 1-18.
#' <https://doi.org/10.18637/jss.v040.i08>.
#' @examples
#' fastcons_has_openmp()
#' @export
fastcons_has_openmp <- function() {
  fastcons_has_openmp_cpp()
}
