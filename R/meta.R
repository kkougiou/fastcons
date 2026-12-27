# Provenance: copied from fastbiodiv@63b61f4 R/meta.R:1-49.
# Standardised internal esmverse_meta provenance helper (zero new exports)
.fc_make_meta <- function(
  function_name,
  null_model = NA_character_,
  n_rand = NA_integer_,
  burnin_trades = NA_integer_,
  thin_trades = NA_integer_,
  n_chains = NA_integer_,
  multi_tree = FALSE,
  n_trees = 1L,
  site_groups_mode = NA_character_,
  n_threads = 1L,
  seed = NA_integer_,
  parity_ref = NA_character_,
  extra = NULL
) {
  meta <- list(
    schema = "esmverse_meta_v1",
    package = "fastcons",
    pkg_version = as.character(utils::packageVersion("fastcons")),
    function_name = as.character(function_name)[1L],
    r_version = as.character(getRversion()),
    platform = R.version$platform,
    null_model = if (is.null(null_model) || !length(null_model)) {
      NA_character_
    } else {
      as.character(null_model)[1L]
    },
    n_rand = if (is.null(n_rand) || !length(n_rand)) NA_integer_ else as.integer(n_rand)[1L],
    burnin_trades = if (is.null(burnin_trades) || !length(burnin_trades)) {
      NA_integer_
    } else {
      as.integer(burnin_trades)[1L]
    },
    thin_trades = if (is.null(thin_trades) || !length(thin_trades)) {
      NA_integer_
    } else {
      as.integer(thin_trades)[1L]
    },
    n_chains = if (is.null(n_chains) || !length(n_chains)) {
      NA_integer_
    } else {
      as.integer(n_chains)[1L]
    },
    multi_tree = isTRUE(multi_tree),
    n_trees = if (is.null(n_trees) || !length(n_trees)) 0L else as.integer(n_trees)[1L],
    site_groups_mode = if (is.null(site_groups_mode) || !length(site_groups_mode)) {
      NA_character_
    } else {
      as.character(site_groups_mode)[1L]
    },
    n_threads = as.integer(n_threads)[1L],
    seed = if (is.null(seed) || !length(seed)) NA_integer_ else as.integer(seed)[1L],
    parity_ref = if (is.null(parity_ref) || !length(parity_ref)) {
      NA_character_
    } else {
      as.character(parity_ref)[1L]
    },
    timestamp_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  )
  if (is.list(extra) && length(extra) > 0L) {
    meta <- c(meta, extra)
  }
  meta
}

.fc_attach_meta <- function(x, ...) {
  attr(x, "esmverse_meta") <- .fc_make_meta(...)
  x
}
