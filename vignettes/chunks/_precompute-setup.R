# Shared knitr setup for the precomputed vignettes (`vignettes/*.Rmd.orig`).
#
# Local knits on a busy machine can run the chains one after the other with
# `options(cfrnow.vignette_cores = 1)` before knitting.
# The option swaps `cores = 2` in the evaluated code and swaps it back in the
# shown code, so the knitted vignette always shows `cores = 2`.
local({
  cores <- getOption("cfrnow.vignette_cores")
  if (is.null(cores)) {
    return(invisible(NULL))
  }
  shown <- "cores = 2"
  run <- "cores = getOption(\"cfrnow.vignette_cores\")"
  knitr::opts_hooks$set(eval = function(options) {
    options$code <- gsub(shown, run, options$code, fixed = TRUE)
    options
  })
  default_source <- knitr::knit_hooks$get("source")
  knitr::knit_hooks$set(source = function(x, options) {
    default_source(gsub(run, shown, x, fixed = TRUE), options)
  })
})
