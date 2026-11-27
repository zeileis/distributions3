


## Initialize new package-related environment
.distributions3_internal <- new.env()

.distributions3_initialize_internal <- function(...) {

  ## Check if tinyplot (with suitable version) is installed.
  ## Store 'NULL' if all is fine, else a character is stored with
  ## the once-per-session message shown to the user.
  tinyplot <- if (!requireNamespace("tinyplot", quietly = TRUE)) {
    list("not_installed" = "Consider installing `tinyplot()` for nicer visualizations.")
  } else if (packageVersion("tinyplot") < "0.8.0") {
    list("warning" = "tinyplot older than the suggested, consider updating the package")
  } else {
    NULL ## <- all fine, no message will be shown
  }
  .distributions3_internal$tinyplot_check <- tinyplot

  ## Setting additional defaults (if needed)
  .distributions3_set_internal(...)
}

.distributions3_get_internal <- function(x = NULL) {
  stopifnot("argument 'x' must be 'NULL' or a character of length 1L" =
            is.null(x) || (is.character(x) && length(x) == 1L && nchar(x) > 0L))

  ## If x is NULL, return the entire environment as list
  if (is.null(x)) return(as.list(.distributions3_internal))

  ## Else return the requested element
  opts <- as.list(.distributions3_internal)
  return(opts[[x]])
}

.distributions3_set_internal <- function(...) {
  ## Evaluate user input (args)
  dots <- list(...)

  ## No input arguments? Silently returning NULL
  if (length(dots) > 0L) {
    ## Else checking user arguments
    if (is.null(names(dots))) {
      stop("arguments must be named")
    } else if (any(names(dots) == "")) {
      warning("ignoring unnamed arguments")
      dots <- dots[names != ""]
    }

    ## Storing new arguments into the .distributions3_internal environment
    if(length(dots) > 0L) {
      for(i in names(dots)) {
        .distributions3_internal[[i]] <- dots[[i]]
      }
    }
  }

  ## Returning NULL
  invisible(NULL)
}

