
# Custom type for distribution plots.
# TODO: Originally written for managing pdf plots, thus the name.
#       Currently doing all plots (pdf, cdf, score, hessian) using
#       this type -> Consider renaming
type_pdf <- function(fg = TRUE, dodge = 0, fixed.dodge = TRUE,
                     clim = c(0.5, 2.5), xlevels = NULL, xord = NULL) {

  stopifnot(
    "argument 'fg' must be TRUE or FALSE" = isTRUE(fg) || isFALSE(fg)
  )

  ## Sub-types. Each has a data() step, which configures the tinyplot
  ## settings environment, and a draw() step, which tinyplot calls per group.
  t_cont  <- tinyplot::type_lines(dodge = dodge,
                                  xlevels = xlevels, xord = xord)

  t_disc  <- tinyplot::type_points(clim = clim, dodge = dodge,
                                   fixed.dodge = fixed.dodge,
                                   xlevels = xlevels, xord = xord)

  t_stems <- tinyplot::type_lines(type = "h", dodge = dodge,
                                  fixed.dodge = fixed.dodge,
                                  xlevels = xlevels, xord = xord)

  ## Mutable state set by data() and read by draw(). tinyplot calls data()
  ## once per plot, before any draw() call.
  state <- new.env(parent = emptyenv())
  state$draw <- if (fg) t_disc$draw else function(...) invisible(NULL)

  ## Determine the distribution type from the data frame passed to tinyplot()
  get_mode <- function(settings) {
    d <- settings$data
    if (!is.data.frame(d) || !("continuity" %in% names(d))) return("continuous")
    cont <- unique(as.character(d$continuity))
    if (length(cont) == 1L) cont else "mixed"
  }

  data <- function(settings, ...) {
    mode <- get_mode(settings)

    if (fg) {
      ## Foreground:
      ## - continuous -> lines
      ## - discrete (or mixed) -> points
      if (mode == "continuous") {
        settings$type <- "l"
        t_cont$data(settings, ...)
        state$draw    <- t_cont$draw
      } else {
        settings$type <- "p"
        t_disc$data(settings, ...)
        state$draw    <- t_disc$draw
      }
    } else {
      ## Background
      ## - continuous -> nothing
      ## - discrete (or mixed) -> stems (vertical lines)
      if (mode == "continuous") {
        state$draw <- function(...) invisible(NULL)
      } else {
        if (dodge > 0) {
            t_stems$data(settings, ...)
            state$draw <- function(...) {
                t_stems$draw(...)
            }
        } else {
            state$draw <- function(...) invisible(NULL)
        }
      }
    }

    invisible(NULL)
  }

  draw <- function(...) state$draw(...)

  out <- list(data = data, draw = draw, name = if (fg) "pdf_fg" else "pdf_bg")
  class(out) <- "tinyplot_type"
  return(out)
}
