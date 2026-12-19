
### Custom type for plotting the PDF of distribution objects.
### Can handle continuous and discrete distributions.
###
### Intended use as a two-layer plot (the 'draw' argument is evaluated
### after the first layer is drawn, and tinyplot_add() replays that call):
###
###   tinyplot(pdf ~ x, data = d, type = type_pdf(fg = TRUE),
###            draw = tinyplot_add(type = type_pdf(fg = FALSE, h = c(0, 1))))
###
### - fg = TRUE:  foreground. Lines for continuous, points for discrete.
### - fg = FALSE: background. Horizontal reference lines at 'h' for
###               continuous, stems for discrete.
###
### The distribution type is read from the 'continuity' column of the
### data frame supplied to tinyplot(). If there is no such column the
### type is assumed to be continuous.

type_pdf <- function(fg = TRUE, dodge = 0, fixed.dodge = TRUE,
                     clim = c(0.5, 2.5), xlevels = NULL, xord = NULL,
                     ref = NULL, ref_col = "gray50", ref_lwd = 2, ref_lty = 3) {

  stopifnot(
    "argument 'fg' must be TRUE or FALSE" =
        isTRUE(fg) || isFALSE(fg),
    "argument 'ref' must NULL or numeric vector length > 0L with finite values" =
        is.null(ref) || (is.numeric(ref) && length(ref) > 0L && all(is.finite(ref)))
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

  ## Horizontal reference lines (only drawn if 'h' is supplied).
  ## Not built with tinyplot::type_hline(), which requires a numeric 'h'.
  draw_reflines <- function(...) {
    if (!is.null(ref)) {
        abline(h = ref, col = ref_col, lwd = ref_lwd, lty = ref_lty)
    }
  }

  ## Mutable state set by data() and read by draw(). tinyplot calls data()
  ## once per plot, before any draw() call.
  state <- new.env(parent = emptyenv())
  state$draw <- if (fg) t_disc$draw else draw_reflines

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
      ## - continuous -> reference lines (hlines)
      ## - discrete (or mixed) -> stems (vertical lines) and reference lines (hlines)
      if (mode == "continuous") {
        state$draw <- function(...) draw_reflines(...)
      } else {
        t_stems$data(settings, ...)
        state$draw <- function(...) {
            draw_reflines(...)
            t_stems$draw(...)
        }
      }
    }

    invisible(NULL)
  }

  draw <- function(...) state$draw(...)

  out <- list(data = data, draw = draw, name = if (fg) "p" else "l")
  class(out) <- "tinyplot_type"
  return(out)
}
