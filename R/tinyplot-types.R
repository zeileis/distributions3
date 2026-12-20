
# Custom type for distribution plots.
# TODO: Originally written for managing pdf plots, thus the name.
#       Currently doing all plots (pdf, cdf, score, hessian) using
#       this type -> Consider renaming
#
# Continuous data: lines.
# Discrete data:   stems, drawn underneath, then points.
type_distribution <- function(dodge = 0, fixed.dodge = TRUE, auc = NULL, alpha = 0.2,
                     outside_col = "gray80", clim = c(0.5, 2.5), xlevels = NULL, xord = NULL) {

  stopifnot(
    "argument 'auc' must be NULL or a numeric vector of length 2" =
        is.null(auc) || (is.numeric(auc) && length(auc) == 2L && auc[1L] < auc[2L]),
    "first value in 'auc' must be smaller than the second" =
        is.null(auc) || (auc[1L] < auc[2L]),
    "argument 'alpha' must be a single numeric in [0, 1]" = 
        is.numeric(alpha) && length(alpha) == 1L && alpha >= 0 && alpha <= 1
  )

  ## Sub-types. Each has a data() step, which configures the tinyplot
  ## settings environment, and a draw() step, which tinyplot calls per group.
  t_cont  <- tinyplot::type_lines(dodge = dodge,
                                  xlevels = xlevels, xord = xord)

  t_disc  <- tinyplot::type_points(clim = clim, dodge = dodge,
                                   fixed.dodge = fixed.dodge,
                                   xlevels = xlevels, xord = xord)

  ## Stems use the already dodged coordinates of t_disc, so only t_disc$data()
  ## is run (it applies the dodging once).
  t_stems <- tinyplot::type_lines(type = "h")

  ## Fill area under the curve between auc[1] and auc[2]. tinyplot::type_area()
  ## cannot be used here: its $draw is NULL (tinyplot draws areas through its
  ## ribbon machinery, which switches the settings type to "ribbon"), so the
  ## fill is drawn directly with polygon() per group, underneath the line.
  ## The curve is interpolated at the bounds so the shading starts and ends
  ## exactly there.
  draw_area <- function(ix, iy, icol, ...) {
    if (is.null(auc)) return(invisible(NULL))

    ix <- ix[order(ix)]
    iy <- iy[order(ix)]

    lo <- max(auc[1L], min(ix))
    hi <- min(auc[2L], max(ix))
    if (!(hi > lo)) return(invisible(NULL))   ## no overlap with the data

    ## Else drawing the area under the curve
    xs <- c(lo, ix[ix > lo & ix < hi], hi)
    ys <- approx(ix, iy, xout = xs)$y
    polygon(c(xs, rev(xs)), c(ys, rep(0, length(ys))),
            col = adjustcolor(icol[1L], alpha.f = alpha), border = NA)
  }

  ## Discrete data with 'auc': stems and points with x in auc[1]..auc[2] keep
  ## the group colour, the rest are drawn in 'outside_col'. Colours are passed
  ## per point; stems use segments() because lines(type = "h") takes one colour.
  draw_discrete_auc <- function(ix, iy, icol, ilwd, ilty, ...) {
    ## ix is dodged; round() recovers the integer support (dodge < 0.5)
    x0     <- round(ix)
    in_rng <- x0 >= auc[1L] & x0 <= auc[2L]

    cols   <- ifelse(in_rng, rep_len(icol, length(ix)), outside_col)
    if (!isFALSE(dodge)) segments(x0 = ix, y0 = 0, x1 = ix, y1 = iy, col = cols, lty = ilty, lwd = ilwd)
    args <- c(list(ix = ix, iy = iy, icol = cols, ilwd = ilwd, ilty = ilty), list(...))
    do.call(t_disc$draw, args)
  }

  ## Mutable state set by data() and read by draw(). tinyplot calls data()
  ## once per plot, before any draw() call.
  state      <- new.env(parent = emptyenv())
  state$draw <- t_cont$draw

  ## Determine the distribution type from the data frame passed to tinyplot()
  get_mode <- function(settings) {
    d <- settings$data
    if (!is.data.frame(d) || !("continuity" %in% names(d))) return("continuous")
    cont <- levels(d$continuity)
    if (length(cont) == 1L) cont else "mixed"
  }

  data <- function(settings, ...) {
    mode <- get_mode(settings)

    if (mode == "continuous") {
      ## Continuous case
      settings$type <- "l"

      t_cont$data(settings, ...)

      state$draw <- function(...) {
        draw_area(...)
        t_cont$draw(...)
      }
    } else {
      ## Discrete case
      settings$type <- "p"
      t_disc$data(settings, ...)

      state$draw <- if (is.null(auc)) {
        function(...) {
          if (!isFALSE(dodge)) t_stems$draw(...)
          t_disc$draw(...)
        }
      } else {
        draw_discrete_auc
      }
    }

    invisible(NULL)
  }

  draw <- function(...) state$draw(...)

  out <- list(data = data, draw = draw, name = "distribution")
  class(out) <- "tinyplot_type"
  return(out)
}
