
## Keep only the rows 'idx' of the per-point arguments; vectors of length 1
## (e.g. a single colour or line width) are left unchanged.
## Used for both, plot = "tinyplot" and plot = "base"
type_distribution_subset_args <- function(args, idx) {
    lapply(args, function(a) if (length(a) > 1L) a[idx] else a)
}

## Lines through the continuous points, ordered by x.
## Used for both, plot = "tinyplot" and plot = "base"
## 'iid' is the original distribution id per row (NULL = one distribution).
## With a continuous colour scale tinyplot hands us all rows at once, so the
## rows are split per distribution here before drawing each line.
type_distribution_draw_continuous <- function(ix, iy, icol, ilty, ilwd, iid = NULL, ...) {
    groups <- if (is.null(iid)) list(seq_along(ix)) else split(seq_along(ix), iid, drop = TRUE)
    for (k in groups) {
        o <- k[order(ix[k])]
        lines(ix[o], iy[o],
              col = if (length(icol) > 1L) icol[o] else icol,
              lty = ilty, lwd = ilwd)
    }
}

## Stems from 0 up to each point, then the points on top.
## Used for both, plot = "tinyplot" and plot = "base"
type_distribution_draw_discrete <- function(ix, iy, icol, ilty, ilwd, ipch, icex, dtype, dodge = NULL, auc = NULL, bgcol = "gray70", ...) {

    if (is.null(auc)) {
        jcol <- icol
    } else {
        ## Round to remove the dodging
        jcol <- rep_len(icol, length(ix))
        jcol[round(ix) < auc[1L] | round(ix) > auc[2L]] <- bgcol
    }

    if (!isFALSE(dodge)) segments(ix, 0, ix, iy, col = jcol, lty = ilty, lwd = ilwd)
    points(ix, iy, col = jcol, pch = ipch, cex = icex)
}

## Fill area under the curve between auc[1] and auc[2]. tinyplot::type_area()
## cannot be used here: its $draw is NULL (tinyplot draws areas through its
## ribbon machinery, which switches the settings type to "ribbon"), so the
## fill is drawn directly with polygon() per group, underneath the line.
## The curve is interpolated at the bounds so the shading starts and ends
## exactly there.
## Used for both, plot = "tinyplot" and plot = "base"
type_distribution_draw_area <- function(ix, iy, icol, auc, alpha, ...) {
    if (is.null(auc)) return(invisible(NULL))
    if (length(ix) == 1L) return(invisible(NULL))

    ix <- ix[order(ix)]
    iy <- iy[order(ix)]

    lo <- max(auc[1L], min(ix))
    hi <- min(auc[2L], max(ix))
    if (!(hi > lo)) return(invisible(NULL))   ## no overlap with the data

    ## Else drawing the area under the curve
    xs <- c(lo, ix[ix > lo & ix < hi], hi)
    ys <- approx(ix, iy, xout = xs)$y
    polygon(c(xs, rev(xs)), c(ys, rep(0, length(ys))),
            col = adjustcolor(icol, alpha.f = alpha), border = NA)
}

## Calculate vector which will contain 'discrete' for all observations
## for which we need the discrete type plot, and continuous otherwise.
type_distribution_dtype <- function(d, x) {
    cont <- is_continuous(d)
    disc <- is_discrete(d)

    dtype <- rep(NA_character_, length(d))
    dtype[cont  & !disc] <- "continuous"
    dtype[!cont & disc ] <- "discrete"
    dtype[!cont & !disc] <- "mixed"

    ## For those mixed: Let's check if 'x' falls on support.
    if (length(idx <- which(dtype == "mixed")) > 0L) {
        sup <- support(d[idx])

        dtype[idx[x[idx] == sup[, "min"]]] <- "discrete"
        dtype[idx[x[idx] == sup[, "max"]]] <- "discrete"
        dtype[dtype == "mixed"]      <- "continuous"
    }

    return(dtype)
}

# Custom tinytest type allowing to draw
# continuous, discrete, and mixed distributions.
#' @importFrom utils getFromNamespace
type_distribution <- function(dcol = "distribution", dodge = 0.5, fixed.dodge = FALSE,
                              auc = NULL, alpha = 0.2, bgcol = "gray70") {

    dodge <- if (is.logical(dodge)) dodge[1L] else as.numeric(dodge)[1L]
    stopifnot(
      "argument 'auc' must be NULL or a numeric vector of length 2" =
          is.null(auc) || (is.numeric(auc) && length(auc) == 2L && auc[1L] < auc[2L]),
      "first value in 'auc' must be smaller than the second" =
          is.null(auc) || (auc[1L] < auc[2L]),
      "argument 'alpha' must be a single numeric in [0, 1]" = 
          is.numeric(alpha) && length(alpha) == 1L && alpha >= 0 && alpha <= 1,
      "argument 'dodge' must be TRUE, FALSE, or single numeric in [0, Inf)" =
          isTRUE(dodge) || isFALSE(dodge) || (length(dodge) == 1L && dodge >= 0)
    )

    state <- new.env(parent = emptyenv())
    state$dodge <- dodge
    state$auc   <- auc
    state$alpha <- alpha
    state$bgcol <- bgcol

    # Data processing
    data <- function(settings, ...) {
        full <- settings$data
        if (!is.data.frame(full) || !dcol %in% names(full))
          stop("type_my_custom_type() needs `data = ` containing the column '", dcol, "'")

        ## For each data point calculate if discrete or continuous.
        ## Setting `dist_type` factor variable. The original 'id' is stored
        ## alongside, so draw() can split the rows per distribution (also when
        ## faceted, since the column travels with the datapoints).
        dtype <- type_distribution_dtype(full[[dcol]], full$x)
        id    <- if ("id" %in% names(full)) full$id else rep(1L, nrow(full))
        settings$datapoints <- cbind(settings$datapoints,
                                     data.frame(dtype = factor(dtype), id = id))

        if (length(idx <- which(dtype == "discrete")) > 0L) {
            FUN <- getFromNamespace("dodge_positions", "tinyplot")
            dp_dodged <- FUN(settings$datapoints,
                             dodge = dodge, fixed.dodge = fixed.dodge, settings = settings)
            settings$datapoints[idx, ] <- dp_dodged[idx, ]
        }

        ## tinyplot picks the defaults for lty/lwd/pch (and drops them!) based on
        ## settings$type. A type that only draws points gets lty = NULL, a lines
        ## type gets pch = NULL. Type "o" (lines AND points) keeps all three, and
        ## user arguments (lty = 2, lwd = 3, pch = 17) arrive in draw() as ilty,
        ## ilwd, ipch. Defaults are only set if the user did not specify them.
        settings$type <- "o"
        if (is.null(settings$lty)) settings$lty <- 1
        if (is.null(settings$lwd)) settings$lwd <- 2
        if (is.null(settings$lty)) settings$pch <- 19
        invisible(NULL)
    }

    ## Draws one group (one by-level within one facet). Rows are split by 'dtype'
    ## and each part is handed to the matching drawing function. 'mixed' rows
    ## are drawn by both.
    draw <- function(ix, iy, icol, ilty, ilwd, ipch, icex, iby, data_facet, ...) {
        dtype <- data_facet[[iby]]$dtype
        iid   <- data_facet[[iby]]$id
        args  <- list(ix = ix, iy = iy, icol = icol, ilty = ilty,
                      ilwd = ilwd, ipch = ipch, icex = icex, dtype = dtype)

        idx_cont <- which(dtype == "continuous")
        idx_disc <- which(dtype == "discrete")

        ## Continuous: one group per distribution within this panel. Areas are
        ## drawn first so that the lines sit on top of all of them.
        cont_groups <- if (length(idx_cont) > 0L && !is.null(iid)) {
            split(idx_cont, iid[idx_cont], drop = TRUE)
        } else if (length(idx_cont) > 0L) {
            list(idx_cont)
        } else {
            list()
        }

        ## AUC coloring for both discrete and continuous
        for (k in cont_groups) {
            ax <- c(type_distribution_subset_args(args, k),
                    list(auc = state$auc, alpha = state$alpha))
            do.call(type_distribution_draw_area, ax)

            ax <- type_distribution_subset_args(args, k)
            do.call(type_distribution_draw_continuous, ax)
        }


        ## Discrete: one group per distribution within this panel
        if (length(idx_disc) > 0L) {
            ax <- c(type_distribution_subset_args(args, idx_disc),
                    list(auc = state$auc, bgcol = state$bgcol, dodge = state$dodge))
            do.call(type_distribution_draw_discrete, ax)
        }
    }

    out <- list(data = data, draw = draw, name = "my_custom_type")
    class(out) <- "tinyplot_type"
    out
}

