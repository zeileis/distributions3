
#' Plot Method for Distribution Objects
#'
#' Plots the probability density function (pdf), cumulative distribution function
#' (cdf), score, or hessian of one or more distributions. Continuous, discrete, and
#' mixed distributions are supported. Plotting uses tinyplot if installed, otherwise
#' base graphics.
#'
#' @param x object of class `distribution`.
#' @param which one of `"pdf"` (default), `"cdf"`, `"score"`, `"hessian"`, or `"moments"`.
#' @param xlim,ylim numeric vectors of length two with the limits of the x-axis and
#'        the y-axis. Both default to `NULL` and are chosen automatically. `xlim` also
#'        defines the range of support points at which the distributions are evaluated
#'        (see `plim`).
#' @param plim numeric vector of probabilities of length two, defaulting to
#'        `[0.001, 0.999]`, used to calculate the support points along the x-axis.
#'        Overwritten by `xlim` if specified.
#' @param xlab a title for the x-axis. If `NULL` (default) no axis title is drawn.
#' @param ylab a title for the y-axis. If `NULL` (default) a title is drawn based on
#'        `which`. For score and hessian the parameter name is added, e.g., `"score (mu)"`.
#' @param main `NULL` or character, overall title for the plot. If `NULL` (default) the
#'        distribution(s) are used as title.
#' @param lwd numeric, default line width.
#' @param col `NULL` or a vector of colors used for the distributions, recycled if needed.
#'        If `NULL` (default), a qualitative palette is used. With more than `nmax`
#'        distributions a continuous color scale is used instead (see Details).
#' @param legend logical, single character, or list. Allows for the following options:
#'        - NULL (default): Draws a legend if `x` contains more than one distribution, else set `FALSE`.
#'        - TRUE: Enforces drawing a legend.
#'        - FALSE, disables the legend.
#'        - Convenience string to position the legend. If base plotting is used this is one of
#'          `"left"`, `"right"`, `"topleft"`, `"bottomright"` etc. If tinyplot is used for plotting,
#'          any convenience string can be used (such as `"bottom!"`, `"right"`, etc., see tinyplot
#'          help page for more information).
#'        - A named list controlling position and title, where `x` defines the positioning,
#'          `title` overwrites the default title. E.g., `list(x = "bottom", title = "distribution")`
#'          or `list(x = "left", title = NA)` to suppress the legend title.
#'        With more than `nmax` distributions and `col = NULL`, the legend is replaced by a
#'        continuous color scale titled `"index"` (a color bar drawn in the right margin for
#'        base graphics). `FALSE` disables the legend and the color bar.
#' @param ref logical or list. Should horizontal reference lines be drawn? The following options are available:
#'        - TRUE (default): Draw reference lines when plotting pdf or cdf.
#'        - FALSE (or NULL): Do not draw reference lines.
#'        - A named list containing `col`, `lwd`, and/or `lty` to specify color, line width, and/or line type
#'          for the reference lines. Extra elements will be ignored, unspecified elements set to default.
#' @param auc `NULL` or numeric. Used to colorize sections (i.e., 'area under
#'        the curve'). A single numeric defines the limit of the area (see `lower.tail`),
#'        a vector of length two specifies the lower and upper limit of the area. For
#'        continuous distributions this is only used when the pdf or cdf is plotted. For
#'        discrete distributions, stems outside the area are drawn in gray.
#' @param lower.tail logical, defaults to `TRUE`. Used only if `auc` is numeric of length 1:
#'        `TRUE` colors the lower tail `(-Inf, auc]`, `FALSE` colors the upper tail `[auc, Inf)`.
#' @param alpha numeric value in `[0, 1]` used when coloring area under the curve (see `auc`).
#' @param plot if `TRUE` (default) the results are plotted using tinyplot (if installed)
#'        or R base graphics. When set `FALSE` no plot is created, but the data set
#'        used for plotting is returned. Can be set to `"base"` or `"tinyplot"` to
#'        force using base graphics or tinyplot.
#' @param dodge logical or single numeric value in `[0, 1)`. Horizontally offsets the stems
#'        of discrete distributions so they do not overlap. Dodging is only
#'        applied when between two and `nmax` distributions are plotted. `TRUE`
#'        (default) uses the default width of the engine, a numeric value sets
#'        the width. `FALSE` turns of dodging and disables drawing of stems.
#' @param theme `NULL` or tinyplot theme (tinyplot only).
#' @param facet `NULL` or custom faceting argument (tinyplot only). For score and hessian
#'        the default is to facet by parameter. See 'Details' for more information.
#' @param facet.args `NULL` or list forwarded to tinyplot (tinyplot only). Defaults to
#'        `list(free = TRUE)`; free scales are switched off if `ylim` is specified.
#' @param length.out positive integer, number of support points along the x-axis used for
#'        continuous and mixed distributions, defaults to 201L. Discrete distributions are
#'        evaluated at all integers in the plotting range.
#' @param class `NULL` (default) or one of `"data.frame"` or `"tibble"` (see Return section).
#'        If `NULL` it is set to `"tibble"` if the tibble package is loaded, else `"data.frame"`.
#' @param type `NULL` or custom tinyplot type used for drawing (see `?tinyplot`). Typically
#'        not specified by the user. Ignored by base graphics.
#' @param ... additional arguments forwarded to the plotting engine. Options include
#'        `nmax` (default `10L`), the number of distributions above which a continuous
#'        color scale is used (see Details), as well as `lty`, `pch`, `cex`, and further
#'        tinyplot arguments.
#'
#' @return Invisibly returns an object of class `distribution_plot` which is a
#' data frame (or tibble data frame) with a series of additional attributes
#' used for plotting. If `plot = FALSE` the object is returned explicitly.
#' Can be useful to fine-tune the plot or create a custom plot. The object
#' returned includes the following variables:
#'
#' **For cdf, pdf, score and hessian**
#'
#'  - distribution: object of class `distribution`.
#'  - x: support points along the x-axis the plots are based on.
#'  - id: factor, a unique ID for each distribution.
#'  - label: character, label used for plotting the legend, not necessarily unique
#'    between different distributions in case the parameters are identical/equal.
#'  - pdf, cdf, score, or hessian depending on argument `which`. In case
#'    which is `"score"` or `"hessian"` an extra variable parameter is returned.
#'
#' **For moments**
#'
#'  - distribution: object of class `distribution`.
#'  - moment/type: numeric value and 'type' of moment (mean, variance, ...).
#'  - x/parameter: value and type of the distribution for which the moment is calculated.
#'  - id: factor, a unique ID for each distribution.
#'  - label: character, label used for plotting the legend, not necessarily unique
#'    between different distributions in case the parameters are identical/equal.
#'
#' @details
#'
#' **Engines.** By default the plot is drawn with tinyplot if it is installed, otherwise
#' with base graphics. Use `plot = "base"` or `plot = "tinyplot"` to choose explicitly.
#' The tinyplot-only arguments (`theme`, `facet`, `facet.args`) are not supported by
#' base graphics and produce a warning there.
#'
#' **Support points.** Continuous and mixed distributions are evaluated at `length.out`
#' points within `xlim` or, if `NULL`, within the `plim` quantiles. Finite boundaries of
#' the support are added so that discontinuities are drawn exactly.
#'
#' **Distribution types.** Continuous distributions are drawn as lines and discrete
#' distributions as stems with points. For mixed distributions, points at the boundaries
#' of the support (where the point masses are) are drawn as stems and the remaining part
#' as a line.
#'
#' **Many distributions.** With more than `nmax` distributions (default 10), plotting
#' switches to a continuous color scale indexed by the position of each distribution in
#' `x` (index), instead of one legend entry per distribution. Dodging is then
#' switched off.
#'
#' **Score and hessian.** One plot is drawn per parameter. With tinyplot these are facets;
#' base graphics draws them one after another, so use `par(mfrow = ...)` to show them side
#' by side.
#'
#' **Area under the curve.** See `auc` and `lower.tail`. `alpha` sets the transparency of
#' the shaded area.
#'
#' **Facet.** When using the tinyplot engine, no faceting is used by default
#' except when score or hessian is plotted. In this case, `facet = ~ parameter`
#' is used. User-specified faceting is allowed, but not all is standard behaviour,
#' as explained below. For more details about the variables see also the 'Return' section.
#'
#' - Facet by id: Each distribution is given a unique `id`. This is the
#'   main variable used for faceting. However, the plots will not show the
#'   id, but the corresponding `label`. This is necessary in case two
#'   distributions are identical or nearly equal, resulting in identical labels.
#'
#'   Classical use cases for pdf/cdf:
#'   - `plot(Normal(1:3, 3:1), plot = "tinyplot", facet = ~ id)`
#'   - `plot(Normal(1:3, 3:1), plot = "tinyplot", facet = 1 ~ id)`
#'   - `plot(Normal(1:3, 3:1), plot = "tinyplot", facet = id ~ 1)`
#'
#'   To visualize if/which distributions are identical/nearly equal:
#'   - `plot(Normal(c(1, 1:3), c(3, 3:1)), plot = "tinyplot", facet = label ~ id)`
#'   - `plot(Normal(c(1, 1:3), c(3, 3:1)), plot = "tinyplot", facet = id ~ label)`
#'
#' - Facet by parameter: When plotting score or hessian, `facet = ~ parameter`
#'   is used by default. For custom faceting, it is highly recommended to include
#'   it as well to get useful results. Using `1 ~ parameter` or `parameter ~ 1`
#'   allows to get single-column/single-row faceting.
#'
#'   - `plot(Normal(1:3, 3:1), plot = "tinyplot", which = "score", facet = 1 ~ parameter)`
#'   - `plot(Normal(1:3, 3:1), plot = "tinyplot", which = "score", facet = parameter ~ 1)`
#'   - `plot(Normal(1:3, 3:1), plot = "tinyplot", which = "score", facet = id ~ parameter)`
#'   - `plot(Normal(1:3, 3:1), plot = "tinyplot", which = "hessian", facet = parameter ~ id)`
#'
#' @examples
#' ## Single Normal distribution
#' X <- Normal()
#'
#' ## pdf, cdf, score, and hessian
#' plot(X)
#' plot(X, which = "cdf", auc = 1)
#' plot(X, which = "score", col = 2)
#' plot(X, which = "hessian", ylim = c(-28, 6))
#'
#' ## Suppress plotting, returns the data set used for plotting
#' d <- plot(X, plot = FALSE)
#' print(d)
#'
#' ## Set of five Normal distributions
#' X <- Normal(1:5, 5:1 / 2.5)
#'
#' plot(X, which = "cdf", auc = c(2, 3), plot = "base")
#'
#' ## Note that 'theme', 'facet', and facet.args need tinyplot
#' if (requireNamespace("tinyplot", quietly = TRUE)) {
#'   plot(X, theme = "clean2", facet = id ~ 1)
#'   plot(X, theme = "clean2", which = "score")
#'   plot(X, theme = "clean2", which = "hessian",
#'        facet.args = list(free = FALSE))
#'
#'   ## Custom faceting
#'   plot(X, theme = "clean2", which = "cdf", facet = label ~ 1,
#'        legend = FALSE, auc = c(2, 3))
#'   plot(X, theme = "clean2", which = "hessian",
#'        facet = id ~ parameter, facet.args = list(free = FALSE))
#' }
#'
#' ## Many distributions: continuous color scale instead of a legend
#' plot(Normal(1:30), nmax = 10, plot = "base")
#'
#' ## Poisson distribution
#' X <- Poisson(1:5)
#' plot(X)
#' plot(X, which = "hessian")
#'
#' @seealso [geom_auc()] for area under the curve plots with `ggplot2`.
#'
#' @export
plot.distribution <- function(x, which = c("pdf", "cdf", "score", "hessian", "moments"),
                              xlim   = NULL, ylim = NULL, plim = c(0.001, 0.999),
                              xlab   = NULL, ylab = NULL, main = NULL,
                              lwd = 2, col = NULL,
                              legend = NULL, ref = TRUE,
                              auc = NULL, lower.tail = TRUE, alpha = 0.2,
                              plot = TRUE, dodge = TRUE,
                              theme = NULL, facet = NULL, facet.args = NULL,
                              length.out = 201L, class = NULL, type = NULL, ...) {

    ## Evaluate which engine to use for plotting
    plot <- if (is.character(plot)) match.arg(tolower(plot), c("base", "tinyplot")) else as.logical(plot[1L])

    ## Input/sanity checks
    which      <- match.arg(which)
    lower.tail <- as.logical(lower.tail)[1L]
    dodge      <- if (is.numeric(dodge)) dodge[1L] else as.logical(dodge)[1L]
    length.out <- as.integer(length.out)[1L]
    plim       <- sort(as.numeric(plim)[1:2])
    if (!is.null(auc)) as.numeric(auc)

    ## Should a tibble data frame be returned (if returned) or data frame?
    class <- if (is.null(class)) {
        if ("tibble" %in% .packages()) "tibble" else "data.frame"
    } else {
        match.arg(tolower(class), c("data.frame", "tibble"))
    }

    stopifnot(
        "argument 'plot' must evaluate to TRUE, FALSE, \"base\" or \"tinyplot\"" =
            isTRUE(plot) || isFALSE(plot) || plot %in% c("base", "tinyplot"),
        "argument 'facet.args' must be NULL or list" = is.null(facet.args) || is.list(facet.args),
        "argument 'dodge' must evaluate to TRUE, FALSE, or single numeric" =
            isTRUE(dodge) || isFALSE(dodge) || (is.numeric(dodge) && length(dodge) == 1L),
        "argument 'dodge', when set to numeric, must be in [0, 1)" =
            is.logical(dodge) || (dodge >= 0 && dodge < 1),
        "argument 'ref' must be TRUE, FALSE, or named list" =
            isTRUE(ref) || isFALSE(ref) || is.null(ref) || (is.list(ref) && !is.null(names(ref))),
        "argument 'auc' must be NULL or numeric vector of length 1 or 2" =
            is.null(auc) || (is.numeric(auc) && length(auc) %in% 1:2),
        "argument 'legend' must be NULL, TRUE or FALSE, character, or named list" =
            is.null(legend) || isTRUE(legend) || isFALSE(legend) || is.character(legend) || (is.list(legend) && !is.null(names(legend))),
        "argument 'lower.tail' must evaluate to TRUE or FALSE" = isTRUE(lower.tail) || isFALSE(lower.tail),
        "argument 'alpha' must be a single numeric in range [0, 1]" =
            is.numeric(alpha) && alpha >= 0 && alpha <= 1,
        "argument 'length.out' must be a single positive numeric" =
            is.numeric(length.out) && length(length.out) == 1L && length.out > 0,
        "argument 'plim' must evaluate to numeric of length 2 with values in (0, 1)" =
            is.numeric(plim) && length(plim) == 2L && all(plim > 0 & plim < 1)
    )

    ## TODO: Either drop the 'moments' plot or adjust, extend, and implement
    if (plot == "base" && which == "moments")
        stop("TODO: For testing currently only implemented with tinyplot")

    ## Setting up list for reference line
    ref <- plot_arg2namedlist(ref, list(col = "gray50", lwd = 1.5, lty = 1))

    ## Undocumented feature, evaluate user argument and extend if required
    ## Disabled if type is not NULL
    num_approx <- if (is.null(type)) {
        plot_arg2namedlist(list(...)$num_approx,
                list(col = "gray50", pch = 1, cex = NULL, lwd = 2, lty = 3,
                     deriv.method = if (requireNamespace("numDeriv", quietly = TRUE)) "grad" else "numDeriv"))
    } else { FALSE }

    ## If plot is not FALSE, automatically detect which 'engine' to use
    ## if plot equals FALSE, or ensure 'tinyplot' is installed if plot = "tinyplot"
    if (!isFALSE(plot) && !plot == "base") {
        plot <- if (!requireNamespace("tinyplot", quietly = TRUE)) {
            if (plot == "tinyplot") stop("tinyplot is not installed"); "base"
        } else { "tinyplot" }
    }

    ## Plot title
    if (is.null(main) && length(x) == 1L) {
        main <- format(x)
    } else if (is.null(main)) {
        main <- sprintf("%s(%s)", gsub("\\(.*?\\)", "", format(x[1L]), perl = TRUE),
                        paste(names(as.list(x)), collapse = ", "))
    }

    ## Distribution type
    dist_type <- if(all(is_discrete(x)) && !any(is_continuous(x))) {
        "discrete"
    } else if (all(is_continuous(x)) && !any(is_discrete(x))) {
        "continuous"
    } else {
        "mixed"
    }

    ## Completing and checking 'auc'. In case of continuous distributions
    ## auc is set to NULL if which is not pdf or cdf.
    if (dist_type == "continuous" && !grepl("^(cdf|pdf)$", which)) auc <- NULL
    if (is.numeric(auc) && length(auc) == 1L) { auc <- if (lower.tail) c(-Inf, auc) else c(auc, Inf) }
    if (is.numeric(auc) && diff(auc) <= 0) stop("argument 'auc' misspecified, results in difference of <= 0")

    ## Calculating support points. If `xlim = NULL` use find_xlim() to detect the limits
    if (which != "moments") {
        at_lim <- if (is.null(xlim)) find_xlim(x, plim) else xlim
        at <- if (dist_type == "discrete") {
            seq.int(floor(at_lim[1]), ceiling(at_lim[2]), by = 1L)
        } else {
            seq(at_lim[1], at_lim[2], length.out = length.out)
        }

        ## If we have finite support of any of the distributions within the range of 'at'
        ## we add them.
        s  <- unique(as.vector(support(x)))
        at <- sort(c(at, s[is.finite(s) & s >= min(at) & s <= max(at)]))
    } else {
        at <- NULL # For which == 'moments'
    }

    ## Preparing data (long format)
    data <- if (which %in% c("pdf", "cdf")) {
        prepare_plot_cdfpdf(x, at = at, which = which, num_approx = num_approx)
    } else if (which %in% c("score", "hessian")) {
        prepare_plot_scorehessian(x, at = at, which = which, num_approx = num_approx)
    } else if (which == "moments") {
        prepare_plot_moments(x, num_approx = num_approx)
    } else {
        stop("TODO: not yet implemented (which =", which, ")")
    }

    ## If suggested package 'tibble' is installed, convert to tibble df
    if (class == "tibble") data <- tibble::as_tibble(data)

    ## Axis labels
    if (is.null(xlab)) xlab <- NA
    if (is.null(ylab)) ylab <- which

    ## Setting up ylim. For CDF we, by default, go for [0, 1] if specified
    ## otherwise and the cdf() returned no values outside [0, 1]. For pdf
    ## we put the lower limit to 0 (or the minimum of what pdf() returned)
    if (is.null(ylim)) {
        ylim <- if (which == "pdf") {
            tmp <- as.vector(data[, grep(which, names(data))])
            if (any(is.infinite(tmp))) warning("numeric infinite values created, will be ignored for plotting")
            tmp <- tmp[is.finite(tmp)]
            c(min(0, min(tmp, na.rm = TRUE)), max(tmp, na.rm = TRUE))
        } else if (which == "cdf") {
            c(min(0, min(data[, grep(which, names(data), value = TRUE)], na.rm = TRUE)),
              max(1, max(data[, grep(which, names(data), value = TRUE)], na.rm = TRUE)))
        } else {
            NULL
        }
    }

    ## Setting up the legend object

    ## If legend is null (default): Set FALSE if length(x) == 1, else TRUE
    if (is.null(legend)) legend <- length(x) > 1L
    ## FALSE:     keep FALSE, no legend will be drawn
    ## TRUE:      create list(x=, labeller=, title=) for default legend
    ## character: create list(x=legend, labeller=, title=)
    ## list:      keep user list but extend with x, labeller, and title if missing

    ## (1) Legend position
    lpos <- if (is.character(legend)) {
        legend[1L]
    } else {
        ## Note: "!" is kept for plot.distribution_plot but removed when doing base plot
        if (plot == "tinyplot") "right!" else { if (which == "cdf") "topleft!" else "topright!" }
    }
    ## (2) Setting up named list
    legend <- if (isTRUE(legend)) list(x = lpos) else legend

    ## (3) Legend labeller
    labtitle <- paste(names(as.list(x)), collapse = ", ") # default title

    ## (4) Extending the named list. Ensure we have x=, title=, and labeller=
    legend   <- plot_arg2namedlist(legend, list(x = lpos, title = labtitle, labeller = NULL))

    ## Setting up shared/common plotting arguments
    args <- list(xlim    = xlim,    ylim       = ylim,
                 xlab    = xlab,    ylab       = ylab,
                 main    = main,    col        = col,
                 type    = type,    dodge      = dodge,
                 lwd     = lwd,     legend     = legend,
                 auc     = auc,     alpha      = alpha,
                 ref     = ref,     num_approx = num_approx,
                 facet   = facet,   facet.args = facet.args,
                 theme   = theme)

    ## Setting up return object 
    attr(data, "plotargs")  <- args
    attr(data, "which")     <- which
    attr(data, "nx")        <- length(at)
    attr(data, "nd")        <- length(x)
    attr(data, "params")    <- names(as.list(x))
    attr(data, "dist_type") <- dist_type
    class(data) <- c("distribution_plot", class(data))

    ## Calling functions creating the plots
    if (!isFALSE(plot)) {
        ## Reducing '...' to elements we do not have in 'args'.
        ## Required for proper handling of undocumented features (num_approx).
        dotargs  <- list(...)[!names(list(...)) %in% names(args)]
        callargs <- if (length(dotargs) == 0) list(x = data, plot = plot) else c(list(x = data, plot = plot), dotargs)

        ## Finally calling the plot method
        do.call(plot.distribution_plot, callargs)
    }

    invisible(data)
}

# ---- @param n positive integer, number of observations to be plotted by default.
#' @export
print.distribution_plot <- function(x, n = 6L, ...) {
    cat("Distribution plot object\n")
    cat("- Main:  ", attr(x, "plotargs")$main, "\n")
    cat("- Which: ", attr(x, "which"), "\n")
    cat("- Distribution type: ", attr(x, "dist_type"), "\n")
    cat("- Number of distributions: ", attr(x, "nd"), "\n")
    cat("- Number of support points (x): ", attr(x, "nx"), "\n")

    if ("tbl_df" %in% class(x)) {
        print(tibble::as_tibble(x), n = n)
    } else {
        print(head(as.data.frame(x), n = n))
    }
}

#' @export
plot.distribution_plot <- function(x, plot = TRUE, ...) {
    plot  <- if (is.character(plot)) match.arg(tolower(plot), c("base", "tinyplot")) else as.logical(plot[1L])
    stopifnot(
        "argument 'plot' must evaluate to TRUE, \"base\" or \"tinyplot\"" =
            isTRUE(plot) || plot %in% c("base", "tinyplot")
    )

    ## Check if tinyplot is installed
    isinstalled <- requireNamespace("tinyplot", quietly = TRUE)

    if (plot == "base" || (isTRUE(plot) && !isinstalled)) {
        FUN <- plot_distribution_base
    } else {
        if (!isinstalled) stop("tinyplot is not installed")
        FUN <- plot_distribution_tinyplot
    }

    ## Combining plot arguments and user arguments (overwrite plotargs)
    plotargs <- attr(x, "plotargs")
    uargs    <- list(...)

    ## Warn if no data in user specified ylim/ylim
    warn <- c()
    if (!is.null(uargs$xlim)) {
        uargs$xlim <- sort(as.numeric(uargs$xlim))
        stopifnot("'xlim' must evaluate to a numeric vector of length 2" = is.numeric(uargs$xlim) && length(uargs$xlim) == 2)
        d_xlim <- range(x$x, na.rm = TRUE)
        if (uargs$xlim[2L] < d_xlim[1L] || uargs$xlim[1L] > d_xlim[2L]) warn <- c(warn, "xlim")
    }
    if (!is.null(uargs$ylim)) {
        uargs$ylim <- sort(as.numeric(uargs$ylim))
        stopifnot("'ylim' must evaluate to a numeric vector of length 2" = is.numeric(uargs$ylim) && length(uargs$ylim) == 2)
        d_ylim <- range(x[, grep(attr(x, "which"), names(x))], na.rm = TRUE)
        if (uargs$ylim[2L] < d_ylim[1L] || uargs$ylim[1L] > d_ylim[2L]) warn <- c(warn, "ylim")
    }
    if (length(warn) > 0) warning("No data in the plotting area specified by ", paste(warn, collapse = "/"))

    ## Adding user arguments to 'plotargs'
    for (n in names(uargs)) plotargs[[n]] <- uargs[[n]]

    ## Completing auc if specified
    if (!is.null(plotargs$auc) && length(plotargs$auc) == 1L) {
        plotargs$auc <- if (isFALSE(plotargs$lower.tail)) c(plotargs$auc, Inf) else c(-Inf, plotargs$auc)
    }

    invisible(do.call(FUN, c(list(data = x), plotargs)))
}

#' @export
as.data.frame.distribution_plot <- function(x, ...) {
    ## Removing plot arguments attribute and additional class
    keep <- attributes(x)[c('names', 'row.names', 'class')]
    attributes(x) <- keep
    class(x) <- setdiff(class(x), "distribution_plot")
    return(x)
}

#' @exportS3Method tinyplot::tinyplot distribution
tinyplot.distribution <- function(x, plot = TRUE, ...) {
    plt <- if (isTRUE(plot)) "tinyplot" else plot
    return(plot(x, plot = plt, ...))
}


## Helper function to turn user argment into list and expand with defaults
plot_arg2namedlist <- function(x, defaults) {
    if (isFALSE(x) || is.null(x)) return(FALSE)
    x <- x[!is.null(names(x))]
    if (isTRUE(x)) defaults else c(x, as.list(defaults[!names(defaults) %in% names(x)]))
}

## Helper function for tinyplot based graphics
#' @importFrom graphics abline
plot_distribution_tinyplot <- function(data,
                                       xlim = NULL, ylim = NULL,
                                       xlab = NA, ylab = NA, main = NULL,
                                       lwd  = NULL, lty = 1, pch = 19, type = NULL, draw = NULL, dodge = 0.2,
                                       ref        = FALSE, # expected to be FALSE list(col=, lwd=, lty=)
                                       num_approx = FALSE, # expected to be FALSE or list(col=, pch=, cex=, lwd=, lty=, deriv.method=)
                                       legend     = FALSE, # expected to be FALSE or a list(x=, labeller=, title=, ...)
                                       nmax = 10L, auc = NULL, alpha = 0.2,
                                       facet = NULL, facet.args = NULL, theme = NULL, ...) {

    ## Extracting attributes for handling the plot
    which     <- attr(data, "which") ## Main variable (i.e., 'which')
    nd        <- attr(data, "nd")     # Number of distributions
    nx        <- attr(data, "nx")     # Number of support points (unique x values)
    params    <- attr(data, "params") # Parameter names
    dist_type <- attr(data, "dist_type")

    ## Setting up labeller
    labeller <- get_plot_labeller(data)
    if (is.list(legend) && is.null(legend$labeller)) legend$labeller <- labeller[[1]]

    ## Setting up default formula (can't be changed by the user)
    fwhich <- gsub("^moments$", "moment", which)
    if (nd == 1L) {
        f <- paste(fwhich, "~ x")
    } else if (nd > nmax && dist_type == "continuous") {
        f <- paste(fwhich, "~ x | as.numeric(id)")
        legend$title <- "index"
        legend$labeller <- labeller <- NULL   # Remove labeller
    } else if (nd > nmax && dist_type == "discrete") {
        f <- paste(fwhich, "~ x | as.numeric(id)")
        legend$title <- "index"
        legend$labeller <- labeller <- NULL   # Remove labeller
        dodge <- FALSE
    } else {
        f <- paste(fwhich, "~ x | id")
    }
    rm(fwhich)
    formula <- as.formula(f)

    ## Default faceting for score/hessian
    facet <- if (is.null(facet) && which == "moments") {
        as.formula("type ~ parameter")
    } else if (is.null(facet) && "parameter" %in% names(data)) {
        as.formula("~ parameter")
    }

    ## Setting up facet arguments and legend if required
    if (is.null(facet.args)) facet.args <- list(free = TRUE)
    facet.args <- plot_arg2namedlist(facet.args, list(free = TRUE))
    if (facet.args$free && !is.null(ylim)) facet.args$free <- FALSE

    ## If `facet` formula is one of the ones below, we set our formatter
    ## to use the 'labels' instead of the id.
    if (is.null(facet.args$labeller)) {
        pattern <- sprintf("^(%s)$", paste("1 ~ id", "id ~ 1", "~id", sep = "|"))
        facet.args$labeller <- if (grepl(pattern, format(facet))) labeller else NULL
    }

    ## Setting up dodging (only if continuous AND number of distributions is > 1),
    ## height of reference lines if requested, as well as the default tinyplot plot type.
    ## TODO: That dodging does not work as expected ... this is a quick approach/idea
    dodge <- if (!isTRUE(dodge)) dodge else 0.1

    if (!isFALSE(dodge) && identical(facet, "by")) {
        dodge <- 0
    } else if (!isFALSE(dodge)) {
        dodge <- if (dist_type == "continuous" || nd == 1) 0 else dodge
    }
    lwd   <- if (is.null(lwd) && dist_type == "discrete") 1 else lwd
    href  <- if (isFALSE(ref)) NULL else switch(which, "pdf" = 0, "cdf" = 0:1, NULL)
    type  <- if (is.null(type) && which == "moments") {
        tinyplot::type_points()
    } else if (is.null(type)) {
        type_distribution(dodge = dodge, fixed.dodge = TRUE, auc = auc, alpha = alpha)
    } else {
        type
    }

    ## Default 'draw' method: reference lines via base graphics, drawn per facet
    ## underneath the foreground. Using tinyplot_add() here fails with free facets.
    ## Stems are drawn by type_distribution() itself.
    if (is.null(draw) && which == "moments") {
        draw <- bquote(graphics::abline(0, 1, col = "gray70", lwd = 2, lty = 1))
    } else if (is.null(draw) && !is.null(href)) {
        draw <- bquote(graphics::abline(h = .(href), col = .(ref$col), lwd = .(ref$lwd), lty = .(ref$lty)))
    }

    ## Plotting; the default type_distribution() is handling discrete, continuous, mixed distributions
    ## TODO: Done via do.call to get `draw` working
    args <- c(list(x = formula,
                   data   = data,   facet = facet,
                   type   = type,   main = main,
                   legend = legend, facet.args = facet.args,
                   xlim   = xlim,   ylim = if (isTRUE(facet.args$free)) NULL else ylim,
                   xlab   = xlab,   ylab = ylab,
                   lwd    = lwd,    theme = theme,
                   draw   = draw,   pch   = pch), list(...))

    do.call(tinyplot::tinyplot, args)

    ## Adding numeric approximations? 'num_*' is only added if they are requested by the user.
    if (paste0("num_", which) %in% names(data)) {
        ## Allows to control the look and feel of this hidden feature
        formula[[2L]] <- str2lang(paste0("num_", which))
        if (is.null(num_approx$cex) & is.numeric(list(...)$cex)) list(...)$cex * 1.5 else 1.5

        type <- if (which == "moments") {
            tinyplot::type_points()
        } else {
            type_distribution(dodge = dodge, fixed.dodge = TRUE)
        }
        tinyplot::tinyplot_add(formula, data = data, facet = facet, legend = FALSE,
                               type = type,
                               cex   = num_approx$cex, pch = num_approx$pch, col = num_approx$col,
                               lwd   = num_approx$lwd, lty = num_approx$lty,
                               facet.args = facet.args)
    }

}


## Helper function for base plot graphics
#' @importFrom grDevices adjustcolor hcl.colors
#' @importFrom graphics abline lines matplot points polygon segments
#' @importFrom graphics legend
plot_distribution_base <- function(data,
                                   xlim = NULL, ylim = NULL,
                                   xlab = NA, ylab = NA, main = NULL,
                                   col  = NULL, lty = 1L, lwd = 2L, pch = 19, cex = 1,
                                   type = NULL, dodge = 0.1, nmax = 10L,
                                   ref        = FALSE, # expected to be FALSE list(col=, lwd=, lty=)
                                   num_approx = FALSE, # expected to be FALSE or list(col=, pch=, cex=, lwd=, lty=, deriv.method=)
                                   legend     = FALSE, # expected to be FALSE or a list(x=, labeller=, title=, ...)
                                   auc = NULL, alpha = 0.2, bgcol = "gray70", ...) {

    ## Check if any non-supported arguments were specified (only available if using tinyplot)
    tinyplot_feature_warning(list(...))

    ## Extracting attributes for handling the plot
    which     <- attr(data, "which")  # Main variable (i.e., 'which')
    nd        <- attr(data, "nd")     # Number of distributions
    nx        <- attr(data, "nx")     # Number of support points (unique x values)
    params    <- attr(data, "params") # Parameter names
    dist_type <- attr(data, "dist_type")

    ## Same fallback as the tinyplot engine: with more than 'nmax' distributions
    ## we use a continuous colour scale (index) and a colour bar instead of a
    ## legend with one entry per distribution.
    colormap <- if (nd > 1L && nd > nmax) TRUE else FALSE
    colormap <- colormap && is.list(legend) && is.null(col)

    ## Widen the right margin to make room for the colour bar. Restored on exit.
    if (colormap) {
        op <- par(mar = par("mar") + c(0, 0, 0, 1.5))
        on.exit(par(op))
    }

    ## For base plot (where we do not allow for custom faceting)
    ## we can use the default labeller
    if (is.list(legend) && is.null(legend$labeller)) legend$labeller <- get_plot_labeller(data)[[1L]]

    ## Default palette/default colors
    palette <- if (colormap || (nd > 1L && nd > nmax)) "viridis" else if (is.null(col)) "ag_Sunset" else NULL
    if (is.null(col)) col <- hcl.colors(nlevels(data$id), palette)

    ## Calculate offset for dodging
    dodge <- if (isTRUE(dodge)) 0.25 else dodge
    if (is.numeric(dodge)) dodge <- diff(range(data$x, na.rm = TRUE)) * 0.08 * dodge
    offset <- if (nd > 1 && nd <= nmax) ((seq_len(nd) - 1) / (nd - 1) - 0.5) * 4 * dodge else numeric(nd)

    plotfun <- function(d, ylab, xlim = NULL, ylim = NULL) {
        if (is.null(ylim)) ylim <- range(d[, grep(which, names(d), value = TRUE)], na.rm = TRUE)

        ## Restructuring data set
        tmp <- split(d, d$id)
        x   <- tmp[[1L]]$x
        nx  <- length(tmp) ## Number of distributions

        ## ylim null? Take range
        if (is.null(xlim)) xlim <- range(d$x, na.rm = TRUE) + range(offset)
        if (is.null(ylim)) ylim <- range(d[, grep(which, names(d), value = TRUE)], na.rm = TRUE)

        ## Plotting: base plot, adding horizontal reference lines, add matplot
        plot(NA, xlim = xlim, ylim = ylim, main = main, xlab = xlab, ylab = ylab)

        ## Plotting data
        for (i in seq_along(tmp)) {
            di    <- tmp[[i]]
            dtype <- type_distribution_dtype(di$distribution, di$x)
            args  <- list(ix = di$x, iy = di[[which]], icol = rep_len(col, nx)[i],
                          ilty = rep_len(lty, nx)[i], ilwd = rep_len(lwd, nx)[i],
                          ipch = rep_len(pch, nx)[i], icex = rep_len(cex, nx)[i], dtype = dtype)

            idx_cont <- which(dtype == "continuous")
            idx_disc <- which(dtype == "discrete")

            ## AUC coloring for both discrete and continuous
            if (length(idx_cont) > 0L) {
                ax <- c(type_distribution_subset_args(args, idx_cont),
                        list(auc = auc, alpha = alpha))
                do.call(type_distribution_draw_area, ax)
            }

            if (length(idx_cont) > 0L){
                ax <- type_distribution_subset_args(args, idx_cont)
                do.call(type_distribution_draw_continuous, ax)
            }

            if (length(idx_disc) > 0L) {
                ax <- c(type_distribution_subset_args(args, idx_disc),
                        list(auc = auc, bgcol = bgcol, dodge = dodge))
                ax$ix <- ax$ix + offset[i]
                do.call(type_distribution_draw_discrete, ax)
            }

            ## In case we have numeric approximations draw on top
            if (is.list(num_approx)) {
                nwhich <- paste0("num_", which)
                if (is.null(num_approx$cex)) num_approx$cex <- cex * 1.5
                args  <- list(ix = di$x, iy = di[[nwhich]], icol = rep_len(num_approx$col, nx)[i],
                              ilty = rep_len(num_approx$lty, nx)[i], ilwd = rep_len(num_approx$lwd, nx)[i],
                              ipch = rep_len(num_approx$pch, nx)[i], icex = rep_len(num_approx$cex, nx)[i], dtype = dtype)
                if (length(idx_cont) > 0L){
                    ax <- type_distribution_subset_args(args, idx_cont)
                    do.call(type_distribution_draw_continuous, ax)
                }

                if (length(idx_disc) > 0L) {
                    ax <- c(type_distribution_subset_args(args, idx_disc),
                            list(auc = auc, bgcol = bgcol))
                    ax$ix <- ax$ix + offset[i]
                    do.call(type_distribution_draw_discrete, ax)
                }
            }
        }
    }

    ## Finaly ready for plotting
    if (which %in% c("pdf", "cdf")) {
        ## pdf/cdf: one single plot
        plotfun(data, ylab = ylab, xlim = xlim, ylim = ylim)
        plot_legend_base(nd, legend, colormap, palette, col, lty, lwd)
    } else {
        ## score/hessian
        for (tmp in split(data, data$parameter)) {
            ylab <- sprintf("%s (%s)", which, tmp$parameter[1])
            plotfun(tmp, ylab = ylab, xlim = xlim, ylim = ylim)
            plot_legend_base(nd, legend, colormap, palette, col, lty, lwd)
        }
    }
}


## Helper function for drawing the legend when using base plot engine.
## Uses plot_colorbar_base if the color map is continuous, else
## legend() if needed.
plot_legend_base <- function(nd, legend, colormap, palette, col, lty, lwd) {
    ## If 'palette' is string we draw a colormap. Else standard legend is plotted.
    if (colormap) {
        plot_colorbar_base(nd, palette)
    } else if (is.list(legend)) {
        legend$x <- gsub("!$", "", legend$x) # Removing trailing ! if specified
        # Renaming arguments
        names(legend)[names(legend) == "labeller"] <- "legend"
        args   <- list(col = col, lty = lty, lwd = lwd, bty = "n", inset = c(0, 0.05))
        legend <- c(legend, args[!names(args) %in% names(legend)])
        do.call(graphics::legend, legend)
    }
    invisible(NULL)
}

## Colour bar for the continuous colour scale (index 1, ..., nd), drawn in the
## right margin of the current plot. Base graphics has no colour bar legend.
## Colours follow the palette used in plot_distribution_base(): low index at
## the bottom, high index at the top.
#' @importFrom grDevices as.raster
#' @importFrom graphics par axis rasterImage text grconvertX grconvertY
plot_colorbar_base <- function(nd, palette, title = "index") {
    usr <- par("usr")
    ## Bar position in device coordinates (inside the widened right margin)
    xr  <- grconvertX(usr[2L], from = "user", to = "ndc")
    x0  <- grconvertX(xr + 0.01, from = "ndc", to = "user")
    x1  <- grconvertX(xr + 0.03, from = "ndc", to = "user")
    pal <- hcl.colors(nd, palette)

    rasterImage(as.raster(matrix(rev(pal), ncol = 1L)),
                xleft = x0, ybottom = usr[3L], xright = x1, ytop = usr[4L], xpd = NA)

    ## Tick labels at pretty values in [1, nd]
    at  <- pretty(seq_len(nd))
    at  <- at[at >= 1 & at <= nd]
    yat <- usr[3L] + (at - 1) / (nd - 1) * (usr[4L] - usr[3L])
    xlb <- grconvertX(xr + 0.025, from = "ndc", to = "user")
    text(xlb, yat, labels = format(at), pos = 4, xpd = NA, cex = 0.8)

    ## Title above the bar
    yt <- grconvertY(grconvertY(usr[4L], from = "user", to = "ndc") + 0.03, from = "ndc", to = "user")
    text((x0 + x1) / 2, yt, labels = title, xpd = NA, cex = 0.9)
    invisible(NULL)
}


## TODO: Needs to be adjusted for 'Empirical'
## Auxilary function creating the labels for the plot legend
params2labels <- function(d, digits = 3L, trim = TRUE) {
    x <- apply(as.matrix(d), MARGIN = 2L, function(y) format(y, digits = digits, scientific = FALSE))
    if (!is.matrix(x)) x <- as.matrix(t(x))
    if (trim) x <- apply(x, 1:2, trimws)
    x <- apply(x, MARGIN = 1L, paste, collapse = ", ")
    if (!is.null(names(d))) x <- sprintf("%s (%s)", x, names(d))
    return(x)
}


## Prepare long-format data.frame with cdf/pdf used for plotting
prepare_plot_cdfpdf <- function(d, at, which = c("pdf", "cdf"), num_approx = FALSE) {
    which  <- match.arg(which)
    labels <- params2labels(d)

    ## Evaluate pdf()/cdf() for distribution(s) 'd'
    res    <- get(which)(d, at, elementwise = FALSE, drop = FALSE)

    ## Creating long format for return
    res <- data.frame(setNames(as.data.frame(rep(d, each = length(at))), "distribution"),
                      value = as.vector(t(res)),
                      x     = rep(at, times = length(d)),
                      id    = factor(rep(seq_along(labels), each = length(at))),
                      label = rep(labels, each = length(at)))

    if (!isFALSE(num_approx)) {
        ## deriv.method -> hidden feature for pdf.distribution
        num_res <- get(paste(which, "distribution", sep = "."))(d, at, elementwise = FALSE, drop = FALSE, deriv.method = num_approx$deriv.method)
        res[[paste0("num_", which)]] <- as.vector(t(num_res))
    }

    names(res) <- gsub("value$", which, names(res))
    return(res)
}

## Prepare long-format data.frame with score used for plotting
prepare_plot_scorehessian <- function(d, at, which = c("score", "hessian"), num_approx = FALSE) {
    which  <- match.arg(which)
    labels <- params2labels(d)

    ## Helper function; evaluate score function for all distributions 'd'
    ## at one specific 'x', convert result into long-format data.frame.
    getdf <- function(x, d, labels) {
        mat <- get(which)(d, x, drop = FALSE) # Score or hessian matrix
        res <- data.frame(value     = as.vector(mat),
                          x         = x,
                          parameter = rep(colnames(mat),     each = nrow(mat)),
                          id        = factor(rep(seq_along(labels), times = ncol(mat))),
                          label     = rep(labels,                   times = ncol(mat)))

        ## Only take the parameters returned by the analytic solution. E.g.,
        ## Bernoulli has 'size' and 'p' but only 'p' is populated.
        if (!isFALSE(num_approx)) {
            app <- get(paste(which, "distribution", sep = "."))(d, x, drop = FALSE)
            res$num_value <- as.vector(app[, colnames(mat), drop = FALSE])
        }
        return(res)
    }

    ## Calculate score one x 'at' a time
    res <- lapply(at, getdf, d = d, labels = labels)
    res <- do.call(rbind, res)

    ## Create 'distribution' vector outside 'rbind' as 'rbind' does not work
    np <- length(unique(res$parameter))
    res <- data.frame(setNames(as.data.frame(rep(rep(d, np), length(at))), "distribution"), res)

    ## Converting 'parameter' into factor with desired order, then
    ## drop all derivatives which do not occur in res$parameter. This
    ## is to e.g., remove 'left/right' censoring point from crch::CensoredNormal
    ## which are distribution parameters and have no derivatives
    p <- get_deriv_names(names(unclass(d)), expand = which == "hessian")
    p <- p[p %in% res$parameter]
    res$parameter <- factor(res$parameter, levels = p)

    names(res) <- gsub("value$", which, names(res))
    return(res)
}

## Prepare long-format data.frame with cdf/pdf used for plotting
prepare_plot_moments <- function(d, num_approx = FALSE) {
    labels <- params2labels(d)
    cls    <- class(d)[1L]

    ## Check which methods are available
    available <- c("mean", "variance", "skewness", "kurtosis")
    available <- setNames(sapply(available, function(f) hasS3method(f, cls)), available)
    if (!any(available)) stop("no analytic moments methods available for ", cls, " distribution")

    ## Calculating moments, preparing return
    res <- cbind(setNames(data.frame(d), "distribution"),
                 data.frame(value = NA_real_, moment = NA_character_, id = factor(seq_along(d))))

    calc_moment <- function(f, df) {
        data.frame(moment = get(f)(d), type = f,
                   x = d_x, parameter = d_param, id = d_id, label = d_label)
    }

    d_df    <- as.data.frame(as.list(d))

    d_param <- rep(names(d_df), each = length(d))
    d_x     <- as.numeric(unlist(d_df))
    d_id    <- rep(seq_along(d), times = ncol(d_df))
    d_label <- rep(params2labels(d), times = ncol(d_df))

    res     <- do.call(rbind, lapply(names(available)[available], calc_moment, df = res))
    print(head(res))

    ## Converting id and moment into factors
    res$id   <- factor(res$id)
    res$type <- factor(res$type, levels = names(available)[available])

    ## Combine with the original distributions object and return
    res <- cbind(setNames(as.data.frame(rep(rep(d, times = ncol(d_df)), sum(available))), "distribution"), res)
    return(res)
}

## Helper function to throw a warning if the user sets non-default arguments
## while using base plotting, but these are tinyplot-only features.
tinyplot_feature_warning <- function(x) {
    if (!is.list(x) || is.null(names(x))) return(NULL)

    ## Default tinyplot only features/arguments
    default <- list(theme = NULL, facet = NULL, facet.args = NULL)

    ## Subset 'default' to thse arguments provided in 'x'
    default <- default[names(default) %in% names(x)]

    ## Check if x[[n]] is identical to the default[[n]]. If so,
    ## The user has not specified anything, delete from 'default' list.
    for (n in names(default)) if (identical(x[[n]], default[[n]])) default[[n]] <- NULL # remove
    if (length(default) == 0L) return(NULL) # all fine ...

    ## If 'default' is of length > 0L there is at least one argument
    ## the user has specified differently than the default. Inform the user
    tmp     <- if (length(default) == 1L) "argument is" else "arguments are"
    pkgnote <- if (requireNamespace("tinyplot", quietly = TRUE)) {
        "Consider switching to 'plot = TRUE' or 'plot = \"t\"' to use tinyplot for plotting."
    } else {
        "Consider installing the 'tinyplot' package."
    }
    warning("The following ", tmp, " not supported by base plots: ",
            paste(names(default), collapse = ", "), ". ", pkgnote)

    return(names(default))
}

## Setting up the labeller. If `facet` is 
get_plot_labeller <- function(x, formula = NULL, facet = NULL) {
    ## If facet is NULL (used for base plotting) we return
    ## a list of length 1 containing the default labeller.
    labidx   <- which(!duplicated(x$id))
    return(list(id = setNames(x$label[labidx], x$id[labidx])))
}

find_xlim <- function(x, p = c(0.001, 0.999)) {
  ## quantile for "average probability"
  xq <- quantile(x, p, elementwise = FALSE, drop = FALSE)
  xlim <- c(
    uniroot(function(z) mean(cdf(x, z)) - p[1], range(xq[, 1L]) + c(-0.1, 0.1))$root,
    uniroot(function(z) mean(cdf(x, z)) - p[2], range(xq[, 2L]) + c(-0.1, 0.1))$root
  )

  ## rounding for discrete
  if (any(is_discrete(x))) xlim <- c(floor(xlim[1L]), ceiling(xlim[2L]))

  ## adjust to range
  xrg  <- range(support(x, drop = FALSE))
  xlim <- c(max(xrg[1L], xlim[1L]), min(xrg[2L], xlim[2L]))

  return(xlim)
}

