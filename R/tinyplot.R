

#' Plot Method for Distribution Objects
#'
#' @param x object of class `distribution`.
#' @param which one of `"pdf"`, `"cdf"`, `"score"` or `"hessian"`.
#' @param xlim x-axis limits. If `NULL` the limits are chosen automatically
#'        based on the support and quantile function of `x`.
#' @param ylim y-axis limits. If `NULL` the limits chosen automatically
#'        based on the plot type (`which`).
#' @param xlab `NULL` or character. If `NULL`, no x-axis label is drawn.
#' @param ylab `NULL` or character. If `NULL` the y-axis labels are chosen automatically.
#' @param main `NULL` or character. Main title of the plot.
#' @param type either `NULL` or a tinyplot type, only used when plotting
#'        tinyplot graphics. By default (`NULL`) [distributions3::type_distribution] is used.
#' @param dodge logical or single numeric value in `[0, 1.0]`. Used for plotting
#'        stems for discrete cases, defaulting to `TRUE` (equivalent to `dodge = 0.5`).
#'        `FALSE` suppresses the stems, numeric values allow to adjust the dodging.
#' @param lwd numeric, default line width.
#' @param ref logical. Should horizontal reference lines be plotted?
#' @param ref_col,ref_lwd,ref_lty color, line width, and line style of the reference lines
#'        used for plotting if `ref = TRUE`.
#' @param legend logical. Should the legend be plotted? If `x` is a single distribution,
#'        the legend is suppressed.
#' @param ltitle `NULL`, character, or `NA`. If `NULL`, the title for the legend is
#'        automatically generated. A character allows for a custom title whilst `NA` suppresses it.
#' @param auc `NULL` or numeric. Used to colorize highlight sections (i.e., 'area under the curve').
#'        A single numeric defines the upper limit, a vector of length two
#'        specify the lower and upper limit for the area to be drawn. For continuous distributions
#'        this is only used when the pdf or cdf is plotted.
#' @param lower.tail logical, defaults to `TRUE`. Used only if `auc` is numeric of length 1 to
#'        color the upper tail.
#' @param alpha numeric value in `[0, 1]` used when coloring area under the curve (see `auc`).
#' @param col `NULL` or a set of colors used for plotting.
#' @param plot if `TRUE` (default) the results are plotted using tinyplot (if installed)
#'        or R base graphics. When set `FALSE` no plot is created, but the data set
#'        used for plotting is returned. Can be set to `"base"` or `"tinyplot"` to
#'        force using base graphics or tinyplot.
#' @param facet.args `NULL` or list forwarded to tinyplot (only used for tinyplot based plots).
#' @param class `NULL`, `"data.frame"`, or `"tibble"`. If `NULL` (default), a
#'        tibble data frame will be returned when `plot = FALSE` and tibble is loaded,
#'        else a data frame.
#' @param length.out positive integer, only used when plotting continuous distributions.
#'        Defines at how many points the function is evaluated.
#'
#' @export
plot.distribution <- function(x, which = c("pdf", "cdf", "score", "hessian"),
                              xlim = NULL, ylim = NULL,
                              xlab = NULL, ylab = NULL, main = NULL,
                              type = NULL, dodge = TRUE, lwd = 2,
                              ref = TRUE, ref_col = "gray50", ref_lwd = 1.5, ref_lty = 1,
                              legend = TRUE, ltitle = NULL,
                              auc = NULL, lower.tail = TRUE, alpha = 0.2,
                              col = NULL, plot = TRUE, facet = NULL, facet.args = NULL,
                              length.out = 150L, class = NULL, ...) {

    ## Input/sanity checks
    which      <- match.arg(which)
    ref        <- as.logical(ref)[1L]
    lower.tail <- as.logical(lower.tail)[1L]
    plot       <- if (is.character(plot)) match.arg(tolower(plot), c("base", "tinyplot")) else as.logical(plot[1L])
    dodge      <- if (is.numeric(dodge)) dodge[1L] else as.logical(dodge)[1L]
    length.out <- as.integer(length.out)[1L]
    if (!is.null(auc)) as.numeric(auc)

    ## Suppressing legend
    if (length(x) == 1L) legend <- FALSE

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
        "argument 'dodge', when set to numeric, must be in the range [0, 1.0]" =
            is.logical(dodge) || (dodge >= 0 && dodge <= 1),
        "argument 'ref' must evaluate to TRUE or FALSE" = isTRUE(ref) || isFALSE(ref),
        "argument 'auc' must be NULL or numeric vector of length 1 or 2" =
            is.null(auc) || (is.numeric(auc) && length(auc) %in% 1:2),
        "argument 'lower.tail' must evaluate to TRUE or FALSE" = isTRUE(lower.tail) || isFALSE(lower.tail),
        "argument 'alpha' must be a single numeric in range [0, 1]" =
            is.numeric(alpha) && alpha >= 0 && alpha <= 1,
        "argument 'length.out' must be a single positive numeric" =
            is.numeric(length.out) && length(length.out) == 1L && length.out > 0
    )

    ## If plot is not FALSE, automatically detect which 'engine' to use
    ## if plot equals FALSE, or ensure 'tinyplot' is installed if plot = "tinyplot"
    if (!isFALSE(plot) && !plot == "base") {
        if (!requireNamespace("tinyplot", quietly = TRUE)) {
            if (plot == "tinyplot") stop("tinyplot is not installed")
            plot <- "base"
        } else {
            plot <- "tinyplot"
        }
    }

    ## Plot title
    if (is.null(main)) {
        main <- if (length(x) == 1L) {
            format(x)
        } else {
            sprintf("%s(%s)", class(x)[1L], paste(names(unclass(x)), collapse = ", "))
        }
    }

    ## Legend title
    if (is.null(ltitle)) ltitle <- paste(names(unclass(x)), collapse = ", ")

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

    ## x limits
    if (is.null(xlim)) {
        s <- support(x, drop = FALSE)
        s <- c(min(s[, 1], na.rm = TRUE), max(s[, 2], na.rm = TRUE))

        ##q <- quantile(x, probs = c(0.001, 0.999), elementwise = FALSE, drop = FALSE)
        ##q <- c(min(q[, 1], na.rm = TRUE), max(q[, 2], na.rm = TRUE))

        q <- quantile(x, probs = c(0.01, 0.99), elementwise = FALSE, drop = FALSE)
        q <- c(median(q[, 1], na.rm = TRUE), median(q[, 2], na.rm = TRUE))

        xlim <- matrix(c(s, q), ncol = 2, byrow = TRUE)
        xlim <- apply(xlim, MARGIN = 2, function(x) min(x[is.finite(x)]))
    }

    ## Sequence where to evaluate the distribution(s)
    at <- if (dist_type == "discrete") {
        seq.int(xlim[1], xlim[2], by = 1L)
    } else {
        seq(xlim[1], xlim[2], length.out = length.out)
    }

    ## Calculating dodge distance
    dodge <- if (isTRUE(dodge)) 0.3 else dodge
    if (is.numeric(dodge)) {
        dodge <- if (length(x) == 1) 0.1 else min(diff(at)) * dodge / (length(x) - 1) / 2
    }

    ## Preparing data (long format)
    add_approx <- as.logical(list(...)$add_approx)[1L] ## Undocumented option to add numeric approximations
    data <- if (which %in% c("pdf", "cdf")) {
        prepare_tinyplot_cdfpdf(x, at = at, which = which, add_approx = add_approx)
    } else if (which %in% c("score", "hessian")) {
        prepare_tinyplot_scorehessian(x, at = at, which = which, add_approx = add_approx)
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
            c(min(0, min(data[, grep(which, names(data), value = TRUE)], na.rm = TRUE)),
              max(data[, grep(which, names(data), value = TRUE)], na.rm = TRUE))
        } else if (which == "cdf") {
            c(min(0, min(data[, grep(which, names(data), value = TRUE)], na.rm = TRUE)),
              max(1, max(data[, grep(which, names(data), value = TRUE)], na.rm = TRUE)))
        } else {
            ## Tinyplot: simply do not specify and let it decide.
            if (plot == "tinyplot" ) NULL else {
                range(data[, grep(which, names(data), value = TRUE)], na.rm = TRUE)
            }
        }
    }

    ## Setting up shared/common plotting arguments
    args <- list(xlim    = xlim,    ylim    = ylim,
                 xlab    = xlab,    ylab    = ylab,
                 main    = main,    col     = col,
                 type    = type,    dodge   = dodge,
                 lwd     = lwd,
                 auc     = auc,     alpha   = alpha,
                 ref     = ref,     ref_col = ref_col,
                 ref_lwd = ref_lwd, ref_lty = ref_lty,
                 legend  = legend,  ltitle  = ltitle,
                 facet   = facet,   facet.args = facet.args)

    ## Setting up return object 
    attr(data, "plotargs") <- args
    class(data) <- c("distribution_plot", class(data))

    ## Calling functions creating the plots
    if (!isFALSE(plot)) plot(data, plot = plot, ...)

    invisible(data)
}

#' @param n positive integer, number of observations to be plotted by default.
#' @export
print.distribution_plot <- function(x, n = 6L, ...) {
    cat("Distribution plot object\n")
    cat("- main:  ", attr(x, "plotargs")$main, "\n")
    cat("- which: ", names(x)[1L], "\n")
    cat("- Number of distributions: ", nlevels(x$id), "\n")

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

    args <- attr(x, "plotargs")

    ## User args
    uargs <- list(...)
    for (n in names(uargs)) args[[n]] <- uargs[[n]]

    ## Completing auc if specified
    if (!is.null(args$auc) && length(args$auc) == 1L) {
        args$auc <- if (isFALSE(args$lower.tail)) c(args$auc, Inf) else c(-Inf, args$auc)
    }

    invisible(do.call(FUN, c(list(data = as.data.frame(x)), args)))
}

#' @export
as.data.frame.distribution_plot <- function(x, ...) {
    ## Removing plot arguments attribute and additional class
    attr(x, "plotargs") <- NULL
    class(x) <- setdiff(class(x), "distribution_plot")
    return(x)
}

#' @exportS3Method tinyplot::tinyplot distribution
tinyplot.distribution <- function(x, plot = TRUE, ...) {
    plt <- if (isTRUE(plot)) "tinyplot" else plot
    return(plot(x, plot = plt, ...))
}

    
## Helper function for tinyplot based graphics
plot_distribution_tinyplot <- function(data,
                                       xlim = NULL, ylim = NULL,
                                       xlab = NA, ylab = NA, main = NULL,
                                       lwd = NULL, lty = 1, pch = 19, type = NULL, draw = NULL, dodge = 0.1,
                                       ref = TRUE, ref_col = 1, ref_lwd = 1.5, ref_lty = 1,
                                       legend = TRUE, ltitle = NULL, formula = NULL,
                                       nmax = 10L, auc = NULL, alpha = 0.2,
                                       facet = NULL, facet.args = NULL, theme = NULL, ...) {


    if (isTRUE(legend)) legend <- "right!"     ## Default legend position
    which <- names(data)[1L]                   ## Main variable (i.e., 'which')

    ## Setting up formula and faceting if required
    if (is.null(formula)) {
        if (nlevels(data$id) == 1L) {
            f <- paste(names(data)[1L], "~ x")
        } else if (nlevels(data$id) > nmax && all(data$continuity == "continuous")) {
            f <- paste(names(data)[1L], "~ x | as.numeric(id)")
        } else if (nlevels(data$id) > nmax && is.numeric(dodge) && all(data$continuity == "discrete")) {
            f <- paste(names(data)[1L], "~ x | id")
            dodge <- FALSE
        } else {
            f <- paste(names(data)[1L], "~ x | id")
        }
        formula <- as.formula(f)
    }
    if (is.null(facet) && "parameter" %in% names(data)) {
        facet <- as.formula("~ parameter")
    }

    ## Legend labeller ('label' can be identical for two
    ## distributions, but 'id' is unique).
    lab_map <- which(!duplicated(data$id))
    lab_map <- setNames(data$label[lab_map], data$id[lab_map])
    lab_fn <- function(x) {
        out <- unname(lab_map[as.character(x)])
        ifelse(is.na(out), as.character(x), out)
    }

    ## Setting up facet arguments and legend if required
    nx <- nlevels(data$id)
    if (is.null(facet.args)) {
        facet.args <- list(free = is.null(ylim), labeller = if (nx <= nmax) lab_fn else NULL)
    } else {
        if (!"free" %in% names(facet.args))                   facet.args$free     <- is.null(ylim)
        if (!"labeller" %in% names(facet.args) && nx <= nmax) facet.args$labeller <- lab_fn
        ## Resetting to false as the user also provided ylim
        if (facet.args$free && !is.null(ylim)) facet.args$free <- FALSE
    }
    legend <- if (!isFALSE(legend) && nx <= nmax) {
        c(as.list(legend), labeller = lab_fn, title = ltitle)
    } else if (!isFALSE(legend)) {
        c(as.list(legend), labeller = NULL, title = "index")
    } else {
        legend
    }

    ## Setting up dodging (only if continuous AND number of distributions is > 1),
    ## height of reference lines if requested, as well as the default tinyplot plot type.
    if (identical(facet, "by")) {
        dodge <- 0
    } else if (!isFALSE(dodge)) {
        dodge <- if (identical(levels(data$continuity), "continuous") || nlevels(data$id) == 1) 0 else dodge
    }
    lwd   <- if (is.null(lwd) && identical(levels(data$continuity), "discrete")) 1 else lwd
    href  <- if (!ref) NULL else switch(which, "pdf" = 0, "cdf" = 0:1, NULL)
    type  <- if (is.null(type)) type_distribution(dodge = dodge, auc = auc, alpha = alpha) else type

    ## Default 'draw' method: reference lines via base graphics, drawn per facet
    ## underneath the foreground. Using tinyplot_add() here fails with free facets.
    ## Stems are drawn by type_distribution() itself.
    if (is.null(draw) && !is.null(href)) {
        draw <- bquote(graphics::abline(h = .(href), col = .(ref_col), lwd = .(ref_lwd), lty = .(ref_lty)))
    }

    ## Adjusting x limits to give enough room for dodging
    xlim <- xlim + c(-1, 1) * dodge

    ## Plotting; the default type_distribution() is handling discrete, continuous, mixed distributions
    ## TODO: Done via do.call to get `draw` working
    args <- c(list(x = formula,
                   data = data,     facet = facet,
                   type   = type,   main = main,
                   legend = legend, facet.args = facet.args,
                   xlim   = xlim,   ylim = if (isTRUE(facet.args$free)) NULL else ylim,
                   xlab   = xlab,   ylab = ylab,
                   lwd    = lwd,    theme = theme,
                   draw   = draw,   pch   = pch), list(...))
    do.call(tinyplot::tinyplot, args)

    ## Adding numeric approximations?
    if (paste0("num_", which) %in% names(data)) {
        ## Allows to control the look and feel of this hidden feature
        num_lwd <- if (is.null(list(...)$num_lwd)) 2 else list(...)$num_lwd
        num_lty <- if (is.null(list(...)$num_lty)) 3 else list(...)$num_lty
        num_col <- if (is.null(list(...)$num_col)) "gray60" else list(...)$num_col
        num_pch <- if (is.null(list(...)$num_pch)) 1 else list(...)$num_pch
        num_cex <- if (!is.null(list(...)$num_cex)) list(...)$num_cex else if (is.numeric(list(...)$cex)) list(...)$cex[1] * 1.5 else 1.5

        formula[[2L]] <- str2lang(paste0("num_", which))

        type <- if (identical(levels(data$continuity), "continuous")) {
            tinyplot::type_lines(dodge = dodge)
        } else {
            tinyplot::type_points(dodge = dodge)
        }
        tinyplot::tinyplot_add(formula, data = data, facet = facet, legend = FALSE,
                               type = type,
                               cex = num_cex, pch = num_pch, col = num_col,
                               lwd = num_lwd, lty = num_lty,
                               facet.args = facet.args)
    }

}


## Helper function for base plot graphics
plot_distribution_base <- function(data,
                                   xlim = NULL, ylim = NULL,
                                   xlab = NA, ylab = NA, main = NULL,
                                   col = NULL, lty = 1L, lwd = 2L, pch = 19, cex = 1,
                                   type = NULL, dodge = 0.1, nmax = 10L,
                                   ref = TRUE, ref_col = 1, ref_lwd = 1.5, ref_lty = 1,
                                   legend = TRUE, ltitle = NULL,
                                   auc = NULL, alpha = 0.2, ...) {

    if (isTRUE(legend)) legend <- "topright"   ## Default legend position
    if (isFALSE(legend)) legend <- NULL        ## To be in line with tinyplot method
    which <- names(data)[1L]                   ## Main variable (i.e., 'which')

    if (is.null(col)) col <- hcl.colors(nlevels(data$id), "ag_Sunset")
    col <- rep_len(col, nlevels(data$id))

    ## Setting up vector for the legend
    lab_map<- which(!duplicated(data$id))
    lab_map <- setNames(data$label[lab_map], data$id[lab_map])


    ## Used to draw 'area under the curve'
    draw_area <- function(x, y, auc, alpha, col = 2) {
        if (!is.null(auc)) {
            x   <- x[order(x)]
            y   <- y[order(x)]

            lo  <- max(auc[1L], min(x))
            hi  <- min(auc[2L], max(x))
            idx <- x >= lo & x <= hi
            if (length(idx) == 0L) invisible(NULL)

            polygon(c(x[idx], rev(x[idx])), c(y[idx], rep(0, length(y[idx]))),
                col = adjustcolor(col, alpha.f = alpha), border = NA)
        }
    }


    ## Plot type
    if (identical(levels(data$continuity), "continuous")) {
        ## Helper function for ref_ing 
        plotfun <- function(d, ylab) {
            ## Restructuring data set
            tmp <- split(d, d$label)
            x   <- tmp[[1L]]$x
            nx  <- nlevels(data$id) # Number of distributions
            n   <- sapply(tmp, function(x) x$label[1L])
            p   <- do.call(cbind, lapply(setNames(tmp, n), function(x) x[, which]))

            ## ylim null? Take range
            if (is.null(ylim)) ylim <- range(d[, grep(which, names(d), value = TRUE)], na.rm = TRUE)

            ## Plotting: base plot, adding horizontal reference lines, add matplot
            plot(NA, xlim = xlim, ylim = ylim, main = main, xlab = xlab, ylab = ylab)
            lapply(seq_along(tmp), function(i) draw_area(x = tmp[[i]]$x, y = tmp[[i]][[which]], auc = auc, alpha = alpha, col = col[i]))

            ## Reference lines
            if (ref && which %in% c("pdf", "cdf")) {
                abline(h = if (which == "pdf") 0 else 0:1, col = ref_col, lty = ref_lty, lwd = ref_lwd)
            }

            ## Adding 'results'
            matplot(x, p, type = type, lty = lty, lwd = lwd, add = TRUE, col = col)

            ## Adding legend
            if (!is.null(legend)) {
                legend(legend, title = ltitle, legend = lab_map, col = col, lty = lty, lwd = lwd, bty = "n", inset = c(0, 0.05))
            }

            ## Adding numeric approximations?
            if (paste0("num_", which) %in% names(d)) {
                num_col <- if (is.null(list(...)$num_col)) "gray50" else list(...)$num_col
                num_lwd <- if (is.null(list(...)$num_lwd)) 2 else list(...)$num_lwd
                num_lty <- if (is.null(list(...)$num_lty)) 3 else list(...)$num_lty
                num_col <- rep_len(num_col, nx)
                num_lty <- rep_len(num_lty, nx)
                num_lwd <- rep_len(num_lwd, nx)
                for (i in seq_along(tmp)) {
                    lines(x = x, y = tmp[[i]][[paste0("num_", which)]],
                          col = num_col[i], lwd = num_lwd[i], lty = num_lty[i])
                }
            }
        }

        if (is.null(type)) type <- "l"
        if (is.null(lty))  lty  <- 1L

        # pdf/cdf: one single plot
        if (which %in% c("pdf", "cdf")) {
            plotfun(data, ylab = ylab)
        # score: plot one derivative at a time
        } else if (which %in% c("score", "hessian")) {
            for (p in levels(data$parameter)) plotfun(subset(data, parameter == p), sprintf("%s (%s)", ylab, p))
        } else {
            stop("base plotting method for which = \"", which, "\" not implemented yet")
        }

    } else {
        ## Splitting up data for plotting
        tmp <- split(data, data$id)
        ## Calculating offset. Only done if the number of distributions
        ## is lower than nmax. If nx > nmax dodging and lines are suppressed.
        nx  <- nlevels(data$id)
        pch <- rep_len(pch, nx)
        cex <- rep_len(cex, nx)
        lwd <- rep_len(lwd, nx)
        lty <- rep_len(lty, nx)

        ## Offset
        offset <- if (nx <= nmax) ((seq_len(nx) - 1) / (nx - 1) - 0.5) * 2 * dodge else numeric(nx)

        ## Helper functions for plotting
        plot_stems <- function(i) {
            x  <- tmp[[i]]$x     # original x
            xo <- x + offset[i]  # offsetted (dodged) x
            y  <- tmp[[i]][[which]]
            for (j in seq_along(x)) {
                cj <- if (!is.null(auc) && (x[j] < auc[1L] || x[j] > auc[2L])) "gray80" else col[i]
                segments(x0 = xo[j], y0 = 0, x1 = xo[j], y1 = y[j], col = cj, lty = lty[i], lwd = lwd[i])
            }
        }
        plot_points <- function(i) {
            x  <- tmp[[i]]$x     # original x
            xo <- x + offset[i]  # offsetted (dodged) x
            y  <- tmp[[i]][[which]]
            for (j in seq_along(x)) {
                cj <- if (!is.null(auc) && (x[j] < auc[1L] || x[j] > auc[2L])) "gray80" else col[i]
                points(xo[j], y[j], col = cj, pch = pch[i], cex = cex[i])
            }
        }

        ## Adjusting x limits to give enough room for dodging
        xlim <- xlim + c(min(offset), max(offset))

        ## Start plotting
        plot(NA, xlim = xlim, ylim = ylim, main = main, xlab = xlab, ylab = ylab)
        ## Reference lines
        if (ref && which %in% c("pdf", "cdf")) {
            abline(h = if (which == "pdf") 0 else 0:1, col = ref_col, lty = ref_lty, lwd = ref_lwd)
        }

        ## Adding stems and points
        if (nx <= nmax) lapply(seq_along(tmp), plot_stems)
        lapply(seq_along(tmp), plot_points)

        ## Adding numeric approximations?
        if (paste0("num_", which) %in% names(data)) {
            num_col <- if (is.null(list(...)$num_col)) "gray50" else list(...)$num_col
            num_pch <- if (is.null(list(...)$num_pch)) 1 else list(...)$num_pch
            num_cex <- if (!is.null(list(...)$num_cex)) list(...)$num_cex else if (is.numeric(list(...)$cex)) list(...)$cex[1] * 1.5 else 1.5

            num_col <- rep_len(num_col, nx)
            num_pch <- rep_len(num_pch, nx)
            num_cex <- rep_len(num_cex, nx)

            plot_lines <- function(i) {
                if ("parameter" %in% names(tmp[[i]])) {
                    for (rec in split(tmp[[i]], tmp[[i]]$parameter)) {
                        points(rec$x + offset[i], rec[[which]], col = num_col[i],
                                pch = num_pch[i], cex = num_cex[i])
                    }
                } else {
                    points(tmp[[i]]$x + offset[i], tmp[[i]][[which]], col = num_col[i],
                           pch = num_pch[i], cex = num_cex[i])
                }
            }
            lapply(seq_along(tmp), plot_lines)
        }

        ## Adding legend
        if (!is.null(legend)) {
            legend(legend, title = ltitle, legend = lab_map, col = col, lty = lty, lwd = lwd, bty = "n", inset = c(0, 0.05))
        }
    }
}


## TODO: Needs to be adjusted for 'Empirical'
## Auxilary function creating the labels for the plot legend
params2labels <- function(d, digits = 3L) {
    x <- apply(as.matrix(d), MARGIN = 2L, function(y) format(y, digits = digits, scientific = FALSE))
    if (!is.matrix(x)) x <- as.matrix(t(x))
    x <- apply(x, MARGIN = 1L, paste, collapse = ", ")
    if (!is.null(names(d))) x <- sprintf("%s (%s)", x, names(d))
    return(x)
}


## Prepare long-format data.frame with cdf/pdf used for plotting
prepare_tinyplot_cdfpdf <- function(d, at, labels, which = c("pdf", "cdf"), add_approx = FALSE) {
    which  <- match.arg(which)
    labels <- params2labels(d)

    ## Evaluate pdf()/cdf() for distribution(s) 'd'
    res    <- get(which)(d, at, elementwise = FALSE, drop = FALSE)

    continuity <- if (all(is_continuous(d))) {
        "continuous"
    } else if (all(is_discrete(d))) {
        "discrete"
    } else {
        "mixed"
        stop("mixed distribution not yet implemented")
    }

    ## Creating long format for return
    res <- data.frame(value      = as.vector(t(res)),
                      x          = rep(at,  times = length(d)),
                      continuity = factor(rep(continuity, length(at))),
                      id         = factor(rep(seq_along(labels), each = length(at))),
                      label      = rep(labels, each = length(at)))

    if (isTRUE(add_approx)) {
        num_res <- get(paste(which, "distribution", sep = "."))(d, at, elementwise = FALSE, drop = FALSE)
        res[[paste0("num_", which)]] <- as.vector(t(num_res))
    }

    names(res) <- gsub("value$", which, names(res))
    return(res)
}

## Prepare long-format data.frame with score used for plotting
prepare_tinyplot_scorehessian <- function(d, at, which = c("score", "hessian"), add_approx = FALSE) {
    which  <- match.arg(which)
    labels <- params2labels(d)

    continuity <- if (all(is_continuous(d))) {
        "continuous"
    } else if (all(is_discrete(d))) {
        "discrete"
    } else {
        "mixed"
        stop("mixed distribution not yet implemented")
    }

    ## Helper function; evaluate score function for all distributions 'd'
    ## at one specific 'x', convert result into long-format data.frame.
    getdf <- function(x, d, labels) {
        mat <- get(which)(d, x, drop = FALSE) # Score or hessian matrix
        res <- data.frame(value      = as.vector(mat),
                          x          = x,
                          continuity = factor(rep(continuity, length(mat))),
                          parameter  = rep(colnames(mat),     each = nrow(mat)),
                          id         = factor(rep(seq_along(labels), times = ncol(mat))),
                          label      = rep(labels,                   times = ncol(mat)))

        ## Only take the parameters returned by the analytic solution. E.g.,
        ## Bernoulli has 'size' and 'p' but only 'p' is populated.
        if (isTRUE(add_approx)) {
            app <- get(paste(which, "distribution", sep = "."))(d, x, drop = FALSE)
            res$num_value <- as.vector(app[, colnames(mat), drop = FALSE])
        }
        return(res)
    }

    ## Calculate score one x 'at' a time
    res <- lapply(at, getdf, d = d, labels = labels)
    res <- do.call(rbind, res)

    ## Converting 'parameter' into factor with desired order
    p <- get_deriv_names(names(unclass(d)), expand = which == "hessian")
    res$parameter <- factor(res$parameter, levels = p)

    names(res) <- gsub("value$", which, names(res))
    return(res)
}


