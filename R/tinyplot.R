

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
#'        tinyplot graphics. By default (`NULL`) [distributions3::type_pdf] is used.
#' @param dodge logical or single numeric value in `[0, 1.0]`. Used for plotting
#'        stems for discrete cases, defaulting to `TRUE` (equivalent to `dodge = 0.5`).
#'        `FALSE` suppresses the stems, numeric values allow to adjust the dodging.
#' @param ref logical. Should horizontal reference lines be plotted?
#' @param ref_col,ref_lwd,ref_lty color, line width, and line style of the reference lines
#'        used for plotting if `ref = TRUE`.
#' @param legend logical. Should the legend be plotted?
#' @param ltitle `NULL` or character, used as legend title for tinyplot based plots.
#' @param col `NULL` or a set of colors used for plotting.
#' @param plot if `TRUE` (default) the results are plotted using tinyplot (if installed)
#'        or R base graphics. When set `FALSE` no plot is created, but the data set
#'        used for plotting is returned. Can be set to `"base"` or `"tinyplot"` to
#'        force using base graphics or tinyplot.
#' @param facet.args `NULL` or list forwarded to tinyplot (only used for tinyplot based plots).
#'
#' @export
plot.distribution <- function(x, which = c("pdf", "cdf", "score", "hessian"),
                              xlim = NULL, ylim = NULL,
                              xlab = NULL, ylab = NULL, main = NULL,
                              type = NULL, dodge = TRUE,
                              ref = TRUE, ref_col = "gray50", ref_lwd = 2, ref_lty = 3,
                              legend = TRUE, ltitle = NULL,
                              col = NULL, plot = TRUE, facet.args = NULL, ...) {

    ## Input/sanity checks
    which <- match.arg(which)
    ref   <- as.logical(ref)[1L]
    plot  <- if (is.character(plot)) match.arg(tolower(plot), c("base", "tinyplot")) else as.logical(plot[1L])
    dodge <- if (is.numeric(dodge)) dodge[1L] else as.logical(dodge)[1L]
    stopifnot(
        "argument 'plot' must evaluate to TRUE, FALSE, \"base\" or \"tinyplot\"" =
            isTRUE(plot) || isFALSE(plot) || plot %in% c("base", "tinyplot"),
        "argument 'facet.args' must be NULL or list" = is.null(facet.args) || is.list(facet.args),
        "argument 'dodge' must evaluate to TRUE, FALSE, or single numeric" =
            isTRUE(dodge) || isFALSE(dodge) || (is.numeric(dodge) && length(dodge) == 1L),
        "argument 'dodge', when set to numeric, must be in the range [0, 1.0]" =
            is.logical(dodge) || (dodge >= 0 && dodge <= 1),
        "argument 'ref' must evaluate to TRUE or FALSE" = isTRUE(ref) || isFALSE(ref)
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

    ## x limits
    if (is.null(xlim)) {
        s <- support(x, drop = FALSE)
        s <- c(min(s[, 1], na.rm = TRUE), max(s[, 2], na.rm = TRUE))

        q <- quantile(x, probs = c(0.001, 0.999), elementwise = FALSE, drop = FALSE)
        q <- c(min(q[, 1], na.rm = TRUE), max(q[, 2], na.rm = TRUE))

        xlim <- matrix(c(s, q), ncol = 2, byrow = TRUE)
        xlim <- apply(xlim, MARGIN = 2, function(x) min(x[is.finite(x)]))
    }

    ## Sequence where to evaluate the distribution(s)
    at <- if (dist_type == "discrete") {
        seq.int(xlim[1], xlim[2], by = 1L)
    } else {
        seq(xlim[1], xlim[2], length.out = 201)
    }

    ## Calculating dodge distance
    dodge <- if (isTRUE(dodge)) 0.75 else dodge
    if (is.numeric(dodge)) {
        dodge <- if (length(x) == 1) 0.1 else min(diff(at)) * dodge / (length(x) - 1)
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
    if (requireNamespace("tibble", quietly = TRUE)) data <- tibble::as_tibble(data)

    ## Axis labels
    if (is.null(xlab)) xlab <- NA
    if (is.null(ylab)) ylab <- which

    ## Setting up ylim. For CDF we, by default, go for [0, 1] if specified
    ## otherwise and the cdf() returned no values outside [0, 1]. For pdf
    ## we put the lower limit to 0 (or the minimum of what pdf() returned)
    if (is.null(ylim)) {
        ylim <- if (which == "cdf") {
            c(min(0, min(data[[which]], na.rm = TRUE)),
              max(1, max(data[, grep(which, names(data), value = TRUE)], na.rm = TRUE)))
        } else if (which == "pdf") {
            c(min(0, min(data[[which]], na.rm = TRUE)),
              max(data[, grep(which, names(data), value = TRUE)], na.rm = TRUE))
        }
    }

    ## Setting up shared/common plotting arguments
    args <- list(xlim   = xlim,   ylim  = ylim,
                 xlab   = xlab,   ylab  = ylab,
                 main   = main,   col   = col,
                 type   = type,   dodge = dodge,
                 ref = ref, ref_col = ref_col, ref_lwd = ref_lwd, ref_lty = ref_lty,
                 legend = legend, ltitle = ltitle,
                 facet.args = facet.args)

    ## Setting up return object 
    attr(data, "plotargs") <- args
    class(data) <- c("distributions3_plt", class(data))

    ## Calling functions creating the plots
    if (!isFALSE(plot)) plot(data, plot = plot, ...)

    invisible(data)
}

#' @export
print.distributions3_plt <- function(x, ...) {
    cat("Distribution plot object\n")
    cat("- main:  ", attr(x, "plotargs")$main, "\n")
    cat("- which: ", names(x)[1L], "\n")
    cat("- Number of distributions: ", nlevels(x$id), "\n")
    print(as.data.frame(x))
}

#' @export
plot.distributions3_plt <- function(x, plot = TRUE, ...) {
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
    invisible(do.call(FUN, c(list(data = as.data.frame(x)), args, list(...))))
}

#' @export
as.data.frame.distributions3_plt <- function(x, ...) {
    ## Removing plot arguments attribute and additional class
    attr(x, "plotargs") <- NULL
    class(x) <- setdiff(class(x), "distributions3_plt")
    return(x)
}

#' @exportS3Method tinyplot::tinyplot distribution
tinyplot.distribution <- function(x, which = c("pdf", "cdf", "score", "hessian"),
                              xlim = NULL, ylim = NULL,
                              xlab = NULL, ylab = NULL, main = NULL,
                              type = NULL, legend = NULL, col = NULL, plot = TRUE, ...) {

    which <- match.arg(which)
    plot  <- as.logical(plot[1L])
    stopifnot("argument 'plot' must evaluate to TRUE or FALSE" = isTRUE(plot) || isFALSE(plot))

    ## Forwarding call to plot.distribution with plot = FALSE ot plot = "tinyplot"
    cl       <- match.call()
    cl[[1L]] <- quote(plot)
    cl$plot  <- if (isTRUE(plot)) "tinyplot" else plot
    return(eval(cl, env = parent.frame()))
}



## Helper function for tinyplot based graphics
plot_distribution_tinyplot <- function(data,
                                       xlim = NULL, ylim = NULL,
                                       xlab = NA, ylab = NA, main = NULL,
                                       lwd = NULL, lty = 1, type = NULL, draw = NULL, dodge = 0.1,
                                       ref = TRUE, ref_col = 1, ref_lwd = 2, ref_lty = 3,
                                       legend = TRUE, ltitle = NULL, formula = NULL,
                                       nmax = 10L,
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
        facet.args <- list(free = TRUE, labeller = if (nx <= nmax) lab_fn else NULL)
    } else {
        if (!"free" %in% names(facet.args))     facet.args$free     <- TRUE
        if (!"labeller" %in% names(facet.args) && nx <= nmax) facet.args$labeller <- lab_fn
    }
    legend <- if (!isFALSE(legend) && nx <= nmax) {
        c(as.list(legend), labeller = lab_fn, title = ltitle)
    } else {
        c(as.list(legend), labeller = NULL, title = "index")
    }

    ## Setting up dodging (only if continuous AND number of distributions is > 1),
    ## height of reference lines if requested, as well as the default tinyplot plot type.
    if (!isFALSE(dodge)) {
        dodge <- if (identical(levels(data$continuity), "continuous") || nlevels(data$id) == 1) 0 else dodge
    }
    lwd   <- if (is.null(lwd) && identical(levels(data$continuity), "discrete")) 1 else lwd
    href  <- if (!ref) NULL else switch(which, "pdf" = 0, "cdf" = 0:1, NULL)
    type  <- if (is.null(type)) type_pdf(dodge = dodge) else type

    ## Default 'draw' method: reference lines via base graphics, drawn per facet
    ## underneath the foreground. Using tinyplot_add() here fails with free facets.
    ## Stems are drawn by type_pdf() itself.
    if (is.null(draw) && !is.null(href)) {
        draw <- bquote(graphics::abline(h = .(href), col = .(ref_col), lwd = .(ref_lwd), lty = .(ref_lty)))
    }

    ## Adjusting x limits to give enough room for dodging
    xlim <- xlim + c(-1, 1) * dodge

    ## Plotting; the default type_pdf() is handling discrete, continuous, mixed distributions
    env <- environment()
    args <- c(list(x = formula,
                   data = data,     facet = facet,
                   type   = type,  main = main,
                   legend = legend, facet.args = facet.args,
                   xlim   = xlim,   ylim = ylim,
                   xlab   = xlab,   ylab = ylab,
                   lwd    = lwd,    theme = theme,
                   draw   = draw), list(...))
    do.call(tinyplot::tinyplot, args)

    ## Adding numeric approximations?
    if (paste0("num_", which) %in% names(data)) {
        ## TODO: tinyplot_add(..., col = "gray50") clashes ('col' matching multiple arguments) bug?
        ##       ... only if I go via plot(), not via tinyplot()???
        ##num_col <- if (is.null(list(...)$num_col)) "gray50" else list(...)$num_col
        num_lwd <- if (is.null(list(...)$num_lwd)) 2 else list(...)$num_lwd
        num_lty <- if (is.null(list(...)$num_lty)) 3 else list(...)$num_lty
        formula[[2L]] <- str2lang(paste0("num_", which))
        tinyplot::tinyplot_add(formula, data = data, facet = facet, type = "l", legend = FALSE,
                               palette = "Blues", lwd = num_lwd, lty = num_lty, facet.args = facet.args)
    }

}


## Helper function for base plot graphics
plot_distribution_base <- function(data,
                                   xlim = NULL, ylim = NULL,
                                   xlab = NA, ylab = NA, main = NULL,
                                   col = NULL, lty = 1L, lwd = 2L, pch = 1, cex = 1,
                                   type = NULL, dodge = 0.1, nmax = 10L,
                                   ref = TRUE, ref_col = 1, ref_lwd = 2, ref_lty = 3,
                                   legend = TRUE, ...) {

    if (isTRUE(legend)) legend <- "topleft"    ## Default legend position
    if (isFALSE(legend)) legend <- NULL        ## To be in line with tinyplot method
    which <- names(data)[1L]                   ## Main variable (i.e., 'which')

    if (is.null(col)) col <- hcl.colors(nlevels(data$id), "ag_Sunset")

    ## Setting up vector for the legend
    lab_map<- which(!duplicated(data$id))
    lab_map <- setNames(data$label[lab_map], data$id[lab_map])


    ## Plot type
    if (all(data$continuity == "continuous")) {
        ## Helper function for ref_ing 
        plotfun <- function(d, ylab) {
            ## Restructuring data set
            tmp <- split(d, d$label)
            x   <- tmp[[1L]]$x
            n   <- sapply(tmp, function(x) x$label[1L])
            p   <- do.call(cbind, lapply(setNames(tmp, n), function(x) x[, which]))

            ## ylim null? Take range
            if (is.null(ylim)) ylim <- range(d[, grep(which, names(d), value = TRUE)], na.rm = TRUE)

            ## Plotting: base plot, adding horizontal reference lines, add matplot
            plot(NA, xlim = xlim, ylim = ylim, main = main, xlab = xlab, ylab = ylab)

            ## Reference lines
            if (ref && which %in% c("pdf", "cdf")) {
                abline(h = if (which == "pdf") 0 else 0:1, col = ref_col, lty = ref_lty, lwd = ref_lwd)
            }

            ## Adding 'results'
            matplot(x, p, type = type, lty = lty, lwd = lwd, add = TRUE, col = col)

            ## Adding legend
            if (!is.null(legend)) {
                legend(legend, legend = lab_map, col = col, lty = lty, lwd = lwd, bty = "n", inset = c(0, 0.05))
            }

            ## Adding numeric approximations?
            if (paste0("num_", which) %in% names(d)) {
                num_col <- if (is.null(list(...)$num_col)) "gray50" else list(...)$num_col
                num_lwd <- if (is.null(list(...)$num_lwd)) 2 else list(...)$num_lwd
                num_lty <- if (is.null(list(...)$num_lty)) 3 else list(...)$num_lty
                for (rec in tmp) {
                    lines(x = x, y = rec[[paste0("num_", which)]],
                          col = num_col, lwd = num_lwd, lty = num_lty)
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
        offset <- if (nx <= nmax) (seq_len(nx) - mean(seq_len(nx))) * dodge else numeric(nx)

        ## Helper functions for plotting
        plot_stems <- function(i) {
            lines(tmp[[i]]$x + offset[i], tmp[[i]][[which]], type = "h", col = col[i],
                  lwd = lwd[i], lty = lty[i])
        }
        plot_points <- function(i) {
            points(tmp[[i]]$x + offset[i], tmp[[i]][[which]], col = col[i],
                   pch = pch[i], cex = cex[i])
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
    }
}


## TODO: Needs to be adjusted for 'Empirical'
## Auxilary function creating the labels for the plot legend
params2labels <- function(d, digits = 3L) {
    x <- apply(as.matrix(d), MARGIN = 2L, function(y) format(y, digits = digits))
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
                          parameter  = factor(rep(colnames(mat),     each = nrow(mat))),
                          id         = factor(rep(seq_along(labels), times = ncol(mat))),
                          label      = rep(labels,                   times = ncol(mat)))
        if (isTRUE(add_approx)) res$num_value <- as.vector(get(paste(which, "distribution", sep = "."))(d, x, drop = FALSE))
        return(res)
    }

    ## Calculate score one x 'at' a time
    res <- lapply(at, getdf, d = d, labels = labels)
    res <- do.call(rbind, res)

    names(res) <- gsub("value$", which, names(res))
    return(res)
}


