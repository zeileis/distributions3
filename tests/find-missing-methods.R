#!/usr/bin/Rscript

## Find distributions defined in distributions3, expecting
## all constructor functions start with an upper case letter.
## Removing a series of defined functions (exclude, see below).
ns      <- ls(getNamespace("distributions3"))
distr   <- grep("^[A-Z].*", ns, value = TRUE)
exclude <- c("GeomAuc", "SinhArcsinh_z_moment", "StatAuc")
distr   <- distr[!distr %in% exclude]

## Check where method is missing
missing_method <- function(cls, fun) {
    x <- tryCatch(getFromNamespace(paste(fun, cls, sep = "."), getNamespace("distributions3")),
                  error = function(e) return(FALSE))
    !is.function(x)
}

## Check if we have autotest config
missing_autoconfig <- function(cls, dir = "autotest-config") {
    f <- file.path(dir, paste0(cls, ".yaml"))
    !file.exists(f)
}

res <- data.frame(distribution = distr,
                  no_score    = sapply(distr, missing_method, fun = "score"),
                  no_hessian  = sapply(distr, missing_method, fun = "hessian"),
                  no_mean     = sapply(distr, missing_method, fun = "mean"),
                  no_variance = sapply(distr, missing_method, fun = "variance"),
                  no_skewness = sapply(distr, missing_method, fun = "skewness"),
                  no_kurtosis = sapply(distr, missing_method, fun = "kurtosis"),
                  no_config   = sapply(distr, missing_autoconfig))
res <- as.matrix(res[, -1])


## Distributions where we have everything already
good <- which(apply(res, 1L, function(x) all(!x))) |> names()
message("All fine:")
message(sprintf("- [x] %s\n", good))

## No autoconfig yet
cnf <- which(res[, "no_config"]) |> names() |> sort()
message("\nMissing autoconfig")
message(sprintf("- [ ] %s\n", cnf))

## Distributions where score/hessian is missing
sh <- which(apply(res[, c("no_score", "no_hessian")], 1L, function(x) any(x))) |> names() |> sort()
message("\nMissing score/hessian")
message(sprintf("- [ ] %s\n", sh))

## Distributions where mean is missing
sm <- which(res[, "no_mean"]) |> names() |> sort()
message("\nMissing mean")
message(sprintf("- [ ] %s\n", sm))

## Distributions where mean is missing
sv <- which(res[, "no_variance"]) |> names() |> sort()
message("\nMissing variance")
message(sprintf("- [ ] %s\n", sv))

## Distributions where mean is missing
ssk <- which(res[, "no_skewness"]) |> names() |> sort()
message("\nMissing skewness")
message(sprintf("- [ ] %s\n", ssk))

## Distributions where mean is missing
sk <- which(res[, "no_kurtosis"]) |> names() |> sort()
message("\nMissing kurtosis")
message(sprintf("- [ ] %s\n", sk))
