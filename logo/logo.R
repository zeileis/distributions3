## Load required packages
library("ggplot2")
library("colorspace")
library("hexSticker")
library("showtext")
library("dplyr")
library("gamlss2")
library("gamlss.dist")

## Add a Google font to use in the logo text
font_add_google(name = "Source Code Pro", family = "sourcecode")

## Enable automatic use of showtext for better font rendering
showtext_auto()


d <- SinhArcsinhR(mu = c(-4.3, 0, 4.3),
                  sigma = c(1, 2.4, 1.5),
                  nu = c(1, 0, -0.5),
                  tau = c(0.5, 0.8, 0.4))
## mu: location, sigma: scale, nu: skewness, tau: heaviness
k <- length(d)
x <- seq(-11.5, 11.5, length.out = 400)
dens <- t(pdf(d, x))

## Prepare color palette
#old# col <- sequential_hcl(k, h = c(180, 90), c = c(60, 15), l = c(75, 99), power = c(2, 1.5), rev = TRUE)
col <- sequential_hcl(k, h = c(10, 90), c = c(120, 50), l = c(50, 98), power = 1, rev = TRUE)

matplot(x, dens, type = "l", col = col, lwd = 2, lty = 1)


## Prepare basic plot
p <- ggplot() + theme_void()

for (j in 1:k) {
  dfj <- data.frame(x = x, y = dens[,j])
  p <- p + geom_line(
    data = dfj,
    aes(x = x, y = y),
    color = col[j],
    linewidth = 0.8, ## Adjust thickness as you like
    inherit.aes = FALSE
  )
}



## Create the hex sticker with customized layout and fonts
sargs <- list(
  subplot = p,
  package = "distributions3",
  p_size = 37,
  p_fontface = "bold",
  p_color = "white",
  s_width = 1.9,
  s_height = 0.88,
  s_x = 1,
  s_y = 1.3,
  p_x = 1,
  p_y = 0.71,
  h_color = col[length(col)],
  h_fill = hcl(290, 10, 4), #old# hcl(250, 60, 35)
  h_size = 1.5,
  l_alpha = 0.4,
  dpi = 600,
  spotlight = FALSE #old# TRUE
)

## logo version with spotlight
set.seed(403)
s_logo <- do.call("sticker", sargs)

## sticker version with URL
sargs <- c(sargs, list(
  url = "https://zeileis.github.io/distributions3/",
  u_size = 8,
  u_color = "white",
  u_x = 0.99,
  u_y = 0.08,
  filename = "distributions3_sticker.png"
))
set.seed(403)
s_sticker <- do.call("sticker", sargs)


## Write to SVG; the scaling here is off, only used
## to steal the 'distributions3' font for the wide logo
#ggsave("distributions3_sticker.svg", plot = s_sticker,
#       width = 15, height = 15, units = "in")
