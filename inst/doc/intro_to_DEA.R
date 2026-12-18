## ----setup, include = FALSE---------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>", fig.width = 6, fig.height = 4)
library(DEA)

## -----------------------------------------------------------------------------
data(charnes1981)
x <- charnes1981[, paste0("x", 1:5)]
y <- charnes1981[, paste0("y", 1:3)]

dea(x, y, rts = "crs", orientation = "in")

## -----------------------------------------------------------------------------
sim <- dea_sim(n = 150, p = 2, q = 1, returns = 0.9, seed = 1)
sim

## -----------------------------------------------------------------------------
fit <- dea(sim$x, sim$y, rts = "vrs", orientation = "in")
fit

## -----------------------------------------------------------------------------
head(peers(fit), 4)
head(slacks(fit), 4)

## -----------------------------------------------------------------------------
rho <- dea_sbm(sim$x, sim$y, rts = "vrs")
c(radial = mean(fit$eff), sbm = mean(rho$eff))
all(rho$eff <= fit$eff + 1e-8)

## -----------------------------------------------------------------------------
ddf <- dea_ddf(sim$x, sim$y, direction = "both", rts = "vrs")
summary(ddf$beta)

## -----------------------------------------------------------------------------
b_in <- dea_ddf(sim$x, sim$y, direction = "in", rts = "vrs")
max(abs(b_in$beta - (1 - fit$eff)))

## -----------------------------------------------------------------------------
rdm <- dea_ddf(sim$x, sim$y, direction = "range", rts = "vrs")
range(rdm$beta)

## the same fit on data shifted into negative territory
shifted <- dea_ddf(sim$x - 3, sim$y - 1, direction = "range", rts = "vrs")
max(abs(shifted$beta - rdm$beta))

## -----------------------------------------------------------------------------
n <- nrow(sim$x)
later <- dea_sim(n, p = 2, q = 1, returns = 0.9, seed = 2)
m <- dea_malmquist(rbind(sim$x, later$x * 0.95), rbind(sim$y, later$y * 1.08),
                   id = rep(seq_len(n), 2), period = rep(c(2023, 2024), each = n))
m

## -----------------------------------------------------------------------------
dea_rts(x, y, orientation = "out")

## -----------------------------------------------------------------------------
dea_rts_test(sim$x, sim$y, orientation = "out", B = 200, seed = 1,
             progress = FALSE)

## -----------------------------------------------------------------------------
c(mean_estimate = mean(fit$eff), mean_truth = mean(sim$theta))

## -----------------------------------------------------------------------------
set.seed(1)
b <- dea_boot(fit, B = 100, seed = 1, progress = FALSE)
b

## -----------------------------------------------------------------------------
s <- dea_subsample(fit, m = 50, B = 200, seed = 1, progress = FALSE)
s

## -----------------------------------------------------------------------------
set.seed(3)
z  <- runif(150)
mu <- 0.1 + 0.6 * z
e  <- vapply(mu, function(m) { repeat { v <- rnorm(1, m, 0.15); if (v > 0) return(v) } },
             numeric(1))
y_obs <- sim$y * sim$phi / (1 + e)   # frontier output, pulled back by 1 + e

fo <- dea(sim$x, y_obs, rts = "vrs", orientation = "out", slack = FALSE)
dea_reg(fo, data.frame(z = z), L1 = 50, L2 = 200, seed = 1, progress = FALSE)

## -----------------------------------------------------------------------------
c(`1 in, 1 out` = dea_rate(1, 1, "vrs"),
  `2 in, 2 out` = dea_rate(2, 2, "vrs"),
  `4 in, 4 out` = dea_rate(4, 4, "vrs"))

## -----------------------------------------------------------------------------
dea_rate(5, 3, "crs")

## -----------------------------------------------------------------------------
ben <- dea_cross(x, y, secondary = "benevolent")
summary(ben)

## -----------------------------------------------------------------------------
agg <- dea_cross(x, y, secondary = "aggressive")
range(ben$eff - agg$eff)

## -----------------------------------------------------------------------------
fr  <- dea(x, y, rts = "crs", orientation = "in")
lad <- dea_ladder(fr, which.min(fr$eff))
summary(lad)

## -----------------------------------------------------------------------------
x_out <- rbind(sim$x, c(0.05, 0.05))
y_out <- rbind(sim$y, max(sim$y))
moved <- function(f) mean(abs(f(x_out, y_out)$eff[1:150] - f(sim$x, sim$y)$eff))

c(fdh         = moved(function(x, y) dea(x, y, rts = "fdh", slack = FALSE)),
  order_m     = moved(function(x, y) dea_orderm(x, y, m = 25)),
  order_alpha = moved(function(x, y) dea_orderalpha(x, y, alpha = 0.95)))

## -----------------------------------------------------------------------------
w  <- c(1.4, 0.9, 2.1, 1.2, 1.0)   # one price list, faced by every site
ce <- dea_cost(x, y, w, rts = "crs")
ce

## -----------------------------------------------------------------------------
sum(ce$technical > 1 - 1e-9)   # technically efficient
sum(ce$eff == 1)               # and allocatively efficient too

## -----------------------------------------------------------------------------
fit <- dea(x, y, rts = "crs", orientation = "in", multipliers = TRUE)
round(head(multipliers(fit), 4), 4)

## -----------------------------------------------------------------------------
floors <- do.call(c, lapply(1:5, function(i)
  wr_bound("v", i, lower = 0.05 / mean(x[[i]]))))
restricted <- dea_wr(x, y, floors, rts = "crs")
c(free = sum(fit$eff == 1), restricted = sum(restricted$eff == 1))
all(restricted$eff <= fit$eff + 1e-9)

