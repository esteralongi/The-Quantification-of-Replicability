# fig1_two_scenarios.R

sigma <- 1
eps   <- 0.24
m0    <- 0;  A2 <- 1
mlog  <- log(0.5); slog <- 0.50
Tdraw <- 40000
mu    <- 0.5;  sdev <- 0.32
col_meta <- "#2a78d6"; col_study <- "#1baf7a"

rescale <- function(x) mu + (x - mean(x)) * sdev / sqrt(mean((x - mean(x))^2))

# posterior of (beta, tau)
beta_grid <- seq(-1.5, 2.5, length.out = 401)
tau_grid  <- seq(0.005, 2.5, length.out = 500)
G <- expand.grid(beta = beta_grid, tau = tau_grid)

grid_post <- function(y, vv) {
  ll <- 0
  for (s in seq_along(y)) {
    V  <- G$tau^2 + vv[s]
    ll <- ll - 0.5 * log(V) - 0.5 * (y[s] - G$beta)^2 / V
  }
  lp <- dnorm(G$beta, m0, sqrt(A2), log = TRUE) + dlnorm(G$tau, mlog, slog, log = TRUE)
  w <- exp(ll + lp - max(ll + lp)); w / sum(w)
}
draw_hyper <- function(w, Tn = Tdraw) {
  idx <- sample.int(nrow(G), Tn, replace = TRUE, prob = w)
  list(beta = G$beta[idx], tau = G$tau[idx])
}
draw_study <- function(h, y, Z, vv) {
  t2  <- h$tau^2
  wsh <- outer(t2, vv, function(a, b) a / (a + b))
  m   <- sweep(wsh, 2, y, `*`) + (1 - wsh) * h$beta
  sdc <- sqrt(1 / outer(1 / t2, 1 / vv, `+`))
  m + sdc * Z
}
meta_summary <- function(y, vv) {
  w <- grid_post(y, vv); c(E_beta = sum(w * G$beta), E_tau = sum(w * G$tau))
}
match_meta <- function(y, target, vv) {
  f <- function(p) {
    y2 <- mean(y) + p[1] + exp(p[2]) * (y - mean(y))
    sum((meta_summary(y2, vv) - target)^2)
  }
  p <- optim(c(0, 0), f, control = list(reltol = 1e-12))$par
  mean(y) + p[1] + exp(p[2]) * (y - mean(y))
}

# scenarios
pop_normal  <- function(S) rescale(rnorm(S))
pop_mixture <- function(S, centers, n_low, sd_within = 0.15) {
  high <- rep(c(0, 1), c(n_low, S - n_low))
  rescale(ifelse(high == 1, centers[2], centers[1]) + rnorm(S, 0, sd_within))
}
set.seed(26)
invisible(pop_mixture(6, centers = c(-1, 1), n_low = 3))
y_C <- pop_mixture(6, centers = c(-2, 1), n_low = 2)
set.seed(70); y_A <- pop_normal(6)

n_A <- numeric(6); n_A[order(y_A)] <- c(100, 400, 250, 300, 150, 400)
n_C <- numeric(6); n_C[order(y_C)] <- c(400, 300, 100, 150, 200, 200)
v_A <- (2 * sigma / sqrt(n_A))^2
v_C <- (2 * sigma / sqrt(n_C))^2
y_C2 <- match_meta(y_C, meta_summary(y_A, v_A), v_C)

configs <- list(A = y_A, B = y_C2)
vvl     <- list(A = v_A, B = v_C)

# posterior draws
S     <- 6
posts <- lapply(names(configs), function(nm) grid_post(configs[[nm]], vvl[[nm]]))
names(posts) <- names(configs)
Z    <- matrix(rnorm(Tdraw * S), Tdraw, S)
znew <- rnorm(Tdraw)
h1   <- draw_hyper(posts[[1]])
dr   <- lapply(names(configs), function(nm) {
  h <- draw_hyper(posts[[nm]])
  list(beta = h$beta, tau = h$tau, bs = draw_study(h, configs[[nm]], Z, vvl[[nm]]))
})
names(dr) <- names(configs)
for (nm in names(dr)) dr[[nm]]$pbeta <- sum(posts[[nm]] * (G$beta > eps))

# numbers for the text
cat("\n--- P(beta > eps | y): exact (grid) and from the draws ---\n")
print(round(rbind(exact = sapply(posts, function(w) sum(w * (G$beta > eps))),
                  draws = sapply(dr, function(d) mean(d$beta > eps))), 4))
cat("\n--- tau: posterior mean (sd) ---\n")
print(round(sapply(dr, function(d) c(mean = mean(d$tau), sd = sd(d$tau))), 3))
for (nm in names(dr)) {
  o <- order(colMeans(dr[[nm]]$bs))
  cat("\nScenario", nm, "(studies from the lowest to the highest posterior mean)\n")
  print(round(rbind(n = round((2 * sigma)^2 / vvl[[nm]])[o],
                    post_mean = colMeans(dr[[nm]]$bs)[o],
                    P_rel = colMeans(dr[[nm]]$bs > eps)[o]), 3))
}

plot_fig1 <- function(dr, panels = c("A", "B"),
                      xlim = c(-0.6, 1.6), xextra = 0.35, yextra = 1.3) {
  x    <- seq(xlim[1], xlim[2], length.out = 512)
  dens <- function(z) density(z, from = xlim[1], to = xlim[2], n = 512)$y
  dmax <- max(sapply(dr, function(d) max(apply(d$bs, 2, dens))))
  xr   <- xlim[2] + xextra
  op <- par(mfrow = c(length(dr), 1), mar = c(3.4, 3.8, 0.9, 0.8),
            mgp = c(2.1, 0.6, 0))
  on.exit(par(op))
  r2 <- function(p) sprintf("%.2f", floor(p * 100 + 0.5 + 1e-9) / 100)
  for (j in seq_along(dr)) {
    d  <- dr[[j]]; S <- ncol(d$bs)
    id <- order(colMeans(d$bs))
    plot(NA, xlim = c(xlim[1], xr), ylim = c(0, yextra * dmax), xlab = "effect",
         ylab = "posterior density", bty = "l", las = 1,
         xaxt = "n", yaxt = "n")
    # panel letter
    mtext(panels[j], side = 3, line = -0.2, at = grconvertX(0.01, "nfc", "user"),
          adj = 0, font = 2, cex = 1)
    axis(1, at = seq(-0.5, 1.5, 0.5))
    axis(2, at = pretty(c(0, dmax)), las = 1)
    abline(v = eps, col = "grey30", lty = 3, lwd = 1.3)
    mtext(expression(epsilon), side = 1, at = eps, line = 0.1, cex = 0.8, col = "grey30")
    for (s in seq_len(S)) lines(x, dens(d$bs[, s]), col = adjustcolor(col_study, 0.85), lwd = 1.3)
    lines(x, dens(d$beta), col = col_meta, lwd = 3.5)
    lab <- c(lapply(seq_len(S), function(k) bquote(P(beta[.(k)] > epsilon ~ "|" ~ y) ==
                                                     .(r2(mean(d$bs[, id[k]] > eps))))),
             list(bquote(P(beta > epsilon ~ "|" ~ y) == .(r2(d$pbeta)))))
    yy <- seq(1.24 * dmax, 0.32 * dmax, length.out = length(lab))
    for (k in seq_along(lab))
      text(xr, yy[k], lab[[k]], adj = c(1, 0.5), cex = 0.7,
           col = if (k <= S) "#0f6e4a" else col_meta)
  }
}

plot_fig1(dr)
dir.create("figures", showWarnings = FALSE)
pdf("figures/fig1_two_scenarios.pdf", width = 4.1, height = 4.5)
plot_fig1(dr)
dev.off()