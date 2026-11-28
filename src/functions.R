library(matrixStats)
neg.log.epsilon <- 52 * log(2) # ~ 36

rmvnorm <- function(n = 1, mean, sigma) {
  p <- nrow(sigma)
  R <- chol(sigma, pivot = TRUE)
  R <- R[, order(attr(R, "pivot")), drop = FALSE]
  Z <- matrix(rnorm(n * p), nrow = p, ncol = n)
  res <- t(crossprod(R, Z) + mean)
  return(res)
}

ldmvnorm <- function(x, mean = rep(0, length(x)), sigma) {
  p <- length(x)
  chol_sigma <- chol(sigma)
  log_det_sigma <- 2 * sum(log(diag(chol_sigma)))
  diff <- x - mean
  z <- backsolve(chol_sigma, diff, transpose = TRUE)
  qf <- crossprod(z)[1, 1]
  ld <- -0.5 * (qf + p * log(2 * pi) + log_det_sigma)
  return(ld)
}

vec <- function(x) {
  t(t(as.vector(x)))
}

bdiag <- function(...) {
  lmat <- list(...)
  nrs <- sapply(lmat, nrow)
  ncs <- sapply(lmat, ncol)
  nr <- sum(nrs)
  nc <- sum(ncs)
  M <- matrix(0, nr, nc)
  prevr <- 1
  prevc <- 1
  for (j in seq_along(lmat)) {
    nxtr <- prevr + nrs[j] - 1
    nxtc <- prevc + ncs[j] - 1
    M[prevr:nxtr, prevc:nxtc] <- lmat[[j]]
    prevr <- nxtr + 1
    prevc <- nxtc + 1
  }
  return(M)
}

ldet <- function(M) {
  determinant(M, logarithm = TRUE)$modulus[1]
}

catn <- function(s) {
  cat(deparse(substitute(s)), s, "\n")
}

lse2 <- function(x, y) {
  if (is.infinite(x)) return(y)
  m <- max(x, y)
  d <- m - min(x, y)
  if (!is.na(d) & !is.nan(d)) {
    if (d > neg.log.epsilon) return(m)
  } else {
    return(y)
  }
  m + log(1 + exp(-d))
}

lse <- function(l) Reduce(lse2, l)

chol_solve <- function(C, v) {
  backsolve(C, backsolve(C, v, transpose = TRUE))
}

dt.scaled <- function(x, nu, mu, s, log = TRUE) {
  dt((x - mu) / s, nu, log = TRUE) - log(s)
}

dinvgamma <- function(x, shape, scale, log = FALSE) {
  log_den <- shape * log(scale) - lgamma(shape) - (shape + 1) * log(x) - scale / x
  den <- if (log) log_den else exp(log_den)
  return(den)
}

dinvchisq <- function(x, df, scale, log = FALSE) {
  shape <- df / 2
  return(dinvgamma(x, shape, (df * scale) / 2, log = log))
}

rinvchisq <- function(n, df, scale) {
  x <- rchisq(n, df)
  x <- (df * scale) / x
  return(x)
}

create_prior_cov <- function(psi, lam, h, ny, decay = "exponential") {
  # h is num harmonics; ny is num years
  if (decay == "exponential") phi <- psi * exp(lam * (1 - (1:h)))
  if (decay == "power") phi <- psi * (h - (1:h) + 1)^lam
  D <- diag(phi)
  Dc <- D - tcrossprod(phi) / sum(phi) # condition on sum(param) = 0
  Dk <- kronecker(diag(2 * (ny - 1)), Dc[-h, -h, drop = FALSE])
  return(Dk)
}

compute_Ezlogq <- function(y, X, th, s2, nu) {
  # use this for Elogq when k > 1
  k <- dim(th)[2]
  at <- (nu + 1) / 2
  sapply(1:k, function(j) {
    bt <- nu / 2 + (y - X %*% th[, j])^2 / (2 * s2[j])
    digamma(at) - log(bt)
  })
}

compute_Elogq <- function(y, X, th, s2, nu) {
  # for k = 1 only
  at <- (nu + 1) / 2
  bt <- nu / 2 + (y - X %*% th)^2 / (2 * s2)
  digamma(at) - log(bt)
}

bernstein <- function(j, k, t) {
  choose(k - 1, j - 1) * t^(j - 1) * (1 - t)^(k - j)
}

compute_p_z <- function(t, k) {
  n <- length(t)
  p_z <- matrix(0, n, k)
  for (j in 1:k) {
    p_z[, j] <- bernstein(j, k, t)
  }
  return(p_z)
}

compute_p_z_disc <- function(t, k) {
  n <- length(t)
  is <- 1:n
  p_z <- sapply(1:k, function(j) choose(is, j - 1) * choose(n - is, k - j) / choose(n, k - 1))
  return(p_z)
}

compute_p_z_zm1 <- function(t, n, k) {
  p_z_zm1 <- matrix(0, n - 1, k)
  for (j in 1:k) {
    p_z_zm1[, j] <- ((1 - t[2:n]) / (1 - t[1:(n - 1)]))^(k - j) /
      (((1 - t[2:n]) / (1 - t[1:(n - 1)]))^(k - j) +
        (k - j) * (t[2:n] - t[1:(n - 1)]) / (1 - t[1:(n - 1)]) *
          ((1 - t[2:n]) / (1 - t[1:(n - 1)]))^(k - j - 1))
  }
  p_z_zm1[(n - 1), ] <- c(rep(0, k - 1), 1)
  return(p_z_zm1)
}

compute_p_z_zm1_nonID <- function(t, n, k) {
  p_z_zm1 <- array(0, dim = c(n - 1, k, k))
  ratio <- (1 - t[2:n]) / (1 - t[1:(n - 1)])
  for (j in 1:k) {
    for (h in j:k) {
      p_z_zm1[, j, h] <- choose(k - j, h - j) * (1 - ratio)^(h - j) * ratio^(k - h)
    }
  }
  p_z_zm1[, k, 1:(k - 1)] <- 0
  p_z_zm1[, k, k] <- 1
  return(p_z_zm1)
}

compute_p_z_zm1_geometric <- function(t, n, k, ps) {
  p_z_zm1 <- matrix(0, n - 1, k)
  for (j in 1:(k - 1)) {
    p_z_zm1[, j] <- ps[j]
  }
  p_z_zm1[(n - 1), ] <- c(rep(0, k - 1), 1)
  p_z_zm1[, k] <- 1
  return(p_z_zm1)
}

compute_p_z_zm1_disc <- function(n, k, p_z) {
  p_z_zm1 <- matrix(0, n - 1, k)
  p_z_zm1[, 1] <- p_z[2:n, 1] / p_z[1:(n - 1), 1]
  p_z_zm1[n - 1, 1] <- 0
  if (k > 2) {
    for (j in 2:(k - 1)) {
      p_z_zm1[, j] <- (rowSums(p_z[2:n, 1:j, drop = FALSE]) -
        rowSums(p_z[1:(n - 1), 1:(j - 1), drop = FALSE])) / p_z[1:(n - 1), j]
    }
  }
  p_z_zm1[, k] <- 1
  return(p_z_zm1)
}

compute_logp_z_zm1 <- function(p_z_zm1, n, k) {
  logp_z_zm1 <- array(-Inf, dim = c(n - 1, k, k))
  for (i in 1:(k - 1)) {
    logp_z_zm1[, i, i] <- log(p_z_zm1[, i])
    logp_z_zm1[, i, i + 1] <- log(1 - p_z_zm1[, i])
  }
  logp_z_zm1[is.na(logp_z_zm1)] <- -Inf
  logp_z_zm1[, k, k] <- 0
  return(logp_z_zm1)
}

compute_logp_z_zm1_nonID <- function(p_z_zm1, n, k) {
  logp_z_zm1 <- log(p_z_zm1)
  logp_z_zm1[is.na(logp_z_zm1)] <- -Inf
  logp_z_zm1[, k, k] <- 0
  return(logp_z_zm1)
}

compute_logp_y_z <- function(y, X, nu, theta, s2, intercept = TRUE, normal = FALSE) {
  k <- length(s2)
  if (intercept) {
    if (normal) {
      logp_y_z <- sapply(1:k, function(j) dnorm(x = y, mean = X * theta[j], sd = s2[j]^0.5, log = TRUE))
    } else {
      logp_y_z <- sapply(1:k, function(j) dt.scaled(y, nu, X * theta[j], s2[j]^0.5, log = TRUE))
    }
  } else {
    if (normal) {
      logp_y_z <- sapply(1:k, function(j) dnorm(x = y, mean = X %*% theta[, j, drop = FALSE], sd = s2[j]^0.5, log = TRUE))
    } else {
      logp_y_z <- sapply(1:k, function(j) dt.scaled(y, nu, X %*% theta[, j, drop = FALSE], s2[j]^0.5, log = TRUE))
    }
  }
  return(logp_y_z)
}

forward <- function(logp_y_z, logp_z_zm1) {
  n <- dim(logp_y_z)[1]
  k <- dim(logp_y_z)[2]
  logalpha <- matrix(0, n, k)
  logalpha[1, ] <- -Inf
  logalpha[1, 1] <- logp_y_z[1, 1]
  for (i in 2:n) {
    w <- logalpha[i - 1, ] + logp_z_zm1[i - 1, , ]
    logalpha[i, ] <- logp_y_z[i, ] + colLogSumExps(w)
  }
  return(logalpha)
}

backward <- function(logp_y_z, logp_z_zm1) {
  n <- dim(logp_y_z)[1]
  k <- dim(logp_y_z)[2]
  logbeta <- matrix(0, n, k)
  logbeta[n, ] <- 0
  for (i in (n - 1):1) {
    w <- logbeta[i + 1, ] + logp_y_z[i + 1, ] + t(logp_z_zm1[i, , ])
    logbeta[i, ] <- colLogSumExps(w)
  }
  return(logbeta)
}

compute_Ez <- function(logalpha, logbeta, logpy_k = NULL) {
  if (is.null(logpy_k)) {
    n <- dim(logalpha)[1]
    logpy_k <- lse(logalpha[n, ])
  }
  Ez <- exp(logalpha + logbeta - logpy_k)
  return(Ez)
}

compute_Ezzm1 <- function(logalpha, logbeta, logp_y_z, logp_z_zm1, logpy_k = NULL) {
  n <- dim(logalpha)[1]
  k <- dim(logp_y_z)[2]
  if (is.null(logpy_k)) {
    logpy_k <- lse(logalpha[n, ])
  }
  Ezzm1 <- array(dim = c(n - 1, k, k)) # n-1, zm1, z
  for (j in 1:k) {
    Ezzm1[, j, ] <- exp(sweep((logp_y_z[-1, ] + logp_z_zm1[, j, ] + logbeta[-1, ]),
                              1, (logalpha[-n, j] - logpy_k), "+"))
  }
  return(Ezzm1)
}

compute_prior <- function(k, theta, s2, Phi_inv, intercept = FALSE, dw = 6) {
  p <- dim(Phi_inv)[1]
  if (sum(Phi_inv) == 0) {
    Phi_inv <- matrix(1e-6, 1, 1)
  }
  if (!is.matrix(theta)) {
    theta <- matrix(theta, nrow = p, ncol = k)
  }
  if (length(s2) == 1) {
    s2 <- rep(s2, k)
  }

  logpr <- 0
  if (intercept || p <= dw) {
    ch <- chol(Phi_inv)
    Phi <- chol_solve(ch, diag(p))
    for (j in 1:k) {
      logpr <- logpr + ldmvnorm(x = theta[, j], mean = rep(0, p), sigma = s2[j] * Phi)
    }
  } else {
    up <- dw + 1
    Phi_inv_d <- Phi_inv[1:dw, 1:dw, drop = FALSE]
    Phi_inv_u <- Phi_inv[up:p, up:p, drop = FALSE]
    ch_d <- chol(Phi_inv_d)
    Phi_d <- chol_solve(ch_d, diag(dw))
    ch_u <- chol(Phi_inv_u)
    Phi_u <- chol_solve(ch_u, diag(p - dw))

    for (j in 1:k) {
      logpr <- logpr + ldmvnorm(x = theta[1:dw, j], mean = rep(0, dw), sigma = s2[j] * Phi_d)
    }
    logpr <- logpr + ldmvnorm(x = theta[up:p, 1], mean = rep(0, p - dw), sigma = s2[1] * Phi_u)
  }
  logpr <- logpr - log(s2[1])
  return(logpr)
}

am_theta <- function(Eqz, Phi_inv, X, y, th, intercept = FALSE, dw = 6) {
  k <- dim(Eqz)[2]
  n <- length(y)
  p <- dim(X)[2]

  if (intercept || p <= dw) {
    th <- matrix(0, p, k)
    for (j in 1:k) {
      Xw <- X * Eqz[, j]
      ch <- try(chol(crossprod(X, Xw) + Phi_inv), silent = TRUE)
      if (class(ch)[1] != "try-error") {
        th[, j] <- chol_solve(ch, crossprod(Xw, y))
      } else {
        th[, j] <- rep(0, p)
      }
    }
    return(list(th = th))
  } else {
    up <- dw + 1
    Xu <- X[, up:p, drop = FALSE]
    y_tild <- as.vector(y - Xu %*% th[up:p, 1, drop = FALSE])
    th <- matrix(0, p, k)

    Xd <- X[, 1:dw, drop = FALSE]
    Phi_inv_d <- Phi_inv[1:dw, 1:dw, drop = FALSE]
    wy_res_sum <- numeric(n)
    for (j in 1:k) {
      w <- Eqz[, j]
      Xdw <- Xd * w
      ch <- try(chol(crossprod(Xd, Xdw) + Phi_inv_d), silent = TRUE)
      th[1:dw, j] <- chol_solve(ch, crossprod(Xdw, y_tild))
      wy_res_sum <- wy_res_sum + w * as.vector(y - Xd %*% th[1:dw, j, drop = FALSE])
    }
    w_tot <- rowSums(Eqz)
    Xuw <- Xu * w_tot
    ch <- try(chol(crossprod(Xu, Xuw) + Phi_inv[up:p, up:p, drop = FALSE]), silent = TRUE)
    if (class(ch)[1] != "try-error") {
      th_star <- chol_solve(ch, crossprod(Xu, wy_res_sum))
      th[up:p, ] <- th_star
    }
    return(list(th = th))
  }
}

am_s2 <- function(Eqz, Ez, y, X, th, lam = NULL, Phi_inv,
                  intercept = FALSE, dw = 6) {
  k <- dim(Eqz)[2]
  n <- length(y)
  p <- dim(X)[2]

  rss <- sum(sapply(1:k, function(j) {
    sum(Eqz[, j] * (y - as.vector(X %*% th[, j, drop = FALSE]))^2)
  }))

  if (intercept || p <= dw) {
    prior_quad <- sum(sapply(1:k, function(j) {
      as.numeric(crossprod(th[, j], Phi_inv) %*% th[, j])
    }))
    denom <- n + k * p + 2
  } else {
    Phi_inv_d <- Phi_inv[1:dw, 1:dw, drop = FALSE]
    prior_d <- sum(sapply(1:k, function(j) {
      as.numeric(crossprod(th[1:dw, j], Phi_inv_d) %*% th[1:dw, j])
    }))

    up <- dw + 1
    Phi_inv_u <- Phi_inv[up:p, up:p, drop = FALSE]
    prior_u <- as.numeric(crossprod(th[up:p, 1], Phi_inv_u) %*% th[up:p, 1])

    prior_quad <- prior_d + prior_u
    denom <- n + k * dw + (p - dw) + 2
  }

  s2 <- rep((rss + prior_quad) / denom, k)
  return(s2)
}

am_ps <- function(Ezzm1) {
  n <- dim(Ezzm1)[1]
  k <- dim(Ezzm1)[2] + 1
  alph <- (n / k) / 10
  beta <- 0.1
  k <- dim(Ezzm1)[2]
  ps <- sapply(1:(k - 1), function(j) {
    num <- sum(Ezzm1[, j, j]) + (alph - 1)
    den <- sum(Ezzm1[, j, j + 1]) + (beta - 1)
    return(num / (num + den))
  })
  return(ps)
}

compute_Ey_x <- function(t, t_pred, Ez, th, X_pred, rmj) {
  if (length(rmj) > 0) {
    Ez <- Ez[, -rmj, drop = FALSE]
  }
  k <- dim(Ez)[2]
  n <- dim(X_pred)[1]
  Ey_x <- numeric(n)
  if (k == 1) {
    dim(th) <- c(length(th), 1)
    Ey_x <- Ey_x + (X_pred %*% th[, 1])[, 1]
  } else {
    for (j in 1:k) {
      Ez_pred <- approx(t, Ez[, j, drop = FALSE], n = length(t_pred))$y
      Ey_x <- Ey_x + Ez_pred * (X_pred %*% th[, j, drop = FALSE])[, 1]
    }
  }
  return(Ey_x)
}

taus_from_Ez <- function(Ezzm1, t, rmj = c()) {
  k <- dim(Ezzm1)[2]
  tau <- c()
  for (j in 1:(k - 1)) {
    i <- 1
    p <- 0
    while (p < 0.5) {
      p <- p + Ezzm1[i, j, j + 1]
      i <- i + 1
    }
    tau <- c(tau, i)
  }
  return(tau)
}

bayes_est <- function(qu, n, K, Z, pk_y, samples = TRUE) {
  sp <- matrix(0, n, K)
  for (k in 1:K) {
    Ez <- Z[[k]]
    Ez[is.nan(Ez)] <- 0
    if (samples) {
      Pk <- t(apply(Ez, 1, function(x) tabulate(x, nbins = K) / length(x)))
    } else {
      Pk <- Ez
    }
    js <- seq_len(k)
    sp[, js] <- sp[, js] + pk_y[k] * Pk[, js, drop = FALSE]
  }
  cdf <- rowCumsums(sp)
  idx <- cdf >= qu
  idx[, K] <- TRUE
  zm <- max.col(idx, ties.method = "first")
  taus <- which(c(FALSE, diff(zm) > 0))
  return(list(taus = taus, zm = zm))
}

full_setup <- function(X, h, psi, lam) {
  X <- design_setup(X, h)
  ny <- length(unique(X[, "year"]))
  X <- X[, colnames(X) != "year", drop = FALSE]
  Phi <- create_prior_cov(psi, lam, h, ny)
  Phi_inv <- solve(Phi)
  n <- dim(X)[1]
  ch <- try(chol(crossprod(X) + Phi_inv))
  return(list(X = X, Phi_inv = Phi_inv, n = n, ch = ch))
}

logprior <- function(K, n, t, Phi_inv_list, sigma_list = NULL,
                     nonInf_pk = TRUE, intercept = FALSE, discrete = FALSE,
                     dw = 6, flat_tol = 1e-5) {
  sgn <- if (nonInf_pk) -1 else 1
  logpr <- sgn * lchoose(n - 1, seq_len(K) - 1)
  logpr <- logpr - lse(logpr)
  return(logpr)
}

compute_pk_y <- function(n, logpy_k, t, Phi_inv_list, sigma_list,
                         intercept = FALSE, nonInf_pk = TRUE,
                         discrete = FALSE, gibbs = FALSE, dw = 6) {
  K <- length(logpy_k)
  if (!gibbs) {
    if (!intercept) {
      Phi_inv_1 <- if (is.list(Phi_inv_list)) Phi_inv_list[[1]] else Phi_inv_list
      p_shared <- max(0, dim(Phi_inv_1)[1] - dw)
      # p_k = dw * k + p_shared + 1 (for sigma^2)
      pen <- -(dw * (1:K) + p_shared + 1) * log(n) / 2
    } else {
      pen <- -((1:K) + 1) * log(n) / 2
    }
  } else {
    pen <- 0
  }

  logpr <- logprior(K, n, t, Phi_inv_list, sigma_list,
                    nonInf_pk = nonInf_pk, intercept = intercept,
                    discrete = discrete, dw = dw)
  log_unnorm <- logpy_k + logpr + pen
  logpk_y <- log_unnorm - lse(log_unnorm)
  return(logpk_y)
}

design_setup <- function(dt, h, IAVH = TRUE) {
  # dt is a dataframe with one column "datetime"
  period <- 365
  dt$time <- as.numeric(dt$datetime) / 86400 # (24h/d * 60m/h * 60s/m)
  dt$t <- (dt$time - min(dt$time)) / (max(dt$time) - min(dt$time) + 0.0001)
  tot_days <- as.numeric(max(dt$datetime) - min(dt$datetime))
  dt$intercept <- 1
  dt <- dt[, c("intercept", "t", "datetime")]

  if (IAVH) {
    X <- create_ia_design(dt, h, tot_days, period)
  } else {
    dtime <- dt$datetime
    dt$datetime <- NULL
    dt$year <- as.numeric(format(dtime, "%Y"))
    dt$year <- dt$year - min(dt$year)
    X <- as.matrix(create_design(dt, dtime, h, tot_days, period))
  }
  return(X)
}

create_design <- function(orig_df, dt, h, tot_days, period) {
  mY <- min(as.numeric(format(dt, "%Y")))
  bd <- as.POSIXct(paste0(mY, "-01-01"), format = "%Y-%m-%d")
  pt <- as.numeric(min(dt) - bd) / tot_days
  for (i in 1:h) {
    orig_df <- cbind(orig_df, sin(2 * pi * i * (orig_df$t + pt) * tot_days / period))
    names(orig_df)[3 + i] <- paste("sin", i, sep = "")
  }
  for (i in 1:h) {
    orig_df <- cbind(orig_df, cos(2 * pi * i * (orig_df$t + pt) * tot_days / period))
    names(orig_df)[3 + h + i] <- paste("cos", i, sep = "")
  }
  return(orig_df)
}

create_ia_design <- function(orig_df, h, tot_days, period) {
  dt <- orig_df$datetime
  orig_df$datetime <- NULL
  orig_df$year <- as.numeric(format(dt, "%Y"))
  orig_df$year <- orig_df$year - min(orig_df$year)
  orig_df <- create_design(orig_df, dt, h, tot_days, period)
  nc <- dim(orig_df)[2]
  yrs <- unique(orig_df$year)
  df_years <- lapply(yrs, function(xi) {
    as.matrix(orig_df[orig_df$year == xi, (nc - 2 * h + 1):nc, drop = FALSE])
  })
  harmonic_ma <- do.call(bdiag, df_years)
  m <- length(yrs)
  for (xi in 1:(m - 1)) {
    harmonic_ma[, (2 * h * xi + 1):(2 * h * xi + h - 1)] <- sweep(
      harmonic_ma[, (2 * h * xi + 1):(2 * h * xi + h - 1), drop = FALSE],
      1, harmonic_ma[, (2 * h * xi + h)], "-"
    )
    harmonic_ma[, ((2 * xi + 1) * h + 1):(2 * h * (xi + 1) - 1)] <- sweep(
      harmonic_ma[, ((2 * xi + 1) * h + 1):(2 * h * (xi + 1) - 1), drop = FALSE],
      1, harmonic_ma[, (2 * h * (xi + 1))], "-"
    )
  }
  rmve <- c()
  for (xi in 1:(m - 1)) {
    rmve <- c(rmve, (2 * h * xi + h), (2 * h * (xi + 1)))
  }
  model_ma <- as.matrix(cbind(orig_df, harmonic_ma[, -rmve, drop = FALSE]))
  model_ma <- model_ma[, -((4 + 2 * h):(3 + 4 * h)), drop = FALSE]
  return(model_ma)
}

init_data_priors <- function(y, X, psi, lam, h, intercept, IAVH = TRUE) {
  if (!intercept) {
    ord <- order(X[, 1])
    y <- y[ord]
    X <- X[ord, , drop = FALSE]
    dt <- X
    X <- design_setup(X, h, IAVH = IAVH)
    t <- X[, 2]

    nn <- 5000
    dt_pred <- data.frame(seq(min(dt$datetime), max(dt$datetime), length.out = nn))
    colnames(dt_pred) <- "datetime"
    X_pred <- design_setup(dt_pred, h, IAVH = IAVH)
    X_pred <- X_pred[, colnames(X_pred) != "year", drop = FALSE]

    ny <- length(unique(X[, "year"]))
    X <- X[, colnames(X) != "year", drop = FALSE]

    nip <- 1e-6 # noninformative precision for intercept, slope, and baseline harmonics
    base_prec <- c(nip, 5, rep(nip, 2 * h))

    if (IAVH) {
      Phi <- create_prior_cov(psi, lam, h, ny)
      Phi_inv <- solve(Phi)
      flat_pr_row <- matrix(0, dim(X)[2] - dim(Phi)[2], dim(Phi)[2])
      flat_pr_col <- matrix(0, dim(X)[2], dim(X)[2] - dim(Phi)[2])
      diag(flat_pr_col) <- base_prec
      Phi_inv <- cbind(flat_pr_col, rbind(flat_pr_row, Phi_inv))
    } else {
      Phi_inv <- diag(base_prec)
    }
  } else {
    n <- length(y)
    t <- X[1:n]
    X <- matrix(1, nrow = n, ncol = 1)
    Phi_inv <- matrix(1 / psi, nrow = 1, ncol = 1)
    X_pred <- NULL
  }
  return(list(y = y, t = t, X = X, Phi_inv = Phi_inv, X_pred = X_pred))
}

am_nu <- function(y, th, s2, nu, Eq, Elogq) {
  n <- length(y)
  gr <- 0.02
  hess <- 1
  i <- 1
  while (abs(gr / hess) > 0.01) {
    gr <- sum(0.5 * log(nu / 2) + 0.5 - 0.5 * digamma(nu / 2) + 0.5 * Elogq - 0.5 * Eq)
    hess <- n * (0.5 / nu - 0.25 * trigamma(nu / 2))
    nu <- nu - gr / hess
    i <- i + 1
  }
  return(nu)
}

total_loss <- function(tau, tau_s, K) {
  # tau in (0, 1)
  tau <- c(tau, rep(1, K - length(tau)))
  tau_s <- c(tau_s, rep(1, K - length(tau_s)))
  sum(abs(tau - tau_s))
}

fit <- function(X, y, k, h, psi, lam, nu_val = 3, discrete = FALSE, geometric = FALSE,
                intercept = FALSE, normal = FALSE, IAVH = TRUE, id = 0, tol = 1e-3,
                maxit = 10, chtimes = NULL) {
  if (normal) { nu <- NULL } else { nu <- nu_val }
  a <- init_data_priors(y, X, psi, lam, h, intercept, IAVH = IAVH)
  y <- a$y; t <- a$t; X <- a$X; Phi_inv <- a$Phi_inv; X_pred <- a$X_pred
  n <- length(y); p <- dim(X)[2]
  dw <- 2 + 2 * h

  if (k == 1) {
    ch <- try(chol(crossprod(X) + Phi_inv))
    theta <- chol_solve(ch, crossprod(X, y))
    s2 <- sum((y - X %*% theta)^2) / n
    logpy_k_old <- 0
    Eq <- rep(1, n)
    for (it in 1:maxit) {
      if (!normal) {
        Eq <- (nu + 1) / (nu + (y - X %*% theta)[, 1]^2 / s2)
      }
      Xw <- X * Eq
      ch <- try(chol(crossprod(X, Xw) + Phi_inv))
      theta <- chol_solve(ch, crossprod(Xw, y))
      s2 <- (sum(Eq * (y - X %*% theta)^2) + crossprod(theta, Phi_inv) %*% theta)[1, 1] / (n + p + 2)
      if (!normal) {
        logpy_k <- sum(dt.scaled(y, nu, X %*% theta, s2^0.5, log = TRUE))
      } else {
        logpy_k <- sum(dnorm(x = y, mean = X %*% theta, sd = s2^0.5, log = TRUE))
      }
      if (abs(logpy_k_old - logpy_k) / abs(logpy_k_old) < tol) break else logpy_k_old <- logpy_k
    }
    return(list(t = t, logpy_k = logpy_k, Ez = matrix(1, n, 1), taus = NULL,
                theta = theta, s2 = s2, X = X, Eq = Eq, ps = NULL, Phi_inv = Phi_inv,
                nu = nu, X_pred = X_pred))
  } else {
    ps <- NULL
    theta <- matrix(0, p, k)
    if (normal) { Eq <- matrix(1, n, k) }
    if (discrete) {
      p_z <- compute_p_z_disc(t, k)
      p_z_zm1 <- compute_p_z_zm1_disc(n, k, p_z)
      logp_z_zm1 <- compute_logp_z_zm1(p_z_zm1, n, k)
      theta <- am_theta(p_z, Phi_inv, X, y, theta, intercept, dw = dw)$th
    } else if (geometric) {
      a_g <- (n / k) / 10; b_g <- 0.1
      ps <- rep(a_g / (a_g + b_g), k)
      p_z <- matrix(1 / k, n, k)
      p_z_zm1 <- compute_p_z_zm1_geometric(t, n, k, ps)
      logp_z_zm1 <- compute_logp_z_zm1(p_z_zm1, n, k)
      theta <- am_theta(p_z, Phi_inv, X, y, theta, intercept, dw = dw)$th
    } else {
      p_z <- compute_p_z(t, k)
      p_z_zm1 <- compute_p_z_zm1_nonID(t, n, k)
      theta <- am_theta(p_z, Phi_inv, X, y, theta, intercept, dw = dw)$th
      logp_z_zm1 <- compute_logp_z_zm1_nonID(p_z_zm1, n, k)
    }
    if (class(theta)[1] == "try-error") return(theta)
    s2 <- am_s2(p_z, p_z, y, X, theta, lam, Phi_inv, intercept = intercept, dw = dw)
    rmj <- which((s2 < 1e-100) | is.nan(s2))
    logpy_k_old <- 0
    for (it in 1:maxit) {
      # E step
      logp_y_z <- compute_logp_y_z(y, X, nu, theta, s2, intercept, normal)
      logalpha <- forward(logp_y_z, logp_z_zm1)
      logbeta <- backward(logp_y_z, logp_z_zm1)
      logpy_k <- lse(logalpha[n, ])
      Ez <- compute_Ez(logalpha, logbeta, logpy_k)
      if (geometric) {
        Ezzm1 <- compute_Ezzm1(logalpha, logbeta, logp_y_z, logp_z_zm1, logpy_k)
      }
      Eqz <- matrix(0, n, k)
      if (!normal) {
        for (j in 1:k) {
          Eqz[, j] <- Ez[, j] * (nu + 1) / (nu + (y - X %*% theta[, j])^2 / s2[j])
        }
        if (length(rmj) > 0) {
          Eq <- rowSums(Eqz[, -rmj, drop = FALSE])
        } else {
          Eq <- rowSums(Eqz)
        }
      } else {
        Eqz <- Ez
      }

      # M step
      at <- am_theta(Eqz, Phi_inv, X, y, theta, intercept, dw = dw)
      theta <- at$th
      if (class(theta)[1] == "try-error") return(theta)
      s2 <- am_s2(Eqz, Ez, y, X, theta, lam, Phi_inv, intercept = intercept, dw = dw)
      rmj <- which((s2 < 1e-100) | is.nan(s2))
      if (geometric) {
        ps <- am_ps(Ezzm1)
        p_z_zm1 <- compute_p_z_zm1_geometric(t, n, k, ps)
        logp_z_zm1 <- compute_logp_z_zm1(p_z_zm1, n, k)
      }

      # Check convergence
      if (abs(logpy_k_old - logpy_k) / abs(logpy_k_old) < tol) break else logpy_k_old <- logpy_k
    }
    logp_y_z <- compute_logp_y_z(y, X, nu, theta, s2, intercept, normal)
    logalpha <- forward(logp_y_z, logp_z_zm1)
    logbeta <- backward(logp_y_z, logp_z_zm1)
    logpy_k <- lse(logalpha[n, ])
    Ez <- compute_Ez(logalpha, logbeta, logpy_k)

    return(list(t = t, logpy_k = logpy_k, Ez = Ez, theta = theta, s2 = s2, X = X,
                Eq = Eq, ps = ps, p_z_zm1 = p_z_zm1, Phi_inv = Phi_inv, nu = nu,
                X_pred = X_pred, rmj = rmj))
  }
}

BPP <- function(X, y, K, nu = 3, intercept = FALSE, IAVH = TRUE, nonInf_pk = TRUE) {
  n <- length(y)
  quants <- c(0.5)
  h <- 2; psi <- 0.1; lam <- 1
  Ez_list <- list(); theta_list <- list(); Phi_inv_list <- list(); sigma_list <- list()
  logpy_k <- numeric(K)
  for (k in 1:K) {
    b <- fit(X, y, k, h, psi, lam, nu_val = nu, discrete = FALSE, geometric = FALSE,
             intercept = intercept, normal = FALSE, IAVH = IAVH)
    Ez_list[[k]] <- b$Ez
    theta_list[[k]] <- b$theta
    Phi_inv_list[[k]] <- b$Phi_inv
    sigma_list[[k]] <- b$s2
    logpy_k[k] <- b$logpy_k
  }
  dw <- 2 + 2 * h
  logpk_y <- compute_pk_y(n, logpy_k, b$t, Phi_inv_list, sigma_list,
                          intercept = intercept, nonInf_pk = nonInf_pk,
                          discrete = FALSE, dw = dw)
  res <- lapply(quants, function(qu) bayes_est(qu, n, K, Ez_list, exp(logpk_y), samples = FALSE))
  theta <- theta_list[[which.max(logpk_y)]]
  return(list(taus = res[[1]]$taus, logpk_y = logpk_y, theta = theta))
}

fit_EM <- function(X, y, K, h = 2, psi = 0.1, lam = 1, nu_val = 3,
                   quants = c(0.025, 0.5, 0.975), discrete = FALSE,
                   geometric = FALSE, intercept = FALSE, normal = FALSE,
                   nonInf_pk = TRUE, IAVH = TRUE) {
  n <- length(y)
  Ez_list <- list(); Ey_x_list <- list(); Eq_list <- list(); theta_list <- list()
  Phi_inv_list <- list(); sigma_list <- list()
  logpy_k <- numeric(K)
  for (k in 1:K) {
    b <- fit(X, y, k, h, psi, lam, nu_val = nu_val, discrete = discrete,
             geometric = geometric, intercept = intercept, normal = normal, IAVH = IAVH)
    Ez_list[[k]] <- b$Ez; Eq_list[[k]] <- b$Eq; theta_list[[k]] <- b$theta
    Phi_inv_list[[k]] <- b$Phi_inv; sigma_list[[k]] <- b$s2
    logpy_k[k] <- b$logpy_k
    if (!intercept) {
      Ey_x_list[[k]] <- compute_Ey_x(b$t, b$X_pred[, 2], b$Ez, b$theta, b$X_pred, b$rmj)
    }
  }
  dw <- 2 + 2 * h
  logpk_y <- compute_pk_y(n, logpy_k, b$t, Phi_inv_list, sigma_list,
                          intercept = intercept, nonInf_pk = nonInf_pk,
                          discrete = discrete, dw = dw)
  pk_y <- exp(logpk_y)
  res <- lapply(quants, function(qu) bayes_est(qu, n, K, Ez_list, pk_y, samples = FALSE))
  Ey_x <- numeric(5000)
  q <- numeric(n)
  for (k in 1:K) {
    if (!intercept) Ey_x <- Ey_x + Ey_x_list[[k]] * pk_y[k]
    if (!normal) q <- q + Eq_list[[k]] * pk_y[k]
  }
  theta <- theta_list[[which.max(logpk_y)]]
  return(list(res = res, logpk_y = logpk_y, t = b$t, t_pred = b$X_pred[, 2],
              Ey_x = Ey_x, q = q, theta = theta))
}

fit_EM2 <- function(X, y, K, h, psi, lam, nu_val = 3, quants = c(0.025, 0.5, 0.975),
                    discrete = FALSE, geometric = FALSE, intercept = FALSE,
                    normal = FALSE, IAVH = TRUE) {
  n <- length(y)
  Ez_list <- list(); Phi_inv_list <- list(); sigma_list <- list()
  logpy_k <- numeric(K)
  for (k in 1:K) {
    b <- fit(X, y, k, h, psi, lam, nu_val = nu_val, discrete = discrete,
             geometric = geometric, intercept = intercept, normal = normal, IAVH = IAVH)
    Ez_list[[k]] <- b$Ez; Phi_inv_list[[k]] <- b$Phi_inv; sigma_list[[k]] <- b$s2
    logpy_k[k] <- b$logpy_k
  }
  dw <- 2 + 2 * h
  logpk_y_T <- compute_pk_y(n, logpy_k, b$t, Phi_inv_list, sigma_list,
                            intercept = intercept, nonInf_pk = TRUE,
                            discrete = discrete, dw = dw)
  logpk_y_F <- compute_pk_y(n, logpy_k, b$t, Phi_inv_list, sigma_list,
                            intercept = intercept, nonInf_pk = FALSE,
                            discrete = discrete, dw = dw)
  res_T <- lapply(quants, function(qu) bayes_est(qu, n, K, Ez_list, exp(logpk_y_T), samples = FALSE))
  res_F <- lapply(quants, function(qu) bayes_est(qu, n, K, Ez_list, exp(logpk_y_F), samples = FALSE))
  return(list(res_T = res_T, res_F = res_F))
}

predict_update <- function(k, X, y, q, Phi_inv, theta, s2, p_z_zm1) {
  n <- dim(X)[1]
  pzi_Yim1 <- matrix(0, n - 1, k)
  pzi_Yi <- matrix(0, n, k)
  pzi_Yi[1, ] <- c(1, rep(0, k - 1))
  py_zqt <- sapply(1:k, function(j) dnorm(x = y, mean = X %*% theta[, j, drop = FALSE], sd = sqrt(s2[j] / q)))
  for (i in 1:(n - 1)) {
    # predict: pzi_Yim1[i, j] = sum_{l=1}^j p_z_zm1[i, l, j] * pzi_Yi[i, l]
    pzi_Yim1[i, ] <- crossprod(pzi_Yi[i, ], p_z_zm1[i, , ])
    # update
    Zi <- crossprod(pzi_Yim1[i, ], py_zqt[i + 1, ])[1, 1]
    pzi_Yi[i + 1, ] <- pzi_Yim1[i, ] * py_zqt[i + 1, ] / Zi
  }
  return(list(pzi_Yi = pzi_Yi, pzi_Yim1 = pzi_Yim1, py_zqt = py_zqt))
}

sample_z <- function(k, X, y, q, Phi_inv, theta, s2, p_z_zm1) {
  n <- dim(X)[1]
  z <- integer(n)
  z[n] <- k
  pz_ZY <- matrix(0, n, k)
  pu <- predict_update(k, X, y, q, Phi_inv, theta, s2, p_z_zm1)
  pzi_Yi <- pu$pzi_Yi
  pzi_Yim1 <- pu$pzi_Yim1
  for (i in (n - 1):1) {
    r <- 1:z[i + 1]
    pzzm1 <- p_z_zm1[i, r, z[i + 1]]
    Zi <- crossprod(pzi_Yi[i, r], pzzm1)[1, 1]
    pz_ZY[i, r] <- pzi_Yi[i, r] * pzzm1 / Zi
    probs <- pmax(0, pz_ZY[i, ])
    z[i] <- sample.int(k, 1, prob = probs, replace = TRUE)
    if (z[i] == 1) {
      z[1:i] <- 1L
      break
    }
  }
  return(list(z = z, pzi_Yim1 = pzi_Yim1))
}

sample_theta <- function(k, X, y, z, q, s2, Phi_inv, theta_old,
                         intercept = FALSE, init = NULL, extra = FALSE,
                         fix_phi = FALSE, dw = 6) {
  p <- dim(Phi_inv)[1]
  theta <- matrix(0, p, k)
  logpth_d_hat_y <- 0
  logpphi_hat_y <- 0

  if (intercept) {
    for (j in 1:k) {
      zj <- (z == j)
      if (any(zj)) {
        Xj <- X[zj, , drop = FALSE]
        Xjw <- Xj * q[zj]
        Lam <- crossprod(Xj, Xjw) + Phi_inv
        ch <- chol(Lam)
        Lam_inv <- s2[j] * chol_solve(ch, diag(p))
        Etheta <- as.vector(chol_solve(ch, crossprod(Xjw, y[zj])))
      } else {
        ch <- chol(Phi_inv)
        Lam_inv <- s2[j] * chol_solve(ch, diag(p))
        Etheta <- rep(0, p)
      }
      theta[, j] <- rmvnorm(n = 1, mean = Etheta, sigma = Lam_inv)[1, ]
      if (extra) {
        logpth_d_hat_y <- logpth_d_hat_y +
          ldmvnorm(init$theta[, j], mean = Etheta, sigma = Lam_inv)
      }
    }
    return(list(theta = theta,
                logpth_hat_y = logpth_d_hat_y,
                logpth_d_hat_y = logpth_d_hat_y,
                logpphi_hat_y = 0))
  }
  has_phi <- (p > dw)
  Xd <- X[, 1:dw, drop = FALSE]
  Phi_inv_d <- Phi_inv[1:dw, 1:dw, drop = FALSE]

  if (has_phi) {
    up <- dw + 1
    Xu <- X[, up:p, drop = FALSE]
    Phi_inv_u <- Phi_inv[up:p, up:p, drop = FALSE]
    phi_cur <- if (fix_phi) {
      init$theta[up:p, 1, drop = FALSE]
    } else {
      theta_old[up:p, 1, drop = FALSE]
    }
    y_tild <- as.vector(y - Xu %*% phi_cur)
  } else {
    y_tild <- as.vector(y)
  }

  for (j in 1:k) {
    zj <- (z == j)
    if (any(zj)) {
      Xdj <- Xd[zj, , drop = FALSE]
      Xdjw <- Xdj * q[zj]
      Lam_d <- crossprod(Xdj, Xdjw) + Phi_inv_d
      ch_d <- chol(Lam_d)
      Lam_d_inv <- s2[j] * chol_solve(ch_d, diag(dw))
      Etheta_d <- as.vector(chol_solve(ch_d, crossprod(Xdjw, y_tild[zj])))
    } else {
      ch_d <- chol(Phi_inv_d)
      Lam_d_inv <- s2[j] * chol_solve(ch_d, diag(dw))
      Etheta_d <- rep(0, dw)
    }
    theta[1:dw, j] <- rmvnorm(n = 1, mean = Etheta_d, sigma = Lam_d_inv)[1, ]

    if (extra && (fix_phi || !has_phi)) {
      logpth_d_hat_y <- logpth_d_hat_y +
        ldmvnorm(init$theta[1:dw, j], mean = Etheta_d, sigma = Lam_d_inv)
    }
  }

  if (has_phi) {
    if (fix_phi) {
      phi_new <- as.vector(phi_cur)
    } else {
      y_res <- y - rowSums(Xd * t(theta[1:dw, z, drop = FALSE]))
      Xuw <- Xu * q
      Lam_u <- crossprod(Xu, Xuw) + Phi_inv_u
      ch_u <- chol(Lam_u)
      Lam_u_inv <- s2[1] * chol_solve(ch_u, diag(p - dw))
      Ephi <- as.vector(chol_solve(ch_u, crossprod(Xuw, y_res)))
      phi_new <- rmvnorm(n = 1, mean = Ephi, sigma = Lam_u_inv)[1, ]

      if (extra) {
        logpphi_hat_y <- ldmvnorm(init$theta[up:p, 1], mean = Ephi, sigma = Lam_u_inv)
      }
    }
    theta[up:p, ] <- phi_new
  }

  return(list(theta = theta,
              logpth_d_hat_y = logpth_d_hat_y,
              logpphi_hat_y = logpphi_hat_y))
}

sample_sigma <- function(k, X, y, z, q, theta, Phi_inv,
                         intercept = FALSE, init = NULL, extra = FALSE, dw = 6) {
  n <- length(y)
  p <- dim(theta)[1]
  logps2_hat_y <- 0

  rss <- sum(sapply(1:k, function(j) {
    zj <- (z == j)
    if (any(zj)) {
      as.numeric(crossprod(q[zj], (y[zj] - X[zj, , drop = FALSE] %*% theta[, j, drop = FALSE])^2))
    } else {
      0
    }
  }))

  if (intercept || p <= dw) {
    df <- n + k * p
    prior_quad <- sum(sapply(1:k, function(j) {
      as.numeric(crossprod(theta[, j], Phi_inv) %*% theta[, j])
    }))
  } else {
    up <- dw + 1
    df <- n + k * dw + (p - dw)
    Phi_inv_d <- Phi_inv[1:dw, 1:dw, drop = FALSE]
    Phi_inv_u <- Phi_inv[up:p, up:p, drop = FALSE]
    prior_d <- sum(sapply(1:k, function(j) {
      as.numeric(crossprod(theta[1:dw, j], Phi_inv_d) %*% theta[1:dw, j])
    }))
    prior_u <- as.numeric(crossprod(theta[up:p, 1], Phi_inv_u) %*% theta[up:p, 1])
    prior_quad <- prior_d + prior_u
  }

  s <- (rss + prior_quad) / df
  s2 <- rinvchisq(1, df, scale = s)
  if (extra) {
    logps2_hat_y <- logps2_hat_y + dinvgamma(init$s2[1], shape = df / 2, scale = (df * s) / 2, log = TRUE)
  }
  return(list(s2 = rep(s2, k), logps2_hat_y = logps2_hat_y))
}

sample_q <- function(k, X, y, z, nu, theta, s2) {
  n <- length(y)
  alph <- (nu + 1) / 2
  mu <- rowSums(X * t(theta[, z, drop = FALSE]))
  bet <- (nu + (y - mu)^2 / s2[z]) / 2
  q <- rgamma(n = n, shape = alph, rate = bet)
  return(q)
}

sample_ps <- function(z, k, init = NULL, extra = FALSE) {
  logpp_hat_y <- NULL
  n <- length(z)
  sz <- as.vector(table(z))[-k]
  a <- (n / k) / 10; b <- 0.1 # page 232 Chib 1996, w/ noninformative n/k regime duration
  ps <- sapply(1:(k - 1), function(j) rbeta(1, sz[j] + a, b + 1))
  if (extra) {
    logpp_hat_y <- sum(sapply(1:(k - 1), function(j) dbeta(init$ps[j], sz[j] + a, b + 1, log = TRUE)))
  }
  return(list(ps = ps, logpp_hat_y = logpp_hat_y))
}

gibbs_sampler <- function(X, y, k, h, psi, lam, init = NULL,
                          discrete = FALSE, geometric = FALSE,
                          intercept = FALSE, normal = FALSE, IAVH = TRUE,
                          nsamp = 500, compute_modsel = TRUE) {
  idp <- init_data_priors(y, X, psi, lam, h, intercept, IAVH = IAVH)
  y <- idp$y; t <- idp$t; X <- idp$X; Phi_inv <- idp$Phi_inv
  nu <- init$nu
  n <- length(y); p <- dim(X)[2]
  dw <- if (intercept) p else (2 + 2 * h)
  has_phi <- (!intercept && p > dw)

  if (k > 1) {
    p_z_zm1 <- compute_p_z_zm1_nonID(t, n, k)
  }

  init_q <- if (normal) rep(1, n) else if (!is.null(init$q)) init$q else init$Eq
  init_z <- if (k == 1) rep(1L, n) else init$z
  init_s2 <- if (length(init$s2) == 1) rep(init$s2, k) else init$s2
  init_theta <- if (is.matrix(init$theta)) init$theta else matrix(init$theta, nrow = p, ncol = k)
  init$theta <- init_theta
  init$s2 <- init_s2

  Z <- if (k == 1) matrix(1L, n, nsamp) else matrix(0L, n, nsamp)
  theta <- init_theta; s2 <- init_s2; q <- init_q; z <- init_z
  modsel_s2 <- numeric(nsamp)

  for (it in 1:nsamp) {
    theta <- sample_theta(k, X, y, z, q, s2, Phi_inv, theta,
                          intercept = intercept, init = init,
                          extra = FALSE, fix_phi = FALSE, dw = dw)$theta
    s_list <- sample_sigma(k, X, y, z, q, theta, Phi_inv,
                           intercept = intercept, init = init,
                           extra = compute_modsel, dw = dw)
    if (compute_modsel) modsel_s2[it] <- s_list$logps2_hat_y
    s2 <- s_list$s2
    q <- if (normal) rep(1, n) else sample_q(k, X, y, z, nu, theta, s2)
    if (k > 1) {
      z <- sample_z(k, X, y, q, Phi_inv, theta, s2, p_z_zm1)$z
      Z[, it] <- z
    }
  }

  if (!compute_modsel) {
    return(list(Z = Z, modsel_th = NA_real_, modsel_s2 = NA_real_, modsel_ps = 0))
  }

  log_ps2_hat <- lse(modsel_s2) - log(nsamp)

  theta <- init_theta; s2 <- init_s2; q <- init_q; z <- init_z
  modsel_run1 <- numeric(nsamp)

  for (it in 1:nsamp) {
    q <- if (normal) rep(1, n) else sample_q(k, X, y, z, nu, theta, s2)
    if (k > 1) {
      z <- sample_z(k, X, y, q, Phi_inv, theta, s2, p_z_zm1)$z
    }
    st <- sample_theta(k, X, y, z, q, s2, Phi_inv, theta,
                       intercept = intercept, init = init,
                       extra = TRUE, fix_phi = FALSE, dw = dw)
    modsel_run1[it] <- if (has_phi) st$logpphi_hat_y else st$logpth_d_hat_y
    theta <- st$theta
  }

  log_run1_hat <- lse(modsel_run1) - log(nsamp)

  if (has_phi) {
    theta <- init_theta; s2 <- init_s2; q <- init_q; z <- init_z
    modsel_run2 <- numeric(nsamp)

    for (it in 1:nsamp) {
      q <- if (normal) rep(1, n) else sample_q(k, X, y, z, nu, theta, s2)
      if (k > 1) {
        z <- sample_z(k, X, y, q, Phi_inv, theta, s2, p_z_zm1)$z
      }
      st <- sample_theta(k, X, y, z, q, s2, Phi_inv, theta,
                         intercept = FALSE, init = init,
                         extra = TRUE, fix_phi = TRUE, dw = dw)
      modsel_run2[it] <- st$logpth_d_hat_y
      theta <- st$theta
    }

    log_run2_hat <- lse(modsel_run2) - log(nsamp)
    log_pth_hat <- log_run1_hat + log_run2_hat
  } else {
    log_pth_hat <- log_run1_hat
  }

  return(list(Z = Z,
              modsel_th = log_pth_hat,
              modsel_s2 = log_ps2_hat,
              modsel_ps = 0))
}

pk_y_gibbs <- function(n, t, K, em_list, modsel_list,
                       intercept = TRUE, nonInf_pk = TRUE, dw = 6) {
  logpy_k <- numeric(K)
  Phi_inv_list <- vector("list", K)
  sigma_list <- vector("list", K)
  for (k in 1:K) {
    init <- em_list[[k]]
    init2 <- modsel_list[[k]]
    Phi_inv_list[[k]] <- init$Phi_inv
    sigma_list[[k]] <- init$s2
    logpr <- compute_prior(k, init$theta, init$s2, init$Phi_inv,
                           intercept = intercept, dw = dw)
    logpost <- init2$modsel_th + init2$modsel_s2 + init2$modsel_ps
    logpy_k[k] <- init$logpy_k + logpr - logpost
  }
  logpk_y <- compute_pk_y(n, logpy_k, t, Phi_inv_list, sigma_list,
                          intercept = intercept, nonInf_pk = nonInf_pk,
                          gibbs = TRUE, dw = dw)
  return(logpk_y)
}

fit_gibbs <- function(X, y, K, h, psi, lam, discrete = FALSE, geometric = FALSE,
                      intercept = TRUE, normal = FALSE, nonInf_pk = TRUE,
                      IAVH = TRUE, nsamp = 100) {
  n <- length(y)
  Z_list <- list(); em_list <- list(); modsel_list <- list()
  dw <- if (intercept) 1 else (2 + 2 * h)
  for (k in 1:K) {
    cat("Running EM initialization for k =", k, "regimes\n")
    b <- fit(X, y, k, h, psi, lam, discrete = discrete, geometric = geometric,
             intercept = intercept, normal = normal, IAVH = IAVH)
    b$z <- if (k == 1) rep(1L, n) else apply(b$Ez, 1, which.max)
    t <- b$t
    em_list[[k]] <- b

    cat("Running Gibbs Sampler for k =", k, "regimes\n")
    gs <- gibbs_sampler(X, y, k, h, psi, lam, init = b, discrete = discrete,
                        geometric = geometric, intercept = intercept,
                        normal = normal, IAVH = IAVH, nsamp = nsamp)

    Z_list[[k]] <- gs$Z
    modsel_list[[k]] <- list(modsel_th = gs$modsel_th,
                             modsel_s2 = gs$modsel_s2,
                             modsel_ps = gs$modsel_ps)
  }
  logpk_y <- pk_y_gibbs(n, t, K, em_list, modsel_list,
                        intercept = intercept, nonInf_pk = nonInf_pk, dw = dw)
  res <- bayes_est(0.5, n, K, Z_list, exp(logpk_y))
  return(list(res = res, logpk_y = logpk_y, K = K, t = t))
}

z_from_taus <- function(n, taus) {
  k <- length(taus) + 1
  taus <- c(0, taus, n)
  z <- unlist(sapply(1:k, function(j) rep(j, taus[j + 1] - taus[j])))
  return(z)
}

whamming_loss <- function(n, t, z, z_true) {
  dt <- c(t[1], t[2:n] - t[1:(n - 1)])
  sum(abs(z - z_true) * dt)
}

calibrate_uncertainty <- function(taus_med, taus_025, taus_975) {
  if (length(taus_025) != length(taus_med)) {
    temp_taus <- taus_med
    rm <- c()
    for (l in seq_along(taus_025)) {
      pos <- which.min(abs(taus_med - taus_025[l]))
      rm <- c(rm, pos)
    }
    taus_025 <- sort(c(taus_025, temp_taus[-rm]))
  }
  if (length(taus_975) != length(taus_med)) {
    temp_taus <- c()
    for (l in seq_along(taus_med)) {
      pos <- which.min(abs(taus_med - taus_975[l]))
      temp_taus <- c(temp_taus, taus_975[pos])
    }
    taus_975 <- temp_taus
  }
  return(list(taus_025 = taus_025, taus_975 = taus_975))
}

calc_omit_commit <- function(taus, taus_true) {
  commission <- 0
  omission <- 0
  if (length(taus_true) == 2) {
    commission <- commission + length(taus) - length(taus_true)
  } else {
    for (j in 2:(length(taus_true) - 1)) {
      ct <- sum((taus_true[j] <= taus) & (taus_true[j + 1] > taus))
      if (ct == 0) {
        omission <- omission + 1
      } else if (ct > 1) {
        commission <- commission + ct - 1
      }
    }
  }
  return(list(commission = commission, omission = omission))
}

calc_omit_commit_window <- function(ta, tt, window = 0.04353531) {
  # assume ta and tt do NOT include end points
  tau_true <- tt
  commission <- 0
  omission <- 0
  if (length(tt) == 0) {
    commission <- commission + length(ta) - length(tt)
  } else if (length(ta) > 0) {
    for (j in seq_along(ta)) {
      ct <- as.numeric(all(abs(ta[j] - tt) >= window))
      commission <- commission + ct
      if (ct == 0) tt <- tt[-which.min(abs(ta[j] - tt))] # remove closest tt so it is not reused
    }
  }
  tt <- tau_true
  if (length(ta) == 0) {
    omission <- omission + length(tt) - length(ta)
  } else if (length(tt) > 0) {
    for (j in seq_along(tt)) {
      ct <- as.numeric(all(abs(tt[j] - ta) >= window))
      omission <- omission + ct
      if (ct == 0) ta <- ta[-which.min(abs(tt[j] - ta))] # remove closest ta so it is not reused
    }
  }
  return(c(omission, commission))
}

sample_BPP <- function(ti, n, k) {
  p_z_zm1 <- compute_p_z_zm1_nonID(ti, n, k)
  z <- 1
  chpts <- c()
  for (i in 1:(n - 1)) { # i = 1 is time = 2
    zp1 <- sample(z[i]:k, 1, prob = p_z_zm1[i, z[i], z[i]:k])
    if (zp1 > z[length(z)]) chpts <- c(chpts, i)
    z <- c(z, zp1)
    if (zp1 == k) break
  }
  return(chpts)
}
