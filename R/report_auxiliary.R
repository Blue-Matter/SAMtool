

#' Compare output from several assessment models
#'
#' Plot biomass, recruitment, and fishing mortality time series from several . This function can be used to compare outputs among
#' different assessment models from the same Data object.
#'
#' @param ... Objects of class [Assessment-class].
#' @param label A character vector of the models for the legend.
#' @param color A vector of colors for each assessment model.
#' @author Q. Huynh
#' @return A set of figures of biomass, recruitment, and fishing mortality estimates among the models.
#' @examples
#' res <- cDD_SS(x = 3, Data = MSEtool::SimulatedData)
#' res2 <- SCA(x = 3, Data = MSEtool::SimulatedData)
#' res3 <- SP(x = 3, Data = MSEtool::SimulatedData)
#'
#' compare_models(res, res2, res3)
#' @importFrom gplots rich.colors
#' @export
compare_models <- function(..., label = NULL, color = NULL) {

  dots <- list(...)
  class_dots <- vapply(dots, inherits, logical(1), what = "Assessment")
  if (!all(class_dots)) cli::cli_abort("Some objects provided were not of class Assessment")

  n_assess <- length(dots)
  if (n_assess <= 1) cli::cli_abort("Need more than one assessment model for this function.")

  if (is.null(label) || length(label) != n_assess) {
    label <- vapply(dots, slot, character(1), name = "Model")
    if (length(unique(label)) != length(dots)) label <- as.character(substitute(list(...)))[-1]
  }
  if (is.null(color) || length(color) != n_assess) {
    color <- rich.colors(n_assess)
  }

  old_par <- par(mfrow = c(3, 2), mar = c(5, 4, 1, 1), oma = c(2, 0, 0, 0))
  on.exit(par(old_par), add = TRUE)

  # F
  slot_F <- function(x) {
    if (length(x@FMort) == 0) {
      x@U
    } else {
      x@FMort
    }
  }
  FM <- do.call(rbind, lapply(dots, slot_F))
  ts_matplot(FM, "Fishing Mortality", color = color)

  # F/FMSY
  slot_FMSY <- function(x) {
    if (length(x@F_FMSY) == 0) {
      x@U_UMSY
    } else {
      x@F_FMSY
    }
  }
  F_FMSY <- do.call(rbind, lapply(dots, slot_FMSY))
  ts_matplot(F_FMSY, expression(F/F[MSY]), color = color, dotted_one = TRUE)

  # B/BMSY
  B_BMSY <- do.call(rbind, lapply(dots, slot, name = "SSB_SSBMSY"))
  ts_matplot(B_BMSY, expression(SSB/SSB[MSY]), color = color, dotted_one = TRUE)

  # B/B0
  B_B0 <- do.call(rbind, lapply(dots, slot, name = "SSB_SSB0"))
  ts_matplot(B_B0, expression(SSB/SSB[0]), color = color)

  # VB
  VB <- do.call(rbind, lapply(dots, slot, name = "VB"))
  ts_matplot(VB, "Vulnerable Biomass", color = color)

  # R
  RR <- lapply(dots, slot, name = "R")
  R <- match_R_years(RR)
  if (!all(is.na(R))) ts_matplot(R, "Recruitment", color = color)

  par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  graphics::plot.default(0, 0, type = "n", bty = "n", xaxt = "n", yaxt = "n")
  legend("bottom", label, col = color, xpd = TRUE, horiz = TRUE, bty = "n", lwd = 2)

  invisible()
}


ts_matplot <- function(m, ylab, color, dotted_one = FALSE) {
  m <- t(m)
  x <- matrix(as.numeric(rownames(m)), ncol = ncol(m), nrow = nrow(m))
  plot(NULL, NULL, xlim = range(as.numeric(rownames(m))), ylim = c(0, 1.1 * max(m, na.rm = TRUE)), xlab = "Year", ylab = ylab)
  abline(h = 0, col = "grey")
  matlines(x, m, type = "l", col = color, lty = 1, lwd = 2)
  if (dotted_one) abline(h = 1, lty = 3)
}

match_R_years <- function(RR) {
  yrs <- do.call(c, lapply(RR, function(x) if (length(x) > 0) as.numeric(names(x)) else NA))
  if (all(is.na(yrs))) return(NA)

  yrs <- range(yrs, na.rm = TRUE)

  R <- matrix(NA, nrow = length(RR), ncol = diff(yrs) + 1)
  R_yrs <- seq(min(yrs), max(yrs))
  for(i in 1:length(RR)) {
    if (!all(is.na(RR[[i]]))) {
      ind <- match(as.numeric(names(RR[[i]])), R_yrs)
      R[i, ind] <- RR[[i]]
    }
  }
  colnames(R) <- R_yrs
  return(R)
}


#' @importFrom rmarkdown render
report <- function(Assessment, retro = NULL, filename = paste0("report_", Assessment@Model), dir = tempdir(), open_file = TRUE, quiet = TRUE,
                   render_args = list(), ...) {
  name <- ifelse(nchar(Assessment@Name) > 0, Assessment@Name, substitute(Assessment))

  # Generate markdown report
  filename_html <- paste0(filename, ".html")
  filename_rmd <- paste0(filename, ".Rmd")

  if (!dir.exists(dir)) {
    .MsgAlert("Creating directory: {dir}", type = "info")
    dir.create(dir)
  }
  .MsgAlert("Writing markdown file: {file.path(dir, filename_rmd)}", type = "info")

  if (Assessment@Model == "SCA2") Assessment@info$data$SR_type <- Assessment@info$SR
  dots <- list(...)
  dots[["Assessment"]] <- Assessment
  func <- paste0("rmd_", Assessment@Model)
  rmd_model <- do.call2(func, dots)

  if (!is.null(retro)) {
    rmd_ret <- rmd_retrospective()
  } else rmd_ret <- ""

  rmd <- c(rmd_head(name), rmd_model, rmd_ret, rmd_footer())
  write(rmd, file = file.path(dir, filename_rmd))

  # Render markdown file
  assign_Assessment_slots(Assessment)

  if (is.null(render_args$input)) render_args$input <- file.path(dir, filename_rmd)
  if (is.null(render_args$output_format)) render_args$output_format <- "html_document"
  if (is.null(render_args$output_options) && render_args$output_format == "html_document") {
    render_args$output_options <- list(df_print = "paged")
  }
  render_args$quiet <- quiet

  .MsgAlert("Rendering markdown file: {file.path(dir, filename_rmd)}", type = "info")
  .MsgAlert("See help(plot.Assessment) to adjust report and file directory.", type = "info")
  output_filename <- do.call(rmarkdown::render, render_args)
  .MsgAlert("Rendered file: {output_filename}", type = "success")

  if (open_file) browseURL(output_filename)
  invisible(output_filename)
}






#' Plots a lognormal variable
#'
#' Plots the probability distribution function of a lognormal variable from the
#' mean and standard deviation in either transformed (normal) or untransformed space.
#'
#' @param m A vector of means of the distribution.
#' @param sd A vector of standard deviations of the distribution.
#' @param label Name of the variable to be used as x-axis label.
#' @param logtransform Indicates whether the mean and standard deviation are in
#' lognormal (TRUE) or normal (FALSE) space.
#' @param color A vector of colors.
#' @return A plot of the probability distribution function. Vertical dotted line
#' indicates mean of distribution. This function can plot multiple curves when multiple means
#' and standard deviations are provided.
#' @author Q. Huynh
#' @export plot_lognormalvar
#' @seealso [plot_betavar()] [plot_steepness()]
#' @examples
#' mu <- 0.5
#' stddev <- 0.1
#' plot_lognormalvar(mu, stddev) # mean of plot should be 0.5
#'
#' #logtransformed parameters
#' mu <- 0
#' stddev <- 0.1
#' plot_lognormalvar(mu, stddev, logtransform = TRUE) # mean of plot should be 1
plot_lognormalvar <- function(m, sd, label = NULL, logtransform = FALSE, color = "black") {
  # plots life history parameters: Linf, K, t0, M, FMSY_M
  ncurve <- length(m)
  if (!logtransform) {
    true.m <- m
    if (all(m < 0)) m <- -1 * m # special case needed when t0 < 0
    mu <- mconv(m, sd)
    sdlog <- sdconv(m, sd)
    support <- seq(0.001, max(m + 5*sdlog), length.out = 1e3)

    dist <- matrix(NA, nrow = length(support), ncol = ncurve)
    for(i in 1:ncurve) dist[, i] <- dlnorm(support, mu[i], sdlog[i])
    dist[is.infinite(dist)] <- NA

    dist.max <- max(dist, na.rm = TRUE)
    tails <- apply(dist, 1, function(x) all(x < 0.001 * dist.max))
    tails <- which(!tails)
    ind.tails <- c(tails[1]:tails[length(tails)])

    support <- support[ind.tails]
    dist <- as.matrix(dist[ind.tails, ])

    if (all(true.m < 0)) {
      support <- -1 * support
      xlim_truncated <- range(pretty(support))
      plot(support, dist[, 1], type = 'l', xlab = label,
           ylab = 'Probability density function', xlim = xlim_truncated,
           ylim = c(0, 1.1 * max(dist, na.rm = TRUE)), col = color[1])
      if (ncurve > 1) {
        for(i in 2:ncurve) lines(support, dist[, i], col = color[i])
      }
    }
    if (all(true.m > 0)) {
      xlim_truncated <- range(pretty(support))
      plot(support, dist[, 1], type = 'l', xlab = label,
           ylab = 'Probability density function', xlim = xlim_truncated,
           ylim = c(0, 1.1 * max(dist, na.rm = TRUE)), col = color[1])
      if (ncurve > 1) {
        for(i in 2:ncurve) lines(support, dist[, i], col = color[i])
      }
    }
    abline(h = 0, col = 'grey')
    abline(v = true.m, lty = 2, col = color)
  }

  if (logtransform) {
    #f_y(y) = f_x(g-1(y)) * abs(d/dy[g-1(y)])
    #where f is the pdf of distribution, g(y) = exp(X) is the transformation
    #y is the lognormal variable, x is a normal variable
    support.norm <- seq(min(m - 5*sd, na.rm = TRUE), max(m+5*sd, na.rm = TRUE),
                        length.out = 1e3)
    support <- exp(support.norm)

    dist <- matrix(NA, nrow = length(support), ncol = ncurve)
    for(i in 1:ncurve) dist[, i] <- dnorm(support.norm, m[i], sd[i])/abs(support)
    dist[is.infinite(dist)] <- NA

    dist.max <- max(dist, na.rm = TRUE)
    tails <- apply(dist, 1, function(x) all(x < 0.001 * dist.max))
    tails <- which(!tails)
    ind.tails <- c(tails[1]:tails[length(tails)])

    support <- support[ind.tails]
    dist <- as.matrix(dist[ind.tails, ])

    xlim_truncated <- range(pretty(support), finite = TRUE, na.rm = TRUE)

    plot(support, dist[, 1], type = 'l', xlab = label, xlim = xlim_truncated,
         ylab = 'Probability density function',
         ylim = c(0, 1.1 * max(dist, na.rm = TRUE)), col = color[1])
    if (ncurve > 1) {
      for(i in 2:ncurve) lines(support, dist[, i], col = color[i])
    }
    abline(h = 0, col = 'grey')
    abline(v = exp(m), lty = 2, col = color)
  }

  invisible()
}


plot_normalvar <- function(m, sd, label = NULL, color = "black") {
  ncurve <- length(m)
  support <- seq(max(0, min(m - 5 * sd)), max(m + 5 * sd), length.out = 1e3)
  dist <- matrix(NA, nrow = length(support), ncol = ncurve)
  for(i in 1:ncurve) dist[, i] <- dnorm(support, m[i], sd[i])
  dist[is.infinite(dist)] <- NA

  dist.max <- max(dist, na.rm = TRUE)
  tails <- apply(dist, 1, function(x) all(x < 0.001 * dist.max))
  tails <- which(!tails)
  ind.tails <- c(tails[1]:tails[length(tails)])

  support <- support[ind.tails]
  dist <- as.matrix(dist[ind.tails, ])

  xlim_truncated <- range(pretty(support))
  plot(support, dist[, 1], type = 'l', xlab = label, ylab = 'Probability density function',
       xlim = xlim_truncated, ylim = c(0, 1.1 * max(dist, na.rm = TRUE)), col = color[1])
  if (ncurve > 1) {
    for(i in 2:ncurve) lines(support, dist[, i], col = color[i])
  }
  abline(h = 0, col = 'grey')
  abline(v = m, lty = 2, col = color)

  invisible()
}

#' Plots a beta variable
#'
#' Plots the probability distribution function of a beta variable from the
#' mean and standard deviation in either transformed (logit) or untransformed space.
#'
#' @param m A vector of means of the distribution.
#' @param sd A vector of standard deviations of the distribution.
#' @param label Name of the variable to be used as x-axis label.
#' @param is_logit Logical that indicates whether the means and standard deviations are in
#' logit (TRUE) or normal (FALSE) space.
#' @param color A vector of colors.
#' @return A plot of the probability distribution function. Vertical dotted line
#' indicates mean of distribution. This function can plot multiple curves when multiple means
#' and standard deviations are provided.
#' @author Q. Huynh
#' @export plot_betavar
#' @seealso [plot_lognormalvar()] [plot_steepness()]
#' @examples
#' mu <- 0.5
#' stddev <- 0.1
#' plot_betavar(mu, stddev) # mean of plot should be 0.5
#'
#' #logit parameters
#' mu <- 0
#' stddev <- 0.1
#' plot_betavar(mu, stddev, is_logit = TRUE) # mean of plot should be 0.5
plot_betavar <- function(m, sd, label = NULL, is_logit = FALSE, color = "black") {
  support <- seq(0.01, 0.99, length.out = 1e3)
  ncurve <- length(m)
  dist <- matrix(NA, nrow = length(support), ncol = ncurve)
  if (!is_logit) {
    a <- alphaconv(m, sd)
    b <- betaconv(m, sd)
    for(i in 1:ncurve) dist[, i] <- dbeta(support, a[i], b[i])
  }
  if (is_logit) {
    for(i in 1:ncurve) {
      #f_y(y) = f_x(g-1(y)) * abs(d/dy[g-1(y)])
      #where f is the pdf of distribution, g(y) = 1/(1 + exp(-X)) is the transformation
      #y is the beta variable, x is a normal variable
      dist[, i] <- dnorm(log(support/(1-support)), m[i], sd[i])/abs(support * (1-support))
      m[i] <- ilogit(m[i])
    }
  }
  dist[is.infinite(dist)] <- NA

  dist.max <- max(dist, na.rm = TRUE)
  tails <- apply(dist, 1, function(x) all(x < 0.001 * dist.max))
  tails <- which(!tails)
  ind.tails <- c(tails[1]:tails[length(tails)])

  support <- support[ind.tails]
  dist <- as.matrix(dist[ind.tails, ])
  xlim_truncated <- range(pretty(support), finite = TRUE)

  plot(support, dist[, 1], type = 'l', xlab = label, ylab = 'Probability density function',
       xlim = xlim_truncated, ylim = c(0, 1.1 * max(dist, na.rm = TRUE)), col = color[1])
  if (ncurve > 1) {
    for(i in 2:ncurve) lines(support, dist[, i], col = color[i])
  }
  abline(h = 0, col = 'grey')
  abline(v = m, lty = 2, col = color)

  invisible()
}

#' Plots probability distribution function of stock-recruit steepness
#'
#' Plots the probability distribution function of steepness from the
#' mean and standard deviation.
#'
#' @param m The mean of the distribution (vectorized).
#' @param sd The standard deviation of the distribution (vectorized).
#' @param is_transform Logical, whether the mean and standard deviation are in normal space
#' (FALSE) or transformed space.
#' @param SR The stock recruitment relationship (determines the range and, if relevant, transformation of
#' steepness).
#' @param color A vector of colors.
#' @return A plot of the probability distribution function. Vertical dotted line
#' indicates mean of distribution.
#' @note The function samples from a beta distribution with parameters alpha and beta
#' that are converted from the mean and standard deviation. Then, the distribution is
#' transformed from 0 - 1 to 0.2 - 1.
#' @author Q. Huynh
#' @export
#' @seealso [plot_lognormalvar()] [plot_betavar()]
#' @examples
#' mu <- 0.8
#' stddev <- 0.1
#' plot_steepness(mu, stddev)
plot_steepness <- function(m, sd, is_transform = FALSE, SR = c("BH", "Ricker"), color = "black") {
  SR <- match.arg(SR)
  ncurve <- length(m)

  if (SR == "BH") {
    support <- seq(0.201, 0.999, 0.001)
    dist <- matrix(NA, nrow = length(support), ncol = ncurve)
    if (is_transform) {
      #f_y(y) = f_x(g-1(y)) * abs(d/dy[g-1(y)])
      #where f is the pdf of distribution, g(y) = 0.2 + 0.8/(1 + exp(-X)) is the transformation
      #y is steepness, x is a normal variable
      z <- (support - 0.2)/0.8
      for(i in 1:ncurve) {
        dist[, i] <- dnorm(logit(z), m[i], sd[i]) * (1/z + 1/(1-z)) * 1.25 * support
      }
      m <- ilogit(m) * 0.8 + 0.2
    } else {
      #f_y(y) = f_x(g-1(y)) * abs(d/dy[g-1(y)])
      #where f is the pdf of distribution, g(y) = 0.8X + 0.2 is the transformation
      #y is steepness, x is a beta variable
      m.transformed <- (m - 0.2)/0.8
      a <- alphaconv(m = m.transformed, sd = sd/0.8)
      b <- betaconv(m = m.transformed, sd = sd/0.8)

      for(i in 1:ncurve) {
        if (a[i] > 0 && b[i] > 0) dist[, i] <- dbeta((support - 0.2)/0.8, a[i], b[i]) / 0.8
        else {
          dist[, i] <- dnorm(support, m[i], sd[i])
          #warning("Transformation not possible with value of m and sd for steepness. Typically, sd is too high given the value of m, resulting in negative beta distribution parameters).")
        }
      }
    }
  }

  if (SR == "Ricker") {
    if (is_transform) {
      #f_y(y) = f_x(g-1(y)) * abs(d/dy[g-1(y)])
      #where f is the pdf of distribution, g(y) = 0.2 + 0.8/(1 + exp(-X)) is the transformation
      #y is steepness, x is a normal variable
      support.norm <- seq(min(m - 5*sd, na.rm = TRUE), max(m+5*sd, na.rm = TRUE),
                          length.out = 1e3)
      support <- exp(support.norm) + 0.2
      dist <- matrix(NA, nrow = length(support), ncol = ncurve)
      for(i in 1:ncurve) dist[, i] <- dnorm(support.norm, m[i], sd[i]) / (support - 0.2)

      dist[is.infinite(dist)] <- NA

      dist.max <- max(dist, na.rm = TRUE)
      tails <- apply(dist, 1, function(x) all(x < 0.001 * dist.max))
      tails <- which(!tails)
      ind.tails <- c(tails[1]:tails[length(tails)])

      support <- support[ind.tails]
      dist <- as.matrix(dist[ind.tails, ])
      m <- exp(m) + 0.2

    } else {
      #f_y(y) = f_x(g-1(y)) * abs(d/dy[g-1(y)])
      #where f is the pdf of distribution, g(y) = exp(X) + 0.2 is the transformation
      #y is steepness, x is a lognormal variable
      mulog <- mconv(m = m - 0.2, sd = sd)
      sdlog <- sdconv(m = m - 0.2, sd = sd)
      support <- seq(0.001, max(m + 5*sdlog), length.out = 1e3)

      dist <- matrix(NA, nrow = length(support), ncol = ncurve)
      for(i in 1:ncurve) dist[, i] <- dlnorm(support, mulog[i], sdlog[i])

      dist[is.infinite(dist)] <- NA

      dist.max <- max(dist, na.rm = TRUE)
      tails <- apply(dist, 1, function(x) all(x < 0.001 * dist.max))
      tails <- which(!tails)
      ind.tails <- c(tails[1]:tails[length(tails)])

      support <- support[ind.tails] + 0.2
      dist <- as.matrix(dist[ind.tails, ])
    }
  }

  plot(support, dist[, 1], type = 'l', xlab = 'Steepness (h)',
       ylab = 'Probability density function', xlim = range(pretty(support)),
       ylim = c(0, 1.1 * max(dist, na.rm = TRUE)), col = color[1])
  if (ncurve > 1) {
    for(i in 2:ncurve) lines(support, dist[, i], col = color[i])
  }
  abline(h = 0, col = 'grey')
  abline(v = m, lty = 2, col = color)

  invisible()
}





#' Plot time series of data
#'
#' Plot time series of observed (with lognormally-distributed error bars) vs.
#' predicted data.
#'
#' @param Year A vector of years for the data.
#' @param obs A vector of observed data.
#' @param fit A vector of predicted data (e.g., from an assessment model).
#' @param obs_CV A vector of year-specific coefficient of variation in the observed data.
#' @param obs_CV_CI The confidence interval for the error bars based for `obs_CV`.
#' @param obs_upper A vector of year-specific upper bounds for the error bars of the observed data (in lieu of argument `obs_CV`).
#' @param obs_lower A vector of year-specific lower bounds for the error bars of the observed data (in lieu of argument `obs_CV`).
#' @param obs_ind_blue Indices of `obs` for which the plotted points and error bars will be blue.
#' @param fit_linewidth Argument `lwd` for fitted line.
#' @param fit_color Color of fitted line.
#' @param label Character string that describes the data to label the y-axis.
#' @author Q. Huynh
#' @seealso [plot_residuals()]
#' @return A plot of annual observed data and predicted values from a model.
#' @examples
#' data(Red_snapper)
#' plot_timeseries(Red_snapper@@Year, Red_snapper@@Cat[1, ],
#' obs_CV = Red_snapper@@CV_Cat, label = "Catch")
#' @export
plot_timeseries <- function(Year, obs, fit = NULL, obs_CV = NULL, obs_CV_CI = 0.95,
                            obs_upper = NULL, obs_lower = NULL, obs_ind_blue = NULL, fit_linewidth = 3,
                            fit_color = "red", label = "Observed data") {

  # Without CV interval
  if (is.null(obs_CV)) {
    y.max <- max(c(obs, fit), na.rm = TRUE)
    if (is.null(obs_ind_blue)) {
      plot(Year, obs, type = 'o', ylab = label, ylim = c(0, 1.1 * y.max))
    } else {
      plot(Year, obs, type = 'n', ylab = label, ylim = c(0, 1.1 * y.max))
      lines(Year[-obs_ind_blue], obs[-obs_ind_blue], type = 'o')
      lines(Year[obs_ind_blue], obs[obs_ind_blue], type = 'o', col = "blue")
    }
  }

  # With CV interval
  if (!is.null(obs_CV) || (!is.null(obs_upper) & !is.null(obs_lower))) {
    sigma <- sdconv(1, obs_CV)
    if (is.null(obs_upper))
      obs_upper <- exp(log(obs) + qnorm(1-0.5*(1-obs_CV_CI)) * sigma)
    if (is.null(obs_lower))
      obs_lower <- exp(log(obs) + qnorm(0.5*(1-obs_CV_CI)) * sigma)
    y.max <- max(c(obs_lower, obs_upper, obs, fit), na.rm = TRUE)

    if (is.null(obs_ind_blue)) {
      plot(Year, obs, type = 'o', ylab = label, ylim = c(0, 1.1 * y.max))
      arrows(Year, obs_lower, Year, obs_upper, length = 0.025, angle = 90, code = 3)
    } else {
      plot(Year, obs, type = 'n', ylab = label, ylim = c(0, 1.1 * y.max))
      lines(Year[-obs_ind_blue], obs[-obs_ind_blue], type = 'o')
      arrows(Year[-obs_ind_blue], obs_lower[-obs_ind_blue], Year[-obs_ind_blue],
             obs_upper[-obs_ind_blue], length = 0.025, angle = 90, code = 3, col = "grey30")

      lines(Year[obs_ind_blue], obs[obs_ind_blue], type = 'o', col = "blue")
      arrows(Year[obs_ind_blue], obs_lower[obs_ind_blue], Year[obs_ind_blue],
             obs_upper[obs_ind_blue], length = 0.025, angle = 90, code = 3, col = "blue")
    }
  }
  if (!is.null(fit)) lines(Year, fit, lwd = fit_linewidth, col = fit_color)
  abline(h = 0, col = 'grey')

  invisible()
}

#' Plot residuals
#'
#' Plots figure of residuals (or any time series with predicted mean of zero).
#'
#' @param Year A vector of years for the data.
#' @param res A vector of residuals.
#' @param res_sd A vector of year specific standard deviation for `res`.
#' @param res_sd_CI The confidence interval for the error bars based for `res_sd`.
#' @param res_upper A vector of year-specific upper bounds for the error bars of the residual (in lieu of argument `res_CV`).
#' @param res_lower A vector of year-specific lower bounds for the error bars of the residual (in lieu of argument `res_CV`).
#' @param res_ind_blue Indices of `obs` for which the plotted residuals and error bars will be blue.
#' @param draw_zero Indicates whether a horizontal line should be drawn at zero.
#' @param zero_linetype Passes argument `lty` (e.g. solid line = 1, dotted = 2) to `draw_zero`.
#' @param label Character string that describes the data to label the y-axis.
#' @author Q. Huynh
#' @seealso [plot_timeseries()]
#' @return A plot of model residuals by year (optionally, with error bars).
#' @export 
plot_residuals <- function(Year, res, res_sd = NULL, res_sd_CI = 0.95,
                           res_upper = NULL, res_lower = NULL, res_ind_blue = NULL, draw_zero = TRUE,
                           zero_linetype = 2, label = "Residual") {
  # Without sd interval
  if (is.null(res_sd)) {
    res.lim <- max(abs(res), na.rm = TRUE)
    if (!res.lim || is.infinite(res.lim)) res.lim <- 1
    if (is.null(res_ind_blue) || all(!res_ind_blue)) {
      plot(Year, res, type = 'o', ylab = label, ylim = c(-res.lim, res.lim))
    } else {
      plot(Year, res, type = 'n', ylab = label, ylim = c(-res.lim, res.lim))
      lines(Year[-res_ind_blue], res[-res_ind_blue], type = 'o')
      lines(Year[res_ind_blue], res[res_ind_blue], type = 'o', col = "blue")
    }
  }

  # With CV interval
  if (!is.null(res_sd) || (!is.null(res_upper) & !is.null(res_lower))) {
    if (is.null(res_upper)) res_upper <- res + qnorm(1-0.5*(1-res_sd_CI)) * res_sd
    if (is.null(res_lower)) res_lower <- res + qnorm(0.5*(1-res_sd_CI)) * res_sd
    res.lim <- max(abs(c(res_lower, res_upper, res)), na.rm = TRUE)

    if (is.null(res_ind_blue) || all(!res_ind_blue)) {
      plot(Year, res, type = 'o', ylab = label, ylim = c(-res.lim, res.lim))
      arrows(Year, res_lower, Year, res_upper, length = 0.025, angle = 90,
             code = 3, col = 'grey30')
    } else {
      plot(Year, res, type = 'n', ylab = label, ylim = c(-res.lim, res.lim))
      lines(Year[-res_ind_blue], res[-res_ind_blue], type = 'o')
      arrows(Year[-res_ind_blue], res_lower[-res_ind_blue], Year[-res_ind_blue],
             res_upper[-res_ind_blue], length = 0.025, angle = 90, code = 3, col = 'grey30')

      lines(Year[res_ind_blue], res[res_ind_blue], type = 'o', col = "blue")
      arrows(Year[res_ind_blue], res_lower[res_ind_blue], Year[res_ind_blue],
             res_upper[res_ind_blue], length = 0.025, angle = 90, code = 3, col = 'blue')
    }
  }
  if (draw_zero) abline(h = 0, lty = zero_linetype)
  invisible()
}




#' Plot composition data
#'
#' Plots annual length or age composition data.
#'
#' @param Year A vector of years.
#' @param obs A matrix of either length or age composition data. For lengths, rows and columns
#' should index years and length bin, respectively. For ages, rows and columns should index
#' years and age, respectively.
#' @param fit A matrix of predicted length or age composition from an assessment model.
#' Same dimensions as obs.
#' @param plot_type Indicates which plots to create. Options include annual distributions,
#' bubble plot of the data, and bubble plot of the Pearson residuals, and annual means.
#' @param N Annual sample sizes. Vector of length `nrow(obs)`.
#' @param CAL_bins A vector of lengths corresponding to the columns in `obs`.
#' and `fit`. Ignored for age data.
#' @param ages An optional vector of ages corresponding to the columns in `obs`.
#' @param ind A numeric vector for plotting a subset of rows (which indexes year) of `obs` and `fit`.
#' @param annual_ylab Character string for y-axis label when `plot_type = "annual"`.
#' @param annual_yscale For annual composition plots (`plot_type = "annual"`), whether the raw values
#' ("raw") or frequencies ("proportions") are plotted.
#' @param bubble_adj Numeric, for adjusting the relative size of bubbles in bubble plots
#' (larger number = larger bubbles).
#' @param fit_linewidth Argument `lwd` for fitted line.
#' @param fit_color Color of fitted line.
#' @param bubble_color Colors for negative and positive residuals, respectively, for bubble plots.
#' @return Plots depending on `plot_type`. Invisibly returns a matrix or list of values that were plotted.
#' @author Q. Huynh
#' @export
#' @examples
#' plot_composition(obs = SimulatedData@@CAA[1, 1:16, ])
#' plot_composition(
#'   obs = SimulatedData@@CAA[1, , ], 
#'   plot_type = "bubble_data", 
#'   ages = 0:SimulatedData@@MaxAge
#' )
#'                  
#' SCA_fit <- SCA(x = 2, Data = SimulatedData)
#' plot_composition(
#'   obs = SimulatedData@CAA[1, , ], fit = SCA_fit@C_at_age,
#'   plot_type = "mean", ages = 0:SimulatedData@MaxAge
#' )
#' 
#' plot_composition(
#'   obs = SimulatedData@CAA[1, 1:16, ], fit = SCA_fit@C_at_age[1:16, ],
#'   plot_type = "annual", ages = 0:SimulatedData@MaxAge
#' )
#' 
#' plot_composition(
#'   obs = SimulatedData@CAA[1, , ], fit = SCA_fit@C_at_age,
#'   plot_type = "bubble_residuals", ages = 0:SimulatedData@MaxAge
#' )
#' 
#' plot_composition(
#'   obs = SimulatedData@CAA[1, , ], fit = SCA_fit@C_at_age,
#'   plot_type = "heat_residuals", ages = 0:SimulatedData@MaxAge
#' )
#' 
#' plot_composition(
#'   obs = SimulatedData@CAA[1, , ], fit = SCA_fit@C_at_age,
#'   plot_type = "hist_residuals", ages = 0:SimulatedData@MaxAge
#' )
#' 
#' @importFrom gplots redblue
#' @importFrom graphics rect
plot_composition <- function(Year = 1:nrow(obs), obs, fit = NULL, 
                             plot_type = c('annual', 'bubble_data', 'bubble_residuals', 'mean', 'heat_residuals', 'hist_residuals'),
                             N = rowSums(obs), CAL_bins = NULL, ages = NULL, ind = 1:nrow(obs),
                             annual_ylab = "Frequency", annual_yscale = c("proportions", "raw"),
                             bubble_adj = 1.5, #ifelse(plot_type == 'bubble_data', 5, 1.5), 
                             bubble_color = c("#99999999", "white"), # grDevices::gray(0.6, 0.6)
                             fit_linewidth = 3, fit_color = "red") {
  plot_type <- match.arg(plot_type)
  annual_yscale <- match.arg(annual_yscale)
  if (is.null(CAL_bins)) data_type <- "age" else data_type <- "length"

  if (!is.null(fit) && !all(dim(fit) == dim(obs))) cli::cli_abort("Dimensions of 'obs' and 'fit' do not match.")

  if (data_type == 'length') {
    data_val <- CAL_bins
    data_lab <- "Length"
  }
  if (data_type == 'age') {
    data_val <- if (is.null(ages)) 1:ncol(obs) else ages
    data_lab <- "Age"
  }
  if (is.null(N)) N <- rowSums(obs)
  N <- round(N, 1)

  if (annual_yscale == "proportions") {
    obs_prob_all <- obs/rowSums(obs, na.rm = TRUE)
    if (!is.null(fit)) fit_prob_all <- fit/rowSums(fit, na.rm = TRUE)
    else fit_prob_all <- NULL
  }
  if (annual_yscale == "raw") {
    obs_prob_all <- obs
    if (!is.null(fit)) fit_prob_all <- fit
    else fit_prob_all <- NULL
  }

  # subset
  #ind <- rowSums(obs, na.rm = TRUE) > 0
  Year <- Year[ind]
  obs <- obs[ind, , drop = FALSE]
  if (!is.null(fit)) fit <- fit[ind, , drop = FALSE]
  if (!is.null(N)) N <- N[ind]

  # Bubble plot (obs)
  if (plot_type == 'bubble_data') {
    range_obs <- pretty(obs, n = 6)
    n1 <- range_obs[2]
    n2 <- pretty(quantile(obs[obs > 0], na.rm = TRUE, probs = 0.9))[2]
    if (n2 < n1) n1 <- 0.5 * n2
    diameter_max <- bubble_adj / n2
    
    Year_mat <- matrix(Year, ncol = ncol(obs), nrow = nrow(obs))
    data_mat <- matrix(data_val, ncol = ncol(obs), nrow = nrow(obs), byrow = TRUE)
    
    bubble_size <- bubble_adj * sqrt(pmin(obs * 3 / n2, 3))
    plot(NULL, NULL, type = 'n', xlim = range(Year), xlab = "Year",
         ylim = range(data_val), ylab = data_lab)
    points(Year_mat, data_mat, cex = bubble_size, pch = 21, bg = "white", col = "black")
    
    if (data_lab == "Age") {
      lapply(pretty(c(min(Year) - max(data_val), max(Year))), function(x) abline(a = -x, b = 1, col = "gray50", lty = "dotted"))
    }
    legend("topleft", legend = c(n1, paste0(">", n2)), pt.cex = bubble_adj * sqrt(c(n1, n2) * 3 / n2),
           pt.bg = "white", pch = 21, horiz = TRUE)
    return(invisible(obs))
  }
  # Pearson residuals
  if (grepl('residuals', plot_type)) {
    if (is.null(fit)) cli::cli_abort("No fitted data available.")

    obs_prob <- obs/rowSums(obs, na.rm = TRUE)
    fit_prob <- fit/rowSums(fit, na.rm = TRUE)

    resid <- (obs_prob - fit_prob) / sqrt(fit_prob * (1 - fit_prob)/N)
    max_abs_resid <- 3
    
    Year_mat <- matrix(Year, ncol = ncol(resid), nrow = nrow(resid))
    data_mat <- matrix(data_val, ncol = ncol(resid), nrow = nrow(resid), byrow = TRUE)
    
    if (!grepl("hist", plot_type)) {
      plot(NULL, NULL, type = 'n', xlim = range(Year), xlab = "Year", ylim = c(1, 1.1) * range(data_val), ylab = data_lab)
      if (data_type == "age") {
        lapply(pretty(c(min(Year) - max(data_val), max(Year))), function(x) abline(a = -x, b = 1, col = "gray50", lty = "dotted"))
      }
    }
    
    if (plot_type == "bubble_residuals") {
      cex_bubble <- bubble_adj * sqrt(pmin(abs(resid), Inf))
      isPositive <- resid > 0
      points(Year_mat[!isPositive], data_mat[!isPositive], cex = cex_bubble[!isPositive], 
             pch = 21, bg = bubble_color[1])
      points(Year_mat[isPositive], data_mat[isPositive], cex = cex_bubble[isPositive],
             pch = 21, bg = bubble_color[2])
      legend("topleft", 
             legend = c(0.1, 0.5, 1, ">3"),
             pt.cex = sqrt(c(0.1, 0.5, 1, 3)) * bubble_adj,
             pt.bg = bubble_color[1],
             pch = 21, horiz = TRUE)
      
    } else if (plot_type == "heat_residuals") {
      
      resid_round <- pmin(resid, max_abs_resid) %>% pmax(resid, -max_abs_resid) %>% round(2)
      vals <- unique(as.numeric(resid_round)) %>% sort()
      ncolor <- length(vals)
      cols_redblue <- gplots::redblue(ncolor) %>% structure(names = vals)
      ydiff <- local({
        dd <- apply(data_mat, 1, diff)
        rbind(dd, dd[nrow(dd), ]) %>% t()
      })
      
      rect(xleft = Year_mat - 0.5, xright = Year_mat + 0.5,
           ybottom = data_mat - 0.5 * ydiff, ytop = data_mat + 0.5 * ydiff, 
           border = "grey60", col = cols_redblue[as.character(resid_round)])
      legend("topleft", 
             legend = c(paste0("<-", round(max_abs_resid, 1)), "0", paste0(">", round(max_abs_resid, 1))),
             col = "grey60", pt.cex = 1, pt.bg = cols_redblue[c(1, floor(0.5 * ncolor), ncolor)], 
             pch = 22, horiz = TRUE)
      
    } else if (plot_type == "hist_residuals") {
      hist(as.numeric(resid), xlab = "Pearson residuals", main = NULL)
    }
    return(invisible(resid))
  }
  # Mean length or age over time
  if (plot_type == 'mean') {
    mu <- mupred <- numeric(length = length(Year))
    for(i in 1:length(mu)) {
      mu[i] <- weighted.mean(data_val, obs[i, ], na.rm = TRUE)
      if (!is.null(fit)) mupred[i] <- weighted.mean(data_val, fit[i, ], na.rm = TRUE)
    }
    ystart <- which(!is.na(mu) & mu > 0)
    if (length(ystart)) {
      ind2 <- seq(ystart[1], length(mu))
    } else {
      ind2 <- ind
    }
    plot(Year[ind2], mu[ind2], xlab = "Year", ylab = paste0("Mean ", data_type), type = "o")
    if (!is.null(fit)) lines(Year[ind2], mupred[ind2], lwd = fit_linewidth, col = fit_color)

    return(invisible(mu))
  }

  # Annual comps (obs vs. fitted if available)
  if (plot_type == "annual") {
    old_par <- par(mfcol = c(4, 4), mar = rep(0, 4), oma = c(5.1, 5.1, 2.1, 2.1))
    on.exit(par(old_par), add = TRUE)
    
    ylim <- c(0, 1.1 * max(obs_prob_all, fit_prob_all, na.rm = TRUE))

    if (annual_yscale == "proportions") {
      obs_prob <- obs/rowSums(obs, na.rm = TRUE)
      if (!is.null(fit)) fit_prob <- fit/rowSums(fit, na.rm = TRUE)
      else fit_prob <- NULL
    }
    if (annual_yscale == "raw") {
      obs_prob <- obs
      fit_prob <- fit
    }

    yaxp <- c(0, max(pretty(ylim, n = 4)), 4)
    if (max(obs_prob_all, fit_prob_all, na.rm = TRUE) == 1) yaxp <- c(0, 1, 4)

    las <- 1
    for(i in 1:length(Year)) {
      yaxt <- ifelse(i %% 16 %in% c(1:4), "s", "n") # TRUE = first column
      xaxt <- ifelse(i < length(Year) & i %% 4 %in% c(1:3), "n", "s") # TRUE = first three rows

      plot(data_val, obs_prob[i, ], type = "n", ylim = ylim, yaxp = yaxp, xaxt = xaxt, yaxt = yaxt, las = las)
      abline(h = 0, col = "grey")
      lines(data_val, obs_prob[i, ], type = "o")
      if (!is.null(fit)) lines(data_val, fit_prob[i, ], lwd = fit_linewidth, col = fit_color)
      legend("topright", legend = c(Year[i], ifelse(is.null(N), "", paste0("N = ", N[i]))), bty = "n", xjust = 1)

      if (i %% 16 == 1) {
        mtext(data_lab, side = 1, line = 3, outer = TRUE)
        mtext(annual_ylab, side = 2, line = 3.5, outer = TRUE)
      }
    }
    return(invisible(list(obs = obs_prob, fit = fit_prob)))

  }

  invisible()
}


plot_surplus_production <- function(B, B0 = NULL, C, yield_fn = NULL, arrow_size = 0.07, xlab = NULL) {
  if (!is.null(B0)) {
    B <- B/B0
    if (is.null(xlab)) xlab <- expression(B/B[0])
  } else {
    if (is.null(xlab)) xlab <- "Biomass"
  }
  B_now <- B[1:(length(B)-1)]
  B_next <- B[2:length(B)]
  SP_now <- B_next - B_now + C

  xlim <- c(0, max(B))
  ylim <- c(min(0, min(SP_now)), max(SP_now))
  plot(B_now, SP_now, type = "n", xlab = xlab, xlim = xlim, ylim = ylim,
       ylab = "Surplus production")
  if (!is.null(yield_fn)) {
    if (!is.null(B0)) lines(yield_fn$B_B0, yield_fn$Yield) else {
      lines(yield_fn$B, yield_fn$Yield)
    }
  }
  arrows(x0 = B_now, y0 = SP_now[1:(length(B)-1)], x1 = B_next, y1 = SP_now[2:length(B)],
         length = arrow_size)
  abline(h = 0, col = "grey")

  invisible()
}


plot_Kobe <- function(biomass, exploit, arrow_size = 0.07, color = TRUE, xlab = expression(B/B[MSY]), ylab = expression(F/F[MSY])) {
  n.arrows <- length(exploit)
  if (length(biomass) > n.arrows) biomass <- biomass[1:n.arrows]

  x.max <- max(biomass, 1)
  y.max <- max(exploit, 1)
  plot(NULL, NULL, type = "n", xlab = xlab, ylab = ylab, xlim = c(0, max(1.1, 1.1 * x.max)), ylim = c(0, max(1.1, 1.1 * y.max)))
  if (color) {
    # Colors from https://www.rapidtables.com/web/color/html-color-codes.html
    green <- "#228B22"    #forestgreen
    yellow <- "#F0E68C"   #khaki
    red <- "#CD5C5C"      #indianred
    polygon(x = c(1, 1, 10*x.max, 10*x.max), y = c(1, -5, -5, 1), col = green, border = NA)
    polygon(x = c(-5, -5, 1, 1), y = c(1, -5, -5, 1), col = yellow, border = NA)
    polygon(x = c(1, 1, 10*x.max, 10*x.max), y = c(10*y.max, 1, 1, 10*y.max),
            col = yellow, border = NA)
    polygon(x = c(-5, -5, 1, 1), y = c(10*y.max, 1, 1, 10*y.max),
            col = red, border = NA)
    box()
  }
  arrows(x0 = biomass[1:(n.arrows-1)], y0 = exploit[1:(n.arrows-1)],
         x1 = biomass[2:n.arrows], y1 = exploit[2:n.arrows], length = arrow_size)
  abline(h = 0, col = "grey")
  abline(v = 0, col = "grey")
  if (!color) {
    abline(h = 1, lty = 2)
    abline(v = 1, lty = 2)
  }
  invisible()
}


#' Plot stock-recruitment function
#'
#' Plot stock-recruitment (with recruitment deviations if estimated).
#'
#' @param Spawners A vector of the number of the spawners (x-axis).
#' @param expectedR A vector of the expected recruitment (from the
#' stock-recruit function) corresponding to values of `Spawners`.
#' @param R0 Virgin recruitment.
#' @param S0 Virgin spawners.
#' @param rec_dev If recruitment deviations are estimated, a vector of estimated recruitment
#' (in normal space) corresponding to values of `Spawners`.
#' @param trajectory Indicates whether arrows will be drawn showing the trajectory of
#' spawners and recruitment deviations over time.
#' @param y_zoom If recruitment deviations are plotted, the y-axis limit relative to
#' maximum expected recruitment `expectedR`. If `NULL`, all recruitment values are plotted.
#' @param ylab Character string for label on y-axis.
#' @author Q. Huynh
#' @return A stock-recruit plot
#' @importFrom graphics text
#' @export plot_SR
plot_SR <- function(Spawners, expectedR, R0 = NULL, S0 = NULL, rec_dev = NULL, trajectory = FALSE,
                    y_zoom = NULL, ylab = "Recruitment") {
  if (is.null(rec_dev)) {
    R.max <- max(expectedR)
  } else {
    if (is.null(y_zoom)) R.max <- max(rec_dev)
    else R.max <- y_zoom * max(expectedR)
  }
  S.max <- max(c(Spawners, S0))
  plot(Spawners[order(Spawners)], expectedR[order(Spawners)], type = "l", xlim = c(0, 1.1 * S.max), ylim = c(0, 1.1 * R.max),
       xlab = "Spawning Stock Biomass (SSB)", lwd = ifelse(is.null(rec_dev), 1, 3), ylab = ylab)
  if (trajectory) {
    n.arrows <- length(Spawners)
    arrows(x0 = Spawners[1:(n.arrows-1)], y0 = rec_dev[1:(n.arrows-1)],
           x1 = Spawners[2:n.arrows], y1 = rec_dev[2:n.arrows], length = 0.07)
    
    if (any(expectedR != rec_dev)) {
      txt_ind <- seq(1, length(rec_dev), length.out = 10)
      if (all(txt_ind != length(rec_dev))) txt_ind <- c(txt_ind, length(rec_dev))
      text(Spawners[txt_ind], rec_dev[txt_ind], labels = names(rec_dev)[txt_ind], pos = 3)
      text(Spawners[txt_ind], rec_dev[txt_ind], labels = names(rec_dev)[txt_ind], pos = 3)
    }
    
  } else {
    if (is.null(rec_dev)) {
      points(Spawners, expectedR)
    } else {
      points(Spawners, rec_dev)
    }
  }
  if (!is.null(R0) && !is.null(S0)) points(S0, R0, col = "red", pch = 16)
  abline(h = 0, col = "grey")
  abline(v = 0, col = "grey")
}


plot_generic_at_age <- function(Age, quantity, label, ymax = 1.1 * max(quantity), xlab = "Age") {
  plot(Age, quantity, ylab = label, type = "o", ylim = c(0, ymax), xlab = xlab, zero_line = TRUE)
  invisible()
}

plot_ogive <- function(Age, ogive, label = "Selectivity") {
  plot_generic_at_age(Age = Age, quantity = ogive, label = label, ymax = 1.1)
  invisible()
}

plot_assess_timeseries <- function(report, var = "N", label = var, Year) {
  if (var == "N" && is.matrix(report$N)) {
    est <- rowSums(report$N)
  } else {
    est <- report[[var]]
  }
  if (missing(Year)) Year <- seq_len(length(est))
  plot_timeseries(Year, est, label = label)
  invisible()
}

plot_assess_fsel <- function(report, f_name, Age) {
  vul <- array(report$vul[dim(report$vul)[1], , ], dim(report$vul)[2:3])
  nf <- ncol(vul)
  if (missing(f_name)) f_name <- paste("Fleet", seq_len(nf))
  if (missing(Age)) Age <- seq_len(nrow(vul)) - 1
  matplot(
    Age, vul, type = "l", lty = 1, col = if (nf == 1) 1 else gplots::rich.colors(nf), 
    ylim = c(0, 1.1) * range(vul, na.rm = TRUE), 
    xlab = "Age", ylab = "Selectivity", zero_line = TRUE
  )
  if (nf > 1) legend("topleft", f_name, text.col = gplots::rich.colors(nf), bty = "n")
  invisible()
}

plot_assess_isel <- function(report, s_name, Age) {
  vul <- array(report$vul[dim(report$vul)[1], , ], dim(report$vul)[2:3])
  ni <- ncol(vul)
  if (missing(s_name)) s_name <- paste("Index", seq_len(ni))
  if (missing(Age)) Age <- seq_len(nrow(vul)) - 1
  matplot(
    Age, vul, type = "l", lty = 1, col = if (ni == 1) 1 else gplots::rich.colors(ni), 
    ylim = c(0, 1.1) * range(vul, na.rm = TRUE), 
    xlab = "Age", ylab = "Selectivity", zero_line = TRUE
  )
  if (ni > 1) legend("topleft", s_name, text.col = gplots::rich.colors(ni), bty = "n")
  invisible()
}

plot_assess_F <- function(report, f_name, Year) {
  FF <- report$F
  nf <- ncol(FF)
  if (missing(f_name)) f_name <- paste("Fleet", seq_len(nf))
  matplot(
    Year, FF, type = "l", lty = 1, col = if (nf == 1) 1 else gplots::rich.colors(nf), 
    ylim = c(0, 1.1) * range(FF, na.rm = TRUE), 
    xlab = "Year", ylab = "Fishing Mortality (F)", zero_line = TRUE
  )
  if (nf > 1) legend("topleft", f_name, text.col = gplots::rich.colors(nfleet), bty = "n")
  invisible()
}

plot_assess_recdev <- function(est, SE, Year) {
  if (missing(Year)) Year <- seq_len(length(est))
  plot_residuals(Year, est, SE, label = "log-Recruitment deviations")
  invisible()
}

plot_assess_SPR <- function(report, Year) {
  if (length(report$SPR_eq)) {
    if (missing(Year)) Year <- seq_len(length(report$SPR_eq))
    plot_assess_timeseries(report, "SPR_eq", label = "Spawning potential ratio", Year = Year)
    
    if (length(report$SPR_dyn)) {
      lines(Year, report$SPR_dyn, type = "o", pch = 16)
      legend("bottomleft", c("Equilibrium SPR", "Dynamic SPR"), lty = c(3, 1), pch = c(1, 16), bty = "n")
    }
  }
  invisible()
}

plot_assess_SR <- function(report, SB_var = "E", SB0_var = "E0_SR", SRR) {
  if (!is.null(report$Rec_dev)) {
    expectedR <- report$R/c(report$Rec_dev, 1)
  } else if (OM@SRrel %in% c(1, 2)) {
    expectedR <- R_pred(report[[SB_var]], report[["h"]], report[["R0"]], report[[SB0_var]], SRR)
  } else cli::cli_abort("Error in plotting recruitment")
  
  SB_SRR <- seq(0, 1.1, length.out = 100) * max(report[[SB_var]], report[[SB0_var]], na.rm = TRUE)
  if (SRR %in% c("BH", "Ricker")) {
    R_SRR <- R_pred(SB_SRR, report[["h"]], report[["R0"]], report[[SB0_var]], SRR)
  } else {
    R_SRR <- R_pred(SB_SRR, SR_type = "Mesnil-Rochet", Shinge = report$MRhinge, Rmax = report$MRRmax, gamma = report$MRgamma)
  }
  plot_SR(report[[SB_var]], expectedR, report$R0, report[[SB0_var]], report$R)
  lines(SB_SRR, R_SRR, lty = 2)
  
  invisible()
}

#' @importFrom graphics persp
plot_tv_biology <- function(x, y, z, theta = 45, phi = 35, expand = 0.55, xlab = "Year", ylab = "Age", zlab, check = FALSE) {
  if (check) {
    figure <- any(abs(apply(z, 2, diff)) > 0.001)
  } else {
    figure <- TRUE
  }
  
  if (figure) {
    persp(
      x = x, y = y, z = d$wt[1:nyears, ], theta = theta, phi = phi, expand = expand, xlab = xlab, ylab = ylab, 
      zlab = zlab, ticktype = "detailed"
    )
  }
  invisible()
}

calculate_Mohn_rho <- function(ts, est = NULL, ts_lab, est_lab = NULL, na.rm = FALSE) {
  rho_ts <- apply(ts, 3, Mohn_rho, na.rm = na.rm)
  rho_est <- if (!is.null(est)) apply(est, 2, Mohn_rho, type = "est", na.rm = na.rm) else NULL

  ans <- matrix(c(rho_ts, rho_est), ncol = 1)
  dimnames(ans) <- list(c(ts_lab, est_lab), "Mohn's rho")
  return(round(ans, 3))
}


Mohn_rho <- function(x, type = c("ts", "est"), na.rm = FALSE) {
  type <- match.arg(type)
  if (type == "ts") { # let x be a matrix of nrow = n_peel + 1 and ncol = nyear + 1
    terminal_ind <- apply(x[-1, , drop = FALSE], 1, function(y) sum(!is.na(y)))
    terminal_ind[!terminal_ind] <- ncol(x)
    n_peel <- length(terminal_ind)
    rho <- diag(x[1:n_peel + 1, terminal_ind, drop = FALSE])/x[1, terminal_ind] - 1
  } else { # let x be a vector of length n_peel + 1
    n_peel <- length(x) - 1
    rho <- x[1:n_peel + 1]/x[1] - 1
  }
  return(mean(rho, na.rm = na.rm))
}
