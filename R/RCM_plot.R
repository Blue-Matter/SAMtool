
plot_RCM2OM_histogram <- function(x, var = "R0", xlab = var) {
  value <- x@OM@cpars[[var]]
  if (!is.null(value)) hist(value, main = "", xlab = xlab)
  invisible(value)
}

plot_RCM2OM_Perr <- function(x, Year_hist, type = c("hist", "future"), nsim_future = 5, future_moments = FALSE) {
  if (is.null(x@OM@cpars$Perr_y)) return(invisible())
  
  type <- match.arg(type)
  
  nyears <- x@OM@nyears
  maxage <- x@OM@maxage
  
  Perr <- x@OM@cpars$Perr_y[, maxage + seq_len(nyears), drop = FALSE]
  if (missing(Year_hist)) Year_hist <- seq_len(nyears)
  if (type == "hist") {
    matplot(
      Year_hist, t(Perr), type = "l", col = "black", xlab = "Year", ylab = "Recruitment deviations",
      ylim = c(0, 1.1) * max(Perr), zero_line = TRUE
    )
  } else {
    nsim <- x@OM@nsim
    proyears <- x@OM@proyears
    Perr_future <- x@OM@cpars$Perr_y[, maxage + nyears + seq_len(proyears), drop = FALSE]
    
    matplot(
      Year_hist, t(Perr), type = "l", col = "black", xlab = "Year", ylab = "Recruitment deviations", lty = 1,
      xlim = range(Year_hist) + c(0, proyears), ylim = c(0, 1.1) * max(Perr, Perr_future), zero_line = TRUE
    )
    if (future_moments) {
      lines(max(Year_hist) + seq_len(proyears), apply(Perr_future, 2, mean, na.rm = TRUE), col = 2)
      lines(max(Year_hist) + seq_len(proyears), apply(Perr_future, 2, median, na.rm = TRUE), lty = 2)
      
      legend("topleft", c("Mean", "Median"), col = c("red", "black"), lty = c(1, 2), bty = "n")
      abline(h = c(0, 1), col = "grey")
    } else {
      sims <- seq_len(min(nsim_future, nsim))
      matlines(max(Year_hist) + seq_len(proyears), t(Perr_future[sims, , drop = FALSE]), lty = 1, type = "l")
    }
    
    abline(v = max(Year_hist), lty = 3)
  }
  invisible()
}

plot_RCM2OM_F <- function(x, Year_hist) {
  Find <- x@OM@cpars$Find
  if (!is.null(Find)) {
    matplot(Year_hist, t(Find), ylim = c(0, 1.1) * range(Find), type = "l", col = "black", xlab = "Year", ylab = "Apical F", zero_line = TRUE)
  }
  invisible()
}

plot_RCM2OM_vul <- function(x, Age) {
  if (is.null(x@OM@cpars$V)) return(invisible())
  if (missing(Age)) {
    RCMcontrol <- x@config$RCMcontrol
    Age <- seq(RCMcontrol@minage, RCMcontrol@maxage)
  }
  V <- x@OM@cpars$V[, , x@OM@nyears]
  matplot(Age, t(V), type = "l", col = "black", xlab = "Age", ylab = "Selectivity", ylim = c(0, 1.1), zero_line = TRUE)
  invisible()
}

plot_RCM2OM_correlation <- function(x, xvar, yvar, xlab = xvar, ylab = yvar) {
  var1 <- x@OM@cpars[[xvar]]
  var2 <- x@OM@cpars[[yvar]]
  
  check1 <- length(var1) && length(unique(var1)) > 1
  check2 <- length(var2) && length(unique(var2)) > 1
  
  if (check1 && check2) {
    plot(var1, var2, xlab = xlab, ylab = ylab, pch = 21, bg = "grey")
  }
  invisible()
}

plot_RCM_fsel_block <- function(x, f = 1, name = paste("Fleet", f),
                          type = c("length", "age"), Year, Age) {
  type <- match.arg(type)
  
  RCMdata <- x@data
  RCMcontrol <- x@config$RCMcontrol
  sel_block <- x@config$RCMcontrol@sel_block
  bl <- unique(sel_block[, f])
  vul_bb <- lapply(seq_along(bl), function(bb) {
    if (type == "length") {
      sapply(x@report, function(i) {
        if (!is.null(i$vul_len)) i$vul_len[, bl[bb]] else NA
      })
    } else {
      yvec <- sel_block[, f] == bl[bb]
      y <- which(yvec)[1]
      sapply(x@report, function(i) {
        i$vul[y, , f]
      })
    }
  })
  test <- sapply(vul_bb, function(x) all(!is.na(x)) && sum(x))
  if (any(test)) {
    
    bl_col <- if (length(bl) == 1) 1 else gplots::rich.colors(length(bl))
    if (missing(Year)) {
      RCMcontrol <- x@config$RCMcontrol
      Year <- seq(RCMcontrol@CurrentYr - RCMcontrol@nyears + 1, RCMcontrol@CurrentYr)
    }
    if (type == "length") {
      xvar <- x@config$RCMcontrol@lbinmid
      xlab <- "Length"
    } else {
      if (missing(Age)) {
        RCMcontrol <- x@config$RCMcontrol
        Age <- seq(RCMcontrol@minage, RCMcontrol@maxage)
      }
      xvar <- Age
      xlab <- "Age"
    }
    plot(
      xvar, NULL, type = "n", xlab = xlab, ylim = c(0, 1), 
      ylab = paste("Selectivity", name), zero_line = TRUE
    )
    for (i in seq_along(bl)) {
      if (test[i]) matlines(xvar, vul_bb[[i]], type = "l", lty = 1, col = bl_col[i])
    }
    if (length(bl) > 1) {
      Year_legend <- sapply(bl, function(bb) {
        Year[sel_block[, f] == bb] %>% range() %>% paste(collapse = "-")
      })
      legend("topright", Year_legend, col = bl_col, lwd = 1, bty = "n")
    }
  }
  invisible()
}

plot_RCM_fsel_terminal <- function(x, f = 1, name = paste("Fleet", f), type = c("length", "age"), Age, scenario = make_scenario()) {
  type <- match.arg(type)
  
  RCMdata <- x@data
  if (type == "length") {
    bl <- x@config$RCMcontrol@sel_block[, f]
    b <- bl[length(bl)]
    vul <- sapply(x@report, function(i) if (!is.null(i$vul_len)) i$vul_len[, b] else NA)
  } else {
    vul <- sapply(x@report, function(i) {
      .vul <- i$vul[, , f]
      .vul[nrow(.vul), ]
    })
  }
  test <- all(!is.na(vul)) && sum(vul)
  if (test) {
    if (type == "length") {
      xvar <- x@config$RCMcontrol@lbinmid
      xlab <- "Length"
    } else {
      if (missing(Age)) {
        RCMcontrol <- x@config$RCMcontrol
        Age <- seq(RCMcontrol@minage, RCMcontrol@maxage)
      }
      xvar <- Age
      xlab <- "Age"
    }
    matplot(
      xvar, vul, type = "l", xlab = xlab, ylim = c(0, 1), 
      lty = scenario$lty, col = scenario$col,
      ylab = paste("Selectivity", name), zero_line = TRUE
    )
    if (length(scenario$names) > 1) {
      legend("topright", legend = scenario$names, col = scenario$col_legend, lty = scenario$lty, lwd = 1, bty = "n")
    }
  }
  invisible()
}

make_scenario <- function(scenario = list()) {
  if (is.null(scenario$col)) scenario$col <- 1
  if (is.null(scenario$lty)) scenario$lty <- rep(1, length(scenario$col))
  if (is.null(scenario$names)) scenario$names <- "NULL"
  if (is.null(scenario$col_legend)) scenario$col_legend <- rep(1, length(scenario$names))
  return(scenario)
}

plot_RCM_F <- function(x, f, name = paste("Fleet", f), Year, scenario = make_scenario()) {
  FM <- sapply(x@report, function(i) i$F[, f])
  if (missing(Year)) {
    RCMcontrol <- x@config$RCMcontrol
    Year <- seq(RCMcontrol@CurrentYr - RCMcontrol@nyears + 1, RCMcontrol@CurrentYr)
  }
  matplot(
    Year, FM, type = "l", col = scenario$col, lty = scenario$lty, ylim = c(0, 1.1) * range(FM, na.rm = TRUE), 
    xlab = "Year", ylab = paste("Fishing Mortality of", name), zero_line = TRUE
  )
  if (length(scenario$names) > 1) {
    legend("topleft", legend = scenario$names, col = scenario$col_legend, lty = scenario$lty, lwd = 1, bty = "n")
  }
}

plot_RCM_Catch <- function(x, f = 1, name = paste("Fleet", f), Year, scenario = make_scenario(list(col = 2))) {
  RCMdata <- x@data
  Cpred <- sapply(x@report, function(i) i$Cpred[, f])
  
  if (missing(Year)) {
    RCMcontrol <- x@config$RCMcontrol
    Year <- seq(RCMcontrol@CurrentYr - RCMcontrol@nyears + 1, RCMcontrol@CurrentYr)
  }
  if (any(RCMdata@Chist > 0, na.rm = TRUE)) {
    Chist <- RCMdata@Chist[, f]
    ylim <- c(0.9, 1.1) * range(Cpred, Chist, na.rm = TRUE)
    plot(Year, Chist, type = "o", xlab = "Year", ylab = paste("Catch of", name), ylim = ylim)
    matlines(Year, Cpred, col = scenario$col, lty = scenario$lty)
  } else {
    matplot(
      Year, Cpred, col = scenario$col, type = "l", lty = scenario$lty, xlab = "Year", 
      ylab = paste("Predicted catch of", name), zero_line = TRUE
    )
  }
  if (length(scenario$names) > 1) {
    legend("topleft", legend = scenario$names, col = scenario$col_legend, lty = scenario$lty, lwd = 1, bty = "n")
  }
  
  invisible()
}

plot_RCM_MA <- function(x, f = 1, s, name = paste("Fleet", f), Year, Age, scenario = make_scenario()) {
  if (missing(Age)) {
    RCMcontrol <- x@config$RCMcontrol
    Age <- seq(RCMcontrol@minage, RCMcontrol@maxage)
  }
  if (missing(f) && missing(s)) cli::cli_abort("Need fleet (f) or survey (s) index")
  RCMdata <- x@data
  if (missing(s)) {
    MApred <- sapply(x@report, function(i) i$CAApred[, , f] %*% Age/i$CN[, f])
    MAobs <- (RCMdata@CAA[, , f] %*% Age)/rowSums(RCMdata@CAA[, , f], na.rm = TRUE)
  } else {
    MApred <- sapply(x@report, function(i) i$IAApred[, , s] %*% Age/rowSums(i$IAApred[, , s]))
    MAobs <- (RCMdata@IAA[, , s] %*% Age)/rowSums(RCMdata@IAA[, , s], na.rm = TRUE)
  }
  
  if (sum(MApred, na.rm = TRUE)) {
    
    if (missing(Year)) {
      RCMcontrol <- x@config$RCMcontrol
      Year <- seq(RCMcontrol@CurrentYr - RCMcontrol@nyears + 1, RCMcontrol@CurrentYr)
    }
    matplot(
      Year, MApred, type = "l", col = scenario$col, lty = scenario$lty, 
      xlab = "Year", ylab = "Mean age", ylim = c(0.9, 1.1) * range(MApred, MAobs, na.rm = TRUE)
    )
    if (any(MAobs > 0, na.rm = TRUE)) lines(Year, MAobs, type = "o")
    if (length(scenario$names) > 1) {
      legend("topleft", legend = scenario$names, col = scenario$col_legend, lty = scenario$lty, lwd = 1, bty = "n")
    }
  }
  invisible()
}

plot_RCM_ML <- function(x, f = 1, s, name = paste("Fleet", f), Year, scenario = make_scenario()) {
  RCMdata <- x@data
  
  if (missing(f) && missing(s)) cli::cli_abort("Need fleet (f) or survey (s) index")
  
  if (missing(s)) {
    if (RCMdata@MS_type == "length" && any(RCMdata@MS[, f] > 0, na.rm = TRUE)) {
      MLobs <- RCMdata@MS[, f]
      MLpred <- sapply(x@report, function(i) i$MLpred[, f])
    } else if (any(RCMdata@CAL[, , f] > 0, na.rm = TRUE)) {
      lbinmid <- x@config$RCMcontrol@lbinmid
      MLobs <- (RCMdata@CAL[, , f] %*% lbinmid)/rowSums(RCMdata@CAL[, , f], na.rm = TRUE)
      MLpred <- sapply(x@report, function(i) (i$CALpred[, , f] %*% lbinmid)/rowSums(i$CALpred[, , f], na.rm = TRUE))
    } else {
      MLobs <- MLpred <- NA
    }
  } else {
    lbinmid <- x@config$RCMcontrol@lbinmid
    MLpred <- sapply(x@report, function(i) if (!is.null(i$IALpred)) {
      i$IALpred[, , s] %*% lbinmid/rowSums(i$IAApred[, , s])
    } else {
      NA
    })
    MLobs <- (RCMdata@IAL[, , s] %*% lbinmid)/rowSums(RCMdata@IAL[, , s], na.rm = TRUE)
  }
  
  if (!all(is.na(MLpred))) {
    
    if (missing(Year)) {
      RCMcontrol <- x@config$RCMcontrol
      Year <- seq(RCMcontrol@CurrentYr - RCMcontrol@nyears + 1, RCMcontrol@CurrentYr)
    }
    matplot(
      Year, MLpred, type = "l", col = scenario$col, lty = scenario$lty, 
      xlab = "Year", ylab = "Mean length", ylim = c(0.9, 1.1) * range(MLpred, MLobs, na.rm = TRUE)
    )
    lines(Year, MLobs, type = "o")
    if (length(scenario$names) > 1) {
      legend("topleft", legend = scenario$names, col = scenario$col_legend, lty = scenario$lty, lwd = 1, bty = "n")
    }
  }
  invisible()
}

plot_RCM_MW <- function(x, f = 1, name = paste("Fleet", f), Year, scenario = make_scenario()) {
  RCMdata <- x@data
  if (RCMdata@MS_type == "weight" && any(RCMdata@MS[, f] > 0, na.rm = TRUE)) {
    MWobs <- RCMdata@MS[, f]
  } else MWobs <- NA
  if (!all(is.na(MWobs))) {
    MWpred <- sapply(x@report, function(i) i$MWpred[, f])
    if (missing(Year)) {
      RCMcontrol <- x@config$RCMcontrol
      Year <- seq(RCMcontrol@CurrentYr - RCMcontrol@nyears + 1, RCMcontrol@CurrentYr)
    }
    matplot(
      Year, MWpred, type = "l", col = scenario$col, lty = scenario$lty, 
      xlab = "Year", ylab = "Mean weight", ylim = c(0.9, 1.1) * range(MWpred, MWobs, na.rm = TRUE)
    )
    lines(Year, MWobs, type = "o")
    if (length(scenario$names) > 1) {
      legend("topleft", legend = scenario$names, col = scenario$col_legend, lty = scenario$lty, lwd = 1, bty = "n")
    }
  }
  
  invisible()
}

plot_RCM_agecomp <- function(x, f = 1, s, Year, Age, scenario = make_scenario()) {
  if (missing(f) && missing(s)) cli::cli_abort("Need fleet (f) or survey (s) index")
  RCMdata <- x@data
  if (missing(Year)) {
    RCMcontrol <- x@config$RCMcontrol
    Year <- seq(RCMcontrol@CurrentYr - RCMcontrol@nyears + 1, RCMcontrol@CurrentYr)
  }
  if (missing(Age)) {
    RCMcontrol <- x@config$RCMcontrol
    Age <- seq(RCMcontrol@minage, RCMcontrol@maxage)
  }
  if (missing(s)) {
    if (any(RCMdata@CAA[, , f] > 0, na.rm = TRUE)) {
      plot_composition_RCM(Year, x@CAA[, , , f], RCMdata@CAA[, , f], N = round(RCMdata@CAA_ESS[, f], 1), ages = Age)
    } else {
      plot_composition_RCM(Year, x@CAA[, , , f], ages = Age)
    }
  } else if (length(RCMdata@IAA) && any(RCMdata@IAA[, , s] > 0, na.rm = TRUE)) {
    pred_IAA <- sapply(x@report, function(i) i$IAA[, , s], simplify = "array") %>% 
      aperm(c(3, 1, 2))
    plot_composition_RCM(Year, pred_IAA, RCMdata@IAA[, , s], N = round(RCMdata@IAA_ESS[, s], 1), ages = Age)
  }
  invisible()
}

plot_RCM_lencomp <- function(x, f = 1, s, Year, scenario = make_scenario()) {
  if (missing(f) && missing(s)) cli::cli_abort("Need fleet (f) or survey (s) index")
  RCMdata <- x@data
  if (missing(s)) {
    if (any(RCMdata@CAL[, , f] > 0, na.rm = TRUE)) {
      if (missing(Year)) {
        RCMcontrol <- x@config$RCMcontrol
        Year <- seq(RCMcontrol@CurrentYr - RCMcontrol@nyears + 1, RCMcontrol@CurrentYr)
      }
      plot_composition_RCM(
        Year, x@CAL[, , , f], x@RCMdata@CAL[, , f], 
        N = round(RCMdata@CAL_ESS[, f], 1), CAL_bins = x@config$RCMcontrol@lbinmid, dat_color = 1
      )
    }
  } else if (length(RCMdata@IAL) && any(RCMdata@IAL[, , s] > 0, na.rm = TRUE)) {
    pred_IAL <- sapply(x@report, function(i) i$IAL[, , s], simplify = "array") %>% 
      aperm(c(3, 1, 2))
    if (missing(Year)) {
      RCMcontrol <- x@config$RCMcontrol
      Year <- seq(RCMcontrol@CurrentYr - RCMcontrol@nyears + 1, RCMcontrol@CurrentYr)
    }
    plot_composition_RCM(
      Year, pred_IAL, RCMdata@IAL[, , s], 
      N = round(RCMdata@IAL_ESS[, s], 1), 
      CAL_bins = x@config$RCMcontrol@lbinmid, dat_color = 1
    )
  }
  invisible()
}

plot_RCM_isel <- function(x, s = 1, name = paste("Index", s), type = c("length", "age"), Age, scenario = make_scenario()) {
  type <- match.arg(type)
  
  if (type == "length") {
    ivul <- sapply(x@report, function(i) if (!is.null(i$ivul_len)) i$ivul_len[, s] else NA)
  } else {
    ivul <- sapply(x@report, function(i) if (!is.null(i$ivul)) i$ivul[1, , s] else NA)
  }
  
  if (all(!is.na(ivul)) && sum(ivul, na.rm = TRUE)) {
    RCMdata <- x@data
    if (type == "length") {
      xvar <- x@config$RCMcontrol@lbinmid
      xlab <- "Length"
    } else {
      if (missing(Age)) {
        RCMcontrol <- x@config$RCMcontrol
        Age <- seq(RCMcontrol@minage, RCMcontrol@maxage)
      }
      xvar <- Age
      xlab <- "Age"
    }
    matplot(
      xvar, ivul, type = "l", xlab = xlab, ylim = c(0, 1),
      col = scenario$col, lty = scenario$lty, ylab = paste("Selectivity of", name), zero_line = TRUE
    )
    if (length(scenario$names) > 1) {
      legend("topleft", legend = scenario$names, col = scenario$col_legend, lty = scenario$lty, lwd = 1, bty = "n")
    }
  }
  invisible()
}

plot_RCM_index <- function(x, s = 1, name = paste("Index", s), type = c("fit", "residual"), 
                           zoom = FALSE, Year, mean_fit = FALSE, scenario = make_scenario()) {
  type <- match.arg(type)
  
  RCMdata <- x@data
  Iobs <- RCMdata@Index[, s]
  if (mean_fit) {
    Ipred <- x@mean_fit@report$Ipred[, s]
  } else {
    Ipred <- sapply(x@report, function(i) i$Ipred[, s])
  }
  if (sum(Ipred, Iobs, na.rm = TRUE)) {
    if (missing(Year)) {
      RCMcontrol <- x@config$RCMcontrol
      Year <- seq(RCMcontrol@CurrentYr - RCMcontrol@nyears + 1, RCMcontrol@CurrentYr)
    }
    if (zoom) {
      ind <- seq(min(which(!is.na(Iobs))), max(which(!is.na(Iobs))))
    } else {
      ind <- rep(TRUE, length(Year))
    }
    
    if (type == "fit") {
      if (length(RCMdata@I_sd)) {
        err <- exp(log(Iobs) + outer(RCMdata@I_sd[, s], c(-1.96, 1.96)))
      } else {
        err <- cbind(Iobs, Iobs)
      }
      if (is.matrix(Ipred)) {
        matplot(
          Year[ind], Ipred[ind, ], type = "l", col = scenario$col, lty = scenario$lty, 
          ylim = c(0, 1.1) * max(Ipred, Iobs, err, na.rm = TRUE), 
          xlab = "Year", ylab = name, zero_line = TRUE
        )
      } else {
        plot(
          Year[ind], Ipred[ind], type = "l", col = scenario$col, lty = scenario$lty, 
          lwd = 3, ylim = c(0, 1.1) * max(Ipred, Iobs, err, na.rm = TRUE), 
          xlab = "Year", ylab = name, zero_line = TRUE
        )
      }
      
      if (length(RCMdata@I_sd)) {
        points(Year[ind], Iobs[ind], type = "o", lwd = 3, pch = 16)
        arrows(Year[ind], y0 = err[ind, 1], y1 = err[ind, 2], length = 0, lwd = 1.5)
      } else {
        lines(Year[ind], Iobs[ind], lwd = 3, pch = 16)
      }
    } else if (type == "residual") {
      yvar <- log(Iobs/Ipred)
      if (is.matrix(Ipred)) {
        matplot(Year[ind], yvar[ind], type = "l", col = scenario$col, lty = scenario$lty, 
                xlab = "Year", ylab = name, zero_line = TRUE)
      } else {
        plot(Year[ind], yvar[ind], type = "l", col = scenario$col, lty = scenario$lty, 
             lwd = 3, xlab = "Year", ylab = name, zero_line = TRUE)
      }
    }
    
    if (mean_fit) {
      log_like <- sum(x@mean_fit@report$nll_index[, s, 1])
    } else {
      log_like <- sapply(x@report, function(i) sum(i$nll_index[, s, 1]))
    }
    if (!sum(log_like, na.rm=TRUE)) title("**Index not in likelihood**", col.main = "magenta")
    if (length(scenario$names) > 1) {
      legend("topleft", legend = scenario$names, col = scenario$col_legend, lty = scenario$lty, lwd = 1, bty = "n")
    }
  }
  
  invisible()
}

plot_RCM_initD <- function(x) {
  initD <- vapply(x@report, function(i) i$E[1]/i$E0_SR, numeric(1))
  hist(initD, main = "", xlab = "Initial depletion")
}

plot_RCM_R <- function(x, Year, dev = FALSE, scenario = make_scenario()) {
  yvar <- sapply(x@report, getElement, ifelse(dev, "log_rec_dev", "R"))
  if (missing(Year)) {
    RCMcontrol <- x@config$RCMcontrol
    if (dev) {
      Year <- seq(RCMcontrol@CurrentYr - RCMcontrol@nyears + 1, RCMcontrol@CurrentYr)
    } else {
      Year <- seq(RCMcontrol@CurrentYr - RCMcontrol@nyears + 1, RCMcontrol@CurrentYr+1)
    }
  } else if (dev) {
    xvar <- Year
  } else {
    xvar <- c(Year, max(Year) + 1)
  }
  if (dev) {
    matplot(xvar, yvar, type = "l", col = scenario$col, lty = scenario$lty, xlab = "Year", ylab = "log-recruitment deviations", zero_line = TRUE)
  } else {
    matplot(
      xvar, yvar, ylim = c(0, 1.1) * max(yvar, na.rm = TRUE), 
      type = "l", col = scenario$col, lty = scenario$lty, xlab = "Year", ylab = "Recruitment", zero_line = TRUE
    )
  }
  if (length(scenario$names) > 1) {
    legend("topleft", legend = scenario$names, col = scenario$col_legend, lty = scenario$lty, lwd = 1, bty = "n")
  }
  invisible()
}

plot_RCM_SSB <- function(x, Year, type = c("SSB", "depletion", "dynamic_SSB0"), scenario = make_scenario()) {
  type <- match.arg(type)
  E <- sapply(x@report, getElement, "E")
  
  if (type == "SSB") {
    yvar <- sapply(x@report, getElement, "E")
    ylab <- "Spawning biomass"
  } else if (type == "depletion") {
    yvar <- sapply(x@report, function(i) i$E/i$E0_SR)
    ylab <- "Spawning depletion"
  } else {
    yvar <- sapply(x@report, getElement, "dynamic_SSB0")
    ylab <- expression(Dynamic~~SSB[0])
  }
  
  if (missing(Year)) {
    RCMcontrol <- x@config$RCMcontrol
    Yearplusone <- seq(RCMcontrol@CurrentYr - RCMcontrol@nyears + 1, RCMcontrol@CurrentYr+1)
  } else {
    Yearplusone <- c(Year, max(Year) + 1)
  }
  matplot(
    Yearplusone, yvar, ylim = c(0, 1.1) * max(yvar, na.rm = TRUE), 
    type = "l", col = scenario$col, lty = scenario$lty, xlab = "Year", ylab = ylab, zero_line = TRUE
  )
  if (length(scenario$names) > 1) {
    legend("topleft", legend = scenario$names, col = scenario$col_legend, lty = scenario$lty, lwd = 1, bty = "n")
  }
  invisible()
}

plot_RCM_SPR <- function(x, type = c("eq", "dyn"), Year, scenario = make_scenario()) {
  type <- match.arg(type)
  yvar <- sapply(x@report, getElement, ifelse(type == "eq", "SPR_eq", "SPR_dyn"))
  if (missing(Year)) {
    RCMcontrol <- x@config$RCMcontrol
    Year <- seq(RCMcontrol@CurrentYr - RCMcontrol@nyears + 1, RCMcontrol@CurrentYr)
  }
  matplot(
    Year, yvar, type = "l", col = scenario$col, lty = scenario$lty, ylim = c(0, 1), 
    xlab = "Year", ylab = ifelse(type == "eq", "Equilibrium SPR", "Dynamic SPR"), zero_line = TRUE
  )
  if (length(scenario$names) > 1) {
    legend("topleft", legend = scenario$names, col = scenario$col, lty = scenario$lty, lwd = 1, bty = "n")
  }
  invisible()
}

plot_RCM_Catchsummary <- function(x, Year, f_name) {
  Chist <- x@data@Chist
  nf <- ncol(Chist)
  if (sum(Chist)) {
    if (missing(Year)) {
      RCMcontrol <- x@config$RCMcontrol
      Year <- seq(RCMcontrol@CurrentYr - RCMcontrol@nyears + 1, RCMcontrol@CurrentYr)
    }
    if (missing(f_name)) f_name <- paste("Fleet", seq_len(nf))
    matplot(
      Year, Chist, type = "l", lty = 1, col = if (nf == 1) 1 else gplots::rich.colors(nf), 
      ylim = c(0, 1.1) * range(Chist, na.rm = TRUE), 
      xlab = "Year", ylab = "Catch", zero_line = TRUE
    )
    if (nf > 1) legend("topleft", f_name, text.col = gplots::rich.colors(nf), bty = "n")
  }
  invisible()
}

#' @param RCMfit An object of class [RCMfit-class] (output from [FitRCM()]).
#' @param f Integer, the fleet number.
#' @param s Integer, the index (survey) number. For `plot_RCMfit_agecomp` and `plot_RCMfit_lencomp`, plots the index
#' composition when provided, otherwise the fleet composition.
#' @param name Character, the name of the fleet or index for plot labels.
#' @param type For `plot_RCMfit_fsel_block`, whether to plot length or age selectivity.
#' @param resid Logical, whether to plot log-residuals of the index instead of the observed and predicted values.
#' @param zoom Logical, whether to restrict the x-axis to years with index data.
#' @param plot_type Character, the type of composition plot.
#' @details
#' Individual figures in the report are generated by the following functions:
#' - `plot_RCMfit_Catchsummary` Catch time series of all fleets
#' - `plot_RCMfit_fsel_block` Selectivity of each time block of a fleet (if more than one block)
#' - `plot_RCMfit_index` Observed and predicted index, or residuals
#' - `plot_RCMfit_agecomp` Fit to fleet or index age composition
#' - `plot_RCMfit_lencomp` Fit to fleet or index length composition
#' - `plot_RCMfit_MS` Fit to fleet mean size
#' @rdname plot.RCMfit
#' @export
plot_RCMfit_Catchsummary <- function(RCMfit, Year, f_name) {
  Chist <- RCMfit@RCMdata@Chist
  nf <- ncol(Chist)
  if (sum(Chist)) {
    if (missing(Year)) {
      RCMcontrol <- RCMfit@RCMcontrol
      Year <- seq(RCMcontrol@CurrentYr - RCMcontrol@nyears + 1, RCMcontrol@CurrentYr)
    }
    if (missing(f_name)) f_name <- paste("Fleet", seq_len(nf))
    matplot(
      Year, Chist, type = "l", lty = 1, col = if (nf == 1) 1 else gplots::rich.colors(nf), 
      ylim = c(0, 1.1) * range(Chist, na.rm = TRUE), 
      xlab = "Year", ylab = "Catch", zero_line = TRUE
    )
    if (nf > 1) legend("topleft", f_name, text.col = gplots::rich.colors(nf), bty = "n")
  }
  invisible()
}

#' @rdname plot.RCMfit
#' @export
plot_RCMfit_fsel_block <- function(RCMfit, f = 1, type = c("length", "age"), name = paste("Fleet", f), Year, Age) {
  type <- match.arg(type)
  if (length(RCMfit@report)) {
    RCMdata <- RCMfit@RCMdata
    b <- RCMfit@RCMcontrol@sel_block[, f]
    nb <- length(unique(b))
    
    if (nb > 1) {
      cols <- gplots::rich.colors(nb)
      
      if (missing(Year)) {
        RCMcontrol <- RCMfit@RCMcontrol
        Year <- seq(RCMcontrol@CurrentYr - RCMcontrol@nyears + 1, RCMcontrol@CurrentYr)
      }
      Year_legend <- sapply(unique(b), function(bb) {
        y <- Year[b == bb]
        if (length(y) > 1) {
          range(y) %>% paste(collapse = "-")
        } else {
          y
        }
      })
      
      if (type == "length") {
        Length <- RCMfit@RCMcontrol@lbinmid
        vul <- lapply(unique(b), function(bb) {
          if (!is.null(RCMfit@report$vul_len)) {
            RCMfit@report$vul_len[, bb]
          } else {
            NA
          }
        })
        test <- vapply(vul, function(x) all(!is.na(x)) && sum(x), logical(1))
        if (any(test)) {
          matplot(Length, Length, ylim = c(0, 1), type = "n", ylab = paste(name, "Selectivity"), zero_line = TRUE)
          for (i in seq_along(vul)) if (test[i]) lines(Length, vul[[i]], lty = 1, col = cols[i])
          legend("topleft", legend = Year_legend[test], col = cols[test], lty = 1, bty = "n")
        }
      } else {
        if (missing(Age)) {
          RCMcontrol <- RCMfit@RCMcontrol
          Age <- seq(RCMcontrol@minage, RCMcontrol@maxage)
        }
        vul <- sapply(unique(b), function(bb) {
          y <- which(b == bb)[1]
          RCMfit@report$vul[y, , f]
        })
        matplot(Age, vul, type = "l", lty = 1, col = cols, ylab = paste(name, "Selectivity"), zero_line = TRUE)
        legend("topleft", legend = Year_legend, col = cols, lty = 1, bty = "n")
      }
      
    }
  }
  invisible()
}

#' @rdname plot.RCMfit
#' @export
plot_RCMfit_index <- function(RCMfit, s = 1, name = paste("Index", s), resid = FALSE, Year, zoom = FALSE) {
  if (length(RCMfit@report)) {
    RCMdata <- RCMfit@RCMdata
    ind <- !is.na(RCMdata@Index[, s])
    
    if (any(ind)) {
      if (missing(Year)) {
        RCMcontrol <- RCMfit@RCMcontrol
        Year <- seq(RCMcontrol@CurrentYr - RCMcontrol@nyears + 1, RCMcontrol@CurrentYr)
      }
      if (resid) {
        plot_residuals(Year[ind], log(RCMdata@Index[, s]/RCMfit@report$Ipred[, s])[ind], label = paste(name, "residual"))
      } else {
        if (zoom) {
          plot_timeseries(Year[ind], RCMdata@Index[ind, s], RCMfit@report$Ipred[ind, s], RCMdata@I_sd[ind, s], label = name)
        } else {
          plot_timeseries(Year, RCMdata@Index[, s], RCMfit@report$Ipred[, s], RCMdata@I_sd[, s], label = name)
        }
      }
    }
  }
  invisible()
}

#' @rdname plot.RCMfit
#' @export
plot_RCMfit_agecomp <- function(RCMfit, f = 1, s, Year, Age,
                                plot_type = c("annual", "bubble_data", "bubble_residuals", "mean", "heat_residuals",
                                              "hist_residuals")) {
  if (length(RCMfit@report)) {
    RCMdata <- RCMfit@RCMdata
    
    if (missing(s)) {
      obs <- array(RCMdata@CAA[, , f], dim(RCMdata@CAA)[1:2])
      pred <- array(RCMfit@report$CAApred[, , f], dim(obs))
      N <- RCMdata@CAA_ESS[, f]
    } else {
      obs <- array(RCMdata@IAA[, , s], dim(RCMdata@IAA)[1:2])
      pred <- array(RCMfit@report$IAApred[, , s], dim(obs))
      N <- RCMdata@IAA_ESS[, s]
    }
    if (sum(obs)) {
      plot_type <- match.arg(plot_type)
      
      if (missing(Year)) {
        RCMcontrol <- RCMfit@RCMcontrol
        Year <- seq(RCMcontrol@CurrentYr - RCMcontrol@nyears + 1, RCMcontrol@CurrentYr)
      }
      if (missing(Age)) {
        RCMcontrol <- RCMfit@RCMcontrol
        Age <- seq(RCMcontrol@minage, RCMcontrol@maxage)
      }
      plot_composition(Year, obs, pred, plot_type = plot_type, ages = Age, ind = rowSums(obs) > 0)
    }
  }
  invisible()
}

#' @rdname plot.RCMfit
#' @export
plot_RCMfit_lencomp <- function(RCMfit, f = 1, s, Year,
                                plot_type = c("annual", "bubble_data", "bubble_residuals", "mean", "heat_residuals",
                                              "hist_residuals")) {
  if (length(RCMfit@report)) {
    RCMdata <- RCMfit@RCMdata
    
    if (missing(s)) {
      obs <- array(RCMdata@CAL[, , f], dim(RCMdata@CAL)[1:2])
      pred <- array(RCMfit@report$CALpred[, , f], dim(obs))
      N <- RCMdata@CAL_ESS[, f]
    } else {
      obs <- array(RCMdata@IAL[, , s], dim(RCMdata@IAL)[1:2])
      pred <- array(RCMfit@report$IALpred[, , s], dim(obs))
      N <- RCMdata@IAL_ESS[, s]
    }
    if (sum(obs)) {
      plot_type <- match.arg(plot_type)
      
      if (missing(Year)) {
        RCMcontrol <- RCMfit@RCMcontrol
        Year <- seq(RCMcontrol@CurrentYr - RCMcontrol@nyears + 1, RCMcontrol@CurrentYr)
      }
      len_bins <- RCMfit@RCMcontrol@lbinmid
      plot_composition(Year, obs, pred, plot_type = plot_type, CAL_bins = len_bins, ind = rowSums(obs) > 0)
    }
  }
  
  invisible()
}

#' @rdname plot.RCMfit
#' @export
plot_RCMfit_MS <- function(RCMfit, f = 1, name = paste("Fleet", f), Year) {
  if (length(RCMfit@report)) {
    obs <- RCMfit@RCMdata@MS[, f]
    if (any(!is.na(obs))) {
      type <- RCMfit@RCMdata@MS_type
      if (type == "length") {
        pred <- RCMfit@report$MLpred[, f]
        label <- paste("Mean Length from", name)
      } else {
        pred <- RCMfit@report$MWpred[, f]
        label <- paste("Mean Weight from", name)
      }
      if (missing(Year)) {
        RCMcontrol <- RCMfit@RCMcontrol
        Year <- seq(RCMcontrol@CurrentYr - RCMcontrol@nyears + 1, RCMcontrol@CurrentYr)
      }
      plot_timeseries(Year, obs, pred, NULL, label = label)
    }
  }
  invisible()
}

plot_composition_RCM <- function(Year, fit, dat = NULL, CAL_bins = NULL, ages = NULL, annual_ylab = "Frequency",
                                 annual_yscale = c("proportions", "raw"), 
                                 N = if (is.null(dat)) NULL else round(rowSums(dat)), 
                                 dat_linewidth = 2, dat_color = "black", fit_color = 2) {
  old_par <- par(mfcol = c(4, 4), mar = rep(0, 4), oma = c(5.1, 5.1, 2.1, 2.1))
  on.exit(par(old_par), add = TRUE)
  
  if (is.matrix(fit)) fit <- array(fit, c(1, dim(fit)))
  
  annual_yscale <- match.arg(annual_yscale)
  if (is.null(CAL_bins)) data_type <- "age" else data_type <- "length"
  
  if (data_type == 'length') {
    data_val <- CAL_bins
    data_lab <- "Length"
  }
  if (data_type == 'age') {
    data_val <- if (is.null(ages)) 1:dim(fit)[3] else ages
    data_lab <- "Age"
  }
  
  # Annual comps (fit vs. dat if available)
  if (annual_yscale == "proportions") {
    fit_plot <- apply(fit, 1:2, function(x) x/sum(x)) %>% aperm(c(2, 3, 1))
    if (!is.null(dat)) {
      dat_plot <- dat/rowSums(dat)
    } else {
      dat_plot <- dat
    }
  } else {
    fit_plot <- fit
    dat_plot <- dat
  }
  ylim <- c(0, 1.1 * max(fit_plot, dat_plot, na.rm = TRUE))
  yaxp <- c(0, max(pretty(ylim, n = 4)), 4)
  if (max(c(fit_plot, dat_plot), na.rm = TRUE) == 1) yaxp <- c(0, 1, 4)
  if (is.null(N)) {
    N_plot <- rep("", length(Year))
  } else {
    N_plot <- paste("N =", N)
  }
  
  las <- 1
  
  for (i in seq_along(Year)) {
    yaxt <- ifelse(i %% 16 %in% c(1:4), "s", "n") # TRUE = first column
    xaxt <- ifelse(i < length(Year) & i %% 4 %in% c(1:3), "n", "s") # TRUE = first three rows
    
    if (dim(fit_plot)[1] == 1) {
      plot(
        data_val, fit_plot[, i, ], type = "l", col = ifelse(is.null(dat), 1, fit_color),
        ylim = ylim, yaxp = yaxp, xaxt = xaxt, yaxt = yaxt, las = las, zero_line = TRUE
      )
    } else {
      matplot(
        data_val, t(fit_plot[, i, ]), type = "l", col = ifelse(is.null(dat), 1, fit_color),
        ylim = ylim, yaxp = yaxp, xaxt = xaxt, yaxt = yaxt, las = las, zero_line = TRUE
      )
    }
    if (!is.null(dat)) lines(data_val, dat_plot[i, ], lwd = 1.5, col = dat_color)
    legend("topright", legend = c(Year[i], N_plot[i]), bty = "n", xjust = 1)
    
    if (i %% 16 == 1) {
      mtext(data_lab, side = 1, line = 3, outer = TRUE)
      mtext(annual_ylab, side = 2, line = 3.5, outer = TRUE)
    }
  }
  
  invisible()
}

RCM_get_likelihoods <- function(x, LWT, f_name, s_name) {
  if (inherits(x$nll_fleet, "array")) {
    nll_fleet <- apply(x$nll_fleet, 2:3, sum) %>% t()
  } else {
    nll_fleet <- x$nll_fleet %>% t()
  }
  nll_fleet[is.na(nll_fleet)] <- 0
  if (missing(f_name)) f_name <- paste("Fleet", 1:ncol(nll_fleet))
  
  nll_fleet <- cbind(nll_fleet, rowSums(nll_fleet))
  nll_fleet <- rbind(nll_fleet, colSums(nll_fleet))
  colnames(nll_fleet) <- c(f_name, "Sum")
  rownames(nll_fleet) <- c("Catch", "Equilibrium Catch", "CAA", "CAL", "Mean Size", "Sum")
  
  lwt_fleet <- rbind(LWT$Chist, LWT$C_eq, LWT$CAA, LWT$CAL, LWT$MS) %>% 
    structure(dimnames = list(rownames(nll_fleet)[1:5], f_name))
  
  if (inherits(x$nll_index, "array")) {
    nll_index <- apply(x$nll_index, 2:3, sum) %>% t()
  } else {
    nll_index <- x$nll_index %>% t()
  }
  nll_index[is.na(nll_index)] <- 0
  if (missing(s_name)) s_name <- paste("Index", 1:ncol(nll_index))
  
  nll_index <- cbind(nll_index, rowSums(nll_index))
  nll_index <- rbind(nll_index, colSums(nll_index))
  colnames(nll_index) <- c(s_name, "Sum")
  rownames(nll_index) <- c("Index", "IAA", "IAL", "Sum")
  
  lwt_index <- rbind(LWT$Index, LWT$IAA, LWT$IAL) %>% 
    structure(dimnames = list(rownames(nll_index)[1:3], s_name))
  
  tot <- c(
    x$nll, 
    x$nll_log_rec_dev, 
    nll_fleet["Sum", "Sum"], 
    nll_index["Sum", "Sum"], 
    x$penalty, 
    x$prior
  ) %>% 
    matrix(ncol = 1) %>%
    structure(dimnames = list(c("Total", "Recruitment Deviations", "Fleets", "Indices", "Penalty (High F)", "Priors"),
                              "Negative log-likelihood"))
  
  res <- list(tot = tot, 
              nll_fleet = nll_fleet, lwt_fleet = lwt_fleet,
              nll_index = nll_index, lwt_index = lwt_index) %>% 
    lapply(round, digits = 2) %>%
    lapply(as.data.frame)
  return(res)
}

