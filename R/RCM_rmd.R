

rmd_fit_comps <- function(year, obs, fit, type = c("bubble_data", "annual", "bubble_residuals", "mean", "heat_residuals"), 
                          ages = "NULL", CAL_bins = "NULL", N = "NULL", fig.cap,
                          bubble_adj = "1.5") {
  type <- match.arg(type)
  arg <- paste0("\"", type, "\", CAL_bins = ", CAL_bins, ", ages = ", ages)
  c(paste0("```{r, fig.cap = \"", fig.cap, "\"}"),
    paste0("ind_valid <- rowSums(", obs, ", na.rm = TRUE) > 0"),
    paste0("if (any(ind_valid)) plot_composition(", year, "[ind_valid], ", obs, "[ind_valid, , drop = FALSE], ", fit, "[ind_valid, , drop = FALSE], plot_type = ", arg, ", N = ", N, "[ind_valid], bubble_adj = ", bubble_adj, ")"),
    "```\n")
}

rmd_RCM_fleet_output <- function(ff, f_name, compare_only = FALSE) {
  
  if (compare_only) {
    rmd_fsel <- c(
      "```{r, fig.cap = \"Terminal year length selectivity.\"}",
      paste0("plot_RCM_fsel_terminal(x, f = ", ff, ", name = f_name[", ff, "], scenario = scenario)"),
      "```",
      "",
      "```{r, fig.cap = \"Terminal year selectivity at age.\"}",
      paste0("plot_RCM_fsel_terminal(x, f = ", ff, ", name = f_name[", ff, "], type = \"age\", Age = Age, scenario = scenario)"),
      "```"
    )
  } else {
    rmd_fsel <- c(
      "```{r, fig.cap = \"Length selectivity.\"}",
      paste0("plot_RCM_fsel_block(x, f = ", ff, ", name = f_name[", ff, "], Year = Year)"),
      "```",
      "",
      "```{r, fig.cap = \"Age-based selectivity.\"}",
      paste0("plot_RCM_fsel_block(x, f = ", ff, ", name = f_name[", ff, "], type = \"age\", Year = Year, Age = Age)"),
      "```"
    )
  }
  
  ans <- c(
    paste("###", f_name[ff]),
    "",
    rmd_fsel,
    "",
    "```{r, fig.cap = \"Fishing Mortality.\"}",
    paste0("plot_RCM_F(x, f = ", ff, ", name = f_name[", ff, "], Year = Year, scenario = scenario)"),
    "```",
    "",
    "```{r, fig.cap = \"Observed (black) and predicted (red) catch.\"}",
    paste0("plot_RCM_Catch(x, f = ", ff, ", name = f_name[", ff, "], Year = Year, scenario = scenario)"),
    "```",
    "",
    "```{r, fig.cap = \"Observed (black) and predicted (red) mean age (derived from age composition).\"}",
    paste0("plot_RCM_MA(x, f = ", ff, ", name = f_name[", ff, "], Year = Year, Age = Age, scenario = scenario)"),
    "```",
    "",
    "```{r, fig.cap = \"Observed (black) and predicted (red) mean lengths.\"}",
    paste0("plot_RCM_ML(x, f = ", ff, ", name = f_name[", ff, "], Year = Year, scenario = scenario)"),
    "```",
    "",
    "```{r, fig.cap = \"Observed (black) and predicted (red) mean weights.\"}",
    paste0("plot_RCM_MW(x, f = ", ff, ", name = f_name[", ff, "], Year = Year, scenario = scenario)"),
    "```",
    ""
  )
  
  # Add age/length compositions
  if (!compare_only) {
    ans <- c(
      ans,
      "```{r, fig.cap = \"Observed (black) and predicted (red) age composition.\"}",
      paste0("plot_RCM_agecomp(x, f = ", ff, ", Year = Year, Age = Age)"),
      "```",
      "",
      "```{r, fig.cap = \"Observed (black) and predicted (red) length composition.\"}",
      paste0("plot_RCM_lencomp(x, f = ", ff, ", Year = Year)"),
      "```",
      ""
    )
  }
  return(ans)
}

rmd_RCM_index_output <- function(s, s_name, compare_only = FALSE) {
  ans <- c(
    paste("###", s_name[s]),
    "",
    "```{r, fig.cap = \"Length selectivity.\"}",
    paste0("plot_RCM_isel(x, s = ", s, ", name = s_name[", s, "], scenario = scenario)"),
    "```",
    "",
    "```{r, fig.cap = \"Age-based selectivity in last historical year.\"}",
    paste0("plot_RCM_isel(x, s = ", s, ", name = s_name[", s, "], type = \"age\", Age = Age, scenario = scenario)"),
    "```",
    "",
    "```{r, fig.cap = \"Observed (black) and predicted (red) index.\"}",
    paste0("plot_RCM_index(x, s = ", s, ", name = s_name[", s, "], Year = Year, scenario = scenario)"),
    "```",
    "",
    "```{r, fig.cap = \"Observed (black) and predicted (red) mean age (derived from age composition).\"}",
    paste0("plot_RCM_MA(x, s = ", s, ", name = s_name[", s, "], Year = Year, Age = Age, scenario = scenario)"),
    "```",
    "",
    "```{r, fig.cap = \"Observed (black) and predicted (red) mean lengths (derived from length composition).\"}",
    paste0("plot_RCM_ML(x, s = ", s, ", name = s_name[", s, "], Year = Year, scenario = scenario)"),
    "```",
    ""
  )
  
  # Add age/length composition
  if (!compare_only) {
    ans <- c(
      ans,
      "```{r, fig.cap = \"Observed (black) and predicted (red) age composition.\"}",
      paste0("plot_RCM_agecomp(x, s = ", s, ", Year = Year, Age = Age)"),
      "```",
      "",
      "```{r, fig.cap = \"Observed (black) and predicted (red) length composition.\"}",
      paste0("plot_RCM_lencomp(x, s = ", s, ", Year = Year)"),
      "```",
      ""
    )
  }
  return(ans)
}

rmd_RCM_individual_fsel_block <- function(f, f_name) {
  ans <- c(
    paste0("```{r, fig.cap = \"Length selectivity of ", f_name[f], ".\"}"),
    paste0("plot_RCMfit_fsel_block(x@mean_fit, f = ", f, ", type = \"length\", name = f_name[", f, "], Year = Year)"),
    "```",
    "",
    paste0("```{r, fig.cap = \"Selectivity at age of ", f_name[f], ".\"}"),
    paste0("plot_RCMfit_fsel_block(x@mean_fit, f = ", f, ", type = \"age\", name = f_name[", f, "], Year = Year, Age = Age)"),
    "```",
    ""
  )
  return(ans)
}

rmd_RCM_individual_index <- function(s, s_name, resid = FALSE) {
  if (resid) {
    ans <- c(
      paste0("```{r, fig.cap = \"Residuals for ", s_name[s], ".\"}"),
      paste0("plot_RCMfit_index(x@mean_fit, s = ", s, ", resid = TRUE, Year = Year)"),
      "```",
      ""
    )
  } else {
    ans <- c(
      paste0("```{r, fig.cap = \"Observed (black) and predicted (red) index for ", s_name[s], ".\"}"),
      paste0("plot_RCMfit_index(x@mean_fit, s = ", s, ", resid = FALSE, Year = Year)"),
      "```",
      ""
    )
  }
  return(ans)
}

rmd_RCM_individual_CAA <- function(f, f_name) {
  ans <- c(
    paste0("```{r, fig.cap=\"Observed (black) and predicted (red) age composition from ", f_name[f], ".\"}"),
    paste0("plot_RCMfit_agecomp(x@mean_fit, f = ", f, ", Year = Year, Age = Age, plot_type = \"annual\")"),
    "```",
    "",
    paste0("```{r, fig.cap=\"Multinomial Pearson residuals (colored tiles) from ", f_name[f], ".\"}"),
    paste0("plot_RCMfit_agecomp(x@mean_fit, f = ", f, ", Year = Year, Age = Age, plot_type = \"heat_residuals\")"),
    "```",
    "",
    paste0("```{r, fig.cap=\"Observed (black) and predicted (red) mean age derived from age composition of ", f_name[f], ".\"}"),
    paste0("plot_RCMfit_agecomp(x@mean_fit, f = ", f, ", Year = Year, Age = Age, plot_type = \"mean\")"),
    "```",
    ""
  )
  return(ans)
}

rmd_RCM_individual_CAL <- function(f, f_name) {
  ans <- c(
    paste0("```{r, fig.cap=\"Observed (black) and predicted (red) length composition from ", f_name[f], ".\"}"),
    paste0("plot_RCMfit_lencomp(x@mean_fit, f = ", f, ", Year = Year, plot_type = \"annual\")"),
    "```",
    "",
    paste0("```{r, fig.cap=\"Multinomial Pearson residuals (colored tiles) from ", f_name[f], ".\"}"),
    paste0("plot_RCMfit_lencomp(x@mean_fit, f = ", f, ", Year = Year, plot_type = \"heat_residuals\")"),
    "```",
    "",
    paste0("```{r, fig.cap=\"Observed (black) and predicted (red) mean length derived from length composition of ", f_name[f], ".\"}"),
    paste0("plot_RCMfit_lencomp(x@mean_fit, f = ", f, ", Year = Year, plot_type = \"mean\")"),
    "```",
    ""
  )
  return(ans)
}

rmd_RCM_individual_MS <- function(f, f_name) {
  ans <- c(
    paste0("```{r, fig.cap=\"Observed (black) and predicted (red) mean size from ", f_name[f], ".\"}"),
    paste0("plot_RCMfit_MS(x@mean_fit, f = ", f, ", name = f_name[", f, "], Year = Year)"),
    "```",
    ""
  )
  return(ans)
}

rmd_RCM_individual_IAA <- function(s, s_name) {
  ans <- c(
    paste0("```{r, fig.cap=\"Observed (black) and predicted (red) age composition from ", s_name[s], ".\"}"),
    paste0("plot_RCMfit_agecomp(x@mean_fit, s = ", s, ", Year = Year, Age = Age, plot_type = \"annual\")"),
    "```",
    "",
    paste0("```{r, fig.cap=\"Multinomial Pearson residuals (colored tiles) from ", s_name[s], ".\"}"),
    paste0("plot_RCMfit_agecomp(x@mean_fit, s = ", s, ", Year = Year, Age = Age, plot_type = \"heat_residuals\")"),
    "```",
    "",
    paste0("```{r, fig.cap=\"Observed (black) and predicted (red) mean age derived from age composition of ", s_name[s], ".\"}"),
    paste0("plot_RCMfit_agecomp(x@mean_fit, s = ", s, ", Year = Year, Age = Age, plot_type = \"mean\")"),
    "```",
    ""
  )
  return(ans)
}

rmd_RCM_individual_IAL <- function(s, s_name) {
  ans <- c(
    paste0("```{r, fig.cap=\"Observed (black) and predicted (red) length composition from ", s_name[s], ".\"}"),
    paste0("plot_RCMfit_lencomp(x@mean_fit, s = ", s, ", Year = Year, plot_type = \"annual\")"),
    "```",
    "",
    paste0("```{r, fig.cap=\"Multinomial Pearson residuals (colored tiles) from ", s_name[s], ".\"}"),
    paste0("plot_RCMfit_lencomp(x@mean_fit, s = ", s, ", Year = Year, plot_type = \"heat_residuals\")"),
    "```",
    "",
    paste0("```{r, fig.cap=\"Observed (black) and predicted (red) mean length derived from length composition of ", s_name[s], ".\"}"),
    paste0("plot_RCMfit_lencomp(x@mean_fit, s = ", s, ", Year = Year, plot_type = \"mean\")"),
    "```",
    ""
  )
  return(ans)
}

rmd_RCM_compare_likelihood <- function(scenario_name) {
  ans <- c(
    "### Fleet likelihoods {.tabset}",
    "",
    sapply(scenario_name, rmd_RCM_compare_likelihood_scenarios, slot = "nll_fleet"),
    "",
    "### Fleet weights {.tabset}",
    "",
    sapply(scenario_name, rmd_RCM_compare_likelihood_scenarios, slot = "lwt_fleet"),
    "",
    "### Survey likelihoods {.tabset}",
    "",
    sapply(scenario_name, rmd_RCM_compare_likelihood_scenarios, slot = "nll_index"),
    "",
    "### Survey weights {.tabset}",
    "",
    sapply(scenario_name, rmd_RCM_compare_likelihood_scenarios, slot = "lwt_index"),
    ""
  )
  return(ans)
}

rmd_RCM_compare_likelihood_scenarios <- function(i, slot) {
  ans <- c(
    paste0("#### ", i),
    "",
    "```{r, results=\"asis\"}",
    paste0("nll_list[[\"", i, "\"]][[\"", slot, "\"]]"),
    "```",
    ""
  )
  return(ans)
}

rmd_RCM_retrospective <- function(render_args) {
  if (render_args$output_format == "html_document") {
    x <- "summary(retro) %>% as.data.frame()"
  } else {
    x <- "summary(retro) %>% as.data.frame() %>% knitr::kable(format = \"markdown\")"
  }
  
  c("### Retrospective\n",
    "```{r}",
    x,
    "plot(retro)",
    "```\n")
}

rmd_RCM_Hist_compare <- function() {
  c("### RCM-OM comparison {.tabset}\n",
    "#### OM historical period\n\n",
    "```{r, fig.cap = \"Apical F from the operating model.\"}",
    "Hist_F <- apply(Hist@AtAge$F.Mortality, c(1, 3), max, na.rm = TRUE)",
    "matplot(Year, t(Hist_F), type = \"l\", col = scenario$col, lty = scenario$lty, lwd = scenario$lwd, xlab = \"Year\", ylab = \"OM Apical F\", ylim = c(0, 1.1 * max(Hist_F)))",
    "abline(h = 0, col = \"grey\")",
    "if (!is.null(scenario$names)) legend(\"topleft\", scenario$names, col = scenario$col_legend, lty = scenario$lty, lwd = scenario$lwd)",
    "```\n",
    "",
    "```{r, fig.cap = \"Spawning biomass (SSB) from the operating model.\"}",
    "Hist_SSB <- apply(Hist@TSdata$SBiomass, 1:2, sum)",
    "matplot(Year, t(Hist_SSB), type = \"l\", col = scenario$col, lty = scenario$lty, lwd = scenario$lwd, xlab = \"Year\", ylab = \"OM SSB\", ylim = c(0, 1.1 * max(Hist_SSB)))",
    "abline(h = 0, col = \"grey\")",
    "if (!is.null(scenario$names)) legend(\"topleft\", scenario$names, col = scenario$col_legend, lty = scenario$lty, lwd = scenario$lwd)",
    "```\n",
    "",
    "```{r, fig.cap = \"Spawning biomass (SSB) relative to MSY from the operating model.\"}",
    "matplot(Year, t(Hist_SSB/Hist@Ref$ReferencePoints$SSBMSY), col = scenario$col, lty = scenario$lty, lwd = scenario$lwd, type = \"l\", xlab = \"Year\", ylab = expression(OM~~SSB/SSB[MSY]), ylim = c(0, 1.1 * max(Hist_SSB/Hist@Ref$ReferencePoints$SSBMSY)))",
    "abline(h = c(0, MSY_ref), col = \"grey\")",
    "if (!is.null(scenario$names)) legend(\"topleft\", scenario$names, col = scenario$col_legend, lty = scenario$lty, lwd = scenario$lwd)",
    "```\n",
    "",
    "```{r, fig.cap = \"Spawning biomass (SSB) relative to MSY in the most recent decade.\"}",
    "if (length(Year) > 10) {",
    "  Yr_ind <- Year > max(Year) - 10",
    "  matplot(Year[Yr_ind], t(Hist_SSB[, Yr_ind, drop = FALSE]/Hist@Ref$ReferencePoints$SSBMSY), type = \"l\", col = scenario$col, lty = scenario$lty, lwd = scenario$lwd, xlab = \"Year\", ylab = expression(OM~~SSB/SSB[MSY]), ylim = c(0, 1.1 * max(Hist_SSB[, Yr_ind, drop = FALSE]/Hist@Ref$ReferencePoints$SSBMSY)))",
    "  abline(h = c(0, MSY_ref), col = \"grey\")",
    "  if (!is.null(scenario$names)) legend(\"topleft\", scenario$names, col = scenario$col_legend, lty = scenario$lty, lwd = scenario$lwd)",
    "}",
    "```\n",
    "",
    "```{r, fig.cap = \"Spawning depletion from the operating model.\"}",
    "matplot(Year, t(Hist_SSB/Hist@Ref$ReferencePoints$SSB0), type = \"l\", col = scenario$col, lty = scenario$lty, lwd = scenario$lwd, xlab = \"Year\", ylab = expression(OM~~SSB/SSB[0]), ylim = c(0, 1.1 * max(Hist_SSB/Hist@Ref$ReferencePoints$SSB0)))",
    "abline(h = 0, col = \"grey\")",
    "if (!is.null(scenario$names)) legend(\"topleft\", scenario$names, col = scenario$col_legend, lty = scenario$lty, lwd = scenario$lwd)",
    "```\n",
    "",
    "```{r, fig.cap = \"Recruitment (age-0) from the operating model.\"}",
    "Hist_R <- Hist@AtAge$Number[, 1, , ] %>% apply(c(1, 2), sum)",
    "matplot(Year, t(Hist_R), type = \"l\", col = scenario$col, lty = scenario$lty, lwd = scenario$lwd, xlab = \"Year\", ylab = \"OM Recruitment\", ylim = c(0, 1.1 * max(Hist_R)))",
    "abline(h = 0, col = \"grey\")",
    "if (!is.null(scenario$names)) legend(\"topleft\", scenario$names, col = scenario$col_legend, lty = scenario$lty, lwd = scenario$lwd)",
    "```\n",
    "",
    "```{r, fig.cap = \"Catch (total removals, including discards) from the operating model.\"}",
    "Hist_C <- apply(Hist@TSdata$Removals, 1:2, sum)",
    "matplot(Year, t(Hist_C), type = \"l\", col = scenario$col, lty = scenario$lty, lwd = scenario$lwd, xlab = \"Year\", ylab = \"OM Catch\", ylim = c(0, 1.1 * max(Hist_C)))",
    "abline(h = 0, col = \"grey\")",
    "if (!is.null(scenario$names)) legend(\"topleft\", scenario$names, col = scenario$col_legend, lty = scenario$lty, lwd = scenario$lwd)",
    "```\n",
    "",
    "#### Comparison\n\n",
    "```{r, fig.cap = \"Apical F comparison between the OM and RCM.\"}",
    "matplot(Year, t(Hist_F), type = \"o\", pch = 16, col = \"red\", xlab = \"Year\", ylab = \"Apical F\", ylim = c(0, 1.1 * max(c(Hist_F, OM@cpars$Find))))",
    "matlines(Year, t(OM@cpars$Find), col = \"black\")",
    "abline(h = 0, col = \"grey\")",
    "legend(\"topleft\", c(\"RCM\", \"OM\"), col = c(\"black\", \"red\"), pch = c(NA_integer_, 16), lwd = c(1, 1), bty = \"n\")",
    "```\n",
    "",
    "```{r, fig.cap = \"Difference in apical F between the OM and RCM. Positive values indicate higher F in the OM.\"}",
    "matplot(Year, t(Hist_F - OM@cpars$Find), type = \"n\", xlab = \"Year\", ylab = \"Difference in apical F\")",
    "abline(h = 0, col = \"grey\")",
    "matlines(Year, t(Hist_F - OM@cpars$Find), col = \"black\")",
    "```\n",
    "",
    "```{r, fig.cap = \"SSB comparison between the OM and RCM.\"}",
    "matplot(Year, t(Hist_SSB), type = \"o\", col = \"red\", pch = 16, xlab = \"Year\", ylab = \"SSB\",",
    "        ylim = c(0, 1.1 * max(c(Hist_SSB, x@SSB[sims, 1:OM@nyears]))))",
    "matlines(Year, t(x@SSB[sims, 1:OM@nyears, drop = FALSE]), col = \"black\")",
    "abline(h = 0, col = \"grey\")",
    "legend(\"topleft\", c(\"RCM\", \"OM\"), col = c(\"black\", \"red\"), pch = c(NA_integer_, 16), lwd = c(1, 1), bty = \"n\")",
    "```\n",
    "",
    "```{r, fig.cap = \"Difference in spawning biomass (SSB), relative to SSB0, between the OM and RCM, calculated as $(SSB^{OM}_y - SSB^{RCM}_y)/SSB^{OM}_0$. Positive values indicate higher SSB in the OM.\"}",
    "matplot(Year, t((Hist_SSB - x@SSB[sims, 1:OM@nyears, drop = FALSE])/Hist@Ref$ReferencePoints$SSB0), type = \"n\", xlab = \"Year\", ylab = \"Difference in relative SSB\")",
    "abline(h = 0, col = \"grey\")",
    "matlines(Year, t((Hist_SSB - x@SSB[sims, 1:OM@nyears, drop = FALSE])/Hist@Ref$ReferencePoints$SSB0), col = \"black\")",
    "```\n",
    "",
    "```{r, fig.cap = \"Recruitment comparison between the OM and RCM.\"}",
    "matplot(Year, t(Hist_R), type = \"o\", col = \"red\", pch = 16, xlab = \"Year\", ylab = \"Recruitment\",",
    "        ylim = c(0, 1.1 * max(c(Hist_R, x@NAA[sims, 1:OM@nyears, 1]))))",
    "matlines(Year, t(x@NAA[, 1:OM@nyears, 1][sims, , drop = FALSE]), col = \"black\")",
    "abline(h = 0, col = \"grey\")",
    "legend(\"topleft\", c(\"RCM\", \"OM\"), col = c(\"black\", \"red\"), pch = c(NA_integer_, 16), lwd = c(1, 1), bty = \"n\")",
    "```\n",
    "",
    "```{r, fig.cap = \"Difference in recruitment (relative to R0) between the OM and RCM, calculated as $(R^{OM}_y - R^{RCM}_y)/R^{OM}_0$. Positive values indicate higher recruitment in the OM.\"}",
    "matplot(Year, t(Hist_R/OM@cpars$R0 - x@NAA[, 1:OM@nyears, 1][sims, , drop = FALSE]/OM@cpars$R0), type = \"n\", xlab = \"Year\", ylab = \"Difference in relative recruitment\")",
    "abline(h = 0, col = \"grey\")",
    "matlines(Year, t(Hist_R/OM@cpars$R0 - x@NAA[, 1:OM@nyears, 1][sims, , drop = FALSE]/OM@cpars$R0),",
    "         col = \"black\")",
    "```\n",
    "",
    "```{r, fig.cap = \"Comparison of total removals between the OM and RCM.\"}",
    "RCM_C <- sapply(x@Misc, function(xx) rowSums(xx$Cpred)) %>% t()",
    "if (nrow(RCM_C) == 1) RCM_C <- replicate(x@OM@nsim, as.numeric(RCM_C)) %>% t()",
    "matplot(Year, t(Hist_C), type = \"o\", col = \"red\", pch = 16, xlab = \"Year\", ylab = \"Total removals\",",
    "        ylim = c(0, 1.1 * max(Hist_C, RCMdata@Chist)))",
    "matlines(Year, t(RCM_C[sims, , drop = FALSE]), col = \"black\")",
    "abline(h = 0, col = \"grey\")",
    "legend(\"topleft\", c(\"RCM\", \"OM\"), col = c(\"black\", \"red\"), pch = c(NA_integer_, 16), lwd = c(1, 1), bty = \"n\")",
    "```\n",
    "",
    "```{r, fig.cap = \"Difference in removals (relative to RCM predicted), calculated as $C^{OM}_y/C^{RCM}_y - 1$. Positive values indicate higher removals in the OM.\"}",
    "Catch_difference <- t(Hist_C/RCM_C[sims, , drop = FALSE]) - 1",
    "Catch_difference[is.infinite(Catch_difference)] <- 0",
    "matplot(Year, Catch_difference, type = \"n\", xlab = \"Year\", ylab = \"Difference in relative removals\")",
    "abline(h = 0, col = \"grey\")",
    "matlines(Year, Catch_difference, col = \"black\")",
    "```\n")
}

rmd_RCM_likelihood_gradients <- function(f_name, s_name, do_index) {
  header <- c("```{r}",
              "obj <- x@mean_fit@obj",
              "new_dat <- structure(obj$env$data, check.passed = NULL)",
              "new_dat$nll_gr <- 1L",
              "new_par <- as.list(SD, \"Estimate\") %>% structure(what = NULL)",
              "",
              "obj2 <- MakeADFun(data = new_dat, parameters = new_par, map = obj$env$map, random = obj$env$random, ADreport = TRUE,",
              "                  DLL = obj$env$DLL, silent = obj$env$silent)",
              "gr <- obj2$gr() %>% structure(dimnames = list(rownames = names(obj2$fn()), colnames = names(SD$par.fixed)))",
              "par_names <- data.frame(par_type = colnames(gr), par = make_unique_names(names(SD$par.fixed)))",
              "```\n\n")
  
  if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("reshape2", quietly = TRUE)) {
    body <- c("#### NULL \n\nInstall the ggplot2 and reshape2 packages to plot gradients.\n\n")
  } else {
    
    fleet_lapply_fn <- function(ff) {
      c(paste("####", f_name[ff], "\n"),
        "```{r, fig.cap = \"Likelihood gradients (annual values by data type in columns) with respect to model parameters (rows).\"}",
        paste0("gr_plot <- dplyr::filter(gr_fleet, Fleet == \"", f_name[ff], "\")"),
        "if (nrow(gr_plot)) {",
        "  ggplot2::ggplot(gr_plot, ggplot2::aes(Year, Gradient, group = par, colour = par)) + ggplot2::facet_grid(par_type ~ data_type, scales = \"free_y\") +",
        paste0("  ggplot2::geom_hline(yintercept = 0, linetype = 3) + ggplot2::geom_line() + ggplot2::theme_bw() + ggplot2::theme(legend.position = \"none\") + ggplot2::ggtitle(\"", f_name[ff], "\")"),
        "}",
        "```\n\n")
    }
    index_lapply_fn <- function(sur) {
      c(paste("####", s_name[sur], "\n"),
        "```{r, fig.cap = \"Likelihood gradients (annual values by data type in columns) with respect to model parameters (rows).\"}",
        paste0("gr_plot <- dplyr::filter(gr_index, Index == \"", s_name[sur], "\")"),
        "if (nrow(gr_plot)) {",
        "  ggplot2::ggplot(gr_plot, ggplot2::aes(Year, Gradient, group = par, colour = par)) + ggplot2::facet_grid(par_type ~ data_type, scales = \"free_y\") +",
        paste0("  ggplot2::geom_hline(yintercept = 0, linetype = 3) + ggplot2::geom_line() + ggplot2::theme_bw() + ggplot2::theme(legend.position = \"none\") + ggplot2::ggtitle(\"", s_name[sur], "\")"),
        "}",
        "```\n\n")
    }
    
    f_plots <- lapply(1:length(f_name), fleet_lapply_fn) %>% unlist()
    if (do_index) {
      s_plots <- lapply(1:length(s_name), index_lapply_fn) %>% unlist()
    } else {
      s_plots <- NULL
    }
    body <- c("```{r}",
              "gr_fleet <- gr[rownames(gr) == \"nll_fleet\", ] %>% array(dim = dim(report$nll_fleet) %>% c(length(SD$par.fixed))) %>%",
              "  structure(dimnames = list(Year = Year, Fleet = f_name, data_type = c(\"Catch\", \"Equilibrium Catch\", \"CAA\", \"CAL\", \"Mean size\"),",
              "                            par = par_names$par)) %>%", 
              "  reshape2::melt(value.name = \"Gradient\") %>% dplyr::left_join(par_names, by = \"par\") %>%",
              "  dplyr::group_by(data_type) %>% dplyr::filter(any(Gradient != 0))",
              "",
              "gr_index <- gr[rownames(gr) == \"nll_index\", ] %>% array(dim = dim(report$nll_index) %>% c(length(SD$par.fixed))) %>%",
              "  structure(dimnames = list(Year = Year, Index = s_name, data_type = c(\"Index\", \"CAA\", \"CAL\"),",
              "                            par = par_names$par)) %>%", 
              "  reshape2::melt(value.name = \"Gradient\") %>% dplyr::left_join(par_names, by = \"par\") %>%",
              "  dplyr::group_by(data_type) %>% dplyr::filter(any(Gradient != 0))",
              "```\n\n", f_plots, s_plots)
  }
  
  if (requireNamespace("caret", quietly = TRUE)) {
    jac <- c("#### Linear combos\n",
             "",
             "```{r}",
             "gr_combo <- gr[rownames(gr) %in% c(\"nll_fleet\", \"nll_index\"), ] %>% caret::findLinearCombos()",
             "if (is.null(gr_combo$remove)) {",
             "  print(\"Jacobian matrix is of full rank, according to caret::findLinearCombos().\")",
             "} else {",
             "  combo_report <- data.frame(`Parameter Number` = gr_combo$remove, `Parameter Name` = par_names$par[gr_combo$remove])",
             "  print(\"Jacobian matrix is not of full rank, according to caret::findLinearCombos(). Reduce number of model parameters?\")",
             "  print(\"See table below:\")",
             "}",
             "```\n\n",
             "```{r} \nif (!is.null(gr_combo$remove)) combo_report\n```\n\n",
             "Output of caret::findLinearCombos():\n",
             "```{r}\n gr_combo\n```\n\n")
  } else {
    jac <-  c("#### Linear combos\n",
              "",
              "Install the caret package to evaluate if Jacobian matrix is of full rank.\n\n")
  }
  c(header, body, jac)
}

