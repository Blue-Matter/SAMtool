
# Convert a data object to RCMdata, keeping each fleet separate

# data arrays are Year x Fleet x Class; RCMdata uses Year x Class x Fleet
.CompData2RCMArray <- function(compdata) {
  if (is.null(compdata) || !length(compdata@Value)) return(NULL)
  aperm(compdata@Value, c(1, 3, 2))
}

.data2RCMdata <- function(data, condition = "catch") {
  if (!inherits(data, "data")) cli::cli_abort("{.arg data} must be a {.cls data} object.")

  RCMdata <- methods::new("RCMdata")
  Land <- data@Landings
  Disc <- data@Discards

  if (any(condition == "effort")) {
    if (is.null(Value(Effort(data)))) {
      cli::cli_abort("RCM is conditioned on effort, but no Effort values found in {.cls data} object")
    }
    RCMdata@Ehist <- Effort(data) %>% Value() %>% as.matrix()
  }
  
  # Currently ignoring discards for now
  if (length(Land@Value)) {
    RCMdata@Chist <- Value(Land)
    if (length(Land@CV)) RCMdata@C_sd <- MSEtool::sdconv(1, Land@CV)
  } else if (any(grepl("catch", condition))) {
    cli::cli_abort("RCM is conditioned on catch, but no Landings values found in {.cls data} object")
  }

  idx_objs <- Filter(function(x) length(x@Value) > 0, list(CPUE = data@CPUE, Survey = data@Survey))
  no_cv <- names(idx_objs)[vapply(idx_objs, function(x) !length(x@CV) || all(is.na(x@CV)), logical(1))]
  if (length(no_cv)) cli::cli_abort("Index CVs are required in {.code data@{no_cv}@CV}.")
  if (length(idx_objs)) {
    RCMdata@Index <- do.call(cbind, lapply(idx_objs, function(x) as.matrix(x@Value)))
    RCMdata@I_sd <- do.call(cbind, lapply(idx_objs, function(x) MSEtool::sdconv(1, x@CV) %>% array(dim(as.matrix(x@Value)))))
    RCMdata@I_units <- do.call(c, lapply(idx_objs, function(x) {
      units <- x@Units
      if (!length(units)) units <- rep("Biomass", ncol(as.matrix(x@Value)))
      ifelse(units == "Number", 0L, 1L)
    }))
    RCMdata@I_delta <- do.call(c, lapply(idx_objs, slot, "Timing"))
  }

  CAA <- .CompData2RCMArray(data@LandingsAtAge)
  if (!is.null(CAA)) {
    RCMdata@CAA <- CAA
    RCMdata@CAA_ESS <- apply(CAA, c(1, 3), sum, na.rm = TRUE)
  }

  CAL <- .CompData2RCMArray(data@LandingsAtSize)
  if (!is.null(CAL)) {
    RCMdata@CAL <- CAL
    RCMdata@CAL_ESS <- apply(CAL, c(1, 3), sum, na.rm = TRUE)
  } 
  # Specified in RCMcontrol
    #cls <- data@LandingsAtSize@Classes
    #if (is.list(cls)) cls <- cls[[1]]
    #RCMdata@length_bin <- cls
  #}
  
  IAA <- .CompData2RCMArray(data@SurveyAtAge)
  if (!is.null(IAA)) {
    RCMdata@IAA <- IAA
    RCMdata@IAA_ESS <- apply(IAA, c(1, 3), sum, na.rm = TRUE)
  }
  
  IAL <- .CompData2RCMArray(data@SurveyAtSize)
  if (!is.null(IAL)) {
    RCMdata@IAL <- IAL
    RCMdata@IAL_ESS <- apply(IAL, c(1, 3), sum, na.rm = TRUE)
  }

  return(RCMdata)
}

# Default names for unnamed catch, effort and index columns
.FillDataNames <- function(data, fleet_names) {
  for (sl in c("Landings", "Discards", "Effort")) {
    obj <- methods::slot(data, sl)
    if (length(obj@Value) && !length(obj@Name)) {
      obj@Name <- fleet_names[seq_len(ncol(as.matrix(obj@Value)))]
      methods::slot(data, sl) <- obj
    }
  }
  for (sl in c("CPUE", "Survey")) {
    obj <- methods::slot(data, sl)
    if (length(obj@Value) && !length(obj@Name)) {
      obj@Name <- paste0(sl, seq_len(ncol(as.matrix(obj@Value))))
      methods::slot(data, sl) <- obj
    }
  }
  data
}
