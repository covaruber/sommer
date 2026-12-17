#### =========== ######
## PREDICT FUNCTION #
#### =========== ######
.mmes_engine_contrast <- function(object, D){
  if(!is.null(object$factorScoreInfo)){
    mappings <- object$factorScoreInfo$mappings
    nFixed <- length(object$b)
    nAugmented <- nrow(object$C)
    out <- Matrix::Matrix(0, nrow(D), nAugmented, sparse=TRUE)
    if(nFixed) out[, seq_len(nFixed)] <- D[, seq_len(nFixed), drop=FALSE]
    for(mapping in mappings){
      publicRanges <- mapping$publicRanges
      if(mapping$augmented){
        factorCount <- ncol(mapping$loading)
        q <- nrow(mapping$loading)
        for(level in seq_len(q)){
          publicColumns <- publicRanges[level,1]:publicRanges[level,2]
          for(component in seq_len(factorCount)){
            augmentedRange <- mapping$augmentedRanges[[component]][1L,]
            columns <- augmentedRange[1L]:augmentedRange[2L]
            out[, columns] <- out[, columns, drop=FALSE] +
              D[, publicColumns, drop=FALSE] * mapping$loading[level, component]
          }
          augmentedRange <- mapping$augmentedRanges[[factorCount + level]][1L,]
          columns <- augmentedRange[1L]:augmentedRange[2L]
          out[, columns] <- out[, columns, drop=FALSE] +
            D[, publicColumns, drop=FALSE] * sqrt(mapping$specific[level])
        }
      }else{
        ranges <- mapping$augmentedRanges[[1L]]
        for(level in seq_len(nrow(publicRanges))){
          publicColumns <- publicRanges[level,1]:publicRanges[level,2]
          augmentedRange <- ranges[level,]
          columns <- augmentedRange[1L]:augmentedRange[2L]
          out[, columns] <- D[, publicColumns, drop=FALSE]
        }
      }
    }
    return(out)
  }
  if(is.null(object$rotation)) return(D)

  term <- object$rotation$term
  U <- object$rotation$vectors
  ranges <- object$partitions[[term]]
  for(j in seq_len(nrow(ranges))){
    rr <- ranges[j,1]:ranges[j,2]
    D[,rr] <- D[,rr,drop=FALSE] %*% U
  }
  D
}


.dt_strip_labels <- function(labels, vars){
  vapply(strsplit(labels, ":", fixed=TRUE), function(parts){
    if(length(parts) == length(vars)){
      for(k in seq_along(parts)){
        if(parts[k] != vars[k] && startsWith(parts[k], vars[k])){
          parts[k] <- substring(parts[k], nchar(vars[k]) + 1L)
        }
      }
    }
    paste(parts, collapse=":")
  }, character(1))
}

.mmes_average_weights <- function(average, factors, data, randomCells){
  if(is.null(average) || identical(average, list())) return(list())
  if(!is.list(average) || is.null(names(average)) || anyNA(names(average)) ||
     any(!nzchar(names(average))) || anyDuplicated(names(average))){
    stop("levels$average must be a named list of factors with unique names.", call.=FALSE)
  }
  unknown <- setdiff(names(average), factors)
  if(length(unknown)){
    stop("levels$average must name fitted factors outside D: ",
         paste(unknown, collapse=", "), call.=FALSE)
  }
  weights <- average
  for(v in names(weights)){
    w <- weights[[v]]
    # Use the same fitted levels in every term, including levels supplied only by Gu.
    lev <- union(levels(factor(data[[v]])), unlist(lapply(randomCells, `[[`, v), use.names=FALSE))
    if(is.null(w)) w <- rep.int(1 / length(lev), length(lev))
    if(!is.numeric(w) || !is.null(dim(w)) || !length(w) || any(!is.finite(w))){
      stop("Weights for ", v, " must be a finite numeric vector.", call.=FALSE)
    }
    if(is.null(names(w))){
      if(length(w) != length(lev)){
        stop("Supply one weight per level of ", v, " or name the weights.", call.=FALSE)
      }
      names(w) <- lev
    }else if(anyDuplicated(names(w)) || !all(names(w) %in% lev)){
      stop("Unknown levels or duplicate names in weights for ", v, ".", call.=FALSE)
    }
    weights[[v]] <- w
    if(abs(sum(w) - 1) > 1e-8){
      message("Note: Weights for ", v, " sum to ", format(sum(w)), ", not 1; they are not rescaled.")
    }
  }
  weights
}

.mmes_prediction_cells <- function(labels, vars, term){
  if(length(vars) == 1L) return(stats::setNames(data.frame(labels, stringsAsFactors=FALSE), vars))
  parts <- strsplit(labels, ":", fixed=TRUE)
  if(any(lengths(parts) != length(vars))){
    stop("Cannot map the fitted levels of '", term, "' to its variables. Supply D as a matrix.",
         call.=FALSE)
  }
  stats::setNames(as.data.frame(do.call(rbind, parts), stringsAsFactors=FALSE), vars)
}

.mmes_cell_labels <- function(cells, vars, sep=":"){
  if(!length(vars)) return(rep.int("", nrow(cells)))
  do.call(paste, c(unname(as.list(cells[vars])), sep=sep))
}

.mmes_cell_weights <- function(cells, rows, include, average, weights, selected){
  matched <- if(include) intersect(names(cells), names(rows)) else character()
  averaged <- setdiff(names(cells), matched)
  rowKeys <- .mmes_cell_labels(rows, matched, "\r")
  groups <- unique(rowKeys)
  index <- match(.mmes_cell_labels(cells, matched, "\r"), groups)
  j <- which(selected & !is.na(index))
  x <- rep(1, length(j))
  for(v in intersect(averaged, names(weights))){
    w <- weights[[v]]
    level <- match(as.character(cells[[v]][j]), names(w))
    x <- x * ifelse(is.na(level), 0, w[level])
  }
  equal <- setdiff(averaged, names(weights))
  if(average && length(equal)){
    if(all(selected)){
      x <- x / prod(vapply(cells[equal], function(v) length(unique(v)), integer(1)))
    }else{
      # Count selected cells separately within each matched and explicitly weighted level.
      strata <- .mmes_cell_labels(cells, setdiff(names(cells), equal), "\r")[j]
      group <- match(strata, unique(strata))
      x <- x / tabulate(group)[group]
    }
  }
  margin <- Matrix::sparseMatrix(i=index[j], j=j, x=x, dims=c(length(groups), nrow(cells)))
  margin[match(rowKeys, groups), , drop=FALSE]
}

.predict_df <- function(object, df){
  if(is.numeric(df) && length(df) == 1L && !is.na(df) && df > 0) return(df)
  if(identical(df, "residual")){
    return(nrow(object$W) - .fixed_rank(object))
  }
  stop("df must be a positive number (Inf for normal-based tests), \"residual\", \"satterthwaite\" or \"kr\".",
       call.=FALSE)
}

.predict_comparisons <- function(pvals, vcov, ids, sed, pairwise, adjust, df, object, D){
  out <- list()
  v <- as.matrix(vcov)
  dv <- diag(v)
  S <- sqrt(pmax(outer(dv, dv, "+") - 2 * v, 0))
  diag(S) <- 0
  dimnames(S) <- list(ids, ids)
  k <- length(ids)
  if(sed){
    out$sed <- S
    ut <- S[upper.tri(S)]
    out$avsed <- if(length(ut)) c(mean=mean(ut), min=min(ut), max=max(ut)) else
      c(mean=NA_real_, min=NA_real_, max=NA_real_)
  }
  if(!isFALSE(pairwise)){
    if(isTRUE(pairwise)){
      if(k > 2000L){
        stop("pairwise=TRUE would produce ", k * (k - 1) / 2, " comparisons; ",
             "compare against a reference level (pairwise=\"<level>\") or use sed=TRUE.",
             call.=FALSE)
      }
      i <- rep(seq_len(k), times=rev(seq_len(k)) - 1L)
      j <- unlist(lapply(seq_len(k), function(a) if(a < k) (a + 1L):k else integer(0)))
    }else if(is.character(pairwise) && length(pairwise) == 1L){
      ref <- match(pairwise, ids)
      if(is.na(ref)) stop("Reference level '", pairwise, "' is not among the predictions.", call.=FALSE)
      i <- setdiff(seq_len(k), ref)
      j <- rep(ref, length(i))
    }else{
      stop("pairwise must be TRUE, FALSE or a single reference level.", call.=FALSE)
    }
    difference <- pvals$predicted.value[i] - pvals$predicted.value[j]
    SED <- S[cbind(i, j)]
    if(is.character(df) && df %in% c("satterthwaite", "kr")){
      # Small-sample df only for contrasts among fixed effects; BLUP contrasts stay normal-based.
      mach <- .mmes_df_machinery(object, second=(df == "kr"))
      nb <- nrow(object$b)
      Dm <- as.matrix(D)
      ddf <- rep(Inf, length(i))
      for(r in seq_along(i)){
        Lfull <- Dm[i[r], ] - Dm[j[r], ]
        if(any(abs(Lfull[-seq_len(nb)]) > 0)) next
        L <- matrix(Lfull[seq_len(nb)], nrow=1)
        if(all(L == 0)) next
        if(df == "kr"){
          ddf[r] <- .kenward_roger(L, as.numeric(object$b), mach)$ddf
          SED[r] <- sqrt(drop(L %*% mach$PhiA %*% t(L)))
        }else{
          ddf[r] <- .satterthwaite_ddf(L, mach)
        }
      }
    }else{
      ddf <- rep(.predict_df(object, df), length(i))
    }
    statistic <- difference / SED
    p <- ifelse(is.finite(ddf), 2 * stats::pt(-abs(statistic), ddf), 2 * stats::pnorm(-abs(statistic)))
    out$pairwise <- data.frame(level1=ids[i], level2=ids[j], difference=difference,
                               SED=SED, statistic=statistic, df=ddf, p.value=p,
                               p.adjusted=stats::p.adjust(p, method=adjust),
                               stringsAsFactors=FALSE)
  }
  out
}

.mmes_prediction_memory <- function(object, predictionRows, fixedOnly, VarU,
                                    sed, pairwise, maxMemoryMB, vcov=TRUE){
  if(!vcov) return(invisible(NULL)) # diagonal solves are batched within maxMemoryMB
  engineColumns <- if(identical(object$engine, "direct"))
    nrow(object$directInference$X) + ncol(object$directInference$X) else nrow(object$C)
  covarianceCopies <- if(fixedOnly || !VarU) 3 else 10
  workspaceMB <- 8e-6 * (3 * engineColumns * predictionRows +
    (covarianceCopies + if(sed || !isFALSE(pairwise)) 4 else 0) * predictionRows^2)
  if(!is.finite(workspaceMB) || workspaceMB > maxMemoryMB){
    stop("Prediction for ", predictionRows, " rows needs approximately ",
         format(round(workspaceMB, 1), scientific=FALSE),
         " MB of dense solve/covariance workspace, exceeding maxMemoryMB=",
         maxMemoryMB, ". Each full covariance alone needs ",
         format(round(8e-6 * predictionRows^2, 1), scientific=FALSE),
         " MB. Request fewer levels or smaller explicit contrast batches",
         if(VarU && !fixedOnly) ", or use VarU=FALSE" else "",
         "; increase maxMemoryMB only if sufficient memory is available. ",
         "PEV=FALSE does not remove the full vcov output.",
         call.=FALSE)
  }
  invisible(NULL)
}

.mmes_observed_predictions <- function(object, classify, Dtable, levels,
                                       VarU, sed, pairwise, maxMemoryMB,
                                       vcov=TRUE){
  if(length(classify) != 1L || is.na(classify) || !nzchar(classify)){
    stop("observed=TRUE requires one categorical fixed-effect classify term in D.",
         call.=FALSE)
  }
  predictionRules <- if(is.null(Dtable)) object$Dtable else Dtable
  requiredColumns <- c("type", "term", "include", "average")
  if(!is.data.frame(predictionRules) ||
     !all(requiredColumns %in% names(predictionRules)) ||
     nrow(predictionRules) != nrow(object$Dtable) ||
     anyDuplicated(predictionRules$term) ||
     !setequal(predictionRules$term, object$Dtable$term)){
    stop("With observed=TRUE, Dtable must contain each fitted term exactly once, ",
         "with type, term, include and average columns; start from object$Dtable.",
         call.=FALSE)
  }
  predictionRules <- predictionRules[match(object$Dtable$term, predictionRules$term), , drop=FALSE]
  if(!identical(as.character(predictionRules$type), as.character(object$Dtable$type)) ||
     !is.logical(predictionRules$include) || !is.logical(predictionRules$average) ||
     anyNA(predictionRules$include) || anyNA(predictionRules$average)){
    stop("Dtable types must match the fitted terms, and include/average must be nonmissing logical flags.",
         call.=FALSE)
  }
  predictionRules$levels <- NULL
  fixedRules <- predictionRules$type == "fixed"
  if(any(predictionRules$include[fixedRules] != object$Dtable$include[fixedRules]) ||
     any(predictionRules$average[fixedRules] != object$Dtable$average[fixedRules])){
    stop("With observed=TRUE, fixed Dtable flags must remain as in object$Dtable: ",
         "all fixed terms use retained-record averages. Only random-term flags may be changed. ",
         "Use explicit estimable contrasts for other fixed-effect rules.", call.=FALSE)
  }
  classifyVariables <- strsplit(classify, ":", fixed=TRUE)[[1L]]
  fixedVariables <- all.vars(stats::delete.response(stats::terms(object$args$fixed)))
  if(anyDuplicated(classifyVariables) ||
     !all(classifyVariables %in% intersect(fixedVariables, names(object$data)))){
    stop("observed=TRUE requires D to name categorical variables in the fitted fixed formula.",
         call.=FALSE)
  }
  classifyData <- object$data[, classifyVariables, drop=FALSE]
  if(!all(vapply(classifyData, function(values) is.factor(values) || is.character(values),
                 logical(1))) || anyNA(classifyData)){
    stop("observed=TRUE requires nonmissing categorical classify variables in the retained fitting data.",
         call.=FALSE)
  }
  if(nrow(classifyData) != nrow(object$W)){
    stop("The retained prediction data do not match the fitted design rows.", call.=FALSE)
  }
  groupCodes <- lapply(classifyData, function(values) match(values, unique(values)))
  groupKeys <- do.call(paste, c(groupCodes, sep="\r"))
  firstRows <- which(!duplicated(groupKeys))
  groupIndices <- match(groupKeys, groupKeys[firstRows])
  predictionLabels <- do.call(paste, c(lapply(classifyData[firstRows, , drop=FALSE],
                                              as.character), sep=":"))
  if(anyDuplicated(predictionLabels)){
    stop("Observed classify labels are ambiguous when joined with ':'. ",
         "Rename the conflicting levels or supply explicit contrasts.", call.=FALSE)
  }
  selectedGroups <- seq_along(firstRows)
  if(length(levels)){
    if(!is.list(levels) || is.null(names(levels)) || anyNA(names(levels)) ||
       anyDuplicated(names(levels)) ||
       !all(names(levels) %in% c(classify, predictionRules$term[!fixedRules]))){
      stop("With observed=TRUE, levels must be a named list for D and/or fitted random terms.",
           call.=FALSE)
    }
  }
  classifyLevels <- levels[[classify]]
  if(!is.null(classifyLevels)){
    if(!is.character(classifyLevels) || !length(classifyLevels) ||
       anyNA(classifyLevels) || anyDuplicated(classifyLevels)){
      stop("With observed=TRUE, classify levels must contain unique observed labels.",
           call.=FALSE)
    }
    selectedGroups <- match(classifyLevels, predictionLabels)
    if(anyNA(selectedGroups)){
      stop("Requested levels were not observed in the retained fitting data: ",
           paste(head(classifyLevels[is.na(selectedGroups)], 5L), collapse=", "),
           ". observed=TRUE does not add unobserved combinations.", call.=FALSE)
    }
  }
  activeRandom <- !fixedRules & (predictionRules$include | predictionRules$average)
  .mmes_prediction_memory(object, length(selectedGroups), !any(activeRandom), VarU, sed,
                          pairwise, maxMemoryMB, vcov)
  selectedRows <- match(groupIndices, selectedGroups)
  usedRows <- which(!is.na(selectedRows))
  groupSizes <- tabulate(groupIndices, nbins=length(firstRows))
  averages <- Matrix::sparseMatrix(i=selectedRows[usedRows], j=usedRows,
    x=1 / groupSizes[groupIndices[usedRows]],
    dims=c(length(selectedGroups), nrow(object$W)))
  fixedColumns <- nrow(object$b)
  fixedContrasts <- averages %*% object$W[, seq_len(fixedColumns), drop=FALSE]
  contrasts <- cbind(fixedContrasts, Matrix::Matrix(0, nrow(fixedContrasts),
    nrow(object$bu) - fixedColumns, sparse=TRUE))
  for(ruleIndex in which(!fixedRules)){
    randomIndex <- match(predictionRules$term[ruleIndex], names(object$partitions))
    ranges <- object$partitions[[randomIndex]]
    randomColumns <- unlist(lapply(seq_len(nrow(ranges)), function(coordinate)
      seq.int(ranges[coordinate, 1L], ranges[coordinate, 2L])), use.names=FALSE)
    selectedColumns <- rep(TRUE, length(randomColumns))
    requestedLevels <- levels[[predictionRules$term[ruleIndex]]]
    if(!is.null(requestedLevels)){
      effects <- object$uList[[randomIndex]]
      effectRows <- rep(rownames(effects), times=ncol(effects))
      effectCoordinates <- rep(colnames(effects), each=nrow(effects))
      effectLabels <- list(rownames(object$bu)[randomColumns], effectRows,
        paste(effectCoordinates, effectRows, sep=":"),
        paste(effectRows, effectCoordinates, sep=":"), effectCoordinates)
      if(!is.character(requestedLevels) || !length(requestedLevels) ||
         anyNA(requestedLevels) || anyDuplicated(requestedLevels)){
        stop("Random-term levels must be unique nonmissing character labels for '",
             predictionRules$term[ruleIndex], "'.", call.=FALSE)
      }
      unknownLevels <- setdiff(requestedLevels, unlist(effectLabels, use.names=FALSE))
      if(length(unknownLevels)){
        stop("Unknown levels for term '", predictionRules$term[ruleIndex], "': ",
             paste(head(unknownLevels, 5L), collapse=", "), call.=FALSE)
      }
      selectedColumns <- Reduce(`|`, lapply(effectLabels, function(labels)
        labels %in% requestedLevels))
    }
    if(!activeRandom[ruleIndex]){
      if(!is.null(requestedLevels)){
        warning("levels given for term '", predictionRules$term[ruleIndex],
                "' are ignored because it is neither included nor averaged.", call.=FALSE)
      }
      next
    }
    termColumns <- randomColumns[selectedColumns]
    if(!length(termColumns)){
      stop("No fitted coefficients selected for random term '",
           predictionRules$term[ruleIndex], "'.", call.=FALSE)
    }
    if(predictionRules$include[ruleIndex]){
      randomDesign <- object$W[, termColumns, drop=FALSE]
      if(predictionRules$average[ruleIndex]){
        if(any(randomDesign@x != 1)){
          stop("include=TRUE with average=TRUE requires an indicator random design for term '",
               predictionRules$term[ruleIndex],
               "'. Use include=TRUE alone for empirical numeric-design averages.",
               call.=FALSE)
        }
        weights <- averages %*% randomDesign
        weights <- as(weights != 0, "dMatrix")
        presentCount <- Matrix::rowSums(weights)
        if(any(presentCount == 0)){
          stop("No selected random levels co-occur with some observed prediction rows for term '",
               predictionRules$term[ruleIndex], "'.", call.=FALSE)
        }
        weights <- Matrix::Diagonal(x=1 / presentCount) %*% weights
      }else{
        weights <- averages %*% randomDesign
      }
      contrasts[, termColumns] <- weights
    }else{
      contrasts[, termColumns] <- 1 / length(termColumns)
    }
  }
  dimnames(contrasts) <- list(predictionLabels[selectedGroups], rownames(object$bu))
  list(D=contrasts, observations=groupSizes[selectedGroups],
       classify=classifyData[firstRows[selectedGroups], , drop=FALSE],
       Dtable=predictionRules, levels=levels,
       randomTerms=predictionRules$term[activeRandom])
}

.laplace_nominal_prediction_design <- function(object, newdata,
                                               includeRandom=TRUE, population=FALSE){
  if(is.null(newdata)){
    return(list(fixed=object$fixedDesign, random=if(includeRandom)
      object$randomDesign else Matrix::Matrix(0,
        nrow=nrow(object$randomDesign), ncol=ncol(object$randomDesign),
        sparse=TRUE), offset=as.numeric(object$offset), n=object$nobs,
      rowNames=rownames(object$category.probabilities)))
  }
  if(!is.data.frame(newdata) || !nrow(newdata)){
    stop("Nominal prediction newdata must be a nonempty data frame.",
      call.=FALSE)
  }
  frame <- stats::model.frame(object$fixedTerms, data=newdata,
    na.action=stats::na.pass, xlev=object$fixedXlevels)
  if(nrow(frame) != nrow(newdata)){
    stop("Nominal prediction formula and newdata must describe the same rows.",
      call.=FALSE)
  }
  basis <- stats::model.matrix(object$fixedTerms, data=frame,
    contrasts.arg=object$contrasts)
  coefficientNames <- unique(
    object$nominalPreparation$nominal$fixed$coefficientMap$coefficient)
  if(!setequal(colnames(basis), coefficientNames)){
    stop("Nominal prediction fixed-effect design differs from the fitted design.",
      call.=FALSE)
  }
  basis <- basis[, coefficientNames, drop=FALSE]
  offset <- stats::model.offset(frame)
  if(is.null(offset)) offset <- rep(0, nrow(frame))
  if(length(offset) != nrow(frame) || any(!is.finite(offset))){
    stop("Nominal prediction offsets must be finite for every new-data row.",
      call.=FALSE)
  }
  fixed <- Matrix::kronecker(
    Matrix::Diagonal(length(object$nominal$predictorLevels)),
    Matrix::Matrix(basis, sparse=TRUE))
  colnames(fixed) <- colnames(object$fixedDesign)
  rowNames <- rownames(newdata)
  if(is.null(rowNames)) rowNames <- as.character(seq_len(nrow(newdata)))
  if(!includeRandom){
    random <- Matrix::Matrix(0, nrow=nrow(fixed),
      ncol=ncol(object$randomDesign), sparse=TRUE)
  }else{
    predictionData <- newdata
    for(variable in names(object$randomFactorLevels)){
      if(!variable %in% names(predictionData)) next
      observedLevels <- unique(as.character(predictionData[[variable]]))
      observedLevels <- observedLevels[!is.na(observedLevels)]
      unseenLevels <- setdiff(observedLevels,
        object$randomFactorLevels[[variable]])
      if(length(unseenLevels)){
        if(population){
          .laplace_population_new_levels(object,variable)
          values <- as.character(predictionData[[variable]])
          values[values %in% unseenLevels] <- object$randomFactorLevels[[variable]][1L]
          predictionData[[variable]] <- values
        }else{
          stop("Conditional nominal prediction encountered unseen random-effect level(s) for '",
            variable, "': ", paste(unseenLevels, collapse=", "),
            ". Use re.form=NA for a zero-random-effect prediction.",
            call.=FALSE)
        }
      }
      predictionData[[variable]] <- factor(predictionData[[variable]],
        levels=object$randomFactorLevels[[variable]])
    }
    stacked <- predictionData[rep(seq_len(nrow(predictionData)),
      length(object$nominal$predictorLevels)), , drop=FALSE]
    stacked$.nominalCategory <- factor(rep(
      object$nominal$predictorLevels, each=nrow(predictionData)),
      levels=object$nominal$predictorLevels)
    responseName <- ".sommer_nominal_prediction_response"
    while(responseName %in% names(stacked)){
      responseName <- paste0(responseName, "_")
    }
    stacked[[responseName]] <- 1
    predictionFormula <- object$fixedFormula
    predictionFormula[[2L]] <- as.name(responseName)
    prepared <- .mmes_prepare_model(predictionFormula,
      object$randomFormula, NULL, stacked, stats::gaussian(),
      object$predictionSettings$naMethodY,
      object$predictionSettings$mmesArgs)
    if(!all(prepared$obsInfo$included) ||
       length(prepared$Z) != length(object$randomBlockColumns)){
      stop("Nominal random-effect prediction could not construct a complete design for every category and row.",
        call.=FALSE)
    }
    blocks <- lapply(seq_along(prepared$Z), function(termIndex){
      block <- prepared$Z[[termIndex]]
      fittedColumns <- object$randomBlockColumns[[termIndex]]
      if(is.null(fittedColumns) || is.null(colnames(block))){
        if(ncol(block) != object$randomDesignBlockWidths[termIndex]){
          stop("Nominal prediction random-effect dimensions differ from the fitted model.",
            call.=FALSE)
        }
        return(block)
      }
      positions <- match(colnames(block), fittedColumns)
      entries <- Matrix::summary(block)
      if(anyNA(positions[entries$j])){
        stop("Nominal prediction encountered a random-effect design column absent from the fitted model.",
          call.=FALSE)
      }
      Matrix::sparseMatrix(i=entries$i,
        j=positions[entries$j], x=entries$x,
        dims=c(nrow(block), length(fittedColumns)),
        dimnames=list(rownames(block), fittedColumns))
    })
    random <- Matrix::Matrix(do.call(cbind, blocks), sparse=TRUE)
  }
  list(fixed=fixed, random=random, offset=rep(offset,
    length(object$nominal$predictorLevels)), n=nrow(newdata),
    rowNames=rowNames)
}

"predict.mmes" <- function(object, Dtable=NULL, D, levels=NULL, sed=FALSE,
                           pairwise=FALSE, adjust="none", df=Inf,
                           PEV=TRUE, VarU=TRUE, observed=FALSE,
                           maxMemoryMB=NULL, target=NULL, vcov=TRUE, ...){
  if(!is.null(target) && !inherits(object,"mmes.glmm.laplace"))
    stop("target currently applies to likelihood and nonlinear predictions; use the existing D/classify interface for Gaussian/PQL mixed models.",
      call.=FALSE)
  if(length(vcov) != 1L || is.na(vcov) || !is.logical(vcov)){
    stop("vcov must be TRUE or FALSE.", call.=FALSE)
  }
  fullVcov <- vcov # `vcov` is reused below for the prediction covariance matrix
  if(!vcov && inherits(object,"mmes.glmm.laplace")){
    stop("vcov=FALSE applies to Gaussian and PQL mixed-model classify predictions; Laplace predictions have no prediction covariance matrix to omit.",
      call.=FALSE)
  }
  if(inherits(object, "mmes.glmm.laplace")){
    scope <- .mmes_blas_scope(object$control$execution$blasThreads)
    on.exit(scope$restore(),add=TRUE)
    if(.laplace_is_categorical_mixed(object)){
      if(!missing(Dtable) || !missing(D) || !missing(levels) ||
         !missing(sed) || !missing(pairwise) || !missing(adjust) ||
         !missing(df) || !missing(observed) || !missing(maxMemoryMB) ||
         (!missing(PEV) && !identical(PEV, FALSE)) ||
         (!missing(VarU) && !identical(VarU, FALSE))){
        stop("Categorical familym() prediction does not support classify aggregation or Gaussian PEV/VarU flags; use post-fit se.fit/cov.fit or postPEV().",
          call.=FALSE)
      }
      return(.laplace_mixed_predict(object,
        .mmes_prediction_arguments(list(...),target)))
    }
    if(.laplace_is_nominal(object)){
      if(!missing(Dtable) || !missing(D) || !missing(levels) ||
         !missing(sed) || !missing(pairwise) || !missing(adjust) ||
         !missing(df) || !missing(observed) || !missing(maxMemoryMB) ||
         (!missing(PEV) && !identical(PEV, FALSE)) ||
         (!missing(VarU) && !identical(VarU, FALSE))){
        stop("Native multinomial predict() supports newdata, type, re.form, se.fit, cov.fit, uncertainty, PEV=FALSE and VarU=FALSE; classify-table aggregation is not supported.",
          call.=FALSE)
      }
      predictionArgs <- .mmes_prediction_arguments(list(...),target)
      if(length(predictionArgs) && (is.null(names(predictionArgs)) ||
         anyNA(names(predictionArgs)) || any(!nzchar(names(predictionArgs))) ||
         anyDuplicated(names(predictionArgs)) ||
         any(!names(predictionArgs) %in%
           c("newdata", "type", "re.form", "se.fit", "cov.fit", "uncertainty")))){
        stop("Unsupported multinomial prediction argument; use newdata, type, re.form, se.fit, cov.fit or uncertainty.",
          call.=FALSE)
      }
      seFit <- if(is.null(predictionArgs$se.fit)) FALSE else
        predictionArgs$se.fit
      covFit <- if(is.null(predictionArgs$cov.fit)) FALSE else
        predictionArgs$cov.fit
      if(!is.logical(seFit) || length(seFit) != 1L || is.na(seFit) ||
         !is.logical(covFit) || length(covFit) != 1L || is.na(covFit)){
        stop("se.fit and cov.fit must each be a single TRUE/FALSE value.",
          call.=FALSE)
      }
      if(covFit && !seFit){
        stop("cov.fit=TRUE requires se.fit=TRUE.", call.=FALSE)
      }
      uncertaintyMode <- if(is.null(predictionArgs$uncertainty)) "conditional" else
        match.arg(predictionArgs$uncertainty, c("conditional", "full"))
      if(uncertaintyMode == "full" && !seFit){
        stop("uncertainty='full' requires se.fit=TRUE.", call.=FALSE)
      }
      responseScale <- if(is.null(predictionArgs$type)) "response" else
        match.arg(predictionArgs$type, c("response", "probabilities", "link"))
      if(responseScale == "probabilities") responseScale <- "response"
      randomForm <- predictionArgs$re.form
      populationMarginal <- identical(randomForm, "population")
      if(!is.null(randomForm) && !identical(randomForm, NA) &&
         !populationMarginal){
        stop("Native multinomial re.form must be NULL (conditional), NA (zero random effects), or 'population'.",
          call.=FALSE)
      }
      if(populationMarginal){
        if(responseScale == "link"){
          stop("Native multinomial population prediction returns category probabilities, not averaged logits.",
            call.=FALSE)
        }
        prediction <- .laplace_nominal_prediction_design(object,
          predictionArgs$newdata, population=TRUE)
        value <- .laplace_nominal_population_prediction(object,prediction)
        if(!seFit) return(value)
        return(.laplace_population_delta(object,value,function(local)
          .laplace_nominal_population_prediction(local,prediction),covFit))
      }
      prediction <- .laplace_nominal_prediction_design(object,
        predictionArgs$newdata, includeRandom=is.null(randomForm))
      linearPredictors <- matrix(
        as.numeric(prediction$fixed %*% object$b) +
          as.numeric(prediction$random %*% object$randomMode) +
          as.numeric(prediction$offset),
        nrow=prediction$n, ncol=length(object$nominal$predictorLevels),
        dimnames=list(prediction$rowNames, object$nominal$predictorLevels))
      predicted <- if(responseScale == "link") linearPredictors else
        .laplace_nominal_probabilities(linearPredictors, object$nominal)
      if(!seFit) return(predicted)
      jointDesign <- Matrix::cbind2(prediction$fixed, prediction$random)
      uncertainty <- if(uncertaintyMode == "full")
        .laplace_nominal_full_prediction_uncertainty(object, prediction) else
        .mmes_laplace_prediction_uncertainty(object,
          jointDesign, covariance=TRUE)
      etaCovariance <- uncertainty$cov.fit
      if(responseScale == "link"){
        standardErrors <- matrix(uncertainty$se.fit,
          nrow=prediction$n,
          ncol=length(object$nominal$predictorLevels),
          dimnames=dimnames(linearPredictors))
        if(covFit){
          labels <- paste(rep(colnames(linearPredictors), each=prediction$n),
            rep(seq_len(prediction$n),
              times=length(object$nominal$predictorLevels)), sep=":")
          dimnames(etaCovariance) <- list(labels, labels)
        }
        result <- list(fit=predicted, se.fit=standardErrors)
        if(covFit) result$cov.fit <- etaCovariance
        return(result)
      }
      categoryCount <- length(object$nominal$levels)
      predictorCount <- length(object$nominal$predictorLevels)
      etaIndex <- matrix(seq_len(prediction$n * predictorCount),
        nrow=prediction$n, ncol=predictorCount)
      categoryIndex <- matrix(seq_len(prediction$n * categoryCount),
        nrow=prediction$n, ncol=categoryCount)
      derivativeRows <- integer()
      derivativeColumns <- integer()
      derivativeValues <- numeric()
      for(category in seq_len(categoryCount)){
        for(predictor in seq_len(predictorCount)){
          isSame <- object$nominal$levels[category] ==
            object$nominal$predictorLevels[predictor]
          derivative <- predicted[, category] *
            (as.numeric(isSame) - predicted[, match(
              object$nominal$predictorLevels[predictor],
              object$nominal$levels)])
          if(object$nominal$levels[category] ==
             object$nominal$reference){
            derivative <- -predicted[, category] *
              predicted[, match(object$nominal$predictorLevels[predictor],
                object$nominal$levels)]
          }
          derivativeRows <- c(derivativeRows, categoryIndex[, category])
          derivativeColumns <- c(derivativeColumns, etaIndex[, predictor])
          derivativeValues <- c(derivativeValues, derivative)
        }
      }
      probabilityJacobian <- Matrix::sparseMatrix(i=derivativeRows,
        j=derivativeColumns, x=derivativeValues,
        dims=c(prediction$n * categoryCount,
          prediction$n * predictorCount))
      denseMemoryMB <- object$laplacePostPEVSettings$denseMemoryMB
      probabilityCovarianceBytes <- 24 * as.double(prediction$n *
        categoryCount)^2
      if(!is.finite(probabilityCovarianceBytes) ||
         probabilityCovarianceBytes > denseMemoryMB * 1048576){
        stop("Nominal probability covariance exceeds execution$denseMemoryMB; request fewer prediction rows or increase the memory budget.",
          call.=FALSE)
      }
      probabilityCovariance <- probabilityJacobian %*% etaCovariance %*%
        Matrix::t(probabilityJacobian)
      probabilityCovariance <- as.matrix(probabilityCovariance)
      probabilitySE <- matrix(sqrt(pmax(0, diag(probabilityCovariance))),
        nrow=prediction$n, ncol=categoryCount,
        dimnames=dimnames(predicted))
      result <- list(fit=predicted, se.fit=probabilitySE)
      if(covFit){
        labels <- paste(rep(colnames(predicted), each=prediction$n),
          rep(seq_len(prediction$n), categoryCount), sep=":")
        dimnames(probabilityCovariance) <- list(labels, labels)
        result$cov.fit <- probabilityCovariance
      }
      return(result)
    }
    if(!missing(Dtable) || !missing(D) || !missing(levels) ||
       !missing(sed) || !missing(pairwise) || !missing(adjust) ||
       !missing(df) || !missing(observed) || !missing(maxMemoryMB) ||
       (!missing(PEV) && !identical(PEV, FALSE)) ||
       (!missing(VarU) && !identical(VarU, FALSE))){
      stop("Native Laplace predict() supports newdata, type, re.form, se.fit, cov.fit, PEV=FALSE and VarU=FALSE; aggregation and prediction uncertainty flags based on fitted PEV output are not implemented.",
        call.=FALSE)
    }
    predictionArgs <- .mmes_prediction_arguments(list(...),target)
    if(length(predictionArgs) && (is.null(names(predictionArgs)) ||
       anyNA(names(predictionArgs)) || any(!nzchar(names(predictionArgs))) ||
       anyDuplicated(names(predictionArgs)) ||
       any(!names(predictionArgs) %in%
         c("newdata", "type", "re.form", "se.fit", "cov.fit")))){
      stop("Unsupported native Laplace prediction argument; use newdata, type, re.form, se.fit or cov.fit.",
        call.=FALSE)
    }
    seFit <- if(is.null(predictionArgs$se.fit)) FALSE else
      predictionArgs$se.fit
    covFit <- if(is.null(predictionArgs$cov.fit)) FALSE else
      predictionArgs$cov.fit
    if(!is.logical(seFit) || length(seFit) != 1L || is.na(seFit) ||
       !is.logical(covFit) || length(covFit) != 1L || is.na(covFit)){
      stop("se.fit and cov.fit must each be a single TRUE/FALSE value.",
        call.=FALSE)
    }
    if(covFit && !seFit){
      stop("cov.fit=TRUE requires se.fit=TRUE.", call.=FALSE)
    }
    randomForm <- predictionArgs$re.form
    populationMarginal <- identical(randomForm, "population")
    if(!is.null(randomForm) && !identical(randomForm, NA) &&
       !populationMarginal){
      stop("Native Laplace re.form must be NULL (conditional), NA (zero random effects), or 'population'.",
        call.=FALSE)
    }
    newdata <- predictionArgs$newdata
    ordinalModel <- .laplace_is_ordinal(object)
    responseScale <- if(is.null(predictionArgs$type)){
      if(ordinalModel) "response" else "link"
    }else match.arg(predictionArgs$type,
      if(ordinalModel) c("link", "response", "probabilities", "mean") else c("link", "response"))
    if(ordinalModel && responseScale == "probabilities") responseScale <- "response"
    if(populationMarginal && !responseScale %in% c("response", "mean")){
      stop("re.form='population' defines a response-scale marginal mean; type must be 'response'.",
        call.=FALSE)
    }
    includeRandom <- is.null(randomForm)
    needRandomDesign <- includeRandom || populationMarginal
    populationVariance <- NULL
    fixedPredictionDesign <- NULL
    randomPredictionDesign <- NULL
    populationPredictionDesign <- NULL
    populationRelationships <- object$randomRelationships
    populationWidths <- object$randomBlockWidths
    predictionOffset <- NULL
    if(is.null(newdata)){
      fixedPredictionDesign <- object$fixedDesign
      predictionOffset <- object$offset
      linearPredictor <- object$offset +
        as.numeric(object$fixedDesign %*% object$b)
      if(includeRandom){
        randomPredictionDesign <- object$randomDesign
        linearPredictor <- linearPredictor +
          as.numeric(object$randomDesign %*% object$randomMode)
      }else{
        randomPredictionDesign <- Matrix::Matrix(0,
          nrow=nrow(object$fixedDesign), ncol=ncol(object$randomDesign),
          sparse=TRUE)
      }
      if(populationMarginal){
        populationPredictionDesign <- object$randomDesign
        populationVariance <- .laplace_population_variance(
          object$randomDesign, object$covStruct, object$randomRelationships,
          object$randomBlockWidths,object$laplacePostPEVSettings$denseMemoryMB)
      }
    }else{
      fixedTerms <- object$fixedTerms
      predictionFrame <- stats::model.frame(fixedTerms, data=newdata,
        na.action=stats::na.pass, xlev=object$fixedXlevels)
      fixedDesign <- stats::model.matrix(fixedTerms, data=predictionFrame,
        contrasts.arg=object$contrasts)
      if(ncol(fixedDesign) != length(object$predictionColumns) ||
         !setequal(colnames(fixedDesign), object$predictionColumns)){
        stop("Prediction design differs from the fitted fixed-effects design.",
          call.=FALSE)
      }
      fixedDesign <- fixedDesign[, object$predictionColumns, drop=FALSE]
      if(ordinalModel) fixedDesign <- fixedDesign[, object$ordinal$columns, drop=FALSE]
      fixedPredictionDesign <- Matrix::Matrix(fixedDesign, sparse=TRUE)
      offset <- stats::model.offset(predictionFrame)
      if(is.null(offset)) offset <- rep(0, nrow(fixedDesign))
      predictionOffset <- offset
      linearPredictor <- as.numeric(fixedDesign %*% object$b) + offset
      if(needRandomDesign){
        predictionData <- as.data.frame(newdata)
        for(variable in names(object$randomFactorLevels)){
          if(!variable %in% names(predictionData)) next
          observedLevels <- unique(as.character(predictionData[[variable]]))
          observedLevels <- observedLevels[!is.na(observedLevels)]
          knownLevels <- object$randomFactorLevels[[variable]]
          unseenLevels <- setdiff(observedLevels, knownLevels)
          if(includeRandom && length(unseenLevels)){
            stop("Conditional prediction encountered unseen random-effect level(s) for '",
              variable, "': ", paste(unseenLevels, collapse=", "),
              ". Use re.form=NA for a zero-random-effect mean or re.form='population' where the covariance structure supports integration.",
              call.=FALSE)
          }
          if(populationMarginal && length(unseenLevels))
            .laplace_population_new_levels(object,variable)
          predictionLevels <- if(populationMarginal)
            union(knownLevels, observedLevels) else knownLevels
          predictionData[[variable]] <- factor(predictionData[[variable]],
            levels=predictionLevels)
        }
        predictionCount <- nrow(predictionData)
        requiredVariables <- intersect(unique(c(all.vars(object$fixedTerms),
          all.vars(object$randomFormula))), names(predictionData))
        scaffoldSource <- which(stats::complete.cases(
          predictionData[, requiredVariables, drop=FALSE]))[1L]
        if(is.na(scaffoldSource)){
          stop("Conditional prediction needs at least one complete new-data row to construct the fitted random-effect basis.",
            call.=FALSE)
        }
        scaffoldLevels <- c(object$randomFactorLevels,
          object$fixedXlevels[setdiff(names(object$fixedXlevels),
            names(object$randomFactorLevels))])
        scaffoldRows <- lapply(names(scaffoldLevels), function(variable){
          if(!variable %in% names(predictionData)) return(NULL)
          knownLevels <- if(populationMarginal) union(
            scaffoldLevels[[variable]],
            unique(as.character(predictionData[[variable]]))) else
            scaffoldLevels[[variable]]
          presentLevels <- unique(as.character(predictionData[[variable]]))
          missingLevels <- setdiff(knownLevels, presentLevels[!is.na(presentLevels)])
          if(!length(missingLevels)) return(NULL)
          rows <- predictionData[rep(scaffoldSource, length(missingLevels)),
            , drop=FALSE]
          rows[[variable]] <- factor(missingLevels, levels=knownLevels)
          rows
        })
        scaffoldRows <- Filter(Negate(is.null), scaffoldRows)
        if(length(scaffoldRows)){
          scaffoldData <- do.call(rbind, scaffoldRows)
          if(inherits(object$family, "sommer_familym") &&
             !is.null(object$family$trials)){
            scaffoldData[[object$family$trials]] <- 1
          }
          predictionData <- rbind(predictionData, scaffoldData)
        }
        responseName <- ".sommer_prediction_response"
        while(responseName %in% names(predictionData)){
          responseName <- paste0(responseName, "_")
        }
        predictionFamilyIndex <- if(inherits(object$family, "sommer_familym"))
          .laplace_family_index(object$family, predictionData,
            nrow(predictionData)) else rep(1L, nrow(predictionData))
        if(anyNA(predictionFamilyIndex)){
          stop("Conditional prediction requires a declared non-missing familym trait.",
            call.=FALSE)
        }
        dummyResponse <- rep(1, nrow(predictionData))
        for(familyPosition in seq_along(object$laplaceFamilies)){
          if(object$familySpecifications[[familyPosition]]$family == "binomial"){
            dummyResponse[predictionFamilyIndex == familyPosition] <- 0
          }
        }
        predictionData[[responseName]] <- dummyResponse
        if(!"units" %in% names(predictionData)){
          predictionData$units <- seq_len(nrow(predictionData))
        }
        predictionFormula <- object$fixedFormula
        predictionFormula[[2L]] <- as.name(responseName)
        predictionSetup <- object$predictionSettings
        preparationFamily <- predictionSetup$family
        if(inherits(preparationFamily, "sommer_familym")){
          preparationFamily$families <- lapply(preparationFamily$families,
            function(family){ family$zero <- NULL; family })
        }else preparationFamily$zero <- NULL
        preparedPrediction <- .mmes_prepare_model(predictionFormula,
          object$randomFormula, predictionSetup$rcov, predictionData,
          preparationFamily, predictionSetup$naMethodY,
          predictionSetup$mmesArgs, .ordinalPrepared=ordinalModel)
        if(!all(preparedPrediction$obsInfo$included) ||
           length(preparedPrediction$Z) != length(object$randomBlockColumns)){
          stop("Random-effect prediction could not construct a complete design for every new-data row.",
            call.=FALSE)
        }
        predictionBlocks <- lapply(preparedPrediction$Z, function(block)
          block[seq_len(predictionCount), , drop=FALSE])
        if(includeRandom){
          alignedBlocks <- lapply(seq_along(predictionBlocks), function(termIndex){
            block <- predictionBlocks[[termIndex]]
            fittedColumns <- object$randomBlockColumns[[termIndex]]
            newColumns <- colnames(block)
            if(!is.null(fittedColumns) && !is.null(newColumns)){
              fittedPositions <- match(newColumns, fittedColumns)
              if(anyNA(fittedPositions)){
                stop("Conditional prediction random-effect design for term ",
                  termIndex, " differs from the fitted levels or covariance basis.",
                  call.=FALSE)
              }
              sparseEntries <- Matrix::summary(
                as(as(block, "generalMatrix"), "CsparseMatrix"))
              block <- Matrix::sparseMatrix(
                i=sparseEntries$i, j=fittedPositions[sparseEntries$j],
                x=sparseEntries$x, dims=c(nrow(block), length(fittedColumns)),
                dimnames=list(rownames(block), fittedColumns))
            }else if(ncol(block) != object$randomDesignBlockWidths[termIndex]){
              stop("Conditional prediction random-effect design dimensions differ from the fitted model.",
                call.=FALSE)
            }
            block
          })
          randomDesign <- Matrix::Matrix(do.call(cbind, alignedBlocks), sparse=TRUE)
          if(ncol(randomDesign) != length(object$randomMode)){
            stop("Conditional prediction random-effect design does not match the fitted mode dimension.",
              call.=FALSE)
          }
          randomPredictionDesign <- randomDesign
          linearPredictor <- linearPredictor +
            as.numeric(randomDesign %*% object$randomMode)
        }else if(populationMarginal){
          populationDesign <- Matrix::Matrix(do.call(cbind, predictionBlocks),
            sparse=TRUE)
          populationPredictionDesign <- populationDesign
          predictionWidths <- vapply(seq_along(object$covStruct),
            function(termIndex)
              sum(vapply(predictionBlocks[
                preparedPrediction$Zind == termIndex], ncol, integer(1))),
            integer(1))
          populationRelationships <- preparedPrediction$Ai[seq_along(predictionWidths)]
          populationWidths <- predictionWidths
          populationVariance <- .laplace_population_variance(populationDesign,
            object$covStruct, preparedPrediction$Ai[seq_along(predictionWidths)],
            predictionWidths,object$laplacePostPEVSettings$denseMemoryMB)
        }
      }
      if(!includeRandom && !populationMarginal){
        randomPredictionDesign <- Matrix::Matrix(0,
          nrow=nrow(fixedPredictionDesign), ncol=ncol(object$randomDesign),
          sparse=TRUE)
      }
    }
    if(responseScale == "link" && !seFit) return(linearPredictor)
    families <- if(is.null(object$laplaceFamilies)) list(object$family) else object$laplaceFamilies
    if(responseScale == "response" || populationMarginal || seFit){
      familyIndex <- if(inherits(object$family, "sommer_familym")){
        if(is.null(newdata)) object$laplaceFamilyIndex else
          .laplace_family_index(object$family, newdata, length(linearPredictor))
      }else rep(1L, length(linearPredictor))
      if(anyNA(familyIndex)){
        stop("Response-scale prediction requires a declared non-missing familym trait.", call.=FALSE)
      }
    }else{
      familyIndex <- rep(1L, length(linearPredictor))
    }
    predictionObject <- object
    predictionObject$familySpecifications <- .laplace_prediction_specs(object, newdata, familyIndex)
    families <- .laplace_update_families(families,
      predictionObject$familySpecifications, familyIndex)
    if(ordinalModel){
      predicted <- .laplace_ordinal_output(object, linearPredictor, responseScale,
        randomVariance=if(populationMarginal) populationVariance else NULL)
    }else if(populationMarginal){
      predicted <- .laplace_population_mean(predictionObject, linearPredictor,
        familyIndex, populationVariance)
    }else if(responseScale == "link"){
      predicted <- linearPredictor
    }else{
      predicted <- .pql_apply(families, familyIndex, "linkinv",
        linearPredictor)
    }
    if(!seFit) return(predicted)
    if(ordinalModel){
      uncertainty <- .mmes_laplace_zero_prediction_uncertainty(object,
        fixedPredictionDesign, predictionOffset,
        if(populationMarginal) populationPredictionDesign else randomPredictionDesign,
        familyIndex, predictionObject$familySpecifications,
        population=populationMarginal, conditional=includeRandom,
        covariance=covFit, relationships=populationRelationships,
        blockWidths=populationWidths, ordinalType=responseScale)
      if(is.matrix(predicted)){
        uncertainty$se.fit <- matrix(uncertainty$se.fit, nrow(predicted), ncol(predicted),
          dimnames=dimnames(predicted))
        if(covFit){
          labels <- paste(rep(colnames(predicted), each=nrow(predicted)),
            rep(seq_len(nrow(predicted)), ncol(predicted)), sep=":")
          dimnames(uncertainty$cov.fit) <- list(labels, labels)
        }
      }
      return(c(list(fit=predicted), uncertainty))
    }
    hasZeroFormula <- any(vapply(object$familySpecifications,
      function(specification) !is.null(specification$zeroDesign), logical(1)))
    if(hasZeroFormula){
      uncertainty <- .mmes_laplace_zero_prediction_uncertainty(object,
        fixedPredictionDesign, predictionOffset,
        if(populationMarginal) populationPredictionDesign else randomPredictionDesign,
        familyIndex, predictionObject$familySpecifications,
        population=populationMarginal, conditional=includeRandom,
        covariance=covFit, relationships=populationRelationships,
        blockWidths=populationWidths, response=responseScale == "response")
      return(c(list(fit=predicted), uncertainty))
    }
    if(populationMarginal){
      uncertainty <- .mmes_laplace_population_uncertainty(object,
        fixedPredictionDesign, predictionOffset, populationPredictionDesign,
        familyIndex, covariance=covFit,relationships=populationRelationships,
        blockWidths=populationWidths)
    }else{
      jointDesign <- Matrix::cbind2(fixedPredictionDesign,
        randomPredictionDesign)
      uncertainty <- .mmes_laplace_prediction_uncertainty(object, jointDesign,
        covariance=covFit)
    }
    if(responseScale == "response" && !populationMarginal){
      derivative <- .pql_apply(families, familyIndex, "mu.eta",
        linearPredictor)
      uncertainty$se.fit <- abs(derivative) * uncertainty$se.fit
      if(covFit){
        uncertainty$cov.fit <- outer(derivative, derivative) *
          uncertainty$cov.fit
      }
    }
    return(c(list(fit=predicted), uncertainty))
  }
  .mmes_require_coefficient_matrix(object)
  if(identical(object$engine, "direct")) .mmes_require_direct_inference(object)
  if(length(PEV) != 1L || is.na(PEV) || !is.logical(PEV)){
    stop("PEV must be TRUE or FALSE.", call.=FALSE)
  }
  if(length(VarU) != 1L || is.na(VarU) || !is.logical(VarU)){
    stop("VarU must be TRUE or FALSE.", call.=FALSE)
  }
  if(length(observed) != 1L || is.na(observed) || !is.logical(observed)){
    stop("observed must be TRUE or FALSE.", call.=FALSE)
  }
  if(!fullVcov && (isTRUE(sed) || !isFALSE(pairwise))){
    stop("sed and pairwise need the full prediction covariance; use vcov=TRUE.",
         call.=FALSE)
  }
  if(!is.null(Dtable) && "levels" %in% names(Dtable)){
    stop("Dtable no longer accepts a levels column; supply selections and numeric settings through the levels argument.",
         call.=FALSE)
  }
  if(!is.null(levels) &&
     (!is.list(levels) || (length(levels) &&
      (is.null(names(levels)) || anyNA(names(levels)) ||
       any(names(levels) == "") || anyDuplicated(names(levels)))))){
    stop("levels must be a named list with unique nonmissing term names.", call.=FALSE)
  }
  resolvedLevels <- levels
  if(is.null(maxMemoryMB)){
    maxMemoryMB <- object$control$execution$denseMemoryMB
    if(is.null(maxMemoryMB)) maxMemoryMB <- 1000
  }
  maxMemoryMB <- .mme_positive(maxMemoryMB, "maxMemoryMB")
  if(inherits(object, "mmes.glmm") && VarU){
    stop("VarU is currently available only for Gaussian mmes fits.", call.=FALSE)
  }
  if(is.character(D)){classify <- D}else{classify="id"} # save a copy before D is overwriten
  # Both engines compute contrast covariance without requiring a stored Ci.
  if(!identical(object$engine, "direct") && (is.null(object$C) || nrow(object$C) == 0)){
    stop("The predict function requires the mixed-model coefficient matrix C to be available in the object.", call.=FALSE)
  }
  if(length(levels) && !is.character(D)){
    stop("levels can only be used when D is a character classify term.", call.=FALSE)
  }
  observedInfo <- NULL
  if(observed){
    if(is.null(object$fixedRank) || !is.character(D)){
      stop("observed=TRUE requires a rank-reduced fit and a categorical fixed classify term. ",
           "For explicit D matrices use observed=FALSE.", call.=FALSE)
    }
    observedInfo <- .mmes_observed_predictions(object, D, Dtable, levels,
      VarU, sed, pairwise, maxMemoryMB, fullVcov)
    D <- observedInfo$D
    Dtable <- observedInfo$Dtable
    resolvedLevels <- observedInfo$levels
  }else if(!is.null(object$fixedRank) && is.character(D)){
    stop("Classify prediction for a rank-reduced fixed model is disabled by default ",
         "before constructing the Cartesian level grid. Zero-constrained coefficients ",
         "do not make unobserved combinations estimable. Use observed=TRUE for ",
         "observation-weighted fixed predictions over combinations present in the retained ",
         "fitting data, optionally selecting random contributions with Dtable, ",
         "or supply an explicit estimable D matrix. ",
         "Dense covariance allocation is checked against maxMemoryMB.",
         call.=FALSE)
  }
  # complete the Dtable withnumber of effects in each term
  xEffectN <- lapply(object$partitionsX, as.vector)
  nz <- unlist(lapply(object$uList,function(x){nrow(x)*ncol(x)}))
  # add a value but if there's no intercept consider it
  lenEff <- length(xEffectN)
  toAdd <- xEffectN[[lenEff]];
  if(length(toAdd) > 0){ # there's a value in the last element of xEffectN
    add <- max(toAdd) + 1 # this is our last column of fixed effects
  }else{ # there's not a value in the last element of xEffectN
    if(lenEff > 1){
      toAdd2 <- xEffectN[[lenEff-1]]
      add <- max(toAdd2) + 1
    }
  }
  if(!is.null(nz)){
    zEffectsN <- list()
    for(i in 1:length(nz)){
      end= add + nz[i] - 1
      zEffectsN[[i]] <- add:end
      add = end + 1
    }
    names(zEffectsN) <- names(nz)
    effectsN = c(xEffectN,zEffectsN)
  }else{
    effectsN = xEffectN
  }
  
  if(is.character(D)){
    useDefaults <- is.null(Dtable)
    if(useDefaults) Dtable <- object$Dtable
    Dtable$levels <- NULL
    if(length(D) != 1L || is.na(D) || !nzchar(D)){
      stop("D must be a single nonempty classify string or a prediction matrix.", call.=FALSE)
    }
    classifyVars <- strsplit(D, ":", fixed=TRUE)[[1L]]
    termVars <- lapply(Dtable$term, function(term){
      intersect(all.vars(as.formula(paste0("~", term))), c(names(object$data), "mv", "units"))
    })
    if(useDefaults && !all(classifyVars %in% unlist(termVars))){
      stop("Predict: ", classify, " not in the model. Please correct D.", call.=FALSE)
    }
    covariates <- names(object$data)[vapply(object$data, is.numeric, logical(1))]
    termFactors <- lapply(termVars, setdiff, covariates)
    random <- Dtable$type == "random"
    reserved <- c("mv", "units")
    dropped <- vapply(termVars, function(v) any(v %in% reserved), logical(1))
    average <- NULL
    if(!"average" %in% Dtable$term || is.list(levels[["average"]])){
      average <- levels[["average"]]
      levels[["average"]] <- NULL
      if("average" %in% intersect(covariates, Dtable$term) && "average" %in% names(average)){
        levels[["average"]] <- average["average"]
        average[["average"]] <- NULL
      }
    }

    if(useDefaults){
      # A random slope or interaction is not a random main effect of its factor.
      randomMain <- unlist(termFactors[random & lengths(termVars) == 1L])
      averaging <- union(setdiff(unlist(termFactors[!random & !dropped]), randomMain), names(average))
      averaging <- setdiff(averaging, c(classifyVars, reserved))
      eligible <- c(classifyVars, averaging)
      used <- !random | (lengths(termVars) > 0L &
        vapply(termFactors, function(f) all(f %in% eligible), logical(1)))
      Dtable$include <- used & vapply(termVars, function(v) !length(v) || any(v %in% classifyVars), logical(1))
      Dtable$average <- used & vapply(termVars, function(v) any(!v %in% classifyVars), logical(1))
    }
    Dtable[dropped, c("include", "average")] <- FALSE

    # Map fitted random coefficients in public order, including cells without observations.
    randomRows <- which(random)
    randomCells <- vector("list", nrow(Dtable))
    for(r in seq_along(randomRows)){
      i <- randomRows[r]
      if(!length(termFactors[[i]]) || !(Dtable$include[i] || Dtable$average[i])) next
      effects <- object$uList[[r]]
      labels <- rep(rownames(effects), times=ncol(effects))
      if(length(termVars[[i]]) > 1L && !identical(colnames(effects), "1")){
        labels <- paste(rep(colnames(effects), each=nrow(effects)), labels, sep=":")
      }
      randomCells[[i]] <- .mmes_prediction_cells(labels, termVars[[i]], Dtable$term[i])[termFactors[[i]]]
    }
    weights <- .mmes_average_weights(average,
      setdiff(unlist(termFactors), c(classifyVars, reserved)), object$data, randomCells)
    weightSums <- vapply(weights, sum, numeric(1))

    termLevels <- stats::setNames(vector("list", nrow(Dtable)), Dtable$term)
    if(length(levels)){
      if(!is.list(levels) || is.null(names(levels)) || any(names(levels) == "")){
        stop("levels must be a named list whose names are terms of the Dtable.", call.=FALSE)
      }
      unknown <- setdiff(names(levels), Dtable$term)
      if(length(unknown)){
        stop("levels names not found in Dtable$term: ", paste(unknown, collapse=", "),
             ". Valid terms are: ", paste(Dtable$term, collapse=", "), call.=FALSE)
      }
      for(nm in names(levels)){
        if(!is.null(levels[[nm]])) termLevels[[nm]] <- levels[[nm]]
      }
    }
    hasLevels <- !vapply(termLevels, is.null, logical(1))
    # Use the existing classify level order, including unobserved combinations.
    P <- sparse.model.matrix(as.formula(paste0("~",D,"-1")), data=object$data)
    cd <- c(rownames(object$b), rownames(object$u))
    D <- Matrix::sparseMatrix(i=integer(), j=integer(), x=numeric(),
      dims=c(ncol(P), length(cd)), dimnames=list(.dt_strip_labels(colnames(P), classifyVars), cd))
    # levels of included classify terms select (and may add) the prediction rows
    classifyRows <- which(Dtable$include & hasLevels & vapply(seq_len(nrow(Dtable)), function(i){
      if(any(termVars[[i]] %in% covariates)) return(FALSE)
      setequal(termVars[[i]], classifyVars) ||
        (random[i] && classify %in% termVars[[i]] &&
         all(termLevels[[i]] %in% randomCells[[i]][[classify]]))
    }, logical(1)))
    if(length(classifyRows)){
      rowLevels <- unique(as.character(unlist(termLevels[classifyRows])))
      newRows <- setdiff(rowLevels, rownames(D))
      if(length(newRows)){
        fitted <- randomCells[intersect(classifyRows, randomRows)]
        unknown <- setdiff(newRows, unlist(lapply(fitted, .mmes_cell_labels, classifyVars)))
        if(length(unknown)){
          stop("Levels not present in the data nor among the fitted coefficients of '", classify,
               "': ", paste(unknown, collapse=", "), call.=FALSE)
        }
        D <- rbind(D, Matrix::Matrix(0, nrow=length(newRows), ncol=ncol(D), sparse=TRUE,
                                     dimnames=list(newRows, cd)))
      }
      D <- D[rowLevels, , drop=FALSE]
    }
    rows <- .mmes_prediction_cells(rownames(D), classifyVars, classify)
    fixedTerms <- NULL
    # apply rules in Dtable
    for(iRow in seq_len(nrow(Dtable))){
      w <- effectsN[[iRow]]
      if(!length(w)) next
      term <- Dtable[iRow,"term"]
      isFixed <- !random[iRow]
      include <- Dtable$include[iRow]
      averageTerm <- Dtable$average[iRow]
      vars <- termVars[[iRow]]
      facVars <- termFactors[[iRow]]
      numVars <- setdiff(vars, facVars)
      lv <- termLevels[[iRow]]

      # A weighted sum scales even terms that do not contain the weighted factor.
      scale <- prod(weightSums[!names(weightSums) %in% facVars])
      if(term == "1"){
        D[, w] <- scale
        next
      }
      if(length(numVars) && !dropped[iRow] && (isFixed || include || averageTerm)){
        if(is.null(lv)) lv <- list()
        if(is.numeric(lv) && !length(facVars) && length(lv) == length(w) && length(w) > 1L){
          if(any(!is.finite(lv))) stop("levels for covariate term '", term, "' must be finite.", call.=FALSE)
          if(include || averageTerm) D[,w] <- matrix(rep(scale * lv, each=nrow(D)), nrow=nrow(D))
          next
        }else if(is.numeric(lv) && length(lv) == 1L){
          lv <- stats::setNames(as.list(rep(lv, length(numVars))), numVars)
        }
        if(!is.list(lv) || (length(lv) && is.null(names(lv)))){
          stop("levels for covariate term '", term, "' must be a finite numeric value or a named list.", call.=FALSE)
        }
        unknownVars <- setdiff(names(lv), vars)
        if(length(unknownVars)){
          stop("Unknown variables in levels for term '", term, "': ", paste(unknownVars, collapse=", "), call.=FALSE)
        }
        for(nv in numVars){
          if(is.null(lv[[nv]])) lv[[nv]] <- mean(object$data[[nv]], na.rm=TRUE)
          if(!is.numeric(lv[[nv]]) || length(lv[[nv]]) != 1L || !is.finite(lv[[nv]])){
            stop("levels for covariate term '", term, "' must be finite numeric values at which to predict.", call.=FALSE)
          }
        }
        termLevels[[iRow]] <- lv
      }
      if(!include && !averageTerm){
        if(!is.null(lv)){
          warning("levels given for term '", term, "' are ignored because it is neither included nor averaged.",
                  call.=FALSE)
        }
        next
      }
      if(!length(vars)){
        stop("Cannot identify the fitted variables of '", term, "'. Supply D as a matrix.", call.=FALSE)
      }
      if(!length(facVars) && (!isFixed || term == paste(numVars, collapse=":"))){
        D[, w] <- scale * prod(unlist(lv[numVars]))
        next
      }

      if(isFixed){
        if(!length(numVars)){
          # One fitted design row per cell preserves contrasts without weighting by replication.
          first <- !duplicated(object$data[facVars])
          cells <- object$data[first, facVars, drop=FALSE]
          design <- object$W[first, w, drop=FALSE]
        }else{
          if(is.null(fixedTerms)){
            contrastsArg <- if(!is.null(object$inputArgs$contrasts)) object$inputArgs$contrasts else object$args$contrasts
            fixedFormula <- if(!is.null(object$args$fixed)) object$args$fixed else object$inputArgs$fixed
            fixedTerms <- stats::delete.response(terms(fixedFormula))
            if(any(grepl("(", attr(fixedTerms, "term.labels"), fixed=TRUE))){
              fixedTerms <- terms(stats::model.frame(fixedTerms, object$dataOriginal, na.action=stats::na.pass))
            }
          }
          levsList <- lapply(object$data[facVars], function(x) sort(unique(factor(x))))
          gridDf <- if(length(facVars)) expand.grid(levsList, KEEP.OUT.ATTRS=FALSE) else data.frame(row.names=1L)
          cells <- gridDf
          for(nv in numVars) gridDf[[nv]] <- lv[[nv]]
          for(ov in setdiff(all.vars(fixedTerms), names(gridDf))){
            x <- object$data[[ov]]
            if(is.numeric(x)){
              gridDf[[ov]] <- mean(x, na.rm=TRUE)
            }else{
              lev <- levels(factor(x))
              gridDf[[ov]] <- factor(lev[1L], levels=lev, ordered=is.ordered(x))
            }
          }
          mmGrid <- sparse.model.matrix(fixedTerms, data=gridDf, contrasts.arg=contrastsArg)
          design <- mmGrid[, w, drop=FALSE]
        }
      }else{
        effects <- object$uList[[match(iRow, randomRows)]]
        cells <- randomCells[[iRow]]
        if(ncol(effects) > 1L){
          # Structured include-only rules already average the unclassified axis.
          averageTerm <- TRUE
          if(length(vars) == 1L) scale <- scale / ncol(effects)
        }
        if(length(numVars)) scale <- scale * prod(unlist(lv[numVars]))
      }

      selected <- rep(TRUE, nrow(cells))
      if(length(numVars)){
        for(fv in intersect(names(lv), facVars)){
          if(!all(lv[[fv]] %in% cells[[fv]])) stop("Unknown levels for term '", term, "'.", call.=FALSE)
          selected <- selected & cells[[fv]] %in% lv[[fv]]
        }
      }else if(!is.null(lv)){
        if(iRow %in% classifyRows || isFixed){
          labels <- list(.mmes_cell_labels(cells, if(iRow %in% classifyRows) classifyVars else facVars))
        }else{
          main <- rep(rownames(effects), times=ncol(effects))
          labels <- list(main)
          if(ncol(effects) > 1L){
            coordinate <- rep(colnames(effects), each=nrow(effects))
            labels <- c(labels, list(coordinate, paste(coordinate, main, sep=":"),
                                     paste(main, coordinate, sep=":")))
          }
        }
        unknown <- setdiff(as.character(lv), unlist(labels, use.names=FALSE))
        if(length(unknown)){
          stop("Unknown levels for term '", term, "': ", paste(unknown, collapse=", "), call.=FALSE)
        }
        selected <- Reduce(`|`, lapply(labels, function(label) label %in% as.character(lv)))
      }
      margin <- .mmes_cell_weights(cells, rows, include, averageTerm, weights, selected)
      if(isFixed) margin <- margin %*% design
      D[, w] <- scale * margin
    }
    resolvedLevels <- Filter(Negate(is.null), termLevels)
    if(length(average)) resolvedLevels$average <- c(resolvedLevels[["average"]], average)
  }else{ }# user has provided D as a matrix to do direct multiplication
  ## calculate predictions and standard errors
  if(identical(object$engine, "direct")){
    if(length(dim(D)) != 2L || ncol(D) != nrow(object$bu)){
      stop("Prediction contrasts must have one column per fitted coefficient.", call.=FALSE)
    }
    sparseD <- to_sparse(as(D, "dMatrix"))
    if(any(!is.finite(sparseD@x))){
      stop("Prediction contrasts must be finite.", call.=FALSE)
    }
  }
  .mmes_check_estimable_fixed(object, D)
  nFixed <- nrow(object$b)
  fixedOnly <- nFixed == ncol(D) ||
    !any(D[, seq.int(nFixed + 1L, ncol(D)), drop=FALSE] != 0)
  if(!is.null(object$fixedRank) || identical(object$engine, "direct")){
    .mmes_prediction_memory(object, nrow(D), fixedOnly, VarU, sed, pairwise,
                            maxMemoryMB, fullVcov)
  }
  bu <- object$bu
  predicted.value <- D %*% bu
  if(fullVcov){
    solveVcov <- .mmes_vcov_solver(object, maxMemoryMB)
    vcov <- solveVcov(D)
    pev <- if(PEV) vcov else NULL
    varU <- NULL
    samplingVcov <- NULL
    if(VarU){
      .mmes_varu_check(object)
      if(fixedOnly){
        varU <- matrix(0, nrow(D), nrow(D))
        samplingVcov <- vcov
      }else{
        randomD <- D
        if(nFixed) randomD[, seq_len(nFixed)] <- 0
        prior <- if(identical(object$engine, "direct")) solveVcov(randomD, prior=TRUE) else
          .mmes_prior_vcov(object, randomD)
        randomError <- solveVcov(randomD)
        varU <- prior - randomError
        varU <- (varU + t(varU))/2
        fixedD <- D
        if(nFixed < ncol(D)) fixedD[, seq.int(nFixed + 1L, ncol(D))] <- 0
        fixedSampling <- solveVcov(fixedD)
        samplingVcov <- fixedSampling + varU
      }
    }
    std.error <- sqrt(diag(vcov))
    pevDiagonal <- diag(vcov)
    varUDiagonal <- if(is.null(varU)) rep(NA_real_, nrow(D)) else diag(varU)
  }else{
    # Diagonals only: the k x k covariance matrices are never formed.
    solveDiagonal <- .mmes_diag_solver(object, maxMemoryMB)
    pevDiagonal <- solveDiagonal(D)
    std.error <- sqrt(pevDiagonal)
    varUDiagonal <- rep(NA_real_, nrow(D))
    if(VarU){
      .mmes_varu_check(object)
      if(fixedOnly){
        varUDiagonal <- rep(0, nrow(D))
      }else{
        randomD <- D
        if(nFixed) randomD[, seq_len(nFixed)] <- 0
        varUDiagonal <- solveDiagonal(randomD, prior=TRUE) - solveDiagonal(randomD)
      }
    }
    vcov <- pev <- varU <- samplingVcov <- NULL
  }
  predictionIds <- rownames(D)
  if(is.null(predictionIds)) predictionIds <- as.character(seq_len(nrow(D)))
  pvals <- data.frame(id=predictionIds, predicted.value=predicted.value[,1],
                      std.error=std.error, pev=pevDiagonal,
                      var.u=varUDiagonal)
  if(is.character(classify)){colnames(pvals)[1] <- classify}
  out <- list(pvals=pvals,D=D,vcov=vcov,PEV=pev,VarU=varU,
              sampling.vcov=samplingVcov,Dtable=Dtable,levels=resolvedLevels)
  if(!is.null(observedInfo)){
    out$observed <- list(classify=observedInfo$classify,
      observations=observedInfo$observations,
      randomTerms=observedInfo$randomTerms,
      weighting=paste0("observation-weighted fixed predictor within retained observed combinations; ",
        if(length(observedInfo$randomTerms)) "random contributions follow the returned Dtable" else
          "random contributions excluded"))
  }
  if(sed || !isFALSE(pairwise)){
    out <- c(out, .predict_comparisons(pvals, vcov, predictionIds, sed, pairwise,
                                       adjust, df, object, D))
  }
  return(out)
}

"print.predict.mmes"<- function(x, digits = max(3, getOption("digits") - 3), ...) {
  cat(blue(paste("
                 The predictions are obtained by averaging/aggregating across
                 the hypertable calculated from model terms constructed solely
                 from factors in the include sets. You can customize the model
                 terms used with the 'Dtable' argument.\n")
  ))
  cat(blue(paste("\n Head of predictions:\n")
  ))
  head(x$pvals,...)
}
