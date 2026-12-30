#' @title Select the Number of Archetypes by the Simple Curvature Method
#'
#' @description
#' `r lifecycle::badge("experimental")`
#'
#' Fits a sequence of species archetype generalized estimating equation (SAGEE) models and selects the number of archetypes using the simple curvature ratio
#'
#' \deqn{
#' C_g = \frac{J_{g-1} - J_g}{J_g - J_{g+1}},
#' }
#'
#' where \eqn{J_g = -2 \ell_g} and \eqn{\ell_g} denotes the SAGEE pseudo-log-likelihood for a model with \eqn{g} archetypes. The selected number of archetypes is the value of \eqn{g} with the largest curvature ratio.
#'
#' @param candidate_archetypes An increasing integer vector containing the candidate numbers of archetypes. At least three consecutive candidate values are required, or four if `num_splitmerge` is supplied.
#' @param num_splitmerge Either `NULL` (the default), in which case SAGEE is fitted once for each candidate value and the curvature method is applied directly, or a positive integer specifying the maximum number of additional starting groupings tried for each candidate value in each of the split and merge passes; see Details for more information.
#' @param trace Logical value indicating whether progress messages should be printed.
#' @param ... Arguments passed to [SAGEE()]. Among other arguments, the `num_archetypes` argument must *not* be supplied because it is set internally from `candidate_archetypes`.
#'
#' @details
#' See Zhang et al., (2017) for the (very simple!) idea and mathematical principles underlying the curvature method for selecting the number of clusters.
#' 
#' For more complex data though, [SAGEE()] may converge to a poor local solution for some of the candidate values, and the curvature ratio can be very sensitive to this. Supplying a positive integer to `num_splitmerge` is one attempt to try and tackle this problem, in which case two "passes" are performed after the above initial fits:
#' \enumerate{
#'   \item A *forward* pass from the smallest to the largest values in `candidate_archetypes`, where a SAGEE with \eqn{g} archetypes is refitted using starting groupings obtained by splitting an archetype from the previous fit with \eqn{g-1} archetypes into two. Each split is based on applying k-medoids to the species-specific coefficients.
#'   \item A *backward* pass from the largest to the smallest values in `candidate_archetypes`, where SAGEE with \eqn{g} archetypes is refitted using starting groupings obtained by merging two of the archetypes in the fit with \eqn{g+1} archetypes. The pairs which are most similar, while accounting for their sizes, are tried first.
#'   }
#' In each of the passes, a refit replaces the existing fit only if it has a larger pseudo-log-likelihood. Needless to say, computationally the above can take much longer than the default, and (so) we recommend using it in conjunction with setting `working_correlation_control = list(cor_type = "independence")"` in [SAGEE()]. But the hope is that it will lead to a more stable and confident choice for the selected number of archetypes. 
#'
#' Note by construction of the method, the first and last candidate values are not considered for selection. If `num_splitmerge` is supplied, then the second largest candidate value is also not considered, since the fit at the largest value is only improved by the forward pass and this can inflate the curvature ratio next to it. Therefore, please ensure that the "desired" selected number of archetypes is not at the boundary of the candidate values.
#'
#' @return A list containing the following elements (not necessarily in order):
#' \itemize{
#'   \item \code{call} The matched function call.
#'   \item \code{selected_num_archetypes} The selected number of archetypes.
#'   \item \code{selection_table} A data frame summarizing the results, including the number of archetypes, pseudo-log-likelihood, criterion, improvement, and curvature ratio.
#'   \item \code{selected_fit} The fitted SAGEE model corresponding to the selected number of archetypes.
#'   \item \code{start_groupings} A list containing the starting groupings which led to the fit for each candidate number of archetypes. These can be passed to the `start_groupings` argument of [SAGEE()] to refit the models. Note if `num_splitmerge` is supplied, then re-running the call in `selected_fit` without these may lead to a different (poorer) fit.
#' }
#'
#'
#' @references
#' Zhang, Y., Mandziuk J, Quek C. H., and Goh, B.W. (2017).
#' Curvature-based method for determining the number of clusters
#' \emph{Information Sciences}.
#' \doi{10.1016/j.ins.2017.05.024}
#'
#' @seealso
#' [SAGEE()], [summary.sagee()]
#'
#' @author
#' Francis K. C. Hui \email{fhui28@gmail.com}
#'
#' @importFrom cluster pam
#' @importFrom utils combn
#' @export
#' @md
select_curvature <- function(...,
                             candidate_archetypes,
                             num_splitmerge = NULL,
                             trace = TRUE) {

    ##---------------------------------
    #' # Validate candidate values
    ##---------------------------------
    if(!is.numeric(candidate_archetypes) || length(candidate_archetypes) < 3 || any(candidate_archetypes != as.integer(candidate_archetypes)))
        stop("candidate_archetypes must contain at least three ", "positive integers in consecutive order.")

    candidate_archetypes <- as.integer(candidate_archetypes)
    if(any(diff(candidate_archetypes) != 1))
        stop("candidate_archetypes must contain consecutive integers.")

    sagee_args <- list(...)
    if("num_archetypes" %in% names(sagee_args))
        stop("Do not supply num_archetypes through ...")

    if(!is.null(num_splitmerge)) {
        if(!is.numeric(num_splitmerge) || length(num_splitmerge) != 1 || num_splitmerge < 1 || num_splitmerge != as.integer(num_splitmerge))
            stop("num_splitmerge must either be NULL or a positive integer.")
        if(length(candidate_archetypes) < 4)
            stop("candidate_archetypes must contain at least four consecutive integers when num_splitmerge is supplied.")
        if(any(c("start_alpha", "start_beta", "start_groupings") %in% names(sagee_args)))
            stop("start_alpha, start_beta, and start_groupings can not be supplied when num_splitmerge is supplied.")
        }
    
    
    ##---------------------------------
    #' # Fit candidate models
    ##---------------------------------
    fits <- lapply(candidate_archetypes, function(g) {
        if(trace)
            message("Fitting SAGEE with ", g, " archetypes...")

        do.call(SAGEE, c(sagee_args, list(num_archetypes = g)))
        })

    names(fits) <- paste0("archetype", candidate_archetypes)

    
    if(!is.null(num_splitmerge)) {
        species_specific_alpha <- fits[[1]]$species_specific_alpha # These do not depend on the number of archetypes and so can be pulled from any of the fits
        
        #' Refit SAGEE from each starting grouping, and return the best fit including the existing one. 
        .improve_fit <- function(fit, all_starts) {
            for(cw_start in all_starts) {
                new_fit <- try(do.call(SAGEE, c(sagee_args, 
                                                list(num_archetypes = length(fit$archetype_sizes), 
                                                     start_groupings = cw_start))), 
                               silent = TRUE)
                
                if(!inherits(new_fit, "try-error") && new_fit$pseudo_logLik > fit$pseudo_logLik)
                    fit <- new_fit
                }
            
            return(fit)
            }
        
        #' ## Perform the split pass
        #' Starting groupings obtained by splitting each of the largest archetypes in two. Robust K-medoids are used since the species-specific coefficients can be extreme e.g., due to separation with binary responses
        .split_archetypes <- function(fit) {
            to_split <- order(fit$archetype_sizes, decreasing = TRUE) # Order by size, largest first
            to_split <- to_split[fit$archetype_sizes[to_split] >= 4] # Only consider archetypes with at least 4 species
              
            out2 <- lapply(to_split[1:(min(num_splitmerge, length(to_split)))], function(j) {
                out <- as.vector(fit$species_groupings)
                Ind <- which(out == j)
                split_fit <- cluster::pam(species_specific_alpha[Ind, , drop = FALSE], k = 2, metric = "manhattan")
                out[Ind[split_fit$clustering == 2]] <- length(fit$archetype_sizes) + 1
                return(out)
                })
            
            return(out2)
            }
        for(l in 2:length(fits)) {
            if(trace)
                message("Forward pass: splitting to obtain ", candidate_archetypes[l], " archetypes...")
            fits[[l]] <- .improve_fit(fit = fits[[l]], 
                                      all_starts = .split_archetypes(fits[[l - 1]]))
            }

        #' ## Perform the merge pass
        #' Starting groupings obtained by merging pairs of archetypes, based on centered linear predictors (since any shift is absorbed by the species-specific intercepts)
        .merge_archetypes <- function(fit) {
            sizes <- fit$archetype_sizes
            pairs <- utils::combn(length(sizes), 2) # Find all pairs of archetypes to merge
            
            centered_lp <- scale(fit$archetype_linear_predictor, center = TRUE, scale = FALSE)
            cost <- apply(pairs, 2, function(p) prod(sizes[p]) / sum(sizes[p]) * mean((centered_lp[, p[1]] - centered_lp[, p[2]])^2)) # Adjust by the sizes of the two archetypes being merged
            
            out2 <- lapply(order(cost)[1:min(num_splitmerge, ncol(pairs))], function(l) {
                out <- as.vector(fit$species_groupings)
                out[out == pairs[2, l]] <- pairs[1, l]
                return(match(out, sort(unique(out)))) # Relabel as 1, 2, ...
                })
            
            return(out2)
            }
        for(l in (length(fits) - 1):1) {
            if(candidate_archetypes[l] == 1) # Only one grouping is possible
                next;
            if(trace)
                message("Backward pass: merging to obtain ", candidate_archetypes[l], " archetypes...")
            fits[[l]] <- .improve_fit(fit = fits[[l]], 
                                      all_starts = .merge_archetypes(fits[[l + 1]]))
            }
        
        rm(.merge_archetypes, .split_archetypes)
        }
    
    
    #' ## Calculate the criterion
    criterion <- sapply(fits, function(x) { -2 * x$pseudo_logLik })
    # criterion_perspecies <- sapply(fits, function(x) { -2 * x$pseudo_logLik_perspecies })
    improvement <- -diff(criterion)
    names(improvement) <- paste0(candidate_archetypes[-length(candidate_archetypes)], "_to_", candidate_archetypes[-1])
    curvature <- improvement[-length(improvement)] / improvement[-1]
    if(!is.null(num_splitmerge)) {
        curvature[length(curvature)] <- NA
        if(all(is.na(curvature)))
            stop("No curvature ratios could be calculated. Please consider a wider range of candidate_archetypes.")
        }
    
    curvature_archetypes <- candidate_archetypes[2:(length(candidate_archetypes) - 1)]
    selected_num_archetypes <- curvature_archetypes[which.max(curvature)]
    selected_fit_index <- match(selected_num_archetypes, candidate_archetypes)
    selected_fit <- fits[[selected_fit_index]]

    ##---------------------------------
    #' # Wrap up and create summary table
    ##---------------------------------
    selection_table <- data.frame(num_archetypes = candidate_archetypes,
                                  smallest_archetype = as.vector(sapply(fits, function(x) min(x$archetype_sizes))),
                                  criterion = criterion,
                                  improvement = c(NA, improvement),
                                  curvature = c(NA, curvature, NA),
                                  row.names = NULL)

    # Fix the call of the final selected fit to mimick the call to SAGEE()
    selected_call <- match.call() 
    selected_call[[1]] <- quote(SAGEE)
    selected_call$candidate_archetypes <- NULL
    selected_call$trace <- NULL
    selected_call$num_splitmerge <- NULL
    selected_call$num_archetypes <- selected_num_archetypes
    selected_fit$call <- selected_call
    rm(selected_call)
    
    out <- list(call = match.call(),
                selected_num_archetypes = selected_num_archetypes,
                selection_table = selection_table,
                selected_fit = selected_fit,
                start_groupings = lapply(fits, function(x) x$start_groupings))
    
    class(out) <- "SAGEE_curvature"
    return(out)
    }
