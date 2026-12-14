### intervention_match.R --- 
#----------------------------------------------------------------------
## Author: Thomas Alexander Gerds
## Created: apr 23 2026 (16:09) 
## Version: 
## Last-Updated: Dec 14 2026 (14:05) 
##           By: Johan Sebastian Ohlendorff
##     Update #: 34
#----------------------------------------------------------------------
## 
### Commentary: 
#
### Change Log:
#----------------------------------------------------------------------
## 
### Code:
##' Check adherence to a regime
##'
##' This function is used internally. It builds the \code{intervention_match} matrix for a regime,
##' where each row corresponds to an individual and each column corresponds to a
##' treatment node. A matrix entry is 1 if the observed treatment matches the regime-prescribed
##' treatment at that node, and 0 otherwise. 
##' The function is
##' called by \code{\link{regime}} when \code{\link{prepare_rtmle_data}} has
##' already been run, and by \code{\link{run_rtmle}} if the matrix is still
##' missing at estimation time. 
##' @title Check adherence to a regime
##' @param x An \code{rtmle} object as returned by \code{\link{rtmle_init}}.
##' @param regime_name Name of the regime to check.
##' @return The modified \code{rtmle} object.
##' @seealso \code{\link{regime}}, \code{\link{prepare_rtmle_data}},
##'   \code{\link{run_rtmle}}, \code{\link{plot_adherence}}
##' @examples
##' x <- rtmle_init(time_grid = 0:2, name_id = "id", name_outcome = "Y")
##' x$prepared_data <- data.table::data.table(
##'     id = 1:4,
##'     A_0 = factor(c("1", "1", "0", "1"), levels = c("0", "1")),
##'     A_1 = factor(c("1", "0", "0", "1"), levels = c("0", "1")))
##' x <- regime(x, name = "Always_A",
##'               intervention = data.frame(time_node = x$intervention_nodes,
##'                                         A = factor("1", levels = c("0", "1"))))
##' x$regimes$Always_A$intervention_match <- NULL
##' x <- intervention_match(x, "Always_A")
##' x$regimes$Always_A$intervention_match
##' @export
##' @author Thomas A. Gerds <tag@@biostat.ku.dk>
intervention_match <- function(x,regime_name){
    if (isTRUE(x$continuous_time)) return(continuous_intervention_match(x, regime_name))
    variable <- time_node <- value <- NULL
    N <- NROW(x$prepared_data)
    # define a matrix which indicates if the intervention is followed
    # the matrix should have a row for each individual and a column for
    # each intervention node (time interval)
    #
    intervention_table <- na.omit(x$regimes[[regime_name]]$intervention_table)
    if (
        N>0 && 
        # no need to redo this operation ever
        length(intervention_match <- x$regimes[[regime_name]]$intervention_match) == 0
    ){
        intervention_match <- matrix(0,ncol = length(unique(intervention_table$time_node)),nrow = N)
        # temporary colnames
        colnames(intervention_match) <- paste0("time_node_",unique(intervention_table$time_node))
        # prepare vector of colnames that are passed on
        intervention_match_names <- vector("character",NCOL(intervention_match))
        names(intervention_match_names) <- colnames(intervention_match)
        previous <- rep(1,N)
        for(k in x$intervention_nodes){
            current_intervention <- intervention_table[
                time_node == k & !is.na(value)
            ]
            intervention_variables <- current_intervention[["variable"]]
            if(!(all(intervention_variables%in%names(x$prepared_data)))){
                stop(paste0("The following variables mentioned by regime '",regime_name,"' are not in x$prepared_data: ",paste(setdiff(intervention_variables,names(x$prepared_data)),collapse = ", ")))
            }
            if (length(intervention_variables)>0){
                intervention <- evaluate_intervention(
                    regime = x$regimes[[regime_name]],
                    data = x$prepared_data,
                    intervention_table = intervention_table,
                    time_node = k
                )
                for (v in 1:length(intervention_variables)){
                    # when there are multiple intervention variables
                    # all observed values must match
                    observed_values <- x$prepared_data[[intervention_variables[[v]]]]
                    intervened_values <- intervention$data[[intervention_variables[[v]]]]
                    current_match <- as.character(observed_values) == as.character(intervened_values)
                    current_match[is.na(current_match)] <- FALSE
                    intervention_match[,paste0("time_node_",k)] <- previous <-
                        previous * current_match
                    # when there are multiple treatment variables we paste-collapse the names
                }
                intervention_match_names[paste0("time_node_",k)] <- paste0(intervention_variables,collapse = ",")
            }
            # else{
                # NO INTERVENTION AT THAT NODE
            #}
        }
        ## the intervention_match matrix has one column per time point
        colnames(intervention_match) <- as.character(intervention_match_names)
        x$regimes[[regime_name]]$intervention_match <- intervention_match
    }
    x
}


######################################################################
### intervention_match.R ends here
