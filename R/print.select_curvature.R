#' @title Print the Results from Selecting the Number of Archetypes Using the Simple Curvature Method
#'
#' @description
#' `r lifecycle::badge("experimental")`
#'
#' Prints the selection table from a `SAGEE_curvature` object, along with the selected number of archetypes.
#'
#' @param x An object of class `SAGEE_curvature`, as returned by [select_curvature()].
#' @param digits The number of decimal places used for the criterion, improvement, and curvature ratio.
#' @param ... Not used.
#'
#' @details
#' The selected number of archetypes is marked with an asterisk. Curvature ratios shown as "-" are not available, and so the corresponding numbers of archetypes were not considered for selection; see [select_curvature()] for more information.
#'
#' @return The object `x`, invisibly.
#'
#' @seealso
#' [select_curvature()]
#'
#' @author
#' Francis K. C. Hui \email{fhui28@gmail.com}
#'
#' @export
#' @md
print.SAGEE_curvature <- function(x, 
                                  digits = 2, 
                                  ...) {
    selection_table <- x$selection_table
    selected <- (selection_table$num_archetypes == x$selected_num_archetypes)
    
    #' Format the numeric columns, with missing values shown as "-"
    for(cw_column in c("criterion", "improvement", "curvature")) {
        values <- selection_table[[cw_column]]
        selection_table[[cw_column]] <- ifelse(is.na(values), "-", formatC(values, digits = digits, format = "f"))
        }
    selection_table$selected <- ifelse(selected, "*", "")
    names(selection_table) <- c(num_archetypes = "Archetypes", 
                                smallest_archetype = "Smallest size", 
                                criterion = "Criterion", 
                                improvement = "Improvement", 
                                curvature = "Curvature", 
                                selected = "")[names(selection_table)]
    
    cat("Selection of the number of archetypes by the curvature method\n\n")
    print(selection_table, row.names = FALSE, right = TRUE)
    cat("\nSelected number of archetypes:", x$selected_num_archetypes, "\n")
    
    return(invisible(x))
    }

