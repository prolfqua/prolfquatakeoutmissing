#' LM + group-mean imputation contrast analysis facade
#'
#' Fits prolfqua's \code{lm} facade
#' (\code{\link[prolfqua]{build_contrast_analysis}} with \code{method = "lm"}) and merges its
#' moderated contrasts with \code{\link{ContrastsMissing}}.
#'
#' Proteins without a fitted model get their contrasts filled in from the
#' group-mean imputation method (\code{\link{ContrastsMissing}}).
#' Registered as \code{method = "lm_missing"} for
#' \code{\link[prolfqua]{build_contrast_analysis}} when the package is loaded.
#'
#' @return An R6 class generator.
#' @export
#' @examples
#' istar <- prolfqua::sim_lfq_data(n_proteins = 30)
#' lfqdata <- prolfqua::LFQData$new(istar$data, istar$config)
#' lfqdata$rename_response("transformedIntensity")
#' contrasts <- c("A_vs_Ctrl" = "group_A - group_Ctrl")
#' fa <- ContrastsLMMissingFacade$new(lfqdata, "~ group_", contrasts)
#' head(fa$get_contrasts())
#' fa$to_wide()
#' fa <- prolfqua::build_contrast_analysis(lfqdata, "~ group_", contrasts, method = "lm_missing")
ContrastsLMMissingFacade <- R6::R6Class(
  "ContrastsLMMissingFacade",
  inherit = prolfqua::ContrastsFacadeBase,
  public = list(
    #' @description
    #' initialize
    #' @param lfqdata LFQData object
    #' @param modelstr model formula string (e.g. "~ group_")
    #' @param contrasts named character vector of contrasts
    #' @param weights column names whose product gives the per-observation weights (default: the child count
    #'   times the identification confidence, like prolfqua's \code{lm} facade). Pass \code{NULL} for unweighted.
    initialize = function(
      lfqdata,
      modelstr,
      contrasts,
      weights = c(lfqdata$nr_children_col(), lfqdata$get_config()$identification_confidence)
    ) {
      private$.setup(lfqdata, contrasts, "lm_missing", modelstr)
      lm_fa <- prolfqua::build_contrast_analysis(
        lfqdata,
        modelstr,
        contrasts,
        method = list(name = "lm", weights = weights)
      )
      self$model <- lm_fa$model
      missing_contrast <- ContrastsMissing$new(lfqdata, contrasts = contrasts)
      self$contrast <- prolfqua::merge_contrasts_results(lm_fa$contrast, missing_contrast)
    },
    #' @description get \code{\link[prolfqua]{ContrastsPlotter}} built from the stamped
    #'   facade output (so model_name is the facade key, not the merged leg names)
    #' @param fc_threshold fold change threshold
    #' @param fdr_threshold FDR threshold
    get_plotter = function(fc_threshold = 1, fdr_threshold = 0.1) {
      prolfqua::ContrastsPlotter$new(
        self$get_contrasts(),
        feature_id = self$contrast$feature_id,
        fc_threshold = fc_threshold,
        volcano = list(
          list(score = "p.value", thresh = fdr_threshold),
          list(score = "FDR", thresh = fdr_threshold)
        ),
        score = list(list(score = "statistic", thresh = 5))
      )
    }
  )
)
