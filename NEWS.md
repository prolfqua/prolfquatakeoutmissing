# prolfquatakeoutmissing 0.1.4

* Requires prolfqua >= 1.13.0. `lm_missing` takes its `weights` in the method list, `method = list(name = "lm_missing", weights = NULL)`; a parameter it does not take is an error before fitting. Results are unchanged.

# prolfquatakeoutmissing 0.1.3

* Requires prolfqua >= 1.12.0, whose `merge_contrasts_results()` returns the merged table directly; `lm_missing` analyses carry prolfqua's analysis record (`settings()`, `provenance()`).

# prolfquatakeoutmissing 0.1.2

* Requires prolfqua >= 1.11.0 and follows its naming: `ContrastsMissing` and `lm_missing` results have the columns `estimate`, `model_name` and `avg_abundance` (were `diff`, `modelName`, `avgAbd`); the plot getter is `get_plotter()` (was `get_Plotter()`); `ContrastsMissing` has the field `feature_id` (was `subject_id`).
* `MissingHelpersContrasts$new(lfqdata, prob, weighted)` takes an `LFQData`, like prolfqua's `MissingHelpers$new()`, instead of a data table and its configuration.

# prolfquatakeoutmissing 0.1.1

* Requires prolfqua >= 1.10.0. `lm_missing` builds its linear model with `prolfqua::build_contrast_analysis(method = "lm")` instead of the strategy and contrast classes prolfqua no longer exports; results are unchanged.
* `lm_missing` weights by the child count times the identification confidence, like prolfqua 1.9.11's `lm` facade; with confidence 1 the results are unchanged.
* `ContrastsLMMissingFacade$new()` (`method = "lm_missing"`) takes `weights` and no further arguments, like prolfqua's `lm` facade; an argument it does not take is an error instead of being passed to `prolfqua::strategy_lm()`.
* Computes the contrasts of group means and the pooled variances with its own copies of `get_contrast()` and `poolvar()`, which prolfqua 1.9.5 deprecates.
* Requires prolfqua >= 1.9.5; examples and tests use its renamed simulator argument `n_proteins`.
* `lm_missing` registers with `needs = "aggregated"`, the name prolfqua 1.9.1 uses for facades on aggregated input; prolfqua 1.9.1 no longer accepts `"same"`. Earlier prolfqua versions treat both values alike.

# prolfquatakeoutmissing 0.1.0

* First version. Takes over `ContrastsMissing`, the `lm_missing` facade (`ContrastsLMMissingFacade`) and the group-mean imputation methods of `MissingHelpers` (now `MissingHelpersContrasts`), which were removed from prolfqua 1.9.0. Loading the package registers `method = "lm_missing"` for `prolfqua::build_contrast_analysis()`.
