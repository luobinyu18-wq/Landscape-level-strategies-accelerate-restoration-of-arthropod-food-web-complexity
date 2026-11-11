


argv <- commandArgs(trailingOnly = TRUE)
if (length(argv)) stop("This frozen-study entry point takes no arguments; temperature is fixed at 5.7 C.")
script <- sub("^--file=", "", commandArgs()[grepl("^--file=", commandArgs())])
if (length(script) != 1L) stop("Run this entry point using Rscript.")
script <- gsub("~+~", " ", script, fixed = TRUE)
root <- dirname(normalizePath(script, mustWork = TRUE))
output <- file.path(root, "results")
dir.create(output, showWarnings = FALSE)

x <- read.csv(file.path(root, "inputs/study/plot_guild_inputs.csv"),
              check.names = FALSE, stringsAsFactors = FALSE,
              colClasses = c(plot = "character", Group = "character", MetabolicType = "character"))
met <- read.csv(file.path(root, "inputs/study/metabolic_coefficients.csv"),
                check.names = FALSE, stringsAsFactors = FALSE)
checks <- list()
check <- function(name, observed, expected, ok) {
  checks[[length(checks) + 1L]] <<- data.frame(check = name,
    observed = as.character(observed), expected = as.character(expected),
    status = if (isTRUE(ok)) "PASS" else "FAIL")
  if (!isTRUE(ok)) stop(name, ": observed ", observed, "; expected ", expected)
}
required <- c("plot", "source_row", "Group", "BroadCategory", "MetabolicType",
              "role", "MassMean", "PropN", "Biomass")
check("required_input_columns", paste(setdiff(required, names(x)), collapse = ";"),
      "none missing", all(required %in% names(x)))
required_met <- c("MetabolicType", "Reference", "a", "PerMass_Exponent", "E", "ln_i0_watt", "Boltzmann_eVK")
check("required_coefficient_columns", paste(setdiff(required_met, names(met)), collapse = ";"),
      "none missing", all(required_met %in% names(met)))
expected_plots <- c(paste0("AG-", 1:50), paste0("ED-", 1:10), paste0("NG-", 1:10))
check("exact_70_plot_coverage", length(unique(x$plot)), 70,
      setequal(unique(x$plot), expected_plots))
check("source_rows", nrow(x), 1909, nrow(x) == 1909L)
check("duplicate_plot_source_row", sum(duplicated(x[c("plot", "source_row")])), 0,
      !anyDuplicated(x[c("plot", "source_row")]))
check("duplicate_plot_group", sum(duplicated(x[c("plot", "Group")])), 0,
      !anyDuplicated(x[c("plot", "Group")]))
check("recognized_roles", paste(sort(unique(x$role)), collapse = ";"),
      "consumer;control;resource", setequal(unique(x$role), c("consumer", "control", "resource")))
check("coefficient_duplicate_keys", sum(duplicated(met$MetabolicType)), 0,
      !anyNA(met$MetabolicType) && !anyDuplicated(met$MetabolicType))
for (field in setdiff(required_met, c("MetabolicType", "Reference"))) {
  check(paste0("finite_coefficient_", field), sum(!is.finite(met[[field]])), 0,
        all(is.finite(met[[field]])))
}
check("per_mass_exponent_equals_a_minus_1", max(abs(met$PerMass_Exponent - (met$a - 1))),
      "less than 1e-12", max(abs(met$PerMass_Exponent - (met$a - 1))) < 1e-12)
check("Boltzmann_constant_matches_original", max(abs(met$Boltzmann_eVK - 0.0000862)), 0,
      all(met$Boltzmann_eVK == 0.0000862))

consumer <- x[x$role == "consumer", , drop = FALSE]
bio <- x[x$role != "control", , drop = FALSE]
check("consumer_records", nrow(consumer), 1279, nrow(consumer) == 1279L)
check("resource_records", sum(x$role == "resource"), 350, sum(x$role == "resource") == 350L)
check("excluded_control_records", sum(x$role == "control"), 280, sum(x$role == "control") == 280L)
check("control_biomass_is_zero", sum(x$Biomass[x$role == "control"] != 0), 0,
      all(x$Biomass[x$role == "control"] == 0))
check("consumer_group_union", length(unique(consumer$Group)), 29, length(unique(consumer$Group)) == 29L)
role_counts <- table(factor(x$plot, levels = expected_plots), x$role)
check("resources_per_plot", paste(range(role_counts[, "resource"]), collapse = ":"), "5:5",
      all(role_counts[, "resource"] == 5L))
check("controls_per_plot", paste(range(role_counts[, "control"]), collapse = ":"), "4:4",
      all(role_counts[, "control"] == 4L))
for (field in c("MassMean", "PropN", "Biomass")) {
  check(paste0("finite_consumer_", field), sum(!is.finite(consumer[[field]])), 0,
        all(is.finite(consumer[[field]])))
}
check("positive_consumer_biomass", sum(consumer$Biomass <= 0), 0, all(consumer$Biomass > 0))
check("biological_nitrogen_proportions", sum(!is.finite(bio$PropN) | bio$PropN < 0 | bio$PropN > 1),
      0, all(is.finite(bio$PropN) & bio$PropN >= 0 & bio$PropN <= 1))
idx <- match(consumer$MetabolicType, met$MetabolicType)
check("unmatched_consumer_metabolic_types", sum(is.na(idx)), 0, !anyNA(idx))
coef <- met[idx, , drop = FALSE]



temperature_c <- 5.7
consumer$MassMean_g <- 10^consumer$MassMean / 1000
check("finite_positive_body_mass_g", sum(!is.finite(consumer$MassMean_g) | consumer$MassMean_g <= 0),
      0, all(is.finite(consumer$MassMean_g) & consumer$MassMean_g > 0))
consumer$coefficient_reference <- coef$Reference
consumer$a <- coef$a
consumer$PerMass_Exponent <- coef$PerMass_Exponent
consumer$E <- coef$E
consumer$ln_i0_watt <- coef$ln_i0_watt
consumer$Boltzmann_eVK <- coef$Boltzmann_eVK
consumer$temperature_c <- temperature_c
consumer$T_Kelvin <- 273.15 + temperature_c
consumer$Metabolism_perBiomass_ln <- consumer$ln_i0_watt +
  consumer$PerMass_Exponent * log(consumer$MassMean_g) -
  consumer$E * (1 / (0.0000862 * consumer$T_Kelvin))
consumer$Metabolism_Wg <- exp(consumer$Metabolism_perBiomass_ln)
consumer$efficiencies <- round(plogis(0.471 * consumer$PropN * 100 - 2.097), 2)
check("finite_positive_metabolic_rates", sum(!is.finite(consumer$Metabolism_Wg) | consumer$Metabolism_Wg <= 0),
      0, all(is.finite(consumer$Metabolism_Wg) & consumer$Metabolism_Wg > 0))

reference_09 <- exp(coef$ln_i0_watt + coef$PerMass_Exponent *
  log(10^consumer$MassMean / 1000) - coef$E / (.0000862 * (273.15 + 5.7)))
check("rate_max_abs_difference_vs_09_formula", max(abs(consumer$Metabolism_Wg - reference_09)),
      "less than 1e-12", max(abs(consumer$Metabolism_Wg - reference_09)) < 1e-12)
eta <- 0.471 * bio$PropN * 100 - 2.097
bio$efficiencies <- round(plogis(eta), 2)
check("assimilation_rounding_matches_original_exp_formula",
      max(abs(bio$efficiencies - round(exp(eta) / (1 + exp(eta)), 2))), 0,
      all(bio$efficiencies == round(exp(eta) / (1 + exp(eta)), 2)))

summary_rows <- lapply(expected_plots, function(p) {
  z <- consumer[consumer$plot == p, , drop = FALSE]
  data.frame(plot = p, consumer_records = nrow(z), resource_records = role_counts[p, "resource"],
             excluded_control_records = role_counts[p, "control"], temperature_c = temperature_c,
             min_metabolism_Wg = min(z$Metabolism_Wg), max_metabolism_Wg = max(z$Metabolism_Wg))
})
write.csv(consumer, file.path(output, "study_metabolism.csv"), row.names = FALSE, na = "")
write.csv(bio[c("plot", "source_row", "Group", "role", "PropN", "efficiencies")],
          file.path(output, "study_assimilation_efficiencies.csv"), row.names = FALSE, na = "")
write.csv(do.call(rbind, summary_rows), file.path(output, "study_metabolism_by_plot.csv"), row.names = FALSE)
write.csv(do.call(rbind, checks), file.path(output, "study_validation.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(output, "study_session_info.txt"))
message("Reconstituted rates for 1279 consumer records across 70 plots. No energy-flux result was calculated or replaced.")
