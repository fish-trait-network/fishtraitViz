## Labels and units of the traits, used for display only. The csv files and links
## use the original names.
##
## name: trait name without log(), see short_trait
## unit: unit on the natural scale, based on Table S1; empty if the trait has no
##       unit or (marked with ?) if it is not clear from Table S1
trait_info <- as.data.frame(matrix(c(
  "age_max",              "Maximum age",                                "years",
  "age_maturity",         "Age at 50% maturity",                        "years",
  "length_max",           "Maximum length",                             "cm",
  "length_infinity",      "Asymptotic length (Linf)",                   "cm",
  "length_maturity",      "Length at 50% maturity",                     "cm",
  "weight_infinity",      "Asymptotic weight (Winf)",                   "g",
  "growth_coefficient",   "Von Bertalanffy growth coefficient (K)",     "per year",
  "natural_mortality",    "Natural mortality (M)",                      "per year",
  "fecundity",            "Annual fecundity",                           "eggs per year",
  "offspring_size",       "Offspring size",                             "",  # ?
  "phi",                  "Log excess lifetime reproductive rate (phi)", "",
  "trophic_level",        "Trophic level",                              "",
  "temperature",          "Temperature",                                "\u00b0C",
  "aspect_ratio",         "Caudal fin aspect ratio",                    "",
  "consumption",          "Individual consumption (standardised)",      "g per day",
  "QB",                   "Consumption/biomass ratio (Q/B)",            "per year",
  "stomach",              "Daily food load/capacity ratio",             "",
  "ED",                   "Energy density (wet weight)",                "kJ/g",
  "Omega_3",              "Omega-3 fatty acid concentration",           "",  # ?
  "RMR1kg15deg",          "Resting metabolic rate (1 kg, 15 \u00b0C)",  "",  # ?
  "MMR1kg15deg",          "Maximum metabolic rate (1 kg, 15 \u00b0C)",  "",  # ?
  "Gill_meanSA",          "Gill surface area",                          "",  # ?
  "Brain_percent",        "Brain mass",                                 "% of body mass",
  "MuscleFatfreeprotein", "Muscle protein mass",                        "% of body mass",
  "LiverHSI",             "Hepatosomatic index",                        "",  # ?
  "SwimSpeed",            "Swimming speed",                             "m/s",
  "Endurance",            "Swimming endurance",                         "s"
), ncol = 3, byrow = TRUE, dimnames = list(NULL, c("name", "label", "unit"))))

## Trait names without log(). Some traits are called log_x instead of log(x) in
## older database versions.
short_trait <- function(x) sub("^log\\((.*)\\)$|^log_(.*)$", "\\1\\2", x)

is_log_trait <- function(x) short_trait(x) != x

## Unit of each trait, empty if there is none
trait_unit <- function(x) {
  unit <- trait_info$unit[match(tolower(short_trait(x)),
                                tolower(trait_info$name))]
  ifelse(is.na(unit), "", unit)
}

## Label of each trait; the original name for traits that are not in trait_info.
##
## scale: "none" for the label only, or with the unit for values on the
##        "natural" scale or the "model" scale (starting with log for log traits)
trait_label <- function(x, scale = c("none", "natural", "model")) {
  scale <- match.arg(scale)
  label <- trait_info$label[match(tolower(short_trait(x)),
                                  tolower(trait_info$name))]
  label <- ifelse(is.na(label), short_trait(x), label)
  if (scale == "none") return(label)
  unit <- trait_unit(x)
  label <- paste0(label, ifelse(unit == "", "", paste0(" [", unit, "]")))
  if (scale == "model") label <- paste0(ifelse(is_log_trait(x), "log ", ""), label)
  label
}

## Choices for selectizeInput: shows the labels, returns the original names
trait_choices <- function(x) stats::setNames(x, trait_label(x))
