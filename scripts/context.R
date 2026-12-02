suppressPackageStartupMessages({
    library(here)
    library(tidyverse)
})

# ---------------------------------------------------------------------------- #
# Preset variables

REF_CPG <- 27660298 # Autosomal CpGs
NIND <- 3202   # N-1kGP samples

# Population metadata for plotting
meta <- read_tsv(
    here("dataset", "1kGP_NYGC_highCov", "igsr-1000-genomes-30x-on-grch38-samples.tsv"),
    show_col_types = FALSE
) |>
    select(sample = `Sample name`, superpopulation = `Superpopulation code`)

flag_cols <- c("hom_created", "classification", "de_novo", "offset_cpg", "genotype")
pop_order <- c("AFR", "AMR", "EAS", "EUR", "SAS", "EUR,AFR", "all")
pop_levels <- c("AFR", "AMR", "EAS", "EUR", "SAS")


# pal_superpopulation <- c(
#     AFR = "#0072B2",
#     AMR = "#E69F00",
#     EAS = "#009E73",
#     EUR = "#D55E00",
#     SAS = "#CC79A7"
#     )

# pal_superpopulation <- c(
#     AFR = "#145A76FF",
#     AMR = "#FED105FF",
#     EAS = "#6CA167FF",
#     EUR = "#E27B0CFF",
#     SAS = "#1E1719FF"
# )

pal_superpopulation <- c(
    AFR = "#56B4E9",
    AMR = "#F0E442",
    EAS = "#009E73",
    EUR = "#E69F00",
    SAS = "#000000"
)

