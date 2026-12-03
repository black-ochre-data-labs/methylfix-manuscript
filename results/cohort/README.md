# Application of methylfix to 1000 Genomes cohort


- [Statistics reported by methylfix](#statistics-reported-by-methylfix)
  - [CpG content](#cpg-content)
  - [SNP content](#snp-content)
- [Use per-sample summaries to build cohort
  summary](#use-per-sample-summaries-to-build-cohort-summary)
- [Genetic impact on CpGs in 1KGP
  cohort](#genetic-impact-on-cpgs-in-1kgp-cohort)
- [CpG sharing within the 1KGP
  cohort](#cpg-sharing-within-the-1kgp-cohort)

## Statistics reported by methylfix

Below are values parsed directly from the methylfix log files.

### CpG content

The statistics below are all parsed from the methylfix log files for
each sample. Some samples were run a couple of times, hence why we use
distinct (values are identical - I’m just lazy to remove them ahead of
time).

``` r
# Total observed CpGs after MF in each sample
df_sample_total_cpgs <- read_table(
    here("dataset", "analyses", "methylfix-1kgp-nygc", "sample-cpgs.txt"),
    col_names = c("sample", "drop", "cpg_total"),
    show_col_types = FALSE
) |>
    select(-drop) |>
    mutate(sample = str_remove(basename(sample), "_methylfix.*")) |>
    distinct()

# Total 'actually' quantifiable in each sample
df_sample_quantifiable_cpgs <- read_table(
    here("dataset", "analyses", "methylfix-1kgp-nygc", "sample-quantifiable_cpgs.txt"),
    col_names = c("sample", "drop", "drop2", "cpg_quantifiable"),
    show_col_types = FALSE
) |>
    select(-drop, -drop2) |>
    mutate(sample = str_remove(basename(sample), "_methylfix.*")) |>
    distinct()

# Breakdown of CpG classification in each sample
sample_cpg_totals_mf <- read_table(
    here("dataset", "analyses", "methylfix-1kgp-nygc", "sample-cpg-classifications-formatted.txt"),
    col_names = c("sample", "count"),
    show_col_types = FALSE
) |>
    separate_wider_delim(cols = sample, delim = ":", names = c("sample", "type")) |>
    mutate(sample = str_remove(basename(sample), "_methylfix.*")) |>
    filter_out(type == "ambiguous") |>
    distinct() |>
    pivot_wider(names_from = type, values_from = count, names_prefix = "cpg_")

# CpG dynamics by sample
tmp <- c(
    here("dataset", "analyses", "methylfix-1kgp-nygc", "sample-created_hom.txt"),
    here("dataset", "analyses", "methylfix-1kgp-nygc", "sample-destroyed_hom.txt"),
    here("dataset", "analyses", "methylfix-1kgp-nygc", "sample-denovo_het.txt"),
    here("dataset", "analyses", "methylfix-1kgp-nygc", "sample-offset.txt")
) |>
    map(read_table, col_names = FALSE, show_col_types = FALSE)

df_cpg_created_hom <- tmp[[1]] |> 
    select(sample = X1, cpg_created_hom = X4) |>
    mutate(sample = str_remove(basename(sample), "_methylfix.*")) |>
    distinct()

df_cpg_destroyed_hom <- tmp[[2]] |> 
    select(sample = X1, cpg_destroyed_hom = X4) |>
    mutate(sample = str_remove(basename(sample), "_methylfix.*")) |>
    distinct()

df_cpg_denovo_het <- tmp[[3]] |> 
    select(sample = X1, cpg_denovo_het = X5) |>
    mutate(sample = str_remove(basename(sample), "_methylfix.*")) |>
    distinct()

df_cpg_offset <- tmp[[4]] |>
    select(sample = X1, cpg_offset = X3) |>
    mutate(sample = str_remove(basename(sample), "_methylfix.*")) |>
    distinct()

df_cpg_all_samples <- list(
    df_sample_total_cpgs, df_sample_quantifiable_cpgs, sample_cpg_totals_mf,
    df_cpg_created_hom, df_cpg_destroyed_hom, df_cpg_denovo_het, df_cpg_offset
) |>
    reduce(inner_join) |>
    left_join(meta) |>
    dplyr::select(sample, superpopulation, dplyr::everything())
```

    Joining with `by = join_by(sample)`
    Joining with `by = join_by(sample)`
    Joining with `by = join_by(sample)`
    Joining with `by = join_by(sample)`
    Joining with `by = join_by(sample)`
    Joining with `by = join_by(sample)`
    Joining with `by = join_by(sample)`

``` r
cpg_content_summarised <- df_cpg_all_samples |>
    summarise(
        across(
            dplyr::starts_with("cpg_"), 
            list(mean = mean, median = median, sd = sd),
            .names = "{.col}.{.fn}"
        ),
    ) |>
    pivot_longer(names_to = "measure", values_to = "values", dplyr::everything())
```

### SNP content

From the same log files we can get the SNP summaries.

``` r
# SNPs processed and their type
df_snp_counts <- read_table(
    here("dataset", "analyses", "methylfix-1kgp-nygc", "sample-snp-variant_counts-formatted.txt"),
    # col_names = c("sample", "count"),
    col_names = FALSE,
    show_col_types = FALSE
) |>
    mutate(
        X2 = str_remove_all(X2, ","),
        count = ifelse(is.na(X3), as.numeric(X2), X3),
        X2 = ifelse(as.character(count) == X2, "", X2)
    ) |>
    select(-X3) |>
    unite(col = X1, sep = " ", X1, X2) |>
    separate_wider_delim(
        cols = X1, 
        delim = ":", 
        names = c("sample", "snp_type"), 
        too_many = "merge"
    ) |>
    mutate(
        sample = str_remove(basename(sample), "_methylfix.*"),
        snp_type = str_remove(snp_type, ":"),
        snp_type = case_when(
            snp_type == "SNPs used" ~ "considered",
            snp_type == "Homozygous " ~ "homozygous",
            snp_type == "Heterozygous (standalone)" ~ "het_standalone",
            snp_type == "Heterozygous (consecutive)" ~ "het_consecutive"
        )
    ) |>
    distinct() |>
    pivot_wider(names_from = snp_type, values_from = count, names_prefix = "snp_")
```

    Warning: 6424 parsing failures.
    row col  expected    actual                                                                                                                                                file
      2  -- 3 columns 2 columns '/Users/alastairludington/Documents/tki/analysis/methylfix-manuscript/dataset/analyses/methylfix-1kgp-nygc/sample-snp-variant_counts-formatted.txt'
      4  -- 3 columns 5 columns '/Users/alastairludington/Documents/tki/analysis/methylfix-manuscript/dataset/analyses/methylfix-1kgp-nygc/sample-snp-variant_counts-formatted.txt'
      6  -- 3 columns 2 columns '/Users/alastairludington/Documents/tki/analysis/methylfix-manuscript/dataset/analyses/methylfix-1kgp-nygc/sample-snp-variant_counts-formatted.txt'
      8  -- 3 columns 5 columns '/Users/alastairludington/Documents/tki/analysis/methylfix-manuscript/dataset/analyses/methylfix-1kgp-nygc/sample-snp-variant_counts-formatted.txt'
     10  -- 3 columns 2 columns '/Users/alastairludington/Documents/tki/analysis/methylfix-manuscript/dataset/analyses/methylfix-1kgp-nygc/sample-snp-variant_counts-formatted.txt'
    ... ... ......... ......... ...................................................................................................................................................
    See problems(...) for more details.

    Warning: There was 1 warning in `mutate()`.
    ℹ In argument: `count = ifelse(is.na(X3), as.numeric(X2), X3)`.
    Caused by warning in `ifelse()`:
    ! NAs introduced by coercion

``` r
# Classification of SNPs
df_snp_classification_label <- read_table(
    here("dataset", "analyses", "methylfix-1kgp-nygc", "sample-snp-het_variant_classifications-formatted.txt"),
    col_names = c("sample", "count"),
    show_col_types = FALSE
) |>
    separate_wider_delim(cols = sample, delim = ":", names = c("sample", "type")) |>
    mutate(sample = str_remove(basename(sample), "_methylfix.*")) |>
    distinct() |>
    pivot_wider(names_from = type, values_from = count, names_prefix = "snp_")

df_snp_all_samples <- inner_join(df_snp_counts, df_snp_classification_label) |>
    left_join(meta) |>
    dplyr::select(sample, superpopulation, dplyr::everything())
```

    Joining with `by = join_by(sample)`
    Joining with `by = join_by(sample)`

``` r
df_snp_content_summarised <- df_snp_all_samples |>
     summarise(
         across(
             dplyr::starts_with("snp_"), 
             list(mean = mean, median = median, sd = sd),
             .names = "{.col}.{.fn}"
         ),
     ) |>
     pivot_longer(names_to = "measure", values_to = "values", dplyr::everything())
```

With that loaded, we can join the data and write to file.

``` r
# Write to file
df_snp_all_samples |> left_join(df_cpg_all_samples) |>
    write_csv(
        here("tables", "1kgp", "methylfix-snp_cpg_counts-all_samples.csv")
    )
```

    Joining with `by = join_by(sample, superpopulation)`

``` r
df_snp_content_summarised |>
    write_csv(
        here("tables", "1kgp", "methylfix-snp_content_summarised.csv")
    )

cpg_content_summarised |>
    write_csv(
        here("tables", "1kgp", "methylfix-cpg_content_summarised.csv")
    )
```

## Use per-sample summaries to build cohort summary

Below we used summary counts generated from the methylfix output TSV. We
sum different counts together to obtain different measures of CpG
activity etc…

e.g. sum all hom-create, and het denovo per-sample to get ‘created’
CpGs.

> NOTE: The counts below are estimated directly from the methylfix
> output. and represent the end state. Numbers reported below *may*
> differ to the values above slightly - e.g `n_hom_created` can differ
> if a homozygous SNP is adjacent to a heterozygous SNP. The homozygous
> SNP creates the CpG, the heterozygous SNP changes its status.

``` r
path_nygc <- here("dataset", "analyses", "methylfix-1kgp-nygc")
path_outdir <- here("results", "cohort", "tables")

# Summary by sample data
summary <- read_tsv(
    here(path_nygc, "1kgp-cpg-summary.tsv"),
    show_col_types = FALSE
)

# Grouping by combination of variables (hom_created, classification, denovo etc...)
# and obtained cohort wide summaries
observed <- summary |>
    summarise(
        n_samples = n_distinct(sample),
        n_rows = n(),
        cohort_sum = sum(n),
        per_sample_median = median(n),
        .by = all_of(flag_cols)
    )

# Combine the specification table with the data above so we end up with nice labels
# and ordering information.
combinations <- roles |>
    left_join(observed, by = flag_cols)
```

Next load in the CpG ‘loss’ file and re-summarise the per-sample
information. Essentially we use the CpG counts to obtain more nuanced
information about CpG dynamics by individual.

``` r
lost <- read_tsv(
    here(path_nygc, "1kgp-lost-cpg-summary.tsv"),
    col_types = cols(sample = col_character(), n = col_double()),
    show_col_types = FALSE
) |>
    rename(n_hom_destroyed = n)

# Per-sample metrics (i.e. summarise the summary further)
sample_metrics <- summary |>
    summarise(
        n_tsv = sum(n),
        n_hom_created = sum(n[hom_created & classification == "ignore" & genotype == "hom"]),
        n_het_confounding = sum(n[classification == "confounding"]),
        n_het_nonconfounding = sum(n[classification == "non-confounding"]),
        n_het_denovo_nonconfounding_quantifiable = sum(n[
            classification == "non-confounding" & de_novo & !offset_cpg
        ]),
        n_offset = sum(n[offset_cpg]),
        n_offset_nonconfounding = sum(n[classification == "non-confounding" & offset_cpg]), 
        n_core_strict = sum(n[classification == "ignore"]),
        n_core_relaxed = sum(n[
            classification == "ignore" |
                (classification == "non-confounding" & !offset_cpg)
        ]),
        n_ambiguous = sum(n[classification == "ambiguous"]),
        
        # New additions
        n_ref_unquant_annotated = sum(n[
            !de_novo & (
                classification %in% c("confounding", "ambiguous") | offset_cpg
            )
        ]),
        n_ref_quant_het = sum(n[
            classification == "non-confounding" & !de_novo & !offset_cpg
        ]),
        .by = sample
    ) |>
    left_join(lost, by = "sample") |>
    mutate(
        n_kept_hets = n_core_relaxed - n_core_strict,
        pct_hom_created = 100 * n_hom_created / REF_CPG,
        pct_hom_destroyed = 100 * n_hom_destroyed / REF_CPG,
        n_impacted = n_hom_created + n_hom_destroyed +
            n_het_confounding + n_het_nonconfounding + n_ambiguous,
        n_unquantifiable = n_hom_destroyed + n_het_confounding +
            n_ambiguous + n_offset_nonconfounding,
        n_quantifiable_absent = n_hom_created +
            n_het_denovo_nonconfounding_quantifiable,
        pct_impacted = 100 * n_impacted / REF_CPG,
        pct_unquantifiable = 100 * n_unquantifiable / REF_CPG,
        pct_quantifiable_absent = 100 * n_quantifiable_absent / REF_CPG,
        
        # New addition
        n_ref_unquantifiable = n_hom_destroyed + n_ref_unquant_annotated,
    ) |>
    left_join(meta, by = "sample") |>
    arrange(sample)
```

Below we calculate some means/medians for the manuscript and to
accompany the figure below.

``` r
cpgs_impacted_avg_stats <- meta |>
    left_join(sample_metrics) |>
    select(sample, superpopulation, n_impacted, n_unquantifiable, n_quantifiable_absent, n_ref_quant_het) |>
    summarise(across(starts_with("n_"), list(mean = mean, median = median))) |>
    pivot_longer(names_to = "measure", values_to = "values", everything()) |>
    mutate(
        description = case_when(
            str_detect(measure, "impacted") ~ "Total impacted CpGs",
            str_detect(measure, "unquantifiable") ~ "Unquantifiable CpGs",
            str_detect(measure, "ref") ~ "Quantifiable heterozygous reference CpGs",
            .default = "Quantifiable CpGs absent from the reference"
        )
    )
```

    Joining with `by = join_by(sample, superpopulation)`

``` r
cpgs_impacted_avg_stats |>
    gt() |> 
    as_raw_html()
```

<div id="nehngyknsz" style="padding-left:0px;padding-right:0px;padding-top:10px;padding-bottom:10px;overflow-x:auto;overflow-y:auto;width:auto;height:auto;">
  &#10;  

| measure | values | description |
|:---|---:|:---|
| n_impacted_mean | 1129003.83 | Total impacted CpGs |
| n_impacted_median | 1075567.50 | Total impacted CpGs |
| n_unquantifiable_mean | 842243.89 | Unquantifiable CpGs |
| n_unquantifiable_median | 799395.00 | Unquantifiable CpGs |
| n_quantifiable_absent_mean | 260244.25 | Quantifiable CpGs absent from the reference |
| n_quantifiable_absent_median | 257959.50 | Quantifiable CpGs absent from the reference |
| n_ref_quant_het_mean | 26515.68 | Quantifiable heterozygous reference CpGs |
| n_ref_quant_het_median | 25114.00 | Quantifiable heterozygous reference CpGs |

</div>

Breaking things down by population.

``` r
 meta |>
    left_join(sample_metrics) |>
    select(
        sample, superpopulation, 
        n_impacted, pct_impacted,
        n_unquantifiable, pct_unquantifiable,
        n_quantifiable_absent, pct_quantifiable_absent
    ) |>
    summarise(
    n = n(),
    across(
      starts_with(c("n_", "pct_")),
      list(mean = mean, median = median)
    ),
    .by = superpopulation
  ) |>
    gt() |> 
    as_raw_html()
```

    Joining with `by = join_by(sample, superpopulation)`

<div id="wjeafxelpp" style="padding-left:0px;padding-right:0px;padding-top:10px;padding-bottom:10px;overflow-x:auto;overflow-y:auto;width:auto;height:auto;">
  &#10;  

| superpopulation | n | n_impacted_mean | n_impacted_median | n_unquantifiable_mean | n_unquantifiable_median | n_quantifiable_absent_mean | n_quantifiable_absent_median | pct_impacted_mean | pct_impacted_median | pct_unquantifiable_mean | pct_unquantifiable_median | pct_quantifiable_absent_mean | pct_quantifiable_absent_median |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| EUR | 632 | 1054065 | 1053488 | 783409.6 | 783110.5 | 245983.0 | 245909.0 | 3.810750 | 3.808665 | 2.832253 | 2.831172 | 0.8892999 | 0.8890324 |
| EAS | 585 | 1054557 | 1054709 | 766269.7 | 766523.0 | 265456.2 | 265379.0 | 3.812529 | 3.813079 | 2.770287 | 2.771203 | 0.9597012 | 0.9594221 |
| AMR | 490 | 1080484 | 1080983 | 803346.5 | 806506.5 | 251887.0 | 248248.5 | 3.906264 | 3.908067 | 2.904331 | 2.915755 | 0.9106445 | 0.8974903 |
| SAS | 601 | 1076766 | 1078830 | 799422.8 | 802549.0 | 252307.2 | 251546.0 | 3.892820 | 3.900283 | 2.890145 | 2.901447 | 0.9121637 | 0.9094117 |
| EUR,AFR | 1 | 1056868 | 1056868 | 786360.0 | 786360.0 | 245796.0 | 245796.0 | 3.820884 | 3.820884 | 2.842919 | 2.842919 | 0.8886238 | 0.8886238 |
| AFR | 893 | 1292671 | 1294808 | 983878.0 | 984974.0 | 276866.6 | 278732.0 | 4.673381 | 4.681106 | 3.557004 | 3.560967 | 1.0009532 | 1.0076970 |

</div>

The figure below shows the percentage of CpGs that are impacted by
genetic variants.

``` r
fig_impacted <- sample_metrics |>
    filter_out(superpopulation %in% c("EUR,AFR")) |>
    mutate(superpopulation = factor(superpopulation, levels = c("All", "AFR", "AMR", "EAS", "EUR", "SAS"))) |>
    ggplot(aes(x = pct_impacted)) +
    geom_boxplot(
        aes(y = "All"),
        outlier.shape = NA,
        width = 0.4,
        alpha = 0.5,
        fill = "grey80"
    ) +
    geom_point(
        aes(y = superpopulation, fill = superpopulation),
        position = position_jitter(width = 0.03, height = 0.1, seed = 42),
        size = 4,
        alpha = 0.7,
        shape = 21,
        colour = "grey20",
        stroke = 0.2
    ) +
    stat_summary(
        aes(x = pct_impacted, y = superpopulation),
        fun = median,
        geom = "point",
        shape = 21,
        fill = "white",
        colour = "black",
        size = 4,
        stroke = 0.4
    ) +
    stat_summary(
        aes(
            x = pct_impacted,
            y = superpopulation,
            label = sprintf("%.2f", after_stat(x))
        ),
        fun = median,
        geom = "text",
        position = position_nudge(y = 0.5),
        size = 4,
        colour = "grey20"
    ) +
    scale_x_continuous(
        name = "CpGs impacted (%)",
        limits = c(3.5, 5)
    ) +
    scale_y_discrete(
        limits = c("All", "AFR", "AMR", "EAS", "EUR", "SAS")
    ) +
    guides(
        fill = guide_legend(
            nrow = 3,
            byrow = TRUE,
            override.aes = list(size = 6, alpha = 1)
        )
    ) +
    scale_fill_manual(values = pal_superpopulation) +
    theme_classic() +
    theme(
        axis.title.y = element_blank(),
        axis.title.x = element_text(size = 16),
        axis.text = element_text(size = 14),
        
        legend.position = c(0.85, 0.8),
        legend.title = element_blank(),
        legend.text = element_text(size = 14)
    )

saveRDS(object = fig_impacted, file = here("figures", "1kgp", "percent-impacted.rds"))
ggsave(
    filename = here("figures", "1kgp", "percent-impacted.pdf"),
    plot = fig_impacted, 
    device = "pdf", 
    width = 8,
    height = 3, 
    units = "in", 
    dpi = 600
)

ggsave(
    filename = here("figures", "1kgp", "percent-impacted.png"),
    plot = fig_impacted, 
    device = "png", 
    width = 8,
    height = 3, 
    units = "in", 
    dpi = 600
)
fig_impacted
```

![](cohort_cpg_content_files/figure-commonmark/unnamed-chunk-9-1.png)

Convert the data to long format.

``` r
sample_metrics_long <- sample_metrics |>
    select(sample, superpopulation, all_of(metrics)) |>
    pivot_longer(all_of(metrics), names_to = "metric", values_to = "value")

population_summary <- bind_rows(
    sample_metrics_long |>
        summarise(
            n_samples = n(),
            q25 = quantile_named(value, 0.25),
            median = median(value),
            q75 = quantile_named(value, 0.75),
            min = min(value),
            max = max(value),
            .by = c(superpopulation, metric)
        ),
    sample_metrics_long |>
        summarise(
            n_samples = n(),
            q25 = quantile_named(value, 0.25),
            median = median(value),
            q75 = quantile_named(value, 0.75),
            min = min(value),
            max = max(value),
            .by = metric
        ) |>
        mutate(superpopulation = "all")
) |>
    mutate(
        superpopulation = factor(superpopulation, levels = pop_order),
        metric = factor(metric, levels = metrics)
    ) |>
    arrange(superpopulation, metric) |>
    mutate(
        superpopulation = as.character(superpopulation), 
        metric = as.character(metric)
    )
```

## Genetic impact on CpGs in 1KGP cohort

Below we make the facets for the main-text figure.

``` r
# USED BY FUNCTION 'cohort_median()'. Lazy, but can't be bothered changing right now
cohort <- population_summary |> filter(superpopulation == "all")

sample_metrics_copy <- sample_metrics # keeping this so I can calculate some cohort medians below
sample_metrics <- sample_metrics |>
    filter(superpopulation %in% pop_levels) |> # drop one individual
    mutate(superpopulation = factor(superpopulation, levels = pop_levels))

medians_cohort <- sample_metrics |>
    select(
        sample,
        superpopulation,
        pct_impacted,
        pct_unquantifiable,
        pct_quantifiable_absent
    ) |>
    summarise(
        pct_impacted = signif(median(pct_impacted, na.rm = TRUE), 3),
        pct_unquantifiable = signif(median(pct_unquantifiable, na.rm = TRUE), 3),
        pct_quantifiable_absent = signif(median(pct_quantifiable_absent, na.rm = TRUE), 3)
    ) |>
    pivot_longer(names_to = "measure", values_to = "cohort_median", dplyr::everything())
```

Extension of the figure above, we show the percentage of impacted CpGs
alongside unquantifiable CpGs and quantifiable yet absent CpGs (relative
to hg38).

``` r
figure_three_cat <- sample_metrics |>
    select(
        sample,
        superpopulation,
        pct_impacted,
        pct_unquantifiable,
        pct_quantifiable_absent
    ) |>
    pivot_longer(names_to = "measure", values_to = "values", dplyr::starts_with("pct_")) |>
    left_join(medians_cohort) |>
    mutate(
        header = case_when(
            measure == "pct_impacted" ~ glue::glue("Impacted CpGs"),
            measure == "pct_unquantifiable" ~ glue::glue("Unquantifiable CpGs"),
            measure == "pct_quantifiable_absent" ~ glue::glue("Absent quantifiable\nCpGs")
        ),
        header = forcats::fct_inorder(header)
    ) |>
    ggplot(
        aes(
            x = superpopulation, 
            y = values, 
            fill = superpopulation
        )
    ) +
    geom_point(
        position = position_jitter(seed = 42, width = 0.2),
        size = 4,
        alpha = 0.7,
        shape = 21,
        colour = "grey20",
        stroke = 0.2
    ) +
    stat_summary(
        fun = median,
        geom = "point",
        shape = 21,
        size = 4,
        colour = "black",
        fill = "white",
        stroke = 0.6
    ) +
    geom_hline(
        aes(yintercept = cohort_median),
        color = "grey30", 
        linetype = "dashed",
        linewidth = 1,
        alpha = 0.85
    ) +
    facet_wrap(vars(header), nrow = 1) +
    scale_colour_manual(values = pal_superpopulation, guide = "none") +
    scale_fill_manual(values = pal_superpopulation, guide = "none") +
    scale_y_continuous(
        limits = c(0, 5),
        breaks = breaks_pretty(n = 5), 
        labels = label_number(accuracy = 0.01, drop0trailing = TRUE)
    ) +
    labs(
        y = "Percent of\nreference CpGs\n",
        x = NULL, 
        tag = "A"
    ) +
    theme_classic() +
    theme(
        axis.text = element_text(size = 14),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        axis.title = element_text(size = 16),
        
        strip.text = element_text(size = 14),
        strip.background = element_blank(),
        
        plot.tag = element_text(face = "bold", size = 14),
    )
```

    Joining with `by = join_by(measure)`

``` r
saveRDS(object = figure_three_cat, file = here("figures", "1kgp", "percent-three_cartegories.rds"))
ggsave(
    filename = here("figures", "1kgp", "percent-three_cartegories.pdf"),
    plot = figure_three_cat, 
    device = "pdf", 
    width = 8,
    height = 8, 
    units = "in", 
    dpi = 600
)

ggsave(
    filename = here("figures", "1kgp", "percent-three_cartegories.png"),
    plot = figure_three_cat, 
    device = "png", 
    width = 8,
    height = 8, 
    units = "in", 
    dpi = 600
)
figure_three_cat
```

![](cohort_cpg_content_files/figure-commonmark/unnamed-chunk-12-1.png)

The next figure **explores homozygous variants** and their impact on CpG
destruction and gain.

``` r
sample_metrics_copy |>
    select(sample, superpopulation, n_hom_created, n_hom_destroyed) |>
    summarise(
        n = n(),
        across(
            starts_with("n_"),
            list(mean = mean, median = median)
        )
    )
```

    # A tibble: 1 × 5
          n n_hom_created_mean n_hom_created_median n_hom_destroyed_mean
      <int>              <dbl>                <dbl>                <dbl>
    1  3202            225458.              224010.              197570.
    # ℹ 1 more variable: n_hom_destroyed_median <dbl>

The x-axis shows the percentage of CpGs destroyed per-sample, with the
y-axis showing the percentage of gained CpGs.

This checks if the same individuals that are having a lot of CpGs
destroyed also have a proportional amount created. Points above the
abline show a net-gain in CpGs, with the opposite true for below the
line.

``` r
hom_limits <- range(
    sample_metrics$pct_hom_created,
    sample_metrics$pct_hom_destroyed
)

figure_pct_hom_destroy_gain <- sample_metrics |>
    ggplot() +
    geom_abline(
        slope = 1,
        intercept = 0,
        linetype = "dashed",
        colour = "grey35",
        linewidth = 0.4
    ) +
    geom_point(
        aes(
            x = pct_hom_destroyed,
            y = pct_hom_created,
            fill = superpopulation
        ),
        size = 4,
        alpha = 0.7,
        shape = 21,
        colour = "grey20",
        stroke = 0.2
    ) +
    scale_fill_manual(values = pal_superpopulation, guide = "none") +
    scale_x_continuous(
        name = "CpGs destroyed (%)",
        labels = label_number(accuracy = 0.01, drop0trailing = TRUE),
        limits = c(0.5, 1),
        breaks = breaks_pretty(n = 6),
        expand = expansion(mult = 0.01)
    ) +
    scale_y_continuous(
        name = "CpGs created (%)",
        labels = label_number(accuracy = 0.01, drop0trailing = TRUE),
        breaks = breaks_pretty(n = 5),
        limits = c(0.5, 1),
        expand = expansion(mult = 0.01)
    ) +
    labs(tag = "B") +
    guides(
        color = guide_legend(
            nrow = 2, 
            byrow = TRUE,
            override.aes = list(size = 5)
        )
    ) +
    theme_classic() +
    theme(
        axis.text = element_text(size = 14),
        axis.title = element_text(size = 16),
        
        legend.title = element_text(size = 16),
        legend.text = element_text(size = 14),
        legend.position = "bottom",
        
        plot.tag = element_text(face = "bold", size = 14),
        
        # panel.grid.major.y = element_line(linetype = "solid", linewidth = 0.1),
        # panel.grid.major.x = element_line(linetype = "solid", linewidth = 0.1)
    )

saveRDS(object = figure_pct_hom_destroy_gain, file = here("figures", "1kgp", "pct-hom_destroy_gain.rds"))
ggsave(
    filename = here("figures", "1kgp", "pct-hom_destroy_gain.pdf"),
    plot = figure_pct_hom_destroy_gain, 
    device = "pdf", 
    width = 8,
    height = 8, 
    units = "in", 
    dpi = 600
)

ggsave(
    filename = here("figures", "1kgp", "pct-hom_destroy_gain.png"),
    plot = figure_pct_hom_destroy_gain, 
    device = "png", 
    width = 8,
    height = 8, 
    units = "in", 
    dpi = 600
)
figure_pct_hom_destroy_gain
```

![](cohort_cpg_content_files/figure-commonmark/unnamed-chunk-14-1.png)

Here we calculate the ratio between the number of heterozyous
confounding and non-confounding CpGs. This enables us to control `slope`
in the `geom_abline` function. The ratio can be thought of as:

> For every heterozygous CpG methylfix keeps, the cohort has about 10.4
> heterozygous CpGs that it treats as unusable.

We then plot the number of retained heterozygous CpGs against the number
of confounding heterozygous CpGs that are masked. Samples (points)
should fall on the abline. If they deviate one way or the other, then
they have a ratio of removed / retained heterozygous CpGs that deviates
from the cohort average.

``` r
# Ratio between confounding hets and non-confounding hets
fold <- cohort_median("n_het_confounding") / cohort_median("n_kept_hets")

figure_het_retained_removed <- sample_metrics |>
    ggplot() +
    geom_abline(
        slope = fold,
        intercept = 0,
        linetype = "dashed",
        colour = "grey35",
        linewidth = 0.4
    ) +
    geom_point(
        aes(
            x = n_kept_hets,
            y = n_het_confounding,
            fill = superpopulation
        ),
        size = 4,
        alpha = 0.7,
        shape = 21,
        colour = "grey20",
        stroke = 0.2
    ) +
    scale_fill_manual(values = pal_superpopulation, guide = "none") +
    scale_x_continuous(
        name = "Retained non-conf. CpGs (x10<sup>3</sup>)",
        limits = c(40e3, 80e3),
        labels = label_number(scale = 1e-3),
        breaks = breaks_pretty(n = 5),
        expand = expansion(mult = 0.05)
    ) +
    scale_y_continuous(
        name = "Removed conf. CpGs (x10<sup>3</sup>)",
        labels = label_comma(scale = 1e-3),
        breaks = breaks_pretty(n = 4),
        expand = expansion(mult = 0.05)
    ) +
    labs(tag = "C") +
    theme_classic() +
    guides(
        color = guide_legend(
            nrow = 2, 
            byrow = TRUE,
            override.aes = list(size = 5)
        )
    ) +
    theme(
        axis.text = element_text(size = 14),
        axis.title.x = element_markdown(size = 16),
        axis.title.y = element_markdown(size = 16),
        
        legend.title = element_text(size = 16),
        legend.text = element_text(size = 14),
        legend.position = "bottom",
        
        plot.tag = element_text(size = 14, face = "bold")
    )

saveRDS(object = figure_het_retained_removed, file = here("figures", "1kgp", "het-retained-masked-ratio.rds"))
ggsave(
    filename = here("figures", "1kgp", "het-retained-masked-ratio.pdf"),
    plot = figure_het_retained_removed, 
    device = "pdf", 
    width = 8,
    height = 8, 
    units = "in", 
    dpi = 600
)

ggsave(
    filename = here("figures", "1kgp", "het-retained-masked-ratio.png"),
    plot = figure_het_retained_removed, 
    device = "png", 
    width = 8,
    height = 8, 
    units = "in", 
    dpi = 600
)
figure_het_retained_removed
```

![](cohort_cpg_content_files/figure-commonmark/unnamed-chunk-15-1.png)

## CpG sharing within the 1KGP cohort

The figures above show information for each sample. The figures below
aggregate across all samples and highlight patterns in the CpG content
at the cohort level.

To do this we’re using the aggregate CpG table built from each 1KGP
sample’s output files from `methylfix` by `rs-cpgset`. The table is the
union of all observed CpGs from the cohort.

Rows are CpGs, columns are defined below:

- **count**: How many participants in the cohort have the CpG.
- **het**: The number of participants that are heterozygous for the CpG
- **hom**: The number of participants that are homozugous for the CpG
- Classification columns
  - **ignore**: CpG exists, but is not impacted by a heterozygote SNP
  - **confounding**: CpG-SNP genotype is not quantifiable
  - **non_confounding**: CpG-SNP genotype remains quantifiable
  - **ambiguous**: Unable to determine if SNPs form CpG or not
- **hom_created**: How many individuals the CpG was created in via a
  homozygous SNP
- **de_novo**: How many individuals carry the de novo CpG

``` r
label_spectrum <- function(df, column, label) {
    df |>
        mutate(count = !!sym(column), .keep = "none") |>
        filter(count > 0) |>
        count(count, name = "n_sites") |>
        mutate(label = label, .before = 1) |>
        arrange(count)
}

nygc <- here("dataset", "analyses", "methylfix-1kgp-nygc")
out_dir <- here("results", "cohort", "tables")


hg38_cpgs <- read_tsv(
    here("dataset", "1kGP_NYGC_highCov", "GRCh38_full_analysis_set_plus_decoy_hla.cpg.bed.gz"),
    col_names = c("chrom", "start", "end"),
    show_col_types = FALSE,
    num_threads = 4
) |>
    filter(chrom %in% paste0("chr", 1:22))

sites <- vroom::vroom(
    file.path(nygc, "1kgp_cpgset.tsv.gz"),
    col_select = c(
        chrom, start, count, het, hom, ignore, confounding, non_confounding,
        ambiguous, hom_created, de_novo, offset_cpg
    ),
    col_types = cols(
        chrom = col_character(),
        .default = col_integer()
    ),
    show_col_types = FALSE,
    num_threads = 4
)

lost_sites <- vroom::vroom(
    here(nygc, "1kgp_cpgset_lost.tsv.gz"),
    col_select = c(chrom, start),
    col_types = cols(chrom = col_character(), start = col_integer()),
    show_col_types = FALSE,
    num_threads = 4
)

lost <- vroom::vroom(
    here(nygc, "1kgp_cpgset_lost.tsv.gz"),
    col_select = count,
    col_types = cols(count = col_integer()),
    show_col_types = FALSE,
    num_threads = 4
) |>
    count(count, name = "n_sites") |>
    arrange(count)
```

Obtain some cohort statistics/counts.

``` r
# % of reference CpGs that are shared by all participants
n_ref_cpgs_shared_by_all <- sites |>
    inner_join(hg38_cpgs) |>
    filter(count == NIND) |>
    nrow() 
```

    Joining with `by = join_by(chrom, start)`

``` r
n_ref_cpgs_variable <- nrow(hg38_cpgs) - n_ref_cpgs_shared_by_all

pct_ref_cpgs_shared_by_all <- n_ref_cpgs_shared_by_all / REF_CPG * 100

# % of reference CpGs where at least one participant is missing it
pct_ref_missing_at_least_one <- 100 - pct_ref_cpgs_shared_by_all
```

GRCh38 reference CpGs shared by all 3,202: 24,998,374 (90.4%) GRCh38
reference CpGs **not** shared by all 3,202: 2,661,924 (9.62%)

``` r
# All CpGs: Deciles
df_cpg_deciles_1kgp <- sites |>
  mutate(
    decile = cut(
      count / NIND,
      breaks = seq(0, 1, by = 0.1),
      include.lowest = TRUE,
      right = TRUE,
      labels = sprintf("%d–%d%%", seq(0, 90, by = 10), seq(10, 100, by = 10))
    )
  ) |>
  count(decile, name = "n_cpgs", .drop = FALSE) |>
  mutate(pct_of_cpgs = n_cpgs / sum(n_cpgs) * 100)

df_cpg_deciles_1kgp |>
    write_csv(
        here("tables", "1kgp", "deciles_all_observed_cpgs.csv")
    )

# Number of variable Cpgs (GRCh38 and de novo)
df_variable_cpg_1kgp <- sites |>
    filter_out(count == NIND)

df_variable_cpg_deciles_1kgp <- df_variable_cpg_1kgp |>
  mutate(
    decile = cut(
      count / NIND,
      breaks = seq(0, 1, by = 0.1),
      include.lowest = TRUE,
      right = TRUE,
      labels = sprintf("%d–%d%%", seq(0, 90, by = 10), seq(10, 100, by = 10))
    )
  ) |>
  count(decile, name = "n_cpgs", .drop = FALSE) |>
  mutate(pct_of_cpgs = n_cpgs / sum(n_cpgs) * 100)

df_variable_cpg_deciles_1kgp |>
    write_csv(
        here("tables", "1kgp", "deciles_variable_cpgs_hg38_included.csv")
    )

# Number of de novo CpGs not observed in Hg38
df_de_novo_cpg_1kgp <- sites |>
    anti_join(hg38_cpgs)
```

    Joining with `by = join_by(chrom, start)`

``` r
df_de_novo_cpg_deciles_1kgp <- df_de_novo_cpg_1kgp |>
  mutate(
    decile = cut(
      count / NIND,
      breaks = seq(0, 1, by = 0.1),
      include.lowest = TRUE,
      right = TRUE,
      labels = sprintf("%d–%d%%", seq(0, 90, by = 10), seq(10, 100, by = 10))
    )
  ) |>
  count(decile, name = "n_cpgs", .drop = FALSE) |>
  mutate(pct_of_cpgs = n_cpgs / sum(n_cpgs) * 100)

df_de_novo_cpg_deciles_1kgp |>
    write_csv(
        here("tables", "1kgp", "deciles_denovo_cpgs_only.csv")
    )

list(
    df_cpg_deciles_1kgp |> mutate(Group = "All", .before = decile), 
    df_variable_cpg_deciles_1kgp |> mutate(Group = "Variable", .before = decile), 
    df_de_novo_cpg_deciles_1kgp |> mutate(Group = "De novo", .before = decile)
) |>
    list_rbind() |>
    gt() |>
    as_raw_html()
```

<div id="vbxfliwyve" style="padding-left:0px;padding-right:0px;padding-top:10px;padding-bottom:10px;overflow-x:auto;overflow-y:auto;width:auto;height:auto;">
  &#10;  

| Group    | decile  |   n_cpgs | pct_of_cpgs |
|:---------|:-------:|---------:|------------:|
| All      |  0–10%  |  6311932 |  18.0707679 |
| All      | 10–20%  |   217438 |   0.6225149 |
| All      | 20–30%  |   148843 |   0.4261306 |
| All      | 30–40%  |   128058 |   0.3666241 |
| All      | 40–50%  |   120101 |   0.3438436 |
| All      | 50–60%  |   121249 |   0.3471302 |
| All      | 60–70%  |   133179 |   0.3812853 |
| All      | 70–80%  |   160434 |   0.4593151 |
| All      | 80–90%  |   238080 |   0.6816120 |
| All      | 90–100% | 27349650 |  78.3007764 |
| Variable |  0–10%  |  6311932 |  63.6208431 |
| Variable | 10–20%  |   217438 |   2.1916568 |
| Variable | 20–30%  |   148843 |   1.5002565 |
| Variable | 30–40%  |   128058 |   1.2907550 |
| Variable | 40–50%  |   120101 |   1.2105528 |
| Variable | 50–60%  |   121249 |   1.2221240 |
| Variable | 60–70%  |   133179 |   1.3423719 |
| Variable | 70–80%  |   160434 |   1.6170875 |
| Variable | 80–90%  |   238080 |   2.3997170 |
| Variable | 90–100% |  2341856 |  23.6046353 |
| De novo  |  0–10%  |  6285776 |  86.4777113 |
| De novo  | 10–20%  |   199387 |   2.7431031 |
| De novo  | 20–30%  |   127636 |   1.7559756 |
| De novo  | 30–40%  |   101881 |   1.4016465 |
| De novo  | 40–50%  |    87219 |   1.1999313 |
| De novo  | 50–60%  |    79334 |   1.0914520 |
| De novo  | 60–70%  |    75135 |   1.0336835 |
| De novo  | 70–80%  |    75702 |   1.0414841 |
| De novo  | 80–90%  |    82895 |   1.1404431 |
| De novo  | 90–100% |   153701 |   2.1145696 |

</div>

Filter the aggregate table for CpG subsets for plotting.

``` r
# Created in at least one individual
created <- sites |>
    filter(de_novo > 0) |>
    count(count, name = "n_sites") |>
    arrange(count)

labels <- bind_rows(
    label_spectrum(sites, "confounding", "Confounding"),
    label_spectrum(sites, "non_confounding", "Non-confounding")
)

# Number of de novo (created) CpGs
n_created <- sum(created$n_sites)
n_created_in_every <- created |> filter(count == NIND) |> pull(n_sites)
```

Next we form the subsets.

``` r
# Cohort level de novo CpGs where **at least one individual is homozygous**
n_hom_created_sites <- sites |> filter(de_novo == count, hom > 0) |> nrow()

# CpGs where at least one individual is confounding
n_confounding_sites <- sum(sites$confounding > 0)

# CpGs where at least one individual is non-confounding
n_non_confounding_sites <- sum(sites$non_confounding > 0)

# CpGs where samples are a mix of confounding/non-confounding
n_both_labels <- sum(sites$confounding > 0 & sites$non_confounding > 0)

# Shoudln't be any as the dataset was phased
n_ambiguous_sites <- sum(sites$ambiguous > 0)

# CpGs observed in all participants - hg38 derived AND de novo to the cohort
n_invariant <- sum(sites$count == NIND)

# Total CpGs where at least one individual lost a CpG
n_lost <- sum(lost$n_sites)

# Hg38 CpGs where at least one individual has lost the CpG
n_ref_partial <- sum(sites$de_novo == 0 & sites$count < NIND)

# Hg38 CpGs found in every cohort individual EXCLUDING de novo CpGs shared by
# the whole cohort
n_ref_in_every <- n_invariant - n_created_in_every
```

Lastly, we can build the table

``` r
totals <- tibble(
    n_samples = NIND,
    n_ref_cpgs = REF_CPG,
    n_invariant = n_invariant,
    n_ref_in_every = n_ref_in_every,
    n_created = n_created,
    n_created_in_every = n_created_in_every,
    n_lost_sites = n_lost,
    n_hom_created_sites = n_hom_created_sites,
    n_confounding_sites = n_confounding_sites,
    n_non_confounding_sites = n_non_confounding_sites,
    n_both_labels = n_both_labels,
    n_ambiguous_sites = n_ambiguous_sites,
    max_lost_count = max(lost$count)
) |>
    pivot_longer(names_to = "Desc.", values_to = "Count", everything())

totals |>
    gt() |>
    as_raw_html()
```

<div id="ywhoaocttg" style="padding-left:0px;padding-right:0px;padding-top:10px;padding-bottom:10px;overflow-x:auto;overflow-y:auto;width:auto;height:auto;">
  &#10;  

| Desc.                   |    Count |
|:------------------------|---------:|
| n_samples               |     3202 |
| n_ref_cpgs              | 27660298 |
| n_invariant             | 25007794 |
| n_ref_in_every          | 24998374 |
| n_created               |  7268666 |
| n_created_in_every      |     9420 |
| n_lost_sites            |  2661924 |
| n_hom_created_sites     |  2000972 |
| n_confounding_sites     | 15460001 |
| n_non_confounding_sites |  1809318 |
| n_both_labels           |   260482 |
| n_ambiguous_sites       |        0 |
| max_lost_count          |     3201 |

</div>

Finally, we create the linkage table (`tribble`) to join against
`totals` and `medians`. The totals and medians here represent two
different measures:

- Medians contains the median value for a range of measures across the
  cohort
- The values in totals represent the “union”of the desired measures

What we’re interested in showing here is how the average sample (median)
stacks up against the union count of the total dataset. Precisely, we
can see if median values are similar to the union values or not.

The figure below shows the median sample count (white circle) and the
number of unique CpGs (union) belonging to each classification (y-axis).

``` r
medians <- sample_metrics |>
    summarise(
        across(
            c(n_ref_unquantifiable, n_quantifiable_absent, n_ref_quant_het),
            \(x) median(x)
        )
    ) |>
    pivot_longer(
        everything(),
        names_to = "median_metric",
        values_to = "sample_median"
    )

unions <- tibble(
    measure = c(
        "Unquantifiable\nreference CpGs",
        "Quantifiable, absent\nfrom the reference",
        "Quantifiable heterozygous\nreference CpGs"
    ),
    cohort_union = c(
        bind_rows(
            lost_sites,
            sites |>
                filter(
                    de_novo == 0,
                    confounding > 0 | ambiguous > 0 | offset_cpg > 0
                ) |>
                select(chrom, start)
        ) |>
            distinct(chrom, start) |>
            nrow(),
        sites |>
            filter(
                de_novo == count,
                hom > 0 | non_confounding > offset_cpg
            ) |>
            nrow(),
        sites |>
            filter(de_novo == 0, non_confounding > offset_cpg) |>
            nrow()
    ),
    median_metric = c(
        "n_ref_unquantifiable",
        "n_quantifiable_absent",
        "n_ref_quant_het"
    )
)

union_df <- unions |>
    left_join(medians, by = "median_metric") |>
    mutate(
        fold_label = sprintf("%.1f-fold", cohort_union / sample_median),
        measure = factor(measure, levels = rev(measure))
    )

figure_union <- union_df |>
    ggplot(aes(y = measure)) +
    geom_segment(
        aes(x = sample_median, xend = cohort_union, yend = measure),
        linewidth = 0.7,
        colour = "grey65",
        lineend = "round"
    ) +
    geom_text(
        aes(
            x = sqrt(sample_median * cohort_union),
            label = fold_label
        ),
        vjust = -0.45,
        size = 4,
        colour = "grey15"
    ) +
    geom_point(
        aes(x = sample_median, shape = "Cohort median"),
        size = 5,
        fill = "white"
    ) +
    geom_point(
        aes(x = cohort_union, shape = "Cohort union"),
        size = 5,
        colour = "black"
    ) +
    scale_shape_manual(
        values = c("Cohort median" = 21, "Cohort union" = 16),
        breaks = c("Cohort median", "Cohort union"),
        name = NULL
    ) +
    scale_x_log10(
        name = "Number of CpGs",
        limits = c(1e4, 5e7),
        breaks = c(1e4, 1e5, 1e6, 1e7),
        labels = label_log(),
        guide = guide_axis_logticks()
    ) +
    labs(y = NULL) +
    guides(shape = guide_legend(override.aes = list(fill = c("white", NA)))) +
    theme_classic() +
    theme(
        axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 14),
        axis.title = element_text(size = 16),
        legend.position = c(0.85, 0.2),
        legend.text = element_text(size = 16)
    )

saveRDS(object = figure_union, file = here("figures", "1kgp", "diff-median-union.rds"))
ggsave(
    filename = here("figures", "1kgp", "diff-median-union.pdf"),
    plot = figure_union, 
    device = "pdf", 
    width = 8,
    height = 3, 
    units = "in", 
    dpi = 600
)

ggsave(
    filename = here("figures", "1kgp", "diff-median-union.png"),
    plot = figure_union, 
    device = "png", 
    width = 8,
    height = 3, 
    units = "in", 
    dpi = 600
)
figure_union
```

![](cohort_cpg_content_files/figure-commonmark/unnamed-chunk-22-1.png)
