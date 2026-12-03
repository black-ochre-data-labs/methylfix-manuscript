# CpG extraction comparison


- [Commonality between dbSNP and methylfix
  masking](#commonality-between-dbsnp-and-methylfix-masking)
- [Difference in CpGs retained by methylfix and
  dbSNP](#difference-in-cpgs-retained-by-methylfix-and-dbsnp)
- [dbSNP masking effect at heterozygous
  CpGs](#dbsnp-masking-effect-at-heterozygous-cpgs)

Summarise the per-sample comparison between a static dbSNP mask and the
methylfix strict and relaxed reference-CpG sets.

The four input cells partition reference CpGs: - both_retained -
methylfix_only - dbsnp_only - both_excluded.

``` r
input_path <- here("results", "dbsnp", "dbsnp_1kgp.csv")

required_columns <- c(
    "sample", "dataset", "both_retained", "methylfix_only",
    "dbsnp_only", "both_excluded"
)

count_columns <- required_columns[3:6]
dataset_levels <- c("strict", "relaxed")
# pop_order # population_levels <- c("AFR", "AMR", "EAS", "EUR", "SAS", "EUR,AFR", "all")

raw <- read_csv(input_path, show_col_types = FALSE)

ref_totals <- raw |>
    mutate(
        n_dbsnp_retained = both_retained + dbsnp_only,
        n_dbsnp_masked = methylfix_only + both_excluded,
        n_reference = n_dbsnp_retained + n_dbsnp_masked
    ) |>
    distinct(n_dbsnp_retained, n_dbsnp_masked, n_reference)

OBS_REF_CPG <- ref_totals |>
    pull(n_reference)

# Simple check that observed ref counts match expected
REF_CPG == OBS_REF_CPG
```

    [1] TRUE

``` r
wide <- raw |>
    pivot_wider(
        names_from = dataset,
        values_from = all_of(count_columns),
        names_glue = "{.value}_{dataset}"
    )

metrics <- wide |>
    mutate(
        n_reference = OBS_REF_CPG,
        n_dbsnp_retained = ref_totals$n_dbsnp_retained,
        n_dbsnp_masked = ref_totals$n_dbsnp_masked,
        
        n_reference_retained_strict = both_retained_strict + methylfix_only_strict,
        n_reference_retained_relaxed = both_retained_relaxed + methylfix_only_relaxed,
        
        n_reference_excluded_strict = dbsnp_only_strict + both_excluded_strict,
        n_reference_excluded_relaxed = dbsnp_only_relaxed + both_excluded_relaxed,
        
        n_relaxed_added_dbsnp_retained = both_retained_relaxed - both_retained_strict,
        n_relaxed_added_dbsnp_masked = methylfix_only_relaxed - methylfix_only_strict,
        n_relaxed_added_reference = n_reference_retained_relaxed - n_reference_retained_strict,
        
        n_net_retained_relaxed_vs_dbsnp = n_reference_retained_relaxed - n_dbsnp_retained,
        n_net_retained_strict_vs_dbsnp = n_reference_retained_strict - n_dbsnp_retained,
        
        pct_reference_retained_dbsnp = 100 * n_dbsnp_retained / n_reference,
        pct_reference_retained_strict = 100 * n_reference_retained_strict / n_reference,
        pct_reference_retained_relaxed = 100 * n_reference_retained_relaxed / n_reference,
        
        pct_methylfix_only_relaxed = 100 * methylfix_only_relaxed / n_reference,
        pct_dbsnp_only_relaxed = 100 * dbsnp_only_relaxed / n_reference,
        
        pct_both_retained_relaxed = 100 * both_retained_relaxed / n_reference,
        pct_both_excluded_relaxed = 100 * both_excluded_relaxed / n_reference,
        
        pct_relaxed_added_dbsnp_retained = 100 * n_relaxed_added_dbsnp_retained / n_reference,
        pct_relaxed_added_dbsnp_masked = 100 * n_relaxed_added_dbsnp_masked / n_reference,
        pct_relaxed_added_reference = 100 * n_relaxed_added_reference / n_reference,
        
        pct_net_retained_strict_vs_dbsnp = 100 * n_net_retained_strict_vs_dbsnp / n_reference,
        pct_net_retained_relaxed_vs_dbsnp = 100 * n_net_retained_relaxed_vs_dbsnp / n_reference
    ) |>
    left_join(meta, by = "sample") |>
    relocate(sample, superpopulation)


summary_metrics <- c(
    "n_dbsnp_retained",
    "n_reference_retained_strict",
    "n_reference_retained_relaxed",
    "methylfix_only_relaxed",
    "dbsnp_only_relaxed",
    "both_retained_relaxed",
    "both_excluded_relaxed",
    "n_relaxed_added_dbsnp_retained",
    "n_relaxed_added_dbsnp_masked",
    "n_relaxed_added_reference",
    "n_net_retained_strict_vs_dbsnp",
    "n_net_retained_relaxed_vs_dbsnp",
    "pct_reference_retained_dbsnp",
    "pct_reference_retained_strict",
    "pct_reference_retained_relaxed",
    "pct_methylfix_only_relaxed",
    "pct_dbsnp_only_relaxed",
    "pct_both_retained_relaxed",
    "pct_both_excluded_relaxed",
    "pct_relaxed_added_dbsnp_retained",
    "pct_relaxed_added_dbsnp_masked",
    "pct_relaxed_added_reference",
    "pct_net_retained_strict_vs_dbsnp",
    "pct_net_retained_relaxed_vs_dbsnp"
)

metrics_long <- metrics |>
    select(sample, superpopulation, all_of(summary_metrics)) |>
    pivot_longer(
        all_of(summary_metrics),
        names_to = "metric",
        values_to = "value"
    )

summarise_distribution <- function(df) {
    df |>
        summarise(
            n_samples = n(),
            q25 = quantile(value, 0.25, names = FALSE),
            median = median(value),
            q75 = quantile(value, 0.75, names = FALSE),
            min = min(value),
            max = max(value),
            .groups = "drop"
        )
}

summary <- bind_rows(
    metrics_long |>
        group_by(superpopulation, metric) |>
        summarise_distribution(),
    metrics_long |>
        group_by(metric) |>
        summarise_distribution() |>
        mutate(superpopulation = "all")
) |>
    mutate(
        superpopulation = factor(superpopulation, levels = pop_order),
        metric = factor(metric, levels = summary_metrics)
    ) |>
    arrange(superpopulation, metric) |>
    mutate(
        superpopulation = as.character(superpopulation),
        metric = as.character(metric)
    )
```

Next we load, for each individual, the number of heterozygous CpGs -
both confounding and non-confounding - that intersect CpGs masked by
*dbSNP*. We are interested in understanding how many CpGs get removed
that should and should not based on methylfix’s guidelines.

``` r
het_path <- here("results", "dbsnp", "dbsnp_het_overlap.tsv")

# Explicitly add zero-count combinations before calculating percentages.
het_metrics <- read_tsv(het_path, show_col_types = FALSE) |>
    mutate(
        n = replace_na(n, 0),
        class = replace_values(
            classification,
            "non-confounding" ~ "nonconfounding",
            "confounding" ~ "confounding"
        )
    ) |>
    summarise(
        n_total = sum(n),
        # not the cleanest, as these two columns are just values we already have...
        n_masked = sum(n[mask_status == "masked"]),
        n_retained = sum(n[mask_status == "retained"]),
        .by = c(sample, class)
    ) |>
    mutate(pct_masked = 100 * n_masked / n_total) |>
    pivot_wider(
        names_from = class,
        values_from = c(n_total, n_masked, n_retained, pct_masked),
        names_glue = "{.value}_{class}"
    ) |>
    left_join(
        metrics |> select(sample, superpopulation),
        by = "sample"
    ) |>
    filter(superpopulation %in% pop_levels) |>
    mutate(
        superpopulation = factor(
            superpopulation,
            levels = pop_levels
        )
    )

het_medians <- het_metrics |>
    summarise(across(-c(sample, superpopulation), ~ median(.x, na.rm = TRUE)))
```

## Commonality between dbSNP and methylfix masking

To begin with we’ll look at how much the two approaches agree. We expect
a considerable amount of overlap as most CpGs are invariant.

``` r
pct_shared_db_mf <- metrics |> 
    select(both_retained_relaxed, both_excluded_relaxed, n_reference) |> 
    mutate(pct = (both_retained_relaxed + both_excluded_relaxed) / n_reference * 100) |> 
    pull(pct) |> 
    median()
```

Around 94% of CpGs agree between the two masks. Again, most of these are
invariant.

## Difference in CpGs retained by methylfix and dbSNP

First thing, the dbSNP approach masks 2,102,396 from every 1KGP sample,
regardless of whether they carry the SNP or not.

The figure below illustrates the difference in CpG content retained
and/or dropped between methylfix and dbSNP approaches.

> NOTE: These are GRCh38 refernce CpGs we’re comparing here - 27,660,298
> CpGs

``` r
# Cohort medians use all 3,202 samples. The plotted points are the 3,201
# samples in the five standard superpopulations.
medians <- metrics |>
    summarise(
        across(all_of(c("methylfix_only_relaxed", "dbsnp_only_relaxed")), median)
    ) |>
    pivot_longer(everything(), names_to = "direction", values_to = "median_n")

disagreement <- metrics |>
    filter(superpopulation %in% pop_levels) |>
    select(superpopulation, all_of(c("methylfix_only_relaxed", "dbsnp_only_relaxed"))) |>
    pivot_longer(
        -superpopulation,
        names_to = "direction",
        values_to = "n_cpgs"
    ) |>
    left_join(medians) |>
    mutate(
        header = case_when(
            direction == "methylfix_only_relaxed" ~ "Methylfix keeps\ndbSNP drops",
            .default = "dbSNP keeps\nmethylfix drops"
        ),
        direction = factor(direction, levels = c("methylfix_only_relaxed", "dbsnp_only_relaxed")),
        superpopulation = factor(superpopulation, levels = pop_levels),
        header = forcats::fct_inorder(header)
    )

figure_keep_drop_mf_dbSNP <- disagreement |>
    ggplot(
        aes(
            x = superpopulation, 
            y = n_cpgs, 
            fill = superpopulation
        )
    ) +
    geom_point(
        position = position_jitter(
            width = 0.18, 
            height = 0, 
            seed = 1
        ),
        size = 2,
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
        aes(yintercept = median_n),
        color = "grey30", 
        linetype = "dashed",
        linewidth = 1,
        alpha = 0.8
    ) +
    facet_wrap2(
        vars(header), 
        nrow = 1, 
        scales = "free_y", 
        remove_labels = "none"
    ) +
    facetted_pos_scales(
        y = list(
            header == "Methylfix keeps\ndbSNP drops" ~ scale_y_continuous(
                limits = c(1.5e6, 1.66e6),
                breaks = pretty_breaks(n = 8),
                labels = number_format(scale = 1e-6)
            ),
            header == "dbSNP keeps\nmethylfix drops" ~ scale_y_continuous(
                breaks = pretty_breaks(n = 6),
                labels = number_format(scale = 1e-6)
            )
        )
    ) +
    scale_fill_manual(values = pal_superpopulation, name = "Superpopulation") +
    labs(x = NULL, y = "CpGs (M)") +
    guides(
        color = guide_legend(
            nrow = 2, 
            byrow = TRUE,
            override.aes = list(size = 5)
        )
    ) +
    theme_classic() +
    theme(
        axis.title = element_text(size = 16),
        axis.text = element_text(size = 14),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        
        strip.background = element_blank(),
        strip.text = element_text(colour = "black", size = 14),
        
        legend.position = "none"
    )

saveRDS(figure_keep_drop_mf_dbSNP, here("figures", "dbSNP", "methylfix_keep_dbSNP_drop.rds"))
ggsave(
    filename = here("figures", "dbSNP", "methylfix_keep_dbSNP_drop.pdf"),
    plot = figure_keep_drop_mf_dbSNP,
    device = "pdf",
    height = 5,
    width = 4,
    units = "in", 
    dpi = 600
)

ggsave(
    filename = here("figures", "dbSNP", "methylfix_keep_dbSNP_drop.png"),
    plot = figure_keep_drop_mf_dbSNP,
    device = "png",
    height = 5,
    width = 4,
    units = "in", 
    dpi = 600
)
figure_keep_drop_mf_dbSNP
```

![](comaprison-of-masking-methods_files/figure-commonmark/unnamed-chunk-5-1.png)

We can observe that the number of CpGs retained between methods is
asymmetrical.

``` r
medians |>
    gt() |>
    as_raw_html()
```

<div id="ngpqumfwal" style="padding-left:0px;padding-right:0px;padding-top:10px;padding-bottom:10px;overflow-x:auto;overflow-y:auto;width:auto;height:auto;">
  &#10;  

| direction              | median_n |
|:-----------------------|---------:|
| methylfix_only_relaxed |  1616588 |
| dbsnp_only_relaxed     |    40608 |

</div>

Of that ~1.6m CpGs, the majority are homozygous, with only 23,311 being
heterozygous.

The dbSNP mask retains only ~40K CpGs that are not in the methylfix
mask. Over half of these are CpGs classified as confounding
heterozygotes by methylfix (26,987).

## dbSNP masking effect at heterozygous CpGs

This figure shows the percentage of **reference** heterozygous CpGs -
both confounding and non-confounding - that are masked by *dbSNP*. The
desired outcome is a low score along the x-axis and a higher value along
the y-axis. If points sat on the dashed line through the origin, they’d
experience equal masking outcomes.

What we observe is that participants typically reside below the centre
line. This suggests there are more non-confounding heterozygotes masked
than there are confounding.

> NOTE: It must be stressed that the 1KGP individuals are part of
> *dbSNP*. Therefore the numbers here might be a bit biased. The high
> rates observed here are likely somewhat a product of this membership.

Important to note that the ‘confounding’ and ‘non-confounding’ labels
used here are derived from methylfix.

``` r
mask_limits <- c(80, 100)

figure_pct_hets_masked_dbSNP <- het_metrics |>
    ggplot(
    aes(
        x = pct_masked_nonconfounding,
        y = pct_masked_confounding,
        fill = superpopulation
    )
) +
    geom_abline(
        slope = 1,
        intercept = 0,
        colour = "grey55",
        linetype = "dashed",
        linewidth = 0.6
    ) +
    geom_vline(
        xintercept = het_medians$pct_masked_nonconfounding,
        colour = "grey35",
        linetype = "dotted",
        linewidth = 0.6
    ) +
    geom_hline(
        yintercept = het_medians$pct_masked_confounding,
        colour = "grey35",
        linetype = "dotted",
        linewidth = 0.6
    ) +
    geom_point(,
        size = 2,
        alpha = 0.7,
        shape = 21,
        colour = "grey20", 
        stroke = 0.2
    ) +
    scale_fill_manual(values = pal_superpopulation) +
    scale_x_continuous(
        name = "Non-confounding heterozygous\nreference CpGs masked by dbSNP",
        limits = c(80, 100),
        breaks = seq(80, 100, 5),
        labels = label_percent(scale = 1),
        # expand = expansion(mult = 0.01)
    ) +
    scale_y_continuous(
        name = "Confounding heterozygous\nreference CpGs masked by dbSNP",
        limits = c(80, 100),
        breaks = seq(80, 100, 5),
        labels = label_percent(scale = 1)
    ) +
    theme_classic() +
    theme(
        axis.title = element_text(size = 16),
        axis.text = element_text(size = 14),
        legend.position = "none"
    )

saveRDS(figure_pct_hets_masked_dbSNP, here("figures", "dbSNP", "pct_hets_masked_dbSNP.rds"))
ggsave(
    filename = here("figures", "dbSNP", "pct_hets_masked_dbSNP.pdf"),
    plot = figure_pct_hets_masked_dbSNP,
    device = "pdf",
    height = 5,
    width = 4,
    units = "in", 
    dpi = 600
)

ggsave(
    filename = here("figures", "dbSNP", "pct_hets_masked_dbSNP.png"),
    plot = figure_pct_hets_masked_dbSNP,
    device = "png",
    height = 5,
    width = 4,
    units = "in", 
    dpi = 600
)

figure_pct_hets_masked_dbSNP
```

![](comaprison-of-masking-methods_files/figure-commonmark/unnamed-chunk-7-1.png)
