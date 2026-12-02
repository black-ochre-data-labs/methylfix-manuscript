# Score planed sites


- [Data processing](#data-processing)
  - [Load data](#load-data)
  - [Update beta\_, coverage\_ and call\_ status for cpg/ignore
    scenarios](#update-beta_-coverage_-and-call_-status-for-cpgignore-scenarios)
  - [Score analysis 1 and 2 against ‘expected’
    outcomes](#score-analysis-1-and-2-against-expected-outcomes)
  - [Summary by SNP-type](#summary-by-snp-type)
  - [Control: Off target Cpgs are
    unaffected](#control-off-target-cpgs-are-unaffected)
- [Figures](#figures)
  - [CpG extract comparison](#cpg-extract-comparison)
  - [DNAm measurement at non-existant/confounded
    CpGs](#dnam-measurement-at-non-existantconfounded-cpgs)
  - [DNAm at valid CpGs](#dnam-at-valid-cpgs)
  - [Impact of coverage-thresholds](#impact-of-coverage-thresholds)
- [Evaluation of ‘non-confounding’
  heterozygotes](#evaluation-of-non-confounding-heterozygotes)

To test `methylfix`, we planted SNPs that form CpG genotypes that it
accounts for. Briefly, this was accomplished using the the following
pipeline:

1.  Scan hg38 chromosome 20 for candidate loci that can create scenarios
    handled by `methylfix` - e.g. Homozygous
    create/destroy/create-destroy, Heterozygous
    confounding/non-confounding etc…
2.  Plant variants, with known “mutations” to form XXX replicates of
    each type
3.  Build two haplotypes from the planted SNP VCF
4.  Simulate reads from each haplotype (`BSBolt`) that contain splanted
    mutations
5.  Perform analyses

- Analysis 1: Align simulated data to hg38 (default)
- Analysis 2: Run methylfix using VCF + chromosome 20 as input and
  re-quantify.

This document is the code to assess how the standard extract
(Analysis 1) compares to running `methylfix` and re-extracting (Analysis
2). During the process of identifying candidate loci, the script we
wrote also dictates if the resulting CpG should or should not be
extracted (i.e. quantified) based on the impact of the genetic variant.

> Expectation: Planted sites with `should_quantify = False` should not
> appear in the `methylfix` modified genome. How these same planted
> sites behave in the default analysis will vary.

## Data processing

### Load data

We start with three key datasets

- `bedgraphs`: CpG quantification (`methyldackel`) results for analyses
  1 and 2
- `snps`: Details of the planted SNPs
- `expected`: Planted sites and the *a priori* CpG classification
  expectation
  - This data is derived from the planted `snps` table above

To the `expected` object we add the type of substitution.

**bedGraph table example**

``` r
bedgraphs <- list(
    a1 = fn_read_bedgraph(file.path(analyses, "analysis_1", "a1_CpG.bedGraph")),
    a2 = fn_read_bedgraph(file.path(analyses, "analysis_2", "a2_CpG.bedGraph"))
)

head(bedgraphs$a1) |>
    fn_gt_md()
```

<div id="dugnobngcd" style="padding-left:0px;padding-right:0px;padding-top:10px;padding-bottom:10px;overflow-x:auto;overflow-y:auto;width:auto;height:auto;">
<style>#dugnobngcd table {
  font-family: system-ui, 'Segoe UI', Roboto, Helvetica, Arial, sans-serif, 'Apple Color Emoji', 'Segoe UI Emoji', 'Segoe UI Symbol', 'Noto Color Emoji';
  -webkit-font-smoothing: antialiased;
  -moz-osx-font-smoothing: grayscale;
}
&#10;#dugnobngcd thead, #dugnobngcd tbody, #dugnobngcd tfoot, #dugnobngcd tr, #dugnobngcd td, #dugnobngcd th {
  border-style: none;
}
&#10;#dugnobngcd p {
  margin: 0;
  padding: 0;
}
&#10;#dugnobngcd .gt_table {
  display: table;
  border-collapse: collapse;
  line-height: normal;
  margin-left: auto;
  margin-right: auto;
  color: #333333;
  font-size: 16px;
  font-weight: normal;
  font-style: normal;
  background-color: #FFFFFF;
  width: auto;
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #A8A8A8;
  border-right-style: none;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #A8A8A8;
  border-left-style: none;
  border-left-width: 2px;
  border-left-color: #D3D3D3;
}
&#10;#dugnobngcd .gt_caption {
  padding-top: 4px;
  padding-bottom: 4px;
}
&#10;#dugnobngcd .gt_title {
  color: #333333;
  font-size: 125%;
  font-weight: initial;
  padding-top: 4px;
  padding-bottom: 4px;
  padding-left: 5px;
  padding-right: 5px;
  border-bottom-color: #FFFFFF;
  border-bottom-width: 0;
}
&#10;#dugnobngcd .gt_subtitle {
  color: #333333;
  font-size: 85%;
  font-weight: initial;
  padding-top: 3px;
  padding-bottom: 5px;
  padding-left: 5px;
  padding-right: 5px;
  border-top-color: #FFFFFF;
  border-top-width: 0;
}
&#10;#dugnobngcd .gt_heading {
  background-color: #FFFFFF;
  text-align: center;
  border-bottom-color: #FFFFFF;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
}
&#10;#dugnobngcd .gt_bottom_border {
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
}
&#10;#dugnobngcd .gt_col_headings {
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
}
&#10;#dugnobngcd .gt_col_heading {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: normal;
  text-transform: inherit;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
  vertical-align: bottom;
  padding-top: 5px;
  padding-bottom: 6px;
  padding-left: 5px;
  padding-right: 5px;
  overflow-x: hidden;
}
&#10;#dugnobngcd .gt_column_spanner_outer {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: normal;
  text-transform: inherit;
  padding-top: 0;
  padding-bottom: 0;
  padding-left: 4px;
  padding-right: 4px;
}
&#10;#dugnobngcd .gt_column_spanner_outer:first-child {
  padding-left: 0;
}
&#10;#dugnobngcd .gt_column_spanner_outer:last-child {
  padding-right: 0;
}
&#10;#dugnobngcd .gt_column_spanner {
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  vertical-align: bottom;
  padding-top: 5px;
  padding-bottom: 5px;
  overflow-x: hidden;
  display: inline-block;
  width: 100%;
}
&#10;#dugnobngcd .gt_spanner_row {
  border-bottom-style: hidden;
}
&#10;#dugnobngcd .gt_group_heading {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  text-transform: inherit;
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
  vertical-align: middle;
  text-align: left;
}
&#10;#dugnobngcd .gt_empty_group_heading {
  padding: 0.5px;
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  vertical-align: middle;
}
&#10;#dugnobngcd .gt_from_md > :first-child {
  margin-top: 0;
}
&#10;#dugnobngcd .gt_from_md > :last-child {
  margin-bottom: 0;
}
&#10;#dugnobngcd .gt_row {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  margin: 10px;
  border-top-style: solid;
  border-top-width: 1px;
  border-top-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
  vertical-align: middle;
  overflow-x: hidden;
}
&#10;#dugnobngcd .gt_stub {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  text-transform: inherit;
  border-right-style: solid;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#dugnobngcd .gt_stub_row_group {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  text-transform: inherit;
  border-right-style: solid;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
  padding-left: 5px;
  padding-right: 5px;
  vertical-align: top;
}
&#10;#dugnobngcd .gt_row_group_first td {
  border-top-width: 2px;
}
&#10;#dugnobngcd .gt_row_group_first th {
  border-top-width: 2px;
}
&#10;#dugnobngcd .gt_summary_row {
  color: #333333;
  background-color: #FFFFFF;
  text-transform: inherit;
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#dugnobngcd .gt_first_summary_row {
  border-top-style: solid;
  border-top-color: #D3D3D3;
}
&#10;#dugnobngcd .gt_first_summary_row.thick {
  border-top-width: 2px;
}
&#10;#dugnobngcd .gt_last_summary_row {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
}
&#10;#dugnobngcd .gt_grand_summary_row {
  color: #333333;
  background-color: #FFFFFF;
  text-transform: inherit;
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#dugnobngcd .gt_first_grand_summary_row {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  border-top-style: double;
  border-top-width: 6px;
  border-top-color: #D3D3D3;
}
&#10;#dugnobngcd .gt_last_grand_summary_row_top {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  border-bottom-style: double;
  border-bottom-width: 6px;
  border-bottom-color: #D3D3D3;
}
&#10;#dugnobngcd .gt_striped {
  background-color: rgba(128, 128, 128, 0.05);
}
&#10;#dugnobngcd .gt_table_body {
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
}
&#10;#dugnobngcd .gt_footnotes {
  color: #333333;
  background-color: #FFFFFF;
  border-bottom-style: none;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 2px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
}
&#10;#dugnobngcd .gt_footnote {
  margin: 0px;
  font-size: 90%;
  padding-top: 4px;
  padding-bottom: 4px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#dugnobngcd .gt_sourcenotes {
  color: #333333;
  background-color: #FFFFFF;
  border-bottom-style: none;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 2px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
}
&#10;#dugnobngcd .gt_sourcenote {
  font-size: 90%;
  padding-top: 4px;
  padding-bottom: 4px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#dugnobngcd .gt_left {
  text-align: left;
}
&#10;#dugnobngcd .gt_center {
  text-align: center;
}
&#10;#dugnobngcd .gt_right {
  text-align: right;
  font-variant-numeric: tabular-nums;
}
&#10;#dugnobngcd .gt_font_normal {
  font-weight: normal;
}
&#10;#dugnobngcd .gt_font_bold {
  font-weight: bold;
}
&#10;#dugnobngcd .gt_font_italic {
  font-style: italic;
}
&#10;#dugnobngcd .gt_super {
  font-size: 65%;
}
&#10;#dugnobngcd .gt_footnote_marks {
  font-size: 75%;
  vertical-align: 0.4em;
  position: initial;
}
&#10;#dugnobngcd .gt_asterisk {
  font-size: 100%;
  vertical-align: 0;
}
&#10;#dugnobngcd .gt_indent_1 {
  text-indent: 5px;
}
&#10;#dugnobngcd .gt_indent_2 {
  text-indent: 10px;
}
&#10;#dugnobngcd .gt_indent_3 {
  text-indent: 15px;
}
&#10;#dugnobngcd .gt_indent_4 {
  text-indent: 20px;
}
&#10;#dugnobngcd .gt_indent_5 {
  text-indent: 25px;
}
&#10;#dugnobngcd .katex-display {
  display: inline-flex !important;
  margin-bottom: 0.75em !important;
}
&#10;#dugnobngcd div.Reactable > div.rt-table > div.rt-thead > div.rt-tr.rt-tr-group-header > div.rt-th-group:after {
  height: 0px !important;
}
</style>

| **chrom** | **start** | **end** | **beta** | **coverage** |
|-----------|-----------|---------|----------|--------------|
| chr20     | 60,008    | 60,010  | 100      | 2            |
| chr20     | 60,119    | 60,121  | 80       | 10           |
| chr20     | 60,578    | 60,580  | 33       | 12           |
| chr20     | 60,693    | 60,695  | 52       | 25           |
| chr20     | 60,738    | 60,740  | 77       | 27           |
| chr20     | 60,767    | 60,769  | 77       | 27           |

</div>

**SNP table example**

``` r
# Pre-planted SNP table build by simulation scripts
snps <- read_tsv(
    here(sim_dir, "scenarios.tsv"),
    col_types = cols(pos = col_integer(), .default = col_character()),
    show_col_types = FALSE
) |>
    select(scenario_id, chrom, pos, ref, alt)

head(snps) |>
    fn_gt_md()
```

<div id="kedvbgyfbb" style="padding-left:0px;padding-right:0px;padding-top:10px;padding-bottom:10px;overflow-x:auto;overflow-y:auto;width:auto;height:auto;">
<style>#kedvbgyfbb table {
  font-family: system-ui, 'Segoe UI', Roboto, Helvetica, Arial, sans-serif, 'Apple Color Emoji', 'Segoe UI Emoji', 'Segoe UI Symbol', 'Noto Color Emoji';
  -webkit-font-smoothing: antialiased;
  -moz-osx-font-smoothing: grayscale;
}
&#10;#kedvbgyfbb thead, #kedvbgyfbb tbody, #kedvbgyfbb tfoot, #kedvbgyfbb tr, #kedvbgyfbb td, #kedvbgyfbb th {
  border-style: none;
}
&#10;#kedvbgyfbb p {
  margin: 0;
  padding: 0;
}
&#10;#kedvbgyfbb .gt_table {
  display: table;
  border-collapse: collapse;
  line-height: normal;
  margin-left: auto;
  margin-right: auto;
  color: #333333;
  font-size: 16px;
  font-weight: normal;
  font-style: normal;
  background-color: #FFFFFF;
  width: auto;
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #A8A8A8;
  border-right-style: none;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #A8A8A8;
  border-left-style: none;
  border-left-width: 2px;
  border-left-color: #D3D3D3;
}
&#10;#kedvbgyfbb .gt_caption {
  padding-top: 4px;
  padding-bottom: 4px;
}
&#10;#kedvbgyfbb .gt_title {
  color: #333333;
  font-size: 125%;
  font-weight: initial;
  padding-top: 4px;
  padding-bottom: 4px;
  padding-left: 5px;
  padding-right: 5px;
  border-bottom-color: #FFFFFF;
  border-bottom-width: 0;
}
&#10;#kedvbgyfbb .gt_subtitle {
  color: #333333;
  font-size: 85%;
  font-weight: initial;
  padding-top: 3px;
  padding-bottom: 5px;
  padding-left: 5px;
  padding-right: 5px;
  border-top-color: #FFFFFF;
  border-top-width: 0;
}
&#10;#kedvbgyfbb .gt_heading {
  background-color: #FFFFFF;
  text-align: center;
  border-bottom-color: #FFFFFF;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
}
&#10;#kedvbgyfbb .gt_bottom_border {
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
}
&#10;#kedvbgyfbb .gt_col_headings {
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
}
&#10;#kedvbgyfbb .gt_col_heading {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: normal;
  text-transform: inherit;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
  vertical-align: bottom;
  padding-top: 5px;
  padding-bottom: 6px;
  padding-left: 5px;
  padding-right: 5px;
  overflow-x: hidden;
}
&#10;#kedvbgyfbb .gt_column_spanner_outer {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: normal;
  text-transform: inherit;
  padding-top: 0;
  padding-bottom: 0;
  padding-left: 4px;
  padding-right: 4px;
}
&#10;#kedvbgyfbb .gt_column_spanner_outer:first-child {
  padding-left: 0;
}
&#10;#kedvbgyfbb .gt_column_spanner_outer:last-child {
  padding-right: 0;
}
&#10;#kedvbgyfbb .gt_column_spanner {
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  vertical-align: bottom;
  padding-top: 5px;
  padding-bottom: 5px;
  overflow-x: hidden;
  display: inline-block;
  width: 100%;
}
&#10;#kedvbgyfbb .gt_spanner_row {
  border-bottom-style: hidden;
}
&#10;#kedvbgyfbb .gt_group_heading {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  text-transform: inherit;
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
  vertical-align: middle;
  text-align: left;
}
&#10;#kedvbgyfbb .gt_empty_group_heading {
  padding: 0.5px;
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  vertical-align: middle;
}
&#10;#kedvbgyfbb .gt_from_md > :first-child {
  margin-top: 0;
}
&#10;#kedvbgyfbb .gt_from_md > :last-child {
  margin-bottom: 0;
}
&#10;#kedvbgyfbb .gt_row {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  margin: 10px;
  border-top-style: solid;
  border-top-width: 1px;
  border-top-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
  vertical-align: middle;
  overflow-x: hidden;
}
&#10;#kedvbgyfbb .gt_stub {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  text-transform: inherit;
  border-right-style: solid;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#kedvbgyfbb .gt_stub_row_group {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  text-transform: inherit;
  border-right-style: solid;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
  padding-left: 5px;
  padding-right: 5px;
  vertical-align: top;
}
&#10;#kedvbgyfbb .gt_row_group_first td {
  border-top-width: 2px;
}
&#10;#kedvbgyfbb .gt_row_group_first th {
  border-top-width: 2px;
}
&#10;#kedvbgyfbb .gt_summary_row {
  color: #333333;
  background-color: #FFFFFF;
  text-transform: inherit;
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#kedvbgyfbb .gt_first_summary_row {
  border-top-style: solid;
  border-top-color: #D3D3D3;
}
&#10;#kedvbgyfbb .gt_first_summary_row.thick {
  border-top-width: 2px;
}
&#10;#kedvbgyfbb .gt_last_summary_row {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
}
&#10;#kedvbgyfbb .gt_grand_summary_row {
  color: #333333;
  background-color: #FFFFFF;
  text-transform: inherit;
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#kedvbgyfbb .gt_first_grand_summary_row {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  border-top-style: double;
  border-top-width: 6px;
  border-top-color: #D3D3D3;
}
&#10;#kedvbgyfbb .gt_last_grand_summary_row_top {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  border-bottom-style: double;
  border-bottom-width: 6px;
  border-bottom-color: #D3D3D3;
}
&#10;#kedvbgyfbb .gt_striped {
  background-color: rgba(128, 128, 128, 0.05);
}
&#10;#kedvbgyfbb .gt_table_body {
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
}
&#10;#kedvbgyfbb .gt_footnotes {
  color: #333333;
  background-color: #FFFFFF;
  border-bottom-style: none;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 2px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
}
&#10;#kedvbgyfbb .gt_footnote {
  margin: 0px;
  font-size: 90%;
  padding-top: 4px;
  padding-bottom: 4px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#kedvbgyfbb .gt_sourcenotes {
  color: #333333;
  background-color: #FFFFFF;
  border-bottom-style: none;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 2px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
}
&#10;#kedvbgyfbb .gt_sourcenote {
  font-size: 90%;
  padding-top: 4px;
  padding-bottom: 4px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#kedvbgyfbb .gt_left {
  text-align: left;
}
&#10;#kedvbgyfbb .gt_center {
  text-align: center;
}
&#10;#kedvbgyfbb .gt_right {
  text-align: right;
  font-variant-numeric: tabular-nums;
}
&#10;#kedvbgyfbb .gt_font_normal {
  font-weight: normal;
}
&#10;#kedvbgyfbb .gt_font_bold {
  font-weight: bold;
}
&#10;#kedvbgyfbb .gt_font_italic {
  font-style: italic;
}
&#10;#kedvbgyfbb .gt_super {
  font-size: 65%;
}
&#10;#kedvbgyfbb .gt_footnote_marks {
  font-size: 75%;
  vertical-align: 0.4em;
  position: initial;
}
&#10;#kedvbgyfbb .gt_asterisk {
  font-size: 100%;
  vertical-align: 0;
}
&#10;#kedvbgyfbb .gt_indent_1 {
  text-indent: 5px;
}
&#10;#kedvbgyfbb .gt_indent_2 {
  text-indent: 10px;
}
&#10;#kedvbgyfbb .gt_indent_3 {
  text-indent: 15px;
}
&#10;#kedvbgyfbb .gt_indent_4 {
  text-indent: 20px;
}
&#10;#kedvbgyfbb .gt_indent_5 {
  text-indent: 25px;
}
&#10;#kedvbgyfbb .katex-display {
  display: inline-flex !important;
  margin-bottom: 0.75em !important;
}
&#10;#kedvbgyfbb div.Reactable > div.rt-table > div.rt-thead > div.rt-tr.rt-tr-group-header > div.rt-th-group:after {
  height: 0px !important;
}
</style>

| **scenario_id**      | **chrom** | **pos** | **ref** | **alt** |
|----------------------|-----------|---------|---------|---------|
| consec_phased_01_1   | chr20     | 60,005  | C       | T       |
| consec_phased_01_2   | chr20     | 60,006  | A       | G       |
| consec_unphased_01_1 | chr20     | 80,179  | C       | T       |
| consec_unphased_01_2 | chr20     | 80,180  | A       | G       |
| hom_create_01        | chr20     | 100,303 | T       | C       |
| hom_destroy_01       | chr20     | 101,324 | C       | T       |

</div>

**Expected table example**

``` r
# CpG contexts resulting from the SNP table above (also built by simulation scripts)
expected <- read_csv(
    here(sim_dir, "scenarios-expected-cpgs.csv"),
    show_col_types = FALSE
) |>
    fn_assign_class() |>
    left_join(
        snps |> select(scenario_id, pos, ref, alt), 
        by = "scenario_id"
    ) |>
    mutate(
        substitution = if_else(
            is.na(ref) | is.na(alt), 
            NA_character_, 
            str_c(ref, ">", alt)
        )
    )

head(expected) |>
    fn_gt_md()
```

<div id="hlbhymgfhm" style="padding-left:0px;padding-right:0px;padding-top:10px;padding-bottom:10px;overflow-x:auto;overflow-y:auto;width:auto;height:auto;">
<style>#hlbhymgfhm table {
  font-family: system-ui, 'Segoe UI', Roboto, Helvetica, Arial, sans-serif, 'Apple Color Emoji', 'Segoe UI Emoji', 'Segoe UI Symbol', 'Noto Color Emoji';
  -webkit-font-smoothing: antialiased;
  -moz-osx-font-smoothing: grayscale;
}
&#10;#hlbhymgfhm thead, #hlbhymgfhm tbody, #hlbhymgfhm tfoot, #hlbhymgfhm tr, #hlbhymgfhm td, #hlbhymgfhm th {
  border-style: none;
}
&#10;#hlbhymgfhm p {
  margin: 0;
  padding: 0;
}
&#10;#hlbhymgfhm .gt_table {
  display: table;
  border-collapse: collapse;
  line-height: normal;
  margin-left: auto;
  margin-right: auto;
  color: #333333;
  font-size: 16px;
  font-weight: normal;
  font-style: normal;
  background-color: #FFFFFF;
  width: auto;
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #A8A8A8;
  border-right-style: none;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #A8A8A8;
  border-left-style: none;
  border-left-width: 2px;
  border-left-color: #D3D3D3;
}
&#10;#hlbhymgfhm .gt_caption {
  padding-top: 4px;
  padding-bottom: 4px;
}
&#10;#hlbhymgfhm .gt_title {
  color: #333333;
  font-size: 125%;
  font-weight: initial;
  padding-top: 4px;
  padding-bottom: 4px;
  padding-left: 5px;
  padding-right: 5px;
  border-bottom-color: #FFFFFF;
  border-bottom-width: 0;
}
&#10;#hlbhymgfhm .gt_subtitle {
  color: #333333;
  font-size: 85%;
  font-weight: initial;
  padding-top: 3px;
  padding-bottom: 5px;
  padding-left: 5px;
  padding-right: 5px;
  border-top-color: #FFFFFF;
  border-top-width: 0;
}
&#10;#hlbhymgfhm .gt_heading {
  background-color: #FFFFFF;
  text-align: center;
  border-bottom-color: #FFFFFF;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
}
&#10;#hlbhymgfhm .gt_bottom_border {
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
}
&#10;#hlbhymgfhm .gt_col_headings {
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
}
&#10;#hlbhymgfhm .gt_col_heading {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: normal;
  text-transform: inherit;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
  vertical-align: bottom;
  padding-top: 5px;
  padding-bottom: 6px;
  padding-left: 5px;
  padding-right: 5px;
  overflow-x: hidden;
}
&#10;#hlbhymgfhm .gt_column_spanner_outer {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: normal;
  text-transform: inherit;
  padding-top: 0;
  padding-bottom: 0;
  padding-left: 4px;
  padding-right: 4px;
}
&#10;#hlbhymgfhm .gt_column_spanner_outer:first-child {
  padding-left: 0;
}
&#10;#hlbhymgfhm .gt_column_spanner_outer:last-child {
  padding-right: 0;
}
&#10;#hlbhymgfhm .gt_column_spanner {
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  vertical-align: bottom;
  padding-top: 5px;
  padding-bottom: 5px;
  overflow-x: hidden;
  display: inline-block;
  width: 100%;
}
&#10;#hlbhymgfhm .gt_spanner_row {
  border-bottom-style: hidden;
}
&#10;#hlbhymgfhm .gt_group_heading {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  text-transform: inherit;
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
  vertical-align: middle;
  text-align: left;
}
&#10;#hlbhymgfhm .gt_empty_group_heading {
  padding: 0.5px;
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  vertical-align: middle;
}
&#10;#hlbhymgfhm .gt_from_md > :first-child {
  margin-top: 0;
}
&#10;#hlbhymgfhm .gt_from_md > :last-child {
  margin-bottom: 0;
}
&#10;#hlbhymgfhm .gt_row {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  margin: 10px;
  border-top-style: solid;
  border-top-width: 1px;
  border-top-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
  vertical-align: middle;
  overflow-x: hidden;
}
&#10;#hlbhymgfhm .gt_stub {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  text-transform: inherit;
  border-right-style: solid;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#hlbhymgfhm .gt_stub_row_group {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  text-transform: inherit;
  border-right-style: solid;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
  padding-left: 5px;
  padding-right: 5px;
  vertical-align: top;
}
&#10;#hlbhymgfhm .gt_row_group_first td {
  border-top-width: 2px;
}
&#10;#hlbhymgfhm .gt_row_group_first th {
  border-top-width: 2px;
}
&#10;#hlbhymgfhm .gt_summary_row {
  color: #333333;
  background-color: #FFFFFF;
  text-transform: inherit;
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#hlbhymgfhm .gt_first_summary_row {
  border-top-style: solid;
  border-top-color: #D3D3D3;
}
&#10;#hlbhymgfhm .gt_first_summary_row.thick {
  border-top-width: 2px;
}
&#10;#hlbhymgfhm .gt_last_summary_row {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
}
&#10;#hlbhymgfhm .gt_grand_summary_row {
  color: #333333;
  background-color: #FFFFFF;
  text-transform: inherit;
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#hlbhymgfhm .gt_first_grand_summary_row {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  border-top-style: double;
  border-top-width: 6px;
  border-top-color: #D3D3D3;
}
&#10;#hlbhymgfhm .gt_last_grand_summary_row_top {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  border-bottom-style: double;
  border-bottom-width: 6px;
  border-bottom-color: #D3D3D3;
}
&#10;#hlbhymgfhm .gt_striped {
  background-color: rgba(128, 128, 128, 0.05);
}
&#10;#hlbhymgfhm .gt_table_body {
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
}
&#10;#hlbhymgfhm .gt_footnotes {
  color: #333333;
  background-color: #FFFFFF;
  border-bottom-style: none;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 2px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
}
&#10;#hlbhymgfhm .gt_footnote {
  margin: 0px;
  font-size: 90%;
  padding-top: 4px;
  padding-bottom: 4px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#hlbhymgfhm .gt_sourcenotes {
  color: #333333;
  background-color: #FFFFFF;
  border-bottom-style: none;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 2px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
}
&#10;#hlbhymgfhm .gt_sourcenote {
  font-size: 90%;
  padding-top: 4px;
  padding-bottom: 4px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#hlbhymgfhm .gt_left {
  text-align: left;
}
&#10;#hlbhymgfhm .gt_center {
  text-align: center;
}
&#10;#hlbhymgfhm .gt_right {
  text-align: right;
  font-variant-numeric: tabular-nums;
}
&#10;#hlbhymgfhm .gt_font_normal {
  font-weight: normal;
}
&#10;#hlbhymgfhm .gt_font_bold {
  font-weight: bold;
}
&#10;#hlbhymgfhm .gt_font_italic {
  font-style: italic;
}
&#10;#hlbhymgfhm .gt_super {
  font-size: 65%;
}
&#10;#hlbhymgfhm .gt_footnote_marks {
  font-size: 75%;
  vertical-align: 0.4em;
  position: initial;
}
&#10;#hlbhymgfhm .gt_asterisk {
  font-size: 100%;
  vertical-align: 0;
}
&#10;#hlbhymgfhm .gt_indent_1 {
  text-indent: 5px;
}
&#10;#hlbhymgfhm .gt_indent_2 {
  text-indent: 10px;
}
&#10;#hlbhymgfhm .gt_indent_3 {
  text-indent: 15px;
}
&#10;#hlbhymgfhm .gt_indent_4 {
  text-indent: 20px;
}
&#10;#hlbhymgfhm .gt_indent_5 {
  text-indent: 25px;
}
&#10;#hlbhymgfhm .katex-display {
  display: inline-flex !important;
  margin-bottom: 0.75em !important;
}
&#10;#hlbhymgfhm div.Reactable > div.rt-table > div.rt-thead > div.rt-tr.rt-tr-group-header > div.rt-th-group:after {
  height: 0px !important;
}
</style>

| **scenario_id** | **chrom** | **start** | **end** | **present_hap1** | **present_hap2** | **should_quantify** | **expected_snp_class** | **flavour** | **has_cpg** | **record_type** | **class_id** | **pos** | **ref** | **alt** | **substitution** |
|----|----|----|----|----|----|----|----|----|----|----|----|----|----|----|----|
| consec_phased_01 | chr20 | 60,004 | 60,006 | TRUE | FALSE | yes | phased_group | nc_opposite | TRUE | cpg | phased_nc | NA | NA | NA | NA |
| consec_unphased_01 | chr20 | 80,178 | 80,180 | NA | NA | no | ambiguous | ambiguous | TRUE | cpg | unphased | NA | NA | NA | NA |
| hom_create_01 | chr20 | 100,302 | 100,304 | TRUE | TRUE | yes | hom_sub | hom_create | TRUE | cpg | hom_create | 100,303 | T | C | T\>C |
| hom_destroy_01 | chr20 | 101,323 | 101,325 | FALSE | FALSE | no | hom_sub | hom_destroy | TRUE | cpg | hom_destroy | 101,324 | C | T | C\>T |
| het_denovo_01 | chr20 | 120,435 | 120,437 | FALSE | TRUE | yes | non-confounding | non-confounding | TRUE | cpg | denovo_nc | 120,436 | A | C | A\>C |
| het_existing_01 | chr20 | 121,505 | 121,507 | TRUE | FALSE | yes | non-confounding | non-confounding | TRUE | cpg | het_existing_nc | 121,506 | C | A | C\>A |

</div>

### Update beta\_, coverage\_ and call\_ status for cpg/ignore scenarios

Next we partition out by planted scenario type - `cpg` and `ignore`.

- `cpg`: The planted SNP intersects/creates/destroys a CpG
- `ignore`: The planted SNP has no impact on CpG content

> NOTE: ‘ignore’ here is not the same as ‘ignore’ in the actual
> methylfix output

For `cpg`, we add columns **beta\_**, **coverage\_** and **call\_** for
both analysis 1 and analysis 2.

For `ignore` we simply add **called\_** (other columns are not
applicable).

``` r
cpg <- expected |> filter(record_type == "cpg")
ignore <- expected |> filter(record_type == "snp")


# Adding analysis 1/2 columns independently to 'cpg' dataframe
cpg <- fn_score_calls(cpg, bedgraphs$a1, "a1")
cpg <- fn_score_calls(cpg, bedgraphs$a2, "a2")

# Called status for 'ignore' SNPs
ignore_a1 <- fn_score_ignore(ignore, bedgraphs$a1) |>
  select(scenario_id, called_a1 = called)
ignore_a2 <- fn_score_ignore(ignore, bedgraphs$a2) |>
  select(scenario_id, called_a2 = called)
ignore <- list(ignore, ignore_a1, ignore_a2) |>
    reduce(left_join) |>
    mutate(
        beta_a1 = NA_real_, 
        coverage_a1 = NA_real_, 
        beta_a2 = NA_real_, 
        coverage_a2 = NA_real_
    )
```

    Joining with `by = join_by(scenario_id)`
    Joining with `by = join_by(scenario_id)`

``` r
head(cpg) |>
    fn_gt_md()
```

<div id="lonohpehfv" style="padding-left:0px;padding-right:0px;padding-top:10px;padding-bottom:10px;overflow-x:auto;overflow-y:auto;width:auto;height:auto;">
<style>#lonohpehfv table {
  font-family: system-ui, 'Segoe UI', Roboto, Helvetica, Arial, sans-serif, 'Apple Color Emoji', 'Segoe UI Emoji', 'Segoe UI Symbol', 'Noto Color Emoji';
  -webkit-font-smoothing: antialiased;
  -moz-osx-font-smoothing: grayscale;
}
&#10;#lonohpehfv thead, #lonohpehfv tbody, #lonohpehfv tfoot, #lonohpehfv tr, #lonohpehfv td, #lonohpehfv th {
  border-style: none;
}
&#10;#lonohpehfv p {
  margin: 0;
  padding: 0;
}
&#10;#lonohpehfv .gt_table {
  display: table;
  border-collapse: collapse;
  line-height: normal;
  margin-left: auto;
  margin-right: auto;
  color: #333333;
  font-size: 16px;
  font-weight: normal;
  font-style: normal;
  background-color: #FFFFFF;
  width: auto;
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #A8A8A8;
  border-right-style: none;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #A8A8A8;
  border-left-style: none;
  border-left-width: 2px;
  border-left-color: #D3D3D3;
}
&#10;#lonohpehfv .gt_caption {
  padding-top: 4px;
  padding-bottom: 4px;
}
&#10;#lonohpehfv .gt_title {
  color: #333333;
  font-size: 125%;
  font-weight: initial;
  padding-top: 4px;
  padding-bottom: 4px;
  padding-left: 5px;
  padding-right: 5px;
  border-bottom-color: #FFFFFF;
  border-bottom-width: 0;
}
&#10;#lonohpehfv .gt_subtitle {
  color: #333333;
  font-size: 85%;
  font-weight: initial;
  padding-top: 3px;
  padding-bottom: 5px;
  padding-left: 5px;
  padding-right: 5px;
  border-top-color: #FFFFFF;
  border-top-width: 0;
}
&#10;#lonohpehfv .gt_heading {
  background-color: #FFFFFF;
  text-align: center;
  border-bottom-color: #FFFFFF;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
}
&#10;#lonohpehfv .gt_bottom_border {
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
}
&#10;#lonohpehfv .gt_col_headings {
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
}
&#10;#lonohpehfv .gt_col_heading {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: normal;
  text-transform: inherit;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
  vertical-align: bottom;
  padding-top: 5px;
  padding-bottom: 6px;
  padding-left: 5px;
  padding-right: 5px;
  overflow-x: hidden;
}
&#10;#lonohpehfv .gt_column_spanner_outer {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: normal;
  text-transform: inherit;
  padding-top: 0;
  padding-bottom: 0;
  padding-left: 4px;
  padding-right: 4px;
}
&#10;#lonohpehfv .gt_column_spanner_outer:first-child {
  padding-left: 0;
}
&#10;#lonohpehfv .gt_column_spanner_outer:last-child {
  padding-right: 0;
}
&#10;#lonohpehfv .gt_column_spanner {
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  vertical-align: bottom;
  padding-top: 5px;
  padding-bottom: 5px;
  overflow-x: hidden;
  display: inline-block;
  width: 100%;
}
&#10;#lonohpehfv .gt_spanner_row {
  border-bottom-style: hidden;
}
&#10;#lonohpehfv .gt_group_heading {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  text-transform: inherit;
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
  vertical-align: middle;
  text-align: left;
}
&#10;#lonohpehfv .gt_empty_group_heading {
  padding: 0.5px;
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  vertical-align: middle;
}
&#10;#lonohpehfv .gt_from_md > :first-child {
  margin-top: 0;
}
&#10;#lonohpehfv .gt_from_md > :last-child {
  margin-bottom: 0;
}
&#10;#lonohpehfv .gt_row {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  margin: 10px;
  border-top-style: solid;
  border-top-width: 1px;
  border-top-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
  vertical-align: middle;
  overflow-x: hidden;
}
&#10;#lonohpehfv .gt_stub {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  text-transform: inherit;
  border-right-style: solid;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#lonohpehfv .gt_stub_row_group {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  text-transform: inherit;
  border-right-style: solid;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
  padding-left: 5px;
  padding-right: 5px;
  vertical-align: top;
}
&#10;#lonohpehfv .gt_row_group_first td {
  border-top-width: 2px;
}
&#10;#lonohpehfv .gt_row_group_first th {
  border-top-width: 2px;
}
&#10;#lonohpehfv .gt_summary_row {
  color: #333333;
  background-color: #FFFFFF;
  text-transform: inherit;
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#lonohpehfv .gt_first_summary_row {
  border-top-style: solid;
  border-top-color: #D3D3D3;
}
&#10;#lonohpehfv .gt_first_summary_row.thick {
  border-top-width: 2px;
}
&#10;#lonohpehfv .gt_last_summary_row {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
}
&#10;#lonohpehfv .gt_grand_summary_row {
  color: #333333;
  background-color: #FFFFFF;
  text-transform: inherit;
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#lonohpehfv .gt_first_grand_summary_row {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  border-top-style: double;
  border-top-width: 6px;
  border-top-color: #D3D3D3;
}
&#10;#lonohpehfv .gt_last_grand_summary_row_top {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  border-bottom-style: double;
  border-bottom-width: 6px;
  border-bottom-color: #D3D3D3;
}
&#10;#lonohpehfv .gt_striped {
  background-color: rgba(128, 128, 128, 0.05);
}
&#10;#lonohpehfv .gt_table_body {
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
}
&#10;#lonohpehfv .gt_footnotes {
  color: #333333;
  background-color: #FFFFFF;
  border-bottom-style: none;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 2px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
}
&#10;#lonohpehfv .gt_footnote {
  margin: 0px;
  font-size: 90%;
  padding-top: 4px;
  padding-bottom: 4px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#lonohpehfv .gt_sourcenotes {
  color: #333333;
  background-color: #FFFFFF;
  border-bottom-style: none;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 2px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
}
&#10;#lonohpehfv .gt_sourcenote {
  font-size: 90%;
  padding-top: 4px;
  padding-bottom: 4px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#lonohpehfv .gt_left {
  text-align: left;
}
&#10;#lonohpehfv .gt_center {
  text-align: center;
}
&#10;#lonohpehfv .gt_right {
  text-align: right;
  font-variant-numeric: tabular-nums;
}
&#10;#lonohpehfv .gt_font_normal {
  font-weight: normal;
}
&#10;#lonohpehfv .gt_font_bold {
  font-weight: bold;
}
&#10;#lonohpehfv .gt_font_italic {
  font-style: italic;
}
&#10;#lonohpehfv .gt_super {
  font-size: 65%;
}
&#10;#lonohpehfv .gt_footnote_marks {
  font-size: 75%;
  vertical-align: 0.4em;
  position: initial;
}
&#10;#lonohpehfv .gt_asterisk {
  font-size: 100%;
  vertical-align: 0;
}
&#10;#lonohpehfv .gt_indent_1 {
  text-indent: 5px;
}
&#10;#lonohpehfv .gt_indent_2 {
  text-indent: 10px;
}
&#10;#lonohpehfv .gt_indent_3 {
  text-indent: 15px;
}
&#10;#lonohpehfv .gt_indent_4 {
  text-indent: 20px;
}
&#10;#lonohpehfv .gt_indent_5 {
  text-indent: 25px;
}
&#10;#lonohpehfv .katex-display {
  display: inline-flex !important;
  margin-bottom: 0.75em !important;
}
&#10;#lonohpehfv div.Reactable > div.rt-table > div.rt-thead > div.rt-tr.rt-tr-group-header > div.rt-th-group:after {
  height: 0px !important;
}
</style>

| **scenario_id** | **chrom** | **start** | **end** | **present_hap1** | **present_hap2** | **should_quantify** | **expected_snp_class** | **flavour** | **has_cpg** | **record_type** | **class_id** | **pos** | **ref** | **alt** | **substitution** | **beta_a1** | **coverage_a1** | **called_a1** | **beta_a2** | **coverage_a2** | **called_a2** |
|----|----|----|----|----|----|----|----|----|----|----|----|----|----|----|----|----|----|----|----|----|----|
| consec_phased_01 | chr20 | 60,004 | 60,006 | TRUE | FALSE | yes | phased_group | nc_opposite | TRUE | cpg | phased_nc | NA | NA | NA | NA | NA | NA | FALSE | 0 | 2 | TRUE |
| consec_unphased_01 | chr20 | 80,178 | 80,180 | NA | NA | no | ambiguous | ambiguous | TRUE | cpg | unphased | NA | NA | NA | NA | NA | NA | FALSE | NA | NA | FALSE |
| hom_create_01 | chr20 | 100,302 | 100,304 | TRUE | TRUE | yes | hom_sub | hom_create | TRUE | cpg | hom_create | 100,303 | T | C | T\>C | NA | NA | FALSE | 25 | 20 | TRUE |
| hom_destroy_01 | chr20 | 101,323 | 101,325 | FALSE | FALSE | no | hom_sub | hom_destroy | TRUE | cpg | hom_destroy | 101,324 | C | T | C\>T | 0 | 34 | TRUE | NA | NA | FALSE |
| het_denovo_01 | chr20 | 120,435 | 120,437 | FALSE | TRUE | yes | non-confounding | non-confounding | TRUE | cpg | denovo_nc | 120,436 | A | C | A\>C | NA | NA | FALSE | 26 | 26 | TRUE |
| het_existing_01 | chr20 | 121,505 | 121,507 | TRUE | FALSE | yes | non-confounding | non-confounding | TRUE | cpg | het_existing_nc | 121,506 | C | A | C\>A | 41 | 24 | TRUE | 41 | 24 | TRUE |

</div>

### Score analysis 1 and 2 against ‘expected’ outcomes

Now we can score the planted scenarios by comparing analysis 1 and 2
results to the expected outcomes defined *a priori*. The output is a
summary table of counts that can be visualised.

``` r
scored <- bind_rows(cpg, ignore) |>
    mutate(
        mismatch_a1 = (should_quantify == "yes") != called_a1,
        mismatch_a2 = (should_quantify == "yes") != called_a2
    )

n_cpg <- sum(scored$record_type == "cpg")
n_snp <- sum(scored$record_type == "snp")

if (!identical(c(n_cpg, n_snp), c(616L, 50L))) {
  stop("expected 616 CpG rows and 50 ignore SNPs, got ", n_cpg, ", ", n_snp)
}

# Add in class names + order metadata columns
# NOTE: Some redundancy here with 'class_order' and 'class_label' not being used
# except for ordering... can remove from here and leave below?
calls <- scored |>
    left_join(class_labels, by = "class_id") |>
    select(
        class_order, class_id, class_label, scenario_id, chrom, start, end,
        record_type, flavour, should_quantify, substitution,
        called_a1, called_a2, mismatch_a1, mismatch_a2,
        beta_a1, coverage_a1, beta_a2, coverage_a2
    ) |>
    arrange(class_order, start)

class_summary <- scored |>
    summarise(
        n_expect = n_distinct(should_quantify),
        n_planted = n(),
        expected_inclusion = if_else(first(should_quantify) == "yes", "called", "absent"),
        n_called_a1 = sum(called_a1),
        n_called_a2 = sum(called_a2),
        n_mismatch_a1 = sum(mismatch_a1),
        n_mismatch_a2 = sum(mismatch_a2),
        median_coverage_a1 = fn_median_called(coverage_a1, called_a1),
        median_coverage_a2 = fn_median_called(coverage_a2, called_a2),
        median_beta_a1 = fn_median_called(beta_a1, called_a1),
        median_beta_a2 = fn_median_called(beta_a2, called_a2),
        .by = class_id
    )

class_summary <- class_labels |>
    left_join(class_summary, by = "class_id") |>
    mutate(n_planted = replace_na(n_planted, 0L)) |>
    arrange(class_order)

class_summary |>
    fn_gt_md()
```

<div id="avismadxyb" style="padding-left:0px;padding-right:0px;padding-top:10px;padding-bottom:10px;overflow-x:auto;overflow-y:auto;width:auto;height:auto;">
<style>#avismadxyb table {
  font-family: system-ui, 'Segoe UI', Roboto, Helvetica, Arial, sans-serif, 'Apple Color Emoji', 'Segoe UI Emoji', 'Segoe UI Symbol', 'Noto Color Emoji';
  -webkit-font-smoothing: antialiased;
  -moz-osx-font-smoothing: grayscale;
}
&#10;#avismadxyb thead, #avismadxyb tbody, #avismadxyb tfoot, #avismadxyb tr, #avismadxyb td, #avismadxyb th {
  border-style: none;
}
&#10;#avismadxyb p {
  margin: 0;
  padding: 0;
}
&#10;#avismadxyb .gt_table {
  display: table;
  border-collapse: collapse;
  line-height: normal;
  margin-left: auto;
  margin-right: auto;
  color: #333333;
  font-size: 16px;
  font-weight: normal;
  font-style: normal;
  background-color: #FFFFFF;
  width: auto;
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #A8A8A8;
  border-right-style: none;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #A8A8A8;
  border-left-style: none;
  border-left-width: 2px;
  border-left-color: #D3D3D3;
}
&#10;#avismadxyb .gt_caption {
  padding-top: 4px;
  padding-bottom: 4px;
}
&#10;#avismadxyb .gt_title {
  color: #333333;
  font-size: 125%;
  font-weight: initial;
  padding-top: 4px;
  padding-bottom: 4px;
  padding-left: 5px;
  padding-right: 5px;
  border-bottom-color: #FFFFFF;
  border-bottom-width: 0;
}
&#10;#avismadxyb .gt_subtitle {
  color: #333333;
  font-size: 85%;
  font-weight: initial;
  padding-top: 3px;
  padding-bottom: 5px;
  padding-left: 5px;
  padding-right: 5px;
  border-top-color: #FFFFFF;
  border-top-width: 0;
}
&#10;#avismadxyb .gt_heading {
  background-color: #FFFFFF;
  text-align: center;
  border-bottom-color: #FFFFFF;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
}
&#10;#avismadxyb .gt_bottom_border {
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
}
&#10;#avismadxyb .gt_col_headings {
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
}
&#10;#avismadxyb .gt_col_heading {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: normal;
  text-transform: inherit;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
  vertical-align: bottom;
  padding-top: 5px;
  padding-bottom: 6px;
  padding-left: 5px;
  padding-right: 5px;
  overflow-x: hidden;
}
&#10;#avismadxyb .gt_column_spanner_outer {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: normal;
  text-transform: inherit;
  padding-top: 0;
  padding-bottom: 0;
  padding-left: 4px;
  padding-right: 4px;
}
&#10;#avismadxyb .gt_column_spanner_outer:first-child {
  padding-left: 0;
}
&#10;#avismadxyb .gt_column_spanner_outer:last-child {
  padding-right: 0;
}
&#10;#avismadxyb .gt_column_spanner {
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  vertical-align: bottom;
  padding-top: 5px;
  padding-bottom: 5px;
  overflow-x: hidden;
  display: inline-block;
  width: 100%;
}
&#10;#avismadxyb .gt_spanner_row {
  border-bottom-style: hidden;
}
&#10;#avismadxyb .gt_group_heading {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  text-transform: inherit;
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
  vertical-align: middle;
  text-align: left;
}
&#10;#avismadxyb .gt_empty_group_heading {
  padding: 0.5px;
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  vertical-align: middle;
}
&#10;#avismadxyb .gt_from_md > :first-child {
  margin-top: 0;
}
&#10;#avismadxyb .gt_from_md > :last-child {
  margin-bottom: 0;
}
&#10;#avismadxyb .gt_row {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  margin: 10px;
  border-top-style: solid;
  border-top-width: 1px;
  border-top-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
  vertical-align: middle;
  overflow-x: hidden;
}
&#10;#avismadxyb .gt_stub {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  text-transform: inherit;
  border-right-style: solid;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#avismadxyb .gt_stub_row_group {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  text-transform: inherit;
  border-right-style: solid;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
  padding-left: 5px;
  padding-right: 5px;
  vertical-align: top;
}
&#10;#avismadxyb .gt_row_group_first td {
  border-top-width: 2px;
}
&#10;#avismadxyb .gt_row_group_first th {
  border-top-width: 2px;
}
&#10;#avismadxyb .gt_summary_row {
  color: #333333;
  background-color: #FFFFFF;
  text-transform: inherit;
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#avismadxyb .gt_first_summary_row {
  border-top-style: solid;
  border-top-color: #D3D3D3;
}
&#10;#avismadxyb .gt_first_summary_row.thick {
  border-top-width: 2px;
}
&#10;#avismadxyb .gt_last_summary_row {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
}
&#10;#avismadxyb .gt_grand_summary_row {
  color: #333333;
  background-color: #FFFFFF;
  text-transform: inherit;
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#avismadxyb .gt_first_grand_summary_row {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  border-top-style: double;
  border-top-width: 6px;
  border-top-color: #D3D3D3;
}
&#10;#avismadxyb .gt_last_grand_summary_row_top {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  border-bottom-style: double;
  border-bottom-width: 6px;
  border-bottom-color: #D3D3D3;
}
&#10;#avismadxyb .gt_striped {
  background-color: rgba(128, 128, 128, 0.05);
}
&#10;#avismadxyb .gt_table_body {
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
}
&#10;#avismadxyb .gt_footnotes {
  color: #333333;
  background-color: #FFFFFF;
  border-bottom-style: none;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 2px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
}
&#10;#avismadxyb .gt_footnote {
  margin: 0px;
  font-size: 90%;
  padding-top: 4px;
  padding-bottom: 4px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#avismadxyb .gt_sourcenotes {
  color: #333333;
  background-color: #FFFFFF;
  border-bottom-style: none;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 2px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
}
&#10;#avismadxyb .gt_sourcenote {
  font-size: 90%;
  padding-top: 4px;
  padding-bottom: 4px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#avismadxyb .gt_left {
  text-align: left;
}
&#10;#avismadxyb .gt_center {
  text-align: center;
}
&#10;#avismadxyb .gt_right {
  text-align: right;
  font-variant-numeric: tabular-nums;
}
&#10;#avismadxyb .gt_font_normal {
  font-weight: normal;
}
&#10;#avismadxyb .gt_font_bold {
  font-weight: bold;
}
&#10;#avismadxyb .gt_font_italic {
  font-style: italic;
}
&#10;#avismadxyb .gt_super {
  font-size: 65%;
}
&#10;#avismadxyb .gt_footnote_marks {
  font-size: 75%;
  vertical-align: 0.4em;
  position: initial;
}
&#10;#avismadxyb .gt_asterisk {
  font-size: 100%;
  vertical-align: 0;
}
&#10;#avismadxyb .gt_indent_1 {
  text-indent: 5px;
}
&#10;#avismadxyb .gt_indent_2 {
  text-indent: 10px;
}
&#10;#avismadxyb .gt_indent_3 {
  text-indent: 15px;
}
&#10;#avismadxyb .gt_indent_4 {
  text-indent: 20px;
}
&#10;#avismadxyb .gt_indent_5 {
  text-indent: 25px;
}
&#10;#avismadxyb .katex-display {
  display: inline-flex !important;
  margin-bottom: 0.75em !important;
}
&#10;#avismadxyb div.Reactable > div.rt-table > div.rt-thead > div.rt-tr.rt-tr-group-header > div.rt-th-group:after {
  height: 0px !important;
}
</style>

| **class_id** | **class_label** | **class_order** | **n_expect** | **n_planted** | **expected_inclusion** | **n_called_a1** | **n_called_a2** | **n_mismatch_a1** | **n_mismatch_a2** | **median_coverage_a1** | **median_coverage_a2** | **median_beta_a1** | **median_beta_a2** |
|----|----|----|----|----|----|----|----|----|----|----|----|----|----|
| hom_create | Created | 0 | 1 | 50 | called | 0 | 49 | 50 | 1 | NA | 29 | NA | 56 |
| hom_destroy | Destroyed | 1 | 1 | 50 | absent | 49 | 0 | 49 | 0 | 18 | NA | 0 | NA |
| hom_both_create | Create & destroy (created) | 2 | 1 | 50 | called | 0 | 50 | 50 | 0 | NA | 25.5 | NA | 50.5 |
| hom_both_destroy | Create & destroy (destroyed) | 3 | 1 | 50 | absent | 50 | 0 | 50 | 0 | 13 | NA | 0 | NA |
| het_existing_nc | Existing CpG non-confounding | 4 | 1 | 50 | called | 49 | 49 | 1 | 1 | 20 | 20 | 35 | 35 |
| het_existing_cf | Existing CpG confounding | 5 | 1 | 50 | absent | 48 | 0 | 48 | 0 | 25.5 | NA | 33 | NA |
| denovo_nc | De novo non-confounding | 6 | 1 | 50 | called | 0 | 49 | 50 | 1 | NA | 22 | NA | 33 |
| denovo_cf | De novo confounding | 7 | 1 | 50 | absent | 0 | 0 | 0 | 0 | NA | NA | NA | NA |
| offset | Offset | 8 | 1 | 100 | absent | 49 | 0 | 49 | 0 | 21 | NA | 42 | NA |
| phased_nc | Non-confounding | 9 | 1 | 17 | called | 0 | 17 | 17 | 0 | NA | 26 | NA | 25 |
| phased_flank | Confounding | 10 | 1 | 17 | absent | 0 | 0 | 0 | 0 | NA | NA | NA | NA |
| stagger | Offset | 11 | 1 | 32 | absent | 16 | 0 | 16 | 0 | 21.5 | NA | 31.5 | NA |
| unphased | Ambiguous (unphased) | 12 | 1 | 50 | absent | 0 | 0 | 0 | 0 | NA | NA | NA | NA |
| ignore | Ignore | 13 | 1 | 50 | absent | 0 | 0 | 0 | 0 | NA | NA | NA | NA |

</div>

### Summary by SNP-type

Part of what we’re interested in is illustrating the impact of
destructive/confounding SNPs. Here we summarise by genotype the planted
SNPs that meet this criteria.

``` r
# types of substitutions
substitutions <- scored |>
    filter(class_id %in% panel_b, called_a1) |>
    summarise(
        n_called_a1 = n(),
        n_called_a2 = sum(called_a2),
        median_beta_a1 = median(beta_a1),
        median_coverage_a1 = median(coverage_a1),
        .by = c(class_id, substitution)
    ) |>
    left_join(class_labels, by = "class_id") |>
    arrange(class_order, substitution)


# Double check that a2 is 0 for all these scenarios
n_also_a2 <- sum(substitutions$n_called_a2)
if (n_also_a2 > 0) {
  message(
    "warning: ", n_also_a2,
    " panel B sites called in Analysis 1 are also called in Analysis 2"
  )
}

substitutions |>
    fn_gt_md()
```

<div id="qswxgmjefr" style="padding-left:0px;padding-right:0px;padding-top:10px;padding-bottom:10px;overflow-x:auto;overflow-y:auto;width:auto;height:auto;">
<style>#qswxgmjefr table {
  font-family: system-ui, 'Segoe UI', Roboto, Helvetica, Arial, sans-serif, 'Apple Color Emoji', 'Segoe UI Emoji', 'Segoe UI Symbol', 'Noto Color Emoji';
  -webkit-font-smoothing: antialiased;
  -moz-osx-font-smoothing: grayscale;
}
&#10;#qswxgmjefr thead, #qswxgmjefr tbody, #qswxgmjefr tfoot, #qswxgmjefr tr, #qswxgmjefr td, #qswxgmjefr th {
  border-style: none;
}
&#10;#qswxgmjefr p {
  margin: 0;
  padding: 0;
}
&#10;#qswxgmjefr .gt_table {
  display: table;
  border-collapse: collapse;
  line-height: normal;
  margin-left: auto;
  margin-right: auto;
  color: #333333;
  font-size: 16px;
  font-weight: normal;
  font-style: normal;
  background-color: #FFFFFF;
  width: auto;
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #A8A8A8;
  border-right-style: none;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #A8A8A8;
  border-left-style: none;
  border-left-width: 2px;
  border-left-color: #D3D3D3;
}
&#10;#qswxgmjefr .gt_caption {
  padding-top: 4px;
  padding-bottom: 4px;
}
&#10;#qswxgmjefr .gt_title {
  color: #333333;
  font-size: 125%;
  font-weight: initial;
  padding-top: 4px;
  padding-bottom: 4px;
  padding-left: 5px;
  padding-right: 5px;
  border-bottom-color: #FFFFFF;
  border-bottom-width: 0;
}
&#10;#qswxgmjefr .gt_subtitle {
  color: #333333;
  font-size: 85%;
  font-weight: initial;
  padding-top: 3px;
  padding-bottom: 5px;
  padding-left: 5px;
  padding-right: 5px;
  border-top-color: #FFFFFF;
  border-top-width: 0;
}
&#10;#qswxgmjefr .gt_heading {
  background-color: #FFFFFF;
  text-align: center;
  border-bottom-color: #FFFFFF;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
}
&#10;#qswxgmjefr .gt_bottom_border {
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
}
&#10;#qswxgmjefr .gt_col_headings {
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
}
&#10;#qswxgmjefr .gt_col_heading {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: normal;
  text-transform: inherit;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
  vertical-align: bottom;
  padding-top: 5px;
  padding-bottom: 6px;
  padding-left: 5px;
  padding-right: 5px;
  overflow-x: hidden;
}
&#10;#qswxgmjefr .gt_column_spanner_outer {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: normal;
  text-transform: inherit;
  padding-top: 0;
  padding-bottom: 0;
  padding-left: 4px;
  padding-right: 4px;
}
&#10;#qswxgmjefr .gt_column_spanner_outer:first-child {
  padding-left: 0;
}
&#10;#qswxgmjefr .gt_column_spanner_outer:last-child {
  padding-right: 0;
}
&#10;#qswxgmjefr .gt_column_spanner {
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  vertical-align: bottom;
  padding-top: 5px;
  padding-bottom: 5px;
  overflow-x: hidden;
  display: inline-block;
  width: 100%;
}
&#10;#qswxgmjefr .gt_spanner_row {
  border-bottom-style: hidden;
}
&#10;#qswxgmjefr .gt_group_heading {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  text-transform: inherit;
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
  vertical-align: middle;
  text-align: left;
}
&#10;#qswxgmjefr .gt_empty_group_heading {
  padding: 0.5px;
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  vertical-align: middle;
}
&#10;#qswxgmjefr .gt_from_md > :first-child {
  margin-top: 0;
}
&#10;#qswxgmjefr .gt_from_md > :last-child {
  margin-bottom: 0;
}
&#10;#qswxgmjefr .gt_row {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  margin: 10px;
  border-top-style: solid;
  border-top-width: 1px;
  border-top-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
  vertical-align: middle;
  overflow-x: hidden;
}
&#10;#qswxgmjefr .gt_stub {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  text-transform: inherit;
  border-right-style: solid;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#qswxgmjefr .gt_stub_row_group {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  text-transform: inherit;
  border-right-style: solid;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
  padding-left: 5px;
  padding-right: 5px;
  vertical-align: top;
}
&#10;#qswxgmjefr .gt_row_group_first td {
  border-top-width: 2px;
}
&#10;#qswxgmjefr .gt_row_group_first th {
  border-top-width: 2px;
}
&#10;#qswxgmjefr .gt_summary_row {
  color: #333333;
  background-color: #FFFFFF;
  text-transform: inherit;
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#qswxgmjefr .gt_first_summary_row {
  border-top-style: solid;
  border-top-color: #D3D3D3;
}
&#10;#qswxgmjefr .gt_first_summary_row.thick {
  border-top-width: 2px;
}
&#10;#qswxgmjefr .gt_last_summary_row {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
}
&#10;#qswxgmjefr .gt_grand_summary_row {
  color: #333333;
  background-color: #FFFFFF;
  text-transform: inherit;
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#qswxgmjefr .gt_first_grand_summary_row {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  border-top-style: double;
  border-top-width: 6px;
  border-top-color: #D3D3D3;
}
&#10;#qswxgmjefr .gt_last_grand_summary_row_top {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  border-bottom-style: double;
  border-bottom-width: 6px;
  border-bottom-color: #D3D3D3;
}
&#10;#qswxgmjefr .gt_striped {
  background-color: rgba(128, 128, 128, 0.05);
}
&#10;#qswxgmjefr .gt_table_body {
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
}
&#10;#qswxgmjefr .gt_footnotes {
  color: #333333;
  background-color: #FFFFFF;
  border-bottom-style: none;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 2px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
}
&#10;#qswxgmjefr .gt_footnote {
  margin: 0px;
  font-size: 90%;
  padding-top: 4px;
  padding-bottom: 4px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#qswxgmjefr .gt_sourcenotes {
  color: #333333;
  background-color: #FFFFFF;
  border-bottom-style: none;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 2px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
}
&#10;#qswxgmjefr .gt_sourcenote {
  font-size: 90%;
  padding-top: 4px;
  padding-bottom: 4px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#qswxgmjefr .gt_left {
  text-align: left;
}
&#10;#qswxgmjefr .gt_center {
  text-align: center;
}
&#10;#qswxgmjefr .gt_right {
  text-align: right;
  font-variant-numeric: tabular-nums;
}
&#10;#qswxgmjefr .gt_font_normal {
  font-weight: normal;
}
&#10;#qswxgmjefr .gt_font_bold {
  font-weight: bold;
}
&#10;#qswxgmjefr .gt_font_italic {
  font-style: italic;
}
&#10;#qswxgmjefr .gt_super {
  font-size: 65%;
}
&#10;#qswxgmjefr .gt_footnote_marks {
  font-size: 75%;
  vertical-align: 0.4em;
  position: initial;
}
&#10;#qswxgmjefr .gt_asterisk {
  font-size: 100%;
  vertical-align: 0;
}
&#10;#qswxgmjefr .gt_indent_1 {
  text-indent: 5px;
}
&#10;#qswxgmjefr .gt_indent_2 {
  text-indent: 10px;
}
&#10;#qswxgmjefr .gt_indent_3 {
  text-indent: 15px;
}
&#10;#qswxgmjefr .gt_indent_4 {
  text-indent: 20px;
}
&#10;#qswxgmjefr .gt_indent_5 {
  text-indent: 25px;
}
&#10;#qswxgmjefr .katex-display {
  display: inline-flex !important;
  margin-bottom: 0.75em !important;
}
&#10;#qswxgmjefr div.Reactable > div.rt-table > div.rt-thead > div.rt-tr.rt-tr-group-header > div.rt-th-group:after {
  height: 0px !important;
}
</style>

| **class_id** | **substitution** | **n_called_a1** | **n_called_a2** | **median_beta_a1** | **median_coverage_a1** | **class_label** | **class_order** |
|----|----|----|----|----|----|----|----|
| hom_destroy | C\>A | 9 | 0 | 44 | 17 | Destroyed | 1 |
| hom_destroy | C\>G | 7 | 0 | 0 | 17 | Destroyed | 1 |
| hom_destroy | C\>T | 9 | 0 | 0 | 33 | Destroyed | 1 |
| hom_destroy | G\>A | 8 | 0 | 14 | 31.5 | Destroyed | 1 |
| hom_destroy | G\>C | 8 | 0 | 0 | 12.5 | Destroyed | 1 |
| hom_destroy | G\>T | 8 | 0 | 0 | 16.5 | Destroyed | 1 |
| het_existing_cf | C\>T | 13 | 0 | 33 | 30 | Existing CpG confounding | 5 |
| het_existing_cf | G\>A | 12 | 0 | 18.5 | 27 | Existing CpG confounding | 5 |
| het_existing_cf | G\>C | 12 | 0 | 38.5 | 21.5 | Existing CpG confounding | 5 |
| het_existing_cf | G\>T | 11 | 0 | 37 | 23 | Existing CpG confounding | 5 |

</div>

### Control: Off target Cpgs are unaffected

Lastly, we check that off-target CpGs i.e. those not impacted by the
planted SNPs are identical between analysis 1 and analysis 2.

To do this we find CpGs in the `methyldackel` output that are shared by
both analyses. CpGs $\geq$ 2kb away from the planted SNPs are selected.
A random subset (seeded) of 30k CpGs are then drawn from the shared CpG
data and their $\beta$ values are correlated (Pearson).

> Expectation: Perfect correlation between the two analyses as there
> should be no offtarget effects.

``` r
# Shared CpGs
both <- inner_join(
    bedgraphs$a1 |> select(chrom, start, beta_a1 = beta),
    bedgraphs$a2 |> select(chrom, start, beta_a2 = beta),
    by = c("chrom", "start")
)

# Make SNPs 0-based
planted_pos <- snps |>
    transmute(chrom, pos0 = pos - 1L)

# Find SNPs that are >2kb away from planted SNPs
eligible <- fn_nearest_snp_distance(both, planted_pos) |>
    filter(dist > control_window)

# Draw a subsample (seeded)
draw <- with_seed(
    control_seed, 
    slice_sample(eligible, n = control_n)
)

control <- tibble(
  n_sites = nrow(draw),
  pearson_r = cor(draw$beta_a1, draw$beta_a2),
  median_abs_delta = median(abs(draw$beta_a1 - draw$beta_a2)),
  n_disagree = sum(draw$beta_a1 != draw$beta_a2),
  n_eligible = nrow(eligible),
  seed = control_seed,
  window_bp = control_window,
  chromosome_median_beta_a1 = median(bedgraphs$a1$beta)
)

control |>
    fn_gt_md()
```

<div id="imbpvvupcm" style="padding-left:0px;padding-right:0px;padding-top:10px;padding-bottom:10px;overflow-x:auto;overflow-y:auto;width:auto;height:auto;">
<style>#imbpvvupcm table {
  font-family: system-ui, 'Segoe UI', Roboto, Helvetica, Arial, sans-serif, 'Apple Color Emoji', 'Segoe UI Emoji', 'Segoe UI Symbol', 'Noto Color Emoji';
  -webkit-font-smoothing: antialiased;
  -moz-osx-font-smoothing: grayscale;
}
&#10;#imbpvvupcm thead, #imbpvvupcm tbody, #imbpvvupcm tfoot, #imbpvvupcm tr, #imbpvvupcm td, #imbpvvupcm th {
  border-style: none;
}
&#10;#imbpvvupcm p {
  margin: 0;
  padding: 0;
}
&#10;#imbpvvupcm .gt_table {
  display: table;
  border-collapse: collapse;
  line-height: normal;
  margin-left: auto;
  margin-right: auto;
  color: #333333;
  font-size: 16px;
  font-weight: normal;
  font-style: normal;
  background-color: #FFFFFF;
  width: auto;
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #A8A8A8;
  border-right-style: none;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #A8A8A8;
  border-left-style: none;
  border-left-width: 2px;
  border-left-color: #D3D3D3;
}
&#10;#imbpvvupcm .gt_caption {
  padding-top: 4px;
  padding-bottom: 4px;
}
&#10;#imbpvvupcm .gt_title {
  color: #333333;
  font-size: 125%;
  font-weight: initial;
  padding-top: 4px;
  padding-bottom: 4px;
  padding-left: 5px;
  padding-right: 5px;
  border-bottom-color: #FFFFFF;
  border-bottom-width: 0;
}
&#10;#imbpvvupcm .gt_subtitle {
  color: #333333;
  font-size: 85%;
  font-weight: initial;
  padding-top: 3px;
  padding-bottom: 5px;
  padding-left: 5px;
  padding-right: 5px;
  border-top-color: #FFFFFF;
  border-top-width: 0;
}
&#10;#imbpvvupcm .gt_heading {
  background-color: #FFFFFF;
  text-align: center;
  border-bottom-color: #FFFFFF;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
}
&#10;#imbpvvupcm .gt_bottom_border {
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
}
&#10;#imbpvvupcm .gt_col_headings {
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
}
&#10;#imbpvvupcm .gt_col_heading {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: normal;
  text-transform: inherit;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
  vertical-align: bottom;
  padding-top: 5px;
  padding-bottom: 6px;
  padding-left: 5px;
  padding-right: 5px;
  overflow-x: hidden;
}
&#10;#imbpvvupcm .gt_column_spanner_outer {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: normal;
  text-transform: inherit;
  padding-top: 0;
  padding-bottom: 0;
  padding-left: 4px;
  padding-right: 4px;
}
&#10;#imbpvvupcm .gt_column_spanner_outer:first-child {
  padding-left: 0;
}
&#10;#imbpvvupcm .gt_column_spanner_outer:last-child {
  padding-right: 0;
}
&#10;#imbpvvupcm .gt_column_spanner {
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  vertical-align: bottom;
  padding-top: 5px;
  padding-bottom: 5px;
  overflow-x: hidden;
  display: inline-block;
  width: 100%;
}
&#10;#imbpvvupcm .gt_spanner_row {
  border-bottom-style: hidden;
}
&#10;#imbpvvupcm .gt_group_heading {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  text-transform: inherit;
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
  vertical-align: middle;
  text-align: left;
}
&#10;#imbpvvupcm .gt_empty_group_heading {
  padding: 0.5px;
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  vertical-align: middle;
}
&#10;#imbpvvupcm .gt_from_md > :first-child {
  margin-top: 0;
}
&#10;#imbpvvupcm .gt_from_md > :last-child {
  margin-bottom: 0;
}
&#10;#imbpvvupcm .gt_row {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  margin: 10px;
  border-top-style: solid;
  border-top-width: 1px;
  border-top-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
  vertical-align: middle;
  overflow-x: hidden;
}
&#10;#imbpvvupcm .gt_stub {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  text-transform: inherit;
  border-right-style: solid;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#imbpvvupcm .gt_stub_row_group {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  text-transform: inherit;
  border-right-style: solid;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
  padding-left: 5px;
  padding-right: 5px;
  vertical-align: top;
}
&#10;#imbpvvupcm .gt_row_group_first td {
  border-top-width: 2px;
}
&#10;#imbpvvupcm .gt_row_group_first th {
  border-top-width: 2px;
}
&#10;#imbpvvupcm .gt_summary_row {
  color: #333333;
  background-color: #FFFFFF;
  text-transform: inherit;
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#imbpvvupcm .gt_first_summary_row {
  border-top-style: solid;
  border-top-color: #D3D3D3;
}
&#10;#imbpvvupcm .gt_first_summary_row.thick {
  border-top-width: 2px;
}
&#10;#imbpvvupcm .gt_last_summary_row {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
}
&#10;#imbpvvupcm .gt_grand_summary_row {
  color: #333333;
  background-color: #FFFFFF;
  text-transform: inherit;
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#imbpvvupcm .gt_first_grand_summary_row {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  border-top-style: double;
  border-top-width: 6px;
  border-top-color: #D3D3D3;
}
&#10;#imbpvvupcm .gt_last_grand_summary_row_top {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  border-bottom-style: double;
  border-bottom-width: 6px;
  border-bottom-color: #D3D3D3;
}
&#10;#imbpvvupcm .gt_striped {
  background-color: rgba(128, 128, 128, 0.05);
}
&#10;#imbpvvupcm .gt_table_body {
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
}
&#10;#imbpvvupcm .gt_footnotes {
  color: #333333;
  background-color: #FFFFFF;
  border-bottom-style: none;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 2px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
}
&#10;#imbpvvupcm .gt_footnote {
  margin: 0px;
  font-size: 90%;
  padding-top: 4px;
  padding-bottom: 4px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#imbpvvupcm .gt_sourcenotes {
  color: #333333;
  background-color: #FFFFFF;
  border-bottom-style: none;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 2px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
}
&#10;#imbpvvupcm .gt_sourcenote {
  font-size: 90%;
  padding-top: 4px;
  padding-bottom: 4px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#imbpvvupcm .gt_left {
  text-align: left;
}
&#10;#imbpvvupcm .gt_center {
  text-align: center;
}
&#10;#imbpvvupcm .gt_right {
  text-align: right;
  font-variant-numeric: tabular-nums;
}
&#10;#imbpvvupcm .gt_font_normal {
  font-weight: normal;
}
&#10;#imbpvvupcm .gt_font_bold {
  font-weight: bold;
}
&#10;#imbpvvupcm .gt_font_italic {
  font-style: italic;
}
&#10;#imbpvvupcm .gt_super {
  font-size: 65%;
}
&#10;#imbpvvupcm .gt_footnote_marks {
  font-size: 75%;
  vertical-align: 0.4em;
  position: initial;
}
&#10;#imbpvvupcm .gt_asterisk {
  font-size: 100%;
  vertical-align: 0;
}
&#10;#imbpvvupcm .gt_indent_1 {
  text-indent: 5px;
}
&#10;#imbpvvupcm .gt_indent_2 {
  text-indent: 10px;
}
&#10;#imbpvvupcm .gt_indent_3 {
  text-indent: 15px;
}
&#10;#imbpvvupcm .gt_indent_4 {
  text-indent: 20px;
}
&#10;#imbpvvupcm .gt_indent_5 {
  text-indent: 25px;
}
&#10;#imbpvvupcm .katex-display {
  display: inline-flex !important;
  margin-bottom: 0.75em !important;
}
&#10;#imbpvvupcm div.Reactable > div.rt-table > div.rt-thead > div.rt-tr.rt-tr-group-header > div.rt-th-group:after {
  height: 0px !important;
}
</style>

| **n_sites** | **pearson_r** | **median_abs_delta** | **n_disagree** | **n_eligible** | **seed** | **window_bp** | **chromosome_median_beta_a1** |
|----|----|----|----|----|----|----|----|
| 30,000 | 1 | 0 | 0 | 735,249 | 20,260,925 | 2,000 | 50 |

</div>

## Figures

### CpG extract comparison

Next step is to visualise the scoring results. To do this we build a
table that shows how many observed CpGs match the expected outcome.

Here, we expect some scenarios in Analysis 1 to be incorrect when it
comes to inclusion as that is what we’re trying to show - `methylfix`
handles the scenarios that a default run does not.

``` r
gt_class_het <- c("het_existing_nc", "het_existing_cf", "denovo_nc", "denovo_cf", "offset")
gt_class_phase <- c("phased_nc", "phased_flank", "stagger", "unphased")

inclusion <- class_summary |>
    mutate(class_label = factor(class_label, levels = unique(class_label))) |>
    pivot_longer(names_to = "tmp", values_to = "vals", ends_with(c("_a1", "_a2"))) |>
    select(class_id, class_label, n_planted, tmp, vals) |>
    filter_out(str_detect(tmp, "median_")) |>
    mutate(
        analysis = ifelse(str_detect(tmp, "_a1"), "Default", "Methylfix"),
        tmp = str_remove(tmp, "_a.$")
    ) |>
    pivot_wider(names_from = tmp, values_from = vals) |>
    mutate(
        analysis = factor(analysis, levels = c("Default", "Methylfix")),
        frac = n_mismatch / n_planted,
        snp_type = case_when(
            str_detect(class_id, "hom_") ~ "Homozygous SNPs",
            class_id %in% gt_class_het ~ "Heterozygous SNPs",
            class_id %in% gt_class_phase ~ "Consec. heterozygous SNPs",
            .default = "SNPs no impact"
        ),
        snp_type = factor(
            snp_type, 
            levels = c(
                "Homozygous SNPs", "Heterozygous SNPs", 
                "Consec. heterozygous SNPs", "SNPs no impact"
            )
        ),
        status = case_when(
            frac == 0 ~ "0%",
            frac < 0.15 ~ "<15%",
            frac < 0.85 ~ "15-85%",
            TRUE ~ ">85%"
        ),
        status = factor(
            status,
            levels = c(
                "0%",
                "<15%",
                "15-85%",
                ">85%"
            )
        ),
        cell = sprintf("%d / %d", n_called, n_planted),
        label_colour = if_else(status == ">85%", "white", "black")
    )

figure_extract_incl <- inclusion |>
    ggplot(
        aes(
            x = analysis, 
            y = class_label, 
            fill = status
        )
    ) +
    geom_tile(colour = "white", linewidth = 0.6) +
    geom_text(
        aes(
            label = cell, 
            colour = label_colour
        ),
        size = 4, 
        show.legend = FALSE
    ) +
    facet_wrap(
        vars(snp_type), 
        scales = "free_y", 
        space = "free_y",
        ncol = 1
    ) +
    scale_fill_manual(values = status_colours, drop = FALSE) +
    scale_colour_identity() +
    scale_y_discrete(limits = rev) +
    scale_x_discrete(expand = c(0.52, 0)) +
    labs(
        x = NULL,
        y = NULL,
        fill = "Sites differing from\nexpected\ninclusion/exclusion (%)"
    ) +
    guides(
        fill = guide_legend(nrow = 1, byrow = TRUE)
    ) +
    theme_void() +
    theme(
        axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 14, hjust = 1),
        
        strip.text = element_text(size = 16),
        
        legend.title = element_text(size = 16),
        legend.text = element_text(size = 14),
        legend.position = "bottom"
    )

saveRDS(figure_extract_incl, here("figures", "extract-comparison", "extract-inclusion-table.rds"))
ggsave(
    here("figures", "extract-comparison", "extract-inclusion-table.pdf"),
    plot = figure_extract_incl,
    device = "pdf",
    height = 10,
    width = 10,
    units = "in",
    dpi = 600
)
figure_extract_incl
```

![](score-planted-sites_files/figure-commonmark/visualisation%20setup-1.png)

### DNAm measurement at non-existant/confounded CpGs

This figure shows the methylation values at CpGs that don’t exist in the
sample (but do exist in the reference), or are heterozygous in the
sample and confounded.

``` r
panel_b_classes <- c(
    "Destroyed",
    "Existing CpG confounding"
)

sub_levels <- c("C>A", "C>G", "C>T", "G>A", "G>C", "G>T")

points <- calls |>
    filter(class_label %in% panel_b_classes, called_a1) |>
    mutate(
        flavour = ifelse(flavour == "confounding", "Heterozygous", "Homozygous"),
        class_label = factor(class_label, levels = panel_b_classes),
        substitution = factor(substitution, levels = sub_levels)
    )

chrom_median <- control$chromosome_median_beta_a1

figure_meth_at_prob_sites <- points |>
    ggplot(aes(x = substitution, y = beta_a1, fill = flavour)) +
    geom_hline(yintercept = chrom_median, linetype = "dashed", colour = "grey35") +
    geom_point(
        position = position_jitter(width = 0.12, height = 0, seed = 1),
        size = 4,
        alpha = 0.85,
        shape = 21,
        stroke = 0.2
    ) +
    scale_fill_manual(values = c("Homozygous" = "grey80", "Heterozygous" = "grey35")) +
    stat_summary(
        fun.min = mean,
        fun.max = mean,
        fun = mean,
        geom = "errorbar",
        width = 0.45,
        linewidth = 0.55,
        colour = "black"
    ) +
    stat_summary(
        fun.min = median,
        fun.max = median,
        fun = median,
        geom = "errorbar",
        width = 0.45,
        linewidth = 0.55,
        colour = "red"
    ) +
    facet_wrap(vars(class_label), scales = "free_x", nrow = 1) +
    scale_y_continuous(
        name = "CpG methylation in\nDefault analysis (%)",
        breaks = seq(0, 100, 25),
        expand = c(0, 0)
    ) +
    coord_cartesian(ylim = c(-4, 104)) +
    labs(
        fill = "SNP type",
        x = "Substitution"
    ) +
    theme_classic() +
    theme(
        axis.title = element_text(size = 16),
        axis.text = element_text(size = 14),
        
        strip.background = element_blank(),
        strip.text = element_text(colour = "black"),
        
        legend.title = element_text(size = 16),
        legend.text = element_text(size = 14),
        
        strip.text.x = element_text(size = 16)
    )

saveRDS(figure_meth_at_prob_sites, here("figures", "extract-comparison", "methylation_at_problem_sites.rds"))
ggsave(
    here("figures", "extract-comparison", "methylation_at_problem_sites.rds.pdf"),
    plot = figure_meth_at_prob_sites,
    device = "pdf",
    height = 5,
    width = 10,
    units = "in",
    dpi = 600
)
figure_meth_at_prob_sites
```

![](score-planted-sites_files/figure-commonmark/unnamed-chunk-6-1.png)

### DNAm at valid CpGs

Checking what DNAm looks like at CpGs that should be extracted and
measured. Expectation is the average methylation is around 50%.

``` r
ids_keep <- c(
    "hom_create",
    "hom_both_create",
    "het_existing_nc",
    "denovo_nc"
)

labels_keep <- class_labels |>
    filter(class_id %in% ids_keep) |>
    pull(class_label)

sub_levels_keep <- c("A>C", "A>G", "T>C", "T>G", "C>A", "C>G", "G>C")

points_ok <- calls |>
    filter(class_id %in% ids_keep) |>
    mutate(
        beta = if_else(class_id == "het_existing_nc", beta_a1, beta_a2),
        called = if_else(class_id == "het_existing_nc", called_a1, called_a2),
        flavour = if_else(str_starts(class_id, "hom_"), "Homozygous", "Heterozygous"),
        class_label = factor(class_label, levels = labels_keep),
        substitution = factor(substitution, levels = sub_levels_keep)
    ) |>
    filter(called)

figure_meth_at_valid_sites <- points_ok |>
    ggplot(aes(x = substitution, y = beta, fill = flavour)) +
    geom_hline(
        yintercept = control$chromosome_median_beta_a1,
        linetype = "dashed",
        colour = "grey35"
    ) +
    geom_point(
        position = position_jitter(width = 0.12, height = 0, seed = 1),
        size = 4,
        alpha = 0.85,
        shape = 21,
        stroke = 0.2
     ) +
    scale_fill_manual(values = c("Homozygous" = "grey80", "Heterozygous" = "grey35")) +
    stat_summary(
        fun.min = mean,
        fun.max = mean,
        fun = mean,
        geom = "errorbar",
        width = 0.45,
        linewidth = 0.55,
        colour = "black"
    ) +
    stat_summary(
        fun.min = median,
        fun.max = median,
        fun = median,
        geom = "errorbar",
        width = 0.45,
        linewidth = 0.55,
        colour = "red"
    ) +
    facet_wrap(vars(class_label), scales = "free_x", nrow = 1, labeller = label_wrap_gen(width = 15)) +
    scale_y_continuous(
        name = "CpG methylation (%)",
        breaks = seq(0, 100, 25),
        expand = c(0, 0)
    ) +
    coord_cartesian(ylim = c(-4, 104)) +
    labs(fill = "SNP type", x = "Substitution") +
    theme_classic() +
    theme(
        axis.title = element_text(size = 16),
        axis.text = element_text(size = 14),
        strip.background = element_blank(),
        strip.text = element_text(colour = "black", size = 16),
        legend.title = element_text(size = 16),
        legend.text = element_text(size = 14)
    )

saveRDS(figure_meth_at_valid_sites, here("figures", "extract-comparison", "methylation_at_valid_sites.rds"))
ggsave(
    here("figures", "extract-comparison", "methylation_at_valid_sites.pdf"),
    plot = figure_meth_at_valid_sites,
    device = "pdf",
    height = 5,
    width = 10,
    units = "in",
    dpi = 600
)
figure_meth_at_valid_sites
```

![](score-planted-sites_files/figure-commonmark/unnamed-chunk-7-1.png)

### Impact of coverage-thresholds

Sequencing coverage can dictate if a CpG is called or not. By default,
tools like `MethylDackel` extract a CpG and report methylation if there
is at least one informative read.

Below we use three different read coverage thresholds - 1x, 5x and 10x -
to illustrate what impact read-depth has on extract. The goal here is to
illustrate that coverage plays little role in our results, and is not
directly driving any signal we’re reporting here.

> NOTE: We shouldn’t really expect depth of coverage to have a big
> impact between conditions as the same BAM is used between analyses.

``` r
coverage_floor_summary <- calls |>
    select(
        class_order, class_id, class_label, should_quantify,
        coverage_a1, coverage_a2
    ) |>
    pivot_longer(
        starts_with("coverage_"),
        names_to = "analysis",
        names_prefix = "coverage_",
        values_to = "coverage"
    ) |>
    expand_grid(coverage_floor = coverage_floors) |>
    mutate(
        called = replace_na(coverage >= coverage_floor, FALSE),
        mismatch = (should_quantify == "yes") != called
    ) |>
    summarise(
        n_planted = n(),
        expected_inclusion = if_else(
            first(should_quantify) == "yes", "called", "absent"
        ),
        n_called = sum(called),
        pct_called = 100 * n_called / n_planted,
        n_mismatch = sum(mismatch),
        median_coverage_called = fn_median_called(coverage, called),
        .by = c(class_order, class_id, class_label, analysis, coverage_floor)
    ) |>
    arrange(class_order, analysis, coverage_floor)

baseline <- class_summary |> 
    select(class_id, dplyr::starts_with("n_called_")) |>
    pivot_longer(
        names_to = "analysis", 
        values_to = "n_called_baseline", 
        names_prefix = "n_called_",
        cols = dplyr::starts_with("n_called_")
    ) |>
    arrange(analysis)

floor_changes <- coverage_floor_summary |>
    left_join(baseline, by = c("class_id", "analysis")) |>
    filter(any(n_called != n_called_baseline), .by = c(class_id, analysis)) |>
    mutate(
        class_label = factor(class_label, levels = unique(class_summary$class_label)),
        analysis = factor(
            analysis,
            levels = c("a1", "a2"),
            labels = c("Default", "Methylfix")
        ),
        floor_label = factor(
            paste0("≥ ", coverage_floor),
            levels = paste0("≥ ", c(1, 5, 10))
        ),
        n_removed = n_called_baseline - n_called,
        cell = sprintf("%d / %d", n_called, n_planted)
    )

figure_coverage_check <- ggplot(
    floor_changes,
    aes(
        x = floor_label, 
        y = class_label, 
        fill = factor(n_removed, levels = 0:max(n_removed))
    )
) +
    geom_tile(colour = "white", linewidth = 0.6) +
    geom_text(aes(label = cell), size = 4) +
    facet_wrap(vars(analysis), nrow = 1) +
    scale_fill_discrete(
        palette = as.character(paletteer::paletteer_d("ggsci::green_material")),
        breaks = 0:max(floor_changes$n_removed)
    ) +
    scale_y_discrete(limits = rev, drop = TRUE) +
    scale_x_discrete(expand = expansion(add = 0)) +
    labs(
        x = "Minimum coverage",
        y = NULL,
        fill = "Calls removed\nfrom any-row result",
    ) +
    theme_minimal() +
    theme(
        axis.title = element_text(size = 16),
        axis.text = element_text(size = 14),
        
        strip.background = element_blank(),
        strip.text = element_text(colour = "black", size = 16),
        
        legend.title = element_text(size = 16),
        legend.text = element_text(size = 14),
        legend.position = "bottom",
        
        panel.grid.major = element_blank(),
    )

saveRDS(figure_coverage_check, here("figures", "extract-comparison", "coverage_check.rds"))
ggsave(
    here("figures", "extract-comparison", "coverage_check.pdf"),
    plot = figure_coverage_check,
    device = "pdf",
    height = 5,
    width = 10,
    units = "in", 
    dpi = 600
)
```

    Warning in grid.Call.graphics(C_text, as.graphicsAnnot(x$label), x$x, x$y, :
    for '≥ 1' in 'mbcsToSbcs': >= substituted for ≥ (U+2265)

    Warning in grid.Call.graphics(C_text, as.graphicsAnnot(x$label), x$x, x$y, :
    for '≥ 5' in 'mbcsToSbcs': >= substituted for ≥ (U+2265)

    Warning in grid.Call.graphics(C_text, as.graphicsAnnot(x$label), x$x, x$y, :
    for '≥ 10' in 'mbcsToSbcs': >= substituted for ≥ (U+2265)

    Warning in grid.Call.graphics(C_text, as.graphicsAnnot(x$label), x$x, x$y, :
    for '≥ 1' in 'mbcsToSbcs': >= substituted for ≥ (U+2265)

    Warning in grid.Call.graphics(C_text, as.graphicsAnnot(x$label), x$x, x$y, :
    for '≥ 5' in 'mbcsToSbcs': >= substituted for ≥ (U+2265)

    Warning in grid.Call.graphics(C_text, as.graphicsAnnot(x$label), x$x, x$y, :
    for '≥ 10' in 'mbcsToSbcs': >= substituted for ≥ (U+2265)

``` r
figure_coverage_check
```

![](score-planted-sites_files/figure-commonmark/unnamed-chunk-8-1.png)

## Evaluation of ‘non-confounding’ heterozygotes

In our output we have `core_relaxed` CpGs. This subset of CpGs includes
heterozygous CpGs that *should* still be quantifiable, if only on one
haplotype. Here we ensure that is the case by comparing an external
pileup of reads over `C>G` and `C>A` planted SNPs to the pileup reported
by `methyldackel`.

> NOTE: We use `MethylDackel` for our CpG extract + quantification. The
> analysis below is built around `MethylDackel`. How other CpG extract +
> quantification tools do this needs to be explored. If quantification
> is handled differently, the findings of below may not apply to all
> extract tools… TODO.

#### Context

Quantification/extract tools like `MethylDackel` scan the incoming FASTA
for CpG positions and quantify 5mC at these sites.
`MethylDackel extract` counts a base only when it’s the bisulfite
observation for the cytosine in the CpG context.

- Original top (OT) reads at a REF-C: C (methylated) or T (unmethylated)
- Original bottom (OB) reads at a REF-G: G (methylated) or A
  (unmethylated)

If a read overlapping the CpG doesn’t have one of the bases at the OT/OB
position listed above, it does not count towards either the numerator
(total methylated reads) or denominator (total methylated + unmethylated
reads).

> NOTE: see
> https://github.com/dpryan79/MethylDackel/blob/master/common.c

Strand information is obtained by the function `getStrand` in
`MethlDackel`. This allows us to identify which reads are OT and OB.

- **0x1**: paired
- **0x2**: proper pair
- **0x4**: unmapped\
- **0x8**: mate unmapped
- **0x10**: reverse strand
- **0x40**: read 1
- **0x80**: read 2
- **0x100**: secondary
- **0x400**: duplicate
- **0x200**: QC fail\
- **0x800**: supplementary

Resulting in the following:

- OT is read 1 forward (0x40, not 0x10) or read 2 reverse (0x80 and
  0x10).
- OB is read 1 reverse (0x40 and 0x10) or read 2 forward (0x80, not
  0x10).

By default, `MethylDackel` applies the following filters to data: MAPQ
\>= 10, Phred \>= 5, ignoreFlags 0xF00 (secondary, QC fail, duplicate,
supplementary). `filter_func` in `common.c` also drops singletons, (flag
& 0x9) == 0x9, and discordant pairs, (flag & 0x3) == 0x1.
`minOppositeDepth` is 0, so the variant-fraction filter is off.
`--mergeContext` adds the two cytosines of a reference CpG.

Therefore, in our test below we’ll apply the same.

``` r
# Paths
bam <- here("dataset", "analyses", "analysis_1", "a1.bam")
ref <- here("dataset", "chr20.fa.gz")

sim_dir <- here("dataset", "simulated-data", "outdir_chr20")
out_dir <- here("results", "sim", "tables")
fig_dir <- here("results", "sim", "figures")

dir_create(out_dir, recurse = TRUE)
dir_create(fig_dir, recurse = TRUE)

# Functions

# getStrand without an XG tag. 0x50 is read 1 (0x40) and reverse (0x10).
# 0x90 is read 2 (0x80) and reverse. The later read-1 and read-2 tests are
# the forward mates, because the reverse mates already returned.
methyl_strand <- function(flag) {
    case_when(
        bitwAnd(flag, 0x50) == 0x50 ~ "OB",
        bitwAnd(flag, 0x40) == 0x40 ~ "OT",
        bitwAnd(flag, 0x90) == 0x90 ~ "OT",
        bitwAnd(flag, 0x80) == 0x80 ~ "OB",
        bitwAnd(flag, 0x10) == 0x10 ~ "OB",
        TRUE ~ "OT"
    )
}

# filter_func: singleton is paired and mate-unmapped; discordant is paired
# but not properly paired.
kept_alignment <- function(flag) {
    bitwAnd(flag, 0x9) != 0x9 & bitwAnd(flag, 0x3) != 0x1
}

# One reference-strand base per pileup read. Indel markup is skipped.
parse_bases <- function(bases, ref) {
    chars <- strsplit(bases, "", fixed = TRUE)[[1]]
    out <- character()
    i <- 1L
    n <- length(chars)
    while (i <= n) {
        ch <- chars[[i]]
        if (ch %in% c(".", ",")) {
            out <- c(out, ref)
            i <- i + 1L
        } else if (ch %in% c("*", "A", "C", "G", "T", "N", "a", "c", "g", "t", "n")) {
            out <- c(out, if (ch == "*") NA_character_ else toupper(ch))
            i <- i + 1L
        } else if (ch %in% c("+", "-")) {
            i <- i + 1L
            num <- ""
            while (i <= n && grepl("[0-9]", chars[[i]])) {
                num <- paste0(num, chars[[i]])
                i <- i + 1L
            }
            i <- i + as.integer(num)
        } else if (ch == "^") {
            i <- i + 2L
        } else if (ch == "$") {
            i <- i + 1L
        } else {
            stop("unexpected pileup character ", ch)
        }
    }
    out
}

fn_read_bedgraph_supp <- function(path) {
    read_tsv(
        path,
        skip = 1,
        col_names = c("chrom", "start", "end", "beta", "m", "um"),
        col_types = "ciidii",
        show_col_types = FALSE
    ) |>
        select(chrom, start, m, um)
}

# Adding the excluded alternate to the unmethylated count must break the
# bedGraph match wherever those reads exist. That is the denominator result.
# The alternate has to sit on haplotype 2: haplotype 1 still has the CpG.
fn_check_excluded <- function(rows, alt_n, hap1_n, hap2_n, label) {
    if (sum(alt_n) == 0) {
        stop(label, " sites have no excluded alternate on original-top reads")
    }
    if (any(hap1_n != 0) || sum(alt_n) != sum(hap2_n)) {
        stop(label, " alternate reads are not confined to haplotype 2")
    }
    covered <- alt_n > 0
    if (!any(covered)) {
        stop(label, " has no site with an excluded alternate")
    }
    still <- rows$rec_m[covered] == rows$bed_m[covered] &
        (rows$rec_um[covered] + alt_n[covered]) == rows$bed_um[covered]
    if (any(still)) {
        stop("counting the ", label, " alternate as unmethylated still matches the bedGraph")
    }
}
```

First we subset for sites of interest.

``` r
# Re-reading in SNPs as we want the 'gt' column later
snps <- read_tsv(
    here(sim_dir, "scenarios.tsv"),
    col_types = cols(pos = col_integer(), .default = col_character()),
    show_col_types = FALSE
)

expected <- expected |> filter(record_type == "cpg")

sites <- expected |>
    inner_join(snps, by = "scenario_id", suffix = c("", "_snp")) |>
    filter(pos == start + 1L, ref == "C", alt %in% c("A", "G", "T")) |>
    mutate(
        group = case_when(
            str_starts(scenario_id, "het_existing") & alt == "A" & flavour == "non-confounding" ~ "het_ca",
            str_starts(scenario_id, "het_existing") & alt == "G" & flavour == "non-confounding" ~ "het_cg",
            str_starts(scenario_id, "het_existing") & alt == "T" & flavour == "confounding" ~ "het_ct",
            flavour == "hom_destroy" & alt == "T" ~ "hom_ct",
            TRUE ~ NA_character_
        )
    ) |>
    filter(!is.na(group)) |>
    mutate(
        c_pos = pos,
        g_pos = pos + 1L,
        group_label = recode(
            group,
            het_ca = "Heterozygous C>A",
            het_cg = "Heterozygous C>G",
            het_ct = "Heterozygous C>T",
            hom_ct = "Homozygous C>T"
        )
    )

head(sites) |>
    fn_gt_md()
```

<div id="xksjwquxcm" style="padding-left:0px;padding-right:0px;padding-top:10px;padding-bottom:10px;overflow-x:auto;overflow-y:auto;width:auto;height:auto;">
<style>#xksjwquxcm table {
  font-family: system-ui, 'Segoe UI', Roboto, Helvetica, Arial, sans-serif, 'Apple Color Emoji', 'Segoe UI Emoji', 'Segoe UI Symbol', 'Noto Color Emoji';
  -webkit-font-smoothing: antialiased;
  -moz-osx-font-smoothing: grayscale;
}
&#10;#xksjwquxcm thead, #xksjwquxcm tbody, #xksjwquxcm tfoot, #xksjwquxcm tr, #xksjwquxcm td, #xksjwquxcm th {
  border-style: none;
}
&#10;#xksjwquxcm p {
  margin: 0;
  padding: 0;
}
&#10;#xksjwquxcm .gt_table {
  display: table;
  border-collapse: collapse;
  line-height: normal;
  margin-left: auto;
  margin-right: auto;
  color: #333333;
  font-size: 16px;
  font-weight: normal;
  font-style: normal;
  background-color: #FFFFFF;
  width: auto;
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #A8A8A8;
  border-right-style: none;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #A8A8A8;
  border-left-style: none;
  border-left-width: 2px;
  border-left-color: #D3D3D3;
}
&#10;#xksjwquxcm .gt_caption {
  padding-top: 4px;
  padding-bottom: 4px;
}
&#10;#xksjwquxcm .gt_title {
  color: #333333;
  font-size: 125%;
  font-weight: initial;
  padding-top: 4px;
  padding-bottom: 4px;
  padding-left: 5px;
  padding-right: 5px;
  border-bottom-color: #FFFFFF;
  border-bottom-width: 0;
}
&#10;#xksjwquxcm .gt_subtitle {
  color: #333333;
  font-size: 85%;
  font-weight: initial;
  padding-top: 3px;
  padding-bottom: 5px;
  padding-left: 5px;
  padding-right: 5px;
  border-top-color: #FFFFFF;
  border-top-width: 0;
}
&#10;#xksjwquxcm .gt_heading {
  background-color: #FFFFFF;
  text-align: center;
  border-bottom-color: #FFFFFF;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
}
&#10;#xksjwquxcm .gt_bottom_border {
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
}
&#10;#xksjwquxcm .gt_col_headings {
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
}
&#10;#xksjwquxcm .gt_col_heading {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: normal;
  text-transform: inherit;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
  vertical-align: bottom;
  padding-top: 5px;
  padding-bottom: 6px;
  padding-left: 5px;
  padding-right: 5px;
  overflow-x: hidden;
}
&#10;#xksjwquxcm .gt_column_spanner_outer {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: normal;
  text-transform: inherit;
  padding-top: 0;
  padding-bottom: 0;
  padding-left: 4px;
  padding-right: 4px;
}
&#10;#xksjwquxcm .gt_column_spanner_outer:first-child {
  padding-left: 0;
}
&#10;#xksjwquxcm .gt_column_spanner_outer:last-child {
  padding-right: 0;
}
&#10;#xksjwquxcm .gt_column_spanner {
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  vertical-align: bottom;
  padding-top: 5px;
  padding-bottom: 5px;
  overflow-x: hidden;
  display: inline-block;
  width: 100%;
}
&#10;#xksjwquxcm .gt_spanner_row {
  border-bottom-style: hidden;
}
&#10;#xksjwquxcm .gt_group_heading {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  text-transform: inherit;
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
  vertical-align: middle;
  text-align: left;
}
&#10;#xksjwquxcm .gt_empty_group_heading {
  padding: 0.5px;
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  vertical-align: middle;
}
&#10;#xksjwquxcm .gt_from_md > :first-child {
  margin-top: 0;
}
&#10;#xksjwquxcm .gt_from_md > :last-child {
  margin-bottom: 0;
}
&#10;#xksjwquxcm .gt_row {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  margin: 10px;
  border-top-style: solid;
  border-top-width: 1px;
  border-top-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
  vertical-align: middle;
  overflow-x: hidden;
}
&#10;#xksjwquxcm .gt_stub {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  text-transform: inherit;
  border-right-style: solid;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#xksjwquxcm .gt_stub_row_group {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  text-transform: inherit;
  border-right-style: solid;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
  padding-left: 5px;
  padding-right: 5px;
  vertical-align: top;
}
&#10;#xksjwquxcm .gt_row_group_first td {
  border-top-width: 2px;
}
&#10;#xksjwquxcm .gt_row_group_first th {
  border-top-width: 2px;
}
&#10;#xksjwquxcm .gt_summary_row {
  color: #333333;
  background-color: #FFFFFF;
  text-transform: inherit;
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#xksjwquxcm .gt_first_summary_row {
  border-top-style: solid;
  border-top-color: #D3D3D3;
}
&#10;#xksjwquxcm .gt_first_summary_row.thick {
  border-top-width: 2px;
}
&#10;#xksjwquxcm .gt_last_summary_row {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
}
&#10;#xksjwquxcm .gt_grand_summary_row {
  color: #333333;
  background-color: #FFFFFF;
  text-transform: inherit;
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#xksjwquxcm .gt_first_grand_summary_row {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  border-top-style: double;
  border-top-width: 6px;
  border-top-color: #D3D3D3;
}
&#10;#xksjwquxcm .gt_last_grand_summary_row_top {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  border-bottom-style: double;
  border-bottom-width: 6px;
  border-bottom-color: #D3D3D3;
}
&#10;#xksjwquxcm .gt_striped {
  background-color: rgba(128, 128, 128, 0.05);
}
&#10;#xksjwquxcm .gt_table_body {
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
}
&#10;#xksjwquxcm .gt_footnotes {
  color: #333333;
  background-color: #FFFFFF;
  border-bottom-style: none;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 2px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
}
&#10;#xksjwquxcm .gt_footnote {
  margin: 0px;
  font-size: 90%;
  padding-top: 4px;
  padding-bottom: 4px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#xksjwquxcm .gt_sourcenotes {
  color: #333333;
  background-color: #FFFFFF;
  border-bottom-style: none;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 2px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
}
&#10;#xksjwquxcm .gt_sourcenote {
  font-size: 90%;
  padding-top: 4px;
  padding-bottom: 4px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#xksjwquxcm .gt_left {
  text-align: left;
}
&#10;#xksjwquxcm .gt_center {
  text-align: center;
}
&#10;#xksjwquxcm .gt_right {
  text-align: right;
  font-variant-numeric: tabular-nums;
}
&#10;#xksjwquxcm .gt_font_normal {
  font-weight: normal;
}
&#10;#xksjwquxcm .gt_font_bold {
  font-weight: bold;
}
&#10;#xksjwquxcm .gt_font_italic {
  font-style: italic;
}
&#10;#xksjwquxcm .gt_super {
  font-size: 65%;
}
&#10;#xksjwquxcm .gt_footnote_marks {
  font-size: 75%;
  vertical-align: 0.4em;
  position: initial;
}
&#10;#xksjwquxcm .gt_asterisk {
  font-size: 100%;
  vertical-align: 0;
}
&#10;#xksjwquxcm .gt_indent_1 {
  text-indent: 5px;
}
&#10;#xksjwquxcm .gt_indent_2 {
  text-indent: 10px;
}
&#10;#xksjwquxcm .gt_indent_3 {
  text-indent: 15px;
}
&#10;#xksjwquxcm .gt_indent_4 {
  text-indent: 20px;
}
&#10;#xksjwquxcm .gt_indent_5 {
  text-indent: 25px;
}
&#10;#xksjwquxcm .katex-display {
  display: inline-flex !important;
  margin-bottom: 0.75em !important;
}
&#10;#xksjwquxcm div.Reactable > div.rt-table > div.rt-thead > div.rt-tr.rt-tr-group-header > div.rt-th-group:after {
  height: 0px !important;
}
</style>

| **scenario_id** | **chrom** | **start** | **end** | **present_hap1** | **present_hap2** | **should_quantify** | **expected_snp_class** | **flavour** | **has_cpg** | **record_type** | **class_id** | **pos** | **ref** | **alt** | **substitution** | **chrom_snp** | **pos_snp** | **ref_snp** | **alt_snp** | **gt** | **truth_gt** | **expected_snp_class_snp** | **notes** | **group** | **c_pos** | **g_pos** | **group_label** |
|----|----|----|----|----|----|----|----|----|----|----|----|----|----|----|----|----|----|----|----|----|----|----|----|----|----|----|----|
| hom_destroy_01 | chr20 | 101,323 | 101,325 | FALSE | FALSE | no | hom_sub | hom_destroy | TRUE | cpg | hom_destroy | 101,324 | C | T | C\>T | chr20 | 101,324 | C | T | 1\|1 | 1\|1 | hom_sub | hom C\>T destroys CpG | hom_ct | 101,324 | 101,325 | Homozygous C\>T |
| het_existing_01 | chr20 | 121,505 | 121,507 | TRUE | FALSE | yes | non-confounding | non-confounding | TRUE | cpg | het_existing_nc | 121,506 | C | A | C\>A | chr20 | 121,506 | C | A | 0\|1 | 0\|1 | non-confounding | het C\>A at CpG | het_ca | 121,506 | 121,507 | Heterozygous C\>A |
| het_existing_51 | chr20 | 141,987 | 141,989 | TRUE | FALSE | no | confounding | confounding | TRUE | cpg | het_existing_cf | 141,988 | C | T | C\>T | chr20 | 141,988 | C | T | 0\|1 | 0\|1 | confounding | het C\>T at CpG | het_ct | 141,988 | 141,989 | Heterozygous C\>T |
| het_existing_02 | chr20 | 1,369,906 | 1,369,908 | TRUE | FALSE | yes | non-confounding | non-confounding | TRUE | cpg | het_existing_nc | 1,369,907 | C | G | C\>G | chr20 | 1,369,907 | C | G | 0\|1 | 0\|1 | non-confounding | het C\>G at CpG (not offset) | het_cg | 1,369,907 | 1,369,908 | Heterozygous C\>G |
| het_existing_03 | chr20 | 2,679,508 | 2,679,510 | TRUE | FALSE | yes | non-confounding | non-confounding | TRUE | cpg | het_existing_nc | 2,679,509 | C | A | C\>A | chr20 | 2,679,509 | C | A | 0\|1 | 0\|1 | non-confounding | het C\>A at CpG | het_ca | 2,679,509 | 2,679,510 | Heterozygous C\>A |
| het_existing_04 | chr20 | 3,948,804 | 3,948,806 | TRUE | FALSE | yes | non-confounding | non-confounding | TRUE | cpg | het_existing_nc | 3,948,805 | C | G | C\>G | chr20 | 3,948,805 | C | G | 0\|1 | 0\|1 | non-confounding | het C\>G at CpG (not offset) | het_cg | 3,948,805 | 3,948,806 | Heterozygous C\>G |

</div>

Check that the number of planted sites matches what we’re observing.

``` r
# Expected comes from the planted set
expected_n <- c(het_ca = 25L, het_cg = 25L, het_ct = 13L, hom_ct = 9L)
observed_n <- sites |> count(group) |> deframe()

if (!identical(as.integer(observed_n[names(expected_n)]), unname(expected_n))) {
    stop("unexpected site counts: ", paste(names(observed_n), observed_n, collapse = ", "))
}
```

Now we get the read pileups. We export the CpG positions (0-based) to
BED and call `samtools mpileup` to get the read-pileup file. We apply
the same filters as `MethylDackel` to get a pileup that is equivalent to
what the extraction program sees.

``` r
# CpG positions (0-based)
positions <- sites |>
    select(chrom, c_pos, g_pos) |>
    pivot_longer(c(c_pos, g_pos), values_to = "pos") |>
    mutate(chrom, start0 = pos - 1L, end0 = pos, .keep = "none") |>
    distinct()
bed_path <- here("results", "sim", "ca_denominator_positions.bed")
write_tsv(positions, bed_path, col_names = FALSE)

# Read pileup (external call to CLI)
pile_path <- here("results", "sim", "ca_denominator_pileup.txt")
status <- system2(
    "samtools",
    c(
        "mpileup", "-B", "-q", "10", "-Q", "5",
        "--excl-flags", "3844",
        "--no-output-ends", "--no-output-ins", "--no-output-del",
        "--output-QNAME", "--output-extra", "FLAG",
        "-f", ref, "-l", bed_path, bam
    ),
    stdout = pile_path,
    stderr = FALSE
)
```

Once the pileup file has been created, we read it in and get the reads
and their bases that overlap the methylated position (C for OT and G for
OB).

``` r
pile <- read_tsv(
    pile_path,
    col_names = c("chrom", "pos", "ref_base", "depth", "bases", "quals", "names", "flags"),
    col_types = "cicicccc",
    show_col_types = FALSE
)

# Building long-form table of reads overlapping each methylated position +
# adding haplotype source + strand (OT/OB)
reads <- pile |>
    mutate(
        base = map2(bases, ref_base, parse_bases),
        name = str_split(names, ","),
        flag = map(str_split(flags, ","), as.integer)
    ) |>
    select(chrom, pos, ref_base, base, name, flag) |>
    unnest(c(base, name, flag)) |>
    filter(!is.na(base), kept_alignment(flag)) |>
    mutate(
        strand = methyl_strand(flag),
        haplotype = str_extract(name, "^hap[12]")
    )

head(reads) |>
    fn_gt_md()
```

<div id="tcydvwoylp" style="padding-left:0px;padding-right:0px;padding-top:10px;padding-bottom:10px;overflow-x:auto;overflow-y:auto;width:auto;height:auto;">
<style>#tcydvwoylp table {
  font-family: system-ui, 'Segoe UI', Roboto, Helvetica, Arial, sans-serif, 'Apple Color Emoji', 'Segoe UI Emoji', 'Segoe UI Symbol', 'Noto Color Emoji';
  -webkit-font-smoothing: antialiased;
  -moz-osx-font-smoothing: grayscale;
}
&#10;#tcydvwoylp thead, #tcydvwoylp tbody, #tcydvwoylp tfoot, #tcydvwoylp tr, #tcydvwoylp td, #tcydvwoylp th {
  border-style: none;
}
&#10;#tcydvwoylp p {
  margin: 0;
  padding: 0;
}
&#10;#tcydvwoylp .gt_table {
  display: table;
  border-collapse: collapse;
  line-height: normal;
  margin-left: auto;
  margin-right: auto;
  color: #333333;
  font-size: 16px;
  font-weight: normal;
  font-style: normal;
  background-color: #FFFFFF;
  width: auto;
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #A8A8A8;
  border-right-style: none;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #A8A8A8;
  border-left-style: none;
  border-left-width: 2px;
  border-left-color: #D3D3D3;
}
&#10;#tcydvwoylp .gt_caption {
  padding-top: 4px;
  padding-bottom: 4px;
}
&#10;#tcydvwoylp .gt_title {
  color: #333333;
  font-size: 125%;
  font-weight: initial;
  padding-top: 4px;
  padding-bottom: 4px;
  padding-left: 5px;
  padding-right: 5px;
  border-bottom-color: #FFFFFF;
  border-bottom-width: 0;
}
&#10;#tcydvwoylp .gt_subtitle {
  color: #333333;
  font-size: 85%;
  font-weight: initial;
  padding-top: 3px;
  padding-bottom: 5px;
  padding-left: 5px;
  padding-right: 5px;
  border-top-color: #FFFFFF;
  border-top-width: 0;
}
&#10;#tcydvwoylp .gt_heading {
  background-color: #FFFFFF;
  text-align: center;
  border-bottom-color: #FFFFFF;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
}
&#10;#tcydvwoylp .gt_bottom_border {
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
}
&#10;#tcydvwoylp .gt_col_headings {
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
}
&#10;#tcydvwoylp .gt_col_heading {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: normal;
  text-transform: inherit;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
  vertical-align: bottom;
  padding-top: 5px;
  padding-bottom: 6px;
  padding-left: 5px;
  padding-right: 5px;
  overflow-x: hidden;
}
&#10;#tcydvwoylp .gt_column_spanner_outer {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: normal;
  text-transform: inherit;
  padding-top: 0;
  padding-bottom: 0;
  padding-left: 4px;
  padding-right: 4px;
}
&#10;#tcydvwoylp .gt_column_spanner_outer:first-child {
  padding-left: 0;
}
&#10;#tcydvwoylp .gt_column_spanner_outer:last-child {
  padding-right: 0;
}
&#10;#tcydvwoylp .gt_column_spanner {
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  vertical-align: bottom;
  padding-top: 5px;
  padding-bottom: 5px;
  overflow-x: hidden;
  display: inline-block;
  width: 100%;
}
&#10;#tcydvwoylp .gt_spanner_row {
  border-bottom-style: hidden;
}
&#10;#tcydvwoylp .gt_group_heading {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  text-transform: inherit;
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
  vertical-align: middle;
  text-align: left;
}
&#10;#tcydvwoylp .gt_empty_group_heading {
  padding: 0.5px;
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  vertical-align: middle;
}
&#10;#tcydvwoylp .gt_from_md > :first-child {
  margin-top: 0;
}
&#10;#tcydvwoylp .gt_from_md > :last-child {
  margin-bottom: 0;
}
&#10;#tcydvwoylp .gt_row {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  margin: 10px;
  border-top-style: solid;
  border-top-width: 1px;
  border-top-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
  vertical-align: middle;
  overflow-x: hidden;
}
&#10;#tcydvwoylp .gt_stub {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  text-transform: inherit;
  border-right-style: solid;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#tcydvwoylp .gt_stub_row_group {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  text-transform: inherit;
  border-right-style: solid;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
  padding-left: 5px;
  padding-right: 5px;
  vertical-align: top;
}
&#10;#tcydvwoylp .gt_row_group_first td {
  border-top-width: 2px;
}
&#10;#tcydvwoylp .gt_row_group_first th {
  border-top-width: 2px;
}
&#10;#tcydvwoylp .gt_summary_row {
  color: #333333;
  background-color: #FFFFFF;
  text-transform: inherit;
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#tcydvwoylp .gt_first_summary_row {
  border-top-style: solid;
  border-top-color: #D3D3D3;
}
&#10;#tcydvwoylp .gt_first_summary_row.thick {
  border-top-width: 2px;
}
&#10;#tcydvwoylp .gt_last_summary_row {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
}
&#10;#tcydvwoylp .gt_grand_summary_row {
  color: #333333;
  background-color: #FFFFFF;
  text-transform: inherit;
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#tcydvwoylp .gt_first_grand_summary_row {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  border-top-style: double;
  border-top-width: 6px;
  border-top-color: #D3D3D3;
}
&#10;#tcydvwoylp .gt_last_grand_summary_row_top {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  border-bottom-style: double;
  border-bottom-width: 6px;
  border-bottom-color: #D3D3D3;
}
&#10;#tcydvwoylp .gt_striped {
  background-color: rgba(128, 128, 128, 0.05);
}
&#10;#tcydvwoylp .gt_table_body {
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
}
&#10;#tcydvwoylp .gt_footnotes {
  color: #333333;
  background-color: #FFFFFF;
  border-bottom-style: none;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 2px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
}
&#10;#tcydvwoylp .gt_footnote {
  margin: 0px;
  font-size: 90%;
  padding-top: 4px;
  padding-bottom: 4px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#tcydvwoylp .gt_sourcenotes {
  color: #333333;
  background-color: #FFFFFF;
  border-bottom-style: none;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 2px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
}
&#10;#tcydvwoylp .gt_sourcenote {
  font-size: 90%;
  padding-top: 4px;
  padding-bottom: 4px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#tcydvwoylp .gt_left {
  text-align: left;
}
&#10;#tcydvwoylp .gt_center {
  text-align: center;
}
&#10;#tcydvwoylp .gt_right {
  text-align: right;
  font-variant-numeric: tabular-nums;
}
&#10;#tcydvwoylp .gt_font_normal {
  font-weight: normal;
}
&#10;#tcydvwoylp .gt_font_bold {
  font-weight: bold;
}
&#10;#tcydvwoylp .gt_font_italic {
  font-style: italic;
}
&#10;#tcydvwoylp .gt_super {
  font-size: 65%;
}
&#10;#tcydvwoylp .gt_footnote_marks {
  font-size: 75%;
  vertical-align: 0.4em;
  position: initial;
}
&#10;#tcydvwoylp .gt_asterisk {
  font-size: 100%;
  vertical-align: 0;
}
&#10;#tcydvwoylp .gt_indent_1 {
  text-indent: 5px;
}
&#10;#tcydvwoylp .gt_indent_2 {
  text-indent: 10px;
}
&#10;#tcydvwoylp .gt_indent_3 {
  text-indent: 15px;
}
&#10;#tcydvwoylp .gt_indent_4 {
  text-indent: 20px;
}
&#10;#tcydvwoylp .gt_indent_5 {
  text-indent: 25px;
}
&#10;#tcydvwoylp .katex-display {
  display: inline-flex !important;
  margin-bottom: 0.75em !important;
}
&#10;#tcydvwoylp div.Reactable > div.rt-table > div.rt-thead > div.rt-tr.rt-tr-group-header > div.rt-th-group:after {
  height: 0px !important;
}
</style>

| **chrom** | **pos** | **ref_base** | **base** | **name** | **flag** | **strand** | **haplotype** |
|----|----|----|----|----|----|----|----|
| chr20 | 101,324 | C | T | hap1_186d46_chr20 | 147 | OT | hap1 |
| chr20 | 101,324 | C | T | hap2_f5603_chr20 | 83 | OB | hap2 |
| chr20 | 101,324 | C | T | hap2_30005a_chr20 | 163 | OB | hap2 |
| chr20 | 101,324 | C | T | hap1_1fd0e2_chr20 | 83 | OB | hap1 |
| chr20 | 101,324 | C | T | hap2_29cc72_chr20 | 99 | OT | hap2 |
| chr20 | 101,324 | C | T | hap2_ba962_chr20 | 99 | OT | hap2 |

</div>

We can now score each read as methylated, unmethylated or exclude.

``` r
# A read contributes only on the strand that observes that reference base.
scored_reads <- reads |>
    mutate(
        call = case_when(
            strand == "OT" & ref_base == "C" & base == "C" ~ "methylated",
            strand == "OT" & ref_base == "C" & base == "T" ~ "unmethylated",
            strand == "OB" & ref_base == "G" & base == "G" ~ "methylated",
            strand == "OB" & ref_base == "G" & base == "A" ~ "unmethylated",
            TRUE ~ "excluded"
        )
    )
```

Now we compare the pileup that we generated to the output of
`MethylDackel`. We ran `MethylDackel` with the argument `--mergeContext`
meaning both the Watson and Crick CpG will be included in the count for
each row in the bedGraph file.

``` r
# All reads both haplotypes
merged <- scored_reads |>
    filter(call != "excluded") |>
    count(chrom, pos, call, name = "n")

# Join planted sites (stratified by C/G positions) with merged table above.
# Then count number of reads for each call-type (un)methylated across both
# C and G positions in the CpG
both <- sites |>
    select(scenario_id, chrom, c_pos, g_pos) |>
    pivot_longer(c(c_pos, g_pos), values_to = "pos") |>
    left_join(merged, by = c("chrom", "pos")) |>
    filter(!is.na(call)) |>
    summarise(n = sum(n), .by = c(scenario_id, call)) |>
    pivot_wider(names_from = call, values_from = n, values_fill = 0L)

if (!all(c("methylated", "unmethylated") %in% names(both))) {
    stop("a methylation call is missing from the pileup")
}

head(both) |>
    fn_gt_md()
```

<div id="yezzkpyudx" style="padding-left:0px;padding-right:0px;padding-top:10px;padding-bottom:10px;overflow-x:auto;overflow-y:auto;width:auto;height:auto;">
<style>#yezzkpyudx table {
  font-family: system-ui, 'Segoe UI', Roboto, Helvetica, Arial, sans-serif, 'Apple Color Emoji', 'Segoe UI Emoji', 'Segoe UI Symbol', 'Noto Color Emoji';
  -webkit-font-smoothing: antialiased;
  -moz-osx-font-smoothing: grayscale;
}
&#10;#yezzkpyudx thead, #yezzkpyudx tbody, #yezzkpyudx tfoot, #yezzkpyudx tr, #yezzkpyudx td, #yezzkpyudx th {
  border-style: none;
}
&#10;#yezzkpyudx p {
  margin: 0;
  padding: 0;
}
&#10;#yezzkpyudx .gt_table {
  display: table;
  border-collapse: collapse;
  line-height: normal;
  margin-left: auto;
  margin-right: auto;
  color: #333333;
  font-size: 16px;
  font-weight: normal;
  font-style: normal;
  background-color: #FFFFFF;
  width: auto;
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #A8A8A8;
  border-right-style: none;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #A8A8A8;
  border-left-style: none;
  border-left-width: 2px;
  border-left-color: #D3D3D3;
}
&#10;#yezzkpyudx .gt_caption {
  padding-top: 4px;
  padding-bottom: 4px;
}
&#10;#yezzkpyudx .gt_title {
  color: #333333;
  font-size: 125%;
  font-weight: initial;
  padding-top: 4px;
  padding-bottom: 4px;
  padding-left: 5px;
  padding-right: 5px;
  border-bottom-color: #FFFFFF;
  border-bottom-width: 0;
}
&#10;#yezzkpyudx .gt_subtitle {
  color: #333333;
  font-size: 85%;
  font-weight: initial;
  padding-top: 3px;
  padding-bottom: 5px;
  padding-left: 5px;
  padding-right: 5px;
  border-top-color: #FFFFFF;
  border-top-width: 0;
}
&#10;#yezzkpyudx .gt_heading {
  background-color: #FFFFFF;
  text-align: center;
  border-bottom-color: #FFFFFF;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
}
&#10;#yezzkpyudx .gt_bottom_border {
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
}
&#10;#yezzkpyudx .gt_col_headings {
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
}
&#10;#yezzkpyudx .gt_col_heading {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: normal;
  text-transform: inherit;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
  vertical-align: bottom;
  padding-top: 5px;
  padding-bottom: 6px;
  padding-left: 5px;
  padding-right: 5px;
  overflow-x: hidden;
}
&#10;#yezzkpyudx .gt_column_spanner_outer {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: normal;
  text-transform: inherit;
  padding-top: 0;
  padding-bottom: 0;
  padding-left: 4px;
  padding-right: 4px;
}
&#10;#yezzkpyudx .gt_column_spanner_outer:first-child {
  padding-left: 0;
}
&#10;#yezzkpyudx .gt_column_spanner_outer:last-child {
  padding-right: 0;
}
&#10;#yezzkpyudx .gt_column_spanner {
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  vertical-align: bottom;
  padding-top: 5px;
  padding-bottom: 5px;
  overflow-x: hidden;
  display: inline-block;
  width: 100%;
}
&#10;#yezzkpyudx .gt_spanner_row {
  border-bottom-style: hidden;
}
&#10;#yezzkpyudx .gt_group_heading {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  text-transform: inherit;
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
  vertical-align: middle;
  text-align: left;
}
&#10;#yezzkpyudx .gt_empty_group_heading {
  padding: 0.5px;
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  vertical-align: middle;
}
&#10;#yezzkpyudx .gt_from_md > :first-child {
  margin-top: 0;
}
&#10;#yezzkpyudx .gt_from_md > :last-child {
  margin-bottom: 0;
}
&#10;#yezzkpyudx .gt_row {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  margin: 10px;
  border-top-style: solid;
  border-top-width: 1px;
  border-top-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
  vertical-align: middle;
  overflow-x: hidden;
}
&#10;#yezzkpyudx .gt_stub {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  text-transform: inherit;
  border-right-style: solid;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#yezzkpyudx .gt_stub_row_group {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  text-transform: inherit;
  border-right-style: solid;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
  padding-left: 5px;
  padding-right: 5px;
  vertical-align: top;
}
&#10;#yezzkpyudx .gt_row_group_first td {
  border-top-width: 2px;
}
&#10;#yezzkpyudx .gt_row_group_first th {
  border-top-width: 2px;
}
&#10;#yezzkpyudx .gt_summary_row {
  color: #333333;
  background-color: #FFFFFF;
  text-transform: inherit;
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#yezzkpyudx .gt_first_summary_row {
  border-top-style: solid;
  border-top-color: #D3D3D3;
}
&#10;#yezzkpyudx .gt_first_summary_row.thick {
  border-top-width: 2px;
}
&#10;#yezzkpyudx .gt_last_summary_row {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
}
&#10;#yezzkpyudx .gt_grand_summary_row {
  color: #333333;
  background-color: #FFFFFF;
  text-transform: inherit;
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#yezzkpyudx .gt_first_grand_summary_row {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  border-top-style: double;
  border-top-width: 6px;
  border-top-color: #D3D3D3;
}
&#10;#yezzkpyudx .gt_last_grand_summary_row_top {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  border-bottom-style: double;
  border-bottom-width: 6px;
  border-bottom-color: #D3D3D3;
}
&#10;#yezzkpyudx .gt_striped {
  background-color: rgba(128, 128, 128, 0.05);
}
&#10;#yezzkpyudx .gt_table_body {
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
}
&#10;#yezzkpyudx .gt_footnotes {
  color: #333333;
  background-color: #FFFFFF;
  border-bottom-style: none;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 2px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
}
&#10;#yezzkpyudx .gt_footnote {
  margin: 0px;
  font-size: 90%;
  padding-top: 4px;
  padding-bottom: 4px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#yezzkpyudx .gt_sourcenotes {
  color: #333333;
  background-color: #FFFFFF;
  border-bottom-style: none;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 2px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
}
&#10;#yezzkpyudx .gt_sourcenote {
  font-size: 90%;
  padding-top: 4px;
  padding-bottom: 4px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#yezzkpyudx .gt_left {
  text-align: left;
}
&#10;#yezzkpyudx .gt_center {
  text-align: center;
}
&#10;#yezzkpyudx .gt_right {
  text-align: right;
  font-variant-numeric: tabular-nums;
}
&#10;#yezzkpyudx .gt_font_normal {
  font-weight: normal;
}
&#10;#yezzkpyudx .gt_font_bold {
  font-weight: bold;
}
&#10;#yezzkpyudx .gt_font_italic {
  font-style: italic;
}
&#10;#yezzkpyudx .gt_super {
  font-size: 65%;
}
&#10;#yezzkpyudx .gt_footnote_marks {
  font-size: 75%;
  vertical-align: 0.4em;
  position: initial;
}
&#10;#yezzkpyudx .gt_asterisk {
  font-size: 100%;
  vertical-align: 0;
}
&#10;#yezzkpyudx .gt_indent_1 {
  text-indent: 5px;
}
&#10;#yezzkpyudx .gt_indent_2 {
  text-indent: 10px;
}
&#10;#yezzkpyudx .gt_indent_3 {
  text-indent: 15px;
}
&#10;#yezzkpyudx .gt_indent_4 {
  text-indent: 20px;
}
&#10;#yezzkpyudx .gt_indent_5 {
  text-indent: 25px;
}
&#10;#yezzkpyudx .katex-display {
  display: inline-flex !important;
  margin-bottom: 0.75em !important;
}
&#10;#yezzkpyudx div.Reactable > div.rt-table > div.rt-thead > div.rt-tr.rt-tr-group-header > div.rt-th-group:after {
  height: 0px !important;
}
</style>

| **scenario_id** | **unmethylated** | **methylated** |
|-----------------|------------------|----------------|
| hom_destroy_01  | 34               | 0              |
| het_existing_01 | 14               | 10             |
| het_existing_51 | 16               | 15             |
| het_existing_02 | 8                | 5              |
| het_existing_03 | 18               | 10             |
| het_existing_04 | 22               | 0              |

</div>

Next we consider OT reads and explore how many reads contain each allele
(A, T, C and G).

``` r
# Just considering the OT reads
variant_wide <- scored_reads |>
    filter(strand == "OT", ref_base == "C") |>
    count(chrom, pos, base, haplotype, name = "n") |>
    inner_join(
        sites |> select(scenario_id, chrom, c_pos), 
        by = c("chrom", "pos" = "c_pos")
    ) |>
    summarise(n = sum(n), .by = c(scenario_id, base, haplotype)) |>
    complete(
        scenario_id,
        base = c("A", "C", "G", "T"),
        haplotype = c("hap1", "hap2"),
        fill = list(n = 0L)
    )

# Using complete above to pad out each allele, we can now count how many reads
# had each observed genotype at the C-allele of the CpG.
ot_totals <- variant_wide |>
    summarise(n = sum(n), .by = c(scenario_id, base)) |>
    pivot_wider(names_from = base, values_from = n, names_prefix = "ot_", values_fill = 0L)

head(ot_totals) |>
    fn_gt_md()
```

<div id="ncfphghhfk" style="padding-left:0px;padding-right:0px;padding-top:10px;padding-bottom:10px;overflow-x:auto;overflow-y:auto;width:auto;height:auto;">
<style>#ncfphghhfk table {
  font-family: system-ui, 'Segoe UI', Roboto, Helvetica, Arial, sans-serif, 'Apple Color Emoji', 'Segoe UI Emoji', 'Segoe UI Symbol', 'Noto Color Emoji';
  -webkit-font-smoothing: antialiased;
  -moz-osx-font-smoothing: grayscale;
}
&#10;#ncfphghhfk thead, #ncfphghhfk tbody, #ncfphghhfk tfoot, #ncfphghhfk tr, #ncfphghhfk td, #ncfphghhfk th {
  border-style: none;
}
&#10;#ncfphghhfk p {
  margin: 0;
  padding: 0;
}
&#10;#ncfphghhfk .gt_table {
  display: table;
  border-collapse: collapse;
  line-height: normal;
  margin-left: auto;
  margin-right: auto;
  color: #333333;
  font-size: 16px;
  font-weight: normal;
  font-style: normal;
  background-color: #FFFFFF;
  width: auto;
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #A8A8A8;
  border-right-style: none;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #A8A8A8;
  border-left-style: none;
  border-left-width: 2px;
  border-left-color: #D3D3D3;
}
&#10;#ncfphghhfk .gt_caption {
  padding-top: 4px;
  padding-bottom: 4px;
}
&#10;#ncfphghhfk .gt_title {
  color: #333333;
  font-size: 125%;
  font-weight: initial;
  padding-top: 4px;
  padding-bottom: 4px;
  padding-left: 5px;
  padding-right: 5px;
  border-bottom-color: #FFFFFF;
  border-bottom-width: 0;
}
&#10;#ncfphghhfk .gt_subtitle {
  color: #333333;
  font-size: 85%;
  font-weight: initial;
  padding-top: 3px;
  padding-bottom: 5px;
  padding-left: 5px;
  padding-right: 5px;
  border-top-color: #FFFFFF;
  border-top-width: 0;
}
&#10;#ncfphghhfk .gt_heading {
  background-color: #FFFFFF;
  text-align: center;
  border-bottom-color: #FFFFFF;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
}
&#10;#ncfphghhfk .gt_bottom_border {
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
}
&#10;#ncfphghhfk .gt_col_headings {
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
}
&#10;#ncfphghhfk .gt_col_heading {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: normal;
  text-transform: inherit;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
  vertical-align: bottom;
  padding-top: 5px;
  padding-bottom: 6px;
  padding-left: 5px;
  padding-right: 5px;
  overflow-x: hidden;
}
&#10;#ncfphghhfk .gt_column_spanner_outer {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: normal;
  text-transform: inherit;
  padding-top: 0;
  padding-bottom: 0;
  padding-left: 4px;
  padding-right: 4px;
}
&#10;#ncfphghhfk .gt_column_spanner_outer:first-child {
  padding-left: 0;
}
&#10;#ncfphghhfk .gt_column_spanner_outer:last-child {
  padding-right: 0;
}
&#10;#ncfphghhfk .gt_column_spanner {
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  vertical-align: bottom;
  padding-top: 5px;
  padding-bottom: 5px;
  overflow-x: hidden;
  display: inline-block;
  width: 100%;
}
&#10;#ncfphghhfk .gt_spanner_row {
  border-bottom-style: hidden;
}
&#10;#ncfphghhfk .gt_group_heading {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  text-transform: inherit;
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
  vertical-align: middle;
  text-align: left;
}
&#10;#ncfphghhfk .gt_empty_group_heading {
  padding: 0.5px;
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  vertical-align: middle;
}
&#10;#ncfphghhfk .gt_from_md > :first-child {
  margin-top: 0;
}
&#10;#ncfphghhfk .gt_from_md > :last-child {
  margin-bottom: 0;
}
&#10;#ncfphghhfk .gt_row {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  margin: 10px;
  border-top-style: solid;
  border-top-width: 1px;
  border-top-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
  vertical-align: middle;
  overflow-x: hidden;
}
&#10;#ncfphghhfk .gt_stub {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  text-transform: inherit;
  border-right-style: solid;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#ncfphghhfk .gt_stub_row_group {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  text-transform: inherit;
  border-right-style: solid;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
  padding-left: 5px;
  padding-right: 5px;
  vertical-align: top;
}
&#10;#ncfphghhfk .gt_row_group_first td {
  border-top-width: 2px;
}
&#10;#ncfphghhfk .gt_row_group_first th {
  border-top-width: 2px;
}
&#10;#ncfphghhfk .gt_summary_row {
  color: #333333;
  background-color: #FFFFFF;
  text-transform: inherit;
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#ncfphghhfk .gt_first_summary_row {
  border-top-style: solid;
  border-top-color: #D3D3D3;
}
&#10;#ncfphghhfk .gt_first_summary_row.thick {
  border-top-width: 2px;
}
&#10;#ncfphghhfk .gt_last_summary_row {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
}
&#10;#ncfphghhfk .gt_grand_summary_row {
  color: #333333;
  background-color: #FFFFFF;
  text-transform: inherit;
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#ncfphghhfk .gt_first_grand_summary_row {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  border-top-style: double;
  border-top-width: 6px;
  border-top-color: #D3D3D3;
}
&#10;#ncfphghhfk .gt_last_grand_summary_row_top {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  border-bottom-style: double;
  border-bottom-width: 6px;
  border-bottom-color: #D3D3D3;
}
&#10;#ncfphghhfk .gt_striped {
  background-color: rgba(128, 128, 128, 0.05);
}
&#10;#ncfphghhfk .gt_table_body {
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
}
&#10;#ncfphghhfk .gt_footnotes {
  color: #333333;
  background-color: #FFFFFF;
  border-bottom-style: none;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 2px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
}
&#10;#ncfphghhfk .gt_footnote {
  margin: 0px;
  font-size: 90%;
  padding-top: 4px;
  padding-bottom: 4px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#ncfphghhfk .gt_sourcenotes {
  color: #333333;
  background-color: #FFFFFF;
  border-bottom-style: none;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 2px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
}
&#10;#ncfphghhfk .gt_sourcenote {
  font-size: 90%;
  padding-top: 4px;
  padding-bottom: 4px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#ncfphghhfk .gt_left {
  text-align: left;
}
&#10;#ncfphghhfk .gt_center {
  text-align: center;
}
&#10;#ncfphghhfk .gt_right {
  text-align: right;
  font-variant-numeric: tabular-nums;
}
&#10;#ncfphghhfk .gt_font_normal {
  font-weight: normal;
}
&#10;#ncfphghhfk .gt_font_bold {
  font-weight: bold;
}
&#10;#ncfphghhfk .gt_font_italic {
  font-style: italic;
}
&#10;#ncfphghhfk .gt_super {
  font-size: 65%;
}
&#10;#ncfphghhfk .gt_footnote_marks {
  font-size: 75%;
  vertical-align: 0.4em;
  position: initial;
}
&#10;#ncfphghhfk .gt_asterisk {
  font-size: 100%;
  vertical-align: 0;
}
&#10;#ncfphghhfk .gt_indent_1 {
  text-indent: 5px;
}
&#10;#ncfphghhfk .gt_indent_2 {
  text-indent: 10px;
}
&#10;#ncfphghhfk .gt_indent_3 {
  text-indent: 15px;
}
&#10;#ncfphghhfk .gt_indent_4 {
  text-indent: 20px;
}
&#10;#ncfphghhfk .gt_indent_5 {
  text-indent: 25px;
}
&#10;#ncfphghhfk .katex-display {
  display: inline-flex !important;
  margin-bottom: 0.75em !important;
}
&#10;#ncfphghhfk div.Reactable > div.rt-table > div.rt-thead > div.rt-tr.rt-tr-group-header > div.rt-th-group:after {
  height: 0px !important;
}
</style>

| **scenario_id** | **ot_A** | **ot_C** | **ot_G** | **ot_T** |
|-----------------|----------|----------|----------|----------|
| het_existing_01 | 7        | 9        | 0        | 0        |
| het_existing_02 | 0        | 0        | 12       | 5        |
| het_existing_03 | 8        | 9        | 0        | 0        |
| het_existing_04 | 0        | 0        | 8        | 11       |
| het_existing_05 | 4        | 11       | 0        | 0        |
| het_existing_06 | 0        | 2        | 7        | 5        |

</div>

From the OT-subset data, we now filter for *only* A- and G-containing
reads. In this context, we don’t expect them to count towards any
methylation/total read counts as they are not representative of
methylation/unmethylation.

By the nature of our planting script, existing CpGs exist on haplotype
1, meaning all A and G reads should originate from haplotype 2.

``` r
ot_alt_hap <- variant_wide |>
    filter(base %in% c("A", "G")) |>
    mutate(hap_col = paste0("ot_", tolower(base), "_", haplotype)) |>
    select(scenario_id, hap_col, n) |>
    pivot_wider(names_from = hap_col, values_from = n, values_fill = 0L)

head(ot_alt_hap) |>
    fn_gt_md()
```

<div id="aoommyfyyp" style="padding-left:0px;padding-right:0px;padding-top:10px;padding-bottom:10px;overflow-x:auto;overflow-y:auto;width:auto;height:auto;">
<style>#aoommyfyyp table {
  font-family: system-ui, 'Segoe UI', Roboto, Helvetica, Arial, sans-serif, 'Apple Color Emoji', 'Segoe UI Emoji', 'Segoe UI Symbol', 'Noto Color Emoji';
  -webkit-font-smoothing: antialiased;
  -moz-osx-font-smoothing: grayscale;
}
&#10;#aoommyfyyp thead, #aoommyfyyp tbody, #aoommyfyyp tfoot, #aoommyfyyp tr, #aoommyfyyp td, #aoommyfyyp th {
  border-style: none;
}
&#10;#aoommyfyyp p {
  margin: 0;
  padding: 0;
}
&#10;#aoommyfyyp .gt_table {
  display: table;
  border-collapse: collapse;
  line-height: normal;
  margin-left: auto;
  margin-right: auto;
  color: #333333;
  font-size: 16px;
  font-weight: normal;
  font-style: normal;
  background-color: #FFFFFF;
  width: auto;
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #A8A8A8;
  border-right-style: none;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #A8A8A8;
  border-left-style: none;
  border-left-width: 2px;
  border-left-color: #D3D3D3;
}
&#10;#aoommyfyyp .gt_caption {
  padding-top: 4px;
  padding-bottom: 4px;
}
&#10;#aoommyfyyp .gt_title {
  color: #333333;
  font-size: 125%;
  font-weight: initial;
  padding-top: 4px;
  padding-bottom: 4px;
  padding-left: 5px;
  padding-right: 5px;
  border-bottom-color: #FFFFFF;
  border-bottom-width: 0;
}
&#10;#aoommyfyyp .gt_subtitle {
  color: #333333;
  font-size: 85%;
  font-weight: initial;
  padding-top: 3px;
  padding-bottom: 5px;
  padding-left: 5px;
  padding-right: 5px;
  border-top-color: #FFFFFF;
  border-top-width: 0;
}
&#10;#aoommyfyyp .gt_heading {
  background-color: #FFFFFF;
  text-align: center;
  border-bottom-color: #FFFFFF;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
}
&#10;#aoommyfyyp .gt_bottom_border {
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
}
&#10;#aoommyfyyp .gt_col_headings {
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
}
&#10;#aoommyfyyp .gt_col_heading {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: normal;
  text-transform: inherit;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
  vertical-align: bottom;
  padding-top: 5px;
  padding-bottom: 6px;
  padding-left: 5px;
  padding-right: 5px;
  overflow-x: hidden;
}
&#10;#aoommyfyyp .gt_column_spanner_outer {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: normal;
  text-transform: inherit;
  padding-top: 0;
  padding-bottom: 0;
  padding-left: 4px;
  padding-right: 4px;
}
&#10;#aoommyfyyp .gt_column_spanner_outer:first-child {
  padding-left: 0;
}
&#10;#aoommyfyyp .gt_column_spanner_outer:last-child {
  padding-right: 0;
}
&#10;#aoommyfyyp .gt_column_spanner {
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  vertical-align: bottom;
  padding-top: 5px;
  padding-bottom: 5px;
  overflow-x: hidden;
  display: inline-block;
  width: 100%;
}
&#10;#aoommyfyyp .gt_spanner_row {
  border-bottom-style: hidden;
}
&#10;#aoommyfyyp .gt_group_heading {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  text-transform: inherit;
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
  vertical-align: middle;
  text-align: left;
}
&#10;#aoommyfyyp .gt_empty_group_heading {
  padding: 0.5px;
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  vertical-align: middle;
}
&#10;#aoommyfyyp .gt_from_md > :first-child {
  margin-top: 0;
}
&#10;#aoommyfyyp .gt_from_md > :last-child {
  margin-bottom: 0;
}
&#10;#aoommyfyyp .gt_row {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  margin: 10px;
  border-top-style: solid;
  border-top-width: 1px;
  border-top-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
  vertical-align: middle;
  overflow-x: hidden;
}
&#10;#aoommyfyyp .gt_stub {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  text-transform: inherit;
  border-right-style: solid;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#aoommyfyyp .gt_stub_row_group {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  text-transform: inherit;
  border-right-style: solid;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
  padding-left: 5px;
  padding-right: 5px;
  vertical-align: top;
}
&#10;#aoommyfyyp .gt_row_group_first td {
  border-top-width: 2px;
}
&#10;#aoommyfyyp .gt_row_group_first th {
  border-top-width: 2px;
}
&#10;#aoommyfyyp .gt_summary_row {
  color: #333333;
  background-color: #FFFFFF;
  text-transform: inherit;
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#aoommyfyyp .gt_first_summary_row {
  border-top-style: solid;
  border-top-color: #D3D3D3;
}
&#10;#aoommyfyyp .gt_first_summary_row.thick {
  border-top-width: 2px;
}
&#10;#aoommyfyyp .gt_last_summary_row {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
}
&#10;#aoommyfyyp .gt_grand_summary_row {
  color: #333333;
  background-color: #FFFFFF;
  text-transform: inherit;
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#aoommyfyyp .gt_first_grand_summary_row {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  border-top-style: double;
  border-top-width: 6px;
  border-top-color: #D3D3D3;
}
&#10;#aoommyfyyp .gt_last_grand_summary_row_top {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  border-bottom-style: double;
  border-bottom-width: 6px;
  border-bottom-color: #D3D3D3;
}
&#10;#aoommyfyyp .gt_striped {
  background-color: rgba(128, 128, 128, 0.05);
}
&#10;#aoommyfyyp .gt_table_body {
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
}
&#10;#aoommyfyyp .gt_footnotes {
  color: #333333;
  background-color: #FFFFFF;
  border-bottom-style: none;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 2px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
}
&#10;#aoommyfyyp .gt_footnote {
  margin: 0px;
  font-size: 90%;
  padding-top: 4px;
  padding-bottom: 4px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#aoommyfyyp .gt_sourcenotes {
  color: #333333;
  background-color: #FFFFFF;
  border-bottom-style: none;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 2px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
}
&#10;#aoommyfyyp .gt_sourcenote {
  font-size: 90%;
  padding-top: 4px;
  padding-bottom: 4px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#aoommyfyyp .gt_left {
  text-align: left;
}
&#10;#aoommyfyyp .gt_center {
  text-align: center;
}
&#10;#aoommyfyyp .gt_right {
  text-align: right;
  font-variant-numeric: tabular-nums;
}
&#10;#aoommyfyyp .gt_font_normal {
  font-weight: normal;
}
&#10;#aoommyfyyp .gt_font_bold {
  font-weight: bold;
}
&#10;#aoommyfyyp .gt_font_italic {
  font-style: italic;
}
&#10;#aoommyfyyp .gt_super {
  font-size: 65%;
}
&#10;#aoommyfyyp .gt_footnote_marks {
  font-size: 75%;
  vertical-align: 0.4em;
  position: initial;
}
&#10;#aoommyfyyp .gt_asterisk {
  font-size: 100%;
  vertical-align: 0;
}
&#10;#aoommyfyyp .gt_indent_1 {
  text-indent: 5px;
}
&#10;#aoommyfyyp .gt_indent_2 {
  text-indent: 10px;
}
&#10;#aoommyfyyp .gt_indent_3 {
  text-indent: 15px;
}
&#10;#aoommyfyyp .gt_indent_4 {
  text-indent: 20px;
}
&#10;#aoommyfyyp .gt_indent_5 {
  text-indent: 25px;
}
&#10;#aoommyfyyp .katex-display {
  display: inline-flex !important;
  margin-bottom: 0.75em !important;
}
&#10;#aoommyfyyp div.Reactable > div.rt-table > div.rt-thead > div.rt-tr.rt-tr-group-header > div.rt-th-group:after {
  height: 0px !important;
}
</style>

| **scenario_id** | **ot_a_hap1** | **ot_a_hap2** | **ot_g_hap1** | **ot_g_hap2** |
|-----------------|---------------|---------------|---------------|---------------|
| het_existing_01 | 0             | 7             | 0             | 0             |
| het_existing_02 | 0             | 0             | 0             | 12            |
| het_existing_03 | 0             | 8             | 0             | 0             |
| het_existing_04 | 0             | 0             | 0             | 8             |
| het_existing_05 | 0             | 4             | 0             | 0             |
| het_existing_06 | 0             | 0             | 0             | 7             |

</div>

Now we can re-load the bedGraph files from `MethylDackel` and join all
the information together.

``` r
# Reload bedGraph files
a1 <- fn_read_bedgraph_supp(here("dataset", "analyses", "analysis_1", "a1_CpG.bedGraph"))
a2 <- fn_read_bedgraph_supp(here("dataset", "analyses", "analysis_2", "a2_CpG.bedGraph"))

site_table <- sites |>
    select(scenario_id, chrom, start, c_pos, ref, alt, gt, group, group_label) |>
    left_join(both, by = "scenario_id") |>
    left_join(ot_totals, by = "scenario_id") |>
    left_join(ot_alt_hap, by = "scenario_id") |>
    left_join(a1, by = c("chrom", "start")) |>
    left_join(a2 |> transmute(chrom, start, in_a2 = TRUE), by = c("chrom", "start")) |>
    rename(bed_m = m, bed_um = um) |>
    mutate(
        called_a2 = replace_na(in_a2, FALSE),
        rec_m = replace_na(methylated, 0L),
        rec_um = replace_na(unmethylated, 0L),
        bed_m = replace_na(bed_m, 0L),
        bed_um = replace_na(bed_um, 0L),
        match = rec_m == bed_m & rec_um == bed_um,
        across(c(starts_with("ot_"), starts_with("ot_a_"), starts_with("ot_g_")), \(x) replace_na(x, 0L))
    ) |>
    select(
        scenario_id, chrom, start, c_pos, ref, alt, gt, group, group_label,
        rec_m, rec_um, bed_m, bed_um, match, called_a2,
        ot_a = ot_A, ot_c = ot_C, ot_g = ot_G, ot_t = ot_T,
        ot_a_hap1, ot_a_hap2, ot_g_hap1, ot_g_hap2
    )

if (!all(site_table$match)) {
    bad <- site_table |> filter(!match) |> select(scenario_id, rec_m, rec_um, bed_m, bed_um)
    print(bad)
    stop("reconstructed counts do not match the Analysis 1 bedGraph")
}

head(site_table) |>
    fn_gt_md()
```

<div id="smavxzqape" style="padding-left:0px;padding-right:0px;padding-top:10px;padding-bottom:10px;overflow-x:auto;overflow-y:auto;width:auto;height:auto;">
<style>#smavxzqape table {
  font-family: system-ui, 'Segoe UI', Roboto, Helvetica, Arial, sans-serif, 'Apple Color Emoji', 'Segoe UI Emoji', 'Segoe UI Symbol', 'Noto Color Emoji';
  -webkit-font-smoothing: antialiased;
  -moz-osx-font-smoothing: grayscale;
}
&#10;#smavxzqape thead, #smavxzqape tbody, #smavxzqape tfoot, #smavxzqape tr, #smavxzqape td, #smavxzqape th {
  border-style: none;
}
&#10;#smavxzqape p {
  margin: 0;
  padding: 0;
}
&#10;#smavxzqape .gt_table {
  display: table;
  border-collapse: collapse;
  line-height: normal;
  margin-left: auto;
  margin-right: auto;
  color: #333333;
  font-size: 16px;
  font-weight: normal;
  font-style: normal;
  background-color: #FFFFFF;
  width: auto;
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #A8A8A8;
  border-right-style: none;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #A8A8A8;
  border-left-style: none;
  border-left-width: 2px;
  border-left-color: #D3D3D3;
}
&#10;#smavxzqape .gt_caption {
  padding-top: 4px;
  padding-bottom: 4px;
}
&#10;#smavxzqape .gt_title {
  color: #333333;
  font-size: 125%;
  font-weight: initial;
  padding-top: 4px;
  padding-bottom: 4px;
  padding-left: 5px;
  padding-right: 5px;
  border-bottom-color: #FFFFFF;
  border-bottom-width: 0;
}
&#10;#smavxzqape .gt_subtitle {
  color: #333333;
  font-size: 85%;
  font-weight: initial;
  padding-top: 3px;
  padding-bottom: 5px;
  padding-left: 5px;
  padding-right: 5px;
  border-top-color: #FFFFFF;
  border-top-width: 0;
}
&#10;#smavxzqape .gt_heading {
  background-color: #FFFFFF;
  text-align: center;
  border-bottom-color: #FFFFFF;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
}
&#10;#smavxzqape .gt_bottom_border {
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
}
&#10;#smavxzqape .gt_col_headings {
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
}
&#10;#smavxzqape .gt_col_heading {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: normal;
  text-transform: inherit;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
  vertical-align: bottom;
  padding-top: 5px;
  padding-bottom: 6px;
  padding-left: 5px;
  padding-right: 5px;
  overflow-x: hidden;
}
&#10;#smavxzqape .gt_column_spanner_outer {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: normal;
  text-transform: inherit;
  padding-top: 0;
  padding-bottom: 0;
  padding-left: 4px;
  padding-right: 4px;
}
&#10;#smavxzqape .gt_column_spanner_outer:first-child {
  padding-left: 0;
}
&#10;#smavxzqape .gt_column_spanner_outer:last-child {
  padding-right: 0;
}
&#10;#smavxzqape .gt_column_spanner {
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  vertical-align: bottom;
  padding-top: 5px;
  padding-bottom: 5px;
  overflow-x: hidden;
  display: inline-block;
  width: 100%;
}
&#10;#smavxzqape .gt_spanner_row {
  border-bottom-style: hidden;
}
&#10;#smavxzqape .gt_group_heading {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  text-transform: inherit;
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
  vertical-align: middle;
  text-align: left;
}
&#10;#smavxzqape .gt_empty_group_heading {
  padding: 0.5px;
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  vertical-align: middle;
}
&#10;#smavxzqape .gt_from_md > :first-child {
  margin-top: 0;
}
&#10;#smavxzqape .gt_from_md > :last-child {
  margin-bottom: 0;
}
&#10;#smavxzqape .gt_row {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  margin: 10px;
  border-top-style: solid;
  border-top-width: 1px;
  border-top-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
  vertical-align: middle;
  overflow-x: hidden;
}
&#10;#smavxzqape .gt_stub {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  text-transform: inherit;
  border-right-style: solid;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#smavxzqape .gt_stub_row_group {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  text-transform: inherit;
  border-right-style: solid;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
  padding-left: 5px;
  padding-right: 5px;
  vertical-align: top;
}
&#10;#smavxzqape .gt_row_group_first td {
  border-top-width: 2px;
}
&#10;#smavxzqape .gt_row_group_first th {
  border-top-width: 2px;
}
&#10;#smavxzqape .gt_summary_row {
  color: #333333;
  background-color: #FFFFFF;
  text-transform: inherit;
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#smavxzqape .gt_first_summary_row {
  border-top-style: solid;
  border-top-color: #D3D3D3;
}
&#10;#smavxzqape .gt_first_summary_row.thick {
  border-top-width: 2px;
}
&#10;#smavxzqape .gt_last_summary_row {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
}
&#10;#smavxzqape .gt_grand_summary_row {
  color: #333333;
  background-color: #FFFFFF;
  text-transform: inherit;
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#smavxzqape .gt_first_grand_summary_row {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  border-top-style: double;
  border-top-width: 6px;
  border-top-color: #D3D3D3;
}
&#10;#smavxzqape .gt_last_grand_summary_row_top {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  border-bottom-style: double;
  border-bottom-width: 6px;
  border-bottom-color: #D3D3D3;
}
&#10;#smavxzqape .gt_striped {
  background-color: rgba(128, 128, 128, 0.05);
}
&#10;#smavxzqape .gt_table_body {
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
}
&#10;#smavxzqape .gt_footnotes {
  color: #333333;
  background-color: #FFFFFF;
  border-bottom-style: none;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 2px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
}
&#10;#smavxzqape .gt_footnote {
  margin: 0px;
  font-size: 90%;
  padding-top: 4px;
  padding-bottom: 4px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#smavxzqape .gt_sourcenotes {
  color: #333333;
  background-color: #FFFFFF;
  border-bottom-style: none;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 2px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
}
&#10;#smavxzqape .gt_sourcenote {
  font-size: 90%;
  padding-top: 4px;
  padding-bottom: 4px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#smavxzqape .gt_left {
  text-align: left;
}
&#10;#smavxzqape .gt_center {
  text-align: center;
}
&#10;#smavxzqape .gt_right {
  text-align: right;
  font-variant-numeric: tabular-nums;
}
&#10;#smavxzqape .gt_font_normal {
  font-weight: normal;
}
&#10;#smavxzqape .gt_font_bold {
  font-weight: bold;
}
&#10;#smavxzqape .gt_font_italic {
  font-style: italic;
}
&#10;#smavxzqape .gt_super {
  font-size: 65%;
}
&#10;#smavxzqape .gt_footnote_marks {
  font-size: 75%;
  vertical-align: 0.4em;
  position: initial;
}
&#10;#smavxzqape .gt_asterisk {
  font-size: 100%;
  vertical-align: 0;
}
&#10;#smavxzqape .gt_indent_1 {
  text-indent: 5px;
}
&#10;#smavxzqape .gt_indent_2 {
  text-indent: 10px;
}
&#10;#smavxzqape .gt_indent_3 {
  text-indent: 15px;
}
&#10;#smavxzqape .gt_indent_4 {
  text-indent: 20px;
}
&#10;#smavxzqape .gt_indent_5 {
  text-indent: 25px;
}
&#10;#smavxzqape .katex-display {
  display: inline-flex !important;
  margin-bottom: 0.75em !important;
}
&#10;#smavxzqape div.Reactable > div.rt-table > div.rt-thead > div.rt-tr.rt-tr-group-header > div.rt-th-group:after {
  height: 0px !important;
}
</style>

| **scenario_id** | **chrom** | **start** | **c_pos** | **ref** | **alt** | **gt** | **group** | **group_label** | **rec_m** | **rec_um** | **bed_m** | **bed_um** | **match** | **called_a2** | **ot_a** | **ot_c** | **ot_g** | **ot_t** | **ot_a_hap1** | **ot_a_hap2** | **ot_g_hap1** | **ot_g_hap2** |
|----|----|----|----|----|----|----|----|----|----|----|----|----|----|----|----|----|----|----|----|----|----|----|
| hom_destroy_01 | chr20 | 101,323 | 101,324 | C | T | 1\|1 | hom_ct | Homozygous C\>T | 0 | 34 | 0 | 34 | TRUE | FALSE | 0 | 0 | 0 | 17 | 0 | 0 | 0 | 0 |
| het_existing_01 | chr20 | 121,505 | 121,506 | C | A | 0\|1 | het_ca | Heterozygous C\>A | 10 | 14 | 10 | 14 | TRUE | TRUE | 7 | 9 | 0 | 0 | 0 | 7 | 0 | 0 |
| het_existing_51 | chr20 | 141,987 | 141,988 | C | T | 0\|1 | het_ct | Heterozygous C\>T | 15 | 16 | 15 | 16 | TRUE | FALSE | 0 | 9 | 0 | 8 | 0 | 0 | 0 | 0 |
| het_existing_02 | chr20 | 1,369,906 | 1,369,907 | C | G | 0\|1 | het_cg | Heterozygous C\>G | 5 | 8 | 5 | 8 | TRUE | TRUE | 0 | 0 | 12 | 5 | 0 | 0 | 0 | 12 |
| het_existing_03 | chr20 | 2,679,508 | 2,679,509 | C | A | 0\|1 | het_ca | Heterozygous C\>A | 10 | 18 | 10 | 18 | TRUE | TRUE | 8 | 9 | 0 | 0 | 0 | 8 | 0 | 0 |
| het_existing_04 | chr20 | 3,948,804 | 3,948,805 | C | G | 0\|1 | het_cg | Heterozygous C\>G | 0 | 22 | 0 | 22 | TRUE | TRUE | 0 | 0 | 8 | 11 | 0 | 0 | 0 | 8 |

</div>

Below is a summary by variant type.

``` r
summary <- site_table |>
    summarise(
        n_sites = n(),
        n_match = sum(match),
        n_called_a1 = sum(bed_m + bed_um > 0),
        n_called_a2 = sum(called_a2),
        n_with_excluded_alt = sum(if_else(group == "het_cg", ot_g, ot_a) > 0),
        ot_a = sum(ot_a),
        ot_c = sum(ot_c),
        ot_g = sum(ot_g),
        ot_t = sum(ot_t),
        ot_alt_hap2 = sum(if_else(group == "het_cg", ot_g_hap2, ot_a_hap2)),
        .by = c(group, group_label)
    )

# This script writes the four denominator artifacts:
# - ca_denominator_positions.bed  cytosines sent to mpileup
# - ca_denominator_pileup.txt     samtools mpileup of the Analysis 1 BAM
# - ca_denominator_sites.tsv      one row per planted site
# - ca_denominator_summary.tsv    one row per substitution class
# write_tsv(site_table, file.path(out_dir, "ca_denominator_sites.tsv"))
# write_tsv(summary, file.path(out_dir, "ca_denominator_summary.tsv"))

summary |>
    fn_gt_md()
```

<div id="sgkbgnaapp" style="padding-left:0px;padding-right:0px;padding-top:10px;padding-bottom:10px;overflow-x:auto;overflow-y:auto;width:auto;height:auto;">
<style>#sgkbgnaapp table {
  font-family: system-ui, 'Segoe UI', Roboto, Helvetica, Arial, sans-serif, 'Apple Color Emoji', 'Segoe UI Emoji', 'Segoe UI Symbol', 'Noto Color Emoji';
  -webkit-font-smoothing: antialiased;
  -moz-osx-font-smoothing: grayscale;
}
&#10;#sgkbgnaapp thead, #sgkbgnaapp tbody, #sgkbgnaapp tfoot, #sgkbgnaapp tr, #sgkbgnaapp td, #sgkbgnaapp th {
  border-style: none;
}
&#10;#sgkbgnaapp p {
  margin: 0;
  padding: 0;
}
&#10;#sgkbgnaapp .gt_table {
  display: table;
  border-collapse: collapse;
  line-height: normal;
  margin-left: auto;
  margin-right: auto;
  color: #333333;
  font-size: 16px;
  font-weight: normal;
  font-style: normal;
  background-color: #FFFFFF;
  width: auto;
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #A8A8A8;
  border-right-style: none;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #A8A8A8;
  border-left-style: none;
  border-left-width: 2px;
  border-left-color: #D3D3D3;
}
&#10;#sgkbgnaapp .gt_caption {
  padding-top: 4px;
  padding-bottom: 4px;
}
&#10;#sgkbgnaapp .gt_title {
  color: #333333;
  font-size: 125%;
  font-weight: initial;
  padding-top: 4px;
  padding-bottom: 4px;
  padding-left: 5px;
  padding-right: 5px;
  border-bottom-color: #FFFFFF;
  border-bottom-width: 0;
}
&#10;#sgkbgnaapp .gt_subtitle {
  color: #333333;
  font-size: 85%;
  font-weight: initial;
  padding-top: 3px;
  padding-bottom: 5px;
  padding-left: 5px;
  padding-right: 5px;
  border-top-color: #FFFFFF;
  border-top-width: 0;
}
&#10;#sgkbgnaapp .gt_heading {
  background-color: #FFFFFF;
  text-align: center;
  border-bottom-color: #FFFFFF;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
}
&#10;#sgkbgnaapp .gt_bottom_border {
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
}
&#10;#sgkbgnaapp .gt_col_headings {
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
}
&#10;#sgkbgnaapp .gt_col_heading {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: normal;
  text-transform: inherit;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
  vertical-align: bottom;
  padding-top: 5px;
  padding-bottom: 6px;
  padding-left: 5px;
  padding-right: 5px;
  overflow-x: hidden;
}
&#10;#sgkbgnaapp .gt_column_spanner_outer {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: normal;
  text-transform: inherit;
  padding-top: 0;
  padding-bottom: 0;
  padding-left: 4px;
  padding-right: 4px;
}
&#10;#sgkbgnaapp .gt_column_spanner_outer:first-child {
  padding-left: 0;
}
&#10;#sgkbgnaapp .gt_column_spanner_outer:last-child {
  padding-right: 0;
}
&#10;#sgkbgnaapp .gt_column_spanner {
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  vertical-align: bottom;
  padding-top: 5px;
  padding-bottom: 5px;
  overflow-x: hidden;
  display: inline-block;
  width: 100%;
}
&#10;#sgkbgnaapp .gt_spanner_row {
  border-bottom-style: hidden;
}
&#10;#sgkbgnaapp .gt_group_heading {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  text-transform: inherit;
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
  vertical-align: middle;
  text-align: left;
}
&#10;#sgkbgnaapp .gt_empty_group_heading {
  padding: 0.5px;
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  vertical-align: middle;
}
&#10;#sgkbgnaapp .gt_from_md > :first-child {
  margin-top: 0;
}
&#10;#sgkbgnaapp .gt_from_md > :last-child {
  margin-bottom: 0;
}
&#10;#sgkbgnaapp .gt_row {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  margin: 10px;
  border-top-style: solid;
  border-top-width: 1px;
  border-top-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 1px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 1px;
  border-right-color: #D3D3D3;
  vertical-align: middle;
  overflow-x: hidden;
}
&#10;#sgkbgnaapp .gt_stub {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  text-transform: inherit;
  border-right-style: solid;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#sgkbgnaapp .gt_stub_row_group {
  color: #333333;
  background-color: #FFFFFF;
  font-size: 100%;
  font-weight: initial;
  text-transform: inherit;
  border-right-style: solid;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
  padding-left: 5px;
  padding-right: 5px;
  vertical-align: top;
}
&#10;#sgkbgnaapp .gt_row_group_first td {
  border-top-width: 2px;
}
&#10;#sgkbgnaapp .gt_row_group_first th {
  border-top-width: 2px;
}
&#10;#sgkbgnaapp .gt_summary_row {
  color: #333333;
  background-color: #FFFFFF;
  text-transform: inherit;
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#sgkbgnaapp .gt_first_summary_row {
  border-top-style: solid;
  border-top-color: #D3D3D3;
}
&#10;#sgkbgnaapp .gt_first_summary_row.thick {
  border-top-width: 2px;
}
&#10;#sgkbgnaapp .gt_last_summary_row {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
}
&#10;#sgkbgnaapp .gt_grand_summary_row {
  color: #333333;
  background-color: #FFFFFF;
  text-transform: inherit;
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#sgkbgnaapp .gt_first_grand_summary_row {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  border-top-style: double;
  border-top-width: 6px;
  border-top-color: #D3D3D3;
}
&#10;#sgkbgnaapp .gt_last_grand_summary_row_top {
  padding-top: 8px;
  padding-bottom: 8px;
  padding-left: 5px;
  padding-right: 5px;
  border-bottom-style: double;
  border-bottom-width: 6px;
  border-bottom-color: #D3D3D3;
}
&#10;#sgkbgnaapp .gt_striped {
  background-color: rgba(128, 128, 128, 0.05);
}
&#10;#sgkbgnaapp .gt_table_body {
  border-top-style: solid;
  border-top-width: 2px;
  border-top-color: #D3D3D3;
  border-bottom-style: solid;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
}
&#10;#sgkbgnaapp .gt_footnotes {
  color: #333333;
  background-color: #FFFFFF;
  border-bottom-style: none;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 2px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
}
&#10;#sgkbgnaapp .gt_footnote {
  margin: 0px;
  font-size: 90%;
  padding-top: 4px;
  padding-bottom: 4px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#sgkbgnaapp .gt_sourcenotes {
  color: #333333;
  background-color: #FFFFFF;
  border-bottom-style: none;
  border-bottom-width: 2px;
  border-bottom-color: #D3D3D3;
  border-left-style: none;
  border-left-width: 2px;
  border-left-color: #D3D3D3;
  border-right-style: none;
  border-right-width: 2px;
  border-right-color: #D3D3D3;
}
&#10;#sgkbgnaapp .gt_sourcenote {
  font-size: 90%;
  padding-top: 4px;
  padding-bottom: 4px;
  padding-left: 5px;
  padding-right: 5px;
}
&#10;#sgkbgnaapp .gt_left {
  text-align: left;
}
&#10;#sgkbgnaapp .gt_center {
  text-align: center;
}
&#10;#sgkbgnaapp .gt_right {
  text-align: right;
  font-variant-numeric: tabular-nums;
}
&#10;#sgkbgnaapp .gt_font_normal {
  font-weight: normal;
}
&#10;#sgkbgnaapp .gt_font_bold {
  font-weight: bold;
}
&#10;#sgkbgnaapp .gt_font_italic {
  font-style: italic;
}
&#10;#sgkbgnaapp .gt_super {
  font-size: 65%;
}
&#10;#sgkbgnaapp .gt_footnote_marks {
  font-size: 75%;
  vertical-align: 0.4em;
  position: initial;
}
&#10;#sgkbgnaapp .gt_asterisk {
  font-size: 100%;
  vertical-align: 0;
}
&#10;#sgkbgnaapp .gt_indent_1 {
  text-indent: 5px;
}
&#10;#sgkbgnaapp .gt_indent_2 {
  text-indent: 10px;
}
&#10;#sgkbgnaapp .gt_indent_3 {
  text-indent: 15px;
}
&#10;#sgkbgnaapp .gt_indent_4 {
  text-indent: 20px;
}
&#10;#sgkbgnaapp .gt_indent_5 {
  text-indent: 25px;
}
&#10;#sgkbgnaapp .katex-display {
  display: inline-flex !important;
  margin-bottom: 0.75em !important;
}
&#10;#sgkbgnaapp div.Reactable > div.rt-table > div.rt-thead > div.rt-tr.rt-tr-group-header > div.rt-th-group:after {
  height: 0px !important;
}
</style>

| **group** | **group_label** | **n_sites** | **n_match** | **n_called_a1** | **n_called_a2** | **n_with_excluded_alt** | **ot_a** | **ot_c** | **ot_g** | **ot_t** | **ot_alt_hap2** |
|----|----|----|----|----|----|----|----|----|----|----|----|
| hom_ct | Homozygous C\>T | 9 | 9 | 9 | 0 | 0 | 0 | 0 | 0 | 129 | 0 |
| het_ca | Heterozygous C\>A | 25 | 25 | 24 | 24 | 24 | 165 | 94 | 0 | 85 | 165 |
| het_ct | Heterozygous C\>T | 13 | 13 | 13 | 0 | 0 | 0 | 56 | 0 | 148 | 0 |
| het_cg | Heterozygous C\>G | 25 | 25 | 25 | 25 | 25 | 0 | 68 | 178 | 103 | 178 |

</div>

Now we visualise the results.

``` r
# checks
ca <- site_table |> filter(group == "het_ca")
fn_check_excluded(ca, ca$ot_a, ca$ot_a_hap1, ca$ot_a_hap2, "heterozygous C>A")

cg <- site_table |> filter(group == "het_cg")
fn_check_excluded(cg, cg$ot_g, cg$ot_g_hap1, cg$ot_g_hap2, "heterozygous C>G")

figure_het_check <- site_table |> 
    filter(group %in% c("het_ca", "het_cg", "het_ct")) |>
    select(scenario_id, c_pos, group_label, ot_c, ot_t, ot_a, ot_g) |>
    mutate(excluded = ot_a + ot_g) |>
    select(scenario_id, c_pos, group_label, Methylated = ot_c, Unmethylated = ot_t, Excluded = excluded) |>
    pivot_longer(c(Methylated, Unmethylated, Excluded), names_to = "state", values_to = "n") |>
    mutate(
        state = factor(state, levels = c("Methylated", "Unmethylated", "Excluded")),
        scenario_id = reorder(scenario_id, c_pos)
    ) |>
    ggplot(aes(y = scenario_id, x = n, fill = state)) +
    geom_col(width = 0.85, show.legend = TRUE) +
    facet_grid(
        rows = vars(group_label), 
        scales = "free_y", 
        space = "free_y",
        labeller = label_wrap_gen(width = 15)
    ) +
    scale_fill_manual(
        values = role_colours, 
        name = "Original-top read at the variant C",
        drop = FALSE
    ) +
    scale_x_continuous(
        name = "Reads", 
        expand = expansion(mult = c(0, 0.04))
    ) +
    labs(y = NULL) +
    theme_classic() +
    theme(
        axis.title = element_text(size = 16),
        axis.text.y = element_text(size = 10),
        axis.text.x = element_text(size = 14),
        
        strip.background = element_blank(),
        strip.text = element_text(colour = "black", size = 16),
        
        legend.title = element_text(size = 16),
        legend.text = element_text(size = 14),
        
        legend.position = "bottom"
    )

saveRDS(figure_het_check, here("figures", "extract-comparison", "check_reads_at_het_cpgs.rds"))
ggsave(
    here("figures", "extract-comparison", "check_reads_at_het_cpgs.pdf"),
    plot = figure_het_check,
    device = "pdf",
    height = 8,
    width = 8,
    units = "in", 
    dpi = 600
)
figure_het_check
```

![](score-planted-sites_files/figure-commonmark/unnamed-chunk-20-1.png)
