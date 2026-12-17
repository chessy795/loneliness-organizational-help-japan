# Online Resource 1

## Reproducibility materials for Loneliness among people who receive no organizational help in Japan

This archive supplies public source addresses and checksums, scripts, numerical outputs and a record of analysis decisions. Original respondent files remain with the providers. Use of downloaded data is subject to the applicable provider conditions. No individual records are distributed here.

Run the following commands from the extracted root in a clean Python 3.13 environment. Use a new directory for the outputs. The runner downloads missing files to the cache, checks each SHA-256 hash, and stops rather than combining different versions if any input has changed.

```
python -m pip install -r Replication/requirements.txt
python -B Replication/reproduce.py cache new_results
python -B Replication/figures.py new_results charts
```

The comparison checks all 43 numerical CSV files against the archived estimates. The tested run used cached original agency downloads. A fresh transfer from every agency was not repeated. If a provider revises a file, record the version and verify the original release separately. The scripts rely on the pinned pandas release for the transport format.

## Study sequence

The original US comparison was discovered in exploratory work. The follow-up criterion in plan.md was recorded before examining the 2025 BRFSS data. The conditional comparison within frequently lonely adults was exploratory. The two other local notes document the sequence for online and international surveys. None of these was a public registration. The Japanese bounds and sensitivity checks were developed after examining the source tables.

## Main tables and figures

- Table 1 and Fig. 1 use the direct outcome in jp_results.csv. The missed percentage divides high_no by high. The share selecting no need divides n_no by n. Only the latter proportion answers how common this response was among nonrecipients.
- Table 2 uses stress.csv. Before and after subtract the same recipient percentage from the two nonrecipient percentages. The threshold sets the weighted mean of those selecting and not selecting no need equal to the observed recipient percentage. This is an arithmetic calculation at fixed rates. Age weights for comparisons with recipients reflect all respondents with valid outcomes and known receipt in the corresponding survey year. The srs columns use the sum of the two estimated binomial variances and a multiplier of 1.96 for the standard error. They illustrate scale only and cannot supply design-based inference.
- Table 3 uses jp_results.csv and jp_tighter.csv. The two-margin calculations in jp_bounds.csv are preliminary. The age adjustment without informal help uses the common age distribution of nonrecipients with a valid outcome.
- Fig. 2 uses the gap and alwaysAmongFrequent keys in each of the 14 files ending in _extra.csv. The plotted direction subtracts never from rarely for support. The prose emphasizing always among the frequently lonely reports the magnitude in the opposite direction and states which group is higher. The copy_holm column in tests.csv covers all 14 exploratory conditional contrasts.
- The historical US and additional covariate tables are retained to distinguish earlier exploratory work from the principal comparisons. No combined effect across populations is claimed.

## Checks introduced during review

For each year, measure, age and outcome band, reason_bounds.csv records the numbers selecting no need, leaving the question blank and selecting competing reasons. Subtracting the sum of competing counts from all substantive responses, with a floor of zero, gives the lower limit on the number selecting no need alone. The upper limit is the smaller of the number selecting no need and the number giving a substantive response minus the most frequent competing count. These statements assume a substantive respondent checked at least one option. No overlap is imputed.

In stress.csv, exclusive_max_pct uses the upper count for frequent responses and the lower counts for all other responses. The comparator nonblank_other excludes all respondents selecting no need as well as blank reasons. Missing reasons and missing outcomes are tested separately. The lower and upper limits for recipient comparisons use all people in each known receipt group, including those without valid outcomes. They do not assign receipt to people who answered neither yes nor no.

## Source tables and translations




The file list in Replication/sources.csv contains the agencies’ direct URLs and SHA-256 hashes. Japan's S files cover support and L files cover loneliness. The 2021 release used different eligibility. The 2022–25 support questions follow a screen for concerns in everyday life. Support excludes services paid for directly. Japanese response labels and plain-English readings follow.

| Japanese | Reading used |
|---|---|
| 支援が必要ではないため | Because support is not necessary |
| 支援が必要だが、我慢できる程度であるため | Support is needed but the difficulty can be endured |
| 支援の受け方がわからないため | Does not know how to obtain support |
| しばしばある・常にある | Often or always |
| 受けていない | Not receiving |

| Year | Question | Status by loneliness | Reasons by loneliness | Age totals | Informal help by age and reasons | Support type | Status and informal checks |
|---|---|---|---|---|---|---|---|
| 2021 | 14 and 14-3 | L 1-15 | L 1-15 | L 1-15 | Not used | Not used | Unfiltered benchmark |
| 2022 | 18 and 18-3 | S 4-14 | S 4-26 | S 4-20 | S 4-24 | S 4-19 | L 1-15 |
| 2023 | 19 and 19-3 | S 4-17 | S 4-30 | S 4-23 | S 4-28 | S 4-22 | L 1-18 |
| 2024 | 23 and 23-3 | S 4-20 | S 4-32 | S 4-24 | S 4-30 | S 4-23 | L 1-23 |
| 2025 | 23 and 23-3 | S 4-20 | S 4-36 | S 4-28 | S 4-34 | S 4-27 | L 1-23 |

Each row in Results/jp_cells.csv represents a released stratum and loneliness level. Level 0 is the highest category on each measure, followed by successively lower categories. Do not add sex, age and total rows or combine the two instruments. In jp_results.csv the main gap is the percentage among other nonrecipients less the percentage among respondents selecting no need. The srs columns are illustrative independent binomial approximations only. No Japanese design-based intervals are claimed. The three-item Japanese measure has four response options, with a maximum score of 12.

The initial two-margin model is in jp_bounds.csv. Use jp_tighter.csv for Table 3. The latter imposes additional age-by-informal-help upper limits on every loneliness category including missing. Neither table describes identified individuals. Each published combination of age and informal help has the same target weight in both reason groups. With no observations for one group in a cell, its standardized rate may take any value from zero to one. If a category was missing, the algorithm allowed the outcome to take the value most adverse to the contrast. The intervals are limits from selected counts, not confidence intervals. In jp_overlap.csv the maximum is a conservative upper bound on choosing both answers using only the outcome-specific reason counts.

For Scotland, the two exact count pairs on page 40 are reported in the source. Figure 15 on page 38 gives group sizes and rounded percentages. The two inferred counts are the unique integer solution under nearest-whole-percent rounding and the reported combined total. The paper uses the printed percentages. This is a re-expression of published results, not an independent Scottish discovery.



## US diagnostics



- Results/tests.csv supplies both main denominators, the model shares, joint statistics and adjusted p values. N denotes NHIS, B denotes BRFSS and H denotes the nine 2024 Household Pulse cycles. The in-scope count precedes item exclusions. The 14 sets of interviews cannot be assumed to represent unique individuals.
- Files ending in _extra.csv retain the two percentages and the rare-minus-never gap for each contrast. L1 through L5 correspond to always, usually, sometimes, rarely and never feeling lonely. cond1 through cond4 condition on any loneliness. alwaysAmongFrequent is the percentage answering always among those answering usually or always. Its gap in the files uses rare minus never. The manuscript text gives the magnitude with the higher group identified.
- required0, required5 and required10 assume the additional group reports frequent loneliness at 0%, 5% or 10%. bound1 through bound5 are category-specific constraints. In tests.csv, minimum_pct uses the binary frequent-loneliness threshold. The largest of the five bounds gives all_categories_pct, which matches all five categories. In the 2025 BRFSS data the two values are 25.48% and 62.55%, respectively. B2025_sites.csv gives the jurisdiction estimates in gap and the estimates omitting each jurisdiction in without. These calculations require a common reference profile. The first-order intervals for individual ratios are pointwise and do not correct for selecting a maximum.
- For the two national interview files, unmet is a cost barrier to needed counseling. anycare combines receipt, delay and unmet need using complete responses. L5 and L12S5 suffixes identify respondents who never felt lonely and those frequently lonely with no general support respectively. Y and N indicate subgroups. Low contact requires both less than weekly telephone and in-person contact. NHIS also includes video calls.
- Results/contexts.csv provides the counseling gaps within the never group and the paired parent comparison. For the latter, a denotes rare and b never. The signed change is general minus parenting. Results/nhanes.csv preserves separate age ranges. The age60 and age40to59 rows describe separate eligibility groups. The combined eligible row is diagnostic because eligibility varies across cycles. Missing follow-ups are not negative answers.
- The original Tables and sensitivity work remain in N and B files without the extra suffix, the site and flow files and tipping.csv. The last file concerns changing existing double-never answers, a different question from adding an extra group. See the program files for exact variable mappings.
- Replication/plan.md and extension_plan.md are local decision records. The earlier description of singleton handling as conservative does not guarantee conservative coverage. Later diagnostics are identified in the article.
- Code reads the original public data, compares all numerical results against the archive and runs alternate checks. Population weights do not eliminate nonresponse, selection, unknown need or answer-format effects.


Scope note. Earlier analyses included an exploratory pooled European comparison. Those estimates concern the availability of a confidant and were removed from this article’s supplement to separate the two research questions. The original dated study notes remain intact.
