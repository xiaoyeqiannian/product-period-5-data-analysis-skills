---
name: reproducible-statistical-analysis
description: Analyze an injected scientific dataset with auditable cleaning, design-aware statistics, effect sizes, confidence intervals, diagnostics, and plain-language interpretation. Use when a case asks for descriptive or inferential statistical analysis and provides tabular, SQLite, CSV, JSON, or document data.
---

# Reproducible statistical analysis

Perform the analysis from the files actually present at runtime. Do not infer a dataset from its label and do not provide prepared answers. Work in `/app/work`, and write the final case deliverables to `/app/output` and any case-specific run artifacts to `/app/work/run/output/`.

## Deterministic helper (run first)

This package includes `scripts/analyze.py`. From the directory containing this SKILL.md, run it before writing analysis code by hand:

```bash
python3 -B scripts/analyze.py /input /app/output
```

For regression, write the requested equation as response ~ predictor(s) before accepting the helper output. Verify the fitted roles against the question, units and complete rows. Swapping the axes in simple regression preserves R². Check the slope against covariance divided by predictor variance and interpret it in response units per predictor unit. If adjustment is requested, fit the full specified model in the replay code and label any marginal fit separately.

It reads the injected `/input/case.json` and the actual data file (CSV/TSV/Excel/JSON, or SQLite via read-only query) and writes a deterministic first-pass evidence package to `/app/output`: `result.json`, `report.md`, `cleaning_ledger.json`, `analysis_data.csv`, `analysis_code.py`, and applicable figures/tables. For explicit slope or regression coefficient requests with `task_type=regression` or a requested `r2`, verify full-sample OLS and interpret R² as in-sample fit unless predictive metrics are requested. If both inference and prediction are requested, supplement the predictive output with a separate coefficient analysis and label the two samples. For prediction tasks where `output_contract` declares classification or regression fields (`accuracy`/`confusion_matrix`/`per_class_means` or `rmse`/`r2`/`mae`/`feature_importance`), it also fits a deterministic seed-42 80/20 baseline and fills those fields; otherwise it runs the matched descriptive/inferential branch. The output directory must be empty. It records relative input hashes, runtime versions, cleaning counts, method/effect size/interval fields, and a rerun command. Treat it as a starting point, not a substitute for case-specific judgement: inspect its `status`, `analysis_mode`, `errors`, and `uncertainty`, verify its numbers against the actual inputs, and extend or correct the analysis when the design or output contract is not fully covered. Never copy a prepared result or invent a missing field.

When a risk-difference interval has no separate hypothesis test, keep `p_value` as `null`, state "no separate test" in `adjustment`/`hypothesis_test`, and say so in the report and uncertainty. Do not borrow another test's p-value for that interval.

## Required workflow

1. Read `/input/case.json`, the supplied `task.md`, and `environment/resources.yaml` when present. Identify the case id, question, data paths, output contract, units, grouping variables, outcome variables, pairing or repeated-measures fields, and requested confidence level. Then run the deterministic helper above and inspect its outputs; if it reports `failed` or `partial`, use its ledger and errors as the starting point for a corrected, case-specific analysis.
2. Inventory every input file. For CSV/TSV/JSON/Excel, inspect headers, row counts, types, missing markers, units, and a bounded preview. For SQLite, inspect tables, schemas, primary keys, row counts, and column types with read-only queries. For PDFs, extract from the actual PDF and cite page or table locations. Preserve a manifest with paths, byte hashes, sizes, and runtime versions.
3. Build a cleaning ledger before calculating results. Record original row count, duplicate key or duplicate-row rule, duplicates found and retained, missing counts by field, invalid parses, unit conversions, outlier flags, and the exact analysis row count for each result. Never silently convert missing values to zero, drop rows, winsorize, or remove an outlier.
4. Determine the design from observed fields. Distinguish one group, independent two-group, paired/repeated, and three-or-more-group data. If the design or unit is ambiguous, state the ambiguity and either ask for clarification or provide clearly labelled conditional analyses. Do not call a multi-group problem a two-sample test.
5. Produce descriptive statistics per relevant group and overall. Include `n`, missing `n`, mean, standard deviation, median, IQR, minimum, maximum, and quartiles. Report units and the denominator for every statistic. Use robust summaries when distributions are skewed, while retaining the conventional summaries.
6. Check assumptions with diagnostics appropriate to sample size. Include distribution summaries and plots when available, Shapiro-Wilk only for small/moderate groups, Q-Q or histogram evidence, and variance diagnostics for independent groups. Treat assumption tests as evidence, not proof. Record warnings for small samples, zero variance, severe imbalance, or excessive missingness.
7. Select the inferential method from the design and diagnostics. Use Welch two-sample t-test for approximately continuous independent groups with unequal variances, paired t-test for paired numeric outcomes, Mann-Whitney U or Wilcoxon signed-rank when parametric assumptions are materially poor, and one-way ANOVA/Welch ANOVA or Kruskal-Wallis for three or more independent groups. For categorical outcomes use a contingency-table test, Fisher's exact test for sparse cells, and an association effect size. Correct families of multiple comparisons with Holm when more than one confirmatory comparison is made, and do not apply a second correction to an already family-wise procedure.
8. Bind every p-value to an estimate, effect size, 95% confidence interval (or the case-specified level), method, alternative, sample sizes, and direction. Use mean difference with Welch/paired CI, Hedges' g where standardized mean difference is appropriate, rank-biserial correlation for rank tests, eta-squared or omega-squared for ANOVA, and odds ratio or Cramer's V for categorical tables. Do not describe a p-value as proof. For any interval without its own test (for example a descriptive risk-difference interval), mark `p_value: null` and state "no separate test" rather than attaching an unrelated p-value.
9. Explain results in scientific language. Separate statistical evidence from practical importance, state the estimand and direction, mention interval width and missingness, and list limitations, unresolved units, potential confounding, and any human confirmation required. A non-significant result is uncertainty about the estimate, not evidence of no effect.
10. Keep exactly one replay command in the final report, relative to the report directory. For unmodified helper outputs, run the report command with INPUT_DIR set to the original input folder. Check both matched and status. If you extend the helper, replace its command with the final script invocation and rerun it into a fresh directory to verify the complete results. Generate a compact evidence package. Include `result.json`, a human-readable `report.md`, `cleaning_ledger.json`, `analysis_data.csv` when permitted, `analysis_code.py` or a reproducible notebook/script, and plots such as `distribution.png` or `group_comparison.png` when the runtime supports them. If the helper produced these files, verify their hashes and numbers against the actual run and replace or extend anything that is incomplete or unsupported. If a PDF/PNG is required by the output contract, create a real rendered preview and record its path and dimensions.

## Result contract

`result.json` must preserve every field named by the case's `output_contract` and must add or retain:

```json
{
  "case_id": "the runtime case id",
  "status": "complete|partial|failed",
  "question": "verbatim or faithfully summarized runtime question",
  "data_manifest": [{"path":"...","sha256":"...","rows":123}],
  "cleaning": {"rows_input": 0, "rows_output": 0, "duplicates": {}, "missing": {}, "rules": []},
  "results": [{"estimand":"...","method":"...","n":0,"estimate":null,"effect_size":null,"confidence_interval":null,"p_value":null,"adjustment":null,"interpretation":"..."}],
  "assumptions": [{"check":"...","result":"...","evidence":"..."}],
  "artifacts": [{"path":"...","kind":"code|table|plot|report|preview","sha256":"..."}],
  "uncertainty": ["..."],
  "sources": ["input paths, page/table locations, and software versions"],
  "change_log": ["..."],
  "errors": []
}
```

Use `null` for unavailable numeric values and explain why in `errors` or `uncertainty`. Do not invent sample values, p-values, figures, database rows, or official scores. If execution fails, save the partial ledger and a `status: failed` result describing the exact failure and recovery step.

The deterministic helper writes an explicit `method`, `adjustment`, `confidence_interval`, `effect_size`, and `interpretation` for each result. A descriptive interval without its own hypothesis test must carry `p_value: null` and a statement such as `"no separate hypothesis test"` in `adjustment` or `hypothesis_test`; never attach a different test's p-value to it. When the helper reports `status: "partial"` or `"failed"`, extend the analysis with real computations and update `change_log`, `errors`, and `uncertainty` accordingly.

## Reproducibility and safety

Use deterministic seeds for any resampling and record them. Record Python, pandas, scipy, matplotlib, and SQLite versions when available. Keep raw input immutable. Use parameterized SQL and read-only connections. Bound previews and query results. Check that every referenced artifact exists and that hashes in `result.json` match the files at the end of the run. Mark rehearsal outputs as rehearsal and never present them as official case results.

## Minimal invocation example (illustrative only)

Input: a case JSON pointing to `measurements.csv`, grouping field `arm`, outcome `response`, and a question comparing arms. The Skill reads the actual file, writes a cleaning ledger, distinguishes a requested Welch test from a diagnostic choice, reports the raw mean difference and Hedges' g with intervals, and writes `result.json` plus a reproducible report. The numbers in this example are intentionally omitted.


长表按明确的“按 id 配对”指令分析连续结局时，核对编号、时点、结局与差值顺序。检查 result.json 的 pairing 和完整对数。重复键、方向不清或不支持的检验须核实后再推断，不可把同一对象的两次测量视作独立组。
