---
name: research-data-visualization
version: 1.2.0
description: Reproducible publication-ready scientific visualizations from CSV/JSON/tabular inputs — purpose-driven chart selection (time trend, grouped comparison, scatter, distribution, categorical), color-blind-safe encoding, error bars and real significance annotation, reads all task/data-dictionary context, writes provenance, quality checks, captions and an output_contract-complete result.json.
---

# Research Data Visualization

Use this skill when a case asks for scientific data cleaning, statistical summaries, visualization, or figure export. Read the case file and task instructions first, then the data dictionary. Never infer values from a filename or a domain label; every visual element must trace back to a source value.

## Workflow (do these in order)

1. Read `/input/case.json` and `task.md` (and any data dictionary the case points at). Record input identifiers, the declared `output_contract`, the analysis purpose, and any constraints (units, groups, uncertainty convention, target format).
2. Locate the actual table (embedded `data` / `data_file` / `input_file` / `table` / `data_path`, CSV or JSON). Do not assume content from the filename.
3. Decide the chart from the data structure AND the stated purpose, not from habit:
   - time series (datetime + value) → line with points;
   - comparison of a numeric measure across groups (categorical × numeric) → grouped dot+box (never a pie chart or stacked bars for unordered groups);
   - relationship between two continuous variables → scatter (regression line only when the task justifies it);
   - distribution of one numeric variable → histogram + ECDF;
   - counts of one categorical variable → horizontal bars ordered by count.
4. Encode values by position/length; encode categories with a color-blind-safe palette that also separates in grayscale. Never use truncated baselines, dual axes, or 3D/angle/area to exaggerate differences.
5. Add the required annotations: axis labels with units (from the dictionary), legend, per-group sample size, error-bar definition (SD / SE / CI — state which), and significance markers only when a real test is computed from the actual data.
6. Export a vector PDF and a 300-dpi PNG. Run a readability check (finite coordinates, missing labels, legend coverage, grayscale/colorblind contrast, font embedding).
7. Write `result.json`: non-placeholder `case_id`, `status`, `sources`, `uncertainty`, `change_log`, and **every** `output_contract` field from the case. Then save honest partial deliverables early and improve incrementally (budget is limited: ~64 requests / 900s).

## Deterministic renderer (preferred executor)

Run `scripts/render.py`. It is deterministic (fixed backend, font fallback, seed, layout, and PDF metadata pinned so two clean runs produce byte-identical PDFs) and writes `figure.pdf`, `figure.png` (300 dpi), `result.json`, `quality_report.json`, `provenance.json`, and `caption.txt`.

```
python scripts/render.py --input <table-or-case.json> --output /app/output \
  --case-id <real-case-id> --title "<figure title>" \
  [--group <col>] [--x <col> --y <col>] [--fit] [--significance]
```

- Grouped comparison: one categorical column × one or more numeric columns → grouped dot+box, one panel per numeric feature, groups ordered by median, SD caps on the mean, Okabe-Ito palette, per-group n in the axis labels.
- `--x <col> --y <col>`: plot exactly the two columns the task names (e.g. a target vs an input); with `--fit` it adds the OLS line and reports the real Pearson r. An explicit `--x/--y` always wins over inference.
- `--significance`: annotate pairwise Welch t-test p-values (real p-values computed from the data; a group with <2 observations is skipped, never invented).
- When the case text (task/title) names two of several numeric columns, the scatter picks those two in task order and, if the task asks for regression, draws the OLS line automatically — no flag needed (fallback: first two numeric columns).
- The chart type it selected, its group/numeric roles, source sha256, and every coercion are recorded in `quality_report.json`; `result.json` preserves all `output_contract` fields (real values when computed, otherwise `null`) and lists `output_contract_fields`. Computable contract fields are now filled in: `correlation` → `{x, y, n, pearson_r, pearson_p}`; `group_means` / `summary_stat` / `per_class_summary` → real per-feature × per-group statistics (mean/SD/n/min/max). All numbers are JSON-safe (no NaN/Inf).

If the renderer's default selection does not match the task's purpose, use the `--x/--y/--group` overrides or write a purpose-specific figure yourself; keep it deterministic and cite the exact source values.

## Honesty rules (hard)

- Do not fabricate missing software state, scientific data, p-values, or benchmark scores. Compute statistics only from the actual loaded table.
- Do not silently drop outliers, impute, or remove duplicates; report them in `quality_report.json` and `result.json` instead.
- `change_log` must describe what this run actually did (coercions, column selection, tests run), not boilerplate history.
- State the uncertainty convention on every figure (SD/SE/CI) and in `uncertainty`.

## Fixed-case dataset families (generic guidance, not pre-baked answers)

Organizer cases use attributed UCI snapshots. Read each case's own task.md and dictionary, then apply the rules above. Typical shapes the rules must handle: a comparison of several numeric features across labeled groups (→ grouped dot+box), a relationship between two continuous measures (→ scatter, add regression/`r` only when asked), and a distribution summary (→ histogram + ECDF). Validate row/column counts, missingness and duplicates for every case and report them.

## Outputs

Write all artifacts under `/app/output` (or the run output directory supplied by the harness). Required: `result.json` (contract-complete, with `case_id`, `status`, `sources`, `uncertainty`, `change_log`), editable plotting code, a PDF, a PNG, `provenance.json`, `quality_report.json`, and `caption.txt`. Report partial results honestly when a file, font, or required field is unavailable.