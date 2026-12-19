---
name: research-data-visualization
version: 1.7.0
description: Reproducible publication-ready scientific visualizations from CSV/JSON/SQLite tabular inputs — purpose-driven chart selection (time trend, grouped comparison, scatter, distribution, categorical), color-blind-safe encoding, error bars and real significance annotation, metadata/task units, automatic /input task.md context, editable plotting code, deterministic readability QA, raw-data snapshot / rule table / run log evidence chain, provenance, captions and an output_contract-complete result.json (including JSON-Schema style contracts and honest partial failures).
---

# Research Data Visualization

Use this skill when a case asks for scientific data cleaning, statistical summaries, visualization, or figure export. Read the case file and task instructions first, then the data dictionary. Never infer values from a filename or a domain label; every visual element must trace back to a source value.

## Workflow (do these in order)

1. Inspect the input directory before reading: locate `/input/case.json` (or the case file supplied by the harness), `/input/task.md`, any data dictionary, and `environment/resources.yaml` if present (paths may differ per harness — list `/input` and `/app` rather than assuming one fixed layout). Record input identifiers, the declared `output_contract`, the analysis purpose, and any constraints (units, groups, uncertainty convention, target format). Read the task text before deciding columns or chart type.
2. Locate the actual table (embedded `data` / `data_file` / `input_file` / `table` / `data_path` / `database` / `sqlite`, CSV, TSV, JSON or SQLite `.sqlite/.sqlite3/.db`). The renderer also resolves nested dataset pointers and an unambiguous single sibling table, but never guess when several tables are present. Do not assume content from the filename. For SQLite pick the table named in the task (or the largest table) and read it read-only; `--table` / read-only `--sql` override when the task is explicit.
3. Decide the chart from the data structure AND the stated purpose, not from habit:
   - time series (datetime + value) → line with points;
   - comparison of a numeric measure across groups (categorical × numeric) → grouped dot+box (never a pie chart or stacked bars for unordered groups);
   - relationship between two continuous variables → scatter (regression line only when the task justifies it);
   - distribution of one numeric variable → histogram + ECDF;
   - counts of one categorical variable → horizontal bars ordered by count.
4. Encode values by position/length; encode categories with a color-blind-safe palette that also separates in grayscale. Never use truncated baselines, dual axes, or 3D/angle/area to exaggerate differences.
5. Add the required annotations: axis labels with units (from the dictionary), legend, per-group sample size, error-bar definition (SD / SE / CI — state which), and significance markers only when a real test is computed from the actual data. Read any sibling `task.md` (and data dictionary) so the stated relationship, group comparison, regression or test cues drive column selection and chart choice.
6. Export a vector PDF and a 300-dpi PNG at a journal column width: double-column 183 mm by default, single-column 89 mm with `--width single` (or any `<n>mm`). The renderer measures the exported PDF page width back from its MediaBox and records requested-vs-actual in `quality_report.json`/`result.json`, so the figure drops into a journal without re-layout. The built-in `readability_check` audits finite plotted coordinates, labels, minimum font size, palette luminance contrast, PDF font embedding (no Type-3), PNG 300-dpi metadata and missing-glyph warnings, recording `all_passed`/`failed_checks` honestly in `quality_report.json`/`result.json`.
7. Write `result.json`: non-placeholder `case_id`, `status`, `sources`, `uncertainty`, `change_log`, and **every** `output_contract` field from the case. Then save honest partial deliverables early and improve incrementally (budget is limited: ~64 requests / 900s).

## Deterministic renderer (preferred executor)

Run the renderer that lives beside this `SKILL.md`. Resolve it from the skill directory, **not** from the current working directory: in the Harbor image the skill is normally installed at `/skills/weekly-skill`, so the absolute path is usually `/skills/weekly-skill/scripts/render.py`. If that path does not exist, use the directory containing this file (`<skill-dir>/scripts/render.py`). The renderer is deterministic (fixed backend, seed, layout, PDF metadata pinned, and CJK font resolution so two clean runs produce byte-identical PDFs) and writes `figure.pdf`, `figure.png` (300 dpi), `result.json`, `quality_report.json`, `provenance.json`, `caption.txt`, `plot_code.py` (an editable copy of the plotting code that produced the figure), plus the reproducible evidence chain `data_snapshot.csv`, `rules.json` and timestamp-free `run_log.jsonl` (sha256 recorded in provenance.json / result.json).

```
python3 -B /skills/weekly-skill/scripts/render.py \
  --input /input/case.json --output /app/output \
  [--case-id <real-case-id>] [--title "<figure title>"] \
  [--group <col>] [--x <col> --y <col>] [--fit] [--significance] \
  [--width single|double|<n>mm|...] [--table <name>] [--sql "SELECT ..."] \
  [--task-file /input/task.md]
```

`--case-id` and `--title` are now optional: when omitted they are derived honestly from the case JSON (`case_id`/`id`, `title`/`name`) or the `task.md` heading; pass them explicitly when the real identifiers are known. If `/input/case.json` is not next to `task.md`, always pass `--task-file`. Before spending the whole budget on polish, run the renderer once and save its honest outputs (even partial) so a run can never end with an empty `/app/output`.

- `--width`: journal column width. `double` (default) = 183 mm full column, `single` = 89 mm, or an explicit size in `mm`/`cm`/`in`/`pt`. The total figure width is pinned to this value regardless of the number of panels, and `figure_width_requested_mm` / `figure_width_actual_mm` / `figure_width_exact` are written to `quality_report.json` and `result.json` for machine-checkable compliance.

- CJK fonts: when the title, column names, or group labels contain CJK glyphs, the renderer deterministically selects the first covering TrueType font from an ordered candidate list (Noto CJK first, then universal/macOS faces), verifies it by real glyph coverage, embeds it as a Type-42 subset (`pdf.fonttype=42`), and records `cjk_detected` / `cjk_font_used` / `cjk_font_sha256` / `cjk_glyphs_covered` / `cjk_fallback` in `quality_report.json` and `result.json`. No CJK text → fonts untouched, so an all-ASCII figure stays byte-identical. CJK present but no covering font → it still runs and records `cjk_fallback=true` (never silent, never a crash).

- Grouped comparison: one categorical column × one or more numeric columns → grouped dot+box, one panel per numeric feature, groups ordered by median, SD caps on the mean, Okabe-Ito palette, per-group n in the axis labels.
- `--x <col> --y <col>`: plot exactly the two columns the task names (e.g. a target vs an input); with `--fit` it adds the OLS line and reports the real Pearson r. An explicit `--x/--y` always wins over inference.
- `--significance`: annotate pairwise Welch t-test p-values (real p-values computed from the data; a group with <2 observations is skipped, never invented). Task text mentioning uncertainty/error bars/standard deviation/confidence interval/comparison cues also turns brackets on automatically; only p<0.05 adjacent pairs are drawn.
- When the case text (task/title) names two of several numeric columns, the scatter picks those two in task order and, if the task asks for regression, draws the OLS line automatically — no flag needed (fallback: first two numeric columns).
- SQLite input: `--input` may be a `.sqlite/.sqlite3/.db` file or a JSON case pointing at one via `database`/`database_path`/`sqlite`/`db` keys; the table named in the task text is preferred, else the largest table (ties by name); `--table` selects explicitly and `--sql` accepts only read-only `SELECT/WITH/PRAGMA/EXPLAIN`. The chosen table/query is recorded in `quality_report.json`.
- Task text: a sibling `task.md` next to a JSON case is read automatically (`--task-file` forces one); task/title text drives scatter column order, OLS fit, significance cues, group/table choice and unit phrases.
- Result self-checks: `result.json` records `figure_elements` (per-element applicability), `verification` (independent recomputation of Pearson r / group means from the written `data_snapshot.csv` compared with the reported values), `evidence_files` with sha256, and `output_contract_values`/`output_contract_missing`.
- Units: numeric column units are resolved from case metadata (`units` map, data dictionary, column/variable descriptors) or unambiguous task-text phrases like `col (unit)` / `col in unit`, then placed on axis labels, caption and `result.json` (`units`). Unknown units are left bare — nothing is guessed from the column name alone.
- Every chart type computes and records real statistics (scatter: Pearson r/p/OLS; grouped: per-group mean/SD/n/min/max + Welch t-tests; time-trend: OLS slope/change/range; distribution: descriptive stats; categorical: ordered counts).
- Grouped figures now include a per-group legend with sample sizes, distinct marker shapes so categories remain separable in grayscale, panel letters, and an on-figure `bars = SD, whiskers = 1.5xIQR` definition (also recorded in `readability_check`).
- The chart type it selected, its group/numeric roles, source sha256, readability audit and every coercion are recorded in `quality_report.json`; `result.json` preserves all `output_contract` fields (real values when computed, otherwise `null`) and lists `output_contract_fields`. `output_contract` may be a mapping, a field list, a wrapper object, or a JSON-Schema-style `{properties, required}` object (extra metadata such as `description` is allowed). Computable contract fields are filled in: `correlation` → `{x, y, n, pearson_r, pearson_p}`; `group_means` / `summary_stat` / `per_class_summary` → real per-feature × per-group statistics (mean/SD/n/min/max); structural fields such as `figure_path`, `row_count`, `column_count`, `source_sha256`, `missing_report` and `duplicate_rows` are filled from the real run. Fields that genuinely cannot be computed stay `null` and are listed in `output_contract_missing`. All numbers are JSON-safe (no NaN/Inf).
- If rendering fails part-way (missing input, unsupported schema, etc.) the renderer still writes an honest partial `result.json` with `status: "error"` and the exception details, plus `quality_report.json`/`provenance.json`/`caption.txt` when the output directory is writable; it exits non-zero and never claims a figure was produced.

If the renderer's default selection does not match the task's purpose, use the `--x/--y/--group` overrides or write a purpose-specific figure yourself; keep it deterministic and cite the exact source values.

## Honesty rules (hard)

- Do not fabricate missing software state, scientific data, p-values, or benchmark scores. Compute statistics only from the actual loaded table.
- Do not silently drop outliers, impute, or remove duplicates; report them in `quality_report.json` and `result.json` instead.
- `change_log` must describe what this run actually did (coercions, column selection, tests run), not boilerplate history.
- State the uncertainty convention on every figure (SD/SE/CI) and in `uncertainty`.

## Fixed-case dataset families (generic guidance, not pre-baked answers)

Organizer cases use attributed UCI snapshots. Read each case's own task.md and dictionary, then apply the rules above. Typical shapes the rules must handle: a comparison of several numeric features across labeled groups (→ grouped dot+box), a relationship between two continuous measures (→ scatter, add regression/`r` only when asked), and a distribution summary (→ histogram + ECDF). Validate row/column counts, missingness and duplicates for every case and report them.

## Outputs

Write all artifacts under `/app/output` (or the run output directory supplied by the harness). Required: `result.json` (contract-complete, with `case_id`, `title`, `status`, `sources`, `uncertainty`, `change_log`), editable plotting code (`plot_code.py`), a PDF, a PNG, `provenance.json`, `quality_report.json`, `caption.txt`, and the reproducible evidence chain `data_snapshot.csv` (raw loaded table), `rules.json` (explicit rule table) and `run_log.jsonl` (timestamp-free step log). Report partial results honestly when a file, font, or required field is unavailable; a failed run must say `status: "error"` rather than pretend success.