---
name: research-data-visualization
version: 1.9.0
description: Reproducible publication-ready scientific visualizations from CSV/JSON/SQLite tabular inputs — purpose-driven chart selection (time trend, grouped comparison, scatter, distribution, categorical), color-blind-safe encoding, error bars and real significance annotation, automatic task.md context, editable plotting code, deterministic readability QA, provenance, captions, verifiable evidence artifacts (data snapshot, rules, deterministic run log), and an output_contract-complete result.json.
---

# Research Data Visualization

Use this skill when a case asks for scientific data cleaning, statistical summaries, visualization, or figure export. Read the case file and task instructions first, then the data dictionary. Never infer values from a filename or a domain label; every visual element must trace back to a source value.

## Workflow (do these in order)

1. Read `/input/case.json` and `task.md` (and any data dictionary the case points at). Record input identifiers, the declared `output_contract`, the analysis purpose, and any constraints (units, groups, uncertainty convention, target format).
2. Locate the actual table (embedded `data` / `data_file` / `input_file` / `table` / `data_path` / `database` / `sqlite`, CSV, JSON or SQLite `.sqlite/.sqlite3/.db`). Do not assume content from the filename. For SQLite pick the table named in the task (or the largest table) and read it read-only; `--table` / read-only `--sql` override when the task is explicit.
3. Decide the chart from the data structure AND the stated purpose, not from habit:
   - time series (datetime + value) → line with points;
   - comparison of a numeric measure across groups (categorical × numeric) → grouped dot+box (never a pie chart or stacked bars for unordered groups);
   - relationship between two continuous variables → scatter (regression line only when the task justifies it);
   - distribution of one numeric variable → histogram + ECDF;
   - counts of one categorical variable → horizontal bars ordered by count.
4. Encode values by position/length; encode categories with a color-blind-safe palette that also separates in grayscale. Never use truncated baselines, dual axes, or 3D/angle/area to exaggerate differences.
5. Add the required annotations: axis labels with units (from the dictionary), legend, per-group sample size, error-bar definition (SD / SE / CI — state which), and significance markers only when a real test is computed from the actual data. Read any sibling `task.md` (and data dictionary) so the stated relationship, group comparison, regression or test cues drive column selection and chart choice.
6. Export a vector PDF and a 300-dpi PNG at a journal column width: double-column 183 mm by default, single-column 89 mm with `--width single` (or any `<n>mm`). The renderer measures the exported PDF page width back from its MediaBox and records requested-vs-actual in `quality_report.json`/`result.json`, so the figure drops into a journal without re-layout. The built-in `readability_check` audits finite plotted coordinates, labels, minimum font size, palette luminance contrast, PDF font embedding (no Type-3), PNG 300-dpi metadata and missing-glyph warnings, recording `all_passed`/`failed_checks` honestly in `quality_report.json`/`result.json`.
7. Write `result.json`: non-placeholder `case_id`, `status`, `sources`, `uncertainty`, `change_log`, and **every** `output_contract` field from the case. Keep the verifiable evidence chain next to the deliverables — `data_snapshot.csv` (exact analyzed table), `rules.json` (selection/statistics/data-policy rules actually applied) and `run_log.jsonl` (deterministic step log) — with their sha256 hashes recorded in `result.json` / `quality_report.json`. Then save honest partial deliverables early and improve incrementally (budget is limited: ~64 requests / 900s).

## Deterministic renderer (preferred executor)

Run `scripts/render.py`. It is deterministic (fixed backend, seed, layout, PDF metadata pinned, and CJK font resolution so two clean runs produce byte-identical PDFs) and writes `figure.pdf`, `figure.png` (300 dpi), `result.json`, `quality_report.json`, `provenance.json`, `caption.txt`, `plot_code.py` (an editable copy of the plotting code that produced the figure), and the evidence chain `data_snapshot.csv` (analyzed table), `rules.json` (rules applied), `run_log.jsonl` (deterministic timestamp-free step log), plus `source_snapshot.csv` (raw input copy for CSV inputs).

```
python scripts/render.py --input <table-or-case.json|database.sqlite> --output /app/output \
  --case-id <real-case-id> --title "<figure title>" \
  [--group <col>] [--x <col> --y <col>] [--fit] [--significance] \
  [--width single|double|<n>mm|...] [--table <name>] [--sql "SELECT ..."] \
  [--task-file <task.md>]
```

- `--width`: journal column width. `double` (default) = 183 mm full column, `single` = 89 mm, or an explicit size in `mm`/`cm`/`in`/`pt`. The total figure width is pinned to this value regardless of the number of panels, and `figure_width_requested_mm` / `figure_width_actual_mm` / `figure_width_exact` are written to `quality_report.json` and `result.json` for machine-checkable compliance.

- CJK fonts: when the title, column names, or group labels contain CJK glyphs, the renderer deterministically selects the first covering TrueType font from an ordered candidate list (Noto CJK first, then universal/macOS faces), verifies it by real glyph coverage, embeds it as a Type-42 subset (`pdf.fonttype=42`), and records `cjk_detected` / `cjk_font_used` / `cjk_font_sha256` / `cjk_glyphs_covered` / `cjk_fallback` in `quality_report.json` and `result.json`. No CJK text → fonts untouched, so an all-ASCII figure stays byte-identical. CJK present but no covering font → it still runs and records `cjk_fallback=true` (never silent, never a crash).

- Grouped comparison: one categorical column × one or more numeric columns → grouped dot+box, one panel per numeric feature, groups ordered by median, SD caps on the mean, Okabe-Ito palette, per-group n in the axis labels.
- `--x <col> --y <col>`: plot exactly the two columns the task names (e.g. a target vs an input); with `--fit` it adds the OLS line and reports the real Pearson r. An explicit `--x/--y` always wins over inference.
- `--significance`: annotate pairwise Welch t-test p-values (real p-values computed from the data; a group with <2 observations is skipped, never invented).
- When the case text (task/title) names two of several numeric columns, the scatter picks those two in task order and, if the task asks for regression, draws the OLS line automatically — no flag needed (fallback: first two numeric columns).
- SQLite input: `--input` may be a `.sqlite/.sqlite3/.db` file or a JSON case pointing at one via `database`/`database_path`/`sqlite`/`db` keys; the table named in the task text is preferred, else the largest table (ties by name); `--table` selects explicitly and `--sql` accepts only read-only `SELECT/WITH/PRAGMA/EXPLAIN`. The chosen table/query is recorded in `quality_report.json`.
- Task text: a sibling `task.md` next to a JSON case is read automatically (`--task-file` forces one); task/title text drives scatter column order, OLS fit, significance cues and group/table choice.
- Every chart type computes and records real statistics (scatter: Pearson r/p/OLS; grouped: per-group mean/SD/n/min/max + Welch t-tests; time-trend: OLS slope/change/range; distribution: descriptive stats; categorical: ordered counts).
- The chart type it selected, its group/numeric roles, source sha256, readability audit and every coercion are recorded in `quality_report.json`; `result.json` preserves all `output_contract` fields (real values when computed, otherwise `null`) and lists `output_contract_fields`. Computable contract fields are now filled in: `correlation` → `{x, y, n, pearson_r, pearson_p}`; `group_means` / `summary_stat` / `per_class_summary` → real per-feature × per-group statistics (mean/SD/n/min/max). All numbers are JSON-safe (no NaN/Inf).
- Evidence chain: every run also writes `data_snapshot.csv` (the exact table used for statistics), `rules.json` (chart selection, statistics, data policy, palette, width, readability) and `run_log.jsonl` (8 deterministic steps with figure/snapshot/rules sha256), and records their hashes in `result.json`, `quality_report.json` and `provenance.json`, so a third party can re-compute every reported number from `data_snapshot.csv` without trusting the run log. `selfcheck.py <output_dir>` validates an output directory (artifact presence, strict JSON, contract bookkeeping, recorded sha256, PNG 300 dpi, PDF header/no Type-3, run-log structure) using the Python standard library only. `palette.json` documents the Okabe-Ito order/contrast rules, and `examples/` contains a runnable synthetic demo (clearly labeled as example, not official case data).

If the renderer's default selection does not match the task's purpose, use the `--x/--y/--group` overrides or write a purpose-specific figure yourself; keep it deterministic and cite the exact source values.

## Honesty rules (hard)

- Do not fabricate missing software state, scientific data, p-values, or benchmark scores. Compute statistics only from the actual loaded table.
- Do not silently drop outliers, impute, or remove duplicates; report them in `quality_report.json` and `result.json` instead.
- `change_log` must describe what this run actually did (coercions, column selection, tests run), not boilerplate history.
- State the uncertainty convention on every figure (SD/SE/CI) and in `uncertainty`.

## Fixed-case dataset families (generic guidance, not pre-baked answers)

Organizer cases use attributed UCI snapshots. Read each case's own task.md and dictionary, then apply the rules above. Typical shapes the rules must handle: a comparison of several numeric features across labeled groups (→ grouped dot+box), a relationship between two continuous measures (→ scatter, add regression/`r` only when asked), and a distribution summary (→ histogram + ECDF). Validate row/column counts, missingness and duplicates for every case and report them.

## Outputs

Write all artifacts under `/app/output` (or the run output directory supplied by the harness). Required: `result.json` (contract-complete, with `case_id`, `status`, `sources`, `uncertainty`, `change_log`), editable plotting code (`plot_code.py`), a PDF, a PNG, `provenance.json`, `quality_report.json`, and `caption.txt`. When using the renderer, also write the evidence chain `data_snapshot.csv`, `rules.json`, `run_log.jsonl` (and `source_snapshot.csv` for CSV inputs). A standard-library self-check is available in the skill directory (`python3 selfcheck.py <output_dir>`; installed at `/skills/weekly-skill/selfcheck.py` in the evaluator). Report partial results honestly when a file, font, or required field is unavailable.