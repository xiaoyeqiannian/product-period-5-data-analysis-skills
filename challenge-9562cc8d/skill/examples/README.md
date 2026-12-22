# 最小可运行示例（合成数据）

> 本目录的数据是**合成的演示数据**（3 组 × 6 行、2 个数值特征），仅用于演示调用方式与
> 输出结构；**不是**组织方固定案例的数据，也不包含任何预制答案或正式结果。

## 输入

- `demo_data.csv`：18 行合成表格（`group` 分组列 + `biomarker_ng_ml`、`clearance_ml_min`
  两个数值列）。
- `demo_case.json`：演示用 case 文件，含 `task` 文本、指向 `demo_data.csv` 的
  `data_file`，以及 `output_contract`（`figure_pdf` / `figure_png` / `group_means` /
  `summary_stat`）。

## 调用

在 Skill 根目录执行：

```bash
python3 -B scripts/render.py --input examples/demo_case.json --output /tmp/out_demo \
  --case-id demo-u01 --title "Synthetic demo: biomarker comparison across treatment groups"
```

## 示意输出（示例，不冒充正式结果）

命令会在 `/tmp/out_demo` 写出：`figure.pdf`、`figure.png`、`result.json`、
`quality_report.json`、`provenance.json`、`caption.txt`、`plot_code.py`、
`data_snapshot.csv`、`source_snapshot.csv`、`rules.json`、`run_log.jsonl`。

示意 `result.json` 片段（来自上述合成数据的一次真实运行）：

```json
{
  "case_id": "demo-u01",
  "status": "complete",
  "chart_type": "grouped-comparison",
  "output_contract_fields": ["figure_pdf", "figure_png", "group_means", "summary_stat"],
  "output_contract_values": {
    "figure_pdf": "filled",
    "figure_png": "filled",
    "group_means": "filled",
    "summary_stat": "filled"
  },
  "output_contract_missing": [],
  "group_means": {
    "biomarker_ng_ml": {
      "control": 12.616666666666665,
      "drug_a": 9.35,
      "drug_b": 7.75
    },
    "clearance_ml_min": {
      "control": 47.88333333333333,
      "drug_a": 55.76666666666666,
      "drug_b": 60.88333333333333
    }
  }
}
```

示意 `caption.txt`（示例）：

> Figure. Synthetic demo: biomarker comparison across treatment groups. Grouped
> comparison of 2 numeric feature(s) across groups of 'group' (3 groups, n=18).
> ... Figure width = 183.0 mm (double-column (183 mm)), exported at journal column
> width without re-layout. ...

自查：

```bash
python3 -B selfcheck.py /tmp/out_demo
# 期望输出：35/35 checks passed
```
