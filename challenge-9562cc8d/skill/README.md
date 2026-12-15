# Research Data Visualization — Skill 使用与说明

可被 Agent 调用的科研数据可视化 Skill：从 CSV / JSON / 表格输入确定性地产出
投稿级图件（矢量 PDF + 300 dpi PNG）、逐元素可溯源的结果档案，以及覆盖 case 声明
`output_contract` 全部字段的 `result.json`。

- Skill 本体：`SKILL.md`（规则与诚实红线，评测机装到 `/skills/weekly-skill`）。
- 确定性渲染器：`scripts/render.py`（可独立运行，见下）。
- 作品说明：`SUBMISSION.md`（好任务 / 好作品 / 好效果）。

> 本仓库只含纯文本提交内容。图件由运行时现场生成，不预制正式答案。

---

## 适用场景

- 时间序（datetime + value）→ 折线（带点）；
- 分类 × 数值的分组比较 → 分组点+箱（每数值特征一个面板，Okabe-Ito 色盲安全配色，
  每组 n、均值±SD）；
- 两个连续变量的关系 → 散点（任务要求时才加 OLS 线，报真实 Pearson r + p）；
- 单数值变量分布 → 直方图 + ECDF；
- 单分类计数 → 按计数排序的水平条形。

## 调用方式

```bash
python3 -B scripts/render.py --input <table-or-case.json> --output <outdir> \
  --case-id <real-case-id> --title "<figure title>" \
  [--group <col>] [--x <col> --y <col>] [--fit] [--significance]
```

参数：

- `--input`：CSV，或含 `output_contract` / `data_file` / `input_file` / `table` /
  `data_path` 的 case JSON（也接受内嵌 `data`）。
- `--output`：产物目录（一般为 `/app/output`）。
- `--case-id`：真实 case 标识（写入 result.json，非占位符）。
- `--group` / `--x` / `--y`：显式列覆盖，永远优先于 dtype 推断，用于让调用方
  Agent 精确遵循 task 的点名（如「plot strength vs age」）。
- `--fit`：散点图上叠加 OLS 回归线（任务要求回归时可用，或由 case 文本自动触发）。
- `--significance`：分组图上标注真实两两 Welch t 检验 p 值（组内 <2 样本跳过）。

## 最小调用示例

```bash
# 示例 1：两个连续变量的关系（Concrete 风格）
python3 -B scripts/render.py --input cases/concrete_case.json --output /tmp/out \
  --case-id conc-u01 --title "Concrete compressive strength vs age" \
  --x age_day --y compressive_strength_MPa --fit

# 示例 2：分类 × 数值的分组比较（Iris / Wine 风格）
python3 -B scripts/render.py --input cases/iris_case.json --output /tmp/out_iris \
  --case-id iris-u01 --title "Iris morphological comparison across species" \
  --group class --significance

# 示例 3：最小 CSV
python3 -B scripts/render.py --input data.csv --output /tmp/out_csv \
  --case-id demo-01 --title "Demo"
```

示意输出（在 `<outdir>` 下）：`figure.pdf`、`figure.png`、`result.json`、
`quality_report.json`、`provenance.json`、`caption.txt`。本示例仅为示意，不冒充正式结果。

## 输出说明

| 文件 | 内容 |
|---|---|
| `figure.pdf` | 矢量图（元数据钉死，可逐字节复现） |
| `figure.png` | 300 dpi 位图 |
| `result.json` | case 契约：`case_id`/`status`/`sources`/`uncertainty`/`change_log` + 全部 `output_contract` 字段 + `output_contract_values`（filled/null） |
| `quality_report.json` | 行/列、缺失与重复计数、图型、分组/数值列、源表 sha256 等 |
| `provenance.json` | 输入路径、源 sha256、规则、配色 |
| `caption.txt` | 可投稿的图注（说明误差定义与样本量） |

## 自查方法（可核验性）

1. **确定性**：同一输入跑两次，`figure.pdf` 的 sha256 必须逐字节一致。
2. **严格 JSON**：`result.json` 必须可解析且不含 `NaN`/`Infinity`。
3. **契约覆盖**：`result.json` 的 `output_contract_fields` 必须等于 case 声明的
   `output_contract` 全量字段，且可计算字段被填入真实值（`output_contract_values`=filled）。
4. **溯源**：`provenance.json.source_sha256` 对应解析出的真实表格。

## 依赖与版本

- 必装：`numpy`、`pandas`、`matplotlib`（`Agg` 后端，无 GUI 依赖）。
- 可选：`scipy`（缺失时 Pearson r 回退 `numpy.corrcoef`、显著性检验跳过，不崩溃）。

## 限制与失败处理

- 只支持 CSV / JSON 表格输入；其它格式会抛错并在 `change_log`/错误信息里如实说明。
- 不静默剔除离群点/插补/去重：会在 `quality_report.json` 与 `result.json` 里报告。
- 字体：默认使用 matplotlib 随附的 DejaVu 字体（可嵌入且免费）；若 case 标题/标签
  含 CJK 等非拉丁字符，渲染器按字体回退处理，Agent 应在 SKILL.md 指导下确认中文字体
  可用或回退英文标签，并如实记录。
- 算不出的 `output_contract` 字段保持 `null`（绝不编造），由 `output_contract_values`
  标为 `null` 留给复核。

## 与评测的关系

评测机把本 SKILL 装到 `/skills/weekly-skill`，用 DeepSeek Harness 在 3 个固定案例上
运行：Agent 读 `/input/case.json`+`task.md`，在 `/app/work` 工作，最终产物写
`/app/output`（含 result.json 保留全部 output_contract 字段）。本仓库不携带任何
固定案例的预制答案。