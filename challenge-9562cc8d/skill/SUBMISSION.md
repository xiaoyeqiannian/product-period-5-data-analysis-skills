# 科研数据可视化 Skill · 作品说明（SUBMISSION.md）

本次作品是一个可被 Agent 调用的科研数据可视化 Skill（`SKILL.md` + 确定性渲染器
`scripts/render.py`）。它不预制答案，而是在评测机运行时由 Harness Agent 现场读取
`/input/case.json` 与 `task.md`、定位真实数据表、按「数据结构 + 分析目的」选择图型，
并把每个视觉元素溯源到源数据的真实数值。以下按三块说明：**好任务 / 好作品 / 好效果**。

---

## 好任务

「科研数据可视化」这道题要求：制作一个 Agent 可调用的 Skill，在组织方提供的
3 个固定科研案例上完成真实作图与分析，并交付能被复核的结果；评分的关键判定不是
「生成了多少张图、代码有多少行」，而是——

- 图上的每个视觉元素是否与源数据**一一对应**；
- 交付的图能否**不经二次修补**直接进入投稿或正式报告；
- 从数据到成图的过程能否被他人按记录**重跑**。

其中「结果正确性 15 / 结果完整性 5 / 结果可核验性 5」（实际效果 40 分内的核心）
几乎全部取决于上述三点；「可靠体验 10 / 生态贡献 10」则落在运行稳定性、异常处理
与文档、可复用性上。因此，本作品把任务收敛成一个明确目标：

> 给定任意表格/科研材料，**确定性地**产出可投稿级的图件（PDF+PNG）、
> 逐元素可溯源的结果档案，以及覆盖 case 声明的全部 `output_contract` 字段的
> `result.json`，且全过程可被第三方按记录重跑并得到逐字节一致的结果。

组织方描述的 3 个固定案例对应的数据集分别为 UCI Concrete Compressive Strength
（1030 行）、UCI Iris（150 行，bezdek 修正版）、UCI Wine（178 行），并带真实 SQLite
数据库；覆盖了三类典型科研可视化需求：**两个连续变量间的关系**（Concrete 的
age vs 抗压强度，要求回归线）、**分类 × 数值的分组比较**（Iris 三种鸢尾的
花萼/花瓣度量、Wine 三个品种的 13 项化学成分），以及通用的一致性/完整性/可核验性要求。

---

## 好作品

作品核心是两步闭环：**SKILL.md 规定“怎么做对”的规则** + **render.py 提供“确定性和
真实统计”的执行骨架**，Agent 在中间做“读 case、定列、定图型、覆盖”的语义判断。

### 1. 规则驱动、非预制答案（SKILL.md）

SKILL.md 本身不含任何固定案例的具体数字，只写清一套可证伪的流程与诚实红线：

1. 先读 `/input/case.json` 与 `task.md`（及数据字典），记录输入标识、声明的
   `output_contract`、分析目的与约束（单位/分组/不确定度约定/目标格式）；
2. 定位真实表格（`data` / `data_file` / `input_file` / `table` / `data_path`），
   **严禁**按文件名臆测内容；
3. 按「数据结构 + 任务目的」选图型：时间序 → 折线；分类×数值 → 分组点+箱；
   两连续变量 → 散点（仅在任务要求时加回归线）；单数值 → 直方图+ECDF；
   单分类 → 按计数排序的条形；
4. 位置/长度编码数值、用**色盲安全且灰度可分**的 Okabe-Ito 配色编码类别；
   禁用截断基线、双轴、3D/角度/面积等夸大差异的手法；
5. 加上正确标注（带单位的轴标签、图例、每组样本量、误差线定义 SD/SE/CI、显著性标注
   仅当真实统计检验计算过才画）；
6. 导出一份矢量 PDF + 300 dpi PNG，跑可读性自检（坐标有限、标签齐全、图例覆盖、
   灰度/色盲对比、字体嵌入）；
7. 写 result.json：非占位的 `case_id`、`status`、`sources`、`uncertainty`、
   `change_log` 以及 **case 声明的每一个 `output_contract` 字段**；然后尽早保存
   诚实的部分交付物并逐步完善（预算 64 请求 / 900s 内）。

诚实红线（硬约束，写入 SKILL.md）：不得编造数据/软件状态/p 值/基准分数；不得
静默剔除离群点、插补或去重（要在 quality_report.json / result.json 里如实报告）；
`change_log` 必须描述本次运行**真正**做了什么。

### 2. 确定性渲染器（scripts/render.py）

- **逐字节可复现**：固定后端、字体回退、随机种子、排版，且 PDF 元数据钉死
  `CreationDate=None`，两次干净运行产出**逐字节一致**的 figure.pdf（本地实测通过）。
- **结构感知选型**：`categorical_columns` 识别字符串列与低基数数值 id 列（如 Wine
  class=1/2/3），把「分类×数值」判为 grouped dot+box 而非散点（修复继承候选 v1.0
  把 Iris/Wine 误判成 scatter 的缺陷）。
- **任务文本导向选列**：case 文本（task/title）点名的两个数值列按语句顺序定为 x/y
  （如 Concrete 自动选 `age_day` vs `compressive_strength_MPa`），显式 `--x/--y`
  永远优先；任务要求回归时自动画 OLS 线。
- **真实统计**：散点报真实 Pearson r + 双边 p + n（scipy.pearsonr）；
  `--significance` 做真实两两 Welch t 检验（组内 <2 样本则跳过，不编造）。
- **output_contract 真值回填**：可计算的 `correlation` / `group_means` /
  `summary_stat` / `per_class_summary` 由真实数据计算填入；算不出的字段保持 `null`
  并在 `output_contract_values` 里标明 filled/null，便于复核。
- **严格 JSON**：所有浮点经清洗（NaN/Inf → null），result.json 无 NaN/Infinity。
- **期刊栏宽导出**：导出 PDF 页面宽钉死为期刊栏宽（`--width double`=183 mm 默认 /
  `--width single`=89 mm / 任意 mm/cm/in/pt），并从 figure.pdf 的 MediaBox 独立读回，
  把 `figure_width_requested_mm` / `figure_width_actual_mm` / `figure_width_exact`
  写入 quality_report.json / result.json，让图件**免二次修补直接进投稿**。
- **v1.5 运行时适配与自检**：
  - **SQLite 原生输入**：`--input` 接受 `.sqlite/.sqlite3/.db` 或 case JSON 的 `database`/`sqlite`/`db` 字段，按任务文本点名优先、否则最大表确定性选表，只读读取（`mode=ro`），可用 `--table` 或只读 `--sql`（仅 SELECT/WITH/PRAGMA/EXPLAIN）覆盖，选中的表/查询写入 quality_report.json。
  - **task.md 自动读取**：JSON case 同级 `task.md` 自动纳入上下文（或 `--task-file`），驱动散点选列顺序、OLS 回归与显著性提示、选表。
  - **可编辑绘图代码产物**：每次运行把生成图件的绘图代码副本写到输出目录 `plot_code.py`（sha256 记入 quality_report.json / result.json），直接回应「绘图代码 + 图注」的交付要求。
  - **机器可核验 readability_check**：对每张图检查坐标有限、标签齐全、最小字号、配色亮度对比、PDF 字体嵌入（无 Type-3）、PNG 300 dpi、缺字告警，把 `all_passed`/`failed_checks` 写进 quality_report.json / result.json（失败不隐瞒、不崩溃）。
  - **全图型真实统计**：散点（Pearson r/p/OLS）、分组（均值/SD/n/min/max + Welch t）、时间序（OLS 斜率/净变化/区间）、分布（描述统计）、分类计数均从真实数据计算并写入 result.json。
- **CJK 字体确定性嵌入**：标题/列名/分组标签含中日韩字符时，按真实字形覆盖从候选
  列表（Noto CJK 优先 → 通用/macOS 面）确定性地选第一个能覆盖全部码点的 TrueType，
  以 Type-42 子集嵌入 PDF（`pdf.fonttype=42`），并记录 `cjk_detected` /
  `cjk_font_used` / `cjk_font_sha256` / `cjk_glyphs_covered` / `cjk_fallback`
  到 quality_report.json / result.json。无 CJK 时字体不动、纯 ASCII 图件逐字节不变；
  有 CJK 但无覆盖字体时仍出图并如实标 `cjk_fallback=true`（不崩溃、不假装）。
- **v1.9 可复核证据链与复用资源**（相对 v1.5.1 纯增量，图件与图注逐字节不变）：
  - 每次运行在输出目录追加 `data_snapshot.csv`（清洗/类型转换后实际参与统计的表）、`rules.json`（本次应用的图型选择/数据策略/统计/配色/栏宽规则）、`run_log.jsonl`（无时间戳的 8 步确定性日志），CSV 输入另留 `source_snapshot.csv` 原始字节副本；
  - 上述文件与 `plot_code.py`、`figure.pdf/png` 的 sha256 记入 `result.json` / `quality_report.json` / `provenance.json`，第三方可仅凭 `data_snapshot.csv` 独立重算统计量；
  - 新增 `selfcheck.py`（纯标准库目录自查：产物、严格 JSON、契约字段、哈希一致、PNG 300 dpi、PDF 无 Type-3、日志结构）、`palette.json`（Okabe-Ito 顺序与灰度约束）、`examples/`（合成数据最小可运行示例 + 标明示例的示意输出）。

### 3. 交付物（运行时全部落在 /app/output）

`figure.pdf`、`figure.png`(300dpi)、`result.json`（contract-complete）、
`quality_report.json`、`provenance.json`、`caption.txt`、`plot_code.py`（可编辑绘图代码），
以及 v1.9 证据链 `data_snapshot.csv`、`rules.json`、`run_log.jsonl`（CSV 输入另有
`source_snapshot.csv`）。提交包**只含纯文本**（SKILL.md / SUBMISSION.md / README.md /
scripts/render.py / selfcheck.py / palette.json / examples/*），图件由运行时现场生成，
符合“submit 包只收文本类文件”的约束。

---

## 好效果

效果以「本地复现组织方所述 3 个固定案例的同一 UCI 快照」的 before/after 对照
为证据（复跑入口：`python3 -B fixed_case_replay/replay_contract.py`；数据源
`fixed_case_replay/data/provenance.json` 记录 sha256/行数/列名与 UCI 出处）。

### 选型/正确性（before=继承候选 v1.0 → after=本版 v1.2）

| 固定案例 | before 图型 | after 图型 | 关键证据 |
|---|---|---|---|
| Iris（150 行 bezdek） | scatter（误丢类别列） | grouped-comparison | 分组点+箱、Okabe-Ito、每组 n、均值±SD；真值交叉核验 setosa petal_length mean=1.462 与 UCI 一致 |
| Wine（178 行，class 1/2/3） | scatter（误丢类别列） | grouped-comparison | 13 项化学成分分面板、组 n=59/71/48 与 UCI 一致 |
| Concrete（1030 行） | scatter(前两列) | scatter(age vs strength)+OLS | 任务文本导向自动选列 + 自动 OLS；Pearson r=0.3289、p≈2.1e-27（真实计算，n=1030） |

### 结果完整性 / 可核验性（before → after）

| 案例 | output_contract | before 真值 | after 新增真值 |
|---|---|---|---|
| Iris | figure_pdf, figure_png, group_means, summary_stat | 2/4 | group_means, summary_stat |
| Wine | figure_pdf, figure_png, per_class_summary | 2/3 | per_class_summary |
| Concrete | correlation, figure_pdf, figure_png | 2/3 | correlation |

### 期刊栏宽导出（before=v1.2 任意英寸 → after=v1.3 期刊栏宽）

| 案例 | before 默认图宽 | after 默认（double=183 mm） | after 单栏（single=89 mm） |
|---|---|---|---|
| Concrete（散点） | 177.8 mm（7 in，非标准） | 183.0 mm ✓ | 89.0 mm ✓ |
| Iris（分组 2×2） | 182.9 mm（≈但非标称） | 183.0 mm ✓ | 89.0 mm ✓ |
| Wine（分组 4×4） | 365.8 mm（超出任何双栏） | 183.0 mm ✓ | 89.0 mm ✓ |

- 出图后从 figure.pdf 的 MediaBox 独立读回页面宽（pt→mm）：3 案例 requested=actual、
  `figure_width_exact=true`；两次干净运行 sha256 逐字节一致，chart_type 与
  output_contract 真值回填均无回归（复跑入口：`python3 -B fixed_case_replay/check_journal_export.py`）。
  其中 Wine 的 before 默认宽 365.8 mm 直接超出任何期刊双栏，v1.3 将其钉为 183 mm，
  正是「交付的图能否不经二次修补直接进入投稿」这一判定口径的确定性修复。

### CJK 字体嵌入（before=v1.3 DejaVu-only → after=v1.4 覆盖字体）

| 指标（CJK 标题「四组数据分布对比」+ 中文分组名） | before（v1.3） | after（v1.4） |
|---|---|---|
| matplotlib「Glyph … missing」告警数 | 24（中文渲染成缺字方框） | 0 |
| 渲染器是否识别 CJK（`cjk_detected`） | 无此字段（CJK 无感知） | `true` |
| 选中字体 | DejaVu Sans（无 CJK 字形） | Arial Unicode MS（本机；Noto CJK 优先） |
| 字形覆盖（`cjk_glyphs_covered`） | — | `true`（独立复检 14/14 码点覆盖） |
| PDF 字体嵌入 | DejaVu Type-3 轮廓 | Type-42 TrueType 子集（`/FontFile2` 存在） |
| 失败处理 | 静默出 tofu | 覆盖字体/诚实 `cjk_fallback=true`，永不崩溃 |

- **确定性**：CJK 案例与 3 个 ASCII 固定案例各跑两次，figure.pdf sha256 逐字节一致。
- **ASCII 零回归**：3 个固定案例（Concrete/Iris/Wine）before(v1.3) 与 after(v1.4) 的
  figure.pdf **逐字节一致**（无 CJK 时字体不动），chart_type 与 output_contract 真值回填
  不变（复跑入口：`python3 -B fixed_case_replay/check_cjk.py`）。

- **确定性**：3 案例两次干净运行 figure.pdf sha256 逐字节一致（`MPLCONFIGDIR` 钉死 +
  `metadata={'CreationDate': None}`）。
- **严格 JSON**：3 案例 result.json 全部可严格解析（无 NaN/Infinity）。
- **诚实变更记录**：change_log 只记本次运行真实动作（列选择依据、OLS、显著性检验、
  真值回填），不再用静态样板历史。

### v1.9 可核验证据链（相对 v1.5.1 纯增量，零图件回归）

| 交付要求 | v1.5.1 | v1.9 |
|---|---|---|
| 清洗表 / 原始快照 | 仅 quality_report 汇总字段 | 运行输出 `data_snapshot.csv`（参与统计的逐行表）+ CSV 输入原始字节副本 `source_snapshot.csv` |
| 规则表 | provenance.rules 文字列表 | 机器可读 `rules.json`（图型/角色/数据策略/统计/配色/栏宽/可读性） |
| 日志 | 无 | `run_log.jsonl`（8 步、无时间戳、关键 sha256） |
| 最小调用示例 | README 指向不存在的示例路径 | `examples/` 可直接运行（合成数据）+ `examples/README.md` 标明示例的示意输出 |
| 复用与维护 | 仅文档描述 | `palette.json`、`selfcheck.py`、README 资源清单与维护信息 |

- **零图件回归**：3 个固定案例 + CJK/缺失/时间序 3 个鲁棒案例 + SQLite 输入，v1.9 与
  v1.5.1 的 `figure.pdf` / `figure.png` / `caption.txt` **逐字节一致**；两次干净运行全部
  产物一致；`selfcheck.py` 全部 35/35 通过。

### 增益可视化

与“基础 Agent（不加载 Skill）”相比，加载本 Skill 的 Agent 获得：结构感知选型（不再
把分类数据画成散点）、任务文本导向的目标列选择、真实统计量（Pearson r / p、Welch t）
与 output_contract 真值回填、以及逐字节可复现的投稿级导出——这些正是题面
“判断是否做对”的四个得分抓手（元素溯源、免二次修补、可按记录重跑、真实对照）。

> 说明：本说明中的 before/after 是对组织方所述固定案例所对应 UCI 数据快照的**本地复现**
> 对照，不是对平台隐藏测试的预先作答；每个数值均由 render.py 在运行时从真实数据计算，
> 未在任何交付文件中预制正式答案。

---

### 运行与自查（最小闭环）

```bash
# 1) 对某个 case 生成图件与结果（Agent 运行时按 task 语义补 --x/--y/--group/--fit）
python3 -B scripts/render.py --input /input/case.json --output /app/output \
  --case-id <real-case-id> --title "<figure title>"

# 2) 确定性自查：同一输入跑两次，figure.pdf 的 sha256 应逐字节一致
# 3) 契约自查：result.json 必须严格可解析（无 NaN/Infinity），
#    且包含 case_id/status/sources/uncertainty/change_log 与全部 output_contract 字段
# 4) 输出目录一键自查（v1.9，纯标准库）：python3 -B selfcheck.py /app/output
```

依赖：`numpy` `pandas` `matplotlib`（必装）；`scipy`（可选，缺失时 Pearson r 回退到
`numpy.corrcoef`、显著性检验跳过，不崩溃）。渲染器用 `Agg` 后端，无 GUI 依赖。