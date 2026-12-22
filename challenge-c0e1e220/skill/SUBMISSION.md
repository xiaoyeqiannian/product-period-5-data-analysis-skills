# SUBMISSION：可复核的统计分析与结果解读 Skill

本提交包共 5 个 UTF-8 文本文件：根目录 `SKILL.md`、根目录 `SUBMISSION.md`、根目录 `GITHUB_URL.txt`、`scripts/analyze.py` 和 `scripts/selftest.py`。其中 `SKILL.md`（10981 B，sha256 `c2d24e7a7d6e15f87d712d9dfe6f5f645b38c1a84930d3397692648e0b4207a4`）是 Skill 入口与流程说明，`scripts/analyze.py`（356400 B，sha256 `084754f49909eb3a5c907130ac65e9d44843f0a3d8c9b507f2f402c5aa817047`）是确定性分析 helper；本文件只补充提交说明、使用边界与本地可复核对照，不改变 Skill 的统计行为，也不包含预置答案或正式案例输出。

两独立组 Welch 多结局比较按列报告未经校正的结果。单列指定与多列问题冲突时暂停推断。明确要求 Holm 且比较族完整时，保留原始 p_value，按 adjusted_p_value 判定 reject_null。区间仍为逐项区间。

宽表配对 t 检验以实际后测减前测为方向。可用 alternative 指定 greater、less 或 two-sided，均差区间仍为双侧。单侧置信限需另行分析。

明确请求简单线性回归斜率检验时，按指定 α 解释单项双侧检验，另列指定覆盖率的双侧区间。两个数值列的显式双侧斜率检验遇到多个有效 α 时，主判定保持未决，另列各水平下的条件结论。单侧回归和多重校正需另行分析。

当问题用独立子句指定“每个 sample_id 只算一次”等规则时，核对清洗账本中的实际键、删行数与冲突。技术重复需先明确独立单位及汇总方法，脚本暂停推断。

## 好任务

这道题解决科研数据分析中“数字算出来了，但计算依据和判断边界没有被保留”的真实问题。拿到表格、数据库查询结果或带缺失/异常/重复记录的实验数据时，科研人员需要回答的是：数据清洗做了什么，样本量为什么是这个数，检验是否匹配设计，效应量和置信区间是什么，结论有多确定，哪些地方仍需要人工确认。常见失败包括把缺失值当作 0、无记录地整行删除、忽略重复导入、把多组数据塞进两样本检验、只报 p 值不报效应量和区间，以及报告与代码、环境、数据来源脱节。

本题把“统计分析与结果解读”做成可被 Agent 调用的 Skill，要求在组织方提供的固定案例上真实运行并交付可复核结果。它值得做，是因为这些检查点高频、可验证，而且直接决定分析结果能否进入科研流程；同时它明确区分统计显著与实际意义、数据内证据与外部知识，不把一次计算包装成因果结论。

## 好作品

### 用同一预测点检查两种区间

在 Skill 根目录执行 `python3 -B scripts/selftest.py --at 6 --save check6`。保存目录须为新目录。此项独立检查额外使用 statsmodels 0.14.6，可用 `python3 -m pip install statsmodels==0.14.6` 安装。输入为 X 从 1 到 8、Y 依次为 4、6、7、12、11、15、17、18 的合成观测。可把 6 换成 0 到 12 之间的数，超出样本范围时需警惕外推。

示例中 X=6 的拟合均值约为 14.39。若关心同条件下的平均响应，双侧 95% 置信区间为 [13.27, 15.52]。若关心下一次读数，预测区间为 [11.50, 17.29]，因为还要计入单次观测的随机误差。两者都依赖线性模型、独立同方差正态误差等假设。

打开 `check6/audit.json` 比较独立拟合与实际输出。程序另读 `out/report.md`，按区间名称逐端点核对。即使预测均值相同，交换两个 JSON 区间也会使检查失败。输入保存在 `input/`，原始分析产物在 `out/`。

原样使用脚本输出时，可从报告目录执行报告中的复核命令。它在临时目录重算并比较全部文件，单独报告分析状态和字节一致性。软件版本变化也可能产生差异。若另加分析或附件，应使用最终生成脚本重新核验。

### 离线复算示例

在 Skill 根目录运行 `python3 -B scripts/selftest.py --save demo` 可复算下列三组合成数据。保存路径须为新目录。省略 --save 时使用临时目录并自动清理。检查失败时进程以非零状态退出。

要换用自己的两独立组数据，运行 `python3 -B scripts/selftest.py --csv samples.csv --save audit`。UTF-8 表头须为 `arm,response`，A、B 两组都要有记录，读数用整数或普通十进制小数，不接受缺失或非有限值。跨组组合最多一百万对。工具按 A、B 重排副本，保留组内次序。请妥善保管含读数的保存目录。

查看 `audit/custom/audit.json` 中的分数形式复算值 expected、脚本数值 observed 和逐项 checks。同目录 input 保存重排后的输入和固定描述问题，out 保存实际结果和报告。交换 A、B 后，两项效应都应反号，平局数保持不变。该检查只覆盖两独立组的描述统计，不能验证观测独立性、推断检验或报告全部语义。

每行代表一个独立观测。arm 为组别 A 或 B，response 为数值读数，相同读数仍保留。自测用分数运算计算 A 减 B 的均差，枚举所有跨组组合，按（A 胜数 − A 负数）除以总对数复算秩双列相关。并列计入分母。还检查分组人数、仅描述时未检验且无区间、报告含结构化解读。

| 合成示例 | A 胜 / 负 / 平 | 均差 | 秩双列相关 |
|---|---|---|---|
| opposite | 11 / 40 / 5 | 33/8 | −29/56 |
| same_mean | 3 / 6 / 0 | 0 | −1/3 |
| same_wins | 8 / 8 / 0 | 2 | 0 |

第一例中，A 组的 50 拉高了均值，但 A 仅在 56 对中的 11 对读数更高。后两例分别说明均值相等和胜负次数相等可以单独出现。56 对共享原始观测，不能当作 56 个独立样本。要增加案例，可在 EXAMPLES 增加两组整数列表，每组至少两个观测。逐对枚举适合小型验证，未覆盖配对、缺失或推断区间。

### 怎么用

Skill 名为 `reproducible-statistical-analysis`。平台把本目录安装到 `/skills/weekly-skill` 后，Agent 在案例运行中读取实际的 `/input/case.json`、`task.md` 和输入数据，在 `/app/work` 工作，并把最终成品写入 `/app/output`（需要保存的运行中间件放在 `/app/work` 下）。调用时不需要额外的网络服务、凭据或作者私有文件；运行时依赖环境预装的 Python 科学计算栈（确定性 helper 直接依赖 Python 标准库、NumPy 与 SciPy，Excel 解析与绘图按运行时是否安装 pandas/matplotlib/xlrd 等可选包而定，具体以实际环境为准）。

**实际调用**：在包含 `SKILL.md` 的目录（即 Skill 根目录）执行

```bash
python3 -B scripts/analyze.py /input /app/output
```

两个参数可省略，默认分别为 `/input` 与 `/app/output`；输出目录必须为空，避免旧文件静默进入 `result.json`。该命令读取 `/input/case.json` 和实际数据文件（CSV/TSV/TXT/JSON/Excel，或通过只读查询读取 SQLite），在 `/app/output` 写出确定性第一版证据包：`result.json`、`report.md`、`cleaning_ledger.json`、`analysis_data.csv`、`analysis_code.py`，以及适用的图表/表格（如 `group_comparison.svg`；分类/回归分支另写 `predictions.csv`、`figure_data.csv` 等）。在预测任务中，当 `output_contract` 声明分类或回归字段（`accuracy`/`confusion_matrix`/`per_class_means` 或 `rmse`/`r2`/`mae`/`feature_importance`）时，它还会拟合确定性的 seed=42 80/20 基线并填写这些字段；否则运行匹配的描述/推断分支。它记录相对输入路径的哈希、运行时版本、清洗计数、方法/效应量/区间字段和复跑命令。

这个 helper 是**起点而非替代**：运行后必须检查其 `status`、`analysis_mode`、`errors` 与 `uncertainty`，对照实际输入核对数值，并在设计或输出契约未被完全覆盖时扩展或修正分析；不得照抄预置结果或编造缺失字段。

### 关键流程

1. 读取 `/input/case.json`、提供的 `task.md` 和 `environment/resources.yaml`（如有），识别 `case_id`、问题、数据路径、输出契约、单位、分组/结果字段、配对/重复测量字段和置信水平；随后先运行上面的确定性 helper 并检查其输出。若 helper 返回 `failed` 或 `partial`，以它的账本和 `errors` 为起点做针对该案例的修正分析。
2. 盘点输入文件：检查字段、行数、类型、缺失标记、单位和受限预览；SQLite 只读检查表、模式、主键和行数；PDF 从实际文档提取并标注页码/表位置；保存路径、大小、哈希和运行时版本。
3. 先建清洗账本再加总：记录原始行数、重复键或重复行规则、缺失计数、无效解析、单位换算、异常值标记（只标记不静默删除）以及每个结果的有效分析行数。
4. 从观察到的字段判断设计（单组、独立两组、配对/重复测量、三组及以上），不把多组问题当成两样本检验；设计和单位有歧义时明确写出歧义，请求澄清或给出清楚标注的条件分析。
5. 输出每组和总体的描述统计：`n`、缺失数、均值、标准差、中位数、IQR、最小/最大值和分位数，并说明单位和分母。
6. 检查与样本量相称的假设：分布摘要、必要时的小/中样本 Shapiro-Wilk、Q-Q/直方图、独立组方差诊断；假设检验只作证据，不作证明，记录小样本、零方差、严重不均衡或高缺失警告。
7. 根据设计和诊断选择方法：近似连续的独立组用 Welch 两样本 t 检验；配对数值用配对 t 检验；参数假设明显不满足时用 Mann-Whitney U / Wilcoxon 符号秩；三组及以上用单因素 ANOVA/Welch ANOVA 或 Kruskal-Wallis；分类结局用列联表检验，稀疏格用 Fisher 精确检验并报告关联效应量；多重比较族按 Holm 校正，且不对已是族系程序的结果再次校正。
8. 把每个 p 值绑定到估计对象、效应量、95%（或案例指定水平）置信区间、方法、备择方向、样本量和方向；使用与设计匹配的效应量（如均值差及区间、Hedges' g、秩二列相关、eta²/omega²、优势比或 Cramér's V），不把 p 值称为证明。没有单独假设检验的区间（如描述性风险差区间）保持 `p_value: null` 并写明“no separate test”，不借用其他检验的 p 值。
9. 用科研人员能判断的语言解释：区分统计证据和实际重要性，说明估计对象、方向、区间宽度、缺失情况和局限，并列出未解决的单位、潜在混杂和需要人工确认的事项；不显著是估计的不确定性，不是“没有效应”的证明。
10. 生成紧凑证据包：`result.json`、`report.md`、`cleaning_ledger.json`、允许时的 `analysis_data.csv`、`analysis_code.py` 或可复跑脚本，以及运行时支持的图表；若契约要求 PDF/PNG，输出真实渲染预览并记录路径和尺寸。核对每个引用附件存在且 `result.json` 中哈希与实际文件一致。

### 输入输出与契约

输入可来自 CSV/TSV/TXT/JSON/Excel、只读 SQLite 查询或 PDF 材料；实际文件是唯一事实依据，不根据数据集标签补造数据。`result.json` 必须保留案例 `output_contract` 声明的所有字段，并包含 `case_id`、`status`（`complete|partial|failed`）、`question`、`data_manifest`、`cleaning`、`results`、`assumptions`、`artifacts`、`uncertainty`、`sources`、`change_log`、`errors`。每条结果包含估计对象、方法、样本量、估计值、效应量、置信区间、p 值、校正和解释。数值不可得时用 `null` 并在 `errors` 或 `uncertainty` 说明原因；执行失败时保存部分账本和 `status: failed` 的结果，写清失败点与恢复步骤，不伪造样本值、p 值、图表、数据库行或官方分数。

**显式分组/结果列的处理**：若 `case.json` 显式给出 `group_column` 或 `outcome_column`，helper 会先做 strip 后大小写不敏感的精确匹配，并要求唯一解析；分组列必须是 2–12 个水平的分类/二元/字符串列，结果列必须是数值列。请求列不存在、拼写错误、类型不符、归一化后重名或水平数不合法时，helper 不会静默回退启发式，而是输出 `status: "partial"`、`analysis_mode: "unresolved_columns"`、`results: []`，在 `errors`/`uncertainty`/报告中点名请求列与可用字段，退出码为 0。只要存在显式提示，`result.json` 顶层会新增 `column_selection`（`group`/`outcome` 各自的 `requested`、`resolved`、`source=explicit|heuristic`、`candidates`），`report.md` 增加“## 列选择溯源”段并与 JSON 逐项一致；无显式提示时不新增这些字段或段落。

**描述与推断意图的处理**：当问题明确否定推断检验（如“本示例不做推断检验”或“仅描述”）时，helper 不执行假设检验，也不输出 p 值或置信区间（除非另行明确要求区间）；当问题明确要求 Welch 检验、配对检验、多组比较、相关或回归时，helper 执行对应推断分支并输出检验结果、效应量与区间。否定与肯定语义按子句解析，避免把“不要只给描述统计，请做检验”等肯定请求误判为描述。

**单样本 t 检验的适用边界**：仅当问题明确请求单样本 t 检验、且输入为单数值结局、没有分组/配对设计时，helper 才进入 `one_sample_ttest` 分支，输出 n、均值、标准差、标准误、df、t、按预设备择方向计算的 p 值与均值置信范围（默认双侧、95%，可独立指定单侧置信上限或下限，无界端记为 null，方向不明或参照冲突时保留描述统计并标记 partial）（同时尊重显式“不要 p 值/不要区间”的子句式请求）。零假设均值 μ0 从题面按完整字面量解析，支持整数、小数、前导小数点（`.5` 与 `0.5` 等价）、正负号与科学计数法（如 `1.5e1`、`150e-1`、`1.5e-1`），并在 `result.json` 记录 `null_mean`、`null_mean_source` 与证据片段；题面未给出参照均值时显式采用 `μ0=0`（`null_mean_source="default_zero"`）并在 `uncertainty` 说明，不把默认值伪装成题面已知。字面量畸形或溢出（如 `15 %`、`15%`、`abc`、`1,500`、`15/2`、`1.2.3`、`1.5e+`、`1e999`）时失败闭环：`status="partial"`、`null_mean=null`、`null_mean_source="unresolved"`，t/df/se、p 值与区间均为 `null`、`test_performed=false`，保留描述统计并在报告中说明“无法解析/不适用”，不截断字面量、不回退默认零值；有效样本不足 2 或样本方差为零时同样置 `partial`，不伪造 t/p 值/区间。显式 `outcome_column` 仍优先于题面提及的数值列，并在 `column_selection` 记录来源。

### 适用条件与不适用情形

适用：题目明确要求描述统计、推断统计、效应量、置信区间、结果解释、清洗账本或数据库字段核对，并且案例提供实际输入数据、输出契约和证据范围。helper 当前覆盖单样本 t 检验（含参照均值解析与失败闭环）、配对二分类、配对数值、两独立组数值/描述、多组数值、2×2 Fisher、显式秩检验主路由（Mann-Whitney U / Kruskal-Wallis / Wilcoxon signed-rank，含并列值、零差值与匹配秩效应量）、请求置信水平（默认 0.95，支持题面/case 的 90%/99% 等水平及冲突失败闭环）、长表两组×二分类结局（重建 2×2 后做 Fisher 精确检验、条件 MLE 比值比区间与 Newcombe 风险差区间）、相关/回归、相关矩阵、分类、回归和描述统计分支，支持 CSV/TSV/TXT/JSON/Excel 与只读 SQLite；对单位、配对键、分组设计或字段语义不明的情况，Skill 要求显式说明并采取可复核的条件分析或请求澄清。

不适用：实验方案设计、样本量估算和论文写作不在本题范围；Skill 不会替代研究者判断因果机制。它也不承诺支持未提供运行的任意统计软件接口；helper 未覆盖的设计或契约字段应返回 `partial`/`failed` 或由调用 Agent 基于实际数据扩展和修正，不得编造数值。单样本分支不臆造题面未给出的参照均值：未明示时仅显式采用 0 并标注 `default_zero`，字面量无法解析时按上述失败闭环返回 `partial`。本提交包含确定性 helper `scripts/analyze.py`，但不含预计算答案、固定案例输出或正式评分结果；根目录 `GITHUB_URL.txt` 指向公开仓库目录 `https://github.com/xiaoyeqiannian/product-period-5-data-analysis-skills/tree/main/challenge-c0e1e220/skill`（第二行为相对路径 `SKILL.md`），该目录以未登录可访问的方式逐字节镜像本提交包的全部文本作品文件，发布后经匿名请求逐文件核对 SHA-256。

### 最小调用示例（合成数据，仅为接口示意）

以下输入是合成的两组小样本，**不是任何固定案例，也不是正式评分结果**；示例只说明实际调用与输出形状，用来避免把示意数字误认为正式答案。

示意输入 `/input/case.json`：

```json
{
  "case_id": "example-descriptive-001",
  "question": "描述两组 response 的样本量、均值和 A-B 均差；本示例不做推断检验。",
  "data_path": "data.csv",
  "group_column": "arm",
  "outcome_column": "response"
}
```

示意输入 `/input/data.csv`：

```csv
source_id,arm,response
s1,A,1
s2,A,2
s3,A,3
s4,B,4
s5,B,5
s6,B,6
```

在 Skill 根目录执行 `python3 -B scripts/analyze.py /input /app/output` 后，helper 读取实际文件、建立清洗账本，并按显式列提示解析 `arm` 与 `response`。本次对上述合成输入的本地干净回放实际输出如下（`result.json` 节选，省略部分顶层字段）：

```json
{
  "case_id": "example-descriptive-001",
  "status": "complete",
  "analysis_mode": "two_group_descriptive",
  "question": "描述两组 response 的样本量、均值和 A-B 均差；本示例不做推断检验。",
  "column_selection": {
    "group": {"requested": "arm", "resolved": "arm", "source": "explicit", "candidates": ["arm"]},
    "outcome": {"requested": "response", "resolved": "response", "source": "explicit", "candidates": ["response"]}
  },
  "results": [{
    "estimand": "response: A 减 B 的均值差",
    "method": "Descriptive group means and raw mean difference (no hypothesis test requested)",
    "alternative": "not applicable",
    "n": [3, 3],
    "group_n": {"A": 3, "B": 3},
    "estimate": -3.0,
    "effect_size": {"raw_mean_difference": -3.0},
    "confidence_interval": null,
    "p_value": null,
    "test_performed": false,
    "adjustment": "none; descriptive only; no separate hypothesis test",
    "hypothesis_test": "none; descriptive only, no separate test",
    "direction": "A < B",
    "interpretation": "A n=3，均值 2，标准差 1；B n=3，均值 5，标准差 1。A 减 B 的均值差为 -3；题面只要求描述统计和均值差，未进行抽样推断或假设检验，因此 p 值为 null（不适用）。"
  }],
  "figures": [],
  "uncertainty": [
    "当前只做描述统计与均值差，没有抽样推断、p 值或置信区间。",
    "组间差异的来源、时间/批次/选择偏倚未知，不能据此推断因果或总体差异。"
  ],
  "errors": []
}
```

本次运行实际写出 `result.json`、`report.md`、`cleaning_ledger.json`、`analysis_data.csv`、`analysis_code.py` 共 5 个文件。若同一输入把问题改为“请做 Welch 检验并报告 p 值与 95% 置信区间。”，helper 会进入 `two_group_numeric` 分支，实际输出：

```json
{
  "case_id": "example-descriptive-001",
  "status": "complete",
  "analysis_mode": "two_group_numeric",
  "results": [{
    "estimand": "response: A 减 B 的均差",
    "method": "Welch two-sample t-test (two-sided)",
    "alternative": "two-sided",
    "n": [3, 3],
    "estimate": -3.0,
    "effect_size": {"raw_mean_difference": -3.0, "hedges_g": -2.4000000000000004},
    "se": 0.816496580927726,
    "df": 4.0,
    "t": -3.6742346141747673,
    "p_value": 0.021311641128756727,
    "confidence_interval": [-5.266957935527524, -0.7330420644724769],
    "confidence_level": 0.95,
    "contains_zero": false,
    "adjustment": "none; one contrast",
    "direction": "A < B",
    "alpha": 0.05, "reject_null": true, "alpha_source": "默认",
    "interpretation": "A 减 B 的均差 -3，标准误 0.81649658，Welch df = 4。双侧 p = 0.02131164，按默认 α=0.05，均差显著，拒绝两组总体均值相等的原假设，B 的样本均值高于 A。95% 均差区间 [-5.2669579, -0.73304206]，不包含零。"
  }],
  "figures": ["group_comparison.svg"],
  "errors": []
}
```

该运行写出 `result.json`、`report.md`、`cleaning_ledger.json`、`analysis_data.csv`、`analysis_code.py` 与 `group_comparison.svg` 共 6 个文件。实际运行固定案例时，`results` 会按观察到的设计和问题补充推断检验、效应量、区间、假设诊断、图表和全部 `output_contract` 字段；如果案例信息不足，则返回 `partial`/`failed` 或明确标注的条件分析，而不是套用示例数字。

### 公开仓库与链接

根目录 `GITHUB_URL.txt` 第一行给出公开仓库目录 `https://github.com/xiaoyeqiannian/product-period-5-data-analysis-skills/tree/main/challenge-c0e1e220/skill`，第二行 `SKILL.md` 指向上级目录中的作品入口。该目录逐字节镜像本提交包中的 `SKILL.md`、`SUBMISSION.md`、`GITHUB_URL.txt`、`scripts/analyze.py` 与 `scripts/selftest.py`；无需登录 GitHub 即可打开，评审可直接阅读或下载同一批文本。公开仓库只含作品文本，不含账号凭证、平台提交回执、隐藏测试或预计算正式答案。

## 好效果

### 哪些工作得到改善

本地对照使用相同输入和问题，比较基础 Agent 与加载 Skill 的分析。对照来自本版沿用的分析脚本和 Skill 入口，新增自测和说明未参加该轮评审。两边的核心数值核查均通过。差别主要出现在诊断与复核材料。

| 任务 | 基础 Agent | 加载 Skill 后 |
|---|---|---|
| 三组萼片长度比较 | 已解释实际意义界值，缺少方差诊断 | 补充方差诊断，并量化暂去标记值后组间均差的变化 |
| 葡萄酒指标相关矩阵 | 已检查正定性和逐对区间 | 也通过诊断核查，未观察到该项增益 |
| 混凝土平均强度 | 未讨论均值正态近似条件 | 补充诊断，并区分总体平均强度和单块低于界值的风险 |

两边均能复跑。经整理的交付物中，加载组的三份附件清单均可逐文件核对摘要，基础组未通过该项。这里只比较一次本地配对，包含交付整理工作，无法据此估计跨任务稳定性、节省工时或平台得分。下文的合成示例用于单独复核具体行为。

本提交包与“旧版交付（仅含提示词版 `SKILL.md`，没有确定性脚本与根目录 `SUBMISSION.md`）”的结构与行为对照如下（均为本地可复核对照，不是官方评分，也不冒充本期官方结果）：

| 检查项 | 旧版交付 | 本提交包 |
|---|---|---|
| 根目录文件 | 仅 `SKILL.md` | `SKILL.md` + `SUBMISSION.md` + `GITHUB_URL.txt` + `scripts/analyze.py` + `scripts/selftest.py`（5 个 UTF-8 文本文件） |
| 确定性脚本 | 无 | 有（文件大小和完整 SHA-256 见上文）。`SKILL.md` 要求先运行再核对扩展 |
| 提交说明 | 无 | 好任务 / 好作品 / 好效果三块，另含实际调用、边界与本地对照 |
| 原示例“不做推断检验” | 仅提示词流程，无脚本结果可比 | `complete` / `two_group_descriptive`；`estimate=-3.0`；`p_value=null`；`confidence_interval=null`；`test_performed=false` |
| 显式 Welch 请求 | 仅提示词流程 | `complete` / `two_group_numeric`；Welch 双侧 p=0.021311641128756727；95% CI [-5.266957935527524, -0.7330420644724769]；Hedges' g=-2.4 |
| GitHub 附加项 | 无 | `GITHUB_URL.txt` 指向公开仓库 `challenge-c0e1e220/skill/`，未登录 GitHub 可打开并逐文件核对 SHA-256（提交前匿名核验） |
| 本期官方评分 | 未提交 | 由平台独立评定（本包不预置分数） |

主要可观察变化：

- **确定性证据包**：本包新增 `scripts/analyze.py`，从实际输入生成 `result.json`、`report.md`、`cleaning_ledger.json`、`analysis_data.csv`、`analysis_code.py` 及适用图表，并让 `SKILL.md` 要求先运行 helper、检查 `status`/`analysis_mode`/`errors`/`uncertainty`，再按案例修正或扩展。`result.json` 记录估计对象、方法、样本量、估计值、效应量、置信区间、p 值、校正和解释，不可得数值用 `null` 并说明原因。
- **描述与推断意图区分**：对上一版脚本（未区分否定意图）在同一原示例原句“描述两组 response 的样本量、均值和 A-B 均差；本示例不做推断检验。”上的行为对照：上一版误入 `two_group_numeric`，输出 Welch p=0.021311641128756727 与区间；当前版本返回 `two_group_descriptive`，`estimate=-3.0`、`p_value=null`、`confidence_interval=null`、`test_performed=false`。同一输入改为“请做 Welch 检验并报告 p 值与 95% 置信区间。”时仍保留完整推断结果（p=0.021311641128756727，95% CI [-5.266957935527524, -0.7330420644724769]）；改为“本示例仅描述。”时同样返回描述分支。
- **显式列与失配闭环**：显式 `group_column`/`outcome_column` 经 strip 后大小写不敏感精确匹配并优先于列序启发式；错列、类型不符、归一化重名或水平数不合法时返回 `partial`/`unresolved_columns`/`results: []` 并点名请求列，不静默回退；只有显式提示时才输出 `column_selection` 与报告列选择溯源段，无提示回归不变。
- **单样本 t 检验与参照均值边界**：未指定方向和水平时，显式单样本请求输出 `n/mean/sd/se/df/t/双侧 p/95% 均值区间` 并记录 `null_mean_source`；`.5` 与 `0.5` 统计量一致，科学计数法不再被截断；未明示参照均值显式采用 `μ0=0`（`default_zero`）；`15 %`、`15%`、`abc`、`1,500`、`1.5e+`、`1e999` 等畸形/溢出字面量返回 `partial`、`null_mean_source="unresolved"`、无推断量但保留描述统计；显式 `outcome_column` 优先于题面提及列。
- **显式秩检验主路由**：题面明确请求 Mann-Whitney U / Kruskal-Wallis / Wilcoxon 符号秩时，将其作为主检验并输出秩统计量、双侧 p 值、匹配秩效应量（秩双列相关或 epsilon²）、并列与零差处理说明；同一输入下题面否定检验或仅要求描述时仍走描述分支。
- 单样本及两独立组均差 t 检验单独读取题面 α 或 case.json 的 alpha。显式区间覆盖率优先，未指定时按 1−α 计算区间。两独立组未指定 α 时标明默认 0.05。检验按未舍入的 p 值判断，α 冲突时只保留描述统计。
- **请求置信水平**：统一解析题面与 `case.json` 的置信水平（默认 0.95，支持 90%/99% 等）并贯穿两独立组、配对、单样本、多组描述/推断与列联区间；题面与 case 给出冲突水平时返回 `partial`/`unresolved_confidence_level`，不静默任选。
- **长表两组×二分类结局**：当输入为长表（每行一个观测，分组列 2 水平、结局列二分类）时，从原始行重建 2×2 计数并输出 Fisher 精确检验 p、样本比值比与条件 MLE 区间、风险差与 Newcombe 区间；三组、事件值非法或标签歧义时失败闭环。
- **提交材料完整性**：补齐根目录 `SUBMISSION.md` 的三块必需内容，并保留纯文本、无凭证、无二进制文档、无预置答案或正式输出的约束；不放入未生效链接。

上述结果只证明本地脚本行为和文档一致性，不能据此声称本期总分或 GitHub 公开链接附加分；公开链接核验只证明未登录可访问并能看到本作品。

## 可复核对照说明

### 原始示例与显式 Welch 对照

同一组合成 6 行输入（`arm` 分组 A/B，`response` 取 1–6）的本地干净回放结果：

| 问题 | 实际观察 |
|---|---|
| `描述两组 response 的样本量、均值和 A-B 均差；本示例不做推断检验。` | `status=complete`、`analysis_mode=two_group_descriptive`、`estimate=-3.0`、`p_value=null`、`confidence_interval=null`、`test_performed=false`、`errors=[]`；写出 5 个输出文件（无图） |
| `描述两组 response 的样本量、均值和 A-B 均差；本示例仅描述。` | 同为 `complete` / `two_group_descriptive`、`estimate=-3.0`、`p_value=null`、`confidence_interval=null`、`test_performed=false` |
| `请做 Welch 检验并报告 p 值与 95% 置信区间。` | `status=complete`、`analysis_mode=two_group_numeric`、`estimate=-3.0`、`hedges_g=-2.4`、`t=-3.6742346141747673`、`df=4.0`、`p_value=0.021311641128756727`、`confidence_interval=[-5.266957935527524, -0.7330420644724769]`；另写出 `group_comparison.svg` |

回放输入的 `data.csv` 字节数与 sha256 在三种问题下相同（65 B，sha256 `3d062bca13e9e8173032d76a3e30f7003dc96180b064eaed57f3c20b6185404e`）；每次均在全新空输出目录运行，上述数值来自未舍入实际输出。回执与输出差异由交付者单独回传，不随提交包提交。

### 显式列与回归对照

以下均为本地合成夹具的验证结论（不是固定案例或官方分数）：

| 对照场景 | 输入/操作 | 实际观察 |
|---|---|---|
| 列序与列名变体 | 两分类列 `arm`/`condition`，`group_column=arm`，A=(5,10,12)、B=(1,3,5)，交换两列顺序并测 `"  ARM  "` / `"Arm"` 变体 | 显式提示均按 `arm` 分组得 A−B=+6；无提示负对照按首列得 −6 |
| 显式提示失配 | 错列 `armm`/`yieldd`、类型不符 `yield`/`arm`、归一化重名 `arm`/`Arm` 与 `yield`/`Yield`、单水平组 | 全部 `status=partial`、`analysis_mode=unresolved_columns`、`results=[]`，点名请求列与可用字段，退出码 0，不静默回退 |
| 列选择溯源 | 显式 4 例（两列序 group+outcome、仅 group_column、仅 outcome_column）；无提示 9 个 fixture；4 个 target outcome 提示 fixture | 显式例 `column_selection` 与报告“列选择溯源”逐项一致、统计仍 +6；无提示 9 例 `report.md` 逐字节不变、归一化 result 除脚本摘要外全等；4 个 outcome 提示统计不变 |

### 单样本 t 检验参照例对照（合成数据）

同一组合成 15 行单变量输入（`response` 均值 17、标准差 4.47213595499958）的本地干净回放结果：

| 问题/操作 | 实际观察 |
|---|---|
| 显式单样本 t 检验，μ0=15 | `status=complete`、`analysis_mode=one_sample_ttest`、`null_mean=15.0`、`null_mean_source=question`、`t=1.7320508075688774`、`df=14`、`p_value=0.10522805798352192`、95% CI `[14.523413656753672, 19.47658634324633]` |
| μ0=`.5` 与 μ0=`0.5` | 两者均 `complete`、`null_mean=0.5`、`null_mean_source=question`，统计字段完全相同：`t=14.289419162443238`、`df=14`、`p_value=9.655412053378485e-10`、95% CI `[14.523413656753672, 19.47658634324633]` |
| 未指定参照均值 | `complete`、`null_mean=0.0`、`null_mean_source=default_zero`、`t=14.722431864335459`、`df=14`、`p_value=6.514555939012924e-10`，并在 `uncertainty` 明示默认零值 |
| 畸形/溢出参照：`15 %`、`15%`、`abc`、`1,500`、`1.5e+`、`1e999` | 全部 `status=partial`、`null_mean=null`、`null_mean_source=unresolved`，`t`/`df`/`se`/`p_value`/`confidence_interval` 均为 `null`、`test_performed=false`；保留描述统计 `n=15`、均值 17、标准差 4.47213595499958；报告写“无法解析/不适用”且不显示 p 值或区间行 |
| 显式 `outcome_column=yield`（数据列 `id,score,yield` 或 `id,yield,score`，题面提及 score） | `.5` 与 `0.5` 均选中 `yield`（`column_selection.outcome.source=explicit`）、`null_mean=0.5`，统计完全相同：均值 31.133333333333333、`t=15.467160200717261`、`df=14`、`p_value=3.389647448508579e-10`、95% CI `[26.885496969887093, 35.38116969677957]` |

以上均为本地合成夹具的干净回放结果（每次使用全新空输出目录），不是固定案例输出现场或官方分数。

### 增量方法路由与参数对照（本地合成夹具）

| 场景 | 实际观察（本地合成夹具，不是官方分数） |
|---|---|
| 显式 Mann-Whitney U 请求 | 主检验 `Mann-Whitney U test`，U=16、双侧 p=0.02857142857142857、秩双列相关=1.0、中位差与 Hodges-Lehmann 偏移=4；同输入旧行为进入 Welch，p=0.016491871466285963 |
| 显式 Kruskal-Wallis / Wilcoxon 符号秩请求 | H=7.200000000000003、p=0.02732372244729252、epsilon²=0.8666666666666671；Wilcoxon W=0、p=0.03125、匹配配对秩双列相关=1.0 |
| 请求 99% 置信区间（两组） | `confidence_level=0.99`、95% 默认下为 `[2.9162853048352955, 7.383714695164706]`，99% 下为 `[1.7655967373226744, 8.534403262677326]`；case 与题面水平冲突时 `status=partial`、`analysis_mode=unresolved_confidence_level` |
| 请求 90% 置信区间（单样本） | `confidence_level=0.9`、区间 `[14.966214237967941, 19.03378576203206]`（同数据 95% 为 `[14.523413656753672, 19.47658634324633]`） |
| 长表两组×二分类结局 | 重建 2×2 后 Fisher 双侧 p=0.19047619047619047、样本 OR=15.0、条件 MLE=10.29405687640843、条件精确等尾 95% CI `[0.40161040418165894, 939.7386148436215]`（90% 为 `[0.5818997526525477, 459.7267952999897]`）；三组或事件值非法时失败闭环返回 `partial` |

## 自查与维护

提交前检查：根目录存在 `SKILL.md`、`SUBMISSION.md` 与 `GITHUB_URL.txt`，`scripts/analyze.py` 随包存在，`scripts/selftest.py` 也随包提供，五者均为合法 UTF-8 文本；`SKILL.md` 的 `name`/`description` 前置元数据和流程完整；`SUBMISSION.md` 三块标题完整；不含账号凭证、API Key、预置正式答案或二进制文档；文件数、单文件大小和总大小满足平台限制（当前 5 个文本文件，均小于 500KB，合计小于 2MB）且无符号链接；`GITHUB_URL.txt` 首行为公开仓库目录链接、第二行为相对路径 `SKILL.md`，发布后已用未登录请求逐文件核对摘要。若平台固定案例提供了新的数据字典、契约字段或边界条件，应以运行时 `/input` 与 `task.md` 的实际内容为准，并在 Skill 输出的 `uncertainty`、`errors` 和 `change_log` 中如实记录，而不是改写本说明来掩盖差异。

简单线性回归可用 `predictor_column` 与 `outcome_column` 分别指定一个数值自变量和因变量。多列数据建议同时提供两项。这一接口不执行多元调整。

一元线性回归可通过 predictor_column 和 outcome_column 指定列。对于英文标识符列名，脚本也核对“以 X 为自变量”和“因变量为 Y”等明确表述。若识别出的指定彼此冲突，返回 partial 并暂停估计。复杂句式仍需核对实际选列。

多元线性回归推断请用 `predictor_columns` 列名数组及 `outcome_column`，在问题中明确要求回归、偏斜率检验或区间。脚本也识别“以 X 和 Z 为自变量”等表述。仅适用于独立观测、数值主效应和含截距的全样本模型。按模型列剔除缺失行，报告逐项双侧推断。秩不足、自由度不足或残差近零时暂停估计。分层、交互、稳健标准误和预测任务需另行核对与处理。

当任务类型为 regression 或契约要求 r2，且题面要求斜率或回归系数、没有明确预测指标时，按完整案例拟合，r2 表示样本内拟合优度。同时要求预测误差与系数推断时，脚本优先执行预测，需另行补做推断并分别标明样本范围。

多组比较选用 Welch ANOVA 时，若存在零方差组或无法计算有限统计量，脚本保留分组描述并标记 partial，暂停总体及事后推断。异方差情形下 η² 仅作描述。

多组均差默认按绝对差解释唯一、同单位的正界值。有方向的最低要求可写为“实际意义界值1 cm。该界值针对A减B的有符号均差，要求A组比B组高至少1 cm。”此时按指定组序读取同时区间，下端达到界值表示支持达到要求，上端低于界值表示支持未达到，其余情况不确定。请核对组序、单位与适用范围，其他措辞、单位换算及多项标准须单独复核。

### 两独立组的秩效应

Mann-Whitney U 在无并列且较小组至多 8 人时使用精确分布，其余使用带连续性校正的渐近法。秩双列相关估计首组胜率减负率。按组计算每个观测相对另一组的平均胜负得分，胜、平、负分别计 1、0、−1。两组得分的样本方差各除以本组人数后相加，开方得到近似标准误，用 Welch 自由度构造双侧 t 区间。区间只对应秩双列相关。小样本需谨慎解释，数据完全分离或全相等时不给出虚假的零宽区间。

两独立组明确要求秩和检验，或以随机优势、秩双列相关为目标时，优先核对组序和并列值。未指定检验时，脚本按秩效应目标选择 Mann-Whitney U。其双侧 p 值基于两组分布相同的零假设。若同时要求均差和秩效应，应分别核验并补齐两项分析。

仅描述两独立组均差和秩双列相关时，同时报告两项点估计。少数极端值可使两者方向相反，解读时分别说明平均水平和逐对胜负，不据此推断总体差异。

显式指定 `group_column=batch` 时可按 2–12 水平的分类批次分组。自动选列仍排除批次。批次差异不代表处理效应，推断前需确认观测独立性。

## 一元线性回归的复核

对明确指定方向的一元线性回归，先确认自变量与因变量，再交换输入列序复核。报告中的每单位变化和结构化 estimate 均对应斜率，区间也以斜率为目标。Pearson r 单列。只有两个有效点时可拟合直线，残差自由度为零，请求常规斜率推断时返回 partial。拟合均值变化不能解释为因果效应。

两数值列的单调关联采用 Spearman 平均秩。双侧独立性检验在完整对数不超过 8 时枚举排列，更多时用固定种子的 9999 次随机置换。需要可交换的独立观测。单侧、区间、聚类或多目标问题需另行核验和补算。

两独立组 Welch 或 Student 检验可用 alternative 指定 greater、less 或 two-sided，方向按报告中第一组减第二组定义。可写“按甲减乙”指定报告顺序。单侧问题须另写组名与高低关系或指定检验尾，减法本身不指定尾。均差区间仍为双侧，若需单侧置信限，请另行计算。

SQLite 同键读数冲突时，按首末条取舍只支持可识别的简单 SELECT * FROM 表 ORDER BY 列 查询，按导出的文本检查键内排序组合是否唯一。复杂查询或顺序未核实时保留冲突并暂停推断。

多组均值比较中，若指定末列全体 IQR 筛查且该列为结局，受影响的组对另列暂去标记值后的样本量和均差变化，仅作描述。

简单回归可按“当 X=a 和 X=b 时”逐点报告同一类型的区间。请重复写明预测列名。各点区间为逐点覆盖，若不同点要求不同区间类型或水平，请拆开分析。

只要求 Pearson 系数时，按所问范围报告样本 r，不附加回归或显著性检验。总体或各组内的 Pearson 相关系数及双侧 p 值可与两组 Welch 检验分句提出。存在额外数值列时，请在相关问题中明确写出两个列名。各组分别使用两列均有效的行，均差使用分组和结局有效的行。请分别核对样本量。相关区间、多重校正和组间相关系数差异检验需单独处理。

两独立组 Welch 均值比较中，未指定单一 outcome_column 时，支持用“和”“与”“、”或 and 连接的明确数值结局列表。逐列使用有效观测，分别报告原始 p 值和逐项区间。请核对结局清单。需要控制多重性时，另按预设比较族补算。
