#!/usr/bin/env python3
"""Deterministic, auditable statistical analysis helper for this Skill.

Usage:
    python3 -B scripts/analyze.py [INPUT_DIR] [OUTPUT_DIR]

Defaults: INPUT_DIR=/input, OUTPUT_DIR=/app/output.  The output directory must
be empty so stale artifacts cannot silently enter result.json.  The helper
uses only the Python standard library, NumPy, SciPy and the optional scientific
Python packages already listed by the runtime.  It reads the injected
/input/case.json and the actual data file; it never contains case answers.

The script writes the evidence package (cleaning ledger, analysis data, report,
figures, copied analysis code and contract-complete result.json).  If a case
uses a design outside the implemented branches, it writes a clearly marked
partial result instead of inventing numbers; the calling agent must then extend
the analysis and preserve this provenance.
"""
import os

# Keep numpy/scipy deterministic and independent of the host cwd.
for _name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
              "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_name, "1")

import argparse
import csv
import hashlib
import json
import itertools
import math
import platform
import re
from html import escape
import shutil
import sqlite3
import sys
import tempfile
from collections import Counter, OrderedDict
from importlib import metadata
from pathlib import Path

import numpy as np
import scipy
from scipy import stats
from scipy.special import ncfdtr
from scipy.stats import binomtest, fisher_exact

MISSING_MARKERS = {"", "na", "n/a", "nan", "null", "none", "missing", "?"}
BINARY_TEXT = {"yes": 1.0, "no": 0.0, "true": 1.0, "false": 0.0,
               "y": 1.0, "n": 0.0, "阳性": 1.0, "阴性": 0.0,
               "是": 1.0, "否": 0.0, "发生": 1.0, "未发生": 0.0,
               "有": 1.0, "无": 0.0}
ID_NAMES = {"id", "source_id", "subject_id", "participant_id", "patient_id",
            "sample_id", "row_id", "index", "编号", "序号"}
GROUP_NAMES = {"group", "arm", "treatment", "condition", "class", "species",
               "category", "sex", "gender", "site", "center", "cohort",
               "组别", "分组", "处理", "类别"}


def sha256_file(path):
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def json_ready(value):
    if isinstance(value, dict):
        return {str(k): json_ready(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_ready(v) for v in value]
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating,)):
        value = float(value)
    if isinstance(value, float):
        return value if math.isfinite(value) else None
    if isinstance(value, (np.bool_,)):
        return bool(value)
    if isinstance(value, Path):
        return value.as_posix()
    return value


def save_json(path, obj):
    path.write_text(
        json.dumps(json_ready(obj), ensure_ascii=False, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )


def strict_json(text, label):
    def no_duplicates(pairs):
        seen = set()
        for key, _ in pairs:
            if key in seen:
                raise ValueError(f"duplicate JSON key in {label}: {key}")
            seen.add(key)
        return dict(pairs)

    def no_constants(token):
        raise ValueError(f"invalid JSON constant in {label}: {token}")

    return json.loads(text, object_pairs_hook=no_duplicates, parse_constant=no_constants)


def is_missing(value):
    if value is None:
        return True
    if isinstance(value, float) and not math.isfinite(value):
        return True
    return str(value).strip().lower() in MISSING_MARKERS


def parse_float(value):
    if is_missing(value):
        return None
    text = str(value).strip()
    try:
        number = float(text)
    except (TypeError, ValueError):
        return None
    return number if math.isfinite(number) else None


def parse_binary(value):
    if is_missing(value):
        return None
    text = str(value).strip().lower()
    if text in BINARY_TEXT:
        return BINARY_TEXT[text]
    number = parse_float(value)
    if number in (0.0, 1.0):
        return number
    return None


def interval_digits(lo, hi):
    return 17 if lo != hi and fmt(lo) == fmt(hi) else 8


def fmt(value, digits=8):
    if value is None:
        return "NA"
    if isinstance(value, bool):
        return "是" if value else "否"
    if isinstance(value, (int, np.integer)):
        return str(int(value))
    if isinstance(value, float):
        if not math.isfinite(value):
            return "NA"
        return f"{value:.{digits}g}"
    return str(value)


def describe_numeric(values, missing=0):
    x = np.asarray([v for v in values if v is not None], dtype=float)
    out = {
        "n": int(len(x)),
        "missing": int(missing),
        "mean": None,
        "sd": None,
        "median": None,
        "q1": None,
        "q3": None,
        "iqr": None,
        "min": None,
        "max": None,
    }
    if not len(x):
        return out
    q1, median, q3 = np.percentile(x, [25, 50, 75])
    out.update(
        mean=float(x.mean()),
        sd=float(x.std(ddof=1)) if len(x) >= 2 else None,
        median=float(median),
        q1=float(q1),
        q3=float(q3),
        iqr=float(q3 - q1),
        min=float(x.min()),
        max=float(x.max()),
    )
    return out


def describe_category(values, missing=0):
    counts = Counter(str(v) for v in values if v is not None)
    return {"n": int(sum(counts.values())), "missing": int(missing),
            "counts": dict(sorted(counts.items()))}


def fmt_p(p):
    if p is None:
        return "NA"
    if not math.isfinite(p):
        return "NA"
    if p == 0:
        return "计算返回零（受数值精度限制，不能据此断言概率为零）"
    if p < 1e-4:
        return f"{p:.6g}"
    return f"{p:.8f}"


def format_table(rows, headers):
    if not rows:
        return "(none)"
    text_rows = [[str(c) for c in row] for row in rows]
    widths = [len(str(h)) for h in headers]
    for row in text_rows:
        for i, cell in enumerate(row):
            widths[i] = max(widths[i], len(cell))
    lines = [" | ".join(str(h).ljust(widths[i]) for i, h in enumerate(headers)),
             "-+-".join("-" * w for w in widths)]
    for row in text_rows:
        lines.append(" | ".join(cell.ljust(widths[i]) for i, cell in enumerate(row)))
    return "\n".join(lines)


def runtime_versions():
    versions = {
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "sqlite": sqlite3.sqlite_version,
    }
    for name in ("pandas", "matplotlib", "sklearn", "statsmodels", "xlrd"):
        try:
            versions[name] = metadata.version(name)
        except metadata.PackageNotFoundError:
            versions[name] = "unavailable"
    return versions


def read_text_optional(path, limit=200000):
    try:
        return path.read_text(encoding="utf-8", errors="replace")[:limit]
    except OSError:
        return ""


def resolve_data(input_dir, case):
    extensions = (".csv", ".tsv", ".txt", ".sqlite", ".sqlite3", ".db",
                  ".xlsx", ".xls", ".json")
    specs = []
    for key in ("data_path", "data_file"):
        value = case.get(key)
        if isinstance(value, list):
            specs.extend(str(v) for v in value if v)
        elif value:
            specs.append(str(value))
    for item in (case.get("materials") or []):
        if isinstance(item, str):
            specs.append(item)
    for spec in specs:
        raw = Path(spec)
        if raw.suffix.lower() not in extensions:
            continue
        candidates = []
        if raw.is_absolute():
            if raw.exists():
                candidates.append(raw)
            if spec.startswith("/input/"):
                candidates.append(input_dir / spec[len("/input/"):])
            candidates.append(input_dir / raw.name)
        else:
            candidates.append(input_dir / raw)
            if raw.name != spec:
                candidates.append(input_dir / raw.name)
        for candidate in candidates:
            if candidate.is_file():
                return candidate, spec
        for candidate in sorted(input_dir.rglob(raw.name)):
            if candidate.is_file():
                return candidate, spec
    for path in sorted(input_dir.rglob("*")):
        if path.is_file() and path.name.lower() != "case.json" and path.suffix.lower() in extensions:
            rel = path.relative_to(input_dir).as_posix()
            return path, rel
    raise FileNotFoundError("no data file matched case.json data_path/materials")


def load_table(path, case):
    suffix = path.suffix.lower()
    meta = {"path": path.name, "suffix": suffix}
    if suffix in (".sqlite", ".sqlite3", ".db"):
        con = sqlite3.connect(path.as_uri() + "?mode=ro", uri=True)
        try:
            tables = [r[0] for r in con.execute(
                "SELECT name FROM sqlite_master WHERE type IN ('table','view') "
                "AND name NOT LIKE 'sqlite_%' ORDER BY name").fetchall()]
            table = case.get("table") or case.get("table_name")
            if not table or table not in tables:
                table = tables[0] if tables else None
            if not table:
                raise ValueError("SQLite input has no readable table")
            safe_table = '"' + str(table).replace('"', '""') + '"'
            query = case.get("sql") or case.get("query")
            if query:
                stripped = str(query).strip().lower()
                if not (stripped.startswith("select") or stripped.startswith("with")):
                    raise ValueError("only read-only SELECT/WITH SQL is allowed")
                sql = str(query)
            else:
                sql = f"SELECT * FROM {safe_table}"
            cur = con.execute(sql)
            fields = [d[0] for d in cur.description]
            raw = cur.fetchall()
            schema = con.execute(f"PRAGMA table_info({safe_table})").fetchall()
            meta.update(dialect="sqlite", table=table, tables=tables,
                        query=sql, schema=schema, query_row_count=len(raw))
        finally:
            con.close()
        rows = [{f: ("" if v is None else str(v)) for f, v in zip(fields, row)}
                for row in raw]
        return rows, fields, meta
    if suffix in (".xlsx", ".xls"):
        import pandas as pd
        frame = pd.read_excel(path)
        fields = [str(c) for c in frame.columns]
        rows = []
        for rec in frame.to_dict("records"):
            rows.append({str(k): ("" if (isinstance(v, float) and math.isnan(v)) or v is None else str(v))
                         for k, v in rec.items()})
        meta.update(dialect="excel", rows=len(rows))
        return rows, fields, meta
    if suffix == ".json":
        obj = strict_json(path.read_text(encoding="utf-8-sig"), path.name)
        if isinstance(obj, dict):
            for key in ("data", "records", "rows"):
                if isinstance(obj.get(key), list):
                    obj = obj[key]
                    break
        if not isinstance(obj, list) or not obj or not isinstance(obj[0], dict):
            raise ValueError("JSON data must be a non-empty list of objects")
        fields = list(obj[0].keys())
        rows = [{f: ("" if r.get(f) is None else str(r.get(f))) for f in fields} for r in obj]
        meta.update(dialect="json", rows=len(rows))
        return rows, fields, meta
    delimiter = "\t" if suffix == ".tsv" else ","
    if suffix == ".txt":
        with path.open(encoding="utf-8-sig", newline="") as handle:
            sample = handle.read(4096)
        if "\t" in sample:
            delimiter = "\t"
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter=delimiter)
        if not reader.fieldnames:
            raise ValueError("CSV/TSV has no header row")
        fields = [str(f) for f in reader.fieldnames]
        rows = []
        for rec in reader:
            rows.append({f: ("" if rec.get(f) is None else str(rec.get(f))) for f in fields})
    meta.update(dialect="delimited", rows=len(rows), delimiter=delimiter)
    return rows, fields, meta


def build_manifest(input_dir, data_path, data_spec, raw_rows, fields, case):
    try:
        data_rel = data_path.resolve().relative_to(input_dir.resolve()).as_posix()
    except ValueError:
        data_rel = data_path.name
    entries = []
    for path in sorted(input_dir.rglob("*")):
        if not path.is_file() or path.is_symlink():
            continue
        rel = path.relative_to(input_dir).as_posix()
        entry = {
            "path": data_spec if rel == data_rel else rel,
            "sha256": sha256_file(path),
            "bytes": path.stat().st_size,
        }
        if rel == data_rel:
            entry["rows"] = len(raw_rows)
            entry["headers"] = list(fields)
            entry["preview"] = raw_rows[:3]
        elif rel == "case.json":
            entry["rows"] = 1
            entry["headers"] = list(case.keys())
        entries.append(entry)
    return entries


def infer_types(fields, raw_rows, case):
    types = {}
    for field in fields:
        vals = [r.get(field) for r in raw_rows if not is_missing(r.get(field))]
        nonmissing = len(vals)
        lower = field.lower().strip()
        if lower in ID_NAMES:
            types[field] = "string"
            continue
        parsed = [parse_float(v) for v in vals]
        numeric_ok = nonmissing > 0 and all(v is not None for v in parsed)
        binary_ok = nonmissing > 0 and all(parse_binary(v) is not None for v in vals)
        uniques = {str(v).strip() for v in vals}
        group_like = any(token in lower for token in GROUP_NAMES) or lower in GROUP_NAMES
        if binary_ok and (len(uniques) <= 2):
            types[field] = "binary"
        elif numeric_ok and group_like and len(uniques) <= 12:
            types[field] = "categorical"
        elif numeric_ok:
            types[field] = "numeric"
        elif len(uniques) <= 30:
            types[field] = "categorical"
        else:
            types[field] = "string"
    return types


class RecordConflict(ValueError):
    pass


def sqlite_order_fields(sql, fields):
    # Only accept a direct table scan with a final list of named sort columns.
    name = r'(?:[A-Za-z_]\w*|"[^"]+")'
    item = rf'{name}(?:\s+(?:ASC|DESC))?'
    match = re.fullmatch(
        rf'\s*SELECT\s+\*\s+FROM\s+{name}\s+ORDER\s+BY\s+'
        rf'({item}(?:\s*,\s*{item})*)\s*;?\s*', sql, re.I)
    if not match:
        return []
    keys = [m.group(1).strip('"') for m in re.finditer(
        rf'({name})(?:\s+(?:ASC|DESC))?', match[1], re.I)]
    return keys if all(k in fields for k in keys) else []


def clean_rows(raw_rows, fields, types, case, question_text, loader=None):
    rows_input = len(raw_rows)
    missing = {f: sum(1 for r in raw_rows if is_missing(r.get(f))) for f in fields}
    invalid = {}
    for f in fields:
        if types[f] in ("numeric", "binary"):
            parser = parse_binary if types[f] == "binary" else parse_float
            invalid[f] = sum(1 for r in raw_rows
                             if not is_missing(r.get(f)) and parser(r.get(f)) is None)
        else:
            invalid[f] = 0

    source_key = None
    for key in ("source_id", "subject_id", "participant_id", "patient_id", "sample_id"):
        if key in fields:
            source_key = key
            break
    # A declared record key overrides conventional names. Bare id may be a repeated subject.
    declared = [f for f in fields if re.search(
        r"(?<![A-Za-z0-9_])" + re.escape(f) + r"\s*(?:是|为)\s*(?:文本)?唯一记录键", question_text, re.I)]
    # A repeated measurement is not necessarily a duplicate import.
    technical = re.search(r"技术重复|technical replicates?", question_text, re.I)
    protected = technical or re.search(r"重复测量|repeated measures?", question_text, re.I)
    once = set()
    for clause in re.split(r"[，,。；;！!\n]|(?<=[?？])", question_text):
        match = re.fullmatch(
            r"\s*(?:请|先)?(?:按(?:照)?|每个|每一|同一|相同)\s*[\x60“]?([a-zA-Z_][a-zA-Z_0-9]*)[\x60”]?\s*"
            r"(?:去重|(?:去掉|删除|去除|移除)重复导入|(?:重复导入时?\s*)?(?:只|仅)(?:算|计|计入|统计)一次)\s*",
            clause, re.I)
        if match:
            key = match[1]
            hits = [f for f in fields if f.casefold() == key.casefold()]
            if len(hits) != 1:
                raise RecordConflict(f"无法唯一定位指定记录键 {key}，请核对列名。")
            once.add(hits[0])
    if once:
        declared = list(set(declared) | once)
        if len(declared) != 1:
            raise RecordConflict("请确认唯一记录键及重复测量的汇总方式，再按独立单位分析。")
    if len(declared) == 1:
        source_key = declared[0]
    duplicates = {"key": None, "found": 0, "removed": 0, "retained": 0, "rule": ""}
    clean = list(raw_rows)
    retention_text = question_text
    # Require an affirmative clause. Quoted examples and alternatives are not orders.
    choices = set()
    for sentence in re.split(r"[。！!；;\n]|(?<=[？?])", question_text):
        if "重复导入" not in sentence:
            continue
        if re.search(r"待核实|待确认|待定|未(?:决定|确定|确认|定)|是否[，, ]*重复导入|(?:还是|或(?:者)?)\s*(?:保留|首条|末条)", sentence):
            continue
        for s in re.findall(
                r"(?:^|[，,])\s*(?:请|对|若|如|对于)?重复导入(?:时)?[，,、 \t]*"
                r"(?:请|仅|只)?保留\s*(首条|第一条|末条|最后一条)(?:记录)?\s*(?=$|[，,])",
                sentence):
            choices.add(0 if s in ("首条", "第一条") else -1)
    choice = next(iter(choices)) if len(declared) == len(choices) == 1 else None
    if source_key and (choices or once):
        # A restriction on matching values does not veto source-key deduplication.
        retention_text = re.sub(
            r"(?:不(?:要|得|应|需|做)?|禁止|勿)\s*按(?:值|数值)\s*去重", "", question_text)
    preserve_rows = re.search(
        r"(?:不(?:要|得|应|需|做)?|禁止|勿)\s*(?:按(?:值|数值|全行)\s*)?(?:去重|删除重复|删(?:除)?行)|"
        r"(?:仅|只)(?:检查|核查|判断)是否(?:需要|应当)?去重|重复(?:行|记录)(?:也)?全部保留|"
        r"各行都是独立|\b(?:do not|never)\s+(?:deduplicat\w*|(?:remove|drop) duplicates?)\b|"
        r"\b(?:keep|retain) (?:all )?duplicates?\b", retention_text, re.I)
    preserve_rows = preserve_rows or protected or re.search(
        r"(?:不(?:要|得|应|需)?|禁止|勿)\s*按(?:照)?\s*[\w]+\s*(?:去重|去掉重复导入|删除重复导入)|"
        r"(?:不要|不得|不应|不能)\s*(?:只|仅)(?:算|计|统计)一次|"
        r"(?:是否|要不要|能否)按\s*\w+\s*去重|去重\s*[?？]", retention_text)
    if source_key and not preserve_rows:
        ignore = {c for c in fields if c == source_key or c.lower() in (
            "batch", "import_batch", "import_id", "version", "file", "filename",
            "row_number", "row_id")}
        groups = OrderedDict()
        for index, row in enumerate(raw_rows):
            identity = row.get(source_key)
            # Missing identities cannot establish repeated import.
            key = ("unidentified", index) if is_missing(identity) else str(identity)
            groups.setdefault(key, []).append(row)
        kept = []
        removed = 0
        conflicts = []
        retained = 0
        order_blocked = False
        if choice is not None and loader and loader.get("dialect") == "sqlite":
            keys = sqlite_order_fields(loader["query"], fields)
            for group in groups.values():
                if len(group) < 2:
                    continue
                # Reject ambiguous ties, including common case-insensitive collations.
                order = {tuple(r[k].rstrip().casefold() for k in keys) for r in group}
                if len(order) != len(group):
                    choice = None
                    order_blocked = True
                    break
        for key, group in groups.items():
            if len(group) == 1:
                kept.append(group[0])
                continue
            sigs = {tuple(str(r.get(c, "")) for c in fields if c not in ignore)
                    for r in group}
            if len(sigs) > 1:
                conflicts.append(key)
            if len(sigs) == 1 or choice is not None:
                kept.append(group[choice or 0])
                removed += len(group) - 1
            else:
                kept.extend(group)
                retained += len(group) - 1
        duplicates = {
            "key": source_key, "found": removed + retained, "removed": removed, "retained": retained,
            "conflicting_keys": conflicts,
            "rule": "Keep one record per source identity when repeated imports agree on all measured fields; conflicting identities are retained and flagged. Missing keys are retained separately.",
        }
        if len(declared) == 1 and conflicts:
            duplicates["resolution"] = {0: "first", -1: "last", None: "unresolved"}[choice]
            duplicates["rule"] = (f"{source_key} 有 {len(conflicts)} 个键的读数冲突。" +
                {0: "按输入顺序保留首条。", -1: "按输入顺序保留末条。",
                 None: "保留冲突行，待确认取舍规则后再推断。"}[choice] + "空键逐行保留。")
            if order_blocked:
                duplicates["rule"] += "SQLite 查询未核实键内唯一顺序，请提供能在同键内唯一排序的查询，例如 SELECT * FROM 表 ORDER BY 导入时间, 导入序号。"
        clean = kept
        if once and any(is_missing(r.get(source_key)) for r in raw_rows):
            duplicates["resolution"] = "unresolved"
            duplicates["rule"] += f" {source_key} 存在空键，无法核实独立单位数，暂停推断。"
        if choice == -1 or retained:
            selected = {id(r) for r in kept}
            clean = [r for r in raw_rows if id(r) in selected]
    else:
        signatures = {}
        removed_rows = []
        for idx, row in enumerate(raw_rows):
            sig = tuple(str(row.get(f, "")) for f in fields)
            if sig in signatures:
                removed_rows.append(idx)
            else:
                signatures[sig] = idx
        trigger = re.search(
            r"去重|(?:删除|去除|移除)重复|重复导入.{0,12}保留(?:首|第一)|"
            r"\b(?:deduplicat\w*|(?:remove|drop) duplicates?)\b", question_text, re.I)
        id_present = "id" in {f.lower() for f in fields}
        found = len(removed_rows)
        if found and trigger and not preserve_rows:
            removed_set = set(removed_rows)
            clean = [r for i, r in enumerate(raw_rows) if i not in removed_set]
            duplicates = {
                "key": "id" if id_present else "exact_row",
                "found": found, "removed": found, "retained": 0,
                "rule": "Exact duplicate rows removed; no conflicting values were collapsed.",
            }
        else:
            duplicates = {
                "key": "id" if id_present else "exact_row",
                "found": found, "removed": 0, "retained": found,
                "rule": "Exact matches retained per instruction." if preserve_rows else
                        "Exact matches flagged for review; no explicit removal rule.",
            }

    if technical or (once and preserve_rows):
        duplicates.update(resolution="unresolved",
                          rule="保留所有行，请核实独立观测单位与重复读数的处理规则后再推断。")

    # Outlier flags are recorded, never used to delete rows.
    outlier_by_field = {}
    flagged_rows = set()
    last_only = re.search(
        r"(?:^|[，,。；;\n])\s*(?:仅|只)?按(?:末列|最后一列)[^，,。；;\n]{0,28}?1\.5\s*[×*]?\s*IQR\s*标记异常",
        question_text, re.I)
    fences = {}
    for field in fields:
        if last_only and field != fields[-1]:
            continue
        if types[field] != "numeric":
            outlier_by_field[field] = 0
            continue
        values = [(i, parse_float(r.get(field))) for i, r in enumerate(clean)]
        values = [(i, v) for i, v in values if v is not None]
        if len(values) < 4:
            outlier_by_field[field] = 0
            continue
        x = np.asarray([v for _, v in values], dtype=float)
        q1, q3 = np.percentile(x, [25, 75])
        iqr = q3 - q1
        if iqr == 0 and not last_only:
            outlier_by_field[field] = 0
            continue
        low, high = q1 - 1.5 * iqr, q3 + 1.5 * iqr
        flagged = [(i, v) for i, v in values if v < low or v > high]
        outlier_by_field[field] = len(flagged)
        flagged_rows.update(i for i, _ in flagged)
        if last_only:
            fences[field] = dict(n=len(x), q1=float(q1), q3=float(q3),
                                 lower=float(low), upper=float(high),
                                 cleaned_rows=[i + 1 for i, _ in flagged])

    ledger = {
        "rows_input": rows_input,
        "rows_output": len(clean),
        "duplicates": duplicates,
        "missing": missing,
        "invalid": invalid,
        "unit_conversions": [],
        "types": types,
        "outlier_flags": len(flagged_rows),
        "outlier_flags_by_field": outlier_by_field,
        "rules": [
            "保留原始记录；缺失标记不作为 0 参与计算。",
            "仅依据可核实的观测身份/导入批注去重；无法确认身份时保留重复并标记。",
            "异常值按 1.5×IQR 仅作标记，不自动删除或缩尾。",
            "分类变量不做静默数值化；数值解析失败单独记入 invalid。",
        ],
    }
    if last_only:
        ledger["last_column_screen"] = {"field": fields[-1], "method": "linear",
                                        "fences": fences.get(fields[-1])}
    return clean, ledger


def typed_rows(clean, fields, types):
    rows = []
    for raw in clean:
        row = {}
        for field in fields:
            value = raw.get(field)
            if types[field] == "binary":
                row[field] = parse_binary(value)
            elif types[field] == "numeric":
                row[field] = parse_float(value)
            else:
                row[field] = None if is_missing(value) else str(value).strip()
        rows.append(row)
    return rows


def numeric_columns(fields, types):
    return [f for f in fields if types.get(f) == "numeric"]


def unique_levels(rows, field):
    return sorted({str(r[field]) for r in rows if r.get(field) is not None})


def field_match_score(field, question):
    q = question.lower()
    f = str(field).lower()
    if f and f in q:
        return 1000 + len(f)
    base = re.sub(r"\([^)]*\)", " ", f).strip()
    score = 0
    if base and base in q:
        score += 400 + len(base)
    for token in re.findall(r"[a-z0-9\u4e00-\u9fff]+", base):
        if len(token) >= 3 and token in q:
            score += 20 + min(len(token), 20)
    return score


def normalize_column_hint(value):
    return str(value).strip().casefold()


class ExplicitColumnError(ValueError):
    pass


def _explicit_hint_present(case, key):
    if not isinstance(case, dict) or key not in case:
        return False
    value = case.get(key)
    if value is None:
        return False
    if isinstance(value, str) and not value.strip():
        return False
    return True


def resolve_explicit_column(case, key, fields, types, rows, role):
    """Strictly resolve case.json group_column/outcome_column or raise.

    A present but unusable explicit hint must not silently fall back to the
    heuristic: that would emit a confident estimate for a different variable.
    """
    if not _explicit_hint_present(case, key):
        return None
    raw = case.get(key)
    available = ", ".join(fields)
    if not isinstance(raw, str):
        raise ExplicitColumnError(
            f"显式 {key}={raw!r} 无法解析为可用实际字段：请求值不是字符串；可用字段：{available}")
    norm = normalize_column_hint(raw)
    matches = [f for f in fields if normalize_column_hint(f) == norm]
    if not matches:
        raise ExplicitColumnError(
            f"显式 {key}={raw!r} 无法解析为可用实际字段：未找到同名实际字段；可用字段：{available}")
    if len(matches) > 1:
        raise ExplicitColumnError(
            f"显式 {key}={raw!r} 无法唯一解析：归一化后匹配多个字段 {', '.join(matches)}；可用字段：{available}")
    field = matches[0]
    metadata = ID_NAMES | {"batch", "import_batch", "row_number"}
    if field.lower() in metadata and not (role == "group" and field.lower() == "batch"):
        raise ExplicitColumnError(
            f"显式 {key}={raw!r} 解析到字段 {field!r} 但不可用：字段是标识/批次列；可用字段：{available}")
    if role == "group":
        if types.get(field) not in ("categorical", "binary", "string"):
            raise ExplicitColumnError(
                f"显式 {key}={raw!r} 解析到字段 {field!r} 但不可用：字段类型为 {types.get(field)}，"
                f"不是分类分组列；可用字段：{available}")
        levels = unique_levels(rows, field)
        if not (2 <= len(levels) <= 12):
            raise ExplicitColumnError(
                f"显式 {key}={raw!r} 解析到字段 {field!r} 但不可用：唯一水平数为 {len(levels)}，"
                f"不在 2-12 范围；可用字段：{available}")
    else:
        binary_ok = types.get(field) == "binary"
        coded_two_level = (
            types.get(field) in ("categorical", "string")
            and _explicit_hint_present(case, "event_value")
            and len(unique_levels(rows, field)) == 2)
        if types.get(field) != "numeric" and not binary_ok and not coded_two_level:
            raise ExplicitColumnError(
                f"显式 {key}={raw!r} 解析到字段 {field!r} 但不可用：字段类型为 {types.get(field)}，"
                f"不是数值结果列；可用字段：{available}")
    return field


def explicit_outcome_alias_match(case, numeric):
    """Return (key, field, raw_value) for a lenient legacy outcome alias."""
    if not isinstance(case, dict):
        return None, None, None
    for key in ("response_column", "target_column",
                "dependent_variable", "outcome", "response"):
        value = case.get(key)
        if not isinstance(value, str) or not value.strip():
            continue
        norm = normalize_column_hint(value)
        matches = [f for f in numeric if normalize_column_hint(f) == norm]
        if len(matches) == 1:
            return key, matches[0], value
    return None, None, None


def explicit_outcome_alias(case, numeric):
    """Lenient legacy aliases (response/target/...); canonical key is strict."""
    _, field, _ = explicit_outcome_alias_match(case, numeric)
    return field


def group_instruction(question):
    """Recognize direct grouping instructions, excluding mere field mentions."""
    names = set()
    excluded = set()
    previous = 0
    field = r'[`"]?([a-z_][a-z_0-9]*)[`"]?(?![a-z_0-9])'
    pattern = (
        rf'(?:按|用)\s*{field}(?:\s*(?:而非|而不是)\s*{field})?\s*分组'
        rf'|(?:以|把|将)\s*{field}\s*(?:为|作为|当作)分组(?:变量|依据|字段|列)'
        rf'|分组(?:变量|字段|列|依据)\s*(?:是|为|[:：=])\s*{field}'
        rf'|分组\s*(?:时\s*)?(?:请\s*)?(?:使用|采用|用)\s*{field}'
        rf'|\b(?:use|using)\s+{field}\s+as\s+(?:(?:the|a)\s+)?grouping\s+(?:variable|column|field)\b'
        rf'|\b(?:group\s+by|groups?\s+defined\s+by)\s+{field}'
        rf'|\bby\s+{field}(?=\s*,?\s*not\s+by\b)'
    )
    for match in re.finditer(pattern, question, re.I):
        name = next(value for value in match.groups() if value).casefold()
        if match[2]:
            excluded.add(match[2].casefold())
        alternative = re.match(rf'\s*,?\s*(?:not\s+by|instead\s+of)\s+{field}',
                               question[match.end():], re.I)
        if alternative:
            excluded.add(alternative[1].casefold())
        prefix = question[previous:match.start()].rstrip().lower()
        previous = match.end()
        denied = re.search(
            r"(?:不|不要|不是|不得|不应|不必|无需|不用|禁止|避免|勿|(?<![组类性分])别|而非|"
            r"\b(?:not|never|don't|don’t|avoid|skip|omit|no))$", prefix)
        suffix = question[match.end():match.end()+14].lower()
        (excluded if denied or _INTENT_SUFFIX_NEGATION.search(suffix) else names).add(name)
    if len(names) > 1:
        raise ExplicitColumnError("题面指定多个分组字段，请明确分析范围：" + ", ".join(sorted(names)))
    return next(iter(names), None), excluded


def column_selection_metadata(case, fields, types, rows, question):
    """Record requested/resolved/source/candidates only when explicit hints exist."""
    explicit_group = _explicit_hint_present(case, "group_column")
    explicit_outcome = _explicit_hint_present(case, "outcome_column")
    metadata = ID_NAMES | {"batch", "import_batch", "row_number"}
    numeric = [f for f in fields if types.get(f) == "numeric" and f.lower() not in metadata]
    alias_key, alias_field, alias_value = (None, None, None)
    if not explicit_outcome:
        alias_key, alias_field, alias_value = explicit_outcome_alias_match(case, numeric)
    if not (explicit_group or explicit_outcome or alias_key):
        return None
    groups = []
    for f in fields:
        if f.lower() in metadata:
            continue
        if types.get(f) in ("categorical", "binary", "string"):
            levels = unique_levels(rows, f)
            if 2 <= len(levels) <= 12:
                groups.append((f, levels))
    groups.sort(key=lambda item: (
        -field_match_score(item[0], question),
        not any(token in item[0].lower() for token in GROUP_NAMES),
        -len(item[1]),
    ))
    group_candidates = [f for f, _ in groups]
    heuristic_group = group_candidates[0] if group_candidates else None
    outcome_keywords = ("strength", "response", "outcome", "target", "yield",
                        "score", "quality", "price", "reading", "value")
    outcome_candidates = sorted(numeric, key=lambda f: (
        -field_match_score(f, question),
        -(1 if any(token in f.lower() for token in outcome_keywords) else 0),
    ))
    heuristic_outcome = outcome_candidates[0] if outcome_candidates else None
    group_resolved = None
    if explicit_group:
        group_resolved = resolve_explicit_column(
            case, "group_column", fields, types, rows, "group")
        if group_resolved not in group_candidates:
            group_candidates.insert(0, group_resolved)
    outcome_resolved = None
    if explicit_outcome:
        outcome_resolved = resolve_explicit_column(
            case, "outcome_column", fields, types, rows, "outcome")
    if explicit_outcome:
        outcome_source = "explicit"
        outcome_requested = str(case.get("outcome_column"))
        outcome_final = outcome_resolved
    elif alias_key:
        outcome_source = "explicit_alias"
        outcome_requested = str(alias_value)
        outcome_final = alias_field
    else:
        outcome_source = "heuristic"
        outcome_requested = None
        outcome_final = heuristic_outcome
    if outcome_final is not None:
        if outcome_final in group_candidates:
            group_candidates = [f for f in group_candidates if f != outcome_final]
            if not explicit_group:
                heuristic_group = group_candidates[0] if group_candidates else None
        if outcome_final not in outcome_candidates:
            outcome_candidates = [outcome_final] + outcome_candidates
    return {
        "group": {
            "requested": str(case.get("group_column")) if explicit_group else None,
            "resolved": group_resolved if explicit_group else heuristic_group,
            "source": "explicit" if explicit_group else "heuristic",
            "candidates": group_candidates,
        },
        "outcome": {
            "requested": outcome_requested,
            "resolved": outcome_final,
            "source": outcome_source,
            "candidates": outcome_candidates,
        },
    }


def choose_group_outcome(fields, types, rows, question, case=None):
    metadata = ID_NAMES | {"batch", "import_batch", "row_number"}
    numeric = [f for f in fields if types.get(f) == "numeric" and f.lower() not in metadata]
    groups = []
    for f in fields:
        if f.lower() in metadata:
            continue
        if types.get(f) in ("categorical", "binary", "string"):
            levels = unique_levels(rows, f)
            if 2 <= len(levels) <= 12:
                groups.append((f, levels))
    explicit_group = resolve_explicit_column(case, "group_column", fields, types, rows, "group")
    group_field = None
    if explicit_group is not None:
        group_field = explicit_group
    elif groups:
        groups.sort(key=lambda item: (
            -field_match_score(item[0], question),
            not any(token in item[0].lower() for token in GROUP_NAMES),
            -len(item[1]),
        ))
        group_field = groups[0][0]
    outcome = None
    explicit_outcome = resolve_explicit_column(
        case, "outcome_column", fields, types, rows, "outcome")
    if explicit_outcome is None:
        explicit_outcome = explicit_outcome_alias(case, numeric)
    if numeric:
        target_hint = explicit_outcome
        outcome_keywords = ("strength", "response", "outcome", "target", "yield",
                            "score", "quality", "price", "reading", "value")
        numeric.sort(key=lambda f: (
            -(1000 if f == target_hint else 0),
            -field_match_score(f, question),
            -(1 if any(token in f.lower() for token in outcome_keywords) else 0),
        ))
        outcome = numeric[0]
    return group_field, outcome


def paired_columns(fields, types, question):
    lower = {f.lower(): f for f in fields}
    before = next((lower[k] for k in ("before", "pre", "pretest", "baseline", "t0", "time0") if k in lower), None)
    after = next((lower[k] for k in ("after", "post", "posttest", "followup", "t1", "time1") if k in lower), None)
    if before and after:
        return before, after
    q = question.lower()
    independent_words = ("两组独立", "独立样本", "独立组", "非配对", "不配对", "不成对",
                         "independent samples", "two independent", "unpaired")
    paired_words = ("配对", "paired", "前后", "同一批", "同一对象", "两次", "mcnemar",
                    "signed-rank", "符号秩", "转归")
    if any(w in q for w in paired_words) and not any(w in q for w in independent_words):
        metadata = ID_NAMES | {"batch", "import_batch", "row_number"}
        candidates = [f for f in fields if f.lower() not in metadata
                      and (types.get(f) in ("binary", "numeric"))]
        if len(candidates) >= 2:
            return candidates[0], candidates[1]
    return None, None



# --- Negation-aware inference intent parsing (H1) ---------------------------------
# A question may explicitly forbid a hypothesis test while still asking for a
# descriptive summary or an interval.  Negation is therefore evaluated per
# clause and per feature instead of scanning bare substrings of the question.
_INTENT_CLAUSE_SPLIT = re.compile(
    r"[，,。；;！!？?\n]+|(?:但是|然而|可是|不过|(?<!不)但)")
_INTENT_NEGATION = re.compile(
    r"(?:不要|不得|不应|不必|不需|无需|无须|不用|不做|不进行|不执行|不报告|不报|不输出|不计算|不分析|不提供|不显示|不给出|不给|不要求|不检验|不测试|不重复做"
    r"|没有|没做|没进行|没报告|未做|未进行|未报告|未输出|未计算|未检验|免做|免除|免去|省略|跳过|禁止|避免|勿"
    r"|do\s+not|don't|does\s+not|did\s+not|without|never|not\s+required|not\s+needed|not|no\b|skip|omit|avoid)"
    r"[^，,。；;！!？?\n]{0,16}$")
_INTENT_SUFFIX_NEGATION = re.compile(
    r"^[^，,。；;！!？?\n]{0,2}(?:不报|不计算|不要求|不需要|无需|不必|不加|省略|跳过|not\s+needed|not\s+required|omitted)",
    re.IGNORECASE)
_INTENT_FEATURES = {
    "test": (
        "检验", "检定", "统计检验", "假设检验", "推断检验", "显著性", "显著",
        "事后", "多重比较", "推断统计", "推断分析", "统计量",
        "welch", "anova", "t检验", "t 检验", "t-test", "t test", "f检验", "f 检验",
        "f-test", "f test", "卡方", "chi-square", "chi square", "fisher", "fisher exact",
        "mann-whitney", "wilcoxon", "kruskal", "signed-rank", "符号秩", "秩和",
        "post-hoc", "posthoc", "multiple comparison", "significance", "significant",
        "hypothesis test", "inferential", "inference test",
    ),
    "pvalue": (
        "p 值", "p值", "p-value", "p_value", "pvalue", "p value",
    ),
    "interval": (
        "置信区间", "置信水平", "置信度", "置信", "区间", "confidence interval",
        "interval", "ci", "95% ci", "95%ci",
    ),
    "descriptive_only": (
        "仅描述", "只描述", "只做描述", "只进行描述", "只给描述", "只报告描述",
        "仅做描述", "仅进行描述", "仅给描述", "仅报告描述", "描述统计", "描述性统计",
        "描述即可", "只需描述", "仅需描述", "只要描述", "只提供描述", "仅提供描述",
        "descriptive only", "only descriptive", "only describe", "describe only",
        "descriptive statistics only", "just describe", "merely descriptive",
    ),
}
_INTENT_TOKEN_REGEX = {}


def _intent_occurrences(text, token):
    """Return every token occurrence with clause-scoped negation status."""
    key = token.lower()
    regex = _INTENT_TOKEN_REGEX.get(key)
    if regex is None:
        escaped = re.escape(key)
        if all(ord(ch) < 128 for ch in token):
            pattern = r"(?<![a-z0-9_])" + escaped + r"(?![a-z0-9_])"
        else:
            pattern = escaped
        regex = re.compile(pattern)
        _INTENT_TOKEN_REGEX[key] = regex
    occurrences = []
    for clause in _INTENT_CLAUSE_SPLIT.split(str(text or "").lower()):
        if not clause:
            continue
        for match in regex.finditer(clause):
            prefix = clause[max(0, match.start() - 40):match.start()]
            suffix = clause[match.end():match.end() + 14]
            negated = bool(_INTENT_NEGATION.search(prefix)) or bool(
                _INTENT_SUFFIX_NEGATION.search(suffix))
            occurrences.append({"token": token, "match": match.group(0),
                                "negated": negated, "clause": clause})
    return occurrences


def parse_inference_intent(question):
    """Classify test / p-value / interval / descriptive-only requests.

    Each feature records affirmative and negated occurrences separately, so a
    negated test does not erase an explicitly requested interval (and vice versa).
    """
    affirmative = {name: False for name in _INTENT_FEATURES}
    negated = {name: False for name in _INTENT_FEATURES}
    evidence = {"affirmative": {name: [] for name in _INTENT_FEATURES},
                "negated": {name: [] for name in _INTENT_FEATURES}}
    for name, tokens in _INTENT_FEATURES.items():
        for token in tokens:
            for occurrence in _intent_occurrences(question, token):
                if occurrence["negated"]:
                    negated[name] = True
                    evidence["negated"][name].append(occurrence["token"])
                else:
                    affirmative[name] = True
                    evidence["affirmative"][name].append(occurrence["token"])
    return {
        "question": str(question or ""),
        "affirmative": affirmative,
        "negated": negated,
        "evidence": evidence,
    }


def question_asserts_any(question, tokens):
    """True when at least one token occurrence is not negated in its clause."""
    for token in tokens:
        if any(not occurrence["negated"] for occurrence in _intent_occurrences(question, token)):
            return True
    return False


def route_group_inference(intent):
    """Route group-like branches with feature-scoped negation.

    Returns (route, include_p, include_ci).  Routes are 'inference',
    'descriptive' and 'descriptive_with_ci'.  An affirmative test request wins
    over descriptive phrasing; a negated test request leaves an explicitly
    requested interval intact.
    """
    aff = intent["affirmative"]
    neg = intent["negated"]
    want_test = bool(aff["test"] or aff["pvalue"])
    want_ci = bool(aff["interval"])
    reject_test = bool((neg["test"] or neg["pvalue"]) and not want_test)
    descriptive_only = bool(aff["descriptive_only"])
    if want_test:
        include_p = not (neg["pvalue"] and not aff["pvalue"])
        include_ci = not (neg["interval"] and not want_ci)
        return "inference", include_p, include_ci
    if want_ci:
        if reject_test or descriptive_only:
            return "descriptive_with_ci", False, True
        return "inference", True, True
    if reject_test or descriptive_only:
        return "descriptive", False, False
    return "inference", True, True

def route_binary_contingency(intent):
    """Route paired-binary / Fisher 2x2 branches with feature-scoped intent.

    Returns (route, include_p, include_ci).  Explicit test requests keep the
    full inferential output; interval-only requests keep intervals without a
    p-value; descriptive-only or negated test requests without an interval
    request suppress both p-values and intervals while preserving counts.
    """
    aff = intent["affirmative"]
    neg = intent["negated"]
    want_test = bool(aff["test"] or aff["pvalue"])
    want_ci = bool(aff["interval"])
    reject_test = bool((neg["test"] or neg["pvalue"]) and not want_test)
    descriptive_only = bool(aff["descriptive_only"])
    if want_test:
        include_p = not (neg["pvalue"] and not aff["pvalue"])
        include_ci = not (neg["interval"] and not want_ci)
        return "inference", include_p, include_ci
    if want_ci:
        return "descriptive_with_ci", False, True
    if reject_test or descriptive_only:
        return "descriptive", False, False
    return "inference", True, True


def level_label(level):
    """Render a confidence level as a compact percentage label (0.95 -> 95%)."""
    pct = float(level) * 100.0
    text = f"{pct:.4f}".rstrip("0").rstrip(".")
    return text + "%"


_CONFIDENCE_PERCENT_PATTERNS = (
    re.compile(
        r"(?<![\dA-Za-z_.])([+-]?\d+(?:\.\d+)?)\s*%\s*(?:的\s*)?(?:双侧\s*)?"
        r"(?:[\u4e00-\u9fffA-Za-z0-9\-\s]{0,16}?)?"
        r"(?:置信区间|置信[上下]限|置信水平|置信度|置信范围|confidence\s+interval|confidence\s+level|"
        r"confidence\s+limits?|(?<![a-z])ci(?![a-z])|区间)",
        re.IGNORECASE),
    re.compile(
        r"(?:置信区间|置信[上下]限|置信水平|置信度|置信范围|confidence\s+interval|confidence\s+level|"
        r"(?<![a-z])ci(?![a-z]))\s*(?:为|是|=|:|：|at|of)?\s*[（(]?\s*"
        r"([+-]?\d+(?:\.\d+)?)\s*%",
        re.IGNORECASE),
)
_CONFIDENCE_DECIMAL_PATTERN = re.compile(
    r"(?:置信水平|置信度|confidence\s+level)\s*(?:为|是|=|:|：|at|of)?\s*[（(]?\s*"
    r"([+-]?(?:\d+(?:\.\d+)?|\.\d+))(?![.\d])(?!\s*%)",
    re.IGNORECASE)


def _level_parse_number(raw, is_percent):
    text = str(raw).strip()
    try:
        number = float(text)
    except (TypeError, ValueError):
        return None, {"reason": "malformed", "raw": raw,
                      "message": f"请求的置信水平字面量 {raw!r} 不是数值"}
    if not math.isfinite(number):
        return None, {"reason": "malformed", "raw": raw,
                      "message": f"请求的置信水平字面量 {raw!r} 不是有限数值"}
    if is_percent:
        number = number / 100.0
    return round(number, 12), None


def mean_test_levels(case, question):
    # Test size and interval coverage can be specified independently.
    fields = dict(case or {})
    values = []
    if "alpha" in fields:
        values.append(("case:alpha", fields.pop("alpha")))
    label = r"(?:显著性水平|significance\s+level\b)"
    pattern = (
        rf"(?<![a-z_])(?:α|alpha|{label})\s*(?:[=＝:：]|(?:预先?|事先)?(?:设定|设置|选定|确定|指定|设|定|选|取)?为|是|取|定在|使用|采用|按|of\b|(?=[.\d]))\s*"
        r"([^\s,，。;；、！？)）\u4e00-\u9fff]*(?:\s*[%％])?)"
        rf"|(?<![a-z0-9_./+-])([+-]?(?:\d+(?:\.\d+)?|\.\d+)\s*[%％])\s*(?:的\s*)?(?:{label}|水平(?:下的?|的)结论|水平(?:上|下)?\s*(?:进行|做|作)?\s*(?:单侧|双侧|右侧|左侧)?检验)"
    )
    def collect(match):
        raw = match[1] if match[1] is not None else match[2]
        values.append(("question", raw.removesuffix(".").replace("％", "%")))
        return " "
    remaining = re.sub(pattern, collect, question, flags=re.I)
    # An unmatched numeric declaration must not silently become a CI-only decision.
    unresolved = re.search(
        rf"(?:{label}|(?<![a-z_])(?:α|alpha)(?![a-z_]))[^，。；,;!?！？\d]{{1,12}}"
        r"[.\d]+\s*[%％]?(?![.\d%％])(?!(?:\s*单侧|\s*双侧)?\s*(?:置信|CI\b|confidence))",
        remaining, re.I)
    if unresolved:
        values.append(("unresolved", unresolved.group()))
    info = parse_confidence_level(fields, remaining)
    if info["error"] or not values:
        return info
    evidence = [f"{src}={raw}" for src, raw in values]
    levels = set()
    for _, raw in values:
        token = str(raw).strip()
        percent = token.endswith("%")
        value, err = _level_parse_number(token[:-1] if percent else token, percent)
        if err or not 0 < value < 1:
            reason = "invalid"
            break
        levels.add(value)
    else:
        if len(levels) == 1:
            alpha = levels.pop()
            info.update(alpha=alpha, alpha_evidence=evidence)
            if not info["explicit"]:
                info.update(level=1-alpha, source="1-alpha", evidence=evidence)
            return info
        reason = "conflict"
    error = dict(reason=reason, message="显著性水平无效或冲突，请确认唯一的 α（0<α<1）")
    return dict(error=error, source="unresolved", level=None, alpha_error=True, evidence=evidence,
                thresholds=sorted(levels) if reason == "conflict" else [],
                explicit_ci=info["level"] if info["explicit"] else None)


def parse_confidence_level(case, question):
    """Resolve the requested confidence level from case.json and the question.

    Priority / validation:
      * case.json `confidence_level` (0<level<1) or `alpha` (0<alpha<1 -> 1-alpha)
      * question phrases such as `90% 置信区间` / `99% confidence interval` /
        `置信水平 0.9`
      * default 0.95 when neither specifies a level
    Conflicting levels or invalid range fail closed (level=None, error set).
    """
    entries = []
    errors = []
    evidence = []
    if isinstance(case, dict):
        for key, is_alpha in (("confidence_level", False), ("alpha", True)):
            if key not in case or case.get(key) is None:
                continue
            raw = case.get(key)
            if isinstance(raw, str) and not raw.strip():
                continue
            text = str(raw).strip()
            is_percent = text.endswith("%")
            num_text = text[:-1].strip() if is_percent else text
            parsed, err = _level_parse_number(num_text, is_percent)
            if err is not None:
                err.update({"source": f"case:{key}", "raw": raw,
                            "message": f"case.json {key}={raw!r} 无法解析为置信水平"})
                errors.append(err)
                continue
            if is_alpha:
                if not (0 < parsed < 1):
                    errors.append({"reason": "invalid", "source": f"case:{key}", "raw": raw,
                                   "message": f"case.json alpha={raw!r} 必须在 (0,1) 内"})
                    continue
                level = round(1.0 - parsed, 12)
            else:
                if not (0 < parsed < 1):
                    errors.append({"reason": "invalid", "source": f"case:{key}", "raw": raw,
                                   "message": f"case.json confidence_level={raw!r} 必须在 (0,1) 内"})
                    continue
                level = parsed
            entries.append({"level": level, "source": f"case:{key}", "raw": raw})
            evidence.append(f"case.json {key}={raw!r}")

    question_levels = []
    question_text = str(question or "")
    for pattern in _CONFIDENCE_PERCENT_PATTERNS:
        for match in pattern.finditer(question_text):
            raw = match.group(1)
            parsed, err = _level_parse_number(raw, True)
            if err is not None:
                err.update({"source": "question", "raw": match.group(0).strip()})
                errors.append(err)
                continue
            if not (0 < parsed < 1):
                errors.append({"reason": "invalid", "source": "question",
                               "raw": match.group(0).strip(),
                               "message": f"题面置信水平 {match.group(0).strip()!r} 必须在 (0,100)% 内"})
                continue
            question_levels.append({"level": parsed, "source": "question",
                                    "raw": match.group(0).strip()})
            evidence.append(match.group(0).strip())
    for match in _CONFIDENCE_DECIMAL_PATTERN.finditer(question_text):
        raw = match.group(1)
        parsed, err = _level_parse_number(raw, False)
        if err is not None:
            err.update({"source": "question", "raw": match.group(0).strip()})
            errors.append(err)
            continue
        if not (0 < parsed < 1):
            errors.append({"reason": "invalid", "source": "question",
                           "raw": match.group(0).strip(),
                           "message": f"题面置信水平 {match.group(0).strip()!r} 必须在 (0,1) 内"})
            continue
        question_levels.append({"level": parsed, "source": "question",
                                "raw": match.group(0).strip()})
        evidence.append(match.group(0).strip())

    if errors:
        return {"level": None, "source": "unresolved", "explicit": True,
                "evidence": evidence, "error": errors[0], "errors": errors}
    all_entries = entries + question_levels
    distinct = []
    for entry in all_entries:
        if not any(abs(entry["level"] - existing) < 1e-9 for existing in distinct):
            distinct.append(entry["level"])
    if len(distinct) > 1:
        sources = ", ".join(f"{e['source']}={e['raw']!r}" for e in all_entries)
        error = {"reason": "conflict", "sources": [e["source"] for e in all_entries],
                 "levels": distinct,
                 "message": f"置信水平存在冲突：{sources}"}
        return {"level": None, "source": "unresolved", "explicit": True,
                "evidence": evidence, "error": error, "errors": [error]}
    if not all_entries:
        return {"level": 0.95, "source": "default", "explicit": False,
                "evidence": [], "error": None, "errors": []}
    level = all_entries[0]["level"]
    sources = {e["source"] for e in all_entries}
    if any(s.startswith("case:") for s in sources) and "question" in sources:
        source = "case+question"
    elif "question" in sources:
        source = "question"
    else:
        source = next(e["source"] for e in all_entries if e["source"].startswith("case:"))
    return {"level": level, "source": source, "explicit": True,
            "evidence": evidence, "error": None, "errors": []}


def run_confidence_level_unresolved(rows, fields, types, result, question, level_info):
    """Fail closed when the requested confidence level is invalid or conflicting."""
    numeric = numeric_columns(fields, types)
    result["descriptive"] = {
        "overall": {f: describe_numeric([r[f] for r in rows if r.get(f) is not None],
                                        missing=sum(1 for r in rows if r.get(f) is None))
                    for f in numeric},
        "categorical": {f: describe_category([r[f] for r in rows],
                                             missing=sum(1 for r in rows if r.get(f) is None))
                        for f in fields if types.get(f) in ("categorical", "binary")},
    }
    if level_info.get("alpha_error"):
        message = level_info["error"]["message"]
        result["errors"].append(message)
        result["uncertainty"].append(message)
        result["alpha_error"] = level_info["error"]
        result["alpha_evidence"] = level_info["evidence"]
        result["results"] = [dict(estimand=level_info.get("estimand", "总体均值"), method="未检验", test_performed=False,
                                  p_value=None, confidence_interval=None, estimate=None,
                                  interpretation=message + "。仅保留描述统计。")]
        return "unresolved_alpha"
    error = level_info.get("error") or {}
    message = error.get("message") or "请求的置信水平无法解析"
    res = {
        "estimand": "请求的置信水平",
        "method": "Analysis not computed (invalid or conflicting confidence level)",
        "alternative": "not applicable",
        "n": len(rows),
        "estimate": None,
        "effect_size": None,
        "confidence_interval": None,
        "confidence_level": None,
        "p_value": None,
        "test_performed": False,
        "adjustment": "none; analysis stopped at confidence-level validation",
        "confidence_level_source": "unresolved",
        "confidence_level_unresolved_reason": error.get("reason"),
        "direction": "无法判定",
        "interpretation": (
            f"请求的置信水平无法唯一解析（{message}）；为避免输出错误置信水平的区间，"
            "未计算检验、p 值或区间（不适用），仅保留清洗后的描述统计。"
        ),
    }
    result["results"] = [res]
    result["assumptions"] = [
        {"check": "置信水平解析", "result": f"无法解析或冲突：{message}",
         "evidence": "; ".join(level_info.get("evidence") or []) or "无有效置信水平字面量"},
    ]
    result["uncertainty"].append(
        "题面/case.json 的置信水平非法或相互冲突；脚本已失败闭环为 partial，未输出任何可能误导的区间或 p 值，"
        "需向提问方确认唯一置信水平后再分析。")
    result["errors"].append(f"unresolved confidence level: {message}")
    result["change_log"] = [
        "检测到置信水平非法或冲突，失败闭环为 partial，保留描述统计且不伪造检验结果或区间。"]
    return "unresolved_confidence_level"


def confidence_interval_t(estimate, se, df, level=0.95):
    if se is None or not math.isfinite(se) or df is None or df <= 0:
        return [None, None]
    crit = float(stats.t.ppf(1 - (1 - level) / 2, df))
    return [float(estimate - crit * se), float(estimate + crit * se)]


def mean_ci(x, level=0.95):
    x = np.asarray(x, dtype=float)
    if len(x) < 2 or np.var(x, ddof=1) == 0:
        return [None, None] if len(x) < 2 else [float(x.mean()), float(x.mean())]
    se = float(x.std(ddof=1) / math.sqrt(len(x)))
    return confidence_interval_t(float(x.mean()), se, len(x) - 1, level)


def hedges_g(x, y):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    nx, ny = len(x), len(y)
    if nx < 2 or ny < 2:
        return None
    pooled_var = ((nx - 1) * x.var(ddof=1) + (ny - 1) * y.var(ddof=1)) / (nx + ny - 2)
    if pooled_var <= 0:
        return None
    correction = 1 - 3 / (4 * (nx + ny) - 9)
    return float((x.mean() - y.mean()) / math.sqrt(pooled_var) * correction)


def svg_paired_binary(table, before_label, after_label, path):
    keys = ["00", "01", "10", "11"]
    labels = [f"{k[0]} → {k[1]}" for k in keys]
    max_count = max([1] + [table[k] for k in keys])
    width, row_h = 520, 42
    height = 30 + row_h * len(keys) + 20
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
             f'viewBox="0 0 {width} {height}">',
             '<rect width="100%" height="100%" fill="white"/>',
             f'<text x="10" y="18" font-family="sans-serif" font-size="14">'
             f'Paired transitions ({escape(str(before_label))} → {escape(str(after_label))})</text>']
    for i, (key, label) in enumerate(zip(keys, labels)):
        y = 30 + i * row_h
        bar = 260 * table[key] / max_count
        parts.append(f'<text x="10" y="{y + 22}" font-family="sans-serif" font-size="12">{label}</text>')
        parts.append(f'<rect x="90" y="{y + 6}" width="{bar:.1f}" height="22" fill="#126782"/>')
        parts.append(f'<text x="{98 + bar:.1f}" y="{y + 22}" font-family="sans-serif" font-size="12">{table[key]}</text>')
    parts.append("</svg>")
    path.write_text("\n".join(parts) + "\n", encoding="utf-8")


def measurement_label(outcome, case, question, result):
    # Prefer column-specific metadata. Only consider a standalone unit
    # ending the opening measurement description, never a later margin.
    units = (case or {}).get("units")
    unit = units.get(outcome) if isinstance(units, dict) else None
    source = "case.units"
    if unit is None:
        lead = re.split(r"[，,。；;\n]", question, 1)[0].strip()
        matches = re.findall(r"(?<![\w/])(?:[μµmunckd]?m|[μµmnk]?g|[μµm]?L|ms|s|Pa|kPa|MPa)(?![\w/])", lead)
        aliases = {"length":"长度", "width":"宽度", "height":"高度", "strength":"强度",
                   "pressure":"压力", "mass":"质量", "weight":"重量", "volume":"体积"}
        field = str(outcome).casefold()
        phrase = lead.rsplit(" ", 1)[0].strip().casefold()
        aligned = (re.search(r"(?<![a-z0-9_])" + re.escape(field) + r"$", phrase)
                   or (field in aliases and phrase.endswith(aliases[field])))
        if (aligned and len(matches) == 1 and lead.endswith(" " + matches[0])
                and not re.search(r"阈值|界值|参照|基准|剂量|时间|每|threshold|margin|dose|\d\s*$", phrase, re.I)):
            unit, source = matches[0], "question"
    if isinstance(unit, str) and unit.strip():
        result["figure_unit"] = {"column": str(outcome), "unit": unit.strip(), "source": source}
        return f"{outcome} ({unit.strip()})"
    return str(outcome)


def svg_group_plot(groups, path, title):
    values = [v for vals in groups.values() for v in vals]
    low, high = (min(values), max(values)) if values else (0, 1)
    def pos(v):
        return 460 if high == low else 180 + 560 * ((v - low) / (high - low))

    ticks = sorted(set(np.linspace(low, high, 5)))
    for precision in range(6, 18):
        labels = [format(v, f".{precision}g") for v in ticks]
        if all(abs(pos(float(label)) - pos(v)) < 0.1 for v, label in zip(ticks, labels)):
            break
    if any(pos(b)-pos(a) < 8 * max(len(x) for x in labels)
           for a, b in zip(ticks, ticks[1:])):
        ticks, labels = [low, high], [repr(float(low)), repr(float(high))]
    height = 100 + 70 * len(groups)
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="{height}" '
             f'viewBox="0 0 1000 {height}" font-family="sans-serif" font-size="13" fill="#17344a">',
             '<rect width="100%" height="100%" fill="white"/>',
             f'<text x="14" y="22" font-size="16">{escape(title)}</text>',
             '<text x="14" y="45">蓝线为最小值至最大值，红标为均值。橙圈为组内四分位围栏外的观测（1.5 × IQR），保留在分析中。</text>']
    for tick, label in zip(ticks, labels):
        x = pos(tick)
        parts.append(f'<text x="{x}" y="74" text-anchor="middle">{label}</text>')
        parts.append(f'<line x1="{x}" x2="{x}" y1="80" y2="{height-14}" stroke="#dce6eb"/>')
    for i, (label, vals) in enumerate(groups.items()):
        y = 104 + 70 * i
        parts.append(f'<text x="14" y="{y+4}">{escape(str(label))} (n={len(vals)})</text>')
        if not vals:
            continue
        mean = math.fsum(vals) / len(vals)
        lo, hi = min(vals), max(vals)
        parts.append(f'<line x1="{pos(lo)}" y1="{y}" x2="{pos(hi)}" y2="{y}" stroke="#126782" stroke-width="3"/>')
        parts.append(f'<line x1="{pos(mean)}" y1="{y-9}" x2="{pos(mean)}" y2="{y+9}" stroke="#c1121f" stroke-width="3"/>')
        parts.append(f'<text x="780" y="{y+4}">mean {mean:.15g}</text>')
        note = "n &lt; 4，未筛查"
        if len(vals) >= 4:
            q1, q3 = np.percentile(vals, [25, 75])
            margin = 1.5 * (q3 - q1)
            note = "IQR = 0，未筛查"
            if margin > 0:
                flagged = [v for v in vals if v < q1-margin or v > q3+margin]
                note = f"组内标记 {len(flagged)} 条"
                for value, count in zip(*np.unique(flagged, return_counts=True)):
                    parts.append(f'<circle cx="{pos(value)}" cy="{y}" r="6" stroke="#bd5b00" stroke-width="2" fill="none"><title>{value} × {count}</title></circle>')
        parts.append(f'<text x="180" y="{y+26}">范围 [{lo}, {hi}] · {note}</text>')
    parts.append("</svg>")
    path.write_text("\n".join(parts) + "\n", encoding="utf-8")


def run_paired_binary(rows, fields, types, case, question, result, out, level=0.95,
                      level_explicit=False):
    before, after = paired_columns(fields, types, question)
    if not before or not after:
        raise ValueError("paired binary design not found")
    valid = []
    for row in rows:
        if row.get(before) is None or row.get(after) is None:
            continue
        b, a = row.get(before), row.get(after)
        if b not in (0.0, 1.0) or a not in (0.0, 1.0):
            continue
        valid.append((int(b), int(a)))
    if len(valid) < 2:
        raise ValueError("fewer than two complete binary pairs")
    counts = Counter((b, a) for b, a in valid)
    table = {f"{b}{a}": int(counts[(b, a)]) for b in (0, 1) for a in (0, 1)}
    n = len(valid)
    a, b = table["01"], table["10"]
    d = a + b
    pre = b + table["11"]
    post = a + table["11"]
    diff = (a - b) / n
    intent = parse_inference_intent(question)
    route, include_p, include_ci = route_binary_contingency(intent)
    full_inference = include_p and include_ci
    # Bonferroni simultaneous Clopper-Pearson bounds for the two discordant cells at the requested family level.
    sim_level = round(1 - (1 - level) / 2, 12)
    lo_up, hi_up = binomtest(a, n).proportion_ci(confidence_level=sim_level, method="exact")
    lo_down, hi_down = binomtest(b, n).proportion_ci(confidence_level=sim_level, method="exact")
    diff_ci = [float(lo_up - hi_down), float(hi_up - lo_down)]
    if d > 0:
        test = binomtest(a, d, p=0.5, alternative="two-sided")
        p_cond = float(test.pvalue) if include_p else None
        cond_ci = list(map(float, test.proportion_ci(confidence_level=level, method="exact"))) if include_ci else None
    else:
        p_cond = None
        cond_ci = [None, None] if include_ci else None
    if d == 0:
        cond_text = "没有不一致对，条件检验不适用。"
    elif full_inference:
        cond_text = (
            f"不一致者中转阳 {a}/{d}（{100 * a / d:.2f}%），Clopper-Pearson {level_label(level)} 区间 "
            f"[{100 * cond_ci[0]:.2f}%, {100 * cond_ci[1]:.2f}%]；双侧精确 McNemar p = "
            f"{fmt_p(p_cond)}。"
        )
    elif include_p and not include_ci:
        cond_text = (
            f"不一致者中转阳 {a}/{d}（{100 * a / d:.2f}%）；双侧精确 McNemar p = "
            f"{fmt_p(p_cond)}；题面明确不报告区间，因此条件区间为 null（不适用）。"
        )
    elif (not include_p) and include_ci:
        cond_text = (
            f"不一致者中转阳 {a}/{d}（{100 * a / d:.2f}%），Clopper-Pearson {level_label(level)} 区间 "
            f"[{100 * cond_ci[0]:.2f}%, {100 * cond_ci[1]:.2f}%]；题面未要求假设检验，"
            "未进行 McNemar 检验，p 值为 null（不适用）。"
        )
    else:
        cond_text = (
            f"不一致者中转阳 {a}/{d}（{100 * a / d:.2f}%）；题面仅要求描述统计或未要求检验，"
            "未进行 McNemar 检验，p 值为 null（不适用），区间未请求。"
        )
    result["transitions"] = table
    result["transition_order"] = f"{before},{after}"
    result["descriptive"] = {
        before: describe_numeric([v[0] for v in valid]),
        after: describe_numeric([v[1] for v in valid]),
    }
    result["analysis_pairs"] = n
    result["missing_pairs"] = len(rows) - n
    risk_res = {
        "estimand": f"阳性率差（{after} 减 {before}）",
        "method": f"Bonferroni simultaneous {level_label(sim_level)} Clopper-Pearson bounds on 01 and 10, subtracted",
        "n": n,
        "before": pre / n,
        "after": post / n,
        "transitions": table,
        "estimate": float(diff),
        "effect_size": {"risk_difference": float(diff), "denominator": n},
        "confidence_interval": diff_ci if include_ci else None,
        "confidence_level": level if include_ci else None,
        "p_value": None,
        "test_performed": False,
        "alternative": "not applicable",
        "adjustment": (
            f"none; descriptive {level_label(level)} simultaneous interval; no separate hypothesis test"
            if include_ci else "none; descriptive only; no separate hypothesis test"),
        "hypothesis_test": (
            "none; no separate test for the risk-difference interval"
            if include_ci else "none; descriptive only, no separate test"),
        "direction": f"{after} > {before}" if diff > 0 else (f"{after} < {before}" if diff < 0 else "equal"),
        "interpretation": (
            (
                f"阳性率变化 {diff * 100:+.2f} 个百分点（{before} 为 {pre}/{n}，{after} 为 {post}/{n}）；"
                f"{level_label(level)} 保守同时区间 [{diff_ci[0] * 100:.2f}, {diff_ci[1] * 100:.2f}] 个百分点。"
                "该风险差区间是描述性同时区间，没有单独的双侧检验，因此 p 值为 null（不适用），"
                "不能为它补造 p 值。"
            ) if include_ci else (
                f"阳性率变化 {diff * 100:+.2f} 个百分点（{before} 为 {pre}/{n}，{after} 为 {post}/{n}）；"
                "题面仅要求描述统计或未要求区间，未报告风险差区间（不适用），p 值为 null（不适用）。"
            )
        ),
    }
    cond_res = {
        "estimand": f"不一致对中转阳比例 P(01 | 01 or 10)",
        "method": ("Exact McNemar (conditional binomial), Clopper-Pearson CI" if include_p
                   else "Conditional discordant-pair proportion (no hypothesis test)"),
        "n": d,
        "total_pairs": n,
        "discordant_pairs": d,
        "numerator": a,
        "denominator": d,
        "estimate": (a / d) if d else None,
        "effect_size": {"conditional_probability": (a / d) if d else None, "denominator": d},
        "confidence_interval": cond_ci,
        "confidence_level": level if include_ci else None,
        "null": 0.5,
        "alternative": "two-sided" if include_p else "not applicable",
        "p_value": p_cond,
        "adjustment": "none; one conditional test" if include_p else "none; descriptive only; no hypothesis test",
        "direction": f"01 > 10" if a > b else (f"01 < 10" if a < b else "01 = 10"),
        "interpretation": cond_text,
    }
    if not full_inference:
        cond_res["test_performed"] = bool(include_p)
    result["results"] = [risk_res, cond_res]
    if full_inference:
        result["assumptions"] = [
            {"check": "配对设计", "result": "同一对象前后相关，对象间独立依题设",
             "evidence": f"{n} 个完整配对，每人两次二元测量"},
            {"check": "离散结局", "result": "条件精确检验，无需正态近似",
             "evidence": f"{d} 对不一致，转阳 {a}，转阴 {b}"},
        ]
        result["uncertainty"] = [
            f"风险差区间较保守，是 {level_label(sim_level)} 边际精确区间的 Bonferroni 合成；该区间没有单独假设检验，p=null 表示不适用。",
            "条件 McNemar 检验和条件区间仅使用不一致对；总体风险差与条件比例回答不同问题。",
            "对象间独立性无法从数据验证；时间混杂、测量误差及实际重要性阈值未知，不能据此推断因果。",
        ]
        result["change_log"] = [
            f"按原始配对记录逐行计数 {before}→{after} 转归，未使用外部或存档数值。",
            "风险差项显式标记无单独检验：p_value=null、test_performed=false，并在报告和 uncertainty 说明。",
        ]
    else:
        result["assumptions"] = [
            {"check": "配对设计", "result": "同一对象前后相关，对象间独立依题设",
             "evidence": f"{n} 个完整配对，每人两次二元测量"},
            {"check": "离散结局",
             "result": ("条件精确检验，无需正态近似" if include_p else "描述性配对转归计数，未做条件精确检验"),
             "evidence": f"{d} 对不一致，转阳 {a}，转阴 {b}"},
        ]
        result["uncertainty"] = [
            (f"风险差区间较保守，是 {level_label(sim_level)} 边际精确区间的 Bonferroni 合成；该区间没有单独假设检验，p=null 表示不适用。"
             if include_ci else "题面仅要求描述统计且未请求区间，风险差与条件区间均为 null（不适用），p 值均为 null。"),
            ("条件 McNemar 检验和条件区间仅使用不一致对；总体风险差与条件比例回答不同问题。"
             if (include_p or include_ci) else "仅保留配对转归计数、阳性率与条件比例点估计，未进行 McNemar 检验或区间估计。"),
            "对象间独立性无法从数据验证；时间混杂、测量误差及实际重要性阈值未知，不能据此推断因果。",
        ]
        result["change_log"] = [
            f"按原始配对记录逐行计数 {before}→{after} 转归，未使用外部或存档数值。",
            "风险差项显式标记无单独检验：p_value=null、test_performed=false，并在报告和 uncertainty 说明。",
            "按题面描述/否定检验/区间意图门控 McNemar p 值、条件区间与风险差区间，保留配对转归计数。",
        ]
    svg_paired_binary(table, before, after, out / "transitions.svg")
    result["figures"] = ["transitions.svg"]
    return "paired_binary"


def align_long_pairs(rows, fields, types, group, outcome, question, result):
    """Return a separate analysis view. Preserve the original cleaning ledger."""
    match = re.search(r"按\s*([A-Za-z_]\w*?)\s*配对", question, re.I)
    if not match or re.search(r"独立组|独立样本|不按|无需按|不要按|非配对", question):
        return None
    ids = [f for f in fields if f.casefold() == match[1].casefold()]
    if len(ids) != 1 or not group or types.get(outcome) != "numeric" or ids[0] in (group, outcome):
        raise ExplicitColumnError("请明确配对编号、时点列和连续结局。")
    key = ids[0]
    levels = sorted({str(r[group]) for r in rows if r.get(group) is not None})
    if len(levels) != 2:
        raise ExplicitColumnError("需要恰好两个可识别时点。")
    def role(label, words):
        return label.lower() in words or re.search(
            rf"(?<![a-z0-9_]){re.escape(label)}\s*(?:是|为|表示|=)\s*(?:{'|'.join(words)})", question, re.I)
    pre = [v for v in levels if role(v, ("前测", "干预前", "基线", "pre", "before", "baseline"))]
    post = [v for v in levels if role(v, ("后测", "干预后", "随访", "post", "after", "followup"))]
    orders = [(a,b) for a,b in (levels, levels[::-1]) if re.search(
        rf"(?<![a-z0-9_]){re.escape(b)}\s*(?:减去?|[-−])\s*{re.escape(a)}(?![a-z0-9_])", question, re.I)]
    if len(pre)>1 or len(post)>1 or set(pre) & set(post) or len(orders)>1:
        raise ExplicitColumnError("时点定义或差值方向冲突。")
    if len(pre)==len(post)==1:
        forward = re.search(r"(后测|干预后|随访)\s*减去?\s*(前测|干预前|基线)", question)
        reverse = re.search(r"(前测|干预前|基线)\s*减去?\s*(后测|干预后|随访)", question)
        if forward or not (orders or reverse):
            orders.append((pre[0], post[0]))
        if reverse:
            orders.append((post[0], pre[0]))
        if len(set(orders)) > 1:
            raise ExplicitColumnError("文字与时点标签指定的差值方向冲突。")
    if not orders:
        raise ExplicitColumnError("请指定差值方向或明确前后时点。")
    a,b = orders[0]
    units = {}
    for r in rows:
        if r.get(key) is None or r.get(group) is None:
            raise RecordConflict("配对编号或时点缺失，暂停推断。")
        unit = units.setdefault(r[key], {})
        visit = str(r[group])
        if visit in unit:
            raise RecordConflict(f"{key} × {group} 不唯一，需核实重复测量。")
        unit[visit] = r.get(outcome)
    pairs = [u for u in units.values() if u.get(a) is not None and u.get(b) is not None]
    result["pairing"] = dict(id_column=key, time_column=group, outcome=outcome,
                             contrast=[b,a], complete=len(pairs), incomplete=len(units)-len(pairs))
    if len(pairs)<2:
        raise ExplicitColumnError("不足两对完整观测。")
    return pairs


def run_paired_numeric(rows, fields, types, question, result, out, descriptive=False,
                       include_p=True, include_ci=True, level=0.95, level_explicit=False, case=None):
    if "pairing" in result:
        after, before = result["pairing"]["contrast"]
    else:
        before, after = paired_columns(fields, types, question)
    if not before or not after:
        raise ValueError("paired numeric design not found")
    diffs = []
    pairs = []
    for row in rows:
        b, a = row.get(before), row.get(after)
        if b is None or a is None:
            continue
        pairs.append((a, b))
        diffs.append(a - b)
    diffs = np.asarray(diffs, dtype=float)
    if len(diffs) < 2:
        raise ValueError("fewer than two complete numeric pairs")
    n = len(diffs)
    mean_diff = float(diffs.mean())
    sd_diff = float(diffs.std(ddof=1))
    se = sd_diff / math.sqrt(n)
    df = n - 1
    t_stat = mean_diff / se if se > 0 else None
    p = float(2 * stats.t.sf(abs(t_stat), df)) if t_stat is not None else None
    ci = confidence_interval_t(mean_diff, se, df, level)
    wilcoxon = None
    if (not descriptive) and question_asserts_any(question, ("wilcoxon", "符号秩", "signed-rank")):
        try:
            w = stats.wilcoxon(diffs, alternative="two-sided", method="auto")
            wilcoxon = {"W": float(w.statistic), "p_value": float(w.pvalue)}
        except Exception as exc:  # noqa: BLE001
            wilcoxon = {"error": str(exc)}
    if descriptive:
        if include_ci:
            text = (
                f"配对差值（{after} 减 {before}）均值 {fmt(mean_diff)}，标准差 {fmt(sd_diff)}，n = {n}；"
                f"按显式区间请求报告 {level_label(level)} 均差区间 [{fmt(ci[0])}, {fmt(ci[1])}]"
                f"（配对 t 标准误与 df={df}）。题面禁止或未要求假设检验，因此 p 值为 null（不适用），"
                "未进行配对 t 检验。"
            )
        else:
            text = (
                f"配对差值（{after} 减 {before}）均值 {fmt(mean_diff)}，标准差 {fmt(sd_diff)}，n = {n}；"
                "题面只要求描述统计和差值均值，未进行配对 t 检验，p 值与置信区间为 null（不适用）。"
            )
        res = {
            "estimand": f"{after} 减 {before} 的配对均差",
            "method": "Descriptive paired differences (no hypothesis test requested)",
            "alternative": "not applicable",
            "n": n,
            "estimate": mean_diff,
            "effect_size": {
                "raw_mean_difference": mean_diff,
                "cohens_dz": float(mean_diff / sd_diff) if sd_diff > 0 else None,
                "hedges_g_approx": float(mean_diff / sd_diff * (1 - 3 / (4 * n - 1))) if sd_diff > 0 else None,
            },
            "confidence_interval": ci if include_ci else None,
            "p_value": None,
            "test_performed": False,
            "adjustment": "none; descriptive only; no separate hypothesis test",
            "hypothesis_test": "none; descriptive only, no separate test",
            "direction": f"{after} > {before}" if mean_diff > 0 else (f"{after} < {before}" if mean_diff < 0 else "equal"),
            "interpretation": text,
        }
        if include_ci:
            res.update({
                "confidence_level": level,
                "se": float(se),
                "df": df,
                "interval_method": f"paired t standard error and df; {level_label(level)} two-sided t interval for the mean difference; no hypothesis test or p-value",
            })
        result["results"] = [res]
        result["descriptive"] = {
            before: describe_numeric([pair[1] for pair in pairs]),
            after: describe_numeric([pair[0] for pair in pairs]),
            "difference": describe_numeric(diffs.tolist()),
        }
        result["assumptions"] = [
            {"check": "配对设计", "result": "同一对象提供前后两次测量", "evidence": f"{n} 个完整配对"},
            {"check": "描述范围", "result": "题面只要求描述配对差值，未添加未要求的配对 t 检验",
             "evidence": "未输出 t、p 或区间；仅在显式区间请求时给出均差区间"},
        ]
        result["uncertainty"] = [
            "配对独立性依赖题设；无法从数据验证对象间独立。",
            (f"按显式区间请求报告差值均值 {level_label(level)} 区间，但未进行假设检验，p 值为 null（不适用）。"
             if include_ci else
             "当前只做描述统计，未进行配对 t 检验；没有 p 值或置信区间，也不能据此声称等效。"),
            "实际重要性阈值、测量单位和时间混杂未被数据自动确定。",
        ]
        result["change_log"] = [
            f"按原始 {before}/{after} 配对逐行计算差值均值与标准差；题面要求描述，未添加配对 t 检验。"
            + ("按显式区间请求补充配对 t 均差区间，未计算 p 值。" if include_ci else "")
        ]
        return "paired_numeric_descriptive"
    # Interpret the alternative relative to the actual within-subject contrast.
    alt = "two-sided"
    if include_p and (case and "alternative" in case or
                      re.search(r"单侧|单尾|左尾|右尾|左侧|右侧|备择|H1|one-sided|tailed", question, re.I)):
        alt = independent_alternative(question, (after, before), case)
        if alt is None:
            raise ExplicitColumnError(f"请明确 {after} 减 {before} 的配对检验方向，备择缺失或冲突。")
        if alt != "two-sided" and t_stat is not None:
            p = float(stats.t.sf(t_stat, df) if alt == "greater" else stats.t.cdf(t_stat, df))
    tail = {"greater": "右尾（均差 > 0）", "less": "左尾（均差 < 0）", "two-sided": "双侧"}[alt]
    if include_p and include_ci:
        text = (
            f"配对差值（{after} 减 {before}）均值 {fmt(mean_diff)}，标准误 {fmt(se)}，"
            f"{tail}配对 t = {fmt(t_stat)}，df = {df}，p = {fmt_p(p)}，{level_label(level)} 双侧区间 "
            f"[{fmt(ci[0])}, {fmt(ci[1])}]。区间是均差区间，不是个体预测范围。"
        )
    elif include_p and not include_ci:
        text = (
            f"配对差值（{after} 减 {before}）均值 {fmt(mean_diff)}，标准误 {fmt(se)}，"
            f"{tail}配对 t = {fmt(t_stat)}，df = {df}，p = {fmt_p(p)}；题面明确不报告区间，"
            "因此结构化 confidence_interval 为 null（不适用）。区间是均差区间，不是个体预测范围。"
        )
    elif (not include_p) and include_ci:
        text = (
            f"配对差值（{after} 减 {before}）均值 {fmt(mean_diff)}，标准误 {fmt(se)}，"
            f"按显式要求报告 {level_label(level)} 区间 [{fmt(ci[0])}, {fmt(ci[1])}]（df = {df}）；"
            "题面明确不报告 p 值，因此 p 值为 null（不适用）。区间是均差区间，不是个体预测范围。"
        )
    else:
        text = (
            f"配对差值（{after} 减 {before}）均值 {fmt(mean_diff)}，标准误 {fmt(se)}；"
            "题面明确不报告 p 值与区间，因此结构化 p_value 与 confidence_interval 为 null（不适用）。"
        )
    text += "仅凭配对前后变化无法确认干预有效，还需对照以区分时间趋势等影响。"
    up, down = int(np.sum(diffs > 0)), int(np.sum(diffs < 0))
    tied = n - up - down
    text += f"在 {n} 个完整配对中，后测较前测升高 {up}、降低 {down}、持平 {tied}（按记录值）。"
    if up < n and down < n:
        text += "样本中并非所有对象都升高，也并非所有对象都降低。"
    decision = {}
    if include_p and p is not None and "pairing" not in result:
        alpha = result.get("alpha", 0.05)
        reject = p <= alpha
        decision.update(alpha=alpha, reject_null=reject)
        source = "预设" if "alpha" in result else "默认"
        text += f"按{source} α={fmt(alpha)}，"
        if reject:
            text += "有证据表明总体配对均差" + ("大于零。" if mean_diff > 0 else "小于零。")
        else:
            text += "未拒绝原假设，不能据此认定前后等效。"
        if include_ci and alt != "two-sided":
            text += "双侧区间用于估计均差，单侧判定依据指定方向的 p 值。"
        elif include_ci and not math.isclose(level, 1-alpha):
            text += (f"{level_label(level)} 双侧区间对应 α={fmt(1-level)} 的双侧检验，"
                     f"本次判定应以 p 值与 α={fmt(alpha)} 的比较为准。")
    elif include_p and p is None:
        text += "差值无变异，无法用配对 t 检验判断显著性。"
    adjustment = "none; one paired test"
    if not (include_p and include_ci):
        adjustment += "; omitted by explicit request"
    res = {
        **decision,
        "change_counts": dict(increased=up, decreased=down, unchanged=tied),
        "estimand": f"{after} 减 {before} 的配对均差",
        "method": f"Paired t-test ({alt})" + (", Wilcoxon signed-rank sensitivity" if wilcoxon else ""),
        "alternative": alt,
        "n": n,
        "estimate": mean_diff,
        "effect_size": {
            "raw_mean_difference": mean_diff,
            "cohens_dz": float(mean_diff / sd_diff) if sd_diff > 0 else None,
            "hedges_g_approx": float(mean_diff / sd_diff * (1 - 3 / (4 * n - 1))) if sd_diff > 0 else None,
        },
        "se": float(se),
        "df": df,
        "t": t_stat,
        "p_value": p if include_p else None,
        "confidence_interval": ci if include_ci else None,
        "confidence_level": level if include_ci else None,
        "adjustment": adjustment,
        "direction": f"{after} > {before}" if mean_diff > 0 else (f"{after} < {before}" if mean_diff < 0 else "equal"),
        "interpretation": text,
    }
    if wilcoxon:
        res["wilcoxon_sensitivity"] = wilcoxon
    if not include_p:
        res["p_value_note"] = "p value omitted by explicit request; no p-value is reported or implied"
    if not include_ci:
        res["confidence_interval_note"] = "confidence interval omitted by explicit request"
    result["results"] = [res]
    result["descriptive"] = {
        before: describe_numeric([p[1] for p in pairs]),
        after: describe_numeric([p[0] for p in pairs]),
        "difference": describe_numeric(diffs.tolist()),
    }
    result["assumptions"] = [
        {"check": "配对设计", "result": "同一对象提供前后两次测量", "evidence": f"{n} 个完整配对"},
        {"check": "正态性/样本量", "result": "配对 t 检验对差值近似正态敏感", "evidence": "可用差值分布描述与 Wilcoxon 敏感性分析核对"},
    ]
    result["uncertainty"] = [
        "配对独立性依赖题设；无法从数据验证对象间独立。",
        "不显著只表示当前样本对效应方向/大小的证据有限，不是等效证明。",
        "实际重要性阈值、测量单位和时间混杂未被数据自动确定。",
    ]
    result["change_log"] = [f"按原始 {before}/{after} 配对逐行计算差值，未使用汇总值替代原始观测。"]
    return "paired_numeric"


def mixed_direction(levels, delta, rb):
    mean = "两组样本均值相等" if delta == 0 else f"{levels[int(delta < 0)]} 的样本均值更高"
    wins = ("两组严格胜出的次数相同" if rb == 0 else
            f"{levels[int(rb < 0)]} 取较大值的次数更多")
    note = f" 本样本中，{mean}。跨组逐对比较时，{wins}。"
    if delta * rb < 0:
        note += "方向相反，因为均值受差距大小影响，逐对胜负只看大小顺序。"
    return note


def add_rank_description(res, question, levels, x, y):
    nx, ny = len(x), len(y)
    if not nx or not ny:
        return
    if question_asserts_any(question, ("随机优势", "秩双列相关", "rank-biserial")):
        ranks = stats.rankdata(np.concatenate([x, y]), method="average")
        u = float(ranks[:nx].sum()) - nx * (nx + 1) / 2
        rb = 2 * u / (nx * ny) - 1
        res["rank_biserial"] = res["effect_size"]["rank_biserial"] = rb
        if res.get("confidence_interval") is not None:
            res["confidence_interval_target"] = "raw_mean_difference"
        res["interpretation"] += (f" 补充描述：秩双列相关为 {fmt(rb)}"
                                  f"（{levels[0]} 胜过 {levels[1]} 的比例减去负于对方的比例，并列贡献为零）。")
        res["interpretation"] += mixed_direction(levels, res["effect_size"]["raw_mean_difference"], rb)
        if res.get("p_value") is not None or res.get("confidence_interval") is not None:
            res["interpretation"] += ("Student" if res.get("method", "").startswith("Student") else "Welch") + " 推断仅针对均值差。"


def center_clauses(question, center):
    """Keep comparison requests separate from incidental summaries."""
    pattern = (r"(?:比较|检验)(?:两组|两组之间)?的?" + center +
               r"|" + center + r"(?:之差|的差|差|(?:是否|有无)?(?:存在|有)?(?:显著)?差异|(?:是否)?(?:相同|不同|一样|相等))")
    for clause in _INTENT_CLAUSE_SPLIT.split(question):
        for match in re.finditer(pattern, clause):
            prefix = clause[:match.start()]
            if not re.search(r"(?:不|未)(?:比较|检验)?$", prefix) and not _INTENT_NEGATION.search(prefix):
                yield clause
                break


def median_contrast(x, y, levels, outcome, level, test, interval, result, question=""):
    a, b = levels
    x, y = np.sort(x), np.sort(y)
    estimate = float(np.median(x) - np.median(y))
    ci = p = None
    note = (f"{a} (n={len(x)}) 中位数 {fmt(np.median(x))}，"
            f"{b} (n={len(y)}) 中位数 {fmt(np.median(y))}，"
            f"样本中位数差（{a} 减 {b}）为 {fmt(estimate)}。")
    note += "目标是两组各自的中位数之差，因此直接比较中位数。"
    if question_asserts_any(question, ("平均", "均值", "均差")):
        mx, my = float(x.mean()), float(y.mean())
        note += f"作为描述性对照，{a} 样本均值 {fmt(mx)}，{b} 样本均值 {fmt(my)}。"
        if (mx - my) * estimate < 0:
            high, low = (a,b) if mx > my else (b,a)
            note += (f"{high} 的均值更高，{low} 的中位数更高。均值受尾部读数大小影响，"
                     f"中位数取决于中间位置。两组范围分别为 {a} [{fmt(x[0])}, {fmt(x[-1])}]、"
                     f"{b} [{fmt(y[0])}, {fmt(y[-1])}]。")
    method = "Sample median difference"
    if interval or test:
        method += " / Bonferroni sign tests"
        note += "假定两组独立、组内独立同分布。采用保守的双侧符号检验和 Bonferroni 校正。"
    if interval:
        # Each of four tails gets alpha/4. k is a zero-based order index.
        def bounds(z):
            k = int(stats.binom.ppf((1-level)/4, len(z), .5)) - 1
            return (z[k], z[-1-k]) if k >= 0 else None
        left, right = bounds(x), bounds(y)
        if left and right:
            ci = [float(left[0]-right[1]), float(left[1]-right[0])]
            note += f"两组次序统计量区间交叉相减得到 {level_label(level)} 区间 [{fmt(ci[0])}, {fmt(ci[1])}]。"
            if ci[0] > 0 or ci[1] < 0:
                high, low = (a, b) if ci[0] > 0 else (b, a)
                note += f"区间排除零，支持 {high} 组总体中位数高于 {low} 组。"
            else:
                note += "区间包含零，无法据此确定总体中位数差的方向，也不能证明等效。"
        else:
            note += "样本量不足以给出该水平的有限双侧区间，保守区间为全实数轴。"
            result["errors"].append("Unbounded median difference interval")
    if test:
        # Under equal medians there exists a common center. Maximize the
        # adjusted p over centers. At knots ties count on neither strict side.
        knots = np.union1d(x, y)
        def sign_p(z):
            larger = np.maximum(z.searchsorted(knots), len(z)-z.searchsorted(knots, side="right"))
            return 2*stats.binom.sf(larger-1, len(z), .5)
        p = min(1., float(2*np.minimum(sign_p(x), sign_p(y)).max()))
        note += f"对共同中位数取校正后 p 的最大值，双侧 p={fmt(p)}。"
    else:
        note += "未进行独立的假设检验。"
    result["results"] = [dict(estimand=f"{outcome}: {a} 减 {b} 的中位数差",
        method=method, alternative="two-sided" if test else "not applicable",
        n=[len(x),len(y)], group_n={a:len(x),b:len(y)}, estimate=estimate,
        effect_size={"median_difference":estimate}, confidence_interval=ci,
        confidence_level=level if interval else None, test_performed=test, p_value=p,
        adjustment="Bonferroni" if interval or test else "none",
        direction=f"{a} {'>' if estimate>0 else '<' if estimate<0 else '='} {b}",
        interpretation=note)]
    result["uncertainty"] = ["中位数差刻画两组中心位置，不能据此判断均差、随机优势或因果关系。小样本或并列值较多时推断可能很保守。"]
    result["change_log"] = ["对各组有效观测分别排序，偶数样本取中间两项的平均值，再按组序相减。"]
    return "two_group_median"


def run_two_group_descriptive(rows, types, fields, question, result, out, case=None, include_ci=False,
                              level=0.95, level_explicit=False):
    group_field, outcome = choose_group_outcome(fields, types, rows, question, case)
    if not group_field or not outcome:
        raise ValueError("two-group descriptive design not found")
    levels = unique_levels(rows, group_field)
    if len(levels) != 2:
        raise ValueError(f"expected two groups, found {len(levels)}")
    groups = {}
    for lvl in levels:
        groups[lvl] = [r[outcome] for r in rows
                         if r.get(group_field) is not None and str(r[group_field]) == lvl
                         and r.get(outcome) is not None]
    x = np.asarray(groups[levels[0]], dtype=float)
    y = np.asarray(groups[levels[1]], dtype=float)
    diff = float(x.mean() - y.mean()) if len(x) and len(y) else None
    ci = None
    se = None
    df = None
    if include_ci and len(x) >= 2 and len(y) >= 2:
        vx, vy = float(x.var(ddof=1)), float(y.var(ddof=1))
        se2 = vx / len(x) + vy / len(y)
        if se2 > 0:
            se = math.sqrt(se2)
            denom = (((vx / len(x)) ** 2) / (len(x) - 1) + ((vy / len(y)) ** 2) / (len(y) - 1))
            df = se2 ** 2 / denom if denom > 0 else float(len(x) + len(y) - 2)
            ci = confidence_interval_t(diff, se, df, level)
        else:
            se, df, ci = 0.0, float(len(x) + len(y) - 2), [None, None]
    if include_ci:
        interpretation = (
            f"{levels[0]} n={len(x)}，均值 {fmt(x.mean())}，标准差 {fmt(x.std(ddof=1) if len(x) > 1 else None)}；"
            f"{levels[1]} n={len(y)}，均值 {fmt(y.mean())}，标准差 {fmt(y.std(ddof=1) if len(y) > 1 else None)}。"
            f"{levels[0]} 减 {levels[1]} 的均值差为 {fmt(diff)}；按显式区间请求报告均差的 {level_label(level)} 区间 "
            f"[{fmt(ci[0])}, {fmt(ci[1])}]（Welch 标准误与 Welch-Satterthwaite df）。"
            "题面禁止或未要求假设检验，因此 p 值为 null（不适用），未进行假设检验。"
        )
    else:
        interpretation = (
            f"{levels[0]} n={len(x)}，均值 {fmt(x.mean())}，标准差 {fmt(x.std(ddof=1) if len(x) > 1 else None)}；"
            f"{levels[1]} n={len(y)}，均值 {fmt(y.mean())}，标准差 {fmt(y.std(ddof=1) if len(y) > 1 else None)}。"
            f"{levels[0]} 减 {levels[1]} 的均值差为 {fmt(diff)}；题面要求仅作描述，"
            "未进行抽样推断或假设检验，因此 p 值为 null（不适用）。"
        )
    descriptive_res = {
        "estimand": f"{outcome}: {levels[0]} 减 {levels[1]} 的均值差",
        "method": "Descriptive group means and raw mean difference (no hypothesis test requested)",
        "alternative": "not applicable",
        "n": [len(x), len(y)],
        "group_n": {levels[0]: len(x), levels[1]: len(y)},
        "estimate": diff,
        "effect_size": {"raw_mean_difference": diff},
        "confidence_interval": ci if include_ci else None,
        "p_value": None,
        "test_performed": False,
        "adjustment": "none; descriptive only; no separate hypothesis test",
        "hypothesis_test": "none; descriptive only, no separate test",
        "direction": f"{levels[0]} > {levels[1]}" if diff is not None and diff > 0 else (
            f"{levels[0]} < {levels[1]}" if diff is not None and diff < 0 else "equal"),
        "interpretation": interpretation,
    }
    if include_ci:
        descriptive_res.update({
            "confidence_level": level,
            "se": float(se) if se is not None else None,
            "df": float(df) if df is not None else None,
            "interval_method": f"Welch standard error and Welch-Satterthwaite df; {level_label(level)} two-sided t interval for the mean difference; no hypothesis test or p-value",
        })
    add_rank_description(descriptive_res, question, levels, x, y)
    result["results"] = [descriptive_res]
    result["descriptive"] = {
        "overall": describe_numeric(x.tolist() + y.tolist()),
        levels[0]: describe_numeric(x.tolist()),
        levels[1]: describe_numeric(y.tolist()),
    }
    result["assumptions"] = [
        {"check": "分组与单位", "result": f"{group_field} 有两组，{outcome} 按原始行保留有效身份",
         "evidence": f"{levels[0]} n={len(x)}，{levels[1]} n={len(y)}；未做未要求的检验"},
    ]
    result["uncertainty"] = [
        (f"当前只做描述统计；按显式要求报告均差 {level_label(level)} 区间，未进行假设检验，p 值为 null（不适用）。"
         if include_ci else
         "当前只做描述统计，没有抽样推断、p 值或置信区间。"),
        "组间差异的来源、时间/批次/选择偏倚未知，不能据此推断因果或总体差异。",
    ]
    result["change_log"] = [
        "按清洗后的观测身份计算两组描述统计和未舍入的均值差，不添加题面未要求的检验。"
        + ("按显式区间请求补充 Welch 标准误均差区间，未计算 p 值。" if include_ci else "")
    ]
    svg_group_plot(groups, out / "group_comparison.svg",
                   f"{measurement_label(outcome, case, question, result)} by {group_field}")
    result["figures"] = ["group_comparison.svg"]
    return "two_group_descriptive"


_RANK_MW_TOKENS = (
    "秩和检验", "秩和检定",
    "mann-whitney", "mann whitney", "mannwhitney", "mann–whitney", "mann—whitney",
    "曼-惠特尼", "曼惠特尼", "wilcoxon rank-sum", "wilcoxon rank sum", "rank-sum", "rank sum",
)
_RANK_KW_TOKENS = (
    "kruskal", "kruskal-wallis", "kruskal wallis", "kruskal–wallis", "克鲁斯卡尔",
)
_RANK_WILCOXON_TOKENS = (
    "wilcoxon", "signed-rank", "signed rank", "wilcoxon signed-rank", "符号秩",
)


def rank_tie_summary(values):
    counts = {}
    for value in values:
        key = float(value)
        counts[key] = counts.get(key, 0) + 1
    groups = {k: v for k, v in counts.items() if v > 1}
    return {
        "tied_values": int(sum(groups.values())),
        "tie_groups": len(groups),
        "ties_present": bool(groups),
    }


def rank_test_requested(question, kind):
    """True only when the named rank test is requested affirmatively."""
    if kind == "mann_whitney":
        if question_asserts_any(question, _RANK_MW_TOKENS):
            return True
        q_lower = question.lower()
        if question_asserts_any(question, ("wilcoxon",)):
            if any(token in q_lower for token in ("signed-rank", "signed rank", "符号秩")):
                return False
            return not question_asserts_any(question, _RANK_KW_TOKENS)
        return False
    if kind == "kruskal":
        return question_asserts_any(question, _RANK_KW_TOKENS)
    if kind == "wilcoxon":
        return question_asserts_any(question, _RANK_WILCOXON_TOKENS)
    return False


_OTHER_NAMED_TESTS = (
    "welch", "anova", "t检验", "t 检验", "t-test", "t test", "student",
    "f检验", "f 检验", "f-test", "f test", "卡方", "chi-square", "chi square",
    "fisher", "fisher exact", "pearson", "spearman", "kendall",
    "相关检验", "回归检验", "斜率检验",
)


def route_group_inference_for_rank(question, intent):
    """Route group branches, respecting a negated named rank-test request.

    The generic token "检验" can be beyond the 16-character negation window
    after an English test name (e.g. "不要做 Mann-Whitney U 检验").  When every
    rank-test mention is negated and no other named test is affirmatively
    requested, fall back to p-value/interval/descriptive features instead of
    treating the generic word "检验" as an affirmative test request.
    """
    route, include_p, include_ci = route_group_inference(intent)
    all_tokens = _RANK_MW_TOKENS + _RANK_KW_TOKENS + _RANK_WILCOXON_TOKENS
    occurrences = []
    for token in all_tokens:
        occurrences.extend(_intent_occurrences(question, token))
    if occurrences and not any(not occ["negated"] for occ in occurrences):
        if not question_asserts_any(question, _OTHER_NAMED_TESTS):
            want_test = bool(intent["affirmative"]["pvalue"])
            want_ci = bool(intent["affirmative"]["interval"])
            if want_test:
                include_p = not (intent["negated"]["pvalue"] and not intent["affirmative"]["pvalue"])
                include_ci = not (intent["negated"]["interval"] and not want_ci)
                return "inference", include_p, include_ci
            if want_ci:
                return "descriptive_with_ci", False, True
            return "descriptive", False, False
    return route, include_p, include_ci


def _rank_unresolved(rows, fields, types, result, question, message, descriptive, kind):
    result["descriptive"] = descriptive
    result["results"] = [{
        "estimand": {"mann_whitney": "两组数值结局的秩分布位置",
                     "kruskal": "多组数值结局的秩分布总体差异",
                     "wilcoxon": "配对差值的中位秩分布"}.get(kind, "秩检验"),
        "method": f"{kind} rank test not computed (unresolved)",
        "alternative": "not applicable",
        "n": len(rows),
        "estimate": None,
        "effect_size": None,
        "confidence_interval": None,
        "p_value": None,
        "test_performed": False,
        "adjustment": "none; rank test unresolved",
        "direction": "无法判定",
        "interpretation": (
            f"显式秩检验无法计算（{message}）；未伪造 U/W/H 统计量、p 值或效应量，"
            "保留清洗后的描述统计供核对。"),
    }]
    result["assumptions"] = [{
        "check": "秩检验可计算性",
        "result": f"无法计算：{message}",
        "evidence": "失败闭环为 partial，不输出伪统计量",
    }]
    result["uncertainty"].append(
        f"显式请求的秩检验因 {message} 无法计算；不能把缺失统计量当作无差异或等效。")
    result["errors"].append(f"unresolved rank test: {message}")
    result["change_log"] = ["识别到显式秩检验请求，但当前数据无法计算该检验；保留描述统计并 partial 闭环。"]
    return "unresolved_rank_test"


def targets_rank_effect(question):
    return (question_asserts_any(question, ("随机优势", "秩双列相关", "rank-biserial"))
            and not question_asserts_any(question, ("均值差", "均差", "Welch", "welch", "t 检验", "t检验"))
            and not any(_intent_occurrences(question, name) for name in _RANK_MW_TOKENS))


def run_mann_whitney(rows, types, fields, question, result, out, case=None,
                     include_p=True, include_ci=True, level=0.95, level_explicit=False):
    group_field, outcome = choose_group_outcome(fields, types, rows, question, case)
    if not group_field or not outcome:
        raise ValueError("two-group numeric design not found for Mann-Whitney")
    levels = unique_levels(rows, group_field)
    if len(levels) != 2:
        raise ValueError(f"expected two groups, found {len(levels)}")
    groups = {}
    for lvl in levels:
        groups[lvl] = [r[outcome] for r in rows
                       if r.get(group_field) is not None and str(r[group_field]) == lvl
                       and r.get(outcome) is not None]
    if not groups[levels[0]] or not groups[levels[1]]:
        return _rank_unresolved(
            rows, fields, types, result, question, "存在空组，无法进行 Mann-Whitney U 检验",
            {"overall": describe_numeric([r[outcome] for r in rows if r.get(outcome) is not None])},
            "mann_whitney")
    x = np.asarray(groups[levels[0]], dtype=float)
    y = np.asarray(groups[levels[1]], dtype=float)
    nx, ny = len(x), len(y)
    tie_info = rank_tie_summary(np.concatenate([x, y]).tolist())
    descriptive = {
        "overall": describe_numeric(x.tolist() + y.tolist()),
        levels[0]: describe_numeric(x.tolist()),
        levels[1]: describe_numeric(y.tolist()),
    }
    exact = min(nx, ny) <= 8 and not tie_info["ties_present"]
    engine = "exact" if exact else "asymptotic"
    engine_note = ("无并列，使用精确 U 分布" if exact else
                   "使用连续性校正的正态近似" + ("，方差按并列校正" if tie_info["ties_present"] else "，无并列"))
    try:
        mw = stats.mannwhitneyu(x, y, alternative="two-sided", method=engine)
        u_stat = float(mw.statistic)
        p_val = float(mw.pvalue)
    except Exception as exc:  # noqa: BLE001
        return _rank_unresolved(rows, fields, types, result, question, str(exc), descriptive,
                                "mann_whitney")
    rank_biserial = (2.0 * u_stat / (nx * ny) - 1.0) if nx * ny > 0 else None
    hl_shift = float(np.median([float(xi) - float(yj) for xi in x for yj in y]))
    median_diff = float(np.median(x) - np.median(y))
    method = f"Mann-Whitney U test (two-sided; SciPy method={engine})"
    ci = None
    ci_note = "按要求省略区间。"
    if include_ci:
        ci_note = "样本不足或组内秩贡献方差退化，无法可靠估计秩双列相关区间。"
        if min(nx, ny) >= 2:
            # Pooled minus within-group midranks count wins plus half ties.
            ranks = stats.rankdata(np.r_[x, y])
            px = 2 * (ranks[:nx] - stats.rankdata(x)) / ny - 1
            py = 1 - 2 * (ranks[nx:] - stats.rankdata(y)) / nx
            vx = np.var(px, ddof=1) / nx
            vy = np.var(py, ddof=1) / ny
            if vx + vy > 0:
                df = (vx + vy)**2 / (vx**2/(nx-1) + vy**2/(ny-1))
                half = float(stats.t.isf((1-level)/2, df) * np.sqrt(vx + vy))
                ci = [max(-1., rank_biserial-half), min(1., rank_biserial+half)]
                ci_note = (f"秩双列相关 {level*100:.6g}% 双侧近似区间 [{fmt(ci[0])}, {fmt(ci[1])}]，"
                           f"按两组个体胜负差率估计方差（并列计零），Welch 自由度 {fmt(df)}，限于 [-1,1]。"
                           "小样本覆盖率有限，区间未经 U 检验反演，不能据此替代检验。")
    if include_p:
        text = (
            f"双侧 Mann-Whitney U：{levels[0]} n={nx}，{levels[1]} n={ny}，U = {fmt(u_stat)}，"
            f"p = {fmt_p(p_val)}；秩双列相关 r = 2U/(n1*n2) - 1 = {fmt(rank_biserial)}"
            f"（正号表示 {levels[0]} 秩分布较高）。"
            f"中位数差（{levels[0]} 减 {levels[1]}）= {fmt(median_diff)}，"
            f"Hodges-Lehmann 位置偏移 = {fmt(hl_shift)}。"
            + engine_note + "。"
            + "不显著不等于两组分布等效。"
        )
    else:
        text = (
            f"双侧 Mann-Whitney U：{levels[0]} n={nx}，{levels[1]} n={ny}，U = {fmt(u_stat)}；"
            f"秩双列相关 r = 2U/(n1*n2) - 1 = {fmt(rank_biserial)}"
            f"（正号表示 {levels[0]} 秩分布较高）。题面明确不报告 p 值，因此结构化 p_value 为 null（不适用）。"
            f"中位数差（{levels[0]} 减 {levels[1]}）= {fmt(median_diff)}，"
            f"Hodges-Lehmann 位置偏移 = {fmt(hl_shift)}。"
            + (f"合并样本存在并列值（{tie_info['tied_values']} 个），秩计算已按并列校正。"
               if tie_info["ties_present"] else "合并样本无并列值。")
        )
    text += ci_note
    res = {
        "estimand": f"{outcome}: {levels[0]} 相对 {levels[1]} 的秩分布位置",
        "method": method,
        "alternative": "two-sided",
        "n": [nx, ny],
        "group_n": {levels[0]: nx, levels[1]: ny},
        "U": u_stat,
        "u_statistic": u_stat,
        "statistic": u_stat,
        "estimate": rank_biserial,
        "rank_biserial": rank_biserial,
        "effect_size": {
            "rank_biserial": rank_biserial,
            "rank_biserial_formula": "2U/(n1*n2) - 1",
            "median_difference": median_diff,
            "hodges_lehmann_location_shift": hl_shift,
        },
        "median_difference": median_diff,
        "hodges_lehmann_location_shift": hl_shift,
        "ties": tie_info,
        "p_value": p_val if include_p else None,
        "test_performed": bool(include_p),
        "confidence_interval": ci,
        "confidence_interval_target": "rank_biserial",
        "confidence_interval_note": ci_note,
        "confidence_level": level if ci is not None else None,
        "adjustment": "none; one two-sided rank test" + ("" if include_p else "; p value omitted by explicit request"),
        "direction": (f"{levels[0]} > {levels[1]}" if rank_biserial is not None and rank_biserial > 0
                      else f"{levels[0]} < {levels[1]}" if rank_biserial is not None and rank_biserial < 0
                      else "equal"),
        "interpretation": text,
    }
    if not include_p:
        res["p_value_note"] = "p value omitted by explicit request; no p-value is reported or implied"
    if question_asserts_any(question, ("均值差", "均差", "mean difference")):
        delta = float(x.mean() - y.mean())
        res["effect_size"]["raw_mean_difference"] = delta
        res["interpretation"] += (f" 补充描述：均值差（{levels[0]} − {levels[1]}）为 {fmt(delta)}，"
                                  "秩检验及其效应区间不用于推断均值差。")
        res["interpretation"] += mixed_direction(levels, delta, rank_biserial)
    result["results"] = [res]
    result["descriptive"] = descriptive
    source = "按指定秩和检验" if rank_test_requested(question, "mann_whitney") else "根据两独立组的秩效应目标自动选择"
    result["assumptions"] = [
        {"check": "独立性与测量", "result": "两组独立观测，结局为数值（或至少有序）", "evidence": "数据行与分组字段；独立性依赖题设"},
        {"check": "秩检验适用性", "result": source + " Mann-Whitney U 作为主检验",
         "evidence": f"U={fmt(u_stat)} 由合并秩计算；" + (
             engine_note)},
    ]
    result["uncertainty"] = [
        "Mann-Whitney U 检验比较秩分布/随机优势，不等同于均值差检验；分布形状不同时不能单独归因于位置偏移。",
        "观察性数据不能仅凭组间差异推断因果；时间、批次与选择偏倚未知。",
        "秩双列相关是方向性效应量（正号表示首组较高），其大小受并列与样本构成影响。",
        "不显著并非等效证明；实际重要性阈值需预设。",
    ]
    result["change_log"] = [
        source + " Mann-Whitney U，按合并平均秩计算 U 和秩双列相关。"]
    svg_group_plot(groups, out / "group_comparison.svg", f"{measurement_label(outcome, case, question, result)} by {group_field}")
    result["figures"] = ["group_comparison.svg"]
    return "mann_whitney_u"


def run_kruskal_wallis(rows, types, fields, question, result, out, case=None,
                       include_p=True, include_ci=True, level=0.95, level_explicit=False):
    group_field, outcome = choose_group_outcome(fields, types, rows, question, case)
    if not group_field or not outcome:
        raise ValueError("multi-group numeric design not found for Kruskal-Wallis")
    levels = unique_levels(rows, group_field)
    if len(levels) < 2:
        raise ValueError("fewer than two groups for Kruskal-Wallis")
    groups = {}
    for lvl in levels:
        groups[lvl] = np.asarray(
            [r[outcome] for r in rows
             if r.get(group_field) is not None and str(r[group_field]) == lvl
             and r.get(outcome) is not None], dtype=float)
    if any(len(values) < 1 for values in groups.values()):
        return _rank_unresolved(
            rows, fields, types, result, question, "存在空组，无法进行 Kruskal-Wallis 检验",
            {"overall": describe_numeric([r[outcome] for r in rows if r.get(outcome) is not None])},
            "kruskal")
    all_values = np.concatenate(list(groups.values()))
    all_n = len(all_values)
    k_groups = len(groups)
    tie_info = rank_tie_summary(all_values.tolist())
    descriptive = {
        "overall": describe_numeric(all_values.tolist()),
        **{lvl: describe_numeric(values.tolist()) for lvl, values in groups.items()},
    }
    try:
        kw = stats.kruskal(*list(groups.values()))
        h_stat = float(kw.statistic)
        p_val = float(stats.chi2.sf(h_stat, k_groups - 1))
    except Exception as exc:  # noqa: BLE001
        return _rank_unresolved(rows, fields, types, result, question, str(exc), descriptive,
                                "kruskal")
    df = k_groups - 1
    denom = all_n - k_groups
    eps2 = ((h_stat - k_groups + 1) / denom) if denom > 0 else None
    eps2_clamped = max(0.0, eps2) if eps2 is not None else None
    # Mean ranks for descriptive context.
    combined_ranks = stats.rankdata(all_values, method="average")
    mean_ranks = {}
    offset = 0
    for lvl, values in groups.items():
        seg = combined_ranks[offset:offset + len(values)]
        mean_ranks[lvl] = float(np.mean(seg)) if len(seg) else None
        offset += len(values)
    method = "Kruskal-Wallis H test (right-tailed chi-square approximation, tie-corrected)"
    formula_note = "epsilon^2 = (H - k + 1) / (N - k)"
    if include_p:
        text = (
            f"Kruskal-Wallis 右尾检验：H = {fmt(h_stat)}，df = {df}，p = {fmt_p(p_val)}；"
            f"效应量 epsilon² = (H - k + 1)/(N - k) = ({fmt(h_stat)} - {k_groups} + 1)/({all_n} - {k_groups})"
            f" = {fmt(eps2)}（公式：{formula_note}）。"
            f"各组平均秩：{ {lvl: round(mean_ranks[lvl], 4) for lvl in levels} }。"
            + (f"合并样本存在并列值（{tie_info['tied_values']} 个值属于 {tie_info['tie_groups']} 个并列组），"
               "H 与右尾 p 已按并列校正。" if tie_info["ties_present"] else
               "合并样本无并列值。")
            + "总体检验显著不能定位具体组对；未自动添加未请求的多重比较。"
        )
    else:
        text = (
            f"Kruskal-Wallis 检验：H = {fmt(h_stat)}，df = {df}；"
            f"效应量 epsilon² = (H - k + 1)/(N - k) = {fmt(eps2)}（公式：{formula_note}）。"
            "题面明确不报告 p 值，因此结构化 p_value 为 null（不适用）。"
            f"各组平均秩：{ {lvl: round(mean_ranks[lvl], 4) for lvl in levels} }。"
            + (f"合并样本存在并列值（{tie_info['tied_values']} 个），H 已按并列校正。"
               if tie_info["ties_present"] else "合并样本无并列值。")
        )
    res = {
        "estimand": f"{outcome} 在 {group_field} 各组间的总体秩分布差异",
        "method": method,
        "alternative": "greater (right-tailed chi-square)",
        "n": all_n,
        "group_n": {lvl: len(values) for lvl, values in groups.items()},
        "H": h_stat,
        "h_statistic": h_stat,
        "statistic": h_stat,
        "df": df,
        "estimate": eps2,
        "epsilon_squared": eps2,
        "epsilon_squared_formula": formula_note,
        "effect_size": {
            "epsilon_squared": eps2,
            "epsilon_squared_formula": formula_note,
            "epsilon_squared_clamped": eps2_clamped,
            "mean_ranks": mean_ranks,
        },
        "ties": tie_info,
        "p_value": p_val if include_p else None,
        "test_performed": bool(include_p),
        "confidence_interval": None,
        "confidence_interval_note": "rank-test effect is reported as a point estimate; no parametric CI requested",
        "confidence_level": None,
        "adjustment": "none; one omnibus rank test" + ("" if include_p else "; p value omitted by explicit request"),
        "direction": "omnibus (no single direction)",
        "interpretation": text,
    }
    if not include_p:
        res["p_value_note"] = "p value omitted by explicit request; no p-value is reported or implied"
    result["results"] = [res]
    result["descriptive"] = descriptive
    result["assumptions"] = [
        {"check": "独立性与测量", "result": f"{k_groups} 组独立观测，结局为数值（或至少有序）", "evidence": "数据行与分组字段；独立性依赖题设"},
        {"check": "秩检验适用性", "result": "显式请求 Kruskal-Wallis，作为主检验而非 ANOVA 的敏感性分析",
         "evidence": f"H={fmt(h_stat)} 由合并平均秩计算；p 使用右尾 χ²(df={df})；" + (
             "含并列，H/p 已并列校正" if tie_info["ties_present"] else "无并列")},
        {"check": "效应量公式", "result": "epsilon² = (H - k + 1) / (N - k)", "evidence": formula_note},
    ]
    result["uncertainty"] = [
        "Kruskal-Wallis 为总体秩分布检验；显著后需预先指定或校正的组对比较，不能靠总体 p 值定位具体组对。",
        "epsilon² 依赖样本量/组数与并列结构，公式 (H-k+1)/(N-k) 可能给出负值（已保留原值并给出截断值）。",
        "观察性分组差异不能自动解释为因果效应；实际重要性阈值需预设。",
        "不显著不等于各组等效。",
    ]
    result["change_log"] = [
        "按显式请求将 Kruskal-Wallis 作为主检验：合并平均秩计算并列校正 H，右尾 χ² 计算 p，并按 (H-k+1)/(N-k) 报告 epsilon² 效应量。"]
    svg_group_plot({k: v.tolist() for k, v in groups.items()}, out / "group_comparison.svg", f"{measurement_label(outcome, case, question, result)} by {group_field}")
    result["figures"] = ["group_comparison.svg"]
    return "kruskal_wallis"


def run_wilcoxon_signed_rank(rows, fields, types, question, result, out, descriptive=False,
                             include_p=True, include_ci=True, level=0.95, level_explicit=False):
    before, after = paired_columns(fields, types, question)
    if not before or not after:
        raise ValueError("paired numeric design not found for Wilcoxon signed-rank")
    diffs = []
    pairs = []
    for row in rows:
        b, a = row.get(before), row.get(after)
        if b is None or a is None:
            continue
        pairs.append((a, b))
        diffs.append(a - b)
    diffs = np.asarray(diffs, dtype=float)
    if len(diffs) < 2:
        raise ValueError("fewer than two complete numeric pairs")
    n = len(diffs)
    zero_diffs = [float(v) for v in diffs if float(v) == 0.0]
    nonzero = diffs[diffs != 0.0]
    n_nonzero = len(nonzero)
    descriptive = {
        before: describe_numeric([pair[1] for pair in pairs]),
        after: describe_numeric([pair[0] for pair in pairs]),
        "difference": describe_numeric(diffs.tolist()),
    }
    if n_nonzero == 0:
        return _rank_unresolved(
            rows, fields, types, result, question,
            f"全部 {n} 个配对差值均为零，Wilcoxon 符号秩检验无有效非零差值",
            descriptive, "wilcoxon")
    tie_info = rank_tie_summary(np.abs(nonzero).tolist())
    ranks = stats.rankdata(np.abs(nonzero), method="average")
    w_plus = float(np.sum(ranks[nonzero > 0]))
    w_minus = float(np.sum(ranks[nonzero < 0]))
    total_w = w_plus + w_minus
    rank_biserial = ((w_plus - w_minus) / total_w) if total_w > 0 else None
    median_diff = float(np.median(diffs))
    mean_diff = float(np.mean(diffs))
    try:
        w = stats.wilcoxon(nonzero, alternative="two-sided", method="auto")
        w_stat = float(w.statistic)
        p_val = float(w.pvalue)
    except Exception as exc:  # noqa: BLE001
        return _rank_unresolved(rows, fields, types, result, question, str(exc), descriptive,
                                "wilcoxon")
    method = "Wilcoxon signed-rank test (two-sided; zero differences discarded; average ranks for ties; SciPy method=auto)"
    if include_p:
        text = (
            f"双侧 Wilcoxon 符号秩：{n} 个完整配对，其中 {len(zero_diffs)} 个零差按常规剔除，"
            f"有效非零差 n = {n_nonzero}；W+ = {fmt(w_plus)}，W- = {fmt(w_minus)}，"
            f"W 统计量 = min(W+, W-) = {fmt(w_stat)}，p = {fmt_p(p_val)}；"
            f"匹配配对秩双列相关 r = (W+ - W-)/(W+ + W-) = {fmt(rank_biserial)}"
            f"（正号表示 {after} > {before}）。差值中位数（{after} 减 {before}）= {fmt(median_diff)}，"
            f"均值 = {fmt(mean_diff)}。"
            + (f"绝对差值存在并列（{tie_info['tied_values']} 个值属于 {tie_info['tie_groups']} 个并列组），"
               "平均秩与 p 值已按并列处理。" if tie_info["ties_present"] else
               "绝对差值无并列，SciPy method=auto 使用精确 p 值。")
            + "不显著不等于差异等效。"
        )
    else:
        text = (
            f"双侧 Wilcoxon 符号秩：{n} 个完整配对，其中 {len(zero_diffs)} 个零差剔除，"
            f"有效非零差 n = {n_nonzero}；W+ = {fmt(w_plus)}，W- = {fmt(w_minus)}，"
            f"W 统计量 = {fmt(w_stat)}；匹配配对秩双列相关 r = {fmt(rank_biserial)}"
            f"（正号表示 {after} > {before}）。题面明确不报告 p 值，因此结构化 p_value 为 null（不适用）。"
            f"差值中位数 = {fmt(median_diff)}，均值 = {fmt(mean_diff)}。"
            + (f"绝对差值存在并列（{tie_info['tied_values']} 个），秩计算已按并列处理。"
               if tie_info["ties_present"] else "绝对差值无并列。")
        )
    res = {
        "estimand": f"{after} 减 {before} 的配对差值秩分布",
        "method": method,
        "alternative": "two-sided",
        "n": n,
        "n_nonzero": n_nonzero,
        "zero_differences": len(zero_diffs),
        "W": w_stat,
        "w_statistic": w_stat,
        "T": w_stat,
        "statistic": w_stat,
        "w_plus": w_plus,
        "w_minus": w_minus,
        "estimate": rank_biserial,
        "rank_biserial": rank_biserial,
        "median_difference": median_diff,
        "mean_difference": mean_diff,
        "effect_size": {
            "matched_pairs_rank_biserial": rank_biserial,
            "rank_biserial": rank_biserial,
            "rank_biserial_formula": "(W+ - W-)/(W+ + W-)",
        },
        "ties": tie_info,
        "p_value": p_val if include_p else None,
        "test_performed": bool(include_p),
        "confidence_interval": None,
        "confidence_interval_note": "rank-test effect is reported as a point estimate; no parametric CI requested",
        "confidence_level": None,
        "adjustment": "none; one two-sided paired rank test" + ("" if include_p else "; p value omitted by explicit request"),
        "direction": (f"{after} > {before}" if rank_biserial is not None and rank_biserial > 0
                      else f"{after} < {before}" if rank_biserial is not None and rank_biserial < 0
                      else "equal"),
        "interpretation": text,
    }
    if not include_p:
        res["p_value_note"] = "p value omitted by explicit request; no p-value is reported or implied"
    result["results"] = [res]
    result["descriptive"] = descriptive
    result["assumptions"] = [
        {"check": "配对设计", "result": "同一对象提供前后两次测量", "evidence": f"{n} 个完整配对"},
        {"check": "秩检验适用性", "result": "显式请求 Wilcoxon 符号秩，作为主检验而非配对 t 检验的敏感性分析",
         "evidence": f"非零差 n={n_nonzero}，零差 {len(zero_diffs)} 个按 Wilcoxon 常规剔除；" + (
             "绝对差值含并列，使用平均秩与并列调整" if tie_info["ties_present"] else "无并列")},
    ]
    result["uncertainty"] = [
        "Wilcoxon 符号秩假设配对差值分布近似对称；零差按常规剔除，报告有效非零差 n。",
        "秩双列相关是方向性效应量（正号表示后测大于前测），其大小受并列与样本构成影响。",
        "配对独立性依赖题设；无法从数据验证对象间独立。",
        "不显著并非等效证明；实际重要性阈值需预设。",
    ]
    result["change_log"] = [
        "按显式请求将 Wilcoxon 符号秩作为主检验：剔除零差、对绝对差值取平均秩，报告 W+/W-、W、双侧 p 与匹配配对秩双列相关。"]
    return "wilcoxon_signed_rank"


def contrast_question(question):
    q = re.sub(r"(?:双侧|单侧|two-sided|one-sided)\s*(?:\d+(?:\.\d+)?%)?\s*(?:均差|均值差)?\s*(?:置信区间|CI\b|confidence interval)", "", question, flags=re.I)
    q = "，".join(c for c in re.split(r"[，,。；;]|改做|而是|但", q)
                 if not re.search(r"不做|不要|无需|勿|不进行|不采用|不考虑", c))
    return q


def named_contrasts(q, levels):
    for sign, pair in [(1, levels), (-1, levels[::-1])]:
        left, right = [r"(?<![a-zA-Z0-9_])"+re.escape(v)+r"(?![a-zA-Z0-9_])" for v in pair]
        prefix = left + r"\s*组?\s*(?:的?(?:均值|平均值))?\s*"
        yield sign, prefix, right, bool(re.search(prefix + r"(?:[-−]|减去?|minus\b)\s*" + right, q))


def independent_alternative(question, levels, case):
    """Return the alternative in the reported first-minus-second order."""
    q = contrast_question(question)
    choices = set()
    if case and "alternative" in case:
        choices.add(str(case["alternative"]).strip().lower())
    if re.search(r"双侧|双尾|two-sided", q, re.I):
        choices.add("two-sided")
    single = re.search(r"单侧|单尾|one-sided", q, re.I)
    signs, contrasts = set(), set()
    for sign, prefix, right, subtract in named_contrasts(q, levels):
        if subtract:
            contrasts.add(sign)
        metric = r"(?:的?平均(?:(?!不|是否|高于|低于|大于|小于)\w){1,20}?)?"
        prefix += metric + r"\s*(?:是否)?(?:显著)?\s*"
        for factor, op in [(1, r"高于|大于|>"), (-1, r"低于|小于|<")]:
            if re.search(prefix + "(?:" + op + r")\s*" + right, q):
                signs.add(sign * factor)
    for sign, pattern in [(1, r"右侧|右尾|right-tailed"), (-1, r"左侧|左尾|left-tailed")]:
        if re.search(pattern, q, re.I):
            signs.update(sign * order for order in contrasts or {1})
    if single or signs and re.search(r"是否|备择|H1|右侧|左侧|右尾|左尾|tailed", q, re.I):
        choices.update("greater" if x > 0 else "less" for x in signs)
    if single and not choices.intersection({"greater", "less"}):
        return None
    if len(choices) > 1 or choices - {"greater", "less", "two-sided"}:
        return None
    return next(iter(choices), "two-sided")


def run_welch_outcomes(rows, types, fields, question, result, out, case, **options):
    # Only expand an explicit list of measured outcomes in a Welch mean comparison.
    names = [f for f in fields if types.get(f) == "numeric" and f.lower() not in ID_NAMES]
    lookup = {f.casefold(): f for f in names}
    token = r"(?<![a-z0-9_])(?:" + "|".join(map(re.escape, sorted(names, key=len, reverse=True))) + r")(?![a-z0-9_])"
    pattern = token + r"(?:\s*(?:和|与|及|、|以及|\band\b)\s*" + token + r")+"
    clauses = re.split(r"[，,。；;！？\n]|但(?:是)?|而是|\bbut\b|并且?(?=请|要求|使用|采用|做|不|无需)|\band\s+(?=apply|use|do|please)", question, flags=re.I)
    negative = r"无需|不必|不用|不做|不要|不进行|不使用|不采用|without|\bno\b|do not"
    requests = [c for c in clauses if not re.search(negative, c, re.I)]
    if (not names or len(lookup) != len(names) or not re.search(r"welch", question, re.I)
            or not re.search(r"均值|均差|平均值|\bmeans?\b", question, re.I)
            or any(re.search(r"相关|回归|pearson|spearman|协变量|regression", c, re.I) for c in requests)):
        return run_two_group(rows, types, fields, question, result, out, case, **options)
    positive, excluded = [], set()
    for clause in clauses:
        if re.search(r"不(?:要|再|用|需)?比较|无需比较|排除|忽略|exclude|ignore|not\s+compare", clause, re.I):
            excluded.update(lookup[m.casefold()] for m in re.findall(token, clause, re.I))
        else:
            positive.append(clause)
    hint = resolve_explicit_column(case, "outcome_column", fields, types, rows, "outcome")
    hint = hint or explicit_outcome_alias(case, names)
    lists = [m for c in positive for m in re.findall(pattern, c, re.I)]
    if excluded:
        active = {lookup[m.casefold()] for c in positive for m in re.findall(token, c, re.I)}
        if active & excluded or hint in excluded or (hint and active and hint not in active):
            raise ExplicitColumnError("Welch 结局列指定与排除范围冲突，请确认分析列。")
        if len(active) == 1 or (not active and hint):
            selected = next(iter(active), hint)
            return run_two_group(rows, types, fields, question, result, out,
                                 dict(case or {}, outcome_column=selected), **options)
        if len(lists) != 1:
            raise ExplicitColumnError("排除指定列后无法确定 Welch 结局，请明确列名。")
    if len(lists) != 1:
        return run_two_group(rows, types, fields, question, result, out, case, **options)
    targets = list(dict.fromkeys(lookup[m.casefold()] for m in re.findall(token, lists[0], re.I)))
    if len(targets) > 1 and hint:
        raise ExplicitColumnError(f"单列指定 {hint} 与 Welch 多列请求 {'、'.join(targets)} 冲突，请确认分析范围。")
    if len(targets) < 2:
        return run_two_group(rows, types, fields, question, result, out, case, **options)
    result.update(results=[], descriptive={}, assumptions=[], figures=[], figure_labels={})
    note = "逐结局使用组别与该列均有效的行。检验和区间均为逐项结果，未控制多重比较的家族错误率。"
    result["uncertainty"] = [note]
    requested = " ".join(requests)
    holm = re.search(r"holm", requested, re.I)
    if re.search(r"bonferroni|fdr|同时区间", requested, re.I) or (
            not holm and re.search(r"多重校正|多重比较校正", requested)):
        result["errors"].append("仅提供逐项结果，需另行核对要求的多重校正。")
        holm = False
    for i, field in enumerate(targets, 1):
        part = dict(result, errors=[])
        try:
            run_two_group(rows, types, fields, question, part, out,
                          dict(case or {}, outcome_column=field), **options)
        except ValueError as exc:
            result["errors"].append(f"{field} 无法估计，{exc}")
            continue
        result["errors"].extend(f"{field} — {e}" for e in part["errors"])
        for item in part["results"]:
            item["adjustment"] = "none; per-outcome inference"
            item["outcome_column"] = field
            result["results"].append(item)
        result["descriptive"][field] = part["descriptive"]
        for check in part["assumptions"]:
            result["assumptions"].append(dict(check, check=field + " · " + check["check"]))
        result["uncertainty"] = [note] + part["uncertainty"]
        result["change_log"] = part["change_log"]
        plot = f"group_comparison_{i}.svg"
        (out / "group_comparison.svg").rename(out / plot)
        result["figures"].append(plot)
        result["figure_labels"][plot] = field + " 组间比较"
    if holm:
        items = result["results"]
        m = len(targets)
        if len(items) != m or any(r.get("p_value") is None for r in items) or result["errors"]:
            result["errors"].append("比较族不完整或存在未决请求，未进行 Holm 校正。")
        else:
            result["uncertainty"][0] = f"各结局分别使用有效行。对全部 {m} 项检验做 Holm 校正，区间仍为逐项区间。"
            adjusted = 0.0
            for i, r in enumerate(sorted(items, key=lambda r: r["p_value"])):
                adjusted = min(1.0, max(adjusted, (m-i) * r["p_value"]))
                reject = adjusted <= r["alpha"]
                r.update(adjustment="Holm", family_size=m, adjusted_p_value=adjusted,
                         unadjusted_reject_null=r["reject_null"], reject_null=reject)
                decision = "拒绝原假设" if reject else "未拒绝原假设，不能据此认定等效"
                r["interpretation"] = (f"Holm 校正后 p={fmt_p(adjusted)}，按 α={fmt(r['alpha'])} {decision}。"
                                       "以下为未校正的逐项分析，仅供参考。" + r["interpretation"])
    return "two_group_numeric"


def run_two_group(rows, types, fields, question, result, out, case=None, include_p=True, include_ci=True,
                  level=0.95, level_explicit=False):
    group_field, outcome = choose_group_outcome(fields, types, rows, question, case)
    if not group_field or not outcome:
        raise ValueError("two-group numeric design not found")
    levels = unique_levels(rows, group_field)
    if len(levels) != 2:
        raise ValueError(f"expected two groups, found {len(levels)}")
    orders = {s for s, _, _, found in named_contrasts(contrast_question(question), levels) if found}
    if orders == {-1}:
        levels.reverse()
    groups = {}
    for lvl in levels:
        groups[lvl] = [r[outcome] for r in rows
                         if r.get(group_field) is not None and str(r[group_field]) == lvl
                         and r.get(outcome) is not None]
    if len(groups[levels[0]]) < 2 or len(groups[levels[1]]) < 2:
        raise ValueError("each group needs at least two numeric observations")
    x = np.asarray(groups[levels[0]], dtype=float)
    y = np.asarray(groups[levels[1]], dtype=float)
    nx, ny = len(x), len(y)
    diff = float(x.mean() - y.mean())
    vx, vy = float(x.var(ddof=1)), float(y.var(ddof=1))
    # Only pool on affirmative instructions. A discussion of variance
    # equality or a non-significant Levene test does not request pooling.
    pooled = question_asserts_any(question, (
        "student", "pooled t", "equal variance t", "equal-variance t",
        "assume equal variances", "假定等方差", "假设等方差", "采用等方差",
        "等方差 t 检验", "等方差t检验", "合并方差法",
    )) and not question_asserts_any(question, ("welch", "unequal variance", "unequal variances")) and not re.search(
        r"不(?:假定|假设|采用|等|使用|认为|能假定|能假设)\s*(?:等方差|student)|不等方差", question, re.I)
    test_name = "Student" if pooled else "Welch"
    if pooled:
        df = nx + ny - 2
        pooled_var = ((nx - 1) * vx + (ny - 1) * vy) / df
        se = math.sqrt(pooled_var * (1 / nx + 1 / ny))
    else:
        se = math.sqrt(vx / nx + vy / ny)
        df = (vx / nx + vy / ny)**2 / ((vx / nx)**2 / (nx - 1) + (vy / ny)**2 / (ny - 1)) if se else None
    alt = independent_alternative(question, levels, case) if include_p else "two-sided"
    if len(orders) > 1:
        result["errors"].append("存在相反的减法顺序，仅按标签排序展示样本均差，请确认目标顺序。")
        result["status"] = "partial"
        alt, include_ci = None, False
    if alt is None:
        result["errors"].append("请明确两组均差的检验方向，备择缺失或冲突，暂停检验。")
        result["status"] = "partial"
    if se == 0:
        t_stat, p, ci = None, None, [None, None]
    else:
        t_stat = diff / se
        p = (float(stats.t.sf(t_stat, df)) if alt == "greater" else
             float(stats.t.cdf(t_stat, df)) if alt == "less" else
             float(2 * stats.t.sf(abs(t_stat), df)) if alt else None)
        ci = confidence_interval_t(diff, se, df, level)
    try:
        levene_p = float(stats.levene(x, y, center="median").pvalue)
    except Exception:  # noqa: BLE001
        levene_p = None
    shapiro = {}
    for name, values in ((levels[0], x), (levels[1], y)):
        if 3 <= len(values) <= 5000:
            try:
                shapiro[name] = float(stats.shapiro(values).pvalue)
            except Exception:  # noqa: BLE001
                shapiro[name] = None
    g = hedges_g(x, y)
    method = f"{test_name} two-sample t-test ({alt or 'unresolved'})"
    text = (f"{levels[0]} 有效 n={nx}，均值 {fmt(x.mean())}。"
            f"{levels[1]} 有效 n={ny}，均值 {fmt(y.mean())}。"
            f"{levels[0]} 减 {levels[1]} 的均差 {fmt(diff)}，标准误 {fmt(se)}，"
            f"{test_name} df = {fmt(df)}。")
    decision = {}
    if alt is None:
        text += "备择方向不明确，未报告 p 值或作显著性判定。"
    elif include_p and p is not None:
        alpha = result.get("alpha", 0.05)
        source = "预设" if "alpha" in result else "默认"
        reject = p <= alpha
        decision.update(alpha=alpha, reject_null=reject, alpha_source=source)
        tail = {"greater":"右侧", "less":"左侧", "two-sided":"双侧"}[alt]
        text += f"t = {fmt(t_stat)}，{tail} p = {fmt_p(p)}，按{source} α={fmt(alpha)}，"
        if alt != "two-sided":
            hi, lo = levels if alt == "greater" else levels[::-1]
            text += ("有足够证据支持" if reject else "证据不足以支持") + f"{hi} 的总体均值高于 {lo}。"
            if include_ci:
                text += "以下双侧区间用于估计均差，是否含零不能替代单侧判定。"
        elif reject:
            higher, lower = levels if diff > 0 else levels[::-1]
            text += f"均差显著，拒绝两组总体均值相等的原假设，{higher} 的样本均值高于 {lower}。"
        else:
            text += "均差未达显著水平，不能拒绝两组总体均值相等的原假设，也不能据此认定等效。"
    elif not include_p:
        text += "按要求省略 p 值，不作检验判定。"
    if include_ci and ci[0] is not None:
        text += (f"{level_label(level)} 均差区间 [{fmt(ci[0])}, {fmt(ci[1])}]，"
                 f"{'包含' if ci[0] <= 0 <= ci[1] else '不包含'}零。")
        if decision and not math.isclose(level, 1-alpha):
            text += "区间置信水平与检验的 1−α 不同，检验结论以未舍入的 p 值与 α 比较为准。"
    elif not include_ci:
        text += "按要求省略均差区间。"
    adjustment = "none; one contrast"
    if not (include_p and include_ci):
        adjustment += "; omitted by explicit request"
    res = {
        "estimand": f"{outcome}: {levels[0]} 减 {levels[1]} 的均差",
        "method": method,
        "alternative": alt,
        "n": [nx, ny],
        "group_n": {levels[0]: nx, levels[1]: ny},
        "estimate": diff,
        "effect_size": {
            "raw_mean_difference": diff,
            "hedges_g": g,
        },
        "se": float(se),
        "df": float(df) if df is not None else None,
        "t": float(t_stat) if t_stat is not None else None,
        "p_value": p if include_p else None,
        "confidence_interval": ci if include_ci else None,
        "confidence_level": level if include_ci else None,
        "contains_zero": bool(ci[0] is not None and ci[0] <= 0 <= ci[1]) if include_ci else None,
        "adjustment": adjustment,
        "direction": f"{levels[0]} > {levels[1]}" if diff > 0 else (f"{levels[0]} < {levels[1]}" if diff < 0 else "equal"),
        "interpretation": text,
    }
    res["group_means"] = {levels[0]: float(x.mean()), levels[1]: float(y.mean())}
    res.update(decision)
    if not include_p:
        res["p_value_note"] = "p value omitted by explicit request; no p-value is reported or implied"
    if not include_ci:
        res["confidence_interval_note"] = "confidence interval omitted by explicit request"
    if not se:
        result["status"] = "partial"
        result["errors"].append("两组组内方差均为零，无法进行 t 推断")
        res.update(interpretation=f"样本均差 {fmt(diff)}，标准误为零，无法进行 t 推断。",
                   confidence_interval=None, confidence_level=None, contains_zero=None)
    elif include_p and p == 0:
        res["p_value_note"] = fmt_p(p)
    add_rank_description(res, question, levels, x, y)
    result["results"] = [res]
    result["descriptive"] = {
        "overall": describe_numeric(x.tolist() + y.tolist()),
        levels[0]: describe_numeric(x.tolist()),
        levels[1]: describe_numeric(y.tolist()),
    }
    result["assumptions"] = [
        {"check": "独立性", "result": "两组独立且每个独立单位一次测量依赖题设", "evidence": "数据行与分组字段；独立性无法从数值本身验证"},
        {"check": "方差", "result": f"样本方差 {levels[0]}={fmt(vx)}, {levels[1]}={fmt(vy)}；Levene p={fmt_p(levene_p)}",
         "evidence": ("按题设采用 Student 合并方差，要求两总体方差相等" if pooled else "Welch 允许两组方差不同")},
        {"check": "分布", "result": f"Shapiro-Wilk p={ {k: fmt_p(v) for k, v in shapiro.items()} }",
         "evidence": "小样本/非正态时需结合图形与稳健方法，不以检验作为二分证据"},
    ]
    result["uncertainty"] = [
        "观察性数据不能仅凭组间差异推断因果；时间、批次与选择偏倚未知。",
        "未报告单位时，均值差只按原始测量单位解释。",
        "均差的实际重要性需结合原始单位和预设的最小重要差异判断。",
        "Hedges g 的标准化效应量依赖样本方差，跨研究比较前需核对测量口径。",
    ]
    result["change_log"] = ["按清洗后的观测身份统计，使用未舍入原始数值计算检验和区间。"]
    svg_group_plot(groups, out / "group_comparison.svg", f"{measurement_label(outcome, case, question, result)} by {group_field}")
    result["figures"] = ["group_comparison.svg"]
    return "two_group_numeric"


def welch_anova(groups):
    k = len(groups)
    ns = [len(g) for g in groups]
    means = [float(np.mean(g)) for g in groups]
    variances = [float(np.var(g, ddof=1)) for g in groups]
    if any(v == 0 for v in variances):
        raise ValueError("zero variance group prevents Welch ANOVA weights")
    weights = [n / v for n, v in zip(ns, variances)]
    total_w = sum(weights)
    weighted_mean = sum(w * m for w, m in zip(weights, means)) / total_w
    numerator = sum(w * (m - weighted_mean) ** 2 for w, m in zip(weights, means)) / (k - 1)
    term = sum((1 - w / total_w) ** 2 / (n - 1) for w, n in zip(weights, ns))
    denominator = 1 + 2 * (k - 2) / (k * k - 1) * term
    f_stat = numerator / denominator
    df1 = k - 1
    df2 = 1 / (3 * term / (k * k - 1))
    p = float(stats.f.sf(f_stat, df1, df2))
    return {"F": float(f_stat), "df1": df1, "df2": float(df2), "p_value": p}


def eta_squared_ci(f_stat, df1, df2, n, level=0.95):
    if f_stat is None or not math.isfinite(f_stat) or f_stat <= 0:
        return [0.0, None]
    from scipy.optimize import brentq

    lo_eta, hi_eta = None, None
    for target, which in ((1 - (1 - level) / 2, "lower"), ((1 - level) / 2, "upper")):
        try:
            def objective(lam):
                return ncfdtr(df1, df2, max(lam, 0.0), f_stat) - target

            low = 0.0
            if objective(low) < 0:
                if which == "lower":
                    lo_eta = 0.0
                    continue
                return None  # Empty equal-tail set in the admissible parameter space.
            upper = 1.0
            while objective(upper) > 0 and upper < 1e9:
                upper *= 2.0
            if objective(upper) > 0:
                eta = None
            else:
                lam = brentq(objective, low, upper, maxiter=200)
                eta = lam / (lam + n)
        except Exception:  # noqa: BLE001
            eta = None
        if which == "lower":
            lo_eta = eta
        else:
            hi_eta = eta
    return [lo_eta, hi_eta] if None not in (lo_eta, hi_eta) else None


def practical_margin(question):
    # A single symmetric magnitude threshold in the stated measurement unit.
    label = r"实际(?:意义|重要性)(?:界值|阈值)"
    if len(re.findall(label, question)) != 1:
        return None
    m = re.search(label + r"\s*(?:为|=|：)?\s*(\d+(?:\.\d+)?)\s*([a-zA-Zμµ]+)\s*(?=。|；|;|$)", question)
    if not m:
        return None
    prefix = question[:m.start()]
    # Require an affirmative standalone clause and one unambiguous unit.
    if not re.search(r"(?:^|[，,。；;])\s*(?:预设|设定)?\s*$", prefix):
        return None
    units = re.findall(r"(?<![a-zA-Zμµ])(?:[μµmunckd]?m|[μµmnk]?g|[μµm]?L|ms|s|Pa|kPa|MPa)(?![a-zA-Zμµ])", question[:m.start()] + " " + question[m.end():])
    if set(units) != {m[2]}:
        return None
    value = float(m[1])
    if math.isfinite(value) and value > 0:
        return value, m[2]


def signed_margin(question, a, b, ci, bound, unit):
    # Orient the simultaneous interval to the requested subtraction.
    scopes = re.findall(r"(?:界值|阈值)针对\s*([\w.-]+?)\s*减\s*([\w.-]+?)\s*的有符号均差", question)
    targets = re.findall(r"要求\s*([\w.-]+?)组比([\w.-]+?)组高至少\s*(\d+(?:\.\d+)?)\s*([a-zA-Zμµ]+)(?=。|；|;|$)", question)
    if len(scopes) != 1 or len(targets) != 1 or question.count("至少") != 1:
        return
    x, y, value, label = targets[0]
    if (x, y) != scopes[0] or {x, y} != {str(a), str(b)} or float(value) != bound or label != unit:
        return
    lo, hi = ci if x == str(a) else (-ci[1], -ci[0])
    code, text = ("met", "支持达到要求") if lo >= bound else ("below", "支持未达到要求") if hi < bound else ("uncertain", "尚不能确定是否达到要求")
    return (dict(classification=code, threshold=bound, unit=unit, scale="signed mean difference",
                 contrast=[x, y], confidence_interval=[lo, hi]),
            f"按{x}减{y}的有符号均差至少为 {bound:g} {unit} 判断，同时区间 [{lo:.6g}, {hi:.6g}] {unit} {text}。")


def margin_applies(question, a, b):
    scopes = re.findall(r"(?:该|此)?(?:界值|阈值)仅适用于\s*([\w.-]+?)\s*减\s*([\w.-]+?)\s*的绝对均差", question)
    if scopes:
        return len(scopes) == 1 and set(scopes[0]) == {str(a), str(b)}
    return not re.search(r"仅适用|只适用|其他组对|未设界值|不适用|限于|仅对|只对", question)


def run_multi_group(rows, types, fields, question, result, out, case=None,
                    include_p=True, include_ci=True, level=0.95, level_explicit=False):
    margin = practical_margin(question)
    group_field, outcome = choose_group_outcome(fields, types, rows, question, case)
    if not group_field or not outcome:
        raise ValueError("multi-group numeric design not found")
    levels = unique_levels(rows, group_field)
    if len(levels) < 2:
        raise ValueError("fewer than two groups")
    missing_by_level = Counter(str(r[group_field]) for r in rows
                               if r.get(group_field) is not None and r.get(outcome) is None)
    groups = {}
    for lvl in levels:
        groups[lvl] = np.asarray(
            [r[outcome] for r in rows
             if r.get(group_field) is not None and str(r[group_field]) == lvl
             and r.get(outcome) is not None], dtype=float)
    if any(len(values) < 2 for values in groups.values()):
        raise ValueError("each group needs at least two observations")
    all_n = sum(len(v) for v in groups.values())
    mean_all = float(np.concatenate(list(groups.values())).mean())
    ss_between = sum(len(v) * (float(v.mean()) - mean_all) ** 2 for v in groups.values())
    ss_within = sum(float(((v - v.mean()) ** 2).sum()) for v in groups.values())
    ss_total = ss_between + ss_within
    mse = ss_within / (all_n - len(groups))
    try:
        levene_p = float(stats.levene(*groups.values(), center="median").pvalue)
    except Exception:  # noqa: BLE001
        levene_p = None
    zero_var = [lvl for lvl, values in groups.items()
                if np.ptp(values) == 0 or np.var(values, ddof=1) == 0]
    welch_hint = any(
        token in question.lower() for token in ("welch", "异方差", "unequal", "方差不齐"))
    use_welch = welch_hint or (levene_p is not None and levene_p < 0.05)
    route_reason = ("题面包含 Welch 或异方差提示，优先采用 Welch，Levene 仅作诊断" if welch_hint
                    else "未取得 Levene 结果，默认等方差假设未经核实" if levene_p is None
                    else "依据 Levene p < 0.05 采用异方差方法" if use_welch
                    else "Levene p ≥ 0.05，按等方差工作假设分析，不能据此证明方差相等")
    classic_f, classic_p = None, None
    if ss_within > 0:
        classic_f = (ss_between / (len(groups) - 1)) / mse
        classic_p = float(stats.f.sf(classic_f, len(groups) - 1, all_n - len(groups)))
    method = "Welch ANOVA (heteroscedastic)" if use_welch else "One-way ANOVA"
    welch = None
    if use_welch and not zero_var:
        try:
            welch = welch_anova(list(groups.values()))
        except ArithmeticError:
            welch = None
    if use_welch and (not welch or not all(map(math.isfinite, welch.values()))):
        reason = ("组内零方差（" + "、".join(zero_var) + "），无法计算逆方差权重"
                  if zero_var else "权重或检验统计量计算异常")
        note = f"Welch ANOVA 未完成，{reason}。仅报告各组描述统计，未进行事后推断。请核对测量精度和原始记录。"
        result["errors"].append(note)
        result["results"] = [{
            "estimand": f"{outcome} 在 {group_field} 各组间的均值差异",
            "method": "Welch ANOVA (not estimable)", "test_performed": False,
            "n": all_n, "group_n": {k: len(v) for k, v in groups.items()},
            "group_means": {k: float(v.mean()) for k, v in groups.items()},
            "estimate": None, "effect_size": None, "confidence_interval": None,
            "p_value": None, "adjustment": "not applicable", "interpretation": note,
        }]
        result["descriptive"] = {k: describe_numeric(v.tolist(), missing=missing_by_level[k]) for k, v in groups.items()}
        result["assumptions"] = [{"check": "Welch 权重", "result": reason,
                                  "evidence": str({k: float(v.var(ddof=1)) for k,v in groups.items()})}]
        result["uncertainty"] = [note]
        result["change_log"] = [note]
        svg_group_plot({k: v.tolist() for k, v in groups.items()},
                       out / "group_comparison.svg", f"{measurement_label(outcome, case, question, result)} by {group_field}")
        result["figures"] = ["group_comparison.svg"]
        return "unresolved_welch"
    if use_welch:
        f_stat, df1, df2, p_omni = welch["F"], welch["df1"], welch["df2"], welch["p_value"]
    else:
        f_stat, df1, df2, p_omni = classic_f, len(groups) - 1, all_n - len(groups), classic_p
    eta2 = ss_between / ss_total if ss_total > 0 else None
    omega2 = ((ss_between - (len(groups) - 1) * mse) / (ss_total + mse)
              if ss_total + mse > 0 else None)
    eta_ci = None
    if include_ci:
        if use_welch or zero_var:
            eta_note = "仅作描述，异方差或零方差情形不套用等方差非中心 F 区间"
        else:
            eta_ci = eta_squared_ci(classic_f, df1, df2, all_n, level) if classic_f else None
            eta_note = (f"独立正态等方差固定组，按样本比例加权，非中心 F 反演 {level_label(level)} 区间 [{fmt(eta_ci[0])}, {fmt(eta_ci[1])}]"
                        if eta_ci else "非中心 F 反演未得到有效双侧区间，不据此判定等效")
        if eta_ci is None:
            result["uncertainty"].append("eta²：" + eta_note)
    if include_p and include_ci:
        omni_text = (
            f"总体检验 {method}：F({fmt(df1)}, {fmt(df2)}) = {fmt(f_stat)}，p = {fmt_p(p_omni)}；"
            f"eta² = {fmt(eta2)}（{eta_note}），"
            f"omega² = {fmt(omega2)}。总体检验显著不能定位具体组对，须看预设/同时事后比较；"
            "总体不显著也不能机械跳过预设组对。"
        )
    elif include_p and not include_ci:
        omni_text = (
            f"总体检验 {method}：F({fmt(df1)}, {fmt(df2)}) = {fmt(f_stat)}，p = {fmt_p(p_omni)}；"
            f"eta² = {fmt(eta2)}，omega² = {fmt(omega2)}；题面明确不报告区间，"
            "因此结构化 confidence_interval 为 null（不适用）。"
        )
    elif include_ci and not include_p:
        omni_text = (
            f"总体检验 {method}：F({fmt(df1)}, {fmt(df2)}) = {fmt(f_stat)}；"
            f"eta² = {fmt(eta2)}（{eta_note}），"
            f"omega² = {fmt(omega2)}；题面明确不报告 p 值，因此 p 值为 null（不适用）。"
        )
    else:
        omni_text = (
            f"总体检验 {method}：F({fmt(df1)}, {fmt(df2)}) = {fmt(f_stat)}；"
            f"eta² = {fmt(eta2)}，omega² = {fmt(omega2)}；题面明确不报告 p 值与区间，"
            "因此结构化 p_value 与 confidence_interval 为 null（不适用）。"
        )
    omni_adjustment = "none; one omnibus test"
    if not (include_p and include_ci):
        omni_adjustment += "; omitted by explicit request"
    omni = {
        "estimand": f"{outcome} 在 {group_field} 各组间的总体差异",
        "method": method,
        "alternative": "two-sided",
        "n": all_n,
        "group_n": {lvl: len(values) for lvl, values in groups.items()},
        "F": f_stat,
        "df1": df1,
        "df2": df2,
        "p_value": p_omni if include_p else None,
        "estimate": eta2,
        "effect_size": {
            "eta_squared": eta2,
            "omega_squared": omega2,
        },
        "confidence_interval": eta_ci,
        "confidence_level": level if eta_ci is not None else None,
        "adjustment": omni_adjustment,
        "interpretation": omni_text,
    }
    results = [omni]
    screen = result.get("cleaning", {}).get("last_column_screen", {})
    flags = set((screen.get("fences") or {}).get("cleaned_rows", []))
    retained = {}
    if flags and screen.get("field") == outcome:
        retained = {g: [] for g in levels}
        for idx, row in enumerate(rows, 1):
            if idx not in flags and row.get(group_field) is not None and row.get(outcome) is not None:
                retained[str(row[group_field])].append(float(row[outcome]))
    pairings = []
    for i in range(len(levels)):
        for j in range(i + 1, len(levels)):
            a, b = levels[i], levels[j]
            x, y = groups[a], groups[b]
            d = float(x.mean() - y.mean())
            vx, vy = float(x.var(ddof=1)), float(y.var(ddof=1))
            if use_welch and welch and vx > 0 and vy > 0:
                se2 = vx / len(x) + vy / len(y)
                df_pair = se2 ** 2 / (((vx / len(x)) ** 2) / (len(x) - 1) +
                                      ((vy / len(y)) ** 2) / (len(y) - 1))
                se = math.sqrt(se2 / 2)
                q_stat = d / se if se > 0 else None
                p_pair = float(stats.studentized_range.sf(abs(q_stat), len(levels), df_pair)) if q_stat is not None else None
                crit = float(stats.studentized_range.ppf(level, len(levels), df_pair))
                ci = [d - crit * se, d + crit * se] if se > 0 else [None, None]
                pair_method = "Games-Howell simultaneous comparison"
                adj = f"Games-Howell family-wise simultaneous {level_label(level)} intervals and p-values (single correction)"
            else:
                se = math.sqrt(mse * (1 / len(x) + 1 / len(y)) / 2)
                df_pair = all_n - len(levels)
                p_pair = float(stats.studentized_range.sf(abs(d) / se, len(levels), df_pair)) if se > 0 else None
                crit = float(stats.studentized_range.ppf(level, len(levels), df_pair))
                ci = [d - crit * se, d + crit * se] if se > 0 else [None, None]
                pair_method = "Tukey-Kramer simultaneous comparison"
                adj = f"Tukey-Kramer family-wise simultaneous {level_label(level)} intervals and p-values (single correction)"
            if include_p and include_ci:
                pair_text = (
                    f"{a} 减 {b} 均差 {fmt(d)}，同时 {level_label(level)} 区间 [{fmt(ci[0])}, {fmt(ci[1])}]，"
                    f"校正 p = {fmt_p(p_pair)}（{pair_method}，同一比较族只校正一次）。"
                )
            elif include_p and not include_ci:
                pair_text = (
                    f"{a} 减 {b} 均差 {fmt(d)}，校正 p = {fmt_p(p_pair)}"
                    f"（{pair_method}，同一比较族只校正一次）；题面明确不报告区间，"
                    "因此 confidence_interval 为 null（不适用）。"
                )
            elif include_ci and not include_p:
                pair_text = (
                    f"{a} 减 {b} 均差 {fmt(d)}，按显式要求报告同时 {level_label(level)} 区间 "
                    f"[{fmt(ci[0])}, {fmt(ci[1])}]（{pair_method}）；"
                    "题面明确不报告 p 值，因此 p 值为 null（不适用）。"
                )
            else:
                pair_text = (
                    f"{a} 减 {b} 均差 {fmt(d)}；题面明确不报告 p 值与区间，"
                    "因此结构化 p_value 与 confidence_interval 为 null（不适用）。"
                )
            pair_adjustment = adj
            if not (include_p and include_ci):
                pair_adjustment += "; omitted by explicit request"
            pair = {
                "estimand": f"{outcome}: {a} 减 {b} 的均差",
                "method": pair_method,
                "contrast": [a, b],
                "n": [len(x), len(y)],
                "estimate": d,
                "se": float(se),
                "df": float(df_pair),
                "q": float(d / se) if se > 0 else None,
                "p_value": p_pair if include_p else None,
                "confidence_interval": ci if include_ci else None,
                "confidence_level": level if include_ci else None,
                "adjustment": pair_adjustment,
                "interpretation": pair_text,
            }
            if margin and include_ci and not zero_var and ci and all(v is not None and math.isfinite(v) for v in ci):
                bound, unit = margin
                if re.search(r"有符号|至少|至多|高于|低于|组比|界值针对|阈值针对", question):
                    signed = signed_margin(question, a, b, ci, bound, unit)
                    if signed:
                        pair["practical_significance"], note = signed
                        pair["interpretation"] += note
                elif margin_applies(question, a, b):
                    lo, hi = ci
                    if lo > bound or hi < -bound:
                        code, explanation = "above", "整个同时区间支持差异幅度超过界值"
                    elif -bound < lo <= hi < bound:
                        code, explanation = "below", "整个同时区间支持差异幅度小于界值"
                    else:
                        code, explanation = "uncertain", "同时区间触及或跨越界值，差异幅度是否超过界值尚不确定"
                    pair["practical_significance"] = dict(classification=code, threshold=bound, unit=unit, scale="absolute mean difference")
                    pair["interpretation"] += f"按绝对均差的实际意义界值 {bound:g} {unit} 判断，{explanation}。"
            if retained:
                left, right = retained[a], retained[b]
                sizes = [len(left), len(right)]
                if sizes != pair["n"]:
                    check = {"n": sizes, "estimate": None, "shift": None}
                    pair["flag_exclusion_sensitivity"] = check
                    note = f" 主分析保留标记值。仅作描述性敏感性分析，暂去全列围栏外观测后，{a}、{b} 分别剩 {sizes[0]}、{sizes[1]} 条"
                    if left and right:
                        alt = float(np.mean(left) - np.mean(right))
                        check.update(estimate=alt, shift=alt-d)
                        direction = "方向反转" if d*alt < 0 else "方向不变" if d*alt > 0 else "至少一次均差为零"
                        note += f"，{a} 减 {b} 均差为 {fmt(alt)}，相对主估计变化 {fmt(alt-d)}，{direction}。此对照不重新检验，主区间不适用于对照。"
                    else:
                        note += "，有组无可用值，无法比较。"
                    pair["interpretation"] += note
            results.append(pair)
    result["results"] = results
    result["descriptive"] = {
        "overall": describe_numeric(np.concatenate(list(groups.values())).tolist(), missing=sum(missing_by_level.values())),
        **{lvl: describe_numeric(values.tolist(), missing=missing_by_level[lvl]) for lvl, values in groups.items()},
    }
    result["assumptions"] = [
        {"check": "方差齐性", "result": f"Levene p={fmt_p(levene_p)}；{'采用 Welch 路线' if use_welch else '采用等方差 ANOVA/Tukey 路线'}",
         "evidence": route_reason},
        {"check": "零方差组", "result": f"零方差组: {zero_var if zero_var else '无'}",
         "evidence": "存在零方差组时 Welch 权重不可计算，保留描述并明确方法限制"},
        {"check": "分布/样本量", "result": f"总 n={all_n}，各组 n={ {k: len(v) for k, v in groups.items()} }",
         "evidence": "小样本或重尾时同时区间和 p 值仅作近似证据"},
    ]
    if zero_var:
        result["uncertainty"].append("存在组内方差为零的常数组；来源未明时仅作探索性解读，不能据此确认覆盖率或推断总体。")
    result["uncertainty"] += [
        "观察性分组差异不能自动解释为因果效应。",
        "多重比较的区间为族同时区间；不要对同一比较族重复做 Holm 等二次校正。",
        "不显著不等于各组等效；实际重要性阈值应在分析前规定。",
    ]
    result["change_log"] = ["按原始观测分组计算总体与同时事后比较；选择检验前先检查方差结构。"]
    svg_group_plot({k: v.tolist() for k, v in groups.items()}, out / "group_comparison.svg", f"{measurement_label(outcome, case, question, result)} by {group_field}")
    result["figures"] = ["group_comparison.svg"]
    return "multi_group_numeric"


def run_multi_group_descriptive(rows, types, fields, question, result, out, case=None, include_ci=False,
                                level=0.95, level_explicit=False):
    """Descriptive multi-group summary used when the question forbids/omits tests."""
    group_field, outcome = choose_group_outcome(fields, types, rows, question, case)
    if not group_field or not outcome:
        raise ValueError("multi-group descriptive design not found")
    levels = unique_levels(rows, group_field)
    missing_by_level = Counter(str(r[group_field]) for r in rows
                               if r.get(group_field) is not None and r.get(outcome) is None)
    groups = {}
    for lvl in levels:
        values = np.asarray(
            [r[outcome] for r in rows
             if r.get(group_field) is not None and str(r[group_field]) == lvl
             and r.get(outcome) is not None], dtype=float)
        if len(values):
            groups[lvl] = values
    if len(groups) < 2:
        raise ValueError("fewer than two non-empty groups")
    all_n = sum(len(v) for v in groups.values())
    parts = []
    for lvl, values in groups.items():
        parts.append(f"{lvl} n={len(values)} 均值 {fmt(float(values.mean()))} "
                     f"标准差 {fmt(float(values.std(ddof=1)) if len(values) > 1 else None)}")
    base_text = (f"按 {group_field} 分组描述 {outcome}：" + "；".join(parts) + "。"
                 "题面禁止或未要求推断检验，未计算 F、p 值、eta² 或同时事后比较，相关字段为 null（不适用）。")
    summary_res = {
        "estimand": f"{outcome} 在 {group_field} 各组间的描述统计",
        "method": "Descriptive group summaries (no hypothesis test requested)",
        "alternative": "not applicable",
        "n": all_n,
        "group_n": {lvl: int(len(values)) for lvl, values in groups.items()},
        "estimate": None,
        "group_means": {lvl: float(values.mean()) for lvl, values in groups.items()},
        "effect_size": None,
        "confidence_interval": None,
        "p_value": None,
        "test_performed": False,
        "adjustment": "none; descriptive only; no separate hypothesis test",
        "hypothesis_test": "none; descriptive only, no separate test",
        "interpretation": base_text,
    }
    results = [summary_res]
    if include_ci:
        group_cis = {}
        for lvl, values in groups.items():
            ci = mean_ci(values.tolist(), level) if len(values) >= 2 else [None, None]
            group_cis[lvl] = ci
            results.append({
                "scope": f"{outcome} 的 {lvl} 组均值",
                "estimand": f"{outcome}: {lvl} 组均值",
                "method": "Descriptive group mean with t interval (explicitly requested; no hypothesis test requested)",
                "n": int(len(values)),
                "estimate": float(values.mean()),
                "effect_size": None,
                "confidence_interval": ci,
                "confidence_level": level,
                "p_value": None,
                "test_performed": False,
                "adjustment": "none; descriptive only; no separate hypothesis test",
                "hypothesis_test": "none; descriptive only, no separate test",
                "interpretation": (
                    f"{lvl} 组均值 {fmt(float(values.mean()))}，按显式要求报告 {level_label(level)} 区间 "
                    f"[{fmt(ci[0])}, {fmt(ci[1])}]；未进行假设检验，p 值为 null（不适用）。"
                ),
            })
        summary_res["group_mean_confidence_intervals"] = group_cis
        summary_res["interpretation"] = base_text.replace(
            "未计算 F、p 值、eta² 或同时事后比较",
            f"按显式区间请求报告各组均值 {level_label(level)} 区间；未计算 F、p 值、eta² 或同时事后比较")
    result["results"] = results
    result["descriptive"] = {
        "overall": describe_numeric(np.concatenate(list(groups.values())).tolist(), missing=sum(missing_by_level.values())),
        **{lvl: describe_numeric(values.tolist(), missing=missing_by_level[lvl]) for lvl, values in groups.items()},
    }
    result["assumptions"] = [
        {"check": "分组与单位", "result": f"{group_field} 有 {len(groups)} 组，{outcome} 按原始行保留有效观测",
         "evidence": f"各组 n={ {k: len(v) for k, v in groups.items()} }"},
        {"check": "分析范围", "result": "题面只要求描述统计，未运行方差分析、同时事后比较或推断检验",
         "evidence": "未输出 F、p 值与组间比较；均值区间仅在显式要求时给出"},
    ]
    result["uncertainty"] = [
        "当前只做描述统计，没有总体检验、事后比较、F、p 值或效应量区间。",
        "组间差异来源、时间/批次/选择偏倚未知，不能据此推断总体差异或因果。",
        "多重比较校正仅在存在推断比较时适用；本输出未做未要求的比较。",
    ]
    result["change_log"] = [
        "按原始观测分组输出样本量、均值、标准差等描述统计；题面要求描述，未添加 ANOVA、p 值或同时事后比较。"
        + (f"按显式区间请求补充各组均值 {level_label(level)} 区间，未进行假设检验。" if include_ci else "")
    ]
    svg_group_plot({k: v.tolist() for k, v in groups.items()},
                   out / "group_comparison.svg", f"{measurement_label(outcome, case, question, result)} by {group_field}")
    result["figures"] = ["group_comparison.svg"]
    return "multi_group_descriptive"


def fisher_conditional_interval(table, level=0.95):
    try:
        from scipy.stats.contingency import odds_ratio
        result = odds_ratio(table, kind="conditional")
        ci = result.confidence_interval(confidence_level=level)
        return float(result.statistic), float(ci.low), float(ci.high)
    except Exception:  # noqa: BLE001
        return None, None, None


def wijson_interval(k, n, level=.95):
    if n <= 0:
        return [None, None]
    z = float(stats.norm.ppf(1 - (1 - level) / 2))
    p = k / n
    denom = 1 + z * z / n
    center = (p + z * z / (2 * n)) / denom
    half = z * math.sqrt((p * (1 - p) + z * z / (4 * n)) / n) / denom
    return [max(0.0, center - half), min(1.0, center + half)]


def newcombe_rd_ci(a, n1, c, n2, level=.95):
    p1, p2 = a / n1, c / n2
    l1, u1 = wijson_interval(a, n1, level)
    l2, u2 = wijson_interval(c, n2, level)
    d = p1 - p2
    lower = d - math.sqrt((p1 - l1) ** 2 + (u2 - p2) ** 2)
    upper = d + math.sqrt((u1 - p1) ** 2 + (p2 - l2) ** 2)
    return [max(-1.0, lower), min(1.0, upper)]


class BinaryDesignError(ValueError):
    pass


_BINARY_DESIGN_INTENT = (
    "事件率", "事件", "发生", "阳性率", "阳性", "风险差", "比值比",
    "odds ratio", "risk difference", "fisher", "卡方", "chi-square",
    "列联", "contingency", "2x2", "2×2", "二分类", "binary outcome",
    "binary response", "event rate", "关联强度", "比例", "率",
)


def binary_outcome_intent(question):
    q = str(question or "").lower()
    return any(token in q for token in _BINARY_DESIGN_INTENT)


def resolve_binary_event_encoding(rows, outcome_field, outcome_type, case):
    """Return event-coding metadata or raise BinaryDesignError when ambiguous."""
    event_present = _explicit_hint_present(case, "event_value")
    raw_event = case.get("event_value") if isinstance(case, dict) else None
    if outcome_type == "binary":
        if not event_present:
            return {"positive": 1.0, "label": "1", "source": "default_binary_positive_1"}
        parsed_event = parse_binary(raw_event)
        if parsed_event not in (0.0, 1.0):
            raise BinaryDesignError(
                f"event_value={raw_event!r} 无法映射到二分类编码（0/1、yes/no、true/false、是/否、阳性/阴性）")
        return {"positive": float(parsed_event), "label": str(raw_event),
                "source": "event_value"}
    levels = unique_levels(rows, outcome_field)
    if len(levels) != 2:
        raise BinaryDesignError(
            f"结局列 {outcome_field!r} 有 {len(levels)} 个非缺失水平，二分类分析需要 2 个水平")
    if not event_present:
        raise BinaryDesignError(
            f"结局列 {outcome_field!r} 的两水平编码 {levels} 不是可自动识别的二分类编码，且未提供 event_value")
    raw_norm = str(raw_event).strip().casefold()
    matches = [lvl for lvl in levels if str(lvl).strip().casefold() == raw_norm]
    if len(matches) != 1:
        raise BinaryDesignError(
            f"event_value={raw_event!r} 未唯一匹配结局列 {outcome_field!r} 的水平 {levels}")
    return {"positive_label": matches[0], "label": str(raw_event),
            "source": "event_value_label"}


def detect_long_binary_design(fields, types, rows, question, case):
    """Detect a long-format two-group × binary-outcome layout.

    Returns None when the table is not clearly a long binary design so numeric,
    paired and summary-table branches keep their existing routing.  Returns a
    design dict with ``unresolved`` set when the design is binary but cannot be
    analyzed (e.g. three groups) and must fail closed as partial.
    """
    metadata = ID_NAMES | {"batch", "import_batch", "row_number"}
    explicit_group = _explicit_hint_present(case, "group_column")
    explicit_outcome = _explicit_hint_present(case, "outcome_column")
    event_present = _explicit_hint_present(case, "event_value")
    group_field = None
    outcome_field = None
    if explicit_group:
        group_field = resolve_explicit_column(case, "group_column", fields, types, rows, "group")
    if explicit_outcome:
        outcome_field = resolve_explicit_column(case, "outcome_column", fields, types, rows, "outcome")
        if types.get(outcome_field) == "numeric":
            return None
    else:
        if not (event_present or binary_outcome_intent(question)):
            return None
        binary_cols = [f for f in fields if types.get(f) == "binary"
                       and f.lower() not in metadata and f != group_field]
        if len(binary_cols) == 1:
            outcome_field = binary_cols[0]
        elif len(binary_cols) > 1:
            outcome_keywords = ("response", "outcome", "event", "status", "result",
                                "target", "positive", "case", "flag")

            def has_outcome_name(field):
                low = field.lower()
                return low == "y" or any(k in low for k in outcome_keywords)

            scored = sorted(binary_cols, key=lambda f: (
                -(1 if has_outcome_name(f) else 0),
                -field_match_score(f, question),
            ))
            top, second = scored[0], scored[1]
            if has_outcome_name(top) and not has_outcome_name(second):
                outcome_field = top
            elif (not has_outcome_name(second)
                  and field_match_score(top, question) > field_match_score(second, question)
                  and not any(k in top.lower() for k in GROUP_NAMES)):
                outcome_field = top
            else:
                return None
        elif event_present:
            ev_norm = str(case.get("event_value")).strip().casefold()
            coded = [f for f in fields if f.lower() not in metadata and f != group_field
                     and types.get(f) in ("categorical", "string")
                     and len(unique_levels(rows, f)) == 2
                     and any(str(lvl).strip().casefold() == ev_norm
                             for lvl in unique_levels(rows, f))]
            if len(coded) == 1:
                outcome_field = coded[0]
            else:
                return None
        if outcome_field is None:
            return None
    if outcome_field == group_field:
        return None
    if types.get(outcome_field) not in ("binary", "categorical", "string"):
        return None
    if group_field is None:
        group_candidates = []
        for f in fields:
            if f.lower() in metadata or f == outcome_field:
                continue
            if types.get(f) in ("categorical", "binary", "string"):
                levels = unique_levels(rows, f)
                if 2 <= len(levels) <= 12:
                    group_candidates.append((f, levels))
        if not group_candidates:
            return None

        def group_priority(item):
            f, levels = item
            type_rank = 0 if types.get(f) in ("categorical", "string") else 1
            return (-field_match_score(f, question),
                    not any(token in f.lower() for token in GROUP_NAMES),
                    type_rank,
                    -len(levels))

        group_candidates.sort(key=group_priority)
        group_field = group_candidates[0][0]
    levels = unique_levels(rows, group_field)
    if len(levels) != 2:
        return {
            "design": "long_binary", "group_field": group_field,
            "outcome_field": outcome_field, "group_levels": levels,
            "unresolved": (
                f"分组列 {group_field!r} 有 {len(levels)} 个水平；二分类结局长表分析仅支持两组比较"),
        }
    return {
        "design": "long_binary", "group_field": group_field,
        "outcome_field": outcome_field, "group_levels": levels,
        "unresolved": None,
    }


def run_binary_design_unresolved(rows, fields, types, result, question, message):
    """Fail closed for a detected binary design that cannot be analyzed."""
    numeric = numeric_columns(fields, types)
    result["descriptive"] = {
        "overall": {f: describe_numeric([r[f] for r in rows if r.get(f) is not None],
                                        missing=sum(1 for r in rows if r.get(f) is None))
                    for f in numeric},
        "categorical": {f: describe_category([r[f] for r in rows],
                                             missing=sum(1 for r in rows if r.get(f) is None))
                        for f in fields if types.get(f) in ("categorical", "binary")},
    }
    result["results"] = [{
        "estimand": "两组 × 二分类结局关联",
        "method": "Analysis not computed (binary design unresolved)",
        "alternative": "not applicable",
        "n": len(rows),
        "estimate": None,
        "effect_size": None,
        "confidence_interval": None,
        "p_value": None,
        "test_performed": False,
        "adjustment": "none; analysis stopped at binary design validation",
        "direction": "无法判定",
        "interpretation": (
            f"二分类结局分析无法进行（{message}）；未计算 Fisher 精确检验、OR、风险差或区间，"
            "仅保留清洗后的描述统计（不适用）。"),
    }]
    result["assumptions"] = [
        {"check": "二分类设计", "result": f"无法解析或分析：{message}",
         "evidence": "保留原始分组计数与描述统计，未执行检验或区间估计"},
    ]
    result["uncertainty"].append(
        "分组水平数不为 2 或事件编码无法确定；为避免输出错误方向或错误分母的 OR/风险差，"
        "脚本失败闭环为 partial，需确认分组与事件编码后再分析。")
    result["errors"].append(f"unresolved binary design: {message}")
    result["change_log"] = [
        "检测到长表二分类结局设计但分组/编码无法唯一解析，失败闭环为 partial，保留描述统计且不伪造检验结果。"]
    return "unresolved_binary_design"


def run_two_group_binary(rows, fields, types, case, question, result, out, design,
                         level=0.95, level_explicit=False):
    """Analyze a long-format two-group × binary outcome table as a 2×2 table."""
    group_field = design["group_field"]
    outcome_field = design["outcome_field"]
    outcome_type = types.get(outcome_field)
    encoding = resolve_binary_event_encoding(rows, outcome_field, outcome_type, case)
    counts = OrderedDict()
    valid_n = 0
    missing_group = 0
    missing_outcome = 0
    for row in rows:
        g = row.get(group_field)
        raw_out = row.get(outcome_field)
        if g is None:
            missing_group += 1
            continue
        if raw_out is None:
            missing_outcome += 1
            continue
        if outcome_type == "binary":
            val = parse_binary(raw_out)
            if val not in (0.0, 1.0):
                raise BinaryDesignError(
                    f"结局列 {outcome_field!r} 存在无法解析为 0/1 的非缺失值 {raw_out!r}")
            positive = val == encoding["positive"]
        else:
            if "positive_label" not in encoding:
                raise BinaryDesignError(
                    f"结局列 {outcome_field!r} 缺少 event_value 映射，无法确定事件编码")
            positive = str(raw_out) == encoding["positive_label"]
        label = str(g)
        if label not in counts:
            counts[label] = [0, 0]
        counts[label][0 if positive else 1] += 1
        valid_n += 1
    if len(counts) != 2:
        raise BinaryDesignError(
            f"有效观测覆盖 {len(counts)} 个分组水平 {list(counts)}；需要恰好两组")
    (g1, (a, b)), (g2, (c, d)) = list(counts.items())
    if min(a + b, c + d) <= 0:
        raise BinaryDesignError("存在空分组分母，无法估计事件率、OR 或 Fisher 检验")
    synth_rows = [
        {"group": g1, "event": a, "no_event": b},
        {"group": g2, "event": c, "no_event": d},
    ]
    synth_fields = ["group", "event", "no_event"]
    synth_types = {"group": "categorical", "event": "numeric", "no_event": "numeric"}
    mode = run_fisher_summary(synth_rows, synth_fields, synth_types, result, out,
                              question, level=level, level_explicit=level_explicit)
    res = result["results"][0]
    res.update({
        "data_layout": "long_rows",
        "source_rows": valid_n,
        "group_column": group_field,
        "outcome_column": outcome_field,
        "event_value_used": encoding.get("label"),
        "event_encoding_source": encoding.get("source"),
        "excluded_rows": {"missing_group": missing_group, "missing_outcome": missing_outcome},
    })
    result["data_layout"] = "long_rows"
    result["source_rows"] = valid_n
    assumptions = list(result.get("assumptions") or [])
    first = {
        "check": "两独立组与观测单位",
        "result": (f"原始 {valid_n} 条观测按 {group_field} 分为两组，{outcome_field} 为二分类结局，假设组间独立"),
        "evidence": f"由原始行长表逐行计数重建 2×2 表 {[[a, b], [c, d]]}；有效行 {valid_n}",
    }
    if assumptions:
        assumptions[0] = first
    else:
        assumptions = [first]
    result["assumptions"] = assumptions
    result["change_log"] = list(result.get("change_log") or []) + [
        (f"由长表原始行按 {group_field}/{outcome_field} 逐行计数重建 2×2 表"
         f"（事件编码 source={encoding.get('source')}, event_value={encoding.get('label')}），"
         "再计算 Fisher 精确检验、样本 OR、条件 MLE/区间与风险差区间。")]
    return mode


def run_fisher_summary(rows, fields, types, result, out, question="", level=0.95,
                       level_explicit=False):
    lower = {f.lower(): f for f in fields}
    group_field = next((f for f in fields if f.lower() in ("arm", "group", "treatment", "exposure")), None)
    if not group_field:
        group_field = next((f for f in fields if types.get(f) in ("categorical", "string")), None)
    event_field = next((lower[k] for k in ("event", "events", "case", "case_count") if k in lower), None)
    no_event_field = next((lower[k] for k in ("no_event", "no_events", "non_event", "control", "non_case") if k in lower), None)
    if not group_field or not event_field or not no_event_field:
        raise ValueError("2x2 summary table columns not found")
    levels = []
    counts = {}
    for row in rows:
        label = str(row.get(group_field))
        if label not in counts:
            levels.append(label)
            counts[label] = [0, 0]
        a = parse_float(row.get(event_field))
        b = parse_float(row.get(no_event_field))
        if a is None or b is None:
            continue
        counts[label][0] += int(a)
        counts[label][1] += int(b)
    if len(levels) != 2:
        raise ValueError("Fisher summary expects two groups")
    g1, g2 = levels[0], levels[1]
    (a, b), (c, d) = counts[g1], counts[g2]
    table = [[a, b], [c, d]]
    if min(a + b, c + d) <= 0:
        raise ValueError("empty group denominator")
    intent = parse_inference_intent(question)
    route, include_p, include_ci = route_binary_contingency(intent)
    full_inference = include_p and include_ci
    p_fisher = float(fisher_exact(table, alternative="two-sided").pvalue) if include_p else None
    sample_or = (a * d) / (b * c) if b * c > 0 else None
    cond_mle, cond_lo, cond_hi = fisher_conditional_interval(table, level)
    rd = a / (a + b) - c / (c + d)
    rd_ci = newcombe_rd_ci(a, a + b, c, c + d, level)
    ci_obj = ({
        "level": level,
        "lower": cond_lo,
        "upper": cond_hi,
        "method": "conditional exact equal-tailed" if cond_lo is not None else "unestimable (zero cell)",
    } if include_ci else None)
    if full_inference:
        method = "Fisher exact (two-sided probability ordering)"
        adjustment = "none (single comparison)"
        rd_note = f"风险差区间为 Newcombe-Wilson {level_label(level)} 区间；未为风险差单独标注检验 p 值，p 值属于 Fisher 精确检验。"
        interpretation = (
            f"{g1} 事件率 {a}/{a + b}，{g2} 事件率 {c}/{c + d}；样本 OR={fmt(sample_or)}，"
            f"条件最大似然估计={fmt(cond_mle)}，条件等尾 {level_label(level)} 区间 "
            f"[{fmt(cond_lo)}, {fmt(cond_hi)}]；概率排序双侧 Fisher p={fmt_p(p_fisher)}。"
            "样本 OR、条件 MLE 与条件区间回答条件推断问题，不能把等尾区间当作概率排序检验的反演。"
        )
    else:
        method = ("Fisher exact (two-sided probability ordering)" if include_p
                  else "Descriptive 2x2 event rates and odds ratio (no hypothesis test)")
        adjustment = ("none (single comparison)" if include_p
                      else "none; descriptive only; no hypothesis test")
        if include_ci and include_p:
            rd_note = f"风险差区间为 Newcombe-Wilson {level_label(level)} 区间；未为风险差单独标注检验 p 值，p 值属于 Fisher 精确检验。"
        elif include_ci:
            rd_note = f"风险差区间为 Newcombe-Wilson {level_label(level)} 区间；未为风险差单独标注检验 p 值。"
        elif include_p:
            rd_note = "风险差为两组事件率之差；题面明确不报告区间，未报告风险差区间；p 值属于 Fisher 精确检验。"
        else:
            rd_note = "风险差为两组事件率之差；题面未请求区间，未报告风险差区间。"
        parts = [
            f"{g1} 事件率 {a}/{a + b}，{g2} 事件率 {c}/{c + d}；样本 OR={fmt(sample_or)}，"
            f"条件最大似然估计={fmt(cond_mle)}"
        ]
        if include_ci:
            parts.append(f"，条件等尾 {level_label(level)} 区间 [{fmt(cond_lo)}, {fmt(cond_hi)}]")
        if include_p:
            parts.append(
                f"；概率排序双侧 Fisher p={fmt_p(p_fisher)}。"
                "样本 OR、条件 MLE 与条件区间回答条件推断问题，不能把等尾区间当作概率排序检验的反演。"
            )
        else:
            parts.append("；题面仅要求描述或明确不做推断检验，未进行 Fisher 精确检验，p 值为 null（不适用）。")
            if include_ci:
                parts.append("条件区间仅用于描述精度，未请求检验。")
            else:
                parts.append("题面未请求区间，条件区间与风险差区间均为 null（不适用）。")
        interpretation = "".join(parts)
    res = {
        "estimand": f"{g1} 相对 {g2} 的事件优势比 OR",
        "method": method,
        "alternative": "two-sided" if include_p else "not applicable",
        "n": a + b + c + d,
        "group_n": {g1: a + b, g2: c + d},
        "analysis_rows": len(levels),
        "table": {g1: {"event": a, "no_event": b}, g2: {"event": c, "no_event": d}},
        "estimate": sample_or,
        "sample_odds_ratio": sample_or,
        "conditional_mle": cond_mle,
        "effect_size": {"name": "odds ratio", "value": sample_or},
        "confidence_interval": ci_obj,
        "p_value": p_fisher,
        "adjustment": adjustment,
        "direction": "较高" if sample_or is not None and sample_or > 1 else ("较低" if sample_or is not None and sample_or < 1 else "无法判定"),
        "risk_difference": rd,
        "risk_difference_ci": rd_ci if include_ci else None,
        "risk_difference_note": rd_note,
        "interpretation": interpretation,
    }
    if not full_inference:
        res["test_performed"] = bool(include_p)
        if not include_p:
            res["p_value_note"] = "p value omitted: descriptive-only or no test requested"
        if not include_ci:
            res["confidence_interval_note"] = "interval omitted: descriptive-only or no interval requested"
    if sample_or is None or (include_ci and cond_mle is None):
        result["uncertainty"].append("存在零格或边际为零：样本 OR/条件 MLE 或条件区间不可识别，已用 null 保留并说明，不把缺失估计当作等效。")
        result["errors"].append("odds ratio or conditional interval unestimable due to zero cell; see uncertainty")
    if include_ci and level_explicit:
        res["confidence_level"] = level
    result["results"] = [res]
    result["descriptive"] = {
        g1: describe_category([f"{g1}:event"] * a + [f"{g1}:no_event"] * b),
        g2: describe_category([f"{g2}:event"] * c + [f"{g2}:no_event"] * d),
    }
    if full_inference:
        result["assumptions"] = [
            {"check": "两独立组", "result": "行是两组事件/非事件汇总，组间独立", "evidence": f"表 {table}"},
            {"check": "稀疏格", "result": "使用 Fisher 精确检验而非卡方近似", "evidence": "事件数较少，精确概率排序"},
        ]
        result["uncertainty"] += [
            "观察性 2×2 表只能描述关联，不能单独推断因果。",
            "OR 与风险差回答不同问题；条件 OR 区间在稀疏格/零格时可能极宽或不可估。",
            "若组序或事件编码改变，OR 方向和风险差符号需重新核对。",
        ]
        result["change_log"] = ["直接按原始 2×2 计数计算 Fisher 精确检验、样本 OR、条件 MLE/区间与风险差区间。"]
    else:
        result["assumptions"] = [
            {"check": "两独立组", "result": "行是两组事件/非事件汇总，组间独立", "evidence": f"表 {table}"},
            {"check": ("稀疏格" if include_p else "描述性汇总"),
             "result": ("使用 Fisher 精确检验而非卡方近似" if include_p
                        else "按组保留事件/非事件计数与独立分母，未进行 Fisher 检验"),
             "evidence": ("事件数较少，精确概率排序" if include_p
                          else f"分母 {g1}={a + b}, {g2}={c + d}；事件率与样本 OR 仅作描述")},
        ]
        result["uncertainty"] += [
            "观察性 2×2 表只能描述关联，不能单独推断因果。",
            ("OR 与风险差回答不同问题；条件 OR 区间在稀疏格/零格时可能极宽或不可估。"
             if include_ci else "OR 与风险差回答不同问题；题面未请求区间，条件 OR 区间与风险差区间均为 null（不适用）。"),
            "若组序或事件编码改变，OR 方向和风险差符号需重新核对。",
        ]
        if not include_p:
            result["uncertainty"].append("题面仅要求描述或明确不做推断检验，未报告 Fisher p 值；结构化 p_value 为 null（不适用）。")
        result["change_log"] = ["直接按原始 2×2 计数计算 Fisher 精确检验、样本 OR、条件 MLE/区间与风险差区间。",
                                "按题面描述/否定检验/区间意图门控 Fisher p 值、条件区间与风险差区间，保留两组事件率与独立分母。"]
    return "fisher_2x2"


def psd_label(value):
    return "无法判断" if value is None else ("半正定" if value else "非半正定")


def matrix_columns(fields, types, question):
    # Only an explicit list adjacent to the matrix request changes the default.
    default = numeric_columns(fields, types)
    request = re.search(r"(?:Pearson|皮尔逊)?\s*(?:相关矩阵|correlation matrix)", question, re.I)
    if not request:
        return default
    before = re.split(r"[。；;\n]|计算|给出|输出|构建|绘制|报告|\b(?:compute|calculate|show|plot|report)\b",
                      question[:request.start()], flags=re.I)[-1].replace("，", ",")
    names = re.sub(r"(?:[两三四五六七八九十\d]+列)?\s*的?\s*$", "", before.strip())
    after = re.match(r"\s*(?:of|for)\s+([^.;，。\n]+)", question[request.end():], re.I)
    if after:
        names = after.group(1)
    field_keys = {f.casefold() for f in fields}
    norm_field = {re.sub(r"[\s_\-]+", "", f).casefold(): f for f in fields}
    # Common Chinese attribute labels may refer to English column names (e.g. UCI wine).
    column_aliases = {
        "脯氨酸": ("proline",), "酒精": ("alcohol",), "酒精度": ("alcohol",),
        "黄酮": ("flav", "flavanoids", "flavonoids"), "类黄酮": ("flavanoids", "flavonoids", "flav"),
        "苹果酸": ("malic", "malicacid"), "灰分": ("ash",), "镁": ("magnesium",),
        "总酚": ("totalphenols", "phenols"), "颜色强度": ("colorintensity", "colourintensity"),
        "色调": ("hue",), "稀释度": ("od280", "od315", "dilutedwines"),
        "原花青素": ("proanthocyanins",), "非黄酮酚": ("nonflavanoid", "nonflavonoid"),
        "花萼长度": ("sepallength", "sepal_length"), "花萼宽度": ("sepalwidth", "sepal_width"),
        "花瓣长度": ("petallength", "petal_length"), "花瓣宽度": ("petalwidth", "petal_width"),
        "水泥": ("cement",), "矿渣": ("slag",), "粉煤灰": ("flyash",),
        "水": ("water",), "减水剂": ("superplasticizer",), "粗骨料": ("coarseaggregate", "coarse_aggregate"),
        "细骨料": ("fineaggregate", "fine_aggregate"), "龄期": ("age",),
        "抗压强度": ("strength", "compressivestrength"), "强度": ("strength", "compressivestrength"),
    }
    stop = {"的", "做", "进行", "分析", "计算", "之间", "间", "以及", "和", "与", "及",
            "the", "a", "an", "of", "for", "and", "or", "between", "among", "in", "on",
            "with", "using", "these", "those", "all", "each", "pairwise",
            "correlation", "correlations", "matrix", "pearson"}
    generic = re.compile(
        r"^(?:(?:请|对|将|把|关于|求|计算|给出|输出|构建|绘制|报告|做|进行|分析|使用|用|的)\s*)*"
        r"(?:[两三四五六七八九十\d]+\s*个?\s*)?"
        r"(?:(?:各|每|所有|全部|数值|连续|原始|有关|以上|这些|上述|该)\s*)?"
        r"(?:变量|列|字段|指标|特征|数据|variables?|columns?|fields?|indicators?|features?|data)"
        r"(?:\s*(?:之间|间|的|做|进行|分析|计算|between|among|of))*$", re.I)
    tokens = []
    for raw in re.split(r"(?:\s*[,、和与及]\s*|\s+and\s+|\s+)", names.strip(), flags=re.I):
        token = raw.strip().strip("，,。.;；:：()（）[]【】")
        if not token:
            continue
        core = re.sub(
            r"^(?:(?:各|每|所有|全部|数值|连续|原始|有关|以上)\s*)?"
            r"(?:(?:变量|列|字段|指标|特征|数据)|(?:the\s+)?(?:variables?|columns?|fields?|indicators?|features?|data))\s*",
            "", token, flags=re.I)
        core = re.sub(r"\s*(?:之间|间|的|做|进行|分析|计算|between|among|of)\s*$", "",
                      core, flags=re.I).strip()
        if not core:
            continue
        key = core.casefold()
        if key in field_keys:
            tokens.append(core)
            continue
        if re.sub(r"[\s_\-]+", "", core).casefold() in norm_field:
            tokens.append(norm_field[re.sub(r"[\s_\-]+", "", core).casefold()])
            continue
        alias_hit = None
        for label, candidates in column_aliases.items():
            if label in core or core == label:
                for cand in candidates:
                    for norm, real in norm_field.items():
                        if cand == norm or norm.startswith(cand) or cand in norm:
                            alias_hit = real
                            break
                    if alias_hit:
                        break
            if alias_hit:
                break
        if alias_hit:
            tokens.append(alias_hit)
        elif key in stop or generic.match(core):
            continue
        else:
            tokens.append(core)
    # Avoid treating general prose about the analysis as column names.
    if len(tokens) < 2:
        return default
    # If all remaining tokens are Chinese prose labels for an ASCII-only dataset
    # and their count equals all numeric columns, treat them as the full default list.
    if (all(re.search(r"[\u4e00-\u9fff]", t) and not re.search(r"[A-Za-z0-9]", t) for t in tokens)
            and not any(re.search(r"[\u4e00-\u9fff]", f) for f in fields)
            and all(t.casefold() not in field_keys for t in tokens)
            and len(tokens) == len(default)):
        return default
    wanted = {}
    for t in tokens:
        wanted.setdefault(t.casefold(), t)
    chosen = [f for f in fields if f.casefold() in wanted]
    problems = []
    for key, label in wanted.items():
        matches = [f for f in chosen if f.casefold() == key]
        if not matches:
            problems.append(f"缺少列 {label}")
        elif len(matches) > 1:
            problems.append(f"列名不唯一 {label}")
        elif types[matches[0]] not in ("numeric", "binary"):
            problems.append(f"非数值列 {label}")
    if problems or len(chosen) < 2:
        raise ExplicitColumnError("相关矩阵未计算：" + ("，".join(problems) or "至少需要两个不同的数值列"))
    return chosen


def run_correlation_matrix(rows, fields, types, question, result, out, numeric):
    if len(numeric) < 2:
        raise ValueError("fewer than two numeric variables")
    id_field = next((f for f in fields if f.lower() in ID_NAMES), None)
    pair_r = {}
    pairwise = []
    for i in range(len(numeric)):
        for j in range(i + 1, len(numeric)):
            a, b = numeric[i], numeric[j]
            valid_rows = [r for r in rows if r.get(a) is not None and r.get(b) is not None]
            pairs = [(r[a], r[b]) for r in valid_rows]
            ids = [(str(r[id_field]) if id_field and r.get(id_field) is not None else None)
                   for r in valid_rows]
            if len(pairs) >= 2:
                xa = np.asarray([p[0] for p in pairs], dtype=float)
                xb = np.asarray([p[1] for p in pairs], dtype=float)
                if np.std(xa) > 0 and np.std(xb) > 0:
                    r, _ = stats.pearsonr(xa, xb)
                    pair_r[(a, b)] = float(r)
                    pairwise.append({"pair": [a, b], "n": len(pairs), "pearson_r": float(r),
                                     "ids": ids, "p_value": None, "tested": False,
                                     "adjustment": "none; descriptive only, no hypothesis test"})
                else:
                    pairwise.append({"pair": [a, b], "n": len(pairs), "pearson_r": None,
                                     "ids": ids, "p_value": None, "note": "zero variance"})
            else:
                pairwise.append({"pair": [a, b], "n": len(pairs), "pearson_r": None,
                                 "ids": ids, "p_value": None, "note": "insufficient pairs"})
    counts = {frozenset(p["pair"]): p["n"] for p in pairwise}
    for col in numeric:
        values = [r[col] for r in rows if r.get(col) is not None]
        counts[frozenset([col])] = len(values)
        if len(set(values)) >= 2:
            pair_r[col, col] = 1.0
    pair_matrix = [[pair_r.get((a, b), pair_r.get((b, a))) for b in numeric]
                   for a in numeric]
    pair_eig = []
    if all(v is not None for row in pair_matrix for v in row):
        try:
            pair_corr = np.asarray(pair_matrix, dtype=float)
            pair_eig = sorted(map(float, np.linalg.eigvalsh(pair_corr)))
        except Exception:  # noqa: BLE001
            pair_eig = []
    complete = [r for r in rows if all(r.get(f) is not None for f in numeric)]
    complete_ids = [(str(r[id_field]) if id_field and r.get(id_field) is not None else None)
                    for r in complete]
    matrix = []
    eig = []
    if len(complete) >= 2:
        arr = np.asarray([[r[f] for f in numeric] for r in complete], dtype=float)
        if np.all(np.std(arr, axis=0) > 0):
            corr = np.corrcoef(arr, rowvar=False)
            matrix = [[float(x) for x in row] for row in corr]
            eig = sorted(map(float, np.linalg.eigvalsh(corr)))
    pair_psd = bool(pair_eig[0] >= -1e-10) if pair_eig else None
    complete_psd = bool(eig[0] >= -1e-10) if eig else None
    same_rows = all(p["n"] == len(complete) for p in pairwise)
    scope = "逐对样本与完整案例一致" if same_rows else (
        "逐对有效样本数不同" if len({p["n"] for p in pairwise}) > 1 else "逐对样本量相同但有效行不同")
    pca = ("矩阵满足半正定条件" if same_rows else "矩阵半正定，但样本口径不同，建议统一后再做 PCA") if pair_psd else (
        "矩阵非半正定，不可直接用于 PCA" if pair_psd is False else "矩阵无法完整估计，不能判断半正定性")
    result["results"] = [{
        "estimand": "Pearson 相关矩阵（逐对有效 vs 完整案例）",
        "method": "Pairwise-complete and complete-case Pearson correlation; descriptive only",
        "variables": numeric,
        "n": len(complete),
        "pairwise": pairwise,
        "pairwise_matrix": pair_matrix,
        "pairwise_eigenvalues": pair_eig,
        "pairwise_min_eigenvalue": pair_eig[0] if pair_eig else None,
        "pairwise_positive_semidefinite": pair_psd,
        "complete_case_n": len(complete),
        "complete_case_ids": complete_ids,
        "complete_case_matrix": matrix,
        "eigenvalues": eig,
        "min_eigenvalue": eig[0] if eig else None,
        "positive_semidefinite": complete_psd,
        "estimate": pair_eig[0] if pair_eig else (eig[0] if eig else None),
        "effect_size": None,
        "confidence_interval": None,
        "p_value": None,
        "test_performed": False,
        "adjustment": "none; descriptive only (no hypothesis test requested)",
        "interpretation": (
            f"{scope}；{len(numeric)} 列完整样本 n={len(complete)}。"
            f"逐对相关矩阵最小特征值 {fmt(pair_eig[0] if pair_eig else None)}，"
            f"{pca}；"
            f"完整案例相关矩阵最小特征值 {fmt(eig[0] if eig else None)}，"
            f"{psd_label(complete_psd)}。"
            "逐对矩阵即使每个元素可算，也可能不半正定或与完整案例口径不同；仅描述，不检验。"
        ),
    }]
    result["descriptive"] = {
        "overall": {f: describe_numeric([r[f] for r in rows if r.get(f) is not None],
                                         missing=sum(r.get(f) is None for r in rows)) for f in numeric},
        "complete_case_n": len(complete),
    }
    from html import escape
    if matrix and not same_rows:
        idx = {name: i for i, name in enumerate(numeric)}
        changes = []
        for p in pairwise:
            a, b = p["pair"]
            if p["pearson_r"] is None:
                continue
            r = matrix[idx[a]][idx[b]]
            p["complete_minus_pairwise_r"] = r - p["pearson_r"]
            p["sign_reversal"] = r * p["pearson_r"] < 0 and min(abs(r), abs(p["pearson_r"])) > 1e-12
            changes.append(p)
        if changes:
            largest = max(changes, key=lambda p: abs(p["complete_minus_pairwise_r"]))
            a, b = largest["pair"]
            result["results"][0]["interpretation"] += (
                f" 改用完整案例后，可比较的 {len(changes)} 对中有 {sum(p['sign_reversal'] for p in changes)} 对反向"
                f"（|r|≤1e-12 视为零）。绝对变化最大的一对为 {a} 与 {b}，"
                f"n 从 {largest['n']} 变为 {len(complete)}，r 从 {fmt(largest['pearson_r'])} 变为 "
                f"{fmt(matrix[idx[a]][idx[b]])}。这是样本选择敏感性描述，不能据此判定缺失机制。")
    pad = 30 + 14 * max(map(len, numeric))
    size = pad + 72 * len(numeric) + 16
    svg = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{size}" height="{size}" font-family="sans-serif" font-size="13">',
           '<rect width="100%" height="100%" fill="white"/>',
           '<text x="10" y="18">Pearson r</text>']
    for i, name in enumerate(numeric):
        mid = pad + 72*i + 36
        label = escape(str(name))
        svg.extend([f'<text x="{pad-10}" y="{mid+5}" text-anchor="end">{label}</text>',
                    f'<text transform="translate({mid+5},{pad-10}) rotate(-90)">{label}</text>'])
        for j, r in enumerate(pair_matrix[i]):
            x = pad + 72*j
            color = "#cccccc" if r is None else ("#008ca0" if r >= 0 else "#e07824")
            opacity = .5 if r is None else .65*min(abs(r),1)
            value = "NA" if r is None else f"{r:.3f}"
            svg.append(f'<rect x="{x}" y="{mid-36}" width="71" height="71" fill="{color}" opacity="{opacity}"/>')
            n = counts[frozenset([name, numeric[j]])]
            svg.append(f'<text x="{x+36}" y="{mid-3}" text-anchor="middle">{value}</text>')
            svg.append(f'<text x="{x+36}" y="{mid+16}" font-size="11" text-anchor="middle">n={n}</text>')
    (out / "correlations.svg").write_text("\n".join(svg + ["</svg>"]), encoding="utf-8")
    result["figures"] = ["correlations.svg"]
    binary = [f for f in numeric if types[f] == "binary"]
    if binary:
        result["results"][0]["interpretation"] += (
            "题面指定的二元列 " + "、".join(binary) + " 按清洗表中的 0/1 编码计算，反转一列编码会改变其与其他列相关的符号。")
    undefined = [f for f in numeric if (f, f) not in pair_r]
    if undefined:
        result["results"][0]["interpretation"] += (
            "以下变量有效值不足或方差为零，相关系数未定义：" + "、".join(undefined) + "。")
    result["assumptions"] = [
        {"check": "完整案例", "result": f"{len(numeric)} 个变量同时非缺失 n={len(complete)}", "evidence": f"ID: {complete_ids}"},
        {"check": "逐对矩阵半正定", "result": f"最小特征值={fmt(pair_eig[0] if pair_eig else None)}；{psd_label(pair_psd)}",
         "evidence": "逐对有效 ID: " + "; ".join(f"{p['pair']}={p.get('ids')} r={fmt(p.get('pearson_r'))}" for p in pairwise)},
        {"check": "完整案例矩阵半正定", "result": f"最小特征值={fmt(eig[0] if eig else None)}；{psd_label(complete_psd)}",
         "evidence": "PCA 需要半正定且口径一致的输入矩阵"},
    ]
    result["uncertainty"] = [
        "逐对有效相关矩阵可能不是半正定矩阵，不能直接当作常规 PCA 输入。",
        "完整案例分析可能因缺失产生选择偏倚。" if len(complete) < len(rows) else "所选变量无缺失。",
        "若合并不同亚组，组间均值差异与各组占比会影响总体相关，方向甚至可能与组内相反。"
        "不能据此推断各组内部的关系。需取得可靠分组标签后分层复算，并比较各组样本量与相关方向。",
        "相关不等于因果；仅描述，不做检验，不报告 p 值。",
    ]
    strata = re.search(r"合并(?:不同|各|多个)?(品种|亚组|批次|中心|地区|人群|物种)", question)
    if strata:
        group = strata.group(1)
        extra = [str(f) for f in fields if f != id_field and f not in numeric]
        evidence = ("另有列 " + "、".join(extra) + "，需核实其分层含义" if extra else
                    f"除标识和参与计算的变量外，无独立的{group}标签列")
        result["results"][0]["interpretation"] += (
            f"合并{group}后，{group}间均值差异也会影响相关系数。{evidence}。"
            f"本表未分层，不能据此判断同一{group}内的相关方向。")
    result["change_log"] = ["按原始行计算逐对与完整案例相关，报告每对有效 ID/样本数，并分别检查两种矩阵的半正定性。"]
    return "correlation_matrix"


def regression_summary(rows, columns):
    overall = {}
    for k in columns:
        values = [row[k] for row in rows if row.get(k) is not None]
        overall[k] = describe_numeric(values, missing=len(rows)-len(values))
    return {"overall": overall, "complete_case_n": sum(
        all(row.get(k) is not None for k in columns) for row in rows)}


def fit_multiple(rows, xs, y, result, level, test, ci):
    columns = [y, *xs]
    data = np.array([[row[k] for k in columns] for row in rows
                     if all(row.get(k) is not None for k in columns)], dtype=float)
    n = len(data)
    df = n - len(xs) - 1
    if df <= 0:
        raise ExplicitColumnError("多元回归完整样本不足，残差自由度必须大于零")
    design = np.column_stack([np.ones(n), data[:, 1:]])
    u, singular, vt = np.linalg.svd(design, full_matrices=False)
    if singular[-1] <= singular[0] * max(design.shape) * np.finfo(float).eps:
        raise ExplicitColumnError("设计矩阵秩不足，无法区分各自变量的独立效应")
    inverse = vt.T / singular
    beta = inverse @ (u.T @ data[:, 0])
    residual = data[:, 0] - design @ beta
    if np.linalg.norm(residual) <= np.finfo(float).eps * n * np.linalg.norm(data[:, 0]):
        raise ExplicitColumnError("残差近零，无法可靠估计标准误")
    se = np.linalg.norm(inverse, axis=1) * np.linalg.norm(residual) / math.sqrt(df)
    estimates = []
    for j, x in enumerate(xs, 1):
        b, err = float(beta[j]), float(se[j])
        delta = float(stats.t.ppf((1+level)/2, df)) * err if ci else None
        controls = [k for k in xs if k != x]
        estimates.append(dict(method="OLS", predictor=x, outcome=y, controls=controls,
            n=n, df=df, intercept=float(beta[0]), slope=b, se_slope=err,
            estimand=f"{y} 对 {x} 的偏斜率", test_performed=test,
            t_statistic=b/err if test else None,
            p_value=float(2*stats.t.sf(abs(b/err), df)) if test else None,
            confidence_interval=[b-delta, b+delta] if ci else None,
            confidence_level=level if ci else None, adjustment="逐项推断，未校正多重比较",
            interpretation=f"固定 {', '.join(controls)}，{x} 每增加一个单位，{y} 的条件均值估计变化 {b:.6g} 个单位。完整样本 n={n}，残差自由度 {df}。"
                           + (f"区间为 {level_label(level)} 双侧区间。" if ci else "")))
    total = np.sum((data[:, 0] - data[:, 0].mean())**2)
    for item in estimates:
        item["r_squared"] = float(1 - residual @ residual / total)
    result["results"] = estimates
    result["descriptive"] = regression_summary(rows, columns)
    result["assumptions"] = [dict(check="设计矩阵", result="含截距且满列秩",
        evidence=f"条件数 {singular[0]/singular[-1]:.5g}，因缺失排除 {len(rows)-n} 行")]
    result["uncertainty"].append("常规 t 推断假设线性、独立、同方差及正态误差，须检查残差和影响点。条件关联不能证明因果。")
    return "multiple_linear_regression"


def run_monotone(rows, names, question, result, case):
    from itertools import permutations
    a, b = names
    pairs = [(r[a], r[b]) for r in rows if r.get(a) is not None and r.get(b) is not None]
    n = len(pairs)
    aff = parse_inference_intent(question)["affirmative"]
    test = aff["test"] or aff["pvalue"]
    rho = p = None
    method = "Spearman (average ranks)"
    note = f"{a} 与 {b} 有 {n} 对完整观测，排除 {len(rows)-n} 行。按单调关系目标计算 Spearman 相关，并列取平均秩。"
    if n < 2 or any(len(set(v)) < 2 for v in zip(*pairs)):
        result["errors"].append("完整观测不足或变量为常数，秩相关未定义。")
        note += result["errors"][-1]
    else:
        x, y = (2 * stats.rankdata(v) - (n+1) for v in zip(*pairs))
        dot = np.dot(x, y)
        rho = float(dot / np.sqrt(np.dot(x,x)*np.dot(y,y)))
        direction = "正向" if rho > 0 else "负向" if rho < 0 else "未见净"
        note += f"样本 ρ={fmt(rho)}，{direction}单调关联。"
        if test and question_asserts_any(question, ("单侧", "单尾", "one-sided", "右尾", "左尾")):
            result["errors"].append("单侧请求需另行确认方向，未计算双侧概率。")
        elif test:
            if n <= 8:
                from math import factorial
                total = factorial(n)
                hits = sum(abs(np.dot(x, v)) >= abs(dot) for v in permutations(y))
                method += " exact permutation"
                note += f" 枚举全部配对排列，{hits}/{total} 的 |ρ| 至少与观察值一样大。"
                p = hits / total
            else:
                rng = np.random.default_rng(42)
                hits = sum(abs(np.dot(x, rng.permutation(y))) >= abs(dot) for _ in range(9999))
                p = (hits + 1) / 10000
                method += " Monte Carlo permutation"
                note += " 随机置换 9999 次（种子 42，分子分母各加一），概率为近似值。"
            note += f" 独立性原假设下双侧 p={fmt_p(p)}，检验要求各行独立且可交换。"
            if not re.search(r"α|alpha|显著性水平", question, re.I) and "alpha" not in (case or {}):
                note += (" 若按 α=0.05 判断，数据提供反对独立性的证据。" if p < .05 else " 若按 α=0.05 判断，证据不足以拒绝独立性，不能据此认定没有关联。")
    linear = question_asserts_any(re.sub(r"非线性|non[- ]?linear", "", question, flags=re.I), ("线性相关", "线性关系", "线性关联", "linear correlation", "linear association"))
    extra = []
    if linear and rho is not None:
        r = float(stats.pearsonr(*zip(*pairs))[0])
        contrast = ("两者方向相反" if r*rho < 0 else
                    "至少一个系数为零" if r*rho == 0 else "两者方向一致")
        detail = (f"同一批 {n} 对完整观测的 Pearson r={fmt(r)}，Spearman ρ={fmt(rho)}。"
                  f"{contrast}。线性相关使用原始数值，极端观测到均值的距离会影响结果，"
                  "秩相关只使用排序和并列信息。可检查散点图中的极端点和弯曲趋势。")
        if n >= 4 and (r*rho < 0 or question_asserts_any(question, ("敏感性", "sensitivity"))):
            # Dropping i changes the centered cross-product by n/(n-1) * dx_i * dy_i.
            data = np.asarray(pairs, dtype=float)
            dx, dy = (data - data.mean(axis=0)).T
            i = int(np.argmax(np.abs(dx * dy)))
            rest = np.delete(data, i, axis=0)
            if all(np.ptp(col) > 0 for col in rest.T):
                reduced = float(stats.pearsonr(*rest.T)[0])
                rank_reduced = float(stats.spearmanr(*rest.T)[0])
                detail += (f" 敏感性分析选取对中心化乘积和影响最大的一对（{a}={fmt(data[i,0])}，"
                           f"{b}={fmt(data[i,1])}）。暂去该对后，余下 {n-1} 对的 Pearson r={fmt(reduced)}，"
                           f"Spearman ρ={fmt(rank_reduced)}。"
                           + ("线性方向随之反转。" if reduced*r < 0 else "")
                           + "这是事后诊断，不能据此判定记录有误，主分析保留全部完整观测。")
        extra.append(dict(scope="总体线性关联", n=n, method="Pearson", estimand="Pearson r",
                          estimate=r, pearson_r=r, effect_size={"pearson_r":r}, p_value=None,
                          test_performed=False, confidence_interval=None, confidence_level=None,
                          adjustment="none", interpretation=detail))
        if test or aff["interval"]:
            result["errors"].append("线性部分仅作描述，推断需另行补算并确认多重性处理。")
    if aff["interval"]:
        result["errors"].append("请求的秩相关区间尚需补算。")
    result["results"] = [dict(scope="总体", n=n, method=method, estimand="Spearman rho",
        estimate=rho, rho=rho, effect_size={"spearman_rho":rho}, p_value=p,
        test_performed=p is not None, adjustment="none", confidence_interval=None,
        confidence_level=None, interpretation=note)] + extra
    result["uncertainty"].append("秩相关不表示原始单位上的变化率，也不能证明因果或排除非单调关系。")
    result["change_log"] = ["仅用两列均非缺失的行计算平均秩。"]
    return "spearman"


def scoped_pearson(rows, numeric, result, group=None, test=True, pooled=False):
    if group and pooled:
        pearson_pair(rows, numeric, result, "总体", test)
    if group:
        missing = sum(row.get(group) is None for row in rows)
        result["uncertainty"].append(f"按 {group} 分组，排除组别缺失 {missing} 行。组内相关不能用于判断组间相关强度是否不同。")
        for label in unique_levels(rows, group):
            subset = [row for row in rows if row.get(group) is not None and str(row[group]) == label]
            pearson_pair(subset, numeric, result, f"{group}={label}", test)
    else:
        pearson_pair(rows, numeric, result, "总体", test)
    if test:
        result["uncertainty"].append("Pearson 双侧检验假定观测独立、近似二元正态。各项 p 值未作多重校正。")


def pearson_pair(rows, numeric, result, scope, test):
    x, y = numeric
    pairs = [(row[x], row[y]) for row in rows
             if row.get(x) is not None and row.get(y) is not None]
    n = len(pairs)
    note = f"{scope} {x} 与 {y} 共 {n} 对完整观测，排除 {len(rows)-n} 行。"
    r = p = None
    if n >= (3 if test else 2) and all(len(set(col)) > 1 for col in zip(*pairs)):
        r, p = map(float, stats.pearsonr(*zip(*pairs)))
    if r is None or not np.isfinite([r, p]).all():
        r = p = None
        note += "Pearson 相关无法可靠估计，请核对完整对数、常数列与数值精度。"
        result["errors"].append(note)
    else:
        if not test:
            p = None
        note += f"Pearson r={fmt(r)}" + (f"，双侧 p={fmt_p(p)}。" if test else "，仅描述样本线性关联。")
        if n == 2:
            note += "只有两对观测，非恒定时绝对相关必为 1，无法判断稳定性。"
        note += ("总体线性关联可能受组间差异影响，不能推断组内方向或因果。" if scope == "总体" else "组内线性关联不能证明因果。")
    result["results"].append(dict(scope=scope+"线性关联", variables=numeric, n=n,
        method="Pearson", estimand="Pearson r", estimate=r, pearson_r=r,
        effect_size={"pearson_r":r}, p_value=p, test_performed=p is not None,
        confidence_interval=None, confidence_level=None, adjustment="none",
        interpretation=note))


def unit_change_roles(question, numeric, units=None):
    """Bind both variables in an affirmative per-unit mean change question."""
    if len(numeric) != 2 or re.search(r"(?:不要|不|无需|不必|禁止|勿)\s*(?:做|进行|拟合|使用)?\s*(?:线性)?回归", question):
        return []
    roles = []
    physical = r"(?:°C|℃|摄氏度|[kMGmunμµ]?(?:Pa|Hz|W|V|m|g|L|s|N|J|K))"
    for clause in re.split(r"[。；;！!？?\n]", question):
        for x, y in itertools.permutations(numeric):
            pattern = (r"(?:^|[，,])\s*(?:请问|当|若|请估计|请计算)?" + re.escape(x)
                       + r"\s*每(?:增加|升高|提高|上升)\s*(?:一|1)\s*(?P<xu>个?单位|" + physical + r")(?:时)?\s*[，,]?\s*"
                       + re.escape(y) + r"\s*(?:的)?平均(?:会)?(?:变化|增加|改变)(?:量)?(?:[为是]?多少)?\s*(?P<yu>" + physical + r")?\s*(?=$|[，,])")
            match = re.search(pattern, clause)
            if match:
                if units is not None and match["yu"] and "单位" not in match["xu"]:
                    units[(x,y)] = (match["xu"], match["yu"])
                roles.extend([(x, "自变量"), (y, "因变量")])
    return roles


def run_correlation_regression(rows, fields, types, question, result, out, level=0.95,
                                   level_explicit=False, case=None, require_pair=False):
    numeric = numeric_columns(fields, types)
    if len(numeric) < 2:
        raise ValueError("fewer than two numeric variables")
    q = question.lower()
    metadata = ID_NAMES | {"batch", "import_batch", "row_number"}
    # For this branch, identify a likely grouping field if question mentions groups/overall.
    group_field = None
    for f in fields:
        if f.lower() in metadata:
            continue
        if types.get(f) in ("categorical", "binary", "string"):
            if 2 <= len(unique_levels(rows, f)) <= 12:
                group_field = f
                break
    outcome_keywords = ("strength", "response", "outcome", "target", "yield",
                        "score", "quality", "price", "reading", "value")
    ordered = sorted(enumerate(numeric), key=lambda item: (-field_match_score(item[1], q), item[0]))
    y_name = None
    for idx, field in ordered:
        if any(token in field.lower() for token in outcome_keywords):
            y_name = field
            break
    if y_name is None:
        y_name = numeric[1] if len(numeric) > 1 else numeric[0]
    selection = column_selection_metadata(case, fields, types, rows, question)
    if selection:
        if selection["group"]["source"] == "explicit":
            group_field = selection["group"]["resolved"]
        if selection["outcome"]["source"] != "heuristic":
            y_name = selection["outcome"]["resolved"]
    x_name = resolve_explicit_column(case, "predictor_column", fields, types, rows, "predictor")
    fixed_y = bool(selection and selection["outcome"]["source"] != "heuristic")
    requested_x = (case or {}).get("predictor_column")
    boundary = r"(?:^|[，。；,;、\s])"
    name = r"""[`'"]?([^\W\d]\w*?)[`'"]?"""
    role_name = r"(自变量|因变量)"
    sep = r"\s*(?:、|和|与|及|,|，|\+|\band\b)\s*"
    # List members must be actual columns. A following role clause is not a member.
    choices = "|".join(re.escape(k) for k in sorted(numeric, key=len, reverse=True))
    item = r"""[`'"]?(?i:""" + choices + r""")[`'"]?"""
    sequence = "(" + item + "(?:" + sep + item + ")+)"
    lists = re.findall(boundary + r"(?:以|用|使用|将)\s*" + sequence +
                       r"\s*(?:作为|设为|为)\s*自变量", question)
    lists += re.findall(boundary + r"自变量\s*(?:为|是|[:：=])\s*" + sequence, question)
    member = r"(?:^|" + sep + ")(" + item + r")(?=$|" + sep + ")"
    specs = [re.findall(member, value) for value in lists]
    if "predictor_columns" in (case or {}):
        specs.append(case["predictor_columns"])
    xs = []
    for spec in specs:
        if not isinstance(spec, list) or not spec or not all(isinstance(k,str) and k.strip() for k in spec):
            raise ExplicitColumnError("predictor_columns 需要非空列名列表")
        resolved = [resolve_explicit_column({"predictor_column": k.strip("`'\"")}, "predictor_column",
                                            fields, types, rows, "predictor") for k in spec]
        if len(set(resolved)) != len(spec) or any(k not in numeric for k in resolved):
            raise ExplicitColumnError("自变量须为不同的数值列")
        if xs and set(xs) != set(resolved):
            raise ExplicitColumnError("题面与指定自变量列表冲突")
        xs = resolved
    if len(xs) == 1:
        if x_name and x_name != xs[0]:
            raise ExplicitColumnError("自变量指定冲突")
        x_name = xs[0]
    if len(xs) < 2 and re.search(r"多元(?:线性)?回归|multiple (?:linear )?regression", q):
        raise ExplicitColumnError("多元回归需明确 predictor_columns 和 outcome_column")
    roles = re.findall(boundary + r"(?:以|用|使用|将)\s*" + name +
                       r"\s*(?:作为|设为|为)\s*" + role_name, question)
    prefix = boundary + role_name + r"\s*(?:为|是|[:：=])\s*" + name + r"(?=$|[，。；,;、\s])"
    roles.extend((raw, role) for role, raw in re.findall(prefix, question))
    bare = boundary + name + r"\s*(?:作为|设为|为)\s*" + role_name
    for raw, role in re.findall(bare, question):
        if raw.casefold() in {k.casefold() for k in numeric}:
            roles.append((raw, role))
    # Only parse complete, affirmative simple-model clauses.
    for clause in re.split(r"[，。；,;!！?？\n]|\.\s+", question):
        clause = clause.strip().rstrip(".")
        en = re.fullmatch(r"(?:please\s+)?regress\s+" + name + r"\s+on\s+" + name +
                          r"(?:\s+using\s+(?:simple\s+)?linear\s+regression)?", clause, re.I)
        zh = re.fullmatch(r"(?:请|能否|是否可以)?(?:用|使用|利用)\s*" + name +
                          r"\s*预测\s*" + name +
                          r"(?:\s*并(?:报告|给出|计算|输出)\s*(?:回归)?(?:斜率|系数|截距|R²|R2).*)?", clause)
        if en or zh:
            x, y = en.groups()[::-1] if en else zh.groups()
            roles.extend([(x, "自变量"), (y, "因变量")])
    units = {}
    roles.extend(unit_change_roles(question, numeric, units))
    for raw, role in roles:
        if role == "自变量" and raw in lists:
            continue
        key = "predictor_column" if role == "自变量" else "outcome_column"
        field = resolve_explicit_column({key: raw}, key, fields, types, rows, "predictor")
        if field not in numeric:
            raise ExplicitColumnError(f"{role} {raw} 必须是数值列")
        if role == "自变量":
            if x_name is not None and x_name != field:
                raise ExplicitColumnError("指定了不同的自变量，无法确定一元回归模型")
            x_name = field
            requested_x = requested_x or raw
        else:
            if fixed_y and field != y_name:
                raise ExplicitColumnError("指定了不同的因变量")
            fixed_y, y_name = True, field
            result["question_outcome"] = field
    if require_pair and (len(xs) > 1 or not fixed_y or x_name is None):
        raise ExplicitColumnError("请单独明确简单回归的自变量和因变量。")
    if len(xs) > 1:
        if not fixed_y or y_name in xs or (x_name and x_name not in xs):
            raise ExplicitColumnError("请明确独立于自变量列表的因变量，并核对指定列")
        intent = parse_inference_intent(question)
        pos, negated = intent["affirmative"], intent["negated"]
        test = bool(pos["test"] or pos["pvalue"])
        ci = bool(pos["interval"] or (test and not negated["interval"]))
        return fit_multiple(rows, xs, y_name, result, level, test, ci)
    x_candidates = [field for _, field in ordered if field != y_name]
    if x_name is None:
        x_name = x_candidates[0]
    else:
        if x_name not in numeric:
            raise ExplicitColumnError("predictor_column 必须指定数值自变量")
        if x_name == y_name:
            if fixed_y:
                raise ExplicitColumnError("predictor_column 与结果列相同")
            if len(x_candidates) != 1:
                raise ExplicitColumnError("自变量与推定结果列冲突，请指定 outcome_column")
            y_name = x_candidates[0]
        result["predictor_selection"] = dict(requested=requested_x, resolved=x_name,
                                             outcome=y_name, source="explicit" if _explicit_hint_present(case, "predictor_column") else "question")
    # Resolve a named conditional mean only for an unambiguous two-column model.
    mean_target = re.compile(r"预测(?:均分|均值|平均值)|均值响应|平均响应|响应均值|条件均值")
    # Expand numeric lists only when they share a single predictor and unit.
    number = r"[+-]?(?:\d+(?:\.\d+)?|\.\d+)(?:[eE][+-]?\d+)?"
    sep = r"\s*(?:、|以及|和|与)\s*"
    names = [re.escape(x_name)]
    label = re.search(r"([\u4e00-\u9fff]+)\s+" + re.escape(x_name)
                      + r"\s*[（(]([^（）()]+)[）)]\s*(?:作为|为)自变量", question)
    if label:
        names.append(r"[\u4e00-\u9fff]{2,}?")
    def expand_values(m):
        term, values, unit = m.groups()
        if term.casefold() != x_name.casefold() and not (
                label and label[1].endswith(term) and unit == label[2]
                and not re.search(re.escape(term) + r"\s+" + re.escape(y_name), question)):
            return m[0]
        return "当" + "、".join(x_name + "=" + v + unit for v in re.split(sep, values)) + "时"
    point_question = re.sub(
        r"(?:当|在|对于)\s*(" + "|".join(names) + r")\s*(?:分别)?(?:为|=|＝|取值)\s*("
        + number + r"(?:" + sep + number + r")+)\s*([A-Za-zμµ°%/\u4e00-\u9fff]*?)(?:时|的[\u4e00-\u9fff]{1,6}(?=，))",
        expand_values, question, flags=re.I)
    # Join only adjacent point/response phrases within one sentence.
    point_question = re.sub(
        r"((?:当|在)[^，。；;！？]*?时)\s*，\s*(?=[^，。；;！？]*?(?:" + mean_target.pattern + "))",
        r"\1", point_question)
    point_question = re.sub(
        r"(" + mean_target.pattern + r")\s*，\s*(?:并|再)?(?:给出|报告|计算)?其(?=\s*(?:双侧)?\s*(?:\d+(?:\.\d+)?[%％])?\s*置信区间)",
        r"\1及其", point_question)
    clauses = [part for part in re.split(r"[，。；;！？]", point_question)
               if not re.search(r"不要|无需|不(?:做|用|求|必|预测|给出|报告)", part)]
    point_intervals = []
    for clause in clauses:
        if (mean_target.search(clause) or re.search(r"平均\w{1,10}的\s*(?:\d+%\s*)?置信区间.*预测区间", clause)) and "置信区间" in clause and "斜率" not in clause:
            point_intervals.append(("mean_confidence_interval", "条件均值置信区间", 0))
        if "预测区间" in clause:
            point_intervals.append(("prediction_interval", "单个新观测预测区间", 1))
    # Expand a shared request before matching individual predictor assignments.
    def point_clauses():
        for clause in clauses:
            group = re.search(r"(当|在)([^时]+)时", clause)
            if group:
                items = re.split(r"\s*(?:、|和|以及|与)\s*(?=" + re.escape(x_name)
                                 + r"\s*(?:为|=|＝|取值))", group[2], flags=re.I)
                if len(items) > 1:
                    for item in items:
                        yield clause[:group.start(2)] + item + clause[group.end(2):]
                    continue
            yield clause

    points = []
    for clause in point_clauses():
        if not (mean_target.search(clause) or "预测区间" in clause or
                (point_intervals and re.search(r"(?:当|在).*时\s*$", clause))):
            continue
        if not re.search(r"(?:为|=|＝|取值)\s*\S+.*时", clause):
            continue
        match = re.search(r"(?:以及|当|在|求|给出|计算|、|^)\s*([\w]+?)\s*(?:为|=|＝|取值)\s*"
                          r"([+-]?(?:\d+(?:\.\d+)?|\.\d+)(?:[eE][+-]?\d+)?)\s*"
                          r"([A-Za-zμµ°%\u4e00-\u9fff/]*?)\s*时", clause)
        if not match or len(numeric) != 2 or not math.isfinite(float(match[2])):
            result["errors"].append("请核对预测点的变量、数值和单位。")
            continue
        alias, value, unit = match.groups()
        xu, yu = units.get((x_name, y_name), ("", ""))
        def declared(term):
            return set(re.findall(re.escape(term) + r"\s*[（(]([^()（）]+)[）)]", question))
        def matches_predictor(term):
            labels = declared(term)
            if len(labels) != 1:
                return False
            suffix = "_" + next(iter(labels)).replace("克","g").replace("升","L").replace("/","_")
            return x_name.endswith(suffix) and not y_name.endswith(suffix)
        pairs_named = re.findall(r"(?:^|[，。；？])\s*(?:以|用)(\w+?)预测(\w+)(?=[，。；？])", question)
        xlabels, ylabels = declared(x_name), declared(y_name)
        aliases = {x_name.casefold()}
        for source, target in pairs_named:
            if (source == x_name or matches_predictor(source)) and target != x_name and source != y_name:
                aliases.add(source.casefold())
                xlabels.update(declared(source))
                ylabels.update(declared(target))
        metadata = (case or {}).get("units")
        if not isinstance(metadata, dict):
            metadata = {}
        for labels, column, prior in ((xlabels, x_name, xu), (ylabels, y_name, yu)):
            labels.update(u.strip() for u in (prior, metadata.get(column)) if isinstance(u, str) and u.strip())
        if alias.casefold() not in aliases:
            result["errors"].append("预测点与模型列无法唯一对应，请指定实际列名。")
            continue
        if unit:
            xlabels.add(unit)
        if len(xlabels)>1 or len(ylabels)>1 or unit.startswith(("e","E")):
            result["errors"].append("预测点单位冲突或数值格式不明，未换算。")
            continue
        xu, yu = next(iter(xlabels), ""), next(iter(ylabels), "")
        if xu and yu:
            units[x_name, y_name] = (xu, yu)
        points.append((float(value), xu, yu))
    if point_intervals and not points:
        result["errors"].append("未定位区间对应的预测点，请明确自变量及其取值。")
    if point_intervals and re.search(r"单侧|单边", question):
        result["errors"].append("指定点仅支持双侧区间，请核实单侧要求。")
        point_intervals.clear()
    corr_intent = parse_inference_intent(question)
    aff = corr_intent["affirmative"]
    neg = corr_intent["negated"]
    pos_test = bool(aff["test"] or aff["pvalue"])
    pos_ci = bool(aff["interval"])
    neg_test = bool((neg["test"] or neg["pvalue"]) and not pos_test)
    neg_ci = bool(neg["interval"] and not pos_ci)
    want_test = bool(pos_test or (pos_ci and not neg_test))
    want_ci = bool((pos_ci or want_test or question_asserts_any(question, ("不确定性",))) and not neg_ci)
    want_inference = want_test or want_ci
    def fit(subset, label):
        pairs = [(r[x_name], r[y_name]) for r in subset
                 if r.get(x_name) is not None and r.get(y_name) is not None]
        x = np.asarray([p[0] for p in pairs], dtype=float)
        y = np.asarray([p[1] for p in pairs], dtype=float)
        n = len(x)
        if n < 2 or np.std(x) == 0 or np.std(y) == 0:
            return {"scope": label, "n": n, "estimand": f"{y_name} 对 {x_name} 的 Pearson 相关与回归斜率",
                    "pearson_r": None, "slope": None, "intercept": None, "p_value": None,
                    "confidence_interval": None, "adjustment": "none; descriptive only; estimate unavailable",
                    "test_performed": False, "interpretation": f"{label} 样本不足或方差为零，无法估计。"}
        # Shift before averaging so large origins do not dominate the fit.
        dx, dy = x - x[0], y - y[0]
        mx, my = dx.mean(), dy.mean()
        xc, yc = dx - mx, dy - my
        r, _ = stats.pearsonr(xc, yc)
        sxx = np.dot(xc, xc)
        slope = np.dot(xc, yc) / sxx
        intercept = (y[0] + my) - slope * (x[0] + mx)
        resid = yc - slope * xc
        # Roundoff can leave tiny residuals on a perfect line. Only an
        # exact check on the stored observations can discard them.
        if want_inference and abs(r) > 0.999999 and np.any(resid):
            from fractions import Fraction
            x0, y0 = Fraction(float(x[0])), Fraction(float(y[0]))
            k = int(np.argmax(np.abs(dx)))
            gradient = (Fraction(float(y[k])) - y0) / (Fraction(float(x[k])) - x0)
            if all(Fraction(float(v)) - y0 == gradient * (Fraction(float(u)) - x0)
                   for u, v in zip(x, y)):
                slope, intercept = float(gradient), float(y0 - gradient * x0)
                resid.fill(0)
        df = n - 2
        se_slope = None
        slope_ci = None
        p_slope = None
        if (want_test or want_ci) and df > 0 and sxx > 0:
            se_slope = math.sqrt(np.sum(resid ** 2) / df / sxx)
            if want_ci:
                slope_ci = confidence_interval_t(float(slope), se_slope, df, level)
            if want_test:
                p_slope = float(2 * stats.t.sf(abs(slope / se_slope), df)) if se_slope > 0 else None
        # Same two-sided null in simple OLS with intercept. Using the
        # residual-based statistic avoids cancellation when |r| rounds to 1.
        ci_text = ""
        if slope_ci:
            lo, hi = slope_ci
            digits = interval_digits(lo, hi)
            ci_text = f"[{fmt(lo, digits)}, {fmt(hi, digits)}]"
        r2 = float(r * r)
        if want_inference and (df <= 0 or not se_slope or not math.isfinite(se_slope)):
            method = "Descriptive OLS with intercept"
            adjustment = "none"
            slope_ci = p_slope = None
            interpretation = f"{label}：n={n}，残差自由度={df}，残差自由度不足或斜率标准误不可用，无法进行常规 t 推断。"
        elif want_test and want_ci:
            method = "Pearson correlation and ordinary least squares with intercept"
            adjustment = "none; one regression slope"
            interpretation = (
                f"{label}：n={n}，Pearson r={fmt(r)}，R²={fmt(r2)}，含截距斜率={fmt(slope)}"
                + (f"，斜率 {level_label(level)} 区间 {ci_text}" if slope_ci else "，未做假设检验/未报告 p 值")
                + "；相关不等于因果，总体相关可能与组内方向相反（分层/聚合差异）。"
            )
        elif want_test and not want_ci:
            method = "Pearson correlation and ordinary least squares with intercept (slope interval omitted by explicit request)"
            adjustment = "none; one regression slope; interval omitted by explicit request"
            interpretation = (
                f"{label}：n={n}，Pearson r={fmt(r)}，R²={fmt(r2)}，含截距斜率={fmt(slope)}，"
                f"回归斜率双侧 p={fmt_p(p_slope)}，相关 p={fmt_p(p_slope)}；"
                "题面明确不报告区间，因此 confidence_interval 为 null（不适用）；"
                "相关不等于因果，总体相关可能与组内方向相反（分层/聚合差异）。"
            )
        elif want_ci and not want_test:
            method = "Descriptive Pearson correlation and ordinary least squares with intercept (explicit slope interval only; no hypothesis test)"
            adjustment = "none; descriptive only with explicitly requested slope interval; no hypothesis test"
            interpretation = (
                f"{label}：n={n}，Pearson r={fmt(r)}，R²={fmt(r2)}，含截距斜率={fmt(slope)}，"
                f"按显式要求报告斜率 {level_label(level)} 区间 {ci_text}；"
                "题面禁止或未要求假设检验，因此 p 值为 null（不适用）；"
                "相关不等于因果，总体相关可能与组内方向相反（分层/聚合差异）。"
            )
        else:
            method = "Descriptive Pearson correlation and ordinary least squares with intercept (no hypothesis test requested)"
            adjustment = "none; descriptive only; no separate hypothesis test"
            interpretation = (
                f"{label}：n={n}，Pearson r={fmt(r)}，R²={fmt(r2)}，含截距斜率={fmt(slope)}"
                + "，未做假设检验/未报告 p 值"
                + "；相关不等于因果，总体相关可能与组内方向相反（分层/聚合差异）。"
            )
        if slope_ci and p_slope is not None:
            interpretation += f" 斜率双侧 p={fmt_p(p_slope)}（df={df}）。"
            if question_asserts_any(question, ("pearson", "皮尔逊")) and pos_test:
                interpretation += (f" Pearson 相关双侧 p={fmt_p(p_slope)}。同一批完整观测的含截距一元回归中，"
                                   "零相关与零斜率的常规双侧检验给出相同的 p 值，不能算作两份独立证据。")
        interpretation += (f" 在观测范围内，{x_name} 每增加 1 个单位，{y_name} 的拟合均值"
                           f"变化 {fmt(slope)} 个单位。截距={fmt(intercept)}。")
        if (x_name, y_name) in units:
            xu, yu = units[x_name, y_name]
            if "/" in xu:
                xu = f"({xu})"
            interpretation += f" 按题给单位，斜率为 {fmt(slope)} {yu}/{xu}。"
            if slope_ci:
                interpretation += f" {100*level:g}%" + f"置信区间 [{fmt(slope_ci[0])}, {fmt(slope_ci[1])}] {yu}/{xu}。"
        interpretation += (f" 样本内线性拟合解释了约 {100*r2:.2f}% 的响应变异，"
                           "不能保证新样本或观测范围外的预测精度。小样本和选择性缺失可能影响估计。")
        if se_slope and fmt(r2) == "1":
            interpretation += " R² 显示为 1 是舍入结果，残差仍非零。"
        res = {
            "scope": label,
            "n": n,
            "estimand": f"{y_name} 对 {x_name} 的 Pearson 相关与含截距回归斜率",
            "method": method,
            "pearson_r": float(r),
            "r_squared": r2,
            "slope": float(slope),
            "intercept": float(intercept),
            "effect_size": {"pearson_r": float(r), "r_squared": r2, "slope": float(slope)},
            "estimate": float(slope),
            "estimate_parameter": "slope",
            "df": df,
            "confidence_interval_parameter": "slope" if slope_ci else None,
            "se_slope": float(se_slope) if se_slope is not None else None,
            "p_value": p_slope if want_test else None,
            "correlation_p_value": p_slope,
            "confidence_interval": slope_ci if want_ci else None,
            "confidence_level": level if slope_ci else None,
            "test_performed": p_slope is not None,
            "adjustment": adjustment,
            "hypothesis_test": ("regression slope t-test" if want_test else
                                ("slope interval only; no hypothesis test" if want_ci else
                                 "none; descriptive only, no separate test")),
            "direction": "正相关" if r > 0 else ("负相关" if r < 0 else "无线性相关"),
            "interpretation": interpretation,
        }
        for value, xu, yu in points:
            mean = float(y[0] + (my + slope * ((value - x[0]) - mx)))
            if not math.isfinite(mean):
                result["errors"].append("预测值超出数值范围。")
                continue
            outside = not (min(x) <= value <= max(x))
            res.setdefault("mean_predictions", []).append(dict(
                predictor=x_name, outcome=y_name, x=value, x_unit=xu, mean=mean,
                y_unit=yu, extrapolation=outside, observed_range=[float(min(x)), float(max(x))]))
            res["interpretation"] += (f" {x_name}={fmt(value)} {xu} 时，{y_name} 的预测均值为 {fmt(mean)} {yu}。"
                                      + ("该点超出观测范围，属于外推。" if outside else "该均值不代表单个样本的实际观测值。"))
            if point_intervals:
                if df <= 0 or not np.any(resid):
                    result["errors"].append(f"{label} 残差自由度或方差不足，无法估计指定点区间。")
                    continue
                point = res["mean_predictions"][-1]
                h = 1/n + float(((value - x[0]) - mx)**2 / sxx)
                mse = float(resid @ resid / df)
                point.update(confidence_level=level, df=df, leverage=h, residual_variance=mse)
                for key, title, extra in dict.fromkeys(point_intervals):
                    bounds = confidence_interval_t(mean, math.sqrt(mse * (h + extra)), df, level)
                    if not all(v is not None and math.isfinite(v) for v in bounds):
                        result["errors"].append(title + "超出计算范围。")
                        continue
                    point[key] = bounds
                    res["interpretation"] += f" {level_label(level)} 双侧{title} [{fmt(bounds[0])}, {fmt(bounds[1])}] {yu}。"
                res["interpretation"] += " 区间假设线性关系及独立、同方差的正态误差。"
                if "prediction_interval" in point:
                    res["interpretation"] += "单次预测还计入新观测自身的随机波动。"
        if p_slope == 0:
            res["p_value_note"] = fmt_p(p_slope)
        if p_slope is not None and "alpha" in result:
            alpha = result["alpha"]
            reject = p_slope < alpha
            res.update(alpha=alpha, reject_null=reject)
            verdict = ("拒绝斜率为零的原假设" if reject else
                       "未拒绝斜率为零的原假设，不能据此排除线性关联")
            res["interpretation"] += f" 按单项双侧检验 α={alpha:g}，{verdict}。"
            if slope_ci and not math.isclose(level, 1-alpha):
                res["interpretation"] += (f" {level_label(level)} 双侧区间对应 α={1-level:g}，"
                                          f"本次检验按未舍入的 p 值与 α={alpha:g} 比较。")
        if want_inference and not slope_ci and p_slope is None:
            res["hypothesis_test"] = "unavailable"
        elif want_test and not want_ci:
            res["confidence_interval_note"] = "confidence interval omitted by explicit request"
        if slope_ci and not want_test:
            res["p_value_note"] = "p value omitted because the question forbids or omits hypothesis tests"
        return res
    results = [fit(rows, "总体")]
    if group_field and any(token in q for token in ("各组", "组内", "group", "strata", "分层")):
        for group_label in unique_levels(rows, group_field):
            results.append(fit([r for r in rows if str(r.get(group_field)) == group_label], f"组 {group_label}"))
    result["results"] = results
    for row in results:
        if row.get("slope") is None or (want_test and not row["test_performed"]) or (want_ci and not row["confidence_interval"]):
            result["errors"].append(row["scope"] + "：无法完整估计所请求的回归结果")
    result["descriptive"] = regression_summary(rows, [x_name, y_name])
    result["assumptions"] = [
        {"check": "线性/相关", "result": "Pearson r 与加截距 OLS 斜率均假设近似线性关系", "evidence": "描述统计与散点形状需人工核对"},
        {"check": "分层结构", "result": f"检测到分组字段 {group_field}" if group_field else "未检测到分组字段",
         "evidence": "总体与组内方向可能不同，不能由总体相关推断组内趋势"},
    ]
    result["uncertainty"] += [
        "相关为零不能排除非线性关系；需结合散点/残差判断。",
        "观察性相关与回归不能单独支持因果解释。",
        "不同范围的人群/分组可能产生 Simpson 悖论；总体与组内结果须分开报告。",
    ]
    result["change_log"] = ["按原始观测计算总体及各组 Pearson r 与加截距 OLS 斜率；原始数据用于尺度变换复核。"]
    return "correlation_regression"


def slope_sensitivity(rows, fields, types, question, result, out, case, info):
    """Keep the primary test unresolved. Only alpha varies across scenarios."""
    if (not info.get("thresholds") or len(numeric_columns(fields, types)) != 2
            or not question_asserts_any(question, ("双侧", "双尾", "two-sided"))
            or case.get("alternative", "two-sided") != "two-sided"
            or re.search(r"单侧|单尾|左尾|右尾|one[- ](?:sided|tailed)|配对|独立组|多重|校正", question, re.I)):
        return
    fit = dict(errors=[], uncertainty=[])
    level = info["explicit_ci"]
    try:
        mode = run_correlation_regression(rows, fields, types, question, fit, out,
                                          level=level or .95, case=case)
    except ExplicitColumnError:
        return
    if mode != "correlation_regression" or fit["errors"] or len(fit["results"]) != 1:
        return
    row = fit["results"][0]
    p = row["p_value"]
    if p is None or not math.isfinite(p):
        return
    decisions = [dict(alpha=a, reject_null=p < a) for a in info["thresholds"]]
    text = (f"显著性水平冲突，主判定待确认。仅作敏感性分析，{row['estimand']}，"
            f"完整样本 n={row['n']}，含截距 OLS 斜率={row['slope']:.7g}，双侧 p={fmt_p(p) if p == 0 else format(p, '.8g')}。")
    sensitivity = dict(estimand=row["estimand"], n=row["n"], slope=row["slope"],
                       alternative="two-sided", p_value=p, decisions=decisions)
    if "p_value_note" in row:
        sensitivity["p_value_note"] = row["p_value_note"]
    if level and row["confidence_interval"]:
        lo, hi = row["confidence_interval"]
        sensitivity.update(confidence_level=level, confidence_interval=[lo, hi])
        text += f"指定的 {level_label(level)} 双侧斜率区间为 [{lo:.7g}, {hi:.7g}]。"
    for item in decisions:
        verdict = "拒绝" if item["reject_null"] else "未拒绝"
        text += f"若预设 α={item['alpha']:g}，{verdict}斜率为零的原假设。"
    result["alpha_sensitivity"] = sensitivity
    result["results"][0]["interpretation"] = text + "请核对预设水平，不能按结果事后选取。"


def run_descriptive(rows, fields, types, result, question="", level=0.95, level_explicit=False):
    numeric = numeric_columns(fields, types)
    result["descriptive"] = {
        "overall": {f: describe_numeric([r[f] for r in rows if r.get(f) is not None],
                                        missing=sum(1 for r in rows if r.get(f) is None))
                    for f in numeric},
        "categorical": {f: describe_category([r[f] for r in rows], missing=sum(1 for r in rows if r.get(f) is None))
                        for f in fields if types.get(f) in ("categorical", "binary")},
    }
    intent = parse_inference_intent(question)
    aff = intent["affirmative"]
    neg = intent["negated"]
    want_ci = bool(aff["interval"])
    reject_test = bool((neg["test"] or neg["pvalue"]) and not (aff["test"] or aff["pvalue"]))
    descriptive_only = bool(aff["descriptive_only"])
    include_ci = want_ci or not (reject_test or descriptive_only)
    results = []
    for f in numeric:
        vals = [r[f] for r in rows if r.get(f) is not None]
        desc = describe_numeric(vals)
        ci = mean_ci(vals, level) if (include_ci and len(vals) >= 2) else ([None, None] if include_ci else None)
        if include_ci:
            entry = {
                "estimand": f"{f} 的均值与分布",
                "method": "Descriptive statistics; t interval for mean only",
                "n": len(vals),
                "estimate": desc["mean"],
                "effect_size": None,
                "confidence_interval": ci,
                "confidence_level": level,
                "p_value": None,
                "adjustment": "none; descriptive only",
                "interpretation": (
                    f"{f}: n={len(vals)}，均值={fmt(desc['mean'])}，标准差={fmt(desc['sd'])}，"
                    f"中位数={fmt(desc['median'])}，IQR={fmt(desc['iqr'])}；"
                    f"均值 {level_label(level)} 区间 [{fmt(ci[0])}, {fmt(ci[1])}]（仅描述，未做假设检验）。"
                ),
            }
        else:
            entry = {
                "estimand": f"{f} 的均值与分布",
                "method": "Descriptive statistics only; no interval or hypothesis test requested",
                "n": len(vals),
                "estimate": desc["mean"],
                "effect_size": None,
                "confidence_interval": None,
                "confidence_level": None,
                "p_value": None,
                "test_performed": False,
                "adjustment": "none; descriptive only; no separate hypothesis test",
                "confidence_interval_note": "interval omitted: descriptive-only or negated test request",
                "interpretation": (
                    f"{f}: n={len(vals)}，均值={fmt(desc['mean'])}，标准差={fmt(desc['sd'])}，"
                    f"中位数={fmt(desc['median'])}，IQR={fmt(desc['iqr'])}；"
                    "题面仅要求描述统计或明确不做推断检验，未报告均值区间（不适用）。"
                ),
            }
        results.append(entry)
    result["results"] = results
    result["assumptions"] = [{"check": "设计识别", "result": "未匹配到明确的组间/配对/列联/相关设计",
                             "evidence": "脚本按描述统计输出；调用方须根据题面补充相应推断"}]
    result["uncertainty"].append("未识别到明确推断设计；当前结果仅覆盖描述统计，不能冒充已完成的推断分析。")
    if not include_ci:
        result["uncertainty"].append("题面仅要求描述统计或明确不做推断检验且未请求区间，因此均值置信区间为 null（不适用），报告不展示区间。")
    result["change_log"] = ["按清洗后的有效值输出描述统计；未对未识别设计强行套用检验。"
                            + ("按题面区间意图门控均值区间：仅描述/否定检验且未请求区间时不输出区间。"
                               if not include_ci else "")]
    return "descriptive"


_FLAG_FIELDS = {"flag", "qc_flag", "review_flag", "标记", "复核标记", "质量标记"}
_SINGLE_TTEST_TOKENS = (
    "单样本 t 检验", "单样本t检验", "单样本 t-test", "单样本t-test",
    "单样本 t test", "单样本t test", "单样本检验", "单组 t 检验",
    "one-sample t-test", "one-sample t test", "one sample t-test",
    "one sample t test", "single-sample t-test", "single-sample t test",
    "single sample t test",
)
_NULL_MEAN_RAW = r"[-+]?(?:\d|\.\d)[0-9A-Za-z_.,/+\-%]*"
_NULL_MEAN_STRICT = re.compile(r"^[+-]?(?:\d+(?:\.\d+)?|\.\d+)(?:[eE][+-]?\d+)?$")
_NULL_MEAN_CUE = (
    r"(?:零假设|原假设|null\s*hypothesis|null\s*mean|hypothesi[sz]ed\s*mean|"
    r"假设均值|参照均值|参考均值|参照值|参考值|标称值|reference\s*(?:mean|value)|null\s*value)"
)
_NULL_MEAN_ALPHA_TOKEN = r"[A-Za-z_][A-Za-z0-9_.,/+\-%]*"
_NULL_MEAN_MISSING_WORDS = frozenset({
    "a", "an", "and", "are", "be", "been", "being", "default", "does", "for",
    "given", "if", "is", "missing", "na", "n/a", "nil", "no", "none", "not",
    "null", "of", "or", "provided", "specified", "stated", "tbd", "the", "to",
    "undefined", "unknown", "unspecified", "unset", "was", "were", "whether",
})
_NULL_MEAN_PATTERNS = (
    re.compile(
        r"(?:零假设|原假设|null\s*hypothesis|null\s*mean|hypothesi[sz]ed\s*mean|假设均值)"
        r"\s*(?:均值|mean|mu|μ)?\s*(?:为|是|=|:|：|等于)?\s*(?P<v>"
        + _NULL_MEAN_RAW + r")",
        re.IGNORECASE),
    re.compile(
        r"(?:参照均值|参考均值|参照值|参考值|标称值|reference\s*(?:mean|value)|null\s*value)"
        r"\s*(?:为|是|=|:|：|等于)?\s*(?P<v>"
        + _NULL_MEAN_RAW + r")",
        re.IGNORECASE),
    re.compile(
        r"(?:均值|mean|mu|μ)\s*(?:是否\s*(?:为|等于|不等于|不同于|显著不同于|显著高于|显著低于|大于|小于)"
        r"|(?:等于|不等于|不同于|显著不同于|显著高于|显著低于|大于|小于|=)|(?:is|equals?|differs?\s+from|different\s+from))"
        r"\s*(?P<v>" + _NULL_MEAN_RAW + r")",
        re.IGNORECASE),
    re.compile(
        r"(?:是否)\s*(?:为|等于|不同于|显著不同于)\s*(?P<v>"
        + _NULL_MEAN_RAW + r")",
        re.IGNORECASE),
    re.compile(
        r"(?:mu|μ)\s*_?\s*0?\s*=\s*(?P<v>" + _NULL_MEAN_RAW + r")",
        re.IGNORECASE),
    re.compile(
        r"(?:test\s+against|compared\s+(?:with|to)|against)\s*(?:均值|mean)?"
        r"\s*(?:of|为|是|=|:|：)?\s*(?P<v>" + _NULL_MEAN_RAW + r")",
        re.IGNORECASE),
    re.compile(
        r"(?:与|和|跟)\s*(?:均值|mean)?"
        r"\s*(?:为|是|=|:|：)?\s*(?P<v>" + _NULL_MEAN_RAW + r")"
        + r"(?=\s*(?:比较|相比|对比|做|进行|的|，|,|。|;|；|\.|$))",
        re.IGNORECASE),
)
_NULL_MEAN_ALPHA_PATTERNS = (
    re.compile(
        _NULL_MEAN_CUE
        + r"\s*(?:均值|mean|mu|μ)?\s*(?:为|是|等于|=|:|：|is|equals?)\s*(?P<v>"
        + _NULL_MEAN_ALPHA_TOKEN + r")",
        re.IGNORECASE),
)


def single_sample_ttest_requested(question):
    return question_asserts_any(question, _SINGLE_TTEST_TOKENS)


def parse_reference_literal(raw):
    """Strictly parse a whole reference-mean token; never truncate a malformed one."""
    token = str(raw or "").strip()
    while token and token[-1] in ".,":
        token = token[:-1]
    if not token:
        return None, token, "empty"
    if not _NULL_MEAN_STRICT.match(token):
        return None, token, "malformed"
    try:
        value = float(token)
    except (TypeError, ValueError, OverflowError):
        return None, token, "malformed"
    if not math.isfinite(value):
        return None, token, "overflow"
    return value, token, None


def _reference_token_and_snippet(text, match):
    """Attach a whitespace-separated trailing percent sign to the literal token.

    A prompt such as `零假设均值为 15 %` must fail closed as the malformed
    literal `15%`, never be silently read as the valid number `15`.
    """
    raw = match.group("v")
    tail_match = re.match(r"\s*%", text[match.end():])
    if tail_match and not raw.rstrip().endswith("%"):
        raw = raw.rstrip() + "%"
        snippet = text[match.start():match.end() + tail_match.end()].strip()
    else:
        snippet = match.group(0).strip()
    return raw, snippet


def parse_null_mean(question):
    """Extract explicit reference mean, else default 0; malformed literals fail closed."""
    text = str(question or "")
    refs = {}
    for pattern in (*_NULL_MEAN_PATTERNS, *_NULL_MEAN_ALPHA_PATTERNS):
        for match in pattern.finditer(text):
            raw, snippet = _reference_token_and_snippet(text, match)
            if raw.strip(".,").lower() in _NULL_MEAN_MISSING_WORDS:
                continue
            value, token, reason = parse_reference_literal(raw)
            if reason:
                return None, "unresolved", snippet, {"raw": token, "reason": reason}
            refs.setdefault(value, snippet)
    if "标称值" in text and not any("标称值" in v for v in refs.values()):
        if not re.search(r"标称值\s*(?:为|是|=|:|：|等于)?\s*" + _NULL_MEAN_RAW, text):
            return None, "unresolved", "标称值", {"raw": "标称值", "reason": "未识别数值"}
    if len(refs) > 1:
        evidence = " / ".join(refs.values())
        return None, "unresolved", evidence, {"raw": evidence, "reason": "参照均值冲突"}
    if refs:
        return next(iter(refs)), "question", next(iter(refs.values())), None
    return 0.0, "default_zero", None, None


def one_sample_sides(question):
    # Separate the hypothesis from the requested interval before choosing tails.
    tests, intervals = set(), set()
    for clause in re.split(r"[，,。；;]|改做|但", question):
        if re.search(r"不做|不要求|不要|不报告|无需|勿|不进行", clause):
            continue
        for match in re.finditer(r"(单侧|双侧|右侧|左侧)?\s*(?:均值)?置信(下限|上限|区间)", clause):
            side, kind = match.groups()
            if side == "双侧" or (side is None and kind == "区间"):
                intervals.add("two-sided")
            if kind != "区间":
                intervals.add("greater" if kind == "下限" else "less")
            elif side == "单侧":
                intervals.add(None)
        clause = re.sub(r"(?:单侧|双侧|右侧|左侧)?\s*(?:均值)?置信(?:下限|上限|区间)", "", clause)
        if re.search(r"右侧|右尾|均值(?:显著)?(?:大于|高于)|right-tailed", clause, re.I):
            tests.add("greater")
        if re.search(r"左侧|左尾|均值(?:显著)?(?:小于|低于)|left-tailed", clause, re.I):
            tests.add("less")
        if re.search(r"双侧|双尾|均值不等于|two-sided", clause, re.I):
            tests.add("two-sided")
        if re.search(r"单侧|单尾|one-sided", clause, re.I):
            tests.add("one")
    if tests & {"greater", "less"}:
        tests.discard("one")
    if len(tests) > 1 or "one" in tests or len(intervals) > 1 or None in intervals:
        return None, None
    return next(iter(tests), "two-sided"), next(iter(intervals), "two-sided")


def run_one_sample_ttest(rows, fields, types, question, result, out, case=None, level=0.95,
                         level_explicit=False):
    numeric = numeric_columns(fields, types)
    outcome = None
    if numeric:
        if case is not None:
            _, selected_outcome = choose_group_outcome(fields, types, rows, question, case)
            if selected_outcome in numeric:
                outcome = selected_outcome
        if outcome is None:
            numeric.sort(key=lambda f: (-field_match_score(f, question),))
            outcome = numeric[0]
    if not outcome:
        raise ValueError("one-sample t-test requires a numeric outcome column")
    vals = np.asarray([r[outcome] for r in rows if r.get(outcome) is not None], dtype=float)
    n = len(vals)
    null_mean, null_mean_source, null_mean_evidence, null_mean_error = parse_null_mean(question)
    intent = parse_inference_intent(question)
    include_p = not (intent["negated"]["pvalue"] and not intent["affirmative"]["pvalue"])
    include_ci = not (intent["negated"]["interval"] and not intent["affirmative"]["interval"])
    mean = float(vals.mean()) if n else None
    sd = float(vals.std(ddof=1)) if n >= 2 else None
    if null_mean_error is not None:
        token = null_mean_error.get("raw")
        reason = null_mean_error.get("reason")
        unresolved_res = {
            "estimand": f"{outcome} 的总体均值",
            "method": "One-sample t-test not computable (unresolved reference mean)",
            "alternative": "two-sided",
            "n": n,
            "estimate": mean,
            "mean": mean,
            "sd": sd,
            "se": None,
            "df": None,
            "t": None,
            "null_mean": None,
            "null_mean_source": "unresolved",
            "null_mean_evidence": null_mean_evidence,
            "null_mean_unresolved_literal": token,
            "null_mean_unresolved_reason": reason,
            "effect_size": None,
            "p_value": None,
            "confidence_interval": None,
            "confidence_level": None,
            "adjustment": "none; one-sample t-test not computed",
            "test_performed": False,
            "direction": "无法判定",
            "interpretation": (
                f"{outcome}: 有效样本 n={n}，均值={fmt(mean)}，标准差={fmt(sd)}；"
                f"题面给出的零假设均值字面量 {token!r} 无法解析（{reason}），"
                "脚本不截断字面量、不静默回退默认零值，因此未计算 t、p 值或区间（不适用）。"
            ),
        }
        result["results"] = [unresolved_res]
        result["descriptive"] = {outcome: describe_numeric(vals.tolist(), missing=len(rows) - len(vals))}
        result["assumptions"] = [
            {"check": "零假设均值及来源", "result": f"无法解析（{reason}）：{token!r}",
             "evidence": f"题面片段：{null_mean_evidence}"},
            {"check": "样本量", "result": f"有效 n={n}", "evidence": "描述统计保留"},
        ]
        result["uncertainty"].append(
            f"题面零假设均值字面量 {token!r} 无法解析为有限数值（{reason}）；"
            "已保留描述统计并标记 partial，未伪造 t、p 值或区间；需向提问方确认参照均值或修正字面量。")
        result["errors"].append(
            f"unresolved reference mean literal: {token!r} ({reason})")
        result["change_log"] = [
            "检测到显式单样本 t 检验请求但零假设均值字面量无法解析，失败闭环为 partial，"
            "保留描述统计且未回退默认零值。"]
        return "one_sample_ttest"
    alt, side = one_sample_sides(question)
    if alt is None:
        reason = "检验或置信限方向不明确或冲突，需明确指定方向。"
        result["errors"].append(reason)
        result["descriptive"] = {outcome: describe_numeric(vals.tolist(), missing=len(rows) - len(vals))}
        result["results"] = [dict(method="One-sample t-test unresolved", n=n, mean=mean,
                                  sd=sd, null_mean=null_mean, alternative=None, test_performed=False,
                                  t=None, p_value=None, confidence_interval=None, interpretation=reason)]
        return "one_sample_ttest"
    tail = {"greater":"右侧", "less":"左侧", "two-sided":"双侧"}[alt]
    base_res = {
        "estimand": f"{outcome} 的总体均值",
        "method": f"One-sample t-test ({alt})",
        "alternative": alt,
        "n": n,
        "estimate": mean,
        "mean": mean,
        "null_mean": float(null_mean),
        "null_mean_source": null_mean_source,
        "null_mean_evidence": null_mean_evidence,
        "effect_size": None,
        "p_value": None,
        "adjustment": "none; one-sample t-test",
        "test_performed": False,
        "direction": "无法判定",
    }
    if n < 2:
        base_res.update({
            "method": "One-sample t-test not computable (n < 2)",
            "sd": sd,
            "se": None,
            "df": None,
            "t": None,
            "confidence_interval": None,
            "confidence_level": None,
            "interpretation": (
                f"{outcome}: 有效样本 n={n}，不足 2 个观测，无法估计标准差并进行单样本 t 检验；"
                f"零假设均值 μ0={fmt(null_mean)}（来源：{null_mean_source}）。未计算 t、p 值或区间。"
            ),
        })
        result["results"] = [base_res]
        result["descriptive"] = {outcome: describe_numeric(vals.tolist(), missing=len(rows) - len(vals))}
        result["assumptions"] = [
            {"check": "样本量", "result": f"有效 n={n} < 2", "evidence": "无法估计样本标准差与标准误"},
            {"check": "零假设均值及来源", "result": f"μ0={fmt(null_mean)}（{null_mean_source}）",
             "evidence": (f"题面片段：{null_mean_evidence}" if null_mean_evidence
                          else "题面未给出参照均值，显式采用默认零值 0")},
        ]
        result["uncertainty"].append("有效样本不足 2，无法进行单样本 t 检验或报告均值区间；需补充观测或改用不依赖方差的描述性汇报。")
        result["errors"].append(f"insufficient observations for one-sample t-test: n={n}")
        result["change_log"] = ["检测到显式单样本 t 检验请求但有效样本不足，保留描述统计并标记 partial，未伪造推断量。"]
        return "one_sample_ttest"
    se = sd / math.sqrt(n)
    df = n - 1
    if not math.isfinite(se) or se <= 0:
        base_res.update({
            "method": "One-sample t-test not computable (zero variance)",
            "sd": sd,
            "se": float(se) if math.isfinite(se) else 0.0,
            "df": df,
            "t": None,
            "confidence_interval": None,
            "confidence_level": None,
            "interpretation": (
                f"{outcome}: n={n}，均值={fmt(mean)}，标准差={fmt(sd)}；样本方差为零，"
                f"标准误为 0，单样本 t 统计量与区间无定义。零假设均值 μ0={fmt(null_mean)}"
                f"（来源：{null_mean_source}）。未伪造 t、p 值或区间。"
            ),
        })
        result["results"] = [base_res]
        result["descriptive"] = {outcome: describe_numeric(vals.tolist(), missing=len(rows) - len(vals))}
        result["assumptions"] = [
            {"check": "方差", "result": "样本方差为 0（所有有效观测相同）", "evidence": "单样本 t 统计量分母为 0，无法定义"},
            {"check": "零假设均值及来源", "result": f"μ0={fmt(null_mean)}（{null_mean_source}）",
             "evidence": (f"题面片段：{null_mean_evidence}" if null_mean_evidence
                          else "题面未给出参照均值，显式采用默认零值 0")},
        ]
        result["uncertainty"].append("样本方差为零，无法计算单样本 t 统计量、p 值与均值区间；需核对数据是否常数列或测量精度问题。")
        result["errors"].append("zero variance in one-sample t-test: t statistic and interval undefined")
        result["change_log"] = ["检测到显式单样本 t 检验请求但样本方差为零，保留描述统计并标记 partial，未伪造推断量。"]
        return "one_sample_ttest"
    diff = float(mean - null_mean)
    t_stat = diff / se
    if alt == "greater":
        p = float(stats.t.sf(t_stat, df))
    elif alt == "less":
        p = float(stats.t.cdf(t_stat, df))
    else:
        p = float(2 * stats.t.sf(abs(t_stat), df))
    if side == "two-sided":
        ci = confidence_interval_t(mean, se, df, level)
        ci_text = f"均值区间 [{fmt(ci[0])}, {fmt(ci[1])}]"
    else:
        delta = float(stats.t.ppf(level, df) * se)
        ci = [mean - delta, None] if side == "greater" else [None, mean + delta]
        ci_text = f"单侧置信下限 {fmt(ci[0])}" if side == "greater" else f"单侧置信上限 {fmt(ci[1])}"
        if include_ci:
            base_res["confidence_bound"] = "lower" if side == "greater" else "upper"
    covers = (ci[0] is None or ci[0] <= null_mean) and (ci[1] is None or null_mean <= ci[1])
    if include_p and include_ci:
        interpretation = (
            f"{outcome}: n={n}，均值={fmt(mean)}，标准差={fmt(sd)}，标准误={fmt(se)}；"
            f"零假设均值 μ0={fmt(null_mean)}（来源：{null_mean_source}），df={df}，t={fmt(t_stat)}，"
            f"{tail} p={fmt_p(p)}，{level_label(level)} {ci_text}。"
            f"区间{'包含' if covers else '不包含'} μ0；不显著不等于等效，实际重要性需预设阈值。"
        )
    elif include_p and not include_ci:
        interpretation = (
            f"{outcome}: n={n}，均值={fmt(mean)}，标准差={fmt(sd)}，标准误={fmt(se)}；"
            f"零假设均值 μ0={fmt(null_mean)}（来源：{null_mean_source}），df={df}，t={fmt(t_stat)}，"
            f"{tail} p={fmt_p(p)}；题面明确不报告区间，因此 confidence_interval 为 null（不适用）。"
            "不显著不等于等效，实际重要性需预设阈值。"
        )
    elif (not include_p) and include_ci:
        interpretation = (
            f"{outcome}: n={n}，均值={fmt(mean)}，标准差={fmt(sd)}，标准误={fmt(se)}；"
            f"零假设均值 μ0={fmt(null_mean)}（来源：{null_mean_source}），df={df}，t={fmt(t_stat)}；"
            f"按显式要求报告 {level_label(level)} {ci_text}；"
            "题面明确不报告 p 值，因此 p_value 为 null（不适用）。"
        )
    else:
        interpretation = (
            f"{outcome}: n={n}，均值={fmt(mean)}，标准差={fmt(sd)}，标准误={fmt(se)}；"
            f"零假设均值 μ0={fmt(null_mean)}（来源：{null_mean_source}），df={df}，t={fmt(t_stat)}；"
            "题面明确不报告 p 值与区间，因此 p_value 与 confidence_interval 均为 null（不适用）。"
        )
    if include_p and "alpha" in result:
        alpha = result["alpha"]
        reject = bool(p <= alpha)
        base_res.update(alpha=alpha, reject_null=reject)
        interpretation += (f"按预设 α={fmt(alpha)}，"
                           + ("结果显著，拒绝原假设。" if reject else "结果不显著，不能拒绝原假设，亦不能据此认定相等。"))
        if include_ci and not math.isclose(level, 1-alpha):
            interpretation += f"{level_label(level)} 置信区间与检验阈值分别指定，检验结论以 p 与 α 的比较为准。"
    if include_ci and side != "two-sided" and (not include_p or "alpha" not in result or math.isclose(level, 1-alpha)):
        direction = "高于" if side == "greater" else "低于"
        support = ci[0] > null_mean if side == "greater" else ci[1] < null_mean
        interpretation += f"按该单侧置信限，{'有证据支持' if support else '证据不足以支持'}总体均值{direction}参照值 {fmt(null_mean)}。"
    if null_mean_source != "default_zero":
        below = int(np.count_nonzero(vals < null_mean))
        equal = int(np.count_nonzero(vals == null_mean))
        above = int(n) - below - equal
        base_res["observed_vs_reference"] = {"below": below, "equal": equal, "above": above}
        label = measurement_label(outcome, case, question, result)
        if include_ci and side != "two-sided":
            lower = side == "greater"
            gap = float(ci[0] if lower else ci[1]) - null_mean
            base_res["bound_minus_reference"] = gap
            interpretation += f"均值置信{'下' if lower else '上'}限减去参照值为 {fmt(gap)}。"
        interpretation += (
            f"在 {n} 条有效 {label} 记录中，低于、等于、高于参照值 {fmt(null_mean)} 的分别有 "
            f"{below}、{equal}、{above} 条。参照值用于检验总体均值，不能据此保证个体达标。"
            "若同批观测正相关，按独立记录计算可能低估标准误。")
    loo = mean + (mean - vals) / (n - 1)
    base_res["leave_one_out_mean_range"] = [float(loo.min()), float(loo.max())]
    screen = result.get("cleaning", {}).get("last_column_screen", {})
    flags = set((screen.get("fences") or {}).get("cleaned_rows", []))
    if "敏感性分析" in question and re.search(r"(?:剔除|排除|去掉).*标记", question):
        labels = re.findall(r"(?:^|[，。；,;])\s*(?:再|然后)?(?:仅|只)?(?:剔除|排除|去掉)标记为\s*[“‘「\x22']([^”’」\x22']+)[”’」\x22']", question)
        markers = [f for f in fields if f.casefold() in
                   _FLAG_FIELDS]
        valid = [(i,r) for i,r in enumerate(rows,1) if r.get(outcome) is not None]
        excluded = [i for i,r in valid if len(labels)==len(markers)==1
                    and str(r.get(markers[0])) == labels[0]]
        omit = set(excluded)
        subset = np.array([r[outcome] for i,r in valid if i not in omit], dtype=float)
        m = len(subset)
        if not excluded or m < 2 or not np.std(subset, ddof=1) > 0:
            note = "无法唯一匹配指定标记或剩余样本不足以估计标准误，未做敏感性检验。"
            result["errors"].append(note)
            interpretation += note
        else:
            fit = stats.ttest_1samp(subset, null_mean, alternative=alt)
            check = dict(field=markers[0], value=labels[0], excluded_cleaned_rows=excluded,
                         n=m, mean=float(subset.mean()), sd=float(subset.std(ddof=1)), df=m-1,
                         t=float(fit.statistic), p_value=float(fit.pvalue) if include_p else None,
                         null_mean=null_mean, alternative=alt)
            base_res["flag_exclusion_sensitivity"] = check
            interpretation += (f" 主分析保留所有有效值。敏感性分析仅排除 {markers[0]}={labels[0]} 的 {len(omit)} 条，"
                               f"{outcome} n={m}，均值={fmt(check['mean'])}，样本标准差={fmt(check['sd'])}，"
                               f"t={fmt(check['t'])}，df={m-1}。")
            if include_p:
                interpretation += f"{tail} p={fmt_p(check['p_value'])}。"
                if "alpha" in base_res:
                    decision = check["p_value"] <= alpha
                    check.update(alpha=alpha, reject_null=decision, decision_changed=decision != reject)
                    interpretation += (f"α={fmt(alpha)} 下" + ("拒绝" if decision else "不能拒绝")
                                       + "原假设，结论" + ("改变" if decision != reject else "未改变") + "。")
            interpretation += "该复算仅说明结论对筛选的敏感程度，不能据此判定标记值错误或替代主分析。"
    elif flags and screen.get("field") == outcome:
        kept = [row[outcome] for i, row in enumerate(rows, 1)
                if i not in flags and row.get(outcome) is not None]
        if 0 < len(kept) < n:
            trimmed = float(np.mean(kept))
            delta = trimmed - mean
            gap = trimmed - null_mean
            base_res["flag_exclusion_sensitivity"] = {
                "excluded_n": n - len(kept), "remaining_n": len(kept),
                "mean": trimmed, "change": delta, "mean_minus_reference": gap}
            interpretation += (
                f" 主分析保留标记值。仅作描述性敏感性分析，暂去围栏外的 {n-len(kept)} 条记录后，"
                f"剩余 {len(kept)} 条的 {measurement_label(outcome, case, question, result)} "
                f"均值为 {fmt(trimmed)}，较全样本变化 {fmt(delta)}，减去参照值后为 {fmt(gap)}。"
                "筛选依据是观测值本身，原检验和置信范围仅适用于主分析。")
    base_res.update({
        "sd": sd,
        "se": float(se),
        "df": df,
        "t": float(t_stat),
        "p_value": p if include_p else None,
        "confidence_interval": ci if include_ci else None,
        "confidence_level": level if include_ci else None,
        "effect_size": {
            "mean_difference": diff,
            "cohens_d": float(diff / sd) if sd > 0 else None,
        },
        "test_performed": bool(include_p),
        "direction": f"mean > null_mean" if diff > 0 else (f"mean < null_mean" if diff < 0 else "mean = null_mean"),
        "interpretation": interpretation,
    })
    if not include_p:
        base_res["p_value_note"] = "p value omitted by explicit request; no p-value is reported or implied"
    if not include_ci:
        base_res["confidence_interval_note"] = "confidence interval omitted by explicit request"
    result["results"] = [base_res]
    from html import escape
    svg_group_plot({"样本": vals.tolist()}, out / "sample.svg",
                   measurement_label(outcome, case, question, result) + " · 蓝线为范围，红标为均值")
    result["figures"] = ["sample.svg"]
    result["uncertainty"].append("均值的置信范围不能用作单次观测的预测范围，也不能保证每个样本达标。")
    result["descriptive"] = {outcome: describe_numeric(vals.tolist(), missing=len(rows) - len(vals))}
    result["assumptions"] = [
        {"check": "单条观测对均值的影响", "result": f"逐一剔除后均值范围 [{fmt(loo.min())}, {fmt(loo.max())}]",
         "evidence": f"相对全样本均值最大变动 {fmt(abs(loo - mean).max())}。主分析保留全部有效值，此诊断不能验证独立性或排除多点共同影响"},
        {"check": "单样本设计", "result": f"{outcome} 为单变量连续结局，未使用分组或配对字段",
         "evidence": f"有效 n={n}，自由度 df={df}"},
        {"check": "零假设均值及来源", "result": f"μ0={fmt(null_mean)}（{null_mean_source}）",
         "evidence": (f"题面片段：{null_mean_evidence}" if null_mean_evidence
                      else "题面未给出参照均值，脚本显式采用默认零值 0 并记录来源，非静默假定")},
        {"check": "独立性与近似正态", "result": "单样本 t 检验假设观测独立且均值近似正态",
         "evidence": "小样本或强偏态需结合描述统计/图形，不以正态性检验作为二分依据"},
    ]
    result["uncertainty"].append("单样本 t 检验仅描述样本均值相对 μ0 的差异，不推断因果；不显著不等于等效。")
    if null_mean_source == "default_zero":
        result["uncertainty"].append("题面未明示参照均值，已显式采用 μ0=0（null_mean_source=default_zero）；如题面另有参照均值须重新计算，不得静默沿用零值。")
    if not include_p:
        result["uncertainty"].append("题面明确不报告 p 值，结构化 p_value 为 null（不适用），报告不显示 p 值。")
    if not include_ci:
        result["uncertainty"].append("题面明确不报告区间，结构化 confidence_interval 为 null（不适用），报告不显示区间。")
    result["change_log"] = [f"按题面显式单样本 t 检验请求，对清洗后的有效值计算 n/mean/sd/se/df/t，检验方向为{tail}，按要求报告概率和置信范围；零假设均值及来源已明示。"]
    return "one_sample_ttest"


def ml_prepare(rows, fields, types, case):
    target = case.get("target_column")
    if not target and case.get("output_contract") and isinstance(case["output_contract"], dict):
        contract = case["output_contract"]
        if "accuracy" in contract or "class_counts" in contract:
            candidates = [f for f in fields if types.get(f) in ("categorical", "binary") and f.lower() not in ID_NAMES]
            if candidates:
                target = candidates[-1]
        elif "rmse" in contract or "r2" in contract:
            numeric = [f for f in fields if types.get(f) == "numeric"]
            if numeric:
                target = numeric[-1]
    if target not in fields:
        raise ValueError(f"target_column not found in data schema: {target!r}")
    feature_names = [f for f in fields if f != target and types.get(f) in ("numeric", "binary")]
    if not feature_names:
        raise ValueError("no numeric features available for model")
    model_rows = [r for r in rows if r.get(target) is not None]
    if len(model_rows) < 5:
        raise ValueError("fewer than five rows with non-missing target")
    return target, feature_names, model_rows


def encode_matrix(model_rows, feature_names, train_idx):
    X = np.asarray([[np.nan if r.get(f) is None else float(r[f]) for f in feature_names]
                    for r in model_rows], dtype=float)
    training = X[train_idx]
    empty = np.isnan(training).all(axis=0)
    if empty.any():
        raise ValueError(f"训练集整列缺失，无法估计填补中位数: {np.asarray(feature_names)[empty].tolist()}")
    medians = np.nanmedian(training, axis=0)
    inds = np.where(np.isnan(X))
    X[inds] = np.take(medians, inds[1])
    imputed = int(len(inds[0]))
    return X, medians, imputed


def deterministic_split(n, test_size=0.2, seed=42, y=None, stratify=False):
    try:
        from sklearn.model_selection import train_test_split
        indices = np.arange(n)
        strat = y if (stratify and y is not None) else None
        if strat is not None:
            classes, counts = np.unique(strat, return_counts=True)
            if counts.min() < 2:
                strat = None
        train_idx, test_idx = train_test_split(indices, test_size=test_size, random_state=seed,
                                               stratify=strat)
        return np.asarray(train_idx), np.asarray(test_idx)
    except Exception:  # noqa: BLE001
        rng = np.random.RandomState(seed)
        indices = np.arange(n)
        rng.shuffle(indices)
        n_test = max(1, int(round(n * test_size)))
        return indices[n_test:], indices[:n_test]


def write_png_scatter(x, y, groups, xlabel, ylabel, title, path):
    try:
        if "MPLCONFIGDIR" not in os.environ:
            os.environ["MPLCONFIGDIR"] = tempfile.mkdtemp(prefix="mplconfig-")
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(6, 4))
        for label in sorted(set(groups)):
            mask = np.asarray([g == label for g in groups])
            ax.scatter(x[mask], y[mask], s=20, alpha=0.7, label=str(label))
        ax.set_xlabel(xlabel)
        ax.set_ylabel(ylabel)
        ax.set_title(title)
        ax.legend(fontsize=8)
        fig.tight_layout()
        fig.savefig(path, metadata={"Software": "reproducible-statistical-analysis"})
        plt.close(fig)
        return True
    except Exception:  # noqa: BLE001
        # Deterministic fallback SVG without font/time metadata.
        width, height = 560, 360
        parts = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}">',
                 '<rect width="100%" height="100%" fill="white"/>',
                 f'<text x="10" y="20" font-family="sans-serif" font-size="14">{title}</text>']
        for i, (a, b) in enumerate(zip(x, y)):
            px = 60 + 460 * (float(a) - float(np.min(x))) / (float(np.max(x) - np.min(x)) or 1.0)
            py = 300 - 240 * (float(b) - float(np.min(y))) / (float(np.max(y) - np.min(y)) or 1.0)
            parts.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="3" fill="#126782"/>')
        parts.append("</svg>")
        path.with_suffix(".svg").write_text("\n".join(parts) + "\n", encoding="utf-8")
        return False


def run_classification(rows, fields, types, case, result, out):
    target, features, model_rows = ml_prepare(rows, fields, types, case)
    y_labels = [str(r[target]) for r in model_rows]
    classes = sorted(set(y_labels))
    y_idx = np.asarray([classes.index(v) for v in y_labels])
    train_idx, test_idx = deterministic_split(len(model_rows), y=np.asarray(y_labels) if len(classes) > 1 else None,
                                              stratify=len(classes) > 1)
    X, medians, imputed = encode_matrix(model_rows, features, train_idx)
    if imputed:
        result["training_medians"] = dict(zip(features, medians.tolist()))
    X_train, X_test = X[train_idx], X[test_idx]
    y_train, y_test = y_idx[train_idx], y_idx[test_idx]
    mean = X_train.mean(axis=0)
    sd = X_train.std(axis=0)
    sd = np.where(sd > 0, sd, 1.0)
    X_train_s, X_test_s = (X_train - mean) / sd, (X_test - mean) / sd
    estimator = None
    if len(np.unique(y_train)) > 1:
        try:
            from sklearn.linear_model import LogisticRegression
            estimator = LogisticRegression(max_iter=1000, random_state=42)
            estimator.fit(X_train_s, y_train)
            pred = estimator.predict(X_test_s)
        except Exception:  # noqa: BLE001
            estimator = None
    if estimator is None or len(np.unique(y_train)) <= 1:
        centroids = {}
        for idx in np.unique(y_train):
            centroids[int(idx)] = X_train_s[y_train == idx].mean(axis=0)
        pred = np.asarray([min(centroids, key=lambda c: float(np.sum((row - centroids[c]) ** 2)))
                           for row in X_test_s])
    y_test_labels = [classes[i] for i in y_test]
    pred_labels = [classes[int(i)] for i in pred]
    accuracy = float(np.mean(np.asarray(pred) == y_test))
    conf = [[int(np.sum((np.asarray(y_test_labels) == a) & (np.asarray(pred_labels) == b)))
             for b in classes] for a in classes]
    class_counts = {str(c): int(sum(1 for v in y_labels if v == str(c))) for c in classes}
    per_class_means, per_class_std = {}, {}
    for c in classes:
        subset = X[[str(r[target]) == str(c) for r in model_rows]]
        per_class_means[str(c)] = {f: float(subset[:, j].mean()) for j, f in enumerate(features)}
        per_class_std[str(c)] = {f: float(subset[:, j].std(ddof=1)) if len(subset) > 1 else None
                                 for j, f in enumerate(features)}
    # Deterministic prediction table.
    pred_path = out / "predictions.csv"
    with pred_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(["row_index", "actual", "predicted"])
        for idx, actual, predicted in zip(test_idx, y_test_labels, pred_labels):
            writer.writerow([int(idx) + 1, actual, predicted])
    # Figure with plotted data saved alongside.
    fig_data = out / "figure_data.csv"
    plot_x = X[:, 0]
    plot_y = X[:, 1] if X.shape[1] > 1 else np.zeros(len(X))
    with fig_data.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(["feature_x", "feature_y", "class"])
        for a, b, c in zip(plot_x, plot_y, y_labels):
            writer.writerow([float(a), float(b), c])
    png = out / "figure.png"
    png_ok = write_png_scatter(plot_x, plot_y, y_labels, features[0],
                               features[1] if len(features) > 1 else "index",
                               f"{case.get('case_id', 'case')}: feature separation", png)
    figure_path = "figure.png" if png_ok and png.exists() else "figure.svg"
    if not png_ok and not (out / "figure.svg").exists():
        (out / "figure.svg").write_text('<svg xmlns="http://www.w3.org/2000/svg" width="200" height="60"><text x="5" y="20">figure unavailable</text></svg>\n', encoding="utf-8")
        figure_path = "figure.svg"
    main = {
        "estimand": f"held-out classification accuracy for {target}",
        "method": "Standardized LogisticRegression (fallback nearest centroid), deterministic 80/20 split seed=42",
        "n": len(model_rows),
        "n_train": int(len(train_idx)),
        "n_test": int(len(test_idx)),
        "estimate": accuracy,
        "effect_size": None,
        "confidence_interval": None,
        "p_value": None,
        "adjustment": "none; predictive model evaluation",
        "interpretation": f"留出测试集准确率 {accuracy:.6f}（{len(test_idx)} 行测试，随机种子 42）。该指标为预测性能，不等同于统计显著性或因果效应。",
    }
    result["results"] = [main]
    result.update({
        "accuracy": accuracy,
        "n_train": int(len(train_idx)),
        "n_test": int(len(test_idx)),
        "n_rows_raw": result["cleaning"]["rows_input"],
        "n_rows_clean": result["cleaning"]["rows_output"],
        "n_duplicates_removed": int(result["cleaning"]["duplicates"].get("removed", 0)),
        "n_outliers_flagged": int(result["cleaning"].get("outlier_flags", 0)),
        "class_counts": class_counts,
        "per_class_means": per_class_means,
        "per_class_std": per_class_std,
        "confusion_matrix": conf,
        "confusion_labels": classes,
        "figure_path": figure_path,
        "report_path": "report.md",
        "predictions_path": "predictions.csv",
    })
    if "query_row_count" in (case.get("output_contract") or {}) and isinstance(case.get("output_contract"), dict):
        result["query_row_count"] = result["loader"].get("query_row_count")
    result["assumptions"] = [
        {"check": "留出法", "result": f"按行随机 80/20 划分，seed=42，训练/测试 {len(train_idx)}/{len(test_idx)}",
         "evidence": "同一划分用于所有模型指标；类不平衡时分层"},
        {"check": "特征预处理", "result": f"训练集均值/标准差标准化，训练集中位数填补缺失（填补 {imputed} 个单元）",
         "evidence": "测试集不参与拟合"},
        {"check": "模型", "result": "逻辑回归/最近质心仅作确定性基线", "evidence": "预测性能不代表因果或总体统计推断"},
    ]
    result["uncertainty"] += [
        "准确率依赖一次固定 train/test 划分，存在抽样波动；未报告重复交叉验证区间。",
        "类别标签、特征单位和数据来源须按原始数据字典解释；模型系数不应当作因果效应。",
        "若存在重复/缺失/异常，须结合 cleaning_ledger 与 uncertainty 解读模型指标。",
    ]
    result["change_log"] += ["按实际数据以确定性划分拟合分类基线，报告留出准确率并保存预测与图形底表。"]
    return "classification"


def run_regression(rows, fields, types, case, result, out):
    target, features, model_rows = ml_prepare(rows, fields, types, case)
    clean_ids = [i for i, row in enumerate(rows, 1) if row.get(target) is not None]
    y = np.asarray([float(r[target]) for r in model_rows], dtype=float)
    train_idx, test_idx = deterministic_split(len(model_rows))
    X, medians, imputed = encode_matrix(model_rows, features, train_idx)
    if imputed:
        result["training_medians"] = dict(zip(features, medians.tolist()))
    X_train, X_test = X[train_idx], X[test_idx]
    y_train, y_test = y[train_idx], y[test_idx]
    coef, intercept = None, None
    try:
        from sklearn.linear_model import LinearRegression
        model = LinearRegression()
        model.fit(X_train, y_train)
        coef = np.asarray(model.coef_, dtype=float)
        intercept = float(model.intercept_)
    except Exception:  # noqa: BLE001
        design = np.column_stack([np.ones(len(X_train)), X_train])
        beta, *_ = np.linalg.lstsq(design, y_train, rcond=None)
        intercept, coef = float(beta[0]), np.asarray(beta[1:], dtype=float)
    pred = intercept + np.sum(X_test * coef[None, :], axis=1)
    resid = y_test - pred
    rmse = float(math.sqrt(float(np.mean(resid ** 2))))
    mae = float(np.mean(np.abs(resid)))
    ss_res = float(np.sum(resid ** 2))
    ss_tot = float(np.sum((y_test - y_test.mean()) ** 2))
    r2 = float(1 - ss_res / ss_tot) if ss_tot > 0 else None
    importance = [{"feature": f, "coefficient": float(c), "abs_coefficient": float(abs(c))}
                  for f, c in zip(features, coef)]
    importance_sorted = sorted(importance, key=lambda row: (-row["abs_coefficient"], row["feature"]))
    pred_path = out / "predictions.csv"
    with pred_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(["row_index", "actual", "predicted", "residual"])
        for idx, actual, predicted in zip(test_idx, y_test, pred):
            writer.writerow([clean_ids[idx], float(actual), float(predicted), float(actual - predicted)])
    fig_data = out / "figure_data.csv"
    with fig_data.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(["actual", "predicted"])
        for actual, predicted in zip(y_test, pred):
            writer.writerow([float(actual), float(predicted)])
    png = out / "figure.png"
    png_ok = write_png_scatter(np.asarray(y_test), np.asarray(pred), ["test"] * len(y_test),
                               "actual", "predicted", f"{case.get('case_id', 'case')}: predicted vs actual", png)
    figure_path = "figure.png" if png_ok and png.exists() else "figure.svg"
    if not png_ok and not (out / "figure.svg").exists():
        (out / "figure.svg").write_text('<svg xmlns="http://www.w3.org/2000/svg" width="200" height="60"><text x="5" y="20">figure unavailable</text></svg>\n', encoding="utf-8")
        figure_path = "figure.svg"
    main = {
        "estimand": f"held-out prediction error for {target}",
        "method": "Ordinary least squares linear regression, deterministic 80/20 split seed=42",
        "n": len(model_rows),
        "n_train": int(len(train_idx)),
        "n_test": int(len(test_idx)),
        "estimate": r2,
        "rmse": rmse,
        "mae": mae,
        "r2": r2,
        "effect_size": None,
        "confidence_interval": None,
        "p_value": None,
        "adjustment": "none; predictive model evaluation",
        "interpretation": f"留出测试集 R²={fmt(r2)}，RMSE={fmt(rmse)}，MAE={fmt(mae)}（seed=42，{len(test_idx)} 行测试）。预测误差不等于因果效应或总体检验。",
    }
    main["interpretation"] += (f" 结局缺失排除 {len(rows)-len(model_rows)} 行。"
                               "预测表 row_index 对应 analysis_data.csv 从 1 起计的数据行，不含表头。")
    if imputed:
        mask = np.array([any(model_rows[i][f] is None for f in features) for i in test_idx])
        main["test_error_by_imputation"] = {}
        for key, label, selected in (("imputed", "需填补", mask), ("complete", "特征完整", ~mask)):
            errors = resid[selected]
            sse = float(errors @ errors)
            main["test_error_by_imputation"][key] = {
                "n": len(errors), "sse": sse, "clean_rows": [clean_ids[i] for i in test_idx[selected]]}
            main["interpretation"] += f" 测试集{label} {len(errors)} 行，残差平方和 {fmt(sse)}。"
        main["interpretation"] += "分项仅用于定位误差，不能据此判断填补的因果影响。"
    result["results"] = [main]
    result.update({
        "rmse": rmse,
        "r2": r2,
        "mae": mae,
        "n_train": int(len(train_idx)),
        "n_test": int(len(test_idx)),
        "n_rows_raw": result["cleaning"]["rows_input"],
        "n_rows_clean": result["cleaning"]["rows_output"],
        "n_duplicates_removed": int(result["cleaning"]["duplicates"].get("removed", 0)),
        "n_outliers_flagged": int(result["cleaning"].get("outlier_flags", 0)),
        "feature_importance": importance_sorted,
        "figure_path": figure_path,
        "report_path": "report.md",
        "predictions_path": "predictions.csv",
        "intercept": intercept,
    })
    if "query_row_count" in (case.get("output_contract") or {}) and isinstance(case.get("output_contract"), dict):
        result["query_row_count"] = result["loader"].get("query_row_count")
    result["assumptions"] = [
        {"check": "留出法", "result": f"按行随机 80/20 划分，seed=42，训练/测试 {len(train_idx)}/{len(test_idx)}",
         "evidence": "同一划分计算 RMSE/MAE/R² 与系数表"},
        {"check": "线性模型", "result": f"含截距线性回归；训练集中位数填补 {imputed} 个缺失单元",
         "evidence": "特征量纲不同时系数大小不可直接比较，需结合标准化/数据字典"},
        {"check": "残差", "result": "已保存测试集预测与残差表", "evidence": "RMSE/MAE/R² 仅描述留出预测误差"},
    ]
    result["uncertainty"] += [
        "单次固定划分的 R²/RMSE/MAE 有抽样波动；未报告重复交叉验证或预测区间。",
        "线性回归系数受特征尺度、共线性与异常值影响；不能直接解释为因果效应。",
        "若特征存在缺失/异常/重复，须结合 cleaning_ledger 与 uncertainty 解读。",
    ]
    result["change_log"] += ["按实际数据以确定性划分拟合含截距线性回归，报告留出指标、系数表与预测底表。"]
    return "regression"


def build_report(result, mode):
    lines = []
    case_id = result.get("case_id", "runtime-case")
    question = result.get("question", "")
    lines.append(f"# 统计分析报告：{case_id}")
    lines.append("")
    if question:
        lines.append("## 问题")
        lines.append("")
        lines.append(question.strip())
        lines.append("")
    lines.append("## 数据与清洗")
    lines.append("")
    cleaning = result.get("cleaning", {})
    lines.append(
        f"原始 {cleaning.get('rows_input', 0)} 行，清洗后保留 {cleaning.get('rows_output', 0)} 行；"
        f"重复记录移除 {cleaning.get('duplicates', {}).get('removed', 0)} 行；"
        f"异常标记 {cleaning.get('outlier_flags', 0)} 行（仅标记，不删除）。"
    )
    screen = cleaning.get("last_column_screen")
    if screen:
        field, bounds = screen["field"], screen["fences"]
        lines.append("")
        if bounds is None:
            lines.append(f"末列 {field} 未筛查（非连续数值列或有效值少于 4 个）。")
        else:
            positions = bounds["cleaned_rows"]
            detail = "、".join(map(str, positions)) or "无"
            lines.append(f"去重后仅筛查末列 {field}，全列非缺失数值 n={bounds['n']}，"
                         f"线性插值 Q1={bounds['q1']:.8g}，Q3={bounds['q3']:.8g}。"
                         f"按 1.5×IQR 标记严格落在 [{bounds['lower']:.8g}, {bounds['upper']:.8g}] 外的记录。"
                         f"清洗表数据行号（从 1 起，不含表头）为 {detail}。"
                         "详见 cleaning_ledger.json 的 last_column_screen。")
    lines.append("")
    if "pairing" in result:
        info = result["pairing"]
        lines.append(f"{info['outcome']} 按 {info['id_column']} 对齐，逐人核对 {info['time_column']}，"
                     f"完整配对 {info['complete']}，排除不完整对象 {info['incomplete']}。")
    if cleaning.get("duplicates", {}).get("resolution"):
        lines.append(cleaning["duplicates"]["rule"])
    if mode in ("multi_group_numeric", "multi_group_descriptive", "correlation_matrix", "one_sample_ttest",
                "correlation_regression", "multiple_linear_regression"):
        summaries = result.get("descriptive") or {}
        if mode in ("correlation_regression", "multiple_linear_regression") and "complete_case_n" in summaries:
            lines.append(f"各列分别统计，模型仅使用所选变量均有效的 {summaries['complete_case_n']} 行。")
        if mode in ("correlation_matrix", "correlation_regression", "multiple_linear_regression"):
            summaries = summaries.get("overall", {})
        lines.append("清洗后的有效数与缺失数（分组分析仅统计组别已知的记录）：")
        for label, desc in summaries.items():
            if isinstance(desc, dict) and "missing" in desc:
                lines.append(f"- {label}：有效 {desc['n']}，缺失 {desc['missing']}，合计 {desc['n'] + desc['missing']}")
        lines.append("")
    manifest = result.get("data_manifest", [])
    if manifest:
        lines.append("输入清单：")
        for entry in manifest:
            lines.append(f"- `{entry.get('path')}`：{entry.get('bytes')} 字节，sha256 `{entry.get('sha256')}`")
        lines.append("")
    if result.get("loader", {}).get("dialect") == "sqlite":
        loader = result["loader"]
        lines.append(f"SQLite 只读查询：`{loader.get('query')}`；返回 {loader.get('query_row_count')} 行。")
        lines.append("")
    if mode == "paired_binary":
        res = result["results"][0]
        cond = result["results"][1]
        lines.append("## 配对转归与效应")
        lines.append("")
        tr = res["transitions"]
        lines.append(f"共 {res['n']} 个完整配对，转归计数：0→0 {tr['00']}，0→1 {tr['01']}，"
                     f"1→0 {tr['10']}，1→1 {tr['11']}。")
        lines.append("")
        lines.append(res["interpretation"])
        lines.append("")
        lines.append(cond["interpretation"])
        lines.append("")
        if res.get("confidence_interval") is not None:
            lines.append("**注意：风险差区间没有单独的双侧检验，因此其结构化 p_value 为 null（不适用），"
                         "不能把条件 McNemar 的 p 值移花接木到风险差上。**")
        else:
            lines.append("**注意：题面未请求区间或仅要求描述统计，风险差区间与条件区间均为 null（不适用），"
                         "p 值为 null（不适用）。**")
        lines.append("")
        if result.get("figures"):
            lines.append(f"图形：`{result['figures'][0]}`（基于原始配对转归计数）。")
            lines.append("")
    elif mode in ("two_group_median", "two_group_numeric", "two_group_descriptive", "paired_numeric", "paired_numeric_descriptive",
                  "multi_group_numeric", "multi_group_descriptive",
                  "multiple_linear_regression", "correlation_regression", "correlation_matrix", "fisher_2x2", "descriptive",
                  "one_sample_ttest", "spearman", "pearson", "unresolved_alpha", "unresolved_confidence_level",
                  "unresolved_binary_design", "mann_whitney_u", "kruskal_wallis",
                  "wilcoxon_signed_rank", "unresolved_rank_test"):
        lines.append("## 结果")
        lines.append("")
        for res in result.get("results", []):
            label = res.get("scope") or res.get("contrast") or res.get("estimand", "")
            lines.append(f"### {label}")
            lines.append("")
            lines.append(res.get("interpretation", ""))
            if res.get("p_value") is not None:
                lines.append(f"- p 值：{fmt_p(res.get('p_value'))}")
            if res.get("confidence_interval") is not None:
                ci = res.get("confidence_interval")
                if res.get("confidence_bound") == "lower":
                    lines.append(f"- 均值置信下限：{fmt(ci[0])}（上方无界）")
                elif res.get("confidence_bound") == "upper":
                    lines.append(f"- 均值置信上限：{fmt(ci[1])}（下方无界）")
                elif isinstance(ci, dict):
                    lines.append(f"- 区间：{fmt(ci.get('lower'))} 到 {fmt(ci.get('upper'))}（匹配其检验/方法）")
                else:
                    digits = interval_digits(ci[0], ci[1])
                    lines.append(f"- 区间：{fmt(ci[0], digits)} 到 {fmt(ci[1], digits)}")
            if res.get("adjustment"):
                lines.append(f"- 多重性/校正：{res.get('adjustment')}")
            lines.append("")
        if mode in ("multi_group_numeric", "multi_group_descriptive") and result.get("descriptive"):
            lines.append("### 描述统计")
            rows_table = []
            for label, desc in result["descriptive"].items():
                if isinstance(desc, dict) and "mean" in desc:
                    rows_table.append([label, desc.get("n"), fmt(desc.get("mean")), fmt(desc.get("sd")),
                                       fmt(desc.get("median")), fmt(desc.get("iqr")),
                                       fmt(desc.get("min")), fmt(desc.get("max"))])
            lines.append("```")
            lines.append(format_table(rows_table, ["组", "n", "均值", "标准差", "中位数", "IQR", "最小", "最大"]))
            lines.append("```")
            lines.append("")
        if mode == "correlation_matrix":
            res = result["results"][0]
            lines.append("### 逐对有效相关")
            lines.append("")
            lines.append("```")
            complete = res["complete_case_matrix"]
            index = {name: i for i, name in enumerate(res["variables"])}
            pair_rows = []
            for pair in res["pairwise"]:
                i, j = (index[name] for name in pair["pair"])
                pair_rows.append([pair["pair"], pair["n"], fmt(pair.get("pearson_r")),
                                  fmt(complete[i][j]) if complete else "矩阵不可估"])
                if complete and "complete_minus_pairwise_r" in pair:
                    delta = pair.get("complete_minus_pairwise_r")
                    pair_rows[-1].append((fmt(delta) + (" 反向" if pair.get("sign_reversal") else ""))
                                         if delta is not None else "—")
            lines.append(format_table(pair_rows, ["变量对", "逐对 n", "逐对 Pearson r", "完整案例 r"]
                                      + (["完整减逐对 Δr"] if complete and any("complete_minus_pairwise_r" in p for p in res["pairwise"]) else [])))
            lines.append("```")
            lines.append("")
            lines.append(f"逐对矩阵（行/列顺序 {res.get('variables')}）：")
            lines.append("```")
            for row in res.get("pairwise_matrix", []):
                lines.append(" ".join(fmt(v, 6) for v in row))
            lines.append("```")
            lines.append(f"逐对矩阵特征值：{res.get('pairwise_eigenvalues')}；"
                         f"{psd_label(res.get('pairwise_positive_semidefinite'))}。")
            lines.append("")
            lines.append(f"{len(res['variables'])} 列完整样本 n={res.get('complete_case_n')}，有效编号见 result.json 的 pairwise[].ids 与 complete_case_ids；"
                         f"完整案例相关矩阵特征值：{res.get('eigenvalues')}；"
                         f"{psd_label(res.get('positive_semidefinite'))}。")
            lines.append("")
        if mode == "fisher_2x2":
            res = result["results"][0]
            rd_ci = res.get("risk_difference_ci")
            if rd_ci is not None:
                ci_level = res.get("confidence_level")
                if ci_level is None and isinstance(res.get("confidence_interval"), dict):
                    ci_level = res["confidence_interval"].get("level")
                lines.append(f"风险差：{fmt(res.get('risk_difference'))}，{level_label(ci_level or 0.95)} 区间 "
                             f"[{fmt(rd_ci[0])}, {fmt(rd_ci[1])}]。"
                             f"{res.get('risk_difference_note', '')}")
            else:
                lines.append(f"风险差：{fmt(res.get('risk_difference'))}；"
                             f"{res.get('risk_difference_note', '')}")
            lines.append("")
    elif mode in ("classification", "regression"):
        res = result["results"][0]
        lines.append("## 模型与留出评估")
        lines.append("")
        lines.append(res["interpretation"])
        lines.append("")
        if mode == "classification":
            lines.append(f"- 训练/测试：{result.get('n_train')} / {result.get('n_test')} 行")
            lines.append(f"- 类别计数：{result.get('class_counts')}")
            lines.append(f"- 混淆矩阵（标签 {result.get('confusion_labels')}）：{result.get('confusion_matrix')}")
        else:
            lines.append(f"- 训练/测试：{result.get('n_train')} / {result.get('n_test')} 行")
            lines.append(f"- RMSE={fmt(result.get('rmse'))}，MAE={fmt(result.get('mae'))}，R²={fmt(result.get('r2'))}")
            lines.append("- 系数表（按绝对值排序）：")
            for row in result.get("feature_importance", [])[:20]:
                lines.append(f"  - {row.get('feature')}: {fmt(row.get('coefficient'))}")
        lines.append("")
        if result.get("figure_path"):
            lines.append(f"图形：`{result.get('figure_path')}`（底表 `figure_data.csv`）。")
            lines.append("")
        if result.get("predictions_path"):
            lines.append(f"预测表：`{result.get('predictions_path')}`。")
            lines.append("")
    predictor = result.get("predictor_selection")
    if predictor:
        source = "题面" if predictor["source"] == "question" else "predictor_column"
        lines.append(f"回归自变量（{source}）：{predictor['resolved']}，因变量：{predictor['outcome']}")
        lines.append("")
    selection = result.get("column_selection")
    if selection:
        lines.append("## 列选择溯源")
        lines.append("")
        for role, label in (("group", "分组列"), ("outcome", "结果列")):
            item = selection.get(role, {})
            requested = item.get("requested")
            lines.append(
                f"- {label}：requested={fmt(requested) if requested is not None else '无显式提示'}，"
                f"resolved={fmt(item.get('resolved'))}，source={item.get('source')}；"
                f"候选字段：{', '.join(item.get('candidates', [])) or '(none)'}"
            )
        lines.append("")
    if result.get("assumptions"):
        lines.append("## 假设与诊断")
        lines.append("")
        for item in result["assumptions"]:
            evidence = item.get("evidence")
            if item.get("check") in ("完整案例", "逐对矩阵半正定") and mode == "correlation_matrix":
                evidence = "有效编号与逐对结果详见 result.json"
            lines.append(f"- **{item.get('check')}**：{item.get('result')}（{evidence}）")
        lines.append("")
    if result.get("uncertainty"):
        lines.append("## 不确定性、局限与人工确认")
        lines.append("")
        for item in result["uncertainty"]:
            lines.append(f"- {item}")
        lines.append("")
    if result.get("errors"):
        lines.append("## 未解决错误")
        lines.append("")
        for item in result["errors"]:
            lines.append(f"- {item}")
        lines.append("")
    captions = {
        "sample.svg": "样本分布",
        "group_comparison.svg": "组间比较",
        "transitions.svg": "配对转归（条长表示配对数）",
        "correlations.svg": "逐对 Pearson 相关系数（无量纲，NA 表示无法估计），n 为同时有效行数，对角线为单列有效数",
        "figure.png": "模型诊断",
        "figure.svg": "模型诊断",
    }
    captions.update(result.get("figure_labels", {}))
    for path in dict.fromkeys(result.get("figures") or [result.get("figure_path")]):
        if path not in captions:
            continue
        caption = captions[path]
        if path in ("sample.svg", "group_comparison.svg") or path in result.get("figure_labels", {}):
            caption += "。蓝线表示观测最小值到最大值，红标表示均值。范围不代表置信区间。橙圈按每组单独计算（线性插值四分位数，1.5 倍 IQR，样本不足 4 或 IQR 为零时跳过），悬停查看值与次数。清洗标记按整列计算，两者可能不同。"
            meta = result.get("figure_unit")
            if meta:
                caption += f" {escape(meta['column'])} 的单位为 {escape(meta['unit'])}。"
        lines.extend([f"![{captions[path]}]({path})", "", caption, ""])
    lines.append("## 复现方式")
    lines.append("")
    lines.append("从本报告所在目录运行。若原始输入不在 /input，请先将 INPUT_DIR 环境变量设为原始输入目录。")
    lines.append("")
    lines.append("```bash")
    lines.append('python3 -B analysis_code.py --verify "${INPUT_DIR:-/input}"')
    lines.append("```")
    lines.append("")
    lines.append("同一软件环境下在临时目录复算，逐文件比较本目录与复算结果，列出缺件、多件和内容差异。字节一致只说明可重复，仍须核对分析设计。")
    lines.append("")
    return "\n".join(lines)


def verify_replay(input_dir):
    from contextlib import redirect_stdout
    from io import StringIO

    original = Path(__file__).resolve().parent
    with tempfile.TemporaryDirectory() as folder:
        replay = Path(folder)
        with redirect_stdout(StringIO()):
            main([str(input_dir), folder])
        status = json.loads((replay / "result.json").read_text(encoding="utf-8"))["status"]
        expected = {p.name for p in replay.iterdir()}
        actual = {p.name for p in original.iterdir()}
        changed = sorted(name for name in expected & actual
                         if (original / name).is_symlink() or not (original / name).is_file()
                         or sha256_file(original / name) != sha256_file(replay / name))
        matched = expected == actual and not changed
        print(json.dumps(dict(status=status, matched=matched, files=len(expected),
                              missing=sorted(expected - actual), extra=sorted(actual - expected),
                              changed=changed), ensure_ascii=False))
        if not matched or status == "failed":
            raise SystemExit(1)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true",
                        help="Replay and compare against the files beside this delivered script")
    parser.add_argument("input_dir", nargs="?", default="/input")
    parser.add_argument("output_dir", nargs="?", default="/app/output")
    args = parser.parse_args(argv)
    input_dir = Path(args.input_dir).resolve()
    out = Path(args.output_dir).resolve()
    if not input_dir.is_dir():
        raise SystemExit(f"input directory not found: {input_dir}")
    if args.verify:
        return verify_replay(input_dir)
    if out.exists() and any(out.iterdir()):
        raise SystemExit(f"output directory must be empty: {out}")
    out.mkdir(parents=True, exist_ok=True)

    case_path = input_dir / "case.json"
    task_path = input_dir / "task.md"
    versions = runtime_versions()
    result = {
        "case_id": "",
        "status": "failed",
        "question": "",
        "analysis_mode": None,
        "data_manifest": [],
        "cleaning": {},
        "descriptive": {},
        "results": [],
        "assumptions": [],
        "uncertainty": [],
        "figures": [],
        "sources": [],
        "change_log": [],
        "errors": [],
        "versions": versions,
    }
    ledger = {}
    mode = None
    try:
        case = strict_json(case_path.read_text(encoding="utf-8"), "case.json")
        task_text = read_text_optional(task_path)
        question = str(case.get("question") or case.get("research_question") or task_text or "")
        result["case_id"] = str(case.get("case_id") or input_dir.name)
        result["question"] = question
        data_path, data_spec = resolve_data(input_dir, case)
        raw_rows, fields, loader = load_table(data_path, case)
        result["loader"] = loader
        result["sources"] = [
            "case.json",
            data_spec,
            {"path": data_path.name, "dialect": loader.get("dialect")},
            versions,
        ]
        # Preserve the original prompt in result and normalize only for parsing.
        question = re.sub(r"([上下])置信限", r"置信\1限", question)
        question_text = question + "\n" + re.sub(r"([上下])置信限", r"置信\1限", task_text)
        types = infer_types(fields, raw_rows, case)
        clean, ledger = clean_rows(raw_rows, fields, types, case, question_text, loader)
        result["cleaning"] = ledger
        result["data_manifest"] = build_manifest(input_dir, data_path, data_spec,
                                                 raw_rows, fields, case)
        save_json(out / "cleaning_ledger.json", ledger)
        # Save the cleaned analysis table with original text values (leading zeros preserved).
        with (out / "analysis_data.csv").open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, lineterminator="\n")
            writer.writerow(fields)
            for raw in clean:
                writer.writerow(["" if raw.get(f) is None else str(raw.get(f)) for f in fields])
        # Copy the exact script bytes for reproducibility.
        shutil.copyfile(Path(__file__), out / "analysis_code.py")
        if isinstance(case.get("sql") or case.get("query"), str):
            (out / "query.sql").write_text(str(case.get("sql") or case.get("query")) + "\n", encoding="utf-8")
        if ledger["duplicates"].get("resolution") == "unresolved":
            raise RecordConflict(ledger["duplicates"]["rule"])
        rows = typed_rows(clean, fields, types)
        level_info = (mean_test_levels(case, question) if single_sample_ttest_requested(question)
                      else parse_confidence_level(case, question))
        if "alpha" in level_info:
            result["alpha"] = level_info["alpha"]
            result["alpha_evidence"] = level_info["alpha_evidence"]
        if loader.get("dialect") == "sqlite":
            with (out / "query_results.csv").open("w", encoding="utf-8", newline="") as handle:
                writer = csv.writer(handle, lineterminator="\n")
                writer.writerow(fields)
                for raw in clean:
                    writer.writerow(["" if raw.get(f) is None else str(raw.get(f)) for f in fields])
        result["analysis_mode"] = None
        contract = case.get("output_contract")
        contract_keys = list(contract.keys()) if isinstance(contract, dict) else (
            list(contract) if isinstance(contract, list) else [])
        task_type = str(case.get("task_type") or "").lower()
        regression_contract = task_type == "regression" or "r2" in contract_keys
        slope_request = question_asserts_any(question, ("斜率", "回归系数", "slope", "regression coefficient"))
        if slope_request and question_asserts_any(question, ("检验", "test", "p 值", "p-value", "显著")):
            level_info = mean_test_levels(case, question)
            if level_info.get("alpha_error"):
                level_info["estimand"] = "回归斜率"
            if "alpha" in level_info:
                result.update(alpha=level_info["alpha"], alpha_evidence=level_info["alpha_evidence"])
        predictive = any(k in contract_keys for k in ("rmse", "mae", "feature_importance")) or question_asserts_any(
            question, ("测试集", "留出集", "交叉验证", "test set", "held-out", "rmse", "mae"))
        unit_change = not predictive and unit_change_roles(question, numeric_columns(fields, types))
        group_origin = None
        if task_type == "classification" or any(k in contract_keys for k in ("accuracy", "confusion_matrix", "per_class_means")):
            mode = run_classification(rows, fields, types, case, result, out)
        elif unit_change or regression_contract and not predictive and (slope_request or (
                not case.get("target_column") and question_asserts_any(question, ("线性回归", "linear regression"))
                and (parse_inference_intent(question)["affirmative"]["interval"]
                     or question_asserts_any(question, ("预测", "自变量", "因变量"))))):
            if level_info.get("error") is not None:
                mode = run_confidence_level_unresolved(rows, fields, types, result, question, level_info)
            else:
                mode = run_correlation_regression(rows, fields, types, question, result, out, case=case,
                    level=level_info["level"], level_explicit=bool(level_info.get("explicit")))
                if "r2" in contract_keys:
                    result["r2"] = result["results"][0].get("r_squared")
                    result["uncertainty"].append("R² 为完整案例的样本内拟合优度。")
        elif regression_contract or any(k in contract_keys for k in ("rmse", "mae", "feature_importance")):
            mode = run_regression(rows, fields, types, case, result, out)
        else:
            before, after = paired_columns(fields, types, question)
            is_paired_binary = bool(before and after and types.get(before) == "binary"
                                    and types.get(after) == "binary")
            is_paired_numeric = bool(before and after and types.get(before) in ("numeric", "binary")
                                     and types.get(after) in ("numeric", "binary"))
            lower_names = {f.lower() for f in fields}
            is_fisher_summary = bool(("event" in lower_names and ("no_event" in lower_names or "no_events" in lower_names)))
            binary_design = None
            excluded_groups = set()
            if not (is_paired_binary or is_paired_numeric or is_fisher_summary):
                named, excluded_groups = group_instruction(question)
                if named:
                    if _explicit_hint_present(case, "group_column"):
                        if str(case["group_column"]).strip().casefold() != named:
                            raise ExplicitColumnError(f"题面分组 {named} 与 group_column={case['group_column']} 冲突")
                    else:
                        case = dict(case, group_column=named)
                        group_origin = "question"
                binary_design = detect_long_binary_design(fields, types, rows, question, case)
            group_field, outcome = choose_group_outcome(fields, types, rows, question, case)
            if (single_sample_ttest_requested(question) and (group_field or "").casefold() in _FLAG_FIELDS
                    and not _explicit_hint_present(case, "group_column")
                    and not re.search(r"各组|分组|组内|每组|各自|分别对", question)):
                group_field = None
            selected = binary_design["group_field"] if binary_design else group_field
            if selected and selected.casefold() in excluded_groups:
                raise ExplicitColumnError(f"分组列 {selected} 已被题面排除，请明确可用分组列。")
            q_lower = question.lower()
            matrix_requested = question_asserts_any(question, (
                "相关矩阵", "correlation matrix", "主成分", "pca"))
            pair_scope = question_asserts_any(question, (
                "逐对", "pairwise", "两两", "所有数值", "各变量", "每个变量"))
            has_corr = matrix_requested or (pair_scope and question_asserts_any(question, (
                "相关", "correlation", "correlations", "pearson", "皮尔逊")))
            has_correlation = question_asserts_any(question, ("相关", "correlation", "correlations", "回归", "regression", "斜率", "pearson"))
            has_group_test = any(token in q_lower for token in (
                "检验", "test", "p 值", "p-value", "p_value", "区间", "interval",
                "welch", "anova", "显著", "置信", "事后", "多重比较"))
            descriptive_only = any(token in q_lower for token in ("仅描述", "不做检验", "描述统计"))
            intent = parse_inference_intent(question)
            corr_test_hints = (
                "相关检验", "回归检验", "斜率检验", "pearson 检验", "pearson检验",
                "pearson test", "correlation test", "regression test", "slope test",
                "相关显著性", "回归显著性", "斜率显著性", "correlation significance",
                "slope significance", "correlation p", "regression p", "slope p")
            correlation_test_requested = question_asserts_any(question, corr_test_hints)
            numeric_pair = numeric_columns(fields, types)
            clauses = re.split(r"[。；;!?！？\n]", question)
            pearson_parts = [s for s in clauses if question_asserts_any(s, ("pearson", "皮尔逊"))
                             and not re.search(r"(?:不要|不必|无需|不做|不计算|禁止|勿|do not|skip|without)[^，,。;；]*(?:pearson|皮尔逊)", s, re.I)
                             ]
            coefficient_only = (len(pearson_parts) == 1
                and not intent["affirmative"]["pvalue"] and not intent["affirmative"]["test"]
                and not question_asserts_any(question, ("回归", "斜率", "预测", "区间", "显著", "均差", "welch",
                    "anova", "spearman", "kendall", "单调", "regression", "interval", "slope", "significance")))
            if not coefficient_only:
                pearson_parts = [s for s in pearson_parts if parse_inference_intent(s)["affirmative"]["pvalue"]]
            group_comparison = question_asserts_any(question, ("welch", "均差", "mean difference", "anova"))
            part = pearson_parts[0] if len(pearson_parts) == 1 else ""
            within = bool(re.search(r"组内|各组|每组|within (?:each )?group|by group", part, re.I))
            if part and len(numeric_pair) > 2:
                numeric_pair = [col for col in numeric_pair if re.search(
                    r"(?<![A-Za-z0-9_])" + re.escape(col) + r"(?![A-Za-z0-9_])", part, re.I)]
            scope_ok = (group_field and group_field not in numeric_pair
                        and (coefficient_only or not re.search(r"总体|全部样本|overall|pooled", part, re.I))
                        if within else not re.search(r"分层|分组", part))
            scoped = (part and len(numeric_pair) == 2 and not has_corr and scope_ok
                      and not re.search(r"单侧|回归|区间|spearman|one-sided|regression|interval|welch", part, re.I)
                      and (not group_comparison or question_asserts_any(question, ("welch",))))
            if scoped and group_comparison:
                # Only the comparison clause may identify the outcome or specify its test.
                question = "。".join(s for s in clauses if s not in pearson_parts)
                intent = parse_inference_intent(question)
                group_field, outcome = choose_group_outcome(fields, types, rows, question, case)
            positive_inference_request = bool(
                intent["affirmative"]["test"] or intent["affirmative"]["pvalue"]
                or intent["affirmative"]["interval"])
            if (group_field and outcome and len(unique_levels(rows, group_field)) == 2
                    and not (is_paired_numeric or is_paired_binary or is_fisher_summary or binary_design
                             or has_corr or rank_test_requested(question, "mann_whitney")
                             or targets_rank_effect(question))
                    and route_group_inference_for_rank(question, intent)[1]):
                level_info = mean_test_levels(case, question)
                if "alpha" in level_info:
                    result.update(alpha=level_info["alpha"], alpha_evidence=level_info["alpha_evidence"])
                if level_info.get("alpha_error"):
                    level_info["estimand"] = "两组总体均差"
            if is_paired_numeric and not is_paired_binary and not rank_test_requested(question, "wilcoxon"):
                pair_route, pair_p, _ = route_group_inference_for_rank(question, intent)
                if pair_p and not pair_route.startswith("descriptive"):
                    level_info = mean_test_levels(case, question)
                    if "alpha" in level_info:
                        result.update(alpha=level_info["alpha"], alpha_evidence=level_info["alpha_evidence"])
                    if level_info.get("alpha_error"):
                        level_info["estimand"] = "配对均差"
            level = level_info.get("level")
            level_explicit = bool(level_info.get("explicit"))
            if level_info.get("error") is not None:
                mode = run_confidence_level_unresolved(rows, fields, types, result, question, level_info)
            elif not (is_paired_numeric or is_paired_binary) and (pair_rows := align_long_pairs(
                    rows, fields, types, group_field, outcome, question, result)) is not None:
                if rank_test_requested(question, "wilcoxon") or re.search("单侧|左尾|右尾", question):
                    raise ExplicitColumnError("长表自动配对仅支持描述或双侧均差分析。")
                route, include_p, include_ci = route_group_inference_for_rank(question, intent)
                desc = route.startswith("descriptive")
                mode = run_paired_numeric(pair_rows, fields, types, question, result, out, case=case,
                    descriptive=desc, include_p=include_p,
                    include_ci=(route == "descriptive_with_ci" if desc else include_ci),
                    level=level, level_explicit=level_explicit)
            elif is_paired_binary:
                mode = run_paired_binary(rows, fields, types, case, question, result, out,
                                         level=level, level_explicit=level_explicit)
            elif is_paired_numeric:
                route, include_p, include_ci = route_group_inference_for_rank(question, intent)
                if route.startswith("descriptive"):
                    mode = run_paired_numeric(
                        rows, fields, types, question, result, out, descriptive=True,
                        include_ci=(route == "descriptive_with_ci"),
                        level=level, level_explicit=level_explicit)
                elif rank_test_requested(question, "wilcoxon"):
                    mode = run_wilcoxon_signed_rank(
                        rows, fields, types, question, result, out,
                        include_p=include_p, include_ci=include_ci,
                        level=level, level_explicit=level_explicit)
                else:
                    mode = run_paired_numeric(
                        rows, fields, types, question, result, out, case=case,
                        include_p=include_p, include_ci=include_ci,
                        level=level, level_explicit=level_explicit)
            elif binary_design is not None:
                if binary_design.get("unresolved"):
                    mode = run_binary_design_unresolved(
                        rows, fields, types, result, question,
                        binary_design.get("unresolved"))
                else:
                    try:
                        mode = run_two_group_binary(
                            rows, fields, types, case, question, result, out,
                            binary_design, level=level, level_explicit=level_explicit)
                    except BinaryDesignError as exc:
                        mode = run_binary_design_unresolved(
                            rows, fields, types, result, question, str(exc))
            elif is_fisher_summary:
                mode = run_fisher_summary(rows, fields, types, result, out, question,
                                          level=level, level_explicit=level_explicit)
            elif (not has_corr and len(numeric_columns(fields, types)) == 2
                  and question_asserts_any(question, ("单调相关", "单调关系", "单调关联", "秩相关", "spearman", "斯皮尔曼", "monotonic association", "monotonic relationship", "monotonic correlation"))
                  and not question_asserts_any(question, ("pearson", "皮尔逊", "kendall", "肯德尔", "回归", "regression", "组内", "分层", "各组"))):
                mode = run_monotone(rows, numeric_columns(fields, types), question, result, case)
            elif has_corr and len(matrix_vars := matrix_columns(fields, types, question)) >= 2:
                mode = run_correlation_matrix(rows, fields, types, question, result, out, matrix_vars)
            elif (part and not group_comparison and len(numeric_columns(fields, types)) > 2
                  and question_asserts_any(question, ("回归", "斜率", "regression", "slope"))):
                regression = "。".join(s for s in clauses if s != part).strip("。 ")
                result["results"] = []
                mode = "pearson"
                if not scoped or re.search(r"单侧|one-sided|spearman|kendall", regression, re.I):
                    result["errors"].append("请分句明确 Pearson 双侧检验与简单回归的变量及范围。")
                else:
                    try:
                        mode = run_correlation_regression(rows, fields, types, regression, result, out,
                            case=case, level=level, level_explicit=level_explicit, require_pair=True)
                    except ExplicitColumnError as exc:
                        result["errors"].append(str(exc))
                    scoped_pearson(rows, numeric_pair, result, group_field if within else None)
                    result["uncertainty"].append("回归与相关分别使用各自变量对的完整行，样本可能不同。")
            elif (part and not group_comparison and len(numeric_columns(fields, types)) == 2
                  and question_asserts_any(question, ("回归", "斜率", "regression", "slope"))
                  and not re.search(r"单侧|one-sided|spearman|kendall", question, re.I)):
                # A Pearson p-value clause must not consume a separate regression request.
                mode = run_correlation_regression(rows, fields, types, question, result, out, case=case,
                                                  level=level, level_explicit=level_explicit)
                if not result["results"] or any(item.get("correlation_p_value") is None
                                                for item in result["results"]):
                    result["errors"].append("部分样本无法同时估计 Pearson 双侧检验与回归，请核对样本量和方差。")
            elif part and not group_comparison and not scoped and (within or len(numeric_pair) != 2):
                result["results"] = []
                result["errors"].append("请明确 Pearson 分析的两列、分组字段及检验范围，暂未执行相关检验。")
                mode = "pearson"
            elif scoped and not group_comparison:
                result["results"] = []
                scoped_pearson(rows, numeric_pair, result, group_field if within else None,
                               test=not coefficient_only,
                               pooled=coefficient_only and question_asserts_any(part, ("总体", "全部样本", "overall", "pooled")))
                mode = "pearson"
            elif (has_correlation and len(numeric_columns(fields, types)) >= 2
                  and not (scoped and group_comparison)
                  and ((not positive_inference_request) or correlation_test_requested)):
                mode = run_correlation_regression(rows, fields, types, question, result, out, case=case,
                                                  level=level, level_explicit=level_explicit)
            elif group_field and outcome and len(unique_levels(rows, group_field)) == 2:
                route, include_p, include_ci = route_group_inference_for_rank(question, intent)
                median_parts = list(center_clauses(question, "中位数"))
                median_target = median_parts or question_asserts_any(question, (
                    "median difference", "difference in medians", "difference between medians",
                    "compare the medians", "compare group medians"))
                mean_target = any(center_clauses(question, "(?:平均值|均值|平均数)")) or question_asserts_any(
                    question, ("均差", "mean difference"))
                if (median_target and not rank_test_requested(question, "mann_whitney")
                        and not targets_rank_effect(question)
                        and (mean_target or not question_asserts_any(question, _OTHER_NAMED_TESTS))):
                    levels = unique_levels(rows, group_field)
                    samples = [np.asarray([r[outcome] for r in rows if r.get(group_field) is not None
                               and str(r[group_field]) == g and r.get(outcome) is not None], float)
                               for g in levels]
                    if not all(map(len, samples)):
                        raise ValueError("No valid observations in a median comparison group")
                    if mean_target and not route.startswith("descriptive"):
                        mode = run_two_group(rows, types, fields, question, result, out, case,
                                             include_p, include_ci, level, level_explicit)
                        # A test requested for the mean does not imply a second test.
                        local = parse_inference_intent("，".join(median_parts))["affirmative"]
                        extra = {"errors": result["errors"]}
                        median_contrast(*samples, levels, outcome, level,
                                        include_p and (local["test"] or local["pvalue"]),
                                        include_ci and local["interval"], extra)
                        for key in ("results", "uncertainty", "change_log"):
                            result[key].extend(extra[key])
                    else:
                        run_two_group_descriptive(rows, types, fields, question, result, out, case)
                        mode = median_contrast(*samples, levels, outcome, level, include_p, include_ci, result, question)
                        result["assumptions"][0]["evidence"] = str(result["results"][0]["group_n"])
                elif route.startswith("descriptive"):
                    mode = run_two_group_descriptive(
                        rows, types, fields, question, result, out, case,
                        include_ci=(route == "descriptive_with_ci"),
                        level=level, level_explicit=level_explicit)
                elif rank_test_requested(question, "mann_whitney") or targets_rank_effect(question):
                    mode = run_mann_whitney(
                        rows, types, fields, question, result, out, case,
                        include_p=include_p, include_ci=include_ci,
                        level=level, level_explicit=level_explicit)
                else:
                    mode = run_welch_outcomes(
                        rows, types, fields, question, result, out, case,
                        include_p=include_p, include_ci=include_ci,
                        level=level, level_explicit=level_explicit)
            elif group_field and outcome and len(unique_levels(rows, group_field)) >= 3:
                route, include_p, include_ci = route_group_inference_for_rank(question, intent)
                if route.startswith("descriptive"):
                    mode = run_multi_group_descriptive(
                        rows, types, fields, question, result, out, case,
                        include_ci=(route == "descriptive_with_ci"),
                        level=level, level_explicit=level_explicit)
                elif rank_test_requested(question, "kruskal"):
                    mode = run_kruskal_wallis(
                        rows, types, fields, question, result, out, case,
                        include_p=include_p, include_ci=include_ci,
                        level=level, level_explicit=level_explicit)
                else:
                    mode = run_multi_group(
                        rows, types, fields, question, result, out, case,
                        include_p=include_p, include_ci=include_ci,
                        level=level, level_explicit=level_explicit)
            elif has_correlation and len(numeric_columns(fields, types)) >= 2:
                mode = run_correlation_regression(rows, fields, types, question, result, out, case=case,
                                                  level=level, level_explicit=level_explicit)
            elif (single_sample_ttest_requested(question) and not group_field and outcome
                  and not is_paired_binary and not is_paired_numeric and not is_fisher_summary):
                mode = run_one_sample_ttest(rows, fields, types, question, result, out, case,
                                            level=level, level_explicit=level_explicit)
            else:
                mode = run_descriptive(rows, fields, types, result, question,
                                       level=level, level_explicit=level_explicit)
            if pearson_parts and group_comparison and mode in ("two_group_numeric", "multi_group_numeric") and not (
                    scoped and mode == "two_group_numeric"):
                result["errors"].append("尚未完成所要求的 Pearson 分析，请核实变量、分析范围及推断要求。")
            if scoped and mode == "two_group_numeric":
                scoped_pearson(rows, numeric_pair, result, group_field if within else None)
        result["analysis_mode"] = mode
        if mode == "unresolved_alpha" and level_info.get("estimand") == "回归斜率":
            slope_sensitivity(rows, fields, types, question, result, out, case, level_info)
        if not level_info.get("alpha_error") and level_info.get("source") != "default":
            result["confidence_level"] = level_info.get("level")
            result["confidence_level_source"] = level_info.get("source")
            result["confidence_level_evidence"] = level_info.get("evidence", [])
            if level_info.get("error") is not None:
                result["confidence_level_error"] = level_info.get("error")
        if mode not in ("classification", "regression"):
            selection_meta = column_selection_metadata(case, fields, types, rows, question)
            if selection_meta is not None:
                if group_origin:
                    selection_meta["group"]["source"] = group_origin
                result["column_selection"] = selection_meta
        result.setdefault("report_path", "report.md")
        result.setdefault("cleaning_ledger_path", "cleaning_ledger.json")
        result.setdefault("analysis_data_path", "analysis_data.csv")
        result.setdefault("analysis_code_path", "analysis_code.py")
        if result.get("figures") and "figure_path" not in result:
            result["figure_path"] = result["figures"][0]
        # Ensure every declared output_contract field exists; never fabricate values.
        missing_contract = []
        if isinstance(contract, dict):
            for key, spec in contract.items():
                if key not in result:
                    result[key] = None
                nullable = True
                if isinstance(spec, dict):
                    nullable = bool(spec.get("nullable", True))
                if result.get(key) is None and not nullable:
                    missing_contract.append(key)
        elif isinstance(contract, list):
            for key in contract:
                if key not in result:
                    result[key] = None
                if result.get(key) is None:
                    missing_contract.append(key)
        unhandled_intent = mode == "descriptive" and question_asserts_any(question, (
            "检验", "test", "anova", "fisher", "welch", "配对", "相关", "回归",
            "卡方", "chi-square", "kruskal", "秩和", "mann-whitney", "wilcoxon",
            "比例", "率", "趋势"))
        if (missing_contract or unhandled_intent or (mode in ("two_group_numeric", "two_group_median", "multi_group_numeric") and result.get("errors"))
                or (mode in ("one_sample_ttest", "correlation_regression", "spearman", "pearson") and result.get("errors"))
                or mode in ("unresolved_alpha", "unresolved_confidence_level", "unresolved_binary_design",
                            "unresolved_rank_test", "unresolved_welch")):
            result["status"] = "partial"
            if missing_contract:
                result["errors"].append("contract fields unresolvable by deterministic helper: " + ", ".join(missing_contract))
                result["uncertainty"].append("以下契约字段未能由当前数据或已实现分析分支计算：" + ", ".join(missing_contract) + "；调用 Agent 必须补充真实分析后再交付，不得填造。")
            if unhandled_intent:
                result["errors"].append("question requires an inferential design not covered by deterministic helper; descriptive output left as partial starting point")
                result["uncertainty"].append("题面要求的推断设计未被确定性脚本覆盖；当前仅给出描述统计，调用 Agent 必须按题面补充真实检验、效应量和区间。")
        else:
            result["status"] = "complete"
        # Write report before artifacts manifest so its hash is included.
        report_text = build_report(result, mode)
        (out / "report.md").write_text(report_text, encoding="utf-8")
        result["report_path"] = "report.md" if not isinstance(contract, dict) or "report_path" in contract else result.get("report_path", "report.md")
        # Artifact manifest: every file except result.json itself.
        artifacts = []
        kind_map = {".py": "code", ".md": "report", ".json": "table",
                    ".csv": "table", ".svg": "plot", ".png": "plot", ".sql": "code"}
        for path in sorted(out.iterdir()):
            if not path.is_file() or path.name == "result.json":
                continue
            artifacts.append({
                "path": path.name,
                "kind": kind_map.get(path.suffix.lower(), "artifact"),
                "sha256": sha256_file(path),
            })
        result["artifacts"] = artifacts
        save_json(out / "result.json", result)
        print(json.dumps({"status": result["status"], "analysis_mode": mode,
                          "output": str(out), "artifacts": len(artifacts)}, ensure_ascii=False))
    except Exception as exc:  # noqa: BLE001
        explicit_error = isinstance(exc, (ExplicitColumnError, RecordConflict))
        if isinstance(exc, RecordConflict):
            result["status"] = "partial"
            result["analysis_mode"] = "unresolved_record_key"
            result["errors"].append(str(exc))
            result["uncertainty"].append(str(exc))
        elif explicit_error:
            result["status"] = "partial"
            result["analysis_mode"] = "unresolved_columns"
            result["errors"].append(str(exc))
            result["uncertainty"].append(
                "显式列提示无法解析为可用实际字段；脚本未静默回退启发式，也未输出任何组间估计；"
                "调用 Agent 必须核对 case.json 的列名、字段类型和数据字典后再分析。")
        else:
            result["status"] = "failed"
            result["analysis_mode"] = mode
            result["errors"].append(f"{exc!r}")
            result["uncertainty"].append("确定性脚本在完成分析前遇到错误；保留已有清洗证据并标明失败，调用 Agent 须检查输入/运行时并恢复，不得伪造结果。")
        try:
            case_obj = locals().get("case")
            contract = case_obj.get("output_contract") if isinstance(case_obj, dict) else None
            if isinstance(contract, dict):
                for key, spec in contract.items():
                    if key not in result:
                        result[key] = None
                    nullable = bool(spec.get("nullable", True)) if isinstance(spec, dict) else True
                    if result.get(key) is None and not nullable:
                        result["errors"].append(
                            "contract field unresolvable by deterministic helper: " + key)
            elif isinstance(contract, list):
                for key in contract:
                    if key not in result:
                        result[key] = None
                    if result.get(key) is None:
                        result["errors"].append(
                            "contract field unresolvable by deterministic helper: " + key)
            if ledger:
                save_json(out / "cleaning_ledger.json", ledger)
            if not (out / "analysis_code.py").exists():
                shutil.copyfile(Path(__file__), out / "analysis_code.py")
            report_text = build_report(result, result["analysis_mode"] or "descriptive")
            (out / "report.md").write_text(report_text, encoding="utf-8")
            artifacts = []
            kind_map = {".py": "code", ".md": "report", ".json": "table",
                        ".csv": "table", ".svg": "plot", ".png": "plot", ".sql": "code"}
            for path in sorted(out.iterdir()):
                if path.is_file() and path.name != "result.json":
                    artifacts.append({"path": path.name,
                                      "kind": kind_map.get(path.suffix.lower(), "artifact"),
                                      "sha256": sha256_file(path)})
            result["artifacts"] = artifacts
            save_json(out / "result.json", result)
        except Exception:  # noqa: BLE001
            pass
        if explicit_error:
            print(json.dumps({"status": result["status"],
                              "analysis_mode": result["analysis_mode"],
                              "output": str(out), "errors": result["errors"]},
                             ensure_ascii=False))
            return
        print(json.dumps({"status": "failed", "error": repr(exc), "output": str(out)},
                         ensure_ascii=False), file=sys.stderr)
        raise


if __name__ == "__main__":
    main()
