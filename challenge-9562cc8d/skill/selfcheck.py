#!/usr/bin/env python3
"""Stdlib-only self-check for a research-data-visualization output directory.

Usage:
    python3 selfcheck.py <output_dir> [--json]

Verifies artifact presence, strict JSON (no NaN/Infinity), output_contract
bookkeeping, recorded sha256 hashes, PNG 300-dpi metadata, PDF header and the
deterministic run log. It only reads files; it never modifies the output.
Exit code 0 = all checks passed, 1 = at least one check failed, 2 = usage error.
"""
import csv
import hashlib
import json
import pathlib
import struct
import sys


def _strict_loads(text):
    def _reject(const):
        raise ValueError("non-finite JSON constant: " + const)
    return json.loads(text, parse_constant=_reject)


def _sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _png_phys_dpi(path):
    data = path.read_bytes()
    if data[:8] != b"\x89PNG\r\n\x1a\n":
        return None
    i = 8
    while i + 8 <= len(data):
        length, ctype = struct.unpack(">I4s", data[i:i + 8])
        body = data[i + 8:i + 8 + length]
        if ctype == b"pHYs" and len(body) >= 9:
            ppux, ppuy, unit = struct.unpack(">IIB", body[:9])
            if unit == 1:
                return (round(ppux * 0.0254, 2), round(ppuy * 0.0254, 2))
        i += 12 + length
    return None


def run(out_dir):
    out = pathlib.Path(out_dir)
    checks = []

    def add(name, ok, detail=""):
        checks.append({"name": name, "ok": bool(ok), "detail": str(detail)})

    add("output_dir_exists", out.is_dir(), out)
    if not out.is_dir():
        return checks

    required = ["figure.pdf", "figure.png", "result.json", "caption.txt",
                "provenance.json", "quality_report.json"]
    for name in required:
        p = out / name
        add("artifact:" + name, p.is_file() and p.stat().st_size > 0,
            f"{p.stat().st_size} bytes" if p.is_file() else "missing")
    code_candidates = ["plot_code.py"] + sorted(
        p.name for p in out.glob("*.py") if p.name != "plot_code.py")
    code_name = next((n for n in code_candidates if (out / n).is_file()), None)
    add("artifact:plot_code.py", code_name is not None, code_name or "missing")

    docs = {}
    for name in ("result.json", "provenance.json", "quality_report.json"):
        p = out / name
        if not p.is_file():
            docs[name] = None
            continue
        try:
            docs[name] = _strict_loads(p.read_text(encoding="utf-8"))
            add("strict_json:" + name, True, "no NaN/Infinity")
        except Exception as exc:  # noqa: BLE001
            docs[name] = None
            add("strict_json:" + name, False, f"{type(exc).__name__}: {exc}")

    rules = None
    if (out / "rules.json").is_file():
        try:
            rules = _strict_loads((out / "rules.json").read_text(encoding="utf-8"))
            add("strict_json:rules.json", True, "no NaN/Infinity")
        except Exception as exc:  # noqa: BLE001
            add("strict_json:rules.json", False, f"{type(exc).__name__}: {exc}")

    result = docs.get("result.json")
    if isinstance(result, dict):
        add("result:case_id", bool(str(result.get("case_id") or "").strip()),
            result.get("case_id"))
        add("result:status", bool(str(result.get("status") or "").strip()),
            result.get("status"))
        add("result:sources", isinstance(result.get("sources"), list) and
            len(result.get("sources") or []) > 0, result.get("sources"))
        add("result:uncertainty", isinstance(result.get("uncertainty"), list) and
            len(result.get("uncertainty") or []) > 0, len(result.get("uncertainty") or []))
        add("result:change_log", isinstance(result.get("change_log"), list) and
            len(result.get("change_log") or []) > 0, len(result.get("change_log") or []))
        add("result:chart_type", bool(result.get("chart_type")),
            result.get("chart_type"))
        fields = result.get("output_contract_fields")
        values = result.get("output_contract_values")
        missing = result.get("output_contract_missing")
        add("contract:fields_list", isinstance(fields, list), fields)
        if isinstance(fields, list) and isinstance(values, dict):
            add("contract:values_cover_fields",
                sorted(values.keys()) == sorted(str(f) for f in fields),
                f"{len(fields)} fields")
        if isinstance(missing, list):
            add("contract:missing_consistent",
                isinstance(result.get("output_contract_values"), dict),
                f"missing={missing}")

    def _hash_check(label, key, filename):
        if isinstance(result, dict) and result.get(key) and (out / filename).is_file():
            add("sha256:" + label,
                result[key] == _sha(out / filename), filename)
        elif isinstance(result, dict) and result.get(key):
            add("sha256:" + label, False, f"{filename} missing")

    _hash_check("plot_code", "plot_code_sha256", code_name or "plot_code.py")
    _hash_check("data_snapshot", "data_snapshot_sha256", "data_snapshot.csv")
    _hash_check("rules", "rules_sha256", "rules.json")
    _hash_check("run_log", "run_log_sha256", "run_log.jsonl")

    if (out / "data_snapshot.csv").is_file():
        try:
            with (out / "data_snapshot.csv").open(newline="", encoding="utf-8") as fh:
                rows = sum(1 for _ in csv.reader(fh)) - 1
            q = docs.get("quality_report.json") or {}
            add("snapshot:row_count",
                not isinstance(q.get("rows"), int) or rows == q.get("rows"),
                f"csv_rows={rows} quality_rows={q.get('rows')}")
        except Exception as exc:  # noqa: BLE001
            add("snapshot:row_count", False, str(exc))

    if (out / "run_log.jsonl").is_file():
        try:
            steps = []
            for line in (out / "run_log.jsonl").read_text(
                    encoding="utf-8").splitlines():
                if line.strip():
                    steps.append(_strict_loads(line))
            names = [s.get("name") for s in steps]
            ordered = [s.get("step") for s in steps] == list(
                range(1, len(steps) + 1))
            add("run_log:jsonl_strict", len(steps) > 0 and ordered,
                f"{len(steps)} steps: {names}")
            add("run_log:deterministic_fields",
                all(not any(k in s for k in ("timestamp", "time", "at"))
                    for s in steps), "no timestamps")
        except Exception as exc:  # noqa: BLE001
            add("run_log:jsonl_strict", False, str(exc))

    caption = out / "caption.txt"
    if caption.is_file():
        add("caption:non_empty", len(caption.read_text(encoding="utf-8").strip()) > 0,
            "")

    pdf = out / "figure.pdf"
    if pdf.is_file():
        b = pdf.read_bytes()
        add("pdf:header", b.startswith(b"%PDF-"), b[:8].decode("latin-1"))
        add("pdf:no_type3", b"/Type3" not in b, "Type-42/TrueType expected")

    png = out / "figure.png"
    if png.is_file():
        dpi = _png_phys_dpi(png)
        add("png:dpi_300", dpi is not None and abs(dpi[0] - 300) <= 2
            and abs(dpi[1] - 300) <= 2, dpi)

    q = docs.get("quality_report.json") or {}
    if isinstance(q, dict) and q:
        add("quality:width_exact", q.get("figure_width_exact") is True,
            f"{q.get('figure_width_actual_mm')} mm")
        rc = q.get("readability_check") or {}
        if isinstance(rc, dict) and rc:
            add("quality:readability_all_passed",
                rc.get("all_passed") is True,
                "failed=" + ",".join(rc.get("failed_checks") or []))

    if isinstance(rules, dict) and isinstance(result, dict):
        sel = rules.get("chart_selection") or {}
        add("rules:chart_type_matches",
            sel.get("chart_type") == result.get("chart_type"),
            f"{sel.get('chart_type')} vs {result.get('chart_type')}")

    return checks


def main(argv):
    if len(argv) < 2 or argv[1] in ("-h", "--help"):
        print(__doc__.strip())
        return 2
    out_dir = argv[1]
    as_json = "--json" in argv[2:]
    checks = run(out_dir)
    failed = [c for c in checks if not c["ok"]]
    if as_json:
        print(json.dumps({"ok": not failed, "checks": checks},
                         indent=2, ensure_ascii=False, sort_keys=True))
    else:
        for c in checks:
            mark = "PASS" if c["ok"] else "FAIL"
            print(f"[{mark}] {c['name']}" + (f" — {c['detail']}" if c["detail"] else ""))
        print(f"\n{len(checks) - len(failed)}/{len(checks)} checks passed")
    return 0 if not failed else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
