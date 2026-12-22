"""Offline synthetic checks for independent samples and regression. No case data required."""
import argparse
import csv
import re
import json
import math
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

EXAMPLES = {
    "opposite": ([1, 1, 2, 2, 3, 4, 50], [2, 3, 4, 4, 5, 6, 7, 8]),
    "same_mean": ([1, 1, 7], [2, 3, 4]),
    "same_wins": ([1, 1, 5, 13], [2, 3, 3, 4]),
}


def read_samples(path):
    groups = {"A": [], "B": []}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, strict=True)
        if next(reader, None) != ["arm", "response"]:
            raise ValueError("expected header arm,response")
        for row in reader:
            if (len(row) != 2 or row[0] not in groups or
                    not re.fullmatch(r"[+-]?[0-9]+(?:\.[0-9]+)?", row[1]) or
                    not math.isfinite(float(row[1]))):
                raise ValueError(f"line {reader.line_num}: expected A or B and a finite decimal")
            groups[row[0]].append(row[1])
    a, b = groups.values()
    if not a or not b or len(a)*len(b) > 1000000:
        raise ValueError("require both arms and at most 1000000 cross-group pairs")
    return a, b


def check(folder, a, b):
    inp, out = folder / "input", folder / "out"
    inp.mkdir(parents=True)
    case = dict(group_column="arm", outcome_column="response",
                question="两独立组仅描述均值差和秩双列相关，不做检验。")
    (inp / "case.json").write_text(json.dumps(case), encoding="utf8")
    rows = [f"{g},{v}\n" for g, values in (("A", a), ("B", b)) for v in values]
    (inp / "data.csv").write_text("arm,response\n" + "".join(rows), encoding="utf8")
    subprocess.run([sys.executable, "-B", Path(__file__).with_name("analyze.py"), inp, out],
                   check=True, timeout=60, stdout=subprocess.DEVNULL)
    data = json.loads((out / "result.json").read_text(encoding="utf8"))
    r, = data["results"]
    report = (out / "report.md").read_text(encoding="utf8")
    a, b = list(map(Fraction, a)), list(map(Fraction, b))
    wins = sum(x > y for x in a for y in b)
    losses = sum(x < y for x in a for y in b)
    pairs = len(a) * len(b)
    diff = Fraction(sum(a), len(a)) - Fraction(sum(b), len(b))
    rank = Fraction(wins - losses, pairs)
    expected = dict(raw_mean_difference=diff, rank_biserial=rank)
    checks = dict(complete=data["status"] == "complete", counts=r["group_n"] == {"A": len(a), "B": len(b)},
                  descriptive=r["test_performed"] is False and r["p_value"] is None and r["confidence_interval"] is None,
                  report=bool(r["interpretation"]) and r["interpretation"] in report)
    for key, value in expected.items():
        checks[key] = math.isclose(r["effect_size"][key], value, abs_tol=1e-12, rel_tol=1e-10)
    print(folder.name, wins, losses, pairs-wins-losses, str(diff), str(rank), checks)
    audit = dict(contrast="A-B", wins=wins, losses=losses, ties=pairs-wins-losses,
                 expected={k: str(v) for k, v in expected.items()},
                 observed={k: r["effect_size"][k] for k in expected}, checks=checks)
    (folder / "audit.json").write_text(json.dumps(audit, indent=2), encoding="utf8")
    return all(checks.values())


def check_prediction(root, x):
    import statsmodels.api as sm

    inp, out = root / "input", root / "out"
    inp.mkdir()
    xs = list(range(1, 9))
    ys = [4, 6, 7, 12, 11, 15, 17, 18]
    q = (f"用 X 预测 Y，拟合简单线性回归。当 X={x} 时给出 Y 的预测均值"
         "及其双侧95%置信区间，并给出同一点单个新观测的双侧95%预测区间。")
    (inp / "case.json").write_text(json.dumps({"question": q}), encoding="utf8")
    with (inp / "data.csv").open("w", newline="", encoding="utf8") as stream:
        csv.writer(stream).writerows([("X", "Y"), *zip(xs, ys)])
    subprocess.run([sys.executable, "-B", Path(__file__).with_name("analyze.py"), inp, out],
                   check=True, timeout=60, stdout=subprocess.DEVNULL)
    model = sm.OLS(ys, sm.add_constant(xs)).fit()
    ref = model.get_prediction([[1, x]]).summary_frame(alpha=.05).iloc[0]
    data = json.loads((out / "result.json").read_text(encoding="utf8"))
    report = (out / "report.md").read_text(encoding="utf8")
    point, = data["results"][0]["mean_predictions"]
    expected = {"mean_confidence_interval": [ref.mean_ci_lower, ref.mean_ci_upper],
                "prediction_interval": [ref.obs_ci_lower, ref.obs_ci_upper]}
    checks = {"complete": data["status"] == "complete", "x": point["x"] == x,
              "range": point["extrapolation"] == (x < min(xs) or x > max(xs)),
              "mean": math.isclose(point["mean"], ref["mean"], abs_tol=1e-10)}
    for key, label in zip(expected, ("条件均值置信区间", "单个新观测预测区间")):
        ends = point.get(key) or []
        checks[key] = len(ends) == 2 and all(math.isclose(a, b, abs_tol=1e-10)
                                             for a, b in zip(ends, expected[key]))
        matches = re.findall(label + r"\s*\[([^,]+),\s*([^\]]+)\]", report)
        checks[label] = bool(matches) and all(
            math.isclose(float(a), b, rel_tol=1e-7, abs_tol=1e-8)
            for pair in matches for a, b in zip(pair, expected[key]))
    audit = dict(expected=expected, expected_mean=ref["mean"], observed=point, checks=checks)
    (root / "audit.json").write_text(json.dumps(audit, indent=2, ensure_ascii=False), encoding="utf8")
    print(checks)
    if not all(checks.values()):
        raise SystemExit(1)


def run(root, examples):
    print("case wins losses ties mean_difference rank_biserial checks")
    results = [check(root / name, a, b) for name, (a, b) in examples.items()]
    if not all(results):
        raise SystemExit(1)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--save", type=Path, help="New directory for synthetic inputs and outputs")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--at", type=float, help="Audit two regression intervals at X (requires statsmodels)")
    mode.add_argument("--csv", type=Path, help="Check a new arm,response CSV (A and B, decimal values)")
    args = parser.parse_args()
    try:
        examples = {"custom": read_samples(args.csv)} if args.csv else EXAMPLES
    except (ValueError, OSError, csv.Error) as exc:
        parser.error(str(exc))
    if args.at is not None and not 0 <= args.at <= 12:
        parser.error("choose X in [0,12]")
    def execute(root):
        if args.at is not None:
            check_prediction(root, args.at)
        else:
            run(root, examples)

    if args.save:
        args.save.mkdir(parents=True, exist_ok=False)
        execute(args.save)
    else:
        with tempfile.TemporaryDirectory() as tmp:
            execute(Path(tmp))
