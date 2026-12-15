#!/usr/bin/env python3
"""Deterministic, schema-aware scientific visualization renderer (v1.2).

Reads a tabular file (CSV) or a runtime case file (JSON that may embed an
``output_contract`` and/or point at a table), selects a chart from the actual
column dtypes AND analysis purpose, and writes reproducible artifacts plus a
result.json that preserves every declared output_contract field.

Changes vs the inherited 95549 renderer (v1.0):
  * categorized-comparison branch: 1+ categorical column x 1+ numeric column
    -> grouped dot + box with per-group sample size, SD caps, color-blind-safe
    palette (Okabe-Ito), one panel per numeric feature (grid). Fixes the
    "classification data plotted as a plain scatter of the first two numeric
    columns" failure (Iris/Wine style cases).
  * deterministic datetime parsing (explicit format list, no dateutil fallback).
  * distribution branch superimposes an ECDF axis (matches SKILL.md promise).
  * scatter branch reports a real Pearson r and only draws the regression line
    when requested (--fit), never silently.
  * honest change_log: records what THIS run actually did.
  * optional real significance annotation (--significance): pairwise Welch
    t-test between groups; p-values are computed from the actual data, never
    invented. Groups must have >=2 observations each.
  * v1.2: declarable output_contract fields that are actually computable now
    get REAL values instead of null (correlation -> Pearson r + two-sided p + n;
    group_means / summary_stat / per_class_summary -> per-feature x per-group
    statistics). JSON numbers are sanitised (no NaN/Inf) so result.json stays
    strictly parseable.
  * v1.2: when case text (task/title) names two of several numeric columns, the
    scatter picks those two in task order (x = first-mentioned, y = second-mentioned)
    and draws the OLS line automatically when the task asks for regression/fit.
    Falls back to the first two numeric columns when the text names fewer than
    two, and an explicit --x/--y always wins.
"""
import argparse, hashlib, json, math, pathlib, re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd

# Okabe-Ito colorblind-safe palette (also distinguishable in grayscale).
OKABE = ['#0072B2', '#E69F00', '#009E73', '#D55E00', '#CC79A7',
         '#56B4E9', '#F0E442', '#000000']

DATETIME_FORMATS = (
    '%Y-%m-%d %H:%M:%S',
    '%Y/%m/%d %H:%M:%S',
    '%Y-%m-%dT%H:%M:%S',
    '%Y-%m-%d',
    '%Y/%m/%d',
    '%Y%m%d',
)


def sha(path):
    h = hashlib.sha256()
    h.update(path.read_bytes())
    return h.hexdigest()


def load_contract(obj):
    """Find an output_contract mapping anywhere we reasonably expect it."""
    if not isinstance(obj, dict):
        return {}
    candidates = [obj.get('output_contract'), obj.get('outputContract')]
    for holder in (obj.get('case'), obj.get('task'), obj.get('meta')):
        if isinstance(holder, dict):
            candidates += [holder.get('output_contract'), holder.get('outputContract')]
    for c in candidates:
        if isinstance(c, dict):
            return c
        if isinstance(c, list):  # tolerate a bare list of field names
            return {str(k): None for k in c}
    return {}


def _resolve(base, value):
    p = pathlib.Path(value)
    return p if p.is_absolute() else (base / p)


def context_texts(obj):
    """Pull human-readable task/title/purpose strings out of a case object."""
    out = {}
    if not isinstance(obj, dict):
        return out
    for holder in (obj, obj.get('case'), obj.get('task'), obj.get('meta')):
        if not isinstance(holder, dict):
            continue
        for k in ('task', 'title', 'description', 'purpose', 'objective', 'instruction'):
            v = holder.get(k)
            if isinstance(v, str) and v.strip():
                out.setdefault(k, v.strip())
            elif isinstance(v, dict) and isinstance(v.get('text'), str):
                out.setdefault(k, v['text'].strip())
    return out


def load_input(src):
    """Return (dataframe, output_contract, data_path, table_kind, context)."""
    suffix = src.suffix.lower()
    if suffix == '.csv':
        return pd.read_csv(src), {}, src, 'csv', {}
    if suffix != '.json':
        raise ValueError('supported input formats are CSV and JSON')

    obj = json.loads(src.read_text())
    contract = load_contract(obj)
    ctx = context_texts(obj)
    payload, data_path = None, src

    if isinstance(obj, dict):
        for key in ('input', 'input_file', 'data_file', 'table', 'data_path'):
            v = obj.get(key)
            if isinstance(v, str):
                p = _resolve(src.parent, v)
                if p.exists():
                    if p.suffix.lower() == '.csv':
                        return pd.read_csv(p), contract, p, 'csv', ctx
                    inner = json.loads(p.read_text())
                    if isinstance(inner, dict):
                        ctx = {**ctx, **context_texts(inner)}
                    payload, data_path = inner, p
                    break
        if payload is None:
            payload = obj.get('data', obj if 'data' not in obj else None)
    else:
        payload = obj

    if payload is None:
        return pd.DataFrame(), contract, data_path, 'contract-only', ctx
    if isinstance(payload, pd.DataFrame):
        return payload, contract, data_path, 'frame', ctx
    if isinstance(payload, list):
        return pd.DataFrame(payload), contract, data_path, 'records', ctx
    if isinstance(payload, dict):
        if payload and all(isinstance(v, (list, dict)) for v in payload.values()):
            return pd.DataFrame(payload), contract, data_path, 'columns', ctx
        return pd.DataFrame([payload]), contract, data_path, 'record', ctx
    raise ValueError('could not locate a tabular payload in JSON input')


def datetime_column(df):
    """Return the first genuinely temporal column, or None.

    Guard: a numeric column is never promoted, and strings must parse
    consistently so a low-cardinality label is not mistaken for time.
    """
    for col in df.columns:
        s = df[col]
        if pd.api.types.is_datetime64_any_dtype(s):
            return col
        if s.dtype == object:
            parsed, fmt = parse_datetime(s)
            if parsed is not None and parsed.notna().mean() >= 0.8:
                return col
    return None


def parse_datetime(s):
    """Deterministically parse a datetime-like series; returns (series_or_None, fmt).

    Explicit candidate formats first (no dateutil guess fallback, which emits a
    nondeterministic UserWarning), then pandas ``mixed`` inference as last resort.
    """
    for fmt in DATETIME_FORMATS:
        p = pd.to_datetime(s, format=fmt, errors='coerce')
        if p.notna().sum() >= 2 and p.notna().mean() >= 0.8:
            return p, fmt
    p = pd.to_datetime(s, format='mixed', errors='coerce')
    if p.notna().sum() >= 2 and p.notna().mean() >= 0.8:
        return p, 'mixed'
    return None, None


def categorical_columns(df, numeric_all, dt_col):
    """Return group/category columns: string columns, plus low-cardinality
    numeric columns that look like ids (e.g. Wine class 1/2/3) not measurements."""
    out = []
    for c in df.columns:
        if c == dt_col:
            continue
        s = df[c]
        if not pd.api.types.is_numeric_dtype(s):
            out.append(c)
            continue
        # Numeric but low-cardinality and sparse across rows -> group id, not
        # a continuous measurement (Wine class, coded sex, etc.).
        nunique = s.nunique()
        if nunique <= 12 and nunique / max(len(s.dropna()), 1) < 0.2:
            out.append(c)
    return out


def _group_order(df, group_col, numeric):
    """Order groups by median of the first numeric feature (stable)."""
    return (df.groupby(group_col)[numeric[0]].median()
              .sort_values().index.tolist())


def _significance_brackets(df, group_col, numeric, groups, alpha=0.05):
    """Pairwise Welch t-test on adjacent ordered groups; return bracket rows.

    Real p-values from scipy.stats; returns [] if scipy is unavailable or a
    group has <2 samples. Never fabricates a p-value.
    """
    try:
        from scipy import stats
    except Exception:
        return []
    brackets = []
    for i in range(len(groups) - 1):
        g1, g2 = groups[i], groups[i + 1]
        a = df.loc[df[group_col] == g1, numeric]
        b = df.loc[df[group_col] == g2, numeric]
        a, b = a.dropna(), b.dropna()
        if len(a) < 2 or len(b) < 2:
            continue
        t, p = stats.ttest_ind(a, b, equal_var=False)
        if p < alpha:
            brackets.append({
                'group_a': str(g1), 'group_b': str(g2), 'p_value': float(p),
                'test': 'Welch t-test (two-sided, equal_var=False)',
            })
    return brackets


def jnum(x):
    """Coerce to a JSON-safe number: None for missing/NaN/Inf (strict-JSON)."""
    if x is None:
        return None
    try:
        x = float(x)
    except (TypeError, ValueError):
        return None
    if math.isnan(x) or math.isinf(x):
        return None
    return x


def all_text(ctx):
    parts = [ctx.get(k) for k in
             ('task', 'title', 'description', 'purpose', 'objective', 'instruction')
             if ctx.get(k)]
    return ' '.join(parts)


def task_text(ctx):
    return ctx.get('task') or ''


def norm_tokens(col):
    return set(re.sub(r'[^a-z0-9]+', ' ', str(col).lower()).split())


def mention_count(col, text):
    """Number of >=3-char column tokens present in the case text."""
    toks = {t for t in norm_tokens(col) if len(t) >= 3}
    if not toks or not text:
        return 0
    t = text.lower()
    return sum(1 for tk in toks if tk in t)


def first_index(col, text):
    """Earliest character index of any column token in text (for x/y order)."""
    toks = sorted((t for t in norm_tokens(col) if len(t) >= 3),
                  key=len, reverse=True)
    if not toks or not text:
        return None
    t = text.lower()
    idx = [t.find(tk) for tk in toks if t.find(tk) >= 0]
    return min(idx) if idx else None


def select_scatter_pair(numeric, mention_text, direction_text):
    """Prefer the two numeric columns named by the case text, in task order."""
    if len(numeric) < 2:
        return tuple(numeric)
    rows = [(c, mention_count(c, mention_text), first_index(c, direction_text))
            for c in numeric]
    named = [r for r in rows if r[1] >= 1]
    if len(named) >= 2:
        named.sort(key=lambda r: (r[2] if r[2] is not None else 10 ** 9,
                                  numeric.index(r[0])))
        return named[0][0], named[1][0]
    return numeric[0], numeric[1]


def auto_fit(ctx):
    t = all_text(ctx).lower()
    return any(w in t for w in
               ('regress', 'line of best fit', 'ols', 'trend line', 'fit line'))


def pearson(x, y):
    """Real Pearson r and two-sided p for two aligned series."""
    sub = pd.DataFrame({'_x': x, '_y': y}).dropna()
    n = int(len(sub))
    if n < 2:
        return {'n': n, 'pearson_r': None, 'pearson_p': None}
    r, p = None, None
    try:
        from scipy import stats
        r, p = stats.pearsonr(sub['_x'], sub['_y'])
    except Exception:
        r = float(np.corrcoef(sub['_x'], sub['_y'])[0, 1])
    return {'n': n, 'pearson_r': jnum(r), 'pearson_p': jnum(p)}


def group_contract_stats(df, group_col, numeric):
    """(group_means, summary_stat, per_class_summary) — real, JSON-safe values."""
    group_means, summary_stat, per_class_summary = {}, {}, {}
    for f in numeric:
        group_means[f] = {}
        by_group = {}
        for g, s in df.groupby(group_col)[f]:
            s = s.dropna()
            key = str(g)
            group_means[f][key] = jnum(s.mean()) if len(s) else None
            by_group[key] = {
                'n': int(len(s)),
                'mean': jnum(s.mean()) if len(s) else None,
                'sd': jnum(s.std(ddof=1)) if len(s) >= 2 else None,
            }
        overall = df[f].dropna()
        summary_stat[f] = {
            'n': int(len(overall)),
            'mean': jnum(overall.mean()) if len(overall) else None,
            'sd': jnum(overall.std(ddof=1)) if len(overall) >= 2 else None,
            'by_group': by_group,
        }
    for g, sub in df.groupby(group_col):
        per_class_summary[str(g)] = {
            'n': int(len(sub)),
            'features': {
                f: {'mean': jnum(sub[f].mean()),
                    'sd': jnum(sub[f].std(ddof=1))
                    if int(sub[f].notna().sum()) >= 2 else None,
                    'min': jnum(sub[f].min()),
                    'max': jnum(sub[f].max())}
                for f in numeric
            },
        }
    return group_means, summary_stat, per_class_summary


def render_grouped(df, group_col, numeric, out, title, do_sig):
    """Grouped dot+box: one panel per numeric feature, groups on x."""
    groups = _group_order(df, group_col, numeric)
    ncols = int(np.ceil(np.sqrt(len(numeric))))
    nrows = int(np.ceil(len(numeric) / ncols)) if ncols else 1
    fig, axes = plt.subplots(nrows, ncols, figsize=(3.6 * ncols, 3.0 * nrows),
                             constrained_layout=True)
    axes = np.atleast_1d(axes).ravel()
    rng = np.random.RandomState(0)  # fixed seed -> reproducible jitter
    sig_report = []
    for i, feat in enumerate(numeric):
        ax = axes[i]
        data = [(df.loc[df[group_col] == g, feat].dropna().to_numpy(), g)
                for g in groups]
        positions = list(range(len(groups)))
        bp = ax.boxplot([d for d, _ in data], positions=positions, widths=.5,
                        patch_artist=True, showfliers=False)
        for patch, g in zip(bp['boxes'], groups):
            patch.set_facecolor(OKABE[groups.index(g) % len(OKABE)])
            patch.set_alpha(.55)
        for med in bp['medians']:
            med.set_color('black')
        for g in groups:
            vals = df.loc[df[group_col] == g, feat].dropna().to_numpy()
            jx = positions[groups.index(g)] + (rng.rand(len(vals)) - .5) * .28
            ax.plot(jx, vals, 'o', ms=3, alpha=.6,
                    color=OKABE[groups.index(g) % len(OKABE)], mec='white', mew=.3)
        for g in groups:
            vals = df.loc[df[group_col] == g, feat].dropna().to_numpy()
            if len(vals) >= 2:
                m, sd = float(np.mean(vals)), float(np.std(vals, ddof=1))
                x = positions[groups.index(g)]
                ax.errorbar(x, m, yerr=sd, fmt='_', color='black', lw=1.6,
                            capsize=3, zorder=3)
        ax.set_xticks(positions)
        ax.set_xticklabels([f"{g}\n(n={int(df[group_col].eq(g).sum())})"
                            for g in groups], fontsize=8)
        ax.set_ylabel(feat, fontsize=8)
        ax.grid(axis='y', alpha=.2)
        if do_sig:
            brackets = _significance_brackets(df, group_col, feat, groups)
            sig_report.append({'feature': feat, 'brackets': brackets})
            top = ax.get_ylim()[1]
            span = ax.get_ylim()[1] - ax.get_ylim()[0]
            for j, b in enumerate(brackets):
                y = top + span * .05 * (j + 1)
                x0, x1 = groups.index(b['group_a']), groups.index(b['group_b'])
                ax.plot([x0, x0, x1, x1], [y, y + span * .02, y + span * .02, y],
                        lw=1, color='black')
                ax.text((x0 + x1) / 2, y + span * .025,
                        f"p={b['p_value']:.3g}", ha='center', va='bottom',
                        fontsize=7)
                ax.set_ylim(top=top + span * .05 * (len(brackets) + 1.2))
    for j in range(len(numeric), len(axes)):
        axes[j].axis('off')
    fig.suptitle(f"{title}\ngrouped comparison by {group_col}", fontsize=11)
    fig.savefig(out / 'figure.pdf', metadata={'CreationDate': None, 'ModDate': None})
    fig.savefig(out / 'figure.png', dpi=300)
    plt.close(fig)
    return sig_report


def render_scatter(df, x, y, out, title, fit):
    """Scatter with real Pearson r (and p); OLS line drawn when ``fit`` True."""
    fig, ax = plt.subplots(figsize=(7, 4.5), constrained_layout=True)
    sub = df[[x, y]].dropna()
    ax.scatter(sub[x], sub[y], s=24, alpha=.8, c=OKABE[0], edgecolors='none')
    corr = pearson(sub[x], sub[y])
    r, p, n = corr['pearson_r'], corr['pearson_p'], corr['n']
    label = f"n={n}"
    if r is not None:
        label += f", Pearson r={r:.3f}"
    if p is not None:
        label += f", p={p:.3g}"
    if fit and n >= 2:
        coef = np.polyfit(sub[x], sub[y], 1)
        xs = np.linspace(sub[x].min(), sub[x].max(), 100)
        ax.plot(xs, np.polyval(coef, xs), color=OKABE[3], lw=1.2,
                label='OLS line')
        ax.legend(loc='best', fontsize=8)
    ax.set_xlabel(x)
    ax.set_ylabel(y)
    ax.set_title(f"{title}  ({label})", fontsize=10)
    ax.grid(alpha=.2)
    fig.savefig(out / 'figure.pdf', metadata={'CreationDate': None, 'ModDate': None})
    fig.savefig(out / 'figure.png', dpi=300)
    plt.close(fig)
    corr.update({'x': x, 'y': y, 'fit': bool(fit)})
    return corr


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--input', required=True)
    ap.add_argument('--output', required=True)
    ap.add_argument('--case-id', required=True)
    ap.add_argument('--title', default='Scientific data visualization')
    ap.add_argument('--fit', action='store_true',
                    help='draw an OLS regression line on the scatter')
    ap.add_argument('--significance', action='store_true',
                    help='annotate real pairwise Welch t-test p-values')
    ap.add_argument('--x', default=None, help='override x column')
    ap.add_argument('--y', default=None, help='override y column (or the single '
                    'numeric feature for --group)')
    ap.add_argument('--group', default=None, help='override group column')
    a = ap.parse_args()

    src = pathlib.Path(a.input)
    out = pathlib.Path(a.output)
    out.mkdir(parents=True, exist_ok=True)

    df, contract, data_path, table_kind, ctx = load_input(src)
    change_log = []

    dt_col = datetime_column(df) if len(df.columns) else None
    if dt_col is not None and not pd.api.types.is_datetime64_any_dtype(df[dt_col]):
        parsed, fmt = parse_datetime(df[dt_col])
        df[dt_col] = parsed if parsed is not None else pd.to_datetime(df[dt_col], errors='coerce')
        change_log.append(f"coerced datetime column '{dt_col}' with format='{fmt}'")

    all_numeric = df.select_dtypes(include='number').columns.tolist()
    cats = categorical_columns(df, all_numeric, dt_col)
    group_col = cats[0] if cats else None
    numeric = [c for c in all_numeric if c not in cats]

    # Explicit column overrides (--group/--x/--y) take precedence over dtype
    # inference and are what let the calling agent honor the task's exact
    # column request (e.g. "plot compressive strength vs age").
    if a.group and a.group in df.columns:
        group_col = a.group
        if a.y and a.y in numeric:
            numeric = [a.y]
        change_log.append(f"override: group column = '{a.group}'")
    if a.x and a.x in df.columns and a.y and a.y in df.columns:
        override_xy = (a.x, a.y)
        change_log.append(f"override: scatter '{a.x}' vs '{a.y}'")
    else:
        override_xy = None

    sig_report = []
    caption_extra = ""
    computed = {}      # output_contract fields we can fill with real values
    scatter_pair = None

    if override_xy is not None:
        fit = a.fit or auto_fit(ctx)
        stat = render_scatter(df, override_xy[0], override_xy[1], out, a.title, fit)
        kind = 'scatter'
        scatter_pair = (override_xy[0], override_xy[1])
        r = stat.get('pearson_r')
        p = stat.get('pearson_p')
        caption_extra = f"n={stat['n']} complete pairs"
        caption_extra += f", Pearson r={r:.3f}" if r is not None else ""
        caption_extra += f", p={p:.3g}" if p is not None else ""
        caption_extra += "."
        if fit:
            change_log.append("OLS regression line drawn (%s)"
                              % ('--fit' if a.fit else 'task mentions regression'))
    elif dt_col is not None and numeric and not group_col:
        y = numeric[0]
        fig, ax = plt.subplots(figsize=(7, 4.5), constrained_layout=True)
        order = df.sort_values(dt_col)
        ax.plot(order[dt_col], order[y], marker='o', ms=3.5, lw=1.4,
                color=OKABE[0])
        ax.set_xlabel(dt_col)
        ax.set_ylabel(y)
        kind = 'time-trend'
        ax.tick_params(axis='x', labelrotation=30)
        ax.set_title(a.title, fontsize=10)
        ax.grid(axis='y', alpha=.2)
        fig.savefig(out / 'figure.pdf', metadata={'CreationDate': None, 'ModDate': None})
        fig.savefig(out / 'figure.png', dpi=300)
        plt.close(fig)
    elif group_col is not None and numeric:
        sig_report = render_grouped(df, group_col, numeric, out, a.title,
                                    a.significance)
        kind = 'grouped-comparison'
        caption_extra = (f"Groups (colors) ordered by median {numeric[0]}; "
                         f"whiskers = 1.5xIQR, bars = SD; per-group n in labels.")
        change_log.append(
            f"detected categorical group column '{group_col}' x {len(numeric)} "
            f"numeric feature(s); selected grouped dot+box instead of scatter")
        if a.significance and any(s['brackets'] for s in sig_report):
            change_log.append("computed pairwise Welch t-tests; annotated "
                              "p<0.05 brackets on each panel")
        gm, ss, pcs = group_contract_stats(df, group_col, numeric)
        computed['group_means'] = gm
        computed['summary_stat'] = ss
        computed['per_class_summary'] = pcs
        change_log.append("computed real group_means / summary_stat / "
                          "per_class_summary for output_contract")
    elif len(numeric) >= 2 and group_col is None:
        mention = ' '.join(filter(None, [task_text(ctx), ctx.get('title', '')]))
        x, y = select_scatter_pair(numeric, mention, task_text(ctx))
        fit = a.fit or auto_fit(ctx)
        stat = render_scatter(df, x, y, out, a.title, fit)
        kind = 'scatter'
        scatter_pair = (x, y)
        r = stat.get('pearson_r')
        p = stat.get('pearson_p')
        caption_extra = f"n={stat['n']} complete pairs"
        caption_extra += f", Pearson r={r:.3f}" if r is not None else ""
        caption_extra += f", p={p:.3g}" if p is not None else ""
        caption_extra += "."
        change_log.append(f"two+ numeric columns -> scatter of '{x}' vs '{y}'")
        if (x, y) != tuple(numeric[:2]):
            change_log.append("column pair chosen from case text (task/title "
                              "mention), not merely the first two numeric columns")
        if fit:
            change_log.append("OLS regression line drawn (%s)"
                              % ('--fit' if a.fit else 'task mentions regression'))
    elif len(numeric) == 1 and not group_col:
        x = numeric[0]
        vals = df[x].dropna()
        fig, axes = plt.subplots(1, 2, figsize=(9, 3.6), constrained_layout=True)
        axes[0].hist(vals, bins='auto', color=OKABE[0], edgecolor='white')
        axes[0].set_xlabel(x)
        axes[0].set_ylabel('Count')
        axes[0].set_title('Histogram', fontsize=10)
        v = np.sort(vals.to_numpy())
        y = np.arange(1, len(v) + 1) / len(v)
        axes[1].plot(v, y, color=OKABE[0], lw=1.4)
        axes[1].set_xlabel(x)
        axes[1].set_ylabel('ECDF')
        axes[1].set_title('Empirical CDF', fontsize=10)
        axes[1].grid(alpha=.2)
        axes[0].grid(axis='y', alpha=.2)
        fig.suptitle(a.title, fontsize=11)
        fig.savefig(out / 'figure.pdf', metadata={'CreationDate': None, 'ModDate': None})
        fig.savefig(out / 'figure.png', dpi=300)
        plt.close(fig)
        kind = 'distribution'
        caption_extra = f"n={len(vals)} non-missing; histogram + ECDF."
        change_log.append("single numeric column -> histogram + ECDF")
    elif cats and not numeric:
        counts = df[cats[0]].value_counts().sort_values()
        fig, ax = plt.subplots(figsize=(7, 4.5), constrained_layout=True)
        counts.plot.barh(ax=ax, color=[OKABE[i % len(OKABE)] for i in range(len(counts))])
        ax.set_xlabel('Count')
        ax.set_ylabel(cats[0])
        ax.set_title(a.title, fontsize=10)
        ax.grid(axis='x', alpha=.2)
        fig.savefig(out / 'figure.pdf', metadata={'CreationDate': None, 'ModDate': None})
        fig.savefig(out / 'figure.png', dpi=300)
        plt.close(fig)
        kind = 'categorical-count'
        change_log.append("categorical-only -> horizontal count bars")
    else:
        raise ValueError('no plottable columns')

    if kind == 'scatter' and scatter_pair is not None:
        c = pearson(df[scatter_pair[0]], df[scatter_pair[1]])
        c.update({'x': scatter_pair[0], 'y': scatter_pair[1]})
        computed['correlation'] = c

    report = {
        'rows': int(len(df)),
        'columns': df.columns.tolist(),
        'missing_by_column': {k: int(v) for k, v in df.isna().sum().to_dict().items()},
        'duplicate_rows': int(df.duplicated().sum()),
        'chart_type': kind,
        'datetime_column': dt_col,
        'group_column': group_col,
        'numeric_columns': numeric,
        'table_kind': table_kind,
        'source_sha256': sha(data_path),
        'png_dpi': 300,
        'status': 'complete',
    }
    (out / 'quality_report.json').write_text(
        json.dumps(report, indent=2, ensure_ascii=False, sort_keys=True))
    (out / 'provenance.json').write_text(json.dumps({
        'input': str(data_path.resolve()),
        'source_sha256': report['source_sha256'],
        'rules': ['dtype-and-purpose based schema inference',
                  'grouped comparison for categorical x numeric',
                  'datetime columns use a temporal axis',
                  'no silent outlier removal',
                  'real statistics only (Pearson r, Welch t)'],
        'script': 'render.py',
        'palette': 'Okabe-Ito colorblind-safe',
    }, indent=2, ensure_ascii=False, sort_keys=True))

    if kind == 'time-trend':
        caption = (f"Figure. {a.title}. Time-trend line of {numeric[0]} over "
                   f"{dt_col} for {len(df)} records (sorted by {dt_col}). "
                   f"Points are raw observations; no smoothing applied.")
    elif kind == 'grouped-comparison':
        caption = (f"Figure. {a.title}. Grouped comparison of "
                   f"{len(numeric)} numeric feature(s) across groups of "
                   f"'{group_col}' ({df[group_col].nunique()} groups, "
                   f"n={len(df)}). " + caption_extra)
    else:
        caption = (f"Figure. {a.title}. {kind} visualization of {len(df)} "
                   f"records. Axes use source column names and units when "
                   f"supplied. " + caption_extra)
    caption += " Missing values and duplicate rows are reported in quality_report.json."
    (out / 'caption.txt').write_text(caption)

    result = {
        'case_id': a.case_id,
        'status': 'complete',
        'chart_type': kind,
        'figure_pdf': 'figure.pdf',
        'figure_png': 'figure.png',
        'quality_report': 'quality_report.json',
        'provenance': 'provenance.json',
        'caption': 'caption.txt',
        'sources': [str(data_path.resolve())],
        'uncertainty': [
            'Error bars denote SD (ddof=1); no inferential claim unless pairwise t-tests are annotated.',
            'Units are preserved only when present in the source column names or supplied metadata.',
        ],
        'change_log': change_log,
    }
    if sig_report:
        result['significance_tests'] = sig_report
    for key, val in computed.items():
        result[str(key)] = val    # real computed value for a contract field
    for key in contract:
        result.setdefault(str(key), None)   # leave truly-unknown fields null
    result['output_contract_fields'] = sorted(str(k) for k in contract)
    result['output_contract_values'] = {
        k: ('filled' if result.get(k) is not None else 'null')
        for k in sorted(str(kk) for kk in contract)}
    (out / 'result.json').write_text(
        json.dumps(result, indent=2, ensure_ascii=False, sort_keys=True))


if __name__ == '__main__':
    main()