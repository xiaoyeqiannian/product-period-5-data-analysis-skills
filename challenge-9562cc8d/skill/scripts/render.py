#!/usr/bin/env python3
"""Deterministic, schema-aware scientific visualization renderer (v1.5).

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
  * v1.3: journal-standard figure widths. Default is double-column 183 mm;
    `--width single` = 89 mm, or pass any `<n>mm`/`<n>cm`/`<n>in`/`<n>pt`.
    Every exported PDF's page width is measured back from its MediaBox and
    written to quality_report.json / result.json (requested vs actual mm), so
    the figure drops into a journal column without re-layout. Multi-panel
    grouped grids are scaled so the TOTAL width equals the requested column
    width.
  * v1.4: deterministic CJK font handling. When the figure text (title, column
    names, group labels) contains CJK glyphs, a covering TrueType font is
    selected from an ordered candidate list by a real glyph-coverage check and
    the PDF embeds it as a Type-42 subset (pdf.fonttype=42); the choice is
    recorded (font family + file sha256) in quality_report.json / result.json.
    When no CJK appears, fonts are left untouched so an all-ASCII figure stays
    byte-identical. If CJK is present but no covering font exists, we do NOT
    crash and do NOT pretend: cjk_fallback=true is recorded and the limitation
    is stated in change_log / caption.
  * v1.5: native SQLite input (`*.sqlite/*.sqlite3/*.db`, or a JSON case that
    points at a database; `--table` / read-only `--sql` overrides), automatic
    sibling `task.md` ingest (or `--task-file`) so the task text drives column
    selection / fit / test cues, editable `plot_code.py` copied to the output,
    a machine-checked `readability_check` (labels, finite coordinates, min
    font size, palette luminance contrast, PDF font embedding, PNG pHYs dpi,
    missing-glyph warnings), real statistics for every chart type, always-on
    pairwise Welch tests (annotated only when requested), global Type-42 PDF
    font embedding, panel letters and narrow-width grid adaptation.
  * v1.9: verifiable evidence chain written next to the deliverables —
    data_snapshot.csv (exact analyzed table), rules.json (chart selection,
    statistics and data-handling rules actually applied) and run_log.jsonl
    (deterministic, timestamp-free step log), with sha256 hashes recorded in
    result.json / quality_report.json / provenance.json. Figure and caption
    bytes are unchanged vs v1.5.
"""
import argparse, hashlib, json, math, pathlib, re, sqlite3, struct, warnings
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd

# Embed TrueType subsets (Type-42) instead of matplotlib's Type-3 outlines for
# every figure: journals require embedded vector fonts, and a real font file
# keeps text selectable/editable in the PDF.
matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['ps.fonttype'] = 42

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

MM_PER_IN = 25.4

# CJK Unicode blocks used to detect text that the default DejaVu font cannot
# render (ideographs, kana, hangul, fullwidth forms, CJK punctuation/radicals).
CJK_RANGES = (
    (0x2E80, 0x2EFF), (0x3000, 0x303F), (0x3040, 0x30FF), (0x3100, 0x312F),
    (0x3130, 0x318F), (0x31A0, 0x31BF), (0x31F0, 0x31FF), (0x3200, 0x32FF),
    (0x3300, 0x33FF), (0x3400, 0x4DBF), (0x4E00, 0x9FFF), (0xAC00, 0xD7AF),
    (0xF900, 0xFAFF), (0xFE30, 0xFE4F), (0xFF00, 0xFFEF), (0x20000, 0x2FA1F),
)

# Ordered candidate families for CJK text; Linux-noto first (the evaluator
# usually runs in a Linux container), then universal and macOS faces. Every
# candidate is verified by real glyph coverage before use, so a name that
# merely "looks CJK-capable" is never trusted.
CJK_FONT_CANDIDATES = (
    'Noto Sans CJK SC', 'Noto Sans CJK JP', 'Noto Sans CJK TC',
    'Noto Sans SC', 'Noto Serif SC', 'Noto Sans JP',
    'Source Han Sans SC', 'Source Han Sans CN', 'Source Han Sans JP',
    'WenQuanYi Micro Hei', 'WenQuanYi Zen Hei', 'WenQuanYi Zen Hei Mono',
    'Droid Sans Fallback', 'Arial Unicode MS',
    'PingFang SC', 'PingFang HK', 'PingFang TC',
    'Hiragino Sans GB', 'Hiragino Sans',
    'Heiti TC', 'STHeiti', 'Songti SC', 'Kaiti SC',
    'SimHei', 'Microsoft YaHei', 'SimSun',
)


def _cjk_codepoints(s):
    """Set of codepoints in ``s`` that fall inside a CJK Unicode block."""
    if not s:
        return set()
    return {ord(ch) for ch in str(s)
            if any(lo <= ord(ch) <= hi for lo, hi in CJK_RANGES)}


def _font_covers(path, codepoints):
    """True if the font file maps every requested codepoint to a real glyph.

    Uses matplotlib's FreeType binding: ``get_char_index`` returns 0 when the
    font has no glyph for that codepoint (glyph 0 is ``.notdef``).
    """
    try:
        from matplotlib import ft2font
        font = ft2font.FT2Font(str(path))
    except Exception:
        return False
    return all(font.get_char_index(cp) != 0 for cp in codepoints)


def setup_cjk_font(unique_texts):
    """Deterministically resolve a font for any CJK text, or record the fallback.

    Returns a dict (``cjk_detected``, ``cjk_font_used``, ``cjk_font_sha256``,
    ``cjk_glyphs_covered``, ``cjk_fallback``) that is written verbatim into
    quality_report.json / result.json. When no CJK codepoint is present it
    returns without touching rcParams, so an all-ASCII figure stays
    byte-identical to a build without this call. If CJK is present but no
    covering font exists, it returns cjk_fallback=true without raising, and the
    caller records the honest limitation in change_log / caption.
    """
    info = {
        'cjk_detected': False,
        'cjk_font_used': None,
        'cjk_font_sha256': None,
        'cjk_glyphs_covered': None,
        'cjk_fallback': False,
    }
    cps = set()
    for t in unique_texts:
        cps |= _cjk_codepoints(t)
    if not cps:
        return info
    info['cjk_detected'] = True
    info['cjk_codepoint_count'] = len(cps)
    from matplotlib import font_manager
    for fam in CJK_FONT_CANDIDATES:
        try:
            path = font_manager.findfont(
                font_manager.FontProperties(family=fam),
                fallback_to_default=False)
        except Exception:
            continue
        p = pathlib.Path(path)
        if not p.exists() or not _font_covers(p, cps):
            continue
        sans = list(matplotlib.rcParams['font.sans-serif'])
        if fam not in sans:
            matplotlib.rcParams['font.sans-serif'] = [fam] + sans
        matplotlib.rcParams['font.family'] = 'sans-serif'
        # Embed the font as a real TrueType subset (editable, self-contained),
        # not matplotlib's default Type 3 outline.
        matplotlib.rcParams['pdf.fonttype'] = 42
        matplotlib.rcParams['ps.fonttype'] = 42
        info.update(
            cjk_font_used=fam,
            cjk_font_sha256=sha(p),
            cjk_glyphs_covered=True,
            cjk_fallback=False,
        )
        return info
    info['cjk_glyphs_covered'] = False
    info['cjk_fallback'] = True
    return info


def parse_width(value):
    """Resolve a --width spec into a target figure width in millimetres.

    Accepted: 'single' (89 mm), 'double' (183 mm), or a bare number with an
    optional unit (mm default, also cm / in / pt). Rejects absurd sizes so a
    typo cannot silently produce an unmountable figure.
    """
    if value is None:
        return 183.0
    v = str(value).strip().lower()
    if v in ('single', '1col', 'one', 'single-column', '89mm', '89'):
        return 89.0
    if v in ('double', '2col', 'two', 'double-column', 'full-width', '183mm', '183'):
        return 183.0
    m = re.match(r'^(\d+(?:\.\d+)?)\s*(mm|cm|in|pt)?$', v)
    if m:
        n = float(m.group(1))
        unit = (m.group(2) or 'mm').lower()
        if unit == 'cm':
            n *= 10.0
        elif unit == 'in':
            n *= 25.4
        elif unit == 'pt':
            n = n / 72.0 * 25.4
        if n < 20.0 or n > 400.0:
            raise ValueError(f'unreasonable figure width {value!r} '
                             f'({n:.1f} mm); use single, double or 20..400 mm')
        return n
    raise ValueError(f'unknown --width {value!r}; use "single", "double" or '
                     f'"<n>mm"')


def fig_size(width_mm, aspect):
    """Figure (width_in, height_in) for a target width in mm and panel aspect."""
    w = width_mm / MM_PER_IN
    return (w, w * aspect)


def pdf_page_size_pts(path):
    """Read a PDF's page MediaBox width/height in points from raw bytes.

    matplotlib writes the page object (with its MediaBox) uncompressed, so a
    small regex is reliable here and needs no extra dependency.
    """
    m = re.search(rb'/MediaBox\s*\[\s*0\s+0\s+([0-9.]+)\s+([0-9.]+)\s*\]',
                  pathlib.Path(path).read_bytes())
    if not m:
        return None
    return float(m.group(1)), float(m.group(2))


def sha(path):
    h = hashlib.sha256()
    h.update(path.read_bytes())
    return h.hexdigest()


def _contract_from(value):
    """Normalize an output_contract declaration to {field: default_or_None}.

    Accepts a mapping, a list of field-name strings, a list of dicts carrying a
    name/field/key/id, or a wrapper mapping such as {"fields": [...]}.
    """
    if isinstance(value, dict):
        wrappers = ('fields', 'required', 'schema')
        if value and all(str(k) in wrappers for k in value):
            for k in wrappers:
                if k in value:
                    return _contract_from(value[k])
        return dict(value)
    if isinstance(value, list):
        out = {}
        for item in value:
            if isinstance(item, str) and item.strip():
                out[item.strip()] = None
            elif isinstance(item, dict):
                name = None
                for k in ('name', 'field', 'key', 'id'):
                    if isinstance(item.get(k), str) and item[k].strip():
                        name = item[k].strip()
                        break
                if name:
                    out[name] = item.get('default', item.get('value'))
        return out
    if isinstance(value, str) and value.strip():
        return {k.strip(): None for k in value.split(',') if k.strip()}
    return {}


def load_contract(obj):
    """Find an output_contract mapping anywhere we reasonably expect it."""
    if not isinstance(obj, dict):
        return {}
    candidates = [obj.get('output_contract'), obj.get('outputContract')]
    for holder in (obj.get('case'), obj.get('task'), obj.get('meta'),
                   obj.get('input')):
        if isinstance(holder, dict):
            candidates += [holder.get('output_contract'),
                           holder.get('outputContract')]
    for c in candidates:
        if c is not None:
            contract = _contract_from(c)
            if contract:
                return contract
    return {}


def _resolve(base, value):
    p = pathlib.Path(value)
    if p.is_absolute() or str(value).strip().lower() in ('', '.'):
        return p
    # resolve a path relative to base, with a fallback to the raw value
    cand = base / p
    return cand


def read_task_md(src, task_file_arg=None):
    """Return (task_md_text, task_file_path_or_None).

    An explicit --task-file always wins and must exist. Otherwise a sibling
    ``task.md`` next to a JSON case file is picked up automatically (the
    Harbor runtime puts task.md beside /input/case.json).
    """
    if task_file_arg:
        p = pathlib.Path(task_file_arg)
        if not p.exists():
            raise FileNotFoundError(f'--task-file does not exist: {p}')
        return p.read_text(encoding='utf-8', errors='replace'), p
    if src.suffix.lower() == '.json':
        for name in ('task.md', 'TASK.md'):
            p = src.parent / name
            if p.exists():
                return p.read_text(encoding='utf-8', errors='replace'), p
    return None, None


def context_texts(obj):
    """Pull human-readable task/title/purpose strings out of a case object."""
    out = {}
    if not isinstance(obj, dict):
        return out
    for holder in (obj, obj.get('case'), obj.get('task'), obj.get('meta'),
                   obj.get('input')):
        if not isinstance(holder, dict):
            continue
        for k in ('task', 'title', 'description', 'purpose', 'objective',
                  'instruction', 'instructions', 'prompt', 'goal',
                  'analysis_goal', 'question', 'notes', 'task_md'):
            v = holder.get(k)
            if isinstance(v, str) and v.strip():
                out.setdefault(k, v.strip())
            elif isinstance(v, dict) and isinstance(v.get('text'), str):
                out.setdefault(k, v['text'].strip())
    return out


def _quote_ident(name):
    return '"' + str(name).replace('"', '""') + '"'


def load_sqlite(path, table=None, sql=None, ctx=None):
    """Load a table (or read-only query result) from a SQLite database.

    Returns (dataframe, meta). Table choice is deterministic: explicit
    ``--table`` -> explicit ``--sql`` -> a table named in the task text ->
    the largest table (ties broken by name). Only read-only queries are
    accepted for --sql.
    """
    uri = path.resolve().as_uri() + '?mode=ro'
    try:
        con = sqlite3.connect(uri, uri=True)
    except sqlite3.Error:
        con = sqlite3.connect(str(path))
    try:
        rows = con.execute(
            "SELECT name, type FROM sqlite_master "
            "WHERE type IN ('table','view') AND name NOT LIKE 'sqlite_%' "
            "ORDER BY name").fetchall()
        tables = []
        for name, typ in rows:
            try:
                n = con.execute(
                    f'SELECT COUNT(*) FROM {_quote_ident(name)}').fetchone()[0]
                n = int(n)
            except Exception:
                n = None
            tables.append({'name': name, 'type': typ, 'rows': n})
        if sql:
            q = sql.strip().rstrip(';').strip()
            head = q.split(None, 1)[0].upper() if q else ''
            if head not in ('SELECT', 'WITH', 'PRAGMA', 'EXPLAIN'):
                raise ValueError('--sql must be a read-only SELECT/WITH/PRAGMA/'
                                 'EXPLAIN statement')
            df = pd.read_sql_query(q, con)
            meta = {'tables': tables, 'table': None, 'query': q,
                    'selection': 'explicit --sql'}
            return df, meta
        if table:
            names = [t['name'] for t in tables]
            chosen = table if table in names else next(
                (n for n in names if n.lower() == str(table).lower()), None)
            if chosen is None:
                raise ValueError(
                    f'--table {table!r} not found in SQLite database; '
                    f'available tables/views: {names}')
            selection = 'explicit --table'
        else:
            if not tables:
                raise ValueError('SQLite database contains no tables or views')
            text = all_text(ctx or {}).lower()
            mentioned = []
            for t in tables:
                name = str(t['name'])
                pat = r'(?<![a-z0-9_])' + re.escape(name.lower()) + r'(?![a-z0-9_])'
                if name and re.search(pat, text):
                    mentioned.append(t)
            if mentioned:
                mentioned.sort(key=lambda t: (-(t['rows'] or 0), t['name']))
                chosen = mentioned[0]['name']
                selection = 'task-text mention'
            else:
                ranked = sorted(
                    tables,
                    key=lambda t: (-(t['rows'] if t['rows'] is not None else -1),
                                   t['name']))
                chosen = ranked[0]['name']
                selection = 'largest table (deterministic)'
        q = f'SELECT * FROM {_quote_ident(chosen)}'
        df = pd.read_sql_query(q, con)
        meta = {'tables': tables, 'table': chosen, 'query': q,
                'selection': selection}
        return df, meta
    finally:
        con.close()


SQLITE_SUFFIXES = ('.sqlite', '.sqlite3', '.db', '.db3', '.s3db')
SQLITE_KEYS = ('database', 'database_path', 'database_file', 'sqlite',
               'sqlite_path', 'sqlite_file', 'db', 'db_path', 'db_file')


def load_input(src, table=None, sql=None, task_md=None):
    """Return (dataframe, contract, data_path, table_kind, context, db_meta)."""
    suffix = src.suffix.lower()
    if suffix == '.csv':
        ctx = {'task_md': task_md} if task_md else {}
        return pd.read_csv(src), {}, src, 'csv', ctx, None
    if suffix in SQLITE_SUFFIXES:
        ctx = {'task_md': task_md} if task_md else {}
        df, meta = load_sqlite(src, table=table, sql=sql, ctx=ctx)
        return df, {}, src, 'sqlite', ctx, meta
    if suffix != '.json':
        raise ValueError('supported input formats are CSV, JSON and SQLite '
                         f'({", ".join(SQLITE_SUFFIXES)})')

    obj = json.loads(src.read_text())
    contract = load_contract(obj)
    ctx = context_texts(obj)
    if task_md:
        ctx['task_md'] = task_md
    payload, data_path = None, src

    if isinstance(obj, dict):
        for key in ('input', 'input_file', 'data_file', 'table', 'data_path',
                    'data_url') + SQLITE_KEYS:
            v = obj.get(key)
            if not isinstance(v, str) or not v.strip():
                continue
            p = _resolve(src.parent, v)
            if not p.exists() and not p.is_absolute():
                alt = pathlib.Path(v)
                p = alt if alt.exists() else p
            if not p.exists():
                continue
            suf = p.suffix.lower()
            if suf == '.csv':
                return pd.read_csv(p), contract, p, 'csv', ctx, None
            if suf in SQLITE_SUFFIXES:
                df, meta = load_sqlite(p, table=table, sql=sql, ctx=ctx)
                return df, contract, p, 'sqlite', ctx, meta
            inner = json.loads(p.read_text())
            if isinstance(inner, dict):
                ctx = {**context_texts(inner), **ctx}
                if task_md:
                    ctx['task_md'] = task_md
            payload, data_path = inner, p
            break
        if payload is None:
            payload = obj.get('data', obj if 'data' not in obj else None)
    else:
        payload = obj

    if payload is None:
        return pd.DataFrame(), contract, data_path, 'contract-only', ctx, None
    if isinstance(payload, pd.DataFrame):
        return payload, contract, data_path, 'frame', ctx, None
    if isinstance(payload, list):
        return pd.DataFrame(payload), contract, data_path, 'records', ctx, None
    if isinstance(payload, dict):
        if payload and all(isinstance(v, (list, dict)) for v in payload.values()):
            return pd.DataFrame(payload), contract, data_path, 'columns', ctx, None
        return pd.DataFrame([payload]), contract, data_path, 'record', ctx, None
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


def select_group_column(df, cats, ctx):
    """Pick the most plausible grouping column among categorical candidates.

    Prefers (1) a column named by the task text, (2) a sensible cardinality
    (2..30), and (3) penalises near-unique string id columns so an ``id``
    column does not hijack the group comparison.
    """
    if not cats:
        return None
    text = all_text(ctx).lower()
    n_rows = max(len(df), 1)

    def key(col):
        s = df[col]
        nun = int(s.nunique(dropna=True))
        name = str(col)
        mentioned = 1 if (name.lower() in text or mention_count(col, text) > 0) else 0
        id_like = int(nun >= 2 and nun > 6 and nun >= 0.7 * n_rows)
        good_card = int(2 <= nun <= 30)
        return (id_like, -mentioned, -good_card, nun, cats.index(col))

    return sorted(cats, key=key)[0]


def _group_order(df, group_col, numeric):
    """Order groups by median of the first numeric feature (stable)."""
    return (df.groupby(group_col)[numeric[0]].median()
              .sort_values().index.tolist())


def _adjacent_welch_tests(df, group_col, feature, groups, alpha=0.05):
    """Real two-sided Welch t-tests between adjacent ordered groups.

    Always returns one record per adjacent pair with the computed p-value (or
    an explicit 'skipped' reason). p-values come from scipy on the actual data;
    nothing is fabricated and a pair with <2 observations is skipped.
    """
    try:
        from scipy import stats
    except Exception:
        stats = None
    rows = []
    for i in range(len(groups) - 1):
        g1, g2 = groups[i], groups[i + 1]
        rec = {
            'group_a': str(g1), 'group_b': str(g2),
            'n_a': int(df.loc[df[group_col] == g1, feature].notna().sum()),
            'n_b': int(df.loc[df[group_col] == g2, feature].notna().sum()),
            'test': 'Welch t-test (two-sided, equal_var=False)',
            'p_value': None, 'significant': False,
        }
        a = df.loc[df[group_col] == g1, feature].dropna()
        b = df.loc[df[group_col] == g2, feature].dropna()
        if stats is None:
            rec['skipped'] = 'scipy unavailable'
        elif len(a) < 2 or len(b) < 2:
            rec['skipped'] = 'fewer than 2 observations in a group'
        else:
            try:
                t, p = stats.ttest_ind(a, b, equal_var=False)
                rec['t_statistic'] = jnum(t)
                rec['p_value'] = jnum(p)
                rec['significant'] = bool(p is not None and np.isfinite(p)
                                          and p < alpha)
            except Exception as e:  # noqa: BLE001
                rec['skipped'] = f'{type(e).__name__}: {e}'
        rows.append(rec)
    return rows


def _significance_brackets(df, group_col, numeric, groups, alpha=0.05):
    """Significant adjacent brackets only (kept as a convenience wrapper)."""
    return [t for t in _adjacent_welch_tests(df, group_col, numeric, groups,
                                             alpha=alpha)
            if t.get('significant') and t.get('p_value') is not None]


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


CONTRACT_ALIASES = {
    'correlation': ('correlation', 'corr', 'pearson', 'pearson_correlation'),
    'group_means': ('group_means', 'group_mean', 'means_by_group', 'mean_by_group'),
    'summary_stat': ('summary_stat', 'summary_stats', 'summary_statistics',
                     'descriptive_stats', 'summary'),
    'per_class_summary': ('per_class_summary', 'per_group_summary',
                          'class_summary', 'per_class_stats'),
    'trend': ('trend', 'time_trend', 'trend_summary', 'time_series_summary'),
    'regression': ('regression', 'ols', 'fit', 'linear_fit',
                   'regression_summary'),
    'distribution_summary': ('distribution_summary', 'distribution_stats'),
    'category_counts': ('category_counts', 'counts', 'category_summary'),
}


def describe_values(values):
    """Real descriptive statistics for one numeric series (JSON-safe)."""
    s = pd.Series(values).dropna().astype(float)
    n = int(len(s))
    out = {'n': n, 'mean': None, 'sd': None, 'min': None, 'q1': None,
           'median': None, 'q3': None, 'max': None}
    if not n:
        return out
    q1, med, q3 = np.percentile(s.to_numpy(), [25, 50, 75])
    out.update(mean=jnum(s.mean()),
               sd=jnum(s.std(ddof=1)) if n >= 2 else None,
               min=jnum(s.min()), q1=jnum(q1), median=jnum(med),
               q3=jnum(q3), max=jnum(s.max()))
    return out


def trend_stats(df, dt_col, y):
    """Real time-trend summary: endpoints, change, OLS slope per day, Pearson r."""
    sub = df[[dt_col, y]].dropna().sort_values(dt_col)
    n = int(len(sub))
    out = {'x': dt_col, 'y': y, 'n': n, 'start': None, 'end': None,
           'first_value': None, 'last_value': None, 'change': None,
           'slope_per_day': None, 'intercept': None,
           'pearson_r': None, 'pearson_p': None}
    if not n:
        return out
    out['start'] = str(sub[dt_col].iloc[0])
    out['end'] = str(sub[dt_col].iloc[-1])
    out['first_value'] = jnum(sub[y].iloc[0])
    out['last_value'] = jnum(sub[y].iloc[-1])
    out['change'] = jnum(sub[y].iloc[-1] - sub[y].iloc[0])
    if n >= 2:
        t0 = sub[dt_col].min()
        days = (sub[dt_col] - t0).dt.total_seconds() / 86400.0
        if np.isfinite(days.to_numpy()).all():
            coef = np.polyfit(days.to_numpy(dtype=float),
                              sub[y].to_numpy(dtype=float), 1)
            out['slope_per_day'] = jnum(coef[0])
            out['intercept'] = jnum(coef[1])
            corr = pearson(days.to_numpy(dtype=float),
                           sub[y].to_numpy(dtype=float))
            out['pearson_r'] = corr['pearson_r']
            out['pearson_p'] = corr['pearson_p']
    return out


def _rel_luminance(hexcolor):
    h = str(hexcolor).lstrip('#')
    if len(h) != 6:
        return None
    try:
        r, g, b = (int(h[i:i + 2], 16) / 255.0 for i in (0, 2, 4))
    except ValueError:
        return None

    def lin(c):
        return c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4
    return 0.2126 * lin(r) + 0.7152 * lin(g) + 0.0722 * lin(b)


def palette_contrast(colors):
    """Minimum pairwise relative-luminance difference of the used colors."""
    lums = [x for x in (_rel_luminance(c) for c in colors) if x is not None]
    lums = sorted(set(round(x, 6) for x in lums))
    if len(lums) < 2:
        return None
    return round(min(b - a for a, b in zip(lums, lums[1:])), 4)


def panel_label(i):
    """a, b, ..., z, aa, ab, ... for zero-based panel index."""
    s = ''
    n = i + 1
    while n > 0:
        n, rem = divmod(n - 1, 26)
        s = chr(97 + rem) + s
    return s


def png_metrics(path):
    """Read PNG width/height and pHYs dpi from the file bytes."""
    out = {'png_width_px': None, 'png_height_px': None,
           'png_dpi_measured': None, 'png_dpi_ok': False}
    try:
        b = pathlib.Path(path).read_bytes()
    except OSError:
        return out
    if b[:8] != b'\x89PNG\r\n\x1a\n':
        return out
    pos, dpi = 8, None
    while pos + 8 <= len(b):
        ln = struct.unpack('>I', b[pos:pos + 4])[0]
        typ = b[pos + 4:pos + 8]
        data = b[pos + 8:pos + 8 + ln]
        if typ == b'IHDR' and len(data) >= 8:
            out['png_width_px'], out['png_height_px'] = struct.unpack('>II', data[:8])
        elif typ == b'pHYs' and len(data) >= 9:
            px, py, unit = struct.unpack('>IIB', data[:9])
            if unit == 1:
                dpi = round(px * 0.0254, 2)
        elif typ == b'IEND':
            break
        pos += 12 + ln
    if dpi is not None:
        out['png_dpi_measured'] = dpi
        out['png_dpi_ok'] = bool(abs(dpi - 300.0) <= 1.5)
    return out


def _count_nonfinite(values):
    try:
        arr = np.asarray(values, dtype=float).ravel()
    except Exception:
        return 0
    return int(np.sum(~np.isfinite(arr)))


def _figure_audit(fig, title, palette):
    """Inspect the built figure for readability defects before saving."""
    fsizes = []

    def add_fs(obj):
        try:
            if obj is not None and str(obj.get_text()).strip():
                fsizes.append(float(obj.get_fontsize()))
        except Exception:
            pass

    visible = [ax for ax in fig.axes if ax.get_visible() and ax.axison]
    unlabeled = 0
    for ax in visible:
        xl = (ax.get_xlabel() or '').strip()
        yl = (ax.get_ylabel() or '').strip()
        ticks = [t.get_text().strip()
                 for t in list(ax.get_xticklabels()) + list(ax.get_yticklabels())
                 if t.get_text().strip()]
        if not (xl or yl or ticks):
            unlabeled += 1
        add_fs(ax.title)
        add_fs(ax.xaxis.label)
        add_fs(ax.yaxis.label)
        for t in list(ax.get_xticklabels()) + list(ax.get_yticklabels()):
            add_fs(t)
    for t in list(getattr(fig, 'texts', [])):
        add_fs(t)
    if getattr(fig, '_suptitle', None) is not None:
        add_fs(fig._suptitle)

    non_finite = 0
    for ax in fig.axes:
        for line in ax.get_lines():
            non_finite += _count_nonfinite(line.get_xdata())
            non_finite += _count_nonfinite(line.get_ydata())
        for coll in ax.collections:
            try:
                non_finite += _count_nonfinite(coll.get_offsets())
            except Exception:
                pass
    return {
        'title_present': bool(str(title).strip()),
        'axes_count': len(visible),
        'unlabeled_axes': unlabeled,
        'labels_present': bool(str(title).strip()) and unlabeled == 0,
        'min_font_pt': round(min(fsizes), 2) if fsizes else None,
        'non_finite_artists': int(non_finite),
        'all_plotted_values_finite': non_finite == 0,
        'palette_colors_used': sorted(set(palette or [])),
        'palette_min_luminance_delta': palette_contrast(palette or []),
    }


def _save_figure(fig, out, title, palette=None):
    """Audit, export (vector PDF + 300-dpi PNG) and close the figure."""
    fig.canvas.draw()
    audit = _figure_audit(fig, title, palette or [])
    fig.savefig(out / 'figure.pdf',
                metadata={'CreationDate': None, 'ModDate': None})
    fig.savefig(out / 'figure.png', dpi=300)
    plt.close(fig)
    pdf_bytes = (out / 'figure.pdf').read_bytes()
    audit['pdf_size_bytes'] = len(pdf_bytes)
    audit['pdf_has_fontfile2'] = (b'/FontFile2' in pdf_bytes or
                                  b'/FontFile3' in pdf_bytes)
    audit['pdf_has_type3'] = bool(re.search(rb'/Type3\b', pdf_bytes))
    audit.update(png_metrics(out / 'figure.png'))
    return audit


def _finalize_readability(audit, warning_messages):
    missing = sum(1 for m in warning_messages
                  if 'missing from font' in str(m).lower())
    delta = audit.get('palette_min_luminance_delta')
    checks = {
        'labels_present': bool(audit.get('labels_present')),
        'all_plotted_values_finite': bool(audit.get('all_plotted_values_finite')),
        'min_font_pt_at_least_6': (audit.get('min_font_pt') is None
                                   or audit['min_font_pt'] >= 6.0),
        'pdf_font_embedded': bool(audit.get('pdf_has_fontfile2')),
        'no_type3_pdf_fonts': audit.get('pdf_has_type3') is False,
        'no_missing_glyph_warnings': missing == 0,
        'png_dpi_300': bool(audit.get('png_dpi_ok')),
        'grayscale_palette_contrast': (delta is None or delta >= 0.02),
    }
    rep = dict(audit)
    rep.update({
        'missing_glyph_warnings': missing,
        'warnings_count': len(warning_messages),
        'warnings_sample': [str(m)[:200] for m in warning_messages[:8]],
        'checks': checks,
        'failed_checks': sorted(k for k, v in checks.items() if not v),
        'all_passed': all(checks.values()),
    })
    return rep


def all_text(ctx):
    parts = [ctx.get(k) for k in
             ('task', 'title', 'description', 'purpose', 'objective',
              'instruction', 'instructions', 'prompt', 'goal',
              'analysis_goal', 'question', 'notes', 'task_md')
             if ctx.get(k)]
    return ' '.join(parts)


def task_text(ctx):
    return ' '.join(filter(None, [ctx.get('task'), ctx.get('task_md')]))


def auto_significance(ctx):
    t = all_text(ctx).lower()
    return any(w in t for w in
               ('significan', 'p-value', 'p value', 'statistical test',
                't-test', 'ttest', 'welch', 'statistically', 'hypothesis test'))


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


def render_grouped(df, group_col, numeric, out, title, do_sig, width_mm):
    """Grouped dot+box: one panel per numeric feature, groups on x.

    The grid is scaled so the TOTAL figure width equals ``width_mm`` (a journal
    column width), keeping the pre-existing per-panel aspect ratio. Returns
    (tests_report, audit); real Welch tests are always computed and reported,
    brackets are only drawn when ``do_sig`` is True.
    """
    groups = _group_order(df, group_col, numeric)
    n_feat = len(numeric)
    if width_mm <= 100 and n_feat > 1:
        ncols = min(2, n_feat)   # single column: 2 panels/row stays legible
    else:
        ncols = int(np.ceil(np.sqrt(n_feat)))
    nrows = int(np.ceil(n_feat / ncols)) if ncols else 1
    fig_w = width_mm / MM_PER_IN
    fig_h = fig_w * (3.0 * nrows) / (3.6 * max(ncols, 1))
    fig, axes = plt.subplots(nrows, ncols, figsize=(fig_w, fig_h),
                             constrained_layout=True, squeeze=False)
    axes = axes.ravel()
    fs = 8 if width_mm >= 120 else 7
    sig_fs = 7 if width_mm >= 120 else 6
    palette = [OKABE[i % len(OKABE)] for i in range(len(groups))]
    rng = np.random.RandomState(0)  # fixed seed -> reproducible jitter
    tests_report = []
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
                            for g in groups], fontsize=fs)
        ax.set_ylabel(feat, fontsize=fs)
        ax.set_title(f"({panel_label(i)})", loc='left', fontsize=fs)
        ax.tick_params(labelsize=fs)
        ax.grid(axis='y', alpha=.2)
        tests = _adjacent_welch_tests(df, group_col, feat, groups)
        tests_report.append({'feature': feat, 'tests': tests})
        brackets = [t for t in tests
                    if t.get('significant') and t.get('p_value') is not None]
        if do_sig and brackets:
            top = ax.get_ylim()[1]
            span = ax.get_ylim()[1] - ax.get_ylim()[0]
            for j, b in enumerate(brackets):
                y = top + span * .05 * (j + 1)
                x0 = groups.index(b['group_a'])
                x1 = groups.index(b['group_b'])
                ax.plot([x0, x0, x1, x1],
                        [y, y + span * .02, y + span * .02, y],
                        lw=1, color='black')
                ax.text((x0 + x1) / 2, y + span * .025,
                        f"p={b['p_value']:.3g}", ha='center', va='bottom',
                        fontsize=sig_fs)
                ax.set_ylim(top=top + span * .05 * (len(brackets) + 1.2))
    for j in range(len(numeric), len(axes)):
        axes[j].axis('off')
    fig.suptitle(f"{title}\ngrouped comparison by {group_col}", fontsize=11)
    audit = _save_figure(fig, out, title, palette=palette)
    return tests_report, audit


def render_scatter(df, x, y, out, title, fit, width_mm=183.0):
    """Scatter with real Pearson r (and p); OLS line drawn when ``fit`` True."""
    fig, ax = plt.subplots(figsize=fig_size(width_mm, 4.5 / 7.0),
                           constrained_layout=True)
    sub = df[[x, y]].dropna()
    ax.scatter(sub[x], sub[y], s=24, alpha=.8, c=OKABE[0], edgecolors='none')
    corr = pearson(sub[x], sub[y])
    r, p, n = corr['pearson_r'], corr['pearson_p'], corr['n']
    label = f"n={n}"
    if r is not None:
        label += f", Pearson r={r:.3f}"
    if p is not None:
        label += f", p={p:.3g}"
    if n >= 2:
        coef = np.polyfit(sub[x].to_numpy(dtype=float),
                          sub[y].to_numpy(dtype=float), 1)
        corr['ols'] = {'slope': jnum(coef[0]), 'intercept': jnum(coef[1])}
        if fit:
            xs = np.linspace(float(sub[x].min()), float(sub[x].max()), 100)
            ax.plot(xs, np.polyval(coef, xs), color=OKABE[3], lw=1.2,
                    label='OLS line')
            ax.legend(loc='best', fontsize=8)
    ax.set_xlabel(x)
    ax.set_ylabel(y)
    ax.set_title(f"{title}  ({label})", fontsize=10)
    ax.grid(alpha=.2)
    audit = _save_figure(fig, out, title, palette=[OKABE[0]])
    corr.update({'x': x, 'y': y, 'fit': bool(fit)})
    return corr, audit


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
    ap.add_argument('--width', default='double',
                    help='figure width: "single" (89 mm), "double" (183 mm), or '
                         'a number with unit (mm/cm/in/pt; mm default)')
    ap.add_argument('--table', default=None,
                    help='SQLite table/view name (default: task mention, else '
                         'largest table)')
    ap.add_argument('--sql', default=None,
                    help='read-only SELECT/WITH/PRAGMA/EXPLAIN query for a '
                         'SQLite input')
    ap.add_argument('--task-file', default=None,
                    help='task.md path; default: sibling task.md next to a '
                         'JSON case file')
    a = ap.parse_args()

    WIDTH_MM = parse_width(a.width)
    width_class = ('single-column (89 mm)' if abs(WIDTH_MM - 89.0) < 0.5 else
                   'double-column (183 mm)' if abs(WIDTH_MM - 183.0) < 0.5 else
                   f'custom ({WIDTH_MM:.1f} mm)')

    src = pathlib.Path(a.input)
    out = pathlib.Path(a.output)
    out.mkdir(parents=True, exist_ok=True)

    task_md, task_file_used = read_task_md(src, a.task_file)
    df, contract, data_path, table_kind, ctx, db_info = load_input(
        src, table=a.table, sql=a.sql, task_md=task_md)
    task_sha = sha(task_file_used) if task_file_used else None
    change_log = []

    dt_col = datetime_column(df) if len(df.columns) else None
    if dt_col is not None and not pd.api.types.is_datetime64_any_dtype(df[dt_col]):
        parsed, fmt = parse_datetime(df[dt_col])
        df[dt_col] = parsed if parsed is not None else pd.to_datetime(df[dt_col], errors='coerce')
        change_log.append(f"coerced datetime column '{dt_col}' with format='{fmt}'")

    # Coerce non-finite numeric values (inf) to missing and report the count;
    # nothing is silently dropped and every coercion is recorded.
    inf_counts = {}
    for c in df.select_dtypes(include='number').columns.tolist():
        try:
            mask = np.isinf(df[c].to_numpy(dtype=float))
            k = int(mask.sum())
            if k:
                inf_counts[c] = k
                df[c] = df[c].where(~mask, np.nan)
        except Exception:
            pass
    non_finite_coerced = int(sum(inf_counts.values()))
    if non_finite_coerced:
        change_log.append(
            f"coerced {non_finite_coerced} non-finite numeric value(s) (inf) "
            f"to missing: {inf_counts}")

    all_numeric = df.select_dtypes(include='number').columns.tolist()
    cats = categorical_columns(df, all_numeric, dt_col)
    group_col = select_group_column(df, cats, ctx)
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

    # Deterministic CJK font resolution. Figure text can legitimately contain
    # Chinese/Japanese/Korean titles, column names or group labels; DejaVu has
    # no CJK glyphs, so without this the text silently renders as missing-glyph
    # boxes. Resolve a covering font when CJK is present, otherwise leave fonts
    # untouched (an all-ASCII figure stays byte-identical).
    text_sources = [a.title] + [str(c) for c in df.columns]
    if group_col is not None:
        text_sources += [str(g) for g in df[group_col].dropna().unique().tolist()]
    font_info = setup_cjk_font(text_sources)
    if font_info['cjk_detected']:
        if font_info.get('cjk_font_used'):
            change_log.append(
                f"CJK text detected; embedded font '{font_info['cjk_font_used']}' "
                f"covers {font_info['cjk_codepoint_count']} distinct CJK "
                f"codepoint(s) (sha256 {font_info['cjk_font_sha256'][:12]}...), "
                f"pdf.fonttype=42")
        else:
            change_log.append(
                "CJK text detected but no covering font found; rendered with "
                "DejaVu fallback (CJK glyphs may be missing); cjk_fallback=true")

    # Capture warnings emitted while building/saving figures so the
    # readability check can report missing-glyph events honestly.
    warning_messages = []
    _orig_showwarning = warnings.showwarning

    def _capture_showwarning(message, category, filename, lineno, file=None, line=None):
        warning_messages.append(f'{category.__name__}: {message}')
        return _orig_showwarning(message, category, filename, lineno,
                                 file=file, line=line)

    warnings.showwarning = _capture_showwarning
    warnings.simplefilter('always')

    sig_report = []
    caption_extra = ""
    computed = {}      # output_contract fields we can fill with real values
    scatter_pair = None
    audit = {}
    fit_used = False

    if override_xy is not None:
        fit_used = bool(a.fit or auto_fit(ctx))
        stat, audit = render_scatter(df, override_xy[0], override_xy[1], out,
                                     a.title, fit_used, WIDTH_MM)
        kind = 'scatter'
        scatter_pair = (override_xy[0], override_xy[1])
        r = stat.get('pearson_r')
        p = stat.get('pearson_p')
        caption_extra = f"n={stat['n']} complete pairs"
        caption_extra += f", Pearson r={r:.3f}" if r is not None else ""
        caption_extra += f", p={p:.3g}" if p is not None else ""
        caption_extra += "."
        if stat.get('ols'):
            computed['regression'] = dict(stat['ols'], x=override_xy[0],
                                          y=override_xy[1], n=stat['n'])
        change_log.append(f"override scatter of '{override_xy[0]}' vs "
                          f"'{override_xy[1]}'")
        if fit_used:
            change_log.append("OLS regression line drawn (%s)"
                              % ('--fit' if a.fit else 'task mentions regression'))
    elif dt_col is not None and numeric and not group_col:
        y = numeric[0]
        fig, ax = plt.subplots(figsize=fig_size(WIDTH_MM, 4.5 / 7.0),
                               constrained_layout=True)
        order = df.sort_values(dt_col)
        ax.plot(order[dt_col], order[y], marker='o', ms=3.5, lw=1.4,
                color=OKABE[0])
        ax.set_xlabel(dt_col)
        ax.set_ylabel(y)
        kind = 'time-trend'
        ax.tick_params(axis='x', labelrotation=30)
        ax.set_title(a.title, fontsize=10)
        ax.grid(axis='y', alpha=.2)
        audit = _save_figure(fig, out, a.title, palette=[OKABE[0]])
        trend = trend_stats(df, dt_col, y)
        computed['trend'] = trend
        computed['summary_stat'] = {y: describe_values(df[y])}
        caption_extra = (f"n={trend['n']} observations"
                         + (f" from {trend['start']} to {trend['end']}"
                            if trend['start'] else ""))
        if trend.get('change') is not None:
            caption_extra += f", net change {trend['change']:.4g}"
        if trend.get('slope_per_day') is not None:
            caption_extra += f", OLS slope {trend['slope_per_day']:.4g}/day"
        if trend.get('pearson_r') is not None:
            caption_extra += (f", Pearson r={trend['pearson_r']:.3f}, "
                              f"p={trend['pearson_p']:.3g}"
                              if trend.get('pearson_p') is not None else
                              f", Pearson r={trend['pearson_r']:.3f}")
        caption_extra += "."
        change_log.append(f"datetime column '{dt_col}' + numeric '{y}' -> "
                          f"time-trend line; computed real trend statistics")
    elif group_col is not None and numeric:
        auto_sig = auto_significance(ctx)
        do_sig = bool(a.significance or auto_sig)
        sig_report, audit = render_grouped(df, group_col, numeric, out, a.title,
                                           do_sig, WIDTH_MM)
        kind = 'grouped-comparison'
        n_tests = sum(len(s['tests']) for s in sig_report)
        n_sig = sum(1 for s in sig_report for t in s['tests']
                    if t.get('significant'))
        n_skipped = sum(1 for s in sig_report for t in s['tests']
                        if t.get('skipped'))
        caption_extra = (
            f"Groups (colors) ordered by median {numeric[0]}; "
            f"whiskers = 1.5xIQR, bars = SD; per-group n in labels. "
            f"Pairwise Welch t-tests computed ({n_tests} adjacent pairs, "
            f"{n_sig} p<0.05"
            + (f", {n_skipped} skipped" if n_skipped else "") +
            ") and recorded in result.json.")
        change_log.append(
            f"detected categorical group column '{group_col}' x {len(numeric)} "
            f"numeric feature(s); selected grouped dot+box instead of scatter")
        if do_sig:
            change_log.append(
                f"computed pairwise Welch t-tests; annotated {n_sig} p<0.05 "
                f"bracket(s) on figure panels"
                + (" (task text mentions significance/testing)" if (
                    auto_sig and not a.significance) else " (--significance)"))
        else:
            change_log.append(
                f"computed {n_tests} pairwise Welch t-test(s) into result.json "
                f"(brackets not drawn; significance not requested)")
        n_missing_group = int(df[group_col].isna().sum())
        if n_missing_group:
            change_log.append(
                f"excluded {n_missing_group} row(s) with missing group value "
                f"from grouped comparison (reported in data_quality)")
        gm, ss, pcs = group_contract_stats(df, group_col, numeric)
        computed['group_means'] = gm
        computed['summary_stat'] = ss
        computed['per_class_summary'] = pcs
        change_log.append("computed real group_means / summary_stat / "
                          "per_class_summary for output_contract")
    elif len(numeric) >= 2 and group_col is None:
        mention = ' '.join(filter(None, [task_text(ctx), ctx.get('title', '')]))
        x, y = select_scatter_pair(numeric, mention, task_text(ctx))
        fit_used = bool(a.fit or auto_fit(ctx))
        stat, audit = render_scatter(df, x, y, out, a.title, fit_used, WIDTH_MM)
        kind = 'scatter'
        scatter_pair = (x, y)
        r = stat.get('pearson_r')
        p = stat.get('pearson_p')
        caption_extra = f"n={stat['n']} complete pairs"
        caption_extra += f", Pearson r={r:.3f}" if r is not None else ""
        caption_extra += f", p={p:.3g}" if p is not None else ""
        caption_extra += "."
        if stat.get('ols'):
            computed['regression'] = dict(stat['ols'], x=x, y=y, n=stat['n'])
        change_log.append(f"two+ numeric columns -> scatter of '{x}' vs '{y}'")
        if (x, y) != tuple(numeric[:2]):
            change_log.append("column pair chosen from case text (task/title "
                              "mention), not merely the first two numeric columns")
        if fit_used:
            change_log.append("OLS regression line drawn (%s)"
                              % ('--fit' if a.fit else 'task mentions regression'))
    elif len(numeric) == 1 and not group_col:
        x = numeric[0]
        vals = df[x].dropna()
        fig, axes = plt.subplots(1, 2, figsize=fig_size(WIDTH_MM, 3.6 / 9.0),
                                 constrained_layout=True)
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
        audit = _save_figure(fig, out, a.title, palette=[OKABE[0]])
        kind = 'distribution'
        desc = describe_values(vals)
        computed['summary_stat'] = {x: desc}
        computed['distribution_summary'] = {x: desc}
        stats_txt = f"n={desc['n']} non-missing"
        if desc.get('mean') is not None:
            stats_txt += f", mean={desc['mean']:.4g}"
        if desc.get('sd') is not None:
            stats_txt += f", SD={desc['sd']:.4g}"
        caption_extra = stats_txt + "; histogram + ECDF."
        change_log.append("single numeric column -> histogram + ECDF; "
                          "computed descriptive statistics")
    elif cats and not numeric:
        cat_col = group_col if group_col in cats else (cats[0] if cats else None)
        group_col = cat_col
        counts = df[cat_col].value_counts().sort_values()
        palette = [OKABE[i % len(OKABE)] for i in range(len(counts))]
        fig, ax = plt.subplots(figsize=fig_size(WIDTH_MM, 4.5 / 7.0),
                               constrained_layout=True)
        counts.plot.barh(ax=ax, color=palette)
        ax.set_xlabel('Count')
        ax.set_ylabel(cat_col)
        ax.set_title(a.title, fontsize=10)
        ax.grid(axis='x', alpha=.2)
        audit = _save_figure(fig, out, a.title, palette=palette)
        kind = 'categorical-count'
        computed['category_counts'] = {str(k): int(v) for k, v in counts.items()}
        caption_extra = (f"n={int(counts.sum())} records across {len(counts)} "
                         f"categories of '{cat_col}'.")
        change_log.append("categorical-only -> horizontal count bars")
    else:
        raise ValueError('no plottable columns')

    if kind == 'scatter' and scatter_pair is not None:
        c = pearson(df[scatter_pair[0]], df[scatter_pair[1]])
        c.update({'x': scatter_pair[0], 'y': scatter_pair[1]})
        computed['correlation'] = c

    readability = _finalize_readability(audit, warning_messages)
    warnings.showwarning = _orig_showwarning
    if readability.get('failed_checks'):
        change_log.append("readability_check flagged: "
                          + ", ".join(readability['failed_checks']))
    else:
        change_log.append("readability_check passed (labels, finite values, "
                          "font embedding, 300-dpi PNG, palette contrast)")

    # Measure the actual exported PDF page width back from its MediaBox and
    # report requested vs actual so journal compliance is machine-checkable.
    media = pdf_page_size_pts(out / 'figure.pdf')
    width_actual_pts = media[0] if media else None
    width_actual_mm = (width_actual_pts / 72.0 * MM_PER_IN) if media else None
    width_exact = (media is not None and width_actual_mm is not None and
                   abs(width_actual_mm - WIDTH_MM) <= 0.5)
    change_log.append(
        f"exported at {width_class}: requested {WIDTH_MM:.1f} mm, measured "
        f"MediaBox width "
        f"{f'{width_actual_mm:.2f} mm' if width_actual_mm is not None else 'n/a'} "
        f"({'exact' if width_exact else 'MISMATCH'})")

    missing_by_column = {k: int(v) for k, v in
                         df.isna().sum().to_dict().items()}
    duplicate_rows = int(df.duplicated().sum())
    rows_with_missing_group = (int(df[group_col].isna().sum())
                               if group_col in df.columns else 0)
    data_quality = {
        'rows': int(len(df)),
        'columns': int(len(df.columns)),
        'missing_cells': int(sum(missing_by_column.values())),
        'missing_by_column': missing_by_column,
        'duplicate_rows': duplicate_rows,
        'rows_with_missing_group': rows_with_missing_group,
        'non_finite_numeric_cells_coerced': non_finite_coerced,
        'missing_policy': 'reported; pairwise-complete per statistic',
        'duplicate_policy': 'reported; retained (not removed)',
    }
    exceptions = []
    missing_cols = {k: v for k, v in missing_by_column.items() if v}
    if missing_cols:
        exceptions.append({
            'kind': 'missing_values', 'detail': missing_cols,
            'action': 'reported; pairwise-complete per statistic'})
    if duplicate_rows:
        exceptions.append({
            'kind': 'duplicate_rows', 'count': duplicate_rows,
            'action': 'reported; retained (not removed)'})
    if non_finite_coerced:
        exceptions.append({
            'kind': 'non_finite_coerced', 'detail': inf_counts,
            'action': 'inf replaced by missing and reported'})
    if font_info.get('cjk_fallback'):
        exceptions.append({
            'kind': 'cjk_font_fallback',
            'detail': {'cjk_codepoint_count': font_info.get(
                'cjk_codepoint_count')},
            'action': 'rendered with default font; CJK glyphs may be missing'})
    if sig_report:
        skipped = [(s['feature'], t.get('group_a'), t.get('group_b'),
                    t.get('skipped')) for s in sig_report for t in s['tests']
                   if t.get('skipped')]
        if skipped:
            exceptions.append({
                'kind': 'significance_skipped', 'count': len(skipped),
                'detail': skipped[:10],
                'action': 'pair left untested; no p-value fabricated'})

    report = {
        'rows': int(len(df)),
        'columns': df.columns.tolist(),
        'missing_by_column': missing_by_column,
        'duplicate_rows': duplicate_rows,
        'chart_type': kind,
        'datetime_column': dt_col,
        'group_column': group_col,
        'numeric_columns': numeric,
        'table_kind': table_kind,
        'source_sha256': sha(data_path),
        'task_file': str(task_file_used.resolve()) if task_file_used else None,
        'task_file_sha256': task_sha,
        'database': db_info,
        'png_dpi': 300,
        'figure_width_requested_mm': round(WIDTH_MM, 2),
        'figure_width_class': width_class,
        'figure_width_actual_pt': round(width_actual_pts, 3) if width_actual_pts is not None else None,
        'figure_width_actual_mm': round(width_actual_mm, 2) if width_actual_mm is not None else None,
        'figure_width_exact': width_exact,
        'cjk_detected': font_info['cjk_detected'],
        'cjk_font_used': font_info['cjk_font_used'],
        'cjk_font_sha256': font_info['cjk_font_sha256'],
        'cjk_glyphs_covered': font_info['cjk_glyphs_covered'],
        'cjk_fallback': font_info['cjk_fallback'],
        'data_quality': data_quality,
        'exceptions': exceptions,
        'readability_check': readability,
        'status': 'complete',
    }

    script_path = pathlib.Path(__file__).resolve()
    script_bytes = script_path.read_bytes()
    (out / 'plot_code.py').write_bytes(script_bytes)
    plot_code_sha = hashlib.sha256(script_bytes).hexdigest()
    plot_recipe = {
        'case_id': a.case_id,
        'chart_type': kind,
        'title': a.title,
        'source_table_kind': table_kind,
        'x': scatter_pair[0] if scatter_pair else None,
        'y': scatter_pair[1] if scatter_pair else None,
        'group_column': group_col,
        'numeric_columns': numeric,
        'fit': fit_used if kind == 'scatter' else None,
        'width_mm': round(WIDTH_MM, 2),
        'significance_annotated': bool(kind == 'grouped-comparison' and (
            a.significance or auto_significance(ctx))),
        'rows': int(len(df)),
        'columns': df.columns.tolist(),
        'source_path': str(data_path.resolve()),
    }
    if db_info:
        plot_recipe['database'] = {
            'table': db_info.get('table'), 'query': db_info.get('query')}
    report['plot_code'] = 'plot_code.py'
    report['plot_code_sha256'] = plot_code_sha

    # Evidence chain for independent verification: snapshot of the analyzed
    # table, the rules actually applied, and a deterministic (timestamp-free)
    # run log. Written after plotting so figure/caption bytes are unaffected.
    snapshot_name = 'data_snapshot.csv'
    df.to_csv(out / snapshot_name, index=False)
    snapshot_sha = sha(out / snapshot_name)
    source_snapshot_name = None
    if table_kind == 'csv':
        source_snapshot_name = 'source_snapshot.csv'
        (out / source_snapshot_name).write_bytes(data_path.read_bytes())

    rules = {
        'schema_version': 1,
        'case_id': a.case_id,
        'chart_selection': {
            'rule': ('chart_type from actual column dtypes plus task/title '
                     'cues: datetime+numeric -> time-trend; categorical+numeric '
                     '-> grouped comparison; >=2 numeric -> scatter; 1 numeric '
                     '-> distribution; categorical-only -> categorical counts'),
            'chart_type': kind,
            'x': scatter_pair[0] if scatter_pair else None,
            'y': scatter_pair[1] if scatter_pair else None,
            'group_column': group_col,
            'numeric_columns': numeric,
            'datetime_column': dt_col,
            'fit': bool(fit_used) if kind == 'scatter' else None,
            'significance_annotated': bool(
                kind == 'grouped-comparison' and
                (a.significance or auto_significance(ctx))),
        },
        'data_policy': {
            'rows': int(len(df)),
            'columns': [str(c) for c in df.columns],
            'missing': 'reported; pairwise-complete per statistic',
            'duplicates': 'reported; retained (not removed)',
            'outliers': 'not removed; all rows retained',
            'non_finite_numeric_coerced': non_finite_coerced,
            'source_file': str(data_path.resolve()),
            'source_sha256': report['source_sha256'],
            'source_snapshot': source_snapshot_name,
            'snapshot_file': snapshot_name,
            'snapshot_sha256': snapshot_sha,
        },
        'statistics': {
            'error_bar': ('mean +/- SD (ddof=1); box whiskers = 1.5xIQR'
                          if kind == 'grouped-comparison' else None),
            'significance_test': (
                'two-sided Welch t-test (equal_var=False) on adjacent ordered '
                'groups; no multiple-comparison correction'
                if sig_report else None),
            'correlation': ('Pearson r, two-sided p, pairwise complete'
                            if kind == 'scatter' else None),
            'computed_from': snapshot_name,
        },
        'figure': {
            'width_mm_requested': round(WIDTH_MM, 2),
            'width_mm_measured': (round(width_actual_mm, 2)
                                  if width_actual_mm is not None else None),
            'width_exact': width_exact,
            'width_class': width_class,
            'png_dpi': 300,
            'formats': ['figure.pdf (vector, Type-42 fonts)',
                        'figure.png (300 dpi)'],
            'palette': 'Okabe-Ito colorblind-safe',
            'palette_hex': list(OKABE),
            'pdf_metadata_creation_date': None,
        },
        'readability_check': {
            'all_passed': bool(readability.get('all_passed')),
            'failed_checks': readability.get('failed_checks', []),
        },
    }
    if db_info:
        rules['data_policy']['database'] = db_info
    (out / 'rules.json').write_text(json.dumps(
        rules, indent=2, ensure_ascii=False, sort_keys=True))
    rules_sha = sha(out / 'rules.json')

    report['data_snapshot'] = snapshot_name
    report['data_snapshot_sha256'] = snapshot_sha
    report['source_snapshot'] = source_snapshot_name
    report['rules_file'] = 'rules.json'
    report['rules_sha256'] = rules_sha

    provenance = {
        'input': str(data_path.resolve()),
        'source_sha256': report['source_sha256'],
        'rules': ['dtype-and-purpose based schema inference',
                  'grouped comparison for categorical x numeric',
                  'datetime columns use a temporal axis',
                  'SQLite read-only table/query ingest when input is a database',
                  'task.md / task text feeds column, fit and test cues',
                  'no silent outlier removal; missing and duplicates reported',
                  'real statistics only (Pearson r, Welch t, OLS, descriptors)',
                  'machine-checked readability_check on every figure'],
        'script': 'render.py',
        'plot_code': 'plot_code.py',
        'plot_code_sha256': plot_code_sha,
        'palette': 'Okabe-Ito colorblind-safe',
        'task_file': str(task_file_used.resolve()) if task_file_used else None,
        'task_file_sha256': task_sha,
        'evidence': {
            'data_snapshot': snapshot_name,
            'data_snapshot_sha256': snapshot_sha,
            'source_snapshot': source_snapshot_name,
            'rules_file': 'rules.json',
            'rules_sha256': rules_sha,
            'run_log': 'run_log.jsonl',
        },
    }
    if db_info:
        provenance['database'] = db_info

    if kind == 'time-trend':
        caption = (f"Figure. {a.title}. Time-trend line of {numeric[0]} over "
                   f"{dt_col} for {len(df)} records (sorted by {dt_col}). "
                   f"Points are raw observations; no smoothing applied. "
                   + caption_extra)
    elif kind == 'grouped-comparison':
        caption = (f"Figure. {a.title}. Grouped comparison of "
                   f"{len(numeric)} numeric feature(s) across groups of "
                   f"'{group_col}' ({df[group_col].nunique()} groups, "
                   f"n={len(df)}). " + caption_extra)
    else:
        caption = (f"Figure. {a.title}. {kind} visualization of {len(df)} "
                   f"records. Axes use source column names and units when "
                   f"supplied. " + caption_extra)
    if db_info and db_info.get('table'):
        caption += (f" Source: SQLite table '{db_info['table']}' "
                    f"({db_info.get('query')}).")
    if width_actual_mm is not None:
        caption += (f" Figure width = {width_actual_mm:.1f} mm ({width_class}), "
                    f"exported at journal column width without re-layout.")
    if font_info['cjk_font_used']:
        caption += (f" CJK text embedded with '{font_info['cjk_font_used']}' "
                    f"(Type-42 TrueType subset).")
    elif font_info['cjk_fallback']:
        caption += (" CJK text present but no covering font was found in this "
                    "environment; CJK glyphs may be missing (see quality_report).")
    caption += (" Editable plotting code: plot_code.py. Missing values and "
                "duplicate rows are reported in quality_report.json.")
    (out / 'caption.txt').write_text(caption)

    change_log.append(
        "wrote verifiable evidence chain: data_snapshot.csv (analyzed table), "
        "rules.json (chart/statistics/policy rules), run_log.jsonl "
        "(deterministic step log)"
        + (", source_snapshot.csv (raw input copy)"
           if source_snapshot_name else "")
        + "; sha256 hashes recorded in result.json / quality_report.json")

    uncertainty = [
        'Error bars denote SD (ddof=1); no inferential claim unless pairwise '
        't-tests are reported (see significance_tests).',
        'Units are preserved only when present in the source column names or '
        'supplied metadata.',
    ]
    if kind == 'grouped-comparison':
        uncertainty.append(
            'Pairwise Welch t-tests (two-sided, equal_var=False) are computed '
            'on adjacent ordered groups; no multiple-comparison correction is '
            'applied.')
    if kind == 'scatter':
        uncertainty.append(
            'Scatter annotations (Pearson r, p) describe linear association '
            'only; correlation is not causation.')

    result = {
        'case_id': a.case_id,
        'status': 'complete',
        'chart_type': kind,
        'figure_pdf': 'figure.pdf',
        'figure_png': 'figure.png',
        'plot_code': 'plot_code.py',
        'plot_code_sha256': plot_code_sha,
        'plot_recipe': plot_recipe,
        'quality_report': 'quality_report.json',
        'provenance': 'provenance.json',
        'caption': 'caption.txt',
        'sources': [str(data_path.resolve())],
        'source_table_kind': table_kind,
        'task_file': str(task_file_used.resolve()) if task_file_used else None,
        'task_file_sha256': task_sha,
        'uncertainty': uncertainty,
        'change_log': change_log,
        'data_quality': data_quality,
        'exceptions': exceptions,
        'readability_check': readability,
        'figure_width_requested_mm': round(WIDTH_MM, 2),
        'figure_width_actual_mm': round(width_actual_mm, 2) if width_actual_mm is not None else None,
        'figure_width_class': width_class,
        'figure_width_exact': width_exact,
        'cjk_detected': font_info['cjk_detected'],
        'cjk_font_used': font_info['cjk_font_used'],
        'cjk_font_sha256': font_info['cjk_font_sha256'],
        'cjk_glyphs_covered': font_info['cjk_glyphs_covered'],
        'cjk_fallback': font_info['cjk_fallback'],
    }
    if db_info:
        result['database'] = db_info
    if sig_report:
        result['significance_tests'] = sig_report
    for key, val in computed.items():
        if val is not None:
            result[str(key)] = val    # real computed value for a contract field
    alias_lookup = {}
    for canonical, names in CONTRACT_ALIASES.items():
        for nm in names:
            alias_lookup.setdefault(nm, canonical)
    for key in contract:
        k = str(key)
        if result.get(k) is None:
            canonical = alias_lookup.get(k.lower())
            if canonical and computed.get(canonical) is not None:
                result[k] = computed[canonical]
    for key in contract:
        result.setdefault(str(key), None)   # leave truly-unknown fields null
    result['output_contract_fields'] = sorted(str(k) for k in contract)
    result['output_contract_values'] = {
        k: ('filled' if result.get(k) is not None else 'null')
        for k in sorted(str(kk) for kk in contract)}
    result['output_contract_missing'] = sorted(
        k for k in (str(kk) for kk in contract) if result.get(k) is None)

    figure_pdf_sha = sha(out / 'figure.pdf')
    figure_png_sha = sha(out / 'figure.png')
    run_log_entries = [
        {'step': 1, 'name': 'read_input', 'status': 'completed',
         'detail': {'source': str(data_path.resolve()),
                    'source_sha256': report['source_sha256'],
                    'table_kind': table_kind,
                    'rows': int(len(df)),
                    'columns': [str(c) for c in df.columns],
                    'database': db_info}},
        {'step': 2, 'name': 'infer_roles', 'status': 'completed',
         'detail': {'numeric_columns': numeric,
                    'categorical_columns': cats,
                    'datetime_column': dt_col,
                    'group_column': group_col}},
        {'step': 3, 'name': 'select_chart', 'status': 'completed',
         'detail': {'chart_type': kind,
                    'x': scatter_pair[0] if scatter_pair else None,
                    'y': scatter_pair[1] if scatter_pair else None,
                    'fit': bool(fit_used) if kind == 'scatter' else None}},
        {'step': 4, 'name': 'render_and_export', 'status': 'completed',
         'detail': {'figure_pdf': 'figure.pdf',
                    'figure_pdf_sha256': figure_pdf_sha,
                    'figure_png': 'figure.png',
                    'figure_png_sha256': figure_png_sha,
                    'width_mm_requested': round(WIDTH_MM, 2),
                    'width_mm_measured': (round(width_actual_mm, 2)
                                          if width_actual_mm is not None
                                          else None),
                    'width_exact': width_exact}},
        {'step': 5, 'name': 'readability_check', 'status': 'completed',
         'detail': {'all_passed': bool(readability.get('all_passed')),
                    'failed_checks': readability.get('failed_checks', [])}},
        {'step': 6, 'name': 'write_evidence', 'status': 'completed',
         'detail': {'data_snapshot': snapshot_name,
                    'data_snapshot_sha256': snapshot_sha,
                    'source_snapshot': source_snapshot_name,
                    'rules_file': 'rules.json',
                    'rules_sha256': rules_sha}},
        {'step': 7, 'name': 'fill_output_contract', 'status': 'completed',
         'detail': {
             'contract_fields': len(result['output_contract_fields']),
             'filled': [k for k, v in result['output_contract_values'].items()
                        if v == 'filled'],
             'missing': result['output_contract_missing']}},
        {'step': 8, 'name': 'write_result', 'status': 'completed',
         'detail': {'result': 'result.json',
                    'caption': 'caption.txt',
                    'quality_report': 'quality_report.json',
                    'provenance': 'provenance.json',
                    'plot_code': 'plot_code.py'}},
    ]
    log_text = ''.join(json.dumps(e, ensure_ascii=False, sort_keys=True) + '\n'
                       for e in run_log_entries)
    (out / 'run_log.jsonl').write_text(log_text)
    run_log_sha = sha(out / 'run_log.jsonl')
    report['run_log'] = 'run_log.jsonl'
    report['run_log_sha256'] = run_log_sha
    provenance['evidence']['run_log_sha256'] = run_log_sha
    result['data_snapshot'] = snapshot_name
    result['data_snapshot_sha256'] = snapshot_sha
    result['source_snapshot'] = source_snapshot_name
    result['rules_file'] = 'rules.json'
    result['rules_sha256'] = rules_sha
    result['run_log'] = 'run_log.jsonl'
    result['run_log_sha256'] = run_log_sha
    (out / 'quality_report.json').write_text(
        json.dumps(report, indent=2, ensure_ascii=False, sort_keys=True))
    (out / 'provenance.json').write_text(json.dumps(
        provenance, indent=2, ensure_ascii=False, sort_keys=True))
    (out / 'result.json').write_text(
        json.dumps(result, indent=2, ensure_ascii=False, sort_keys=True))


if __name__ == '__main__':
    main()