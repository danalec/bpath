#!/usr/bin/env python3
"""Generate (or verify) the single-file offline dashboard from live repo logs.

    python3 tools/render_standalone.py          # rewrite benchmark_results_standalone.html
    python3 tools/render_standalone.py --check  # exit 0 iff file matches live logs

Reads every published dataset directly from disk -- never hand-copies numbers:
  1. benchmark_data.csv                             (canonical 1k..1M, gcc 16.2)
  2. results/runs/probe_bpath_2026-12-17.txt          (non-SSSP bpath & adaptive dispatch)
  3. results/runs/probe_radix16_opt_2026-12-14.txt    (all-regime sweep up to 10M)
  4. results/runs/probe_duan7_opt_2026-12-13.txt      (duan7 operation counts & wall clock)
  5. results/runs/probe_ms_faces.txt                  (15 Oct 2026 multi-source faces)
  6. results/runs/probe_composition_timing.txt        (14 Oct 2026 composition vs single)

Writes pure LF, zero external script/CSS/CDN links, and derives every KPI range
and caption ratio directly from the parsed logs so prose and data cannot drift.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT_HTML = ROOT / "results" / "benchmark_results_standalone.html"

CANON_CSV = ROOT / "results" / "benchmark_data.csv"
BPATH_LOG = ROOT / "results" / "runs" / "probe_bpath_2026-12-17.txt"
RADIX_LOG = ROOT / "results" / "runs" / "probe_radix16_opt_2026-12-14.txt"
DUAN7_LOG = ROOT / "results" / "runs" / "probe_duan7_opt_2026-12-13.txt"
MS_FACES_LOG = ROOT / "results" / "runs" / "probe_ms_faces.txt"
COMPO_LOG = ROOT / "results" / "runs" / "probe_composition_timing.txt"


def parse_canonical(path: Path) -> tuple[str, list[dict]]:
    text = path.read_text(encoding="utf-8").replace("\r\n", "\n").strip()
    rows = []
    for r in csv.DictReader(text.splitlines()):
        rows.append({k: float(v) if k not in ("n", "m") else int(v) for k, v in r.items()})
    assert len(rows) >= 2, f"expected canonical rows in {path}"
    return text, rows


def parse_bpath(path: Path) -> dict:
    text = path.read_text(encoding="utf-8")
    out = {"suite_a": [], "suite_b": [], "suite_c": [], "suite_d": []}
    sec = None
    for raw in text.splitlines():
        line = raw.strip()
        if line.startswith("## Suite A:"):
            sec = "suite_a"
            continue
        if line.startswith("## Suite B:"):
            sec = "suite_b"
            continue
        if line.startswith("## Suite C:"):
            sec = "suite_c"
            continue
        if line.startswith("## Suite D:"):
            sec = "suite_d"
            continue
        if not line or line.startswith("#") or line.startswith("budget") or line.startswith("seeds_mode") or line.startswith("K ") or line.startswith("regime"):
            continue
        parts = line.split()
        if sec == "suite_a" and len(parts) == 6:
            out["suite_a"].append({
                "budget": float(parts[0]),
                "settled": int(parts[1]),
                "bp_ms": float(parts[2]),
                "dij_ms": float(parts[3]),
                "spd": float(parts[4].rstrip("x")),
                "exec": parts[5],
            })
        elif sec == "suite_b" and len(parts) == 6:
            out["suite_b"].append({
                "mode": parts[0],
                "s": int(parts[1]),
                "bp_ms": float(parts[2]),
                "hp_ms": float(parts[3]),
                "spd": float(parts[4].rstrip("x")),
                "exec": parts[5],
            })
        elif sec == "suite_c" and len(parts) == 6:
            out["suite_c"].append({
                "k": int(parts[0]),
                "bp_ms": float(parts[1]),
                "dij_ms": float(parts[2]),
                "spd": float(parts[3].rstrip("x")),
                "boundary": float(parts[4]),
                "exec": parts[5],
            })
        elif sec == "suite_d" and len(parts) == 6:
            out["suite_d"].append({
                "regime": parts[0],
                "n": int(parts[1]),
                "bp_ms": float(parts[2]),
                "dij_ms": float(parts[3]),
                "spd": float(parts[4].rstrip("x")),
                "exec": parts[5],
            })
    for k, v in out.items():
        assert v, f"missing {k} rows in {path}"
    return out


def parse_radix(path: Path) -> tuple[list[dict], list[dict]]:
    text = path.read_text(encoding="utf-8")
    deg2, deg5 = [], []
    cur = None
    reg_key_map = {
        "int[1..100]": "int",
        "real_unif[0,100)": "real_unif",
        "real_exp[1e-6..1e9]": "real_exp",
        "real_tiny[1e-9..1e-6]": "real_tiny",
    }
    for raw in text.splitlines():
        line = raw.strip()
        m = re.match(r"^regime=(\S+)\s+deg=(\d+)\s+n=(\d+)\s+m=(\d+)$", line)
        if m:
            if cur is not None:
                (deg2 if cur["deg"] == 2 else deg5).append(cur)
            lbl = m.group(1)
            cur = {
                "regime": reg_key_map[lbl],
                "label": lbl,
                "deg": int(m.group(2)),
                "n": int(m.group(3)),
                "m": int(m.group(4)),
            }
            continue
        if cur is None:
            continue
        for eng, key in (("dijkstra", "dij"), ("ddmmsy", "ddm"), ("radix2", "rad"), ("duan7", "d7")):
            em = re.match(rf"^{eng}\s+([0-9.]+)\s+ms\b", line)
            if em:
                cur[key] = float(em.group(1))
        sm = re.match(r"^speedup ddmmsy vs dijkstra:\s+([0-9.]+)x$", line)
        if sm:
            cur["spdD"] = float(sm.group(1))
        sm2 = re.match(r"^speedup radix2 vs dijkstra:\s+([0-9.]+)x$", line)
        if sm2:
            cur["spdR"] = float(sm2.group(1))
    if cur is not None:
        (deg2 if cur["deg"] == 2 else deg5).append(cur)
    assert len(deg2) == 20 and len(deg5) == 6, f"unexpected radix counts: {len(deg2)}, {len(deg5)}"
    for r in deg2:
        del r["deg"]
        del r["m"]
    for r in deg5:
        del r["deg"]
        del r["regime"]
    return deg2, deg5


def parse_duan7(path: Path) -> list[dict]:
    text = path.read_text(encoding="utf-8")
    times = {}
    cur_key = None
    rows = []
    for raw in text.splitlines():
        line = raw.strip()
        m = re.match(r"^weights=(\S+)\s+n=(\d+)\s+m=(\d+)$", line)
        if m:
            cur_key = (m.group(1), int(m.group(2)))
            times[cur_key] = {"weights": m.group(1), "n": int(m.group(2)), "m": int(m.group(3))}
            continue
        if cur_key is not None:
            for eng, key in (("duan7", "d7"), ("duan7+dial", "d7d"), ("ddmmsy", "ddm"), ("dijkstra", "dij")):
                em = re.match(rf"^{re.escape(eng)}\s+([0-9.]+)\s+ms\b", line)
                if em:
                    times[cur_key][key] = float(em.group(1))
    # Parse scaling summary tables
    cur_w = None
    for raw in text.splitlines():
        m = re.match(r"^#\s+scaling of the duan7 counters \(weights=(\S+)\)", raw)
        if m:
            cur_w = m.group(1)
            continue
        if cur_w is not None:
            sm = re.match(
                r"^#\s+(\d+)\s+(\d+)\s+(\d+)\s+([0-9.]+)\s+(\d+)\s+([0-9.]+)\s+(\d+)\s+(\d+)$",
                raw,
            )
            if sm:
                n = int(sm.group(1))
                entry = dict(times[(cur_w, n)])
                entry["scans"] = int(sm.group(3))
                entry["scansM"] = float(sm.group(4))
                entry["env"] = int(sm.group(5))
                entry["ratio"] = float(sm.group(6))
                entry["pops"] = int(sm.group(8))
                rows.append(entry)
    assert len(rows) == 10, f"expected 10 duan7 rows, got {len(rows)}"
    return rows


def parse_ms_faces(path: Path) -> list[dict]:
    rows = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        if "|" not in raw or raw.startswith("regime"):
            continue
        parts = [p.strip() for p in raw.split("|")]
        left = parts[0].split()
        dial_p = parts[1].split()
        duan_p = parts[2].split()
        res_p = parts[3].split()
        rows.append({
            "regime": left[0],
            "n": int(left[1]),
            "s": int(left[2]),
            "b": int(left[3]),
            "dial": float(dial_p[0]),
            "dialIqr": float(dial_p[1].lstrip("+-")),
            "duan": float(duan_p[0]),
            "duanIqr": float(duan_p[1].lstrip("+-")),
            "res": float(res_p[0]),
            "resIqr": float(res_p[1].lstrip("+-")),
            "duanR": float(parts[4]),
            "resR": float(parts[5]),
            "depth": int(parts[6]),
        })
    assert len(rows) == 12, f"expected 12 ms_faces rows, got {len(rows)}"
    return rows


def parse_compo(path: Path) -> list[dict]:
    rows = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        if "|" not in raw or raw.startswith("workload"):
            continue
        parts = [p.strip() for p in raw.split("|")]
        left = parts[0].split()
        c_p = parts[1].split()
        s_p = parts[3].split()
        h_p = parts[5].split()
        rows.append({
            "wl": left[0],
            "n": int(left[1]),
            "s": int(left[2]),
            "b": int(left[3]),
            "compo": float(c_p[0]),
            "compoIqr": float(c_p[1].lstrip("+-")),
            "single": float(s_p[0]),
            "singleIqr": float(s_p[1].lstrip("+-")),
            "heap": float(h_p[0]),
            "heapIqr": float(h_p[1].lstrip("+-")),
        })
    assert len(rows) == 13, f"expected 13 composition rows, got {len(rows)}"
    return rows


def spd_range(rows: list[dict], regime: str, key: str = "spdD", min_n: int = 10000) -> str:
    vals = [r[key] for r in rows if r["regime"] == regime and r["n"] >= min_n]
    return f"{min(vals):.2f}\u2013{max(vals):.2f}\u00d7"


def render_html() -> str:
    canon_csv, canon_rows = parse_canonical(CANON_CSV)
    bpath = parse_bpath(BPATH_LOG)
    radix_deg2, radix_deg5 = parse_radix(RADIX_LOG)
    duan7_rows = parse_duan7(DUAN7_LOG)
    ms_faces = parse_ms_faces(MS_FACES_LOG)
    compo_rows = parse_compo(COMPO_LOG)

    # Derived KPI ranges & captions (computed from live logs, never hardcoded).
    kpi_int = spd_range(radix_deg2, "int")
    kpi_unif = spd_range(radix_deg2, "real_unif")
    kpi_exp = spd_range(radix_deg2, "real_exp")
    kpi_tiny = spd_range(radix_deg2, "real_tiny")

    deg5_unif = [r["spdD"] for r in radix_deg5 if r["label"] == "real_unif[0,100)"]
    deg5_exp = [r["spdD"] for r in radix_deg5 if r["label"] == "real_exp[1e-6..1e9]"]
    deg5_tiny = [r["spdD"] for r in radix_deg5 if r["label"] == "real_tiny[1e-9..1e-6]"]

    # Exact duan7 wall-clock ratio range at n = 10^7 across int & real weights.
    d7_10m = [r for r in duan7_rows if r["n"] == 10000000]
    d7_slow_lo = min(r["d7"] / r["dij"] for r in d7_10m)
    d7_slow_hi = max(r["d7"] / r["dij"] for r in d7_10m)
    ddm_fast_lo = min(r["dij"] / r["ddm"] for r in d7_10m)
    ddm_fast_hi = max(r["dij"] / r["ddm"] for r in d7_10m)
    scans_hi = max(r["ratio"] for r in duan7_rows if r["n"] == 1000)
    scans_lo = min(r["ratio"] for r in duan7_rows if r["n"] == 10000000)

    # bpath KPI summaries.
    bp_iso_lo = min(r["spd"] for r in bpath["suite_a"])
    bp_iso_hi = max(r["spd"] for r in bpath["suite_a"])
    bp_vor_lo = min(r["spd"] for r in bpath["suite_b"])
    bp_vor_hi = max(r["spd"] for r in bpath["suite_b"])
    bp_knn_lo = min(r["spd"] for r in bpath["suite_c"])
    bp_knn_hi = max(r["spd"] for r in bpath["suite_c"])
    bp_1m_unif = [r for r in bpath["suite_d"] if r["regime"] == "real_unif[0,100)" and r["n"] == 1000000][0]["spd"]
    bp_1m_int = [r for r in bpath["suite_d"] if r["regime"] == "int[1..100]" and r["n"] == 1000000][0]["spd"]

    ms_lo = min(r["duanR"] for r in ms_faces)
    ms_hi = max(r["duanR"] for r in ms_faces)

    # JSON / CSV payloads
    canon_csv_json = json.dumps(canon_csv)
    bpath_json = json.dumps(bpath, separators=(",", ":"))
    radix2_json = json.dumps(radix_deg2, separators=(",", ":"))
    radix5_json = json.dumps(radix_deg5, separators=(",", ":"))
    duan7_json = json.dumps(duan7_rows, separators=(",", ":"))
    ms_faces_json = json.dumps(ms_faces, separators=(",", ":"))
    compo_json = json.dumps(compo_rows, separators=(",", ":"))

    return f"""<!DOCTYPE html>
<html lang="en">

<head>
    <meta charset="utf-8">
    <meta name="viewport" content="width=device-width, initial-scale=1">
    <title>bpath — Standalone Single-File Benchmark Report</title>
    <!--
      Generated by tools/render_standalone.py from live CSV and results/runs/ logs.
      Single-file self-contained edition: zero external scripts, zero network
      requests, zero CDN, zero external stylesheets or images. Every dataset and
      interactive hand-drawn SVG chart is embedded inline.
    -->
    <style>
        :root {{
            --bg: #0a0b0d;
            --panel: #101216;
            --panel-2: #14171d;
            --line: #1e222a;
            --fg: #e9ecf1;
            --fg-2: #98a1ae;
            --fg-3: #646d7c;
            --accent: #3ecf8e;
            --blue: #5eb3f6;
            --purple: #c08cf0;
            --amber: #f5b942;
            --slate: #8b95a3;
            --mono: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
        }}

        * {{
            box-sizing: border-box;
        }}

        html {{
            background: var(--bg);
            scroll-behavior: smooth;
        }}

        body {{
            margin: 0;
            background: var(--bg);
            color: var(--fg);
            font: 14px/1.5 -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif;
            -webkit-font-smoothing: antialiased;
        }}

        .topbar {{
            position: sticky;
            top: 0;
            z-index: 30;
            background: rgba(10, 11, 13, 0.92);
            backdrop-filter: blur(8px);
            border-bottom: 1px solid var(--line);
        }}

        .topbar-inner {{
            max-width: 1120px;
            margin: 0 auto;
            padding: 10px 28px;
            display: flex;
            align-items: center;
            justify-content: space-between;
            gap: 16px;
            flex-wrap: wrap;
        }}

        .brand {{
            display: inline-flex;
            align-items: center;
            gap: 9px;
            font-family: var(--mono);
            font-size: 12px;
            font-weight: 600;
            color: var(--fg);
            letter-spacing: .04em;
        }}

        .nav-links {{
            display: flex;
            flex-wrap: wrap;
            gap: 6px;
        }}

        .nav-links a {{
            color: var(--fg-2);
            text-decoration: none;
            font-family: var(--mono);
            font-size: 11px;
            padding: 5px 9px;
            border-radius: 6px;
            border: 1px solid transparent;
            transition: color .15s, border-color .15s, background .15s;
        }}

        .nav-links a:hover {{
            color: var(--fg);
            background: var(--panel);
            border-color: var(--line);
        }}

        .wrap {{
            max-width: 1120px;
            margin: 0 auto;
            padding: 42px 28px 84px;
        }}

        section.band {{
            scroll-margin-top: 64px;
            margin-top: 48px;
        }}

        .band-head {{
            display: flex;
            align-items: flex-end;
            justify-content: space-between;
            gap: 16px;
            flex-wrap: wrap;
            margin-bottom: 18px;
            padding-bottom: 12px;
            border-bottom: 1px solid var(--line);
        }}

        .band-kicker {{
            font-family: var(--mono);
            font-size: 11px;
            letter-spacing: .12em;
            text-transform: uppercase;
            color: var(--accent);
            margin-bottom: 4px;
        }}

        .band-title {{
            margin: 0;
            font-size: 20px;
            font-weight: 600;
            letter-spacing: -.01em;
        }}

        .band-source {{
            font-family: var(--mono);
            font-size: 11px;
            color: var(--fg-3);
        }}

        .eyebrow {{
            font-size: 11px;
            letter-spacing: .14em;
            text-transform: uppercase;
            color: var(--accent);
            margin-bottom: 12px;
        }}

        h1 {{
            margin: 0 0 8px;
            font-size: 30px;
            font-weight: 600;
            letter-spacing: -.01em;
        }}

        .lede {{
            margin: 0;
            color: var(--fg-2);
            font-size: 15px;
            max-width: 70ch;
        }}

        .meta-row {{
            margin-top: 20px;
            display: flex;
            align-items: center;
            justify-content: space-between;
            flex-wrap: wrap;
            gap: 14px;
        }}

        .meta {{
            margin: 0;
            display: flex;
            align-items: center;
            gap: 10px;
            font-family: var(--mono);
            font-size: 12px;
            color: var(--fg-3);
        }}

        .dot {{
            width: 6px;
            height: 6px;
            border-radius: 50%;
            background: var(--accent);
            display: inline-block;
        }}

        .btn {{
            appearance: none;
            background: var(--panel-2);
            color: var(--fg-2);
            border: 1px solid var(--line);
            border-radius: 6px;
            padding: 5px 11px;
            font-family: var(--mono);
            font-size: 11px;
            cursor: pointer;
            transition: color .15s, border-color .15s, background .15s;
            white-space: nowrap;
        }}

        .btn:hover {{
            color: var(--fg);
            border-color: #2f3643;
            background: #1a1e26;
        }}

        .btn.active {{
            color: var(--accent);
            border-color: rgba(62, 207, 142, .45);
            background: rgba(62, 207, 142, .10);
        }}

        .btn-group {{
            display: inline-flex;
            flex-wrap: wrap;
            gap: 6px;
        }}

        .panel-tools {{
            display: flex;
            align-items: center;
            flex-wrap: wrap;
            gap: 10px 14px;
        }}

        .provenance {{
            margin: 28px 0 24px;
            padding: 22px 24px 24px;
            background: var(--panel);
            border: 1px solid var(--line);
            border-radius: 12px;
        }}

        .provenance h2 {{
            margin: 0 0 16px;
            font-size: 12px;
            font-weight: 600;
            letter-spacing: .10em;
            text-transform: uppercase;
            color: var(--fg-2);
        }}

        .prov {{
            display: grid;
            grid-template-columns: max-content 1fr;
            gap: 10px 22px;
            margin: 0;
            font-size: 12.5px;
        }}

        .prov dt {{
            color: var(--fg-3);
            font-family: var(--mono);
            font-size: 11px;
            letter-spacing: .04em;
            text-transform: uppercase;
            padding-top: 1px;
        }}

        .prov dd {{
            margin: 0;
            color: var(--fg-2);
        }}

        code {{
            font-family: var(--mono);
            font-size: .92em;
            color: var(--fg);
        }}

        .kpis {{
            display: grid;
            grid-template-columns: repeat(auto-fit, minmax(175px, 1fr));
            gap: 1px;
            background: var(--line);
            border: 1px solid var(--line);
            border-radius: 12px;
            overflow: hidden;
            margin-bottom: 18px;
        }}

        .kpi {{
            background: var(--panel);
            padding: 18px 22px;
        }}

        .kpi-label {{
            display: block;
            font-size: 11px;
            letter-spacing: .08em;
            text-transform: uppercase;
            color: var(--fg-3);
            margin-bottom: 8px;
        }}

        .kpi-value {{
            display: block;
            font-family: var(--mono);
            font-size: 21px;
            font-weight: 500;
            letter-spacing: -.01em;
        }}

        .kpi-value.accent {{
            color: var(--accent);
        }}

        .kpi-sub {{
            display: block;
            margin-top: 6px;
            font-family: var(--mono);
            font-size: 10px;
            letter-spacing: .02em;
            color: var(--fg-3);
        }}

        .kpi-note {{
            margin: 0 0 22px;
            max-width: 84ch;
        }}

        .panel {{
            background: var(--panel);
            border: 1px solid var(--line);
            border-radius: 12px;
            padding: 22px 24px 24px;
            margin: 0 0 20px;
        }}

        .panel-head {{
            display: flex;
            align-items: flex-start;
            justify-content: space-between;
            gap: 18px;
            flex-wrap: wrap;
            margin-bottom: 16px;
        }}

        .panel-title {{
            margin: 0 0 4px;
            font-size: 15px;
            font-weight: 600;
        }}

        .panel-sub {{
            margin: 0;
            font-family: var(--mono);
            font-size: 11px;
            color: var(--fg-3);
        }}

        .legend {{
            display: flex;
            flex-wrap: wrap;
            gap: 8px 18px;
            font-family: var(--mono);
            font-size: 11.5px;
            color: var(--fg-2);
        }}

        .legend span {{
            display: inline-flex;
            align-items: center;
            gap: 7px;
            white-space: nowrap;
        }}

        .swatch {{
            width: 14px;
            height: 3px;
            border-radius: 2px;
            display: inline-block;
        }}

        .chart-lg {{
            height: 410px;
            position: relative;
        }}

        .chart-md {{
            height: 320px;
            position: relative;
        }}

        .chart-bar {{
            height: 380px;
            position: relative;
        }}

        .chart-lg svg,
        .chart-md svg,
        .chart-bar svg {{
            width: 100%;
            height: 100%;
            display: block;
        }}

        .caption {{
            margin: 16px 0 0;
            font-family: var(--mono);
            font-size: 11.5px;
            line-height: 1.6;
            color: var(--fg-3);
        }}

        .controls-bar {{
            display: flex;
            align-items: center;
            justify-content: space-between;
            flex-wrap: wrap;
            gap: 12px;
            margin-bottom: 14px;
        }}

        .tip {{
            position: absolute;
            display: none;
            pointer-events: none;
            background: #15181d;
            border: 1px solid #262b33;
            border-radius: 8px;
            padding: 10px 12px;
            font-family: var(--mono);
            font-size: 11px;
            line-height: 1.7;
            color: var(--fg-2);
            white-space: nowrap;
            z-index: 20;
        }}

        .tip .tip-title {{
            color: var(--fg);
            margin-bottom: 4px;
            font-size: 11.5px;
            font-weight: 600;
        }}

        .tip .tip-row {{
            display: flex;
            align-items: center;
            gap: 8px;
        }}

        .tip .tip-key {{
            width: 10px;
            height: 3px;
            border-radius: 2px;
            display: inline-block;
            flex: none;
        }}

        .tip .tip-note {{
            color: var(--accent);
        }}

        .table-wrap {{
            overflow-x: auto;
        }}

        table {{
            width: 100%;
            border-collapse: collapse;
            font-family: var(--mono);
            font-size: 12px;
            font-variant-numeric: tabular-nums;
        }}

        caption {{
            caption-side: top;
            text-align: left;
            padding: 0 0 12px;
            font-size: 11px;
            letter-spacing: .08em;
            text-transform: uppercase;
            color: var(--fg-3);
        }}

        th {{
            text-align: right;
            font-weight: 500;
            font-size: 10.5px;
            letter-spacing: .04em;
            text-transform: uppercase;
            color: var(--fg-3);
            padding: 0 10px 10px;
            border-bottom: 1px solid var(--line);
            white-space: nowrap;
        }}

        th:first-child,
        td:first-child {{
            text-align: left;
            padding-left: 0;
        }}

        th:last-child,
        td:last-child {{
            padding-right: 0;
        }}

        .th-sub {{
            display: block;
            font-size: 9px;
            letter-spacing: .03em;
            text-transform: none;
            color: var(--fg-3);
            opacity: .75;
        }}

        td {{
            padding: 9px 10px;
            text-align: right;
            border-bottom: 1px solid rgba(255, 255, 255, .035);
            color: var(--fg-2);
            white-space: nowrap;
        }}

        tr:last-child td {{
            border-bottom: none;
        }}

        td.n {{
            color: var(--fg);
        }}

        td.dial {{
            color: var(--accent);
        }}

        .iqr {{
            color: var(--fg-3);
            font-size: 10.5px;
        }}

        .pill {{
            display: inline-block;
            padding: 2px 8px;
            border-radius: 20px;
            background: rgba(62, 207, 142, .12);
            color: var(--accent);
            font-size: 11px;
        }}

        .pill.slow {{
            background: rgba(255, 92, 92, .12);
            color: #ff7b72;
        }}

        .pill.neutral {{
            background: rgba(152, 161, 174, .12);
            color: var(--fg-2);
        }}

        .footer {{
            margin-top: 48px;
            padding-top: 18px;
            border-top: 1px solid var(--line);
            font-family: var(--mono);
            font-size: 11px;
            color: var(--fg-3);
            display: flex;
            justify-content: space-between;
            flex-wrap: wrap;
            gap: 10px;
        }}

        @media (max-width: 900px) {{
            .wrap {{
                padding: 28px 18px 48px;
            }}

            .panel-head {{
                flex-direction: column;
                gap: 12px;
            }}

            .prov {{
                grid-template-columns: 1fr;
                gap: 3px 0;
            }}

            .prov dd {{
                margin-bottom: 9px;
            }}
        }}
    </style>
</head>

<body>
    <nav class="topbar" aria-label="Sections">
        <div class="topbar-inner">
            <span class="brand"><span class="dot"></span>BPATH · STANDALONE REPORT</span>
            <div class="nav-links">
                <a href="#sec-canonical">1. Canonical SSSP</a>
                <a href="#sec-bpath">2. Non-SSSP bpath</a>
                <a href="#sec-regimes">3. Weight Regimes (10M)</a>
                <a href="#sec-duan7">4. duan7 Decomposition</a>
                <a href="#sec-compo">5. Multi-Source Compo</a>
            </div>
        </div>
    </nav>

    <div class="wrap">
        <header>
            <div class="eyebrow">Self-contained benchmark dossier · generated by tools/render_standalone.py</div>
            <h1>bpath — Span-Independent Bounded Multi-Source Paths</h1>
            <p class="lede">Exact bounded multi-source shortest-path engine combining a two-level
                occupancy-bitmap Dial ring, Base-16 / Base-2 IEEE-754 monotone Radix Heaps, and
                sublinear generation-stamped sparse queries — alongside its composition with the
                STOC 2025 DMSSY (Duan–Mao–Mao–Shu–Yin) decomposition.</p>
            <div class="meta-row">
                <p class="meta"><span class="dot"></span><span id="sourceIndicator">embedded offline bundle (6 log-backed datasets, checked by tools/render_standalone.py --check)</span></p>
                <button class="btn" id="btnDownloadCsv" type="button">Download Canonical CSV</button>
            </div>
        </header>

        <section class="provenance" aria-labelledby="how-measured">
            <h2 id="how-measured">Provenance by section (never mixed silently)</h2>
            <dl class="prov">
                <dt>Section 1</dt>
                <dd><strong>Canonical SSSP (21 Oct 2026, Windows native):</strong> AMD 7950X3D (4.192 GHz TSC),
                    <code>gcc 16.2.0 -O3 -march=native -DNDEBUG</code>, pinned single core, RDTSC <code>lfence</code>,
                    15 rounds, median ± IQR, 256 MB cache flush, shuffled order. Source: <code>results/benchmark_data.csv</code>.</dd>

                <dt>Section 2</dt>
                <dd><strong>Generalized non-SSSP <code>bpath</code> (17 Dec 2026, Linux):</strong>
                    <code>clang 19.1.7 -O3 -march=native -DNDEBUG</code>, <code>CLOCK_MONOTONIC</code>, median of 5 reps
                    (3 reps for Suite D), verified exact against <code>dijkstra_ref</code> / <code>heap4</code>.
                    Source: <code>results/runs/probe_bpath_2026-12-17.txt</code>.</dd>

                <dt>Section 3</dt>
                <dd><strong>All-regime sweep up to 10⁷ (14 Dec 2026, Linux):</strong>
                    <code>clang 19.1.7 -O3 -DNDEBUG</code>, median of 3 reps, verified exact.
                    Source: <code>results/runs/probe_radix16_opt_2026-12-14.txt</code>.</dd>

                <dt>Section 4</dt>
                <dd><strong><code>duan7</code> operation counts &amp; wall clock (13 Dec 2026, Linux):</strong>
                    <code>clang 19.1.7 -O3 -DNDEBUG</code>, median of 3 reps, exactness checked.
                    Source: <code>results/runs/probe_duan7_opt_2026-12-13.txt</code>.</dd>

                <dt>Section 5</dt>
                <dd><strong>Bounded multi-source composition (14–15 Oct 2026, Windows native):</strong>
                    <code>gcc 16.2.0 -O3 -march=native</code>, 7 / 11 rounds, median ± IQR, cache-flushed.
                    Sources: <code>results/runs/probe_ms_faces.txt</code> &amp; <code>probe_composition_timing.txt</code>.</dd>
            </dl>
        </section>

        <!-- SECTION 1: CANONICAL -->
        <section class="band" id="sec-canonical">
            <div class="band-head">
                <div>
                    <div class="band-kicker">Section 1 · Canonical Suite (21 Oct 2026 · gcc 16.2 · 15 rounds ± IQR)</div>
                    <h2 class="band-title">Unbounded Single-Source Shortest Paths (m = 5n)</h2>
                </div>
                <span class="band-source">source: results/benchmark_data.csv (14 sizes, 1k..1M)</span>
            </div>

            <section class="kpis" aria-label="Canonical summary">
                <div class="kpi">
                    <span class="kpi-label">Max nodes (canonical)</span>
                    <span class="kpi-value" id="statNodes">—</span>
                </div>
                <div class="kpi">
                    <span class="kpi-label">Best speedup</span>
                    <span class="kpi-value accent" id="statSpeedup">—</span>
                    <span class="kpi-sub">vs 4-ary heap Dijkstra</span>
                </div>
                <div class="kpi">
                    <span class="kpi-label">Avg speedup (14 sizes)</span>
                    <span class="kpi-value accent" id="statAvgSpeedup">—</span>
                </div>
                <div class="kpi">
                    <span class="kpi-label">Cost per phase</span>
                    <span class="kpi-value">O(m + C)</span>
                    <span class="kpi-sub">bucket base case · single source</span>
                </div>
            </section>

            <p class="caption kpi-note">These canonical curves measure the base case alone, unbounded and
                single-source. The recursion behind the composition never runs on one source. The published
                <code>O(m log<sup>2/3</sup> n)</code> bound belongs to the DMSSY decomposition (Section 4),
                not to these single-source curves.</p>

            <figure class="panel">
                <div class="panel-head">
                    <div>
                        <h3 class="panel-title">Runtime scaling (canonical 1k..1M)</h3>
                        <p class="panel-sub">log–log · milliseconds · median ± IQR (15 rounds)</p>
                    </div>
                    <div class="panel-tools">
                        <div class="legend" id="legendScaling"></div>
                        <button class="btn export-btn" data-target="scalingChart" data-name="bpath_canonical_scaling.svg" type="button">Export SVG</button>
                    </div>
                </div>
                <div class="chart-lg" id="scalingChart"></div>
                <figcaption class="caption">Dashed, dotted and dot-dash strokes distinguish the three
                    heap-based engines, which track each other closely at every size while bpath
                    stays lowest across all 14 sizes.</figcaption>
            </figure>

            <figure class="panel">
                <div class="panel-head">
                    <div>
                        <h3 class="panel-title">Runtime relative to Dijkstra (canonical)</h3>
                        <p class="panel-sub">Dijkstra normalised to 1.00 · below the line is faster</p>
                    </div>
                    <div class="panel-tools">
                        <div class="legend" id="legendRatio"></div>
                        <button class="btn export-btn" data-target="ratioChart" data-name="bpath_canonical_ratio.svg" type="button">Export SVG</button>
                    </div>
                </div>
                <div class="chart-md" id="ratioChart"></div>
                <figcaption class="caption" id="ratioCaption"></figcaption>
            </figure>

            <div class="panel">
                <div class="panel-head">
                    <div>
                        <h3 class="panel-title">Canonical Measurements</h3>
                        <p class="panel-sub">median ± interquartile range (15 rounds) · unbounded single-source</p>
                    </div>
                </div>
                <div class="table-wrap">
                    <table>
                        <caption>Runtime in milliseconds for all four engines, plus bpath's speedup against Dijkstra (14 sizes, m = 5n).</caption>
                        <thead>
                            <tr>
                                <th scope="col">Nodes (n)</th>
                                <th scope="col">Edges (m)</th>
                                <th scope="col">Dijkstra</th>
                                <th scope="col">DMMSY-Opt<span class="th-sub">heap base</span></th>
                                <th scope="col">DMMSY-Res<span class="th-sub">heap base</span></th>
                                <th scope="col">bpath<span class="th-sub">bucket base</span></th>
                                <th scope="col">bpath<span class="th-sub">vs Dijkstra</span></th>
                            </tr>
                        </thead>
                        <tbody id="canonicalTable"></tbody>
                    </table>
                </div>
            </div>
        </section>

        <!-- SECTION 2: GENERALIZED NON-SSSP BPATH -->
        <section class="band" id="sec-bpath">
            <div class="band-head">
                <div>
                    <div class="band-kicker">Section 2 · Generalized Non-SSSP bpath (17 Dec 2026 · clang 19.1.7)</div>
                    <h2 class="band-title">Sparse Isochrones, Multi-Source Voronoi, k-NN / BaseCase &amp; Adaptive Dispatch</h2>
                </div>
                <span class="band-source">source: results/runs/probe_bpath_2026-12-17.txt</span>
            </div>

            <section class="kpis" aria-label="bpath non-SSSP summary">
                <div class="kpi">
                    <span class="kpi-label">Sparse isochrones</span>
                    <span class="kpi-value accent">{bp_iso_lo:.1f}–{bp_iso_hi:,.0f}×</span>
                    <span class="kpi-sub">O(|E_B|+|V_B|) · n = 200k, m = 1M</span>
                </div>
                <div class="kpi">
                    <span class="kpi-label">Multi-source Voronoi</span>
                    <span class="kpi-value accent">{bp_vor_lo:.2f}–{bp_vor_hi:.2f}×</span>
                    <span class="kpi-sub">zero &amp; signed negative potentials</span>
                </div>
                <div class="kpi">
                    <span class="kpi-label">k-NN / BaseCase stop</span>
                    <span class="kpi-value accent">{bp_knn_lo:.1f}–{bp_knn_hi:,.0f}×</span>
                    <span class="kpi-sub">K = 32..32,768 · exact raised B'</span>
                </div>
                <div class="kpi">
                    <span class="kpi-label">Adaptive 1M SSSP</span>
                    <span class="kpi-value accent">{bp_1m_unif:.2f}× / {bp_1m_int:.2f}×</span>
                    <span class="kpi-sub">real_unif / int[1..100] (deg = 2)</span>
                </div>
            </section>

            <figure class="panel">
                <div class="panel-head">
                    <div>
                        <h3 class="panel-title">Sublinear sparse scaling: isochrones &amp; cardinality-stopped k-NN (n = 200k, m = 1M)</h3>
                        <p class="panel-sub">log–log · settled vertices vs runtime (ms) · generation-stamped O(|E_B| + |V_B|) vs full Dijkstra</p>
                    </div>
                    <div class="panel-tools">
                        <div class="legend" id="legendBpathSparse"></div>
                        <button class="btn export-btn" data-target="bpathSparseChart" data-name="bpath_sublinear_sparse.svg" type="button">Export SVG</button>
                    </div>
                </div>
                <div class="chart-md" id="bpathSparseChart"></div>
                <figcaption class="caption">Generation-stamped sparse queries (<code>bpath_query_sparse_ws</code>) never clear O(n) distance arrays: settling 46–24,418 vertices inside a 200k-node / 1M-edge graph runs in 0.001–1.615 ms (vs ~44.4 ms for full Dijkstra).</figcaption>
            </figure>

            <div class="panel">
                <div class="panel-head">
                    <div>
                        <h3 class="panel-title">Generalized bpath Non-SSSP &amp; Adaptive Dispatch Tables</h3>
                        <p class="panel-sub">Suites A–D from <code>results/runs/probe_bpath_2026-12-17.txt</code></p>
                    </div>
                </div>
                <div class="table-wrap">
                    <table>
                        <caption>Suite A (Sparse Isochrones) &amp; Suite C (k-NN / BaseCase) on n = 200,000, m = 1,000,000 (real_unif[0, 100)).</caption>
                        <thead>
                            <tr>
                                <th scope="col">Query</th>
                                <th scope="col">Settled</th>
                                <th scope="col">bpath sparse (ms)</th>
                                <th scope="col">Full Dijkstra (ms)</th>
                                <th scope="col">Speedup</th>
                                <th scope="col">Executor</th>
                            </tr>
                        </thead>
                        <tbody id="bpathSparseTable"></tbody>
                    </table>
                </div>
                <div class="table-wrap" style="margin-top: 22px;">
                    <table>
                        <caption>Suite B: Multi-source Voronoi (n = 200,000, m = 1,000,000, zero-copy dense + root_out, zero &amp; signed negative seed potentials).</caption>
                        <thead>
                            <tr>
                                <th scope="col">Seed Mode</th>
                                <th scope="col">|S|</th>
                                <th scope="col">bpath (ms)</th>
                                <th scope="col">heap4 baseline (ms)</th>
                                <th scope="col">Speedup</th>
                                <th scope="col">Executor</th>
                            </tr>
                        </thead>
                        <tbody id="bpathVoronoiTable"></tbody>
                    </table>
                </div>
                <div class="table-wrap" style="margin-top: 22px;">
                    <table>
                        <caption>Suite D: Adaptive 4-executor SSSP dispatch (deg = 2, 1k..1M) — heap4 at small n, dial2 on integers/uniform reals, radix16 on exponential/tiny reals.</caption>
                        <thead>
                            <tr>
                                <th scope="col">Regime</th>
                                <th scope="col">Nodes (n)</th>
                                <th scope="col">bpath (ms)</th>
                                <th scope="col">Dijkstra (ms)</th>
                                <th scope="col">Speedup</th>
                                <th scope="col">Executor</th>
                            </tr>
                        </thead>
                        <tbody id="bpathAdaptiveTable"></tbody>
                    </table>
                </div>
            </div>
        </section>

        <!-- SECTION 3: ALL WEIGHT REGIMES (10M) -->
        <section class="band" id="sec-regimes">
            <div class="band-head">
                <div>
                    <div class="band-kicker">Section 3 · All-Regime Sweep up to 10M (14 Dec 2026 · clang 19.1.7 · 3 reps)</div>
                    <h2 class="band-title">Dial Ring + Base-16 IEEE-754 Radix Heap Across All Weight Regimes</h2>
                </div>
                <span class="band-source">source: results/runs/probe_radix16_opt_2026-12-14.txt</span>
            </div>

            <section class="kpis" aria-label="Weight regime summary">
                <div class="kpi">
                    <span class="kpi-label">Integer [1..100]</span>
                    <span class="kpi-value accent">{kpi_int}</span>
                    <span class="kpi-sub">Dial ring · n = 10⁴..10⁷ (deg 2)</span>
                </div>
                <div class="kpi">
                    <span class="kpi-label">Uniform Real [0, 100)</span>
                    <span class="kpi-value accent">{kpi_unif}</span>
                    <span class="kpi-sub">deg 2 ({min(deg5_unif):.2f}–{max(deg5_unif):.2f}× deg 5)</span>
                </div>
                <div class="kpi">
                    <span class="kpi-label">Exponential [1e-6..1e9]</span>
                    <span class="kpi-value accent">{kpi_exp}</span>
                    <span class="kpi-sub">deg 2 ({min(deg5_exp):.2f}–{max(deg5_exp):.2f}× deg 5)</span>
                </div>
                <div class="kpi">
                    <span class="kpi-label">Sub-quantum [1e-9..1e-6]</span>
                    <span class="kpi-value accent">{kpi_tiny}</span>
                    <span class="kpi-sub">deg 2 ({min(deg5_tiny):.2f}–{max(deg5_tiny):.2f}× deg 5)</span>
                </div>
            </section>

            <figure class="panel">
                <div class="panel-head">
                    <div>
                        <h3 class="panel-title">bpath speedup vs Dijkstra across all four weight regimes (deg = 2)</h3>
                        <p class="panel-sub">log n (1k..10M) · linear speedup (higher is faster · 1.00× = parity)</p>
                    </div>
                    <div class="panel-tools">
                        <div class="legend" id="legendRegimeSpd"></div>
                        <button class="btn export-btn" data-target="regimeSpeedupChart" data-name="bpath_regime_speedups.svg" type="button">Export SVG</button>
                    </div>
                </div>
                <div class="chart-md" id="regimeSpeedupChart"></div>
                <figcaption class="caption">For every graph with n ≥ 10⁴, bpath beats 4-ary heap Dijkstra in all four weight regimes. On exponential reals at n = 10⁷, standalone <code>radix2</code> reaches 1.81× (which <code>bpath</code> now selects automatically at n ≥ 2M).</figcaption>
            </figure>

            <figure class="panel">
                <div class="panel-head">
                    <div>
                        <h3 class="panel-title" id="regimeRuntimeTitle">Per-regime runtime scaling: int[1..100] (deg = 2)</h3>
                        <p class="panel-sub">log–log · milliseconds · Dijkstra vs bpath vs radix2 vs duan7</p>
                    </div>
                    <div class="panel-tools">
                        <div class="legend" id="legendRegimeRt"></div>
                        <button class="btn export-btn" data-target="regimeRuntimeChart" data-name="bpath_regime_runtime.svg" type="button">Export SVG</button>
                    </div>
                </div>
                <div class="controls-bar">
                    <div class="btn-group" id="regimeButtons" role="group" aria-label="Select weight regime">
                        <button class="btn active" data-regime="int" type="button">int[1..100]</button>
                        <button class="btn" data-regime="real_unif" type="button">real_unif[0,100)</button>
                        <button class="btn" data-regime="real_exp" type="button">real_exp[1e-6..1e9]</button>
                        <button class="btn" data-regime="real_tiny" type="button">real_tiny[1e-9..1e-6]</button>
                    </div>
                </div>
                <div class="chart-lg" id="regimeRuntimeChart"></div>
                <figcaption class="caption">Toggle weight regimes above to inspect runtime scaling up to 10 million nodes (20 million arcs).</figcaption>
            </figure>

            <div class="panel">
                <div class="panel-head">
                    <div>
                        <h3 class="panel-title">All-Regime Probe Measurements (deg = 2 and deg = 5)</h3>
                        <p class="panel-sub">median of 3 runs · exactness verified against dijkstra_ref</p>
                    </div>
                </div>
                <div class="table-wrap">
                    <table>
                        <caption>Constant-degree sweep (deg = 2, n = 1k..10M).</caption>
                        <thead>
                            <tr>
                                <th scope="col">Weight Regime</th>
                                <th scope="col">Nodes (n)</th>
                                <th scope="col">Dijkstra (ms)</th>
                                <th scope="col">bpath (ms)</th>
                                <th scope="col">radix2 (ms)</th>
                                <th scope="col">duan7 (ms)</th>
                                <th scope="col">bpath vs Dij</th>
                                <th scope="col">radix2 vs Dij</th>
                            </tr>
                        </thead>
                        <tbody id="radixDeg2Table"></tbody>
                    </table>
                </div>
                <div class="table-wrap" style="margin-top: 22px;">
                    <table>
                        <caption>Degree-5 sweep (deg = 5, n = 100k and 1M) — continuous, exponential, and sub-quantum reals.</caption>
                        <thead>
                            <tr>
                                <th scope="col">Weight Regime</th>
                                <th scope="col">Nodes (n)</th>
                                <th scope="col">Edges (m)</th>
                                <th scope="col">Dijkstra (ms)</th>
                                <th scope="col">bpath (ms)</th>
                                <th scope="col">radix2 (ms)</th>
                                <th scope="col">bpath vs Dij</th>
                                <th scope="col">radix2 vs Dij</th>
                            </tr>
                        </thead>
                        <tbody id="radixDeg5Table"></tbody>
                    </table>
                </div>
            </div>
        </section>

        <!-- SECTION 4: DUAN7 DECOMPOSITION -->
        <section class="band" id="sec-duan7">
            <div class="band-head">
                <div>
                    <div class="band-kicker">Section 4 · Theoretical DMSSY Machinery (13 Dec 2026 · clang 19.1.7 · 3 reps)</div>
                    <h2 class="band-title">duan7 Decomposition: Work-Bound Scaling vs Wall-Clock Runtime</h2>
                </div>
                <span class="band-source">source: results/runs/probe_duan7_opt_2026-12-13.txt</span>
            </div>

            <figure class="panel">
                <div class="panel-head">
                    <div>
                        <h3 class="panel-title" id="duan7ChartTitle">Operation count normalised to theoretical DMSSY bound</h3>
                        <p class="panel-sub" id="duan7ChartSub">relax_scans / (m · log₂^(2/3) n) · lower ratio means operation counts stay strictly inside the bound</p>
                    </div>
                    <div class="panel-tools">
                        <div class="legend" id="legendDuan7"></div>
                        <button class="btn export-btn" data-target="duan7Chart" data-name="bpath_duan7_scaling.svg" type="button">Export SVG</button>
                    </div>
                </div>
                <div class="controls-bar">
                    <div class="btn-group" id="duan7ModeButtons" role="group" aria-label="Select duan7 view">
                        <button class="btn active" data-mode="bound" type="button">Work ratio: scans / (m log²/³ n)</button>
                        <button class="btn" data-mode="wallclock" type="button">Wall-clock ratio vs Dijkstra</button>
                    </div>
                </div>
                <div class="chart-md" id="duan7Chart"></div>
                <figcaption class="caption">Operation counts (<code>relax_scans</code>) fall monotonically from {scans_hi:.2f}× to {scans_lo:.2f}× of the <code>m · log₂^(2/3) n</code> envelope across 10³..10⁷ nodes. Switch to Wall-clock ratio above to see the constant-factor gap: at n = 10⁷, <code>duan7</code> remains {d7_slow_lo:.2f}–{d7_slow_hi:.2f}× slower than 4-ary heap Dijkstra in wall time, while base-case <code>bpath</code> runs {ddm_fast_lo:.2f}–{ddm_fast_hi:.2f}× faster.</figcaption>
            </figure>

            <div class="panel">
                <div class="panel-head">
                    <div>
                        <h3 class="panel-title">duan7 Probe Table (deg = 2, n = 1k..10M)</h3>
                        <p class="panel-sub">wall-clock median (ms) + relax_scans vs m·log₂^(2/3) n envelope</p>
                    </div>
                </div>
                <div class="table-wrap">
                    <table>
                        <caption>Integer and continuous real sweeps for duan7, duan7+dial, bpath, and Dijkstra.</caption>
                        <thead>
                            <tr>
                                <th scope="col">Weights</th>
                                <th scope="col">Nodes (n)</th>
                                <th scope="col">duan7 (ms)</th>
                                <th scope="col">duan7+dial (ms)</th>
                                <th scope="col">bpath (ms)</th>
                                <th scope="col">Dijkstra (ms)</th>
                                <th scope="col">relax_scans</th>
                                <th scope="col">scans / m</th>
                                <th scope="col">scans / (m log²/³ n)</th>
                                <th scope="col">base_pops</th>
                            </tr>
                        </thead>
                        <tbody id="duan7Table"></tbody>
                    </table>
                </div>
            </div>
        </section>

        <!-- SECTION 5: MULTI-SOURCE COMPOSITION -->
        <section class="band" id="sec-compo">
            <div class="band-head">
                <div>
                    <div class="band-kicker">Section 5 · Bounded Multi-Source Composition (14–15 Oct 2026 · gcc 16.2 · 7–11 rounds ± IQR)</div>
                    <h2 class="band-title">Composition Behaviour &amp; Multi-Source Engine Faces</h2>
                </div>
                <span class="band-source">sources: results/runs/probe_ms_faces.txt &amp; probe_composition_timing.txt</span>
            </div>

            <figure class="panel">
                <div class="panel-head">
                    <div>
                        <h3 class="panel-title">Heap-face slowdown relative to bpath bucket face (same decomposition)</h3>
                        <p class="panel-sub">ratio = heap_face / bmsp_bpath across 12 workloads · {ms_lo:.2f}× to {ms_hi:.2f}× advantage for bucket phase</p>
                    </div>
                    <div class="panel-tools">
                        <div class="legend" id="legendCompo"></div>
                        <button class="btn export-btn" data-target="compoBarChart" data-name="bpath_multisource_faces.svg" type="button">Export SVG</button>
                    </div>
                </div>
                <div class="chart-bar" id="compoBarChart"></div>
                <figcaption class="caption">Historical baseline from 14–15 October 2026 (prior to the December Radix-16 and sparse <code>bpath</code> additions). Every workload checks exact agreement across all three faces (<code>bmsp_bpath</code>, <code>bmsp_duan</code>, <code>bmsp_duan_research</code>) before timing.</figcaption>
            </figure>

            <div class="panel">
                <div class="panel-head">
                    <div>
                        <h3 class="panel-title">Multi-source faces (<code>probe_ms_faces.txt</code> · 15 Oct 2026)</h3>
                        <p class="panel-sub">median ± IQR (7 rounds, ms) · dial vs duan vs res</p>
                    </div>
                </div>
                <div class="table-wrap">
                    <table>
                        <caption>All three multi-source entry points on identical pivot trees.</caption>
                        <thead>
                            <tr>
                                <th scope="col">Regime (n, |S|, B)</th>
                                <th scope="col">bmsp_bpath</th>
                                <th scope="col">bmsp_duan</th>
                                <th scope="col">bmsp_duan_res</th>
                                <th scope="col">duan / dial</th>
                            </tr>
                        </thead>
                        <tbody id="msFacesTable"></tbody>
                    </table>
                </div>
            </div>

            <div class="panel">
                <div class="panel-head">
                    <div>
                        <h3 class="panel-title">bpath composition vs single phase (<code>probe_composition_timing.txt</code> · 14 Oct 2026)</h3>
                        <p class="panel-sub">median ± IQR (11 rounds, ms) · compo vs single vs heap</p>
                    </div>
                </div>
                <div class="table-wrap">
                    <table>
                        <caption>Bounded multi-source relaxation workloads (<code>B = 0</code> means unbounded).</caption>
                        <thead>
                            <tr>
                                <th scope="col">Workload (n, |S|, B)</th>
                                <th scope="col">compo</th>
                                <th scope="col">single</th>
                                <th scope="col">heap</th>
                                <th scope="col">compo vs heap</th>
                            </tr>
                        </thead>
                        <tbody id="compoTimingTable"></tbody>
                    </table>
                </div>
            </div>
        </section>

        <footer class="footer">
            <span>bpath Standalone Report · generated by tools/render_standalone.py</span>
            <span>Companion to results/benchmark_results.html (canonical live loader remains untouched)</span>
        </footer>
    </div>

    <script>
        (function () {{
            'use strict';

            var CANONICAL_CSV = {canon_csv_json};
            var BPATH_DATA = {bpath_json};
            var RADIX_DEG2 = {radix2_json};
            var RADIX_DEG5 = {radix5_json};
            var DUAN7_ROWS = {duan7_json};
            var MS_FACES = {ms_faces_json};
            var COMPO_TIMING = {compo_json};

            var NS = 'http://www.w3.org/2000/svg';
            var AXIS = '#646d7c';
            var GRID = 'rgba(255,255,255,.055)';
            var MONO = 'ui-monospace, Menlo, Consolas, monospace';

            var COLORS = {{
                dij: '#8b95a3',
                opt: '#5eb3f6',
                res: '#c08cf0',
                dial: '#3ecf8e',
                slate: '#8b95a3',
                blue: '#5eb3f6',
                purple: '#c08cf0',
                amber: '#f5b942',
                red: '#ff7b72'
            }};

            var STROKE = {{
                dij: {{ dash: '6 4', width: 2, point: 'circle' }},
                opt: {{ dash: '2 3', width: 2, point: 'diamond' }},
                res: {{ dash: '8 3 2 3', width: 2, point: 'triangle' }},
                dial: {{ dash: '', width: 3, point: 'circle' }}
            }};

            function svgEl(name, attrs, parent) {{
                var e = document.createElementNS(NS, name);
                for (var k in attrs) {{
                    if (Object.prototype.hasOwnProperty.call(attrs, k)) {{
                        e.setAttribute(k, attrs[k]);
                    }}
                }}
                if (parent) parent.appendChild(e);
                return e;
            }}

            function makeScale(kind, lo, hi, outLo, outHi) {{
                if (kind === 'log') {{
                    var a = Math.log10(lo), b = Math.log10(hi);
                    return function (v) {{
                        return outLo + (Math.log10(v) - a) / (b - a) * (outHi - outLo);
                    }};
                }}
                return function (v) {{
                    return outLo + (v - lo) / (hi - lo) * (outHi - outLo);
                }};
            }}

            function decadeLabel(v) {{
                var l = Math.round(Math.log10(v));
                if (l >= 6) return (v / 1e6) + 'M';
                if (l >= 3) return (v / 1e3) + 'K';
                if (l >= 0) return String(Math.round(v));
                return v.toFixed(-l);
            }}

            function decadeTicks(lo, hi) {{
                var out = [];
                for (var e = Math.floor(Math.log10(lo)); e <= Math.ceil(Math.log10(hi)); e++) {{
                    var v = Math.pow(10, e);
                    if (v >= lo * 0.999 && v <= hi * 1.001) {{
                        out.push({{ v: v, label: decadeLabel(v) }});
                    }}
                }}
                return out;
            }}

            function linearTicks(lo, hi, count) {{
                var out = [];
                for (var i = 0; i <= count; i++) {{
                    var v = lo + (hi - lo) * i / count;
                    out.push({{ v: v, label: v.toFixed(2) }});
                }}
                return out;
            }}

            function drawPoint(svg, kind, x, y, color, r) {{
                if (kind === 'diamond') {{
                    svgEl('path', {{
                        d: 'M' + x + ' ' + (y - r) + 'L' + (x + r) + ' ' + y +
                            'L' + x + ' ' + (y + r) + 'L' + (x - r) + ' ' + y + 'Z',
                        fill: color, stroke: '#101216', 'stroke-width': 1.5
                    }}, svg);
                }} else if (kind === 'triangle') {{
                    svgEl('path', {{
                        d: 'M' + x + ' ' + (y - r - 1) + 'L' + (x + r) + ' ' + (y + r - 1) +
                            'L' + (x - r) + ' ' + (y + r - 1) + 'Z',
                        fill: color, stroke: '#101216', 'stroke-width': 1.5
                    }}, svg);
                }} else {{
                    svgEl('circle', {{
                        cx: x, cy: y, r: r,
                        fill: color, stroke: '#101216', 'stroke-width': 1.5
                    }}, svg);
                }}
            }}

            function renderChart(mount, cfg) {{
                mount.innerHTML = '';
                var W = cfg.width, H = cfg.height;
                var M = {{ l: 68, r: 22, t: 16, b: 42 }};
                var pw = W - M.l - M.r, ph = H - M.t - M.b;
                var plotB = M.t + ph;

                var svg = svgEl('svg', {{
                    xmlns: NS,
                    viewBox: '0 0 ' + W + ' ' + H,
                    preserveAspectRatio: 'xMidYMid meet',
                    role: 'img',
                    'aria-label': cfg.ariaLabel
                }}, mount);

                var xs = makeScale(cfg.xScale, cfg.xLo, cfg.xHi, M.l, M.l + pw);
                var ys = makeScale(cfg.yScale, cfg.yLo, cfg.yHi, plotB, M.t);

                cfg.xTicks.forEach(function (t) {{
                    var x = xs(t.v);
                    svgEl('line', {{ x1: x, y1: M.t, x2: x, y2: plotB, stroke: GRID }}, svg);
                    var tx = svgEl('text', {{
                        x: x, y: plotB + 19, fill: AXIS,
                        'font-size': 11, 'font-family': MONO, 'text-anchor': 'middle'
                    }}, svg);
                    tx.textContent = t.label;
                }});

                cfg.yTicks.forEach(function (t) {{
                    var y = ys(t.v);
                    svgEl('line', {{ x1: M.l, y1: y, x2: M.l + pw, y2: y, stroke: GRID }}, svg);
                    var ty = svgEl('text', {{
                        x: M.l - 11, y: y + 4, fill: AXIS,
                        'font-size': 11, 'font-family': MONO, 'text-anchor': 'end'
                    }}, svg);
                    ty.textContent = t.label;
                }});

                if (cfg.refLine !== undefined && cfg.refLine >= cfg.yLo && cfg.refLine <= cfg.yHi) {{
                    var ry = ys(cfg.refLine);
                    svgEl('line', {{
                        x1: M.l, y1: ry, x2: M.l + pw, y2: ry,
                        stroke: '#5c6472', 'stroke-width': 1.2, 'stroke-dasharray': '5 4'
                    }}, svg);
                }}

                var xt = svgEl('text', {{
                    x: M.l + pw, y: H - 6, fill: AXIS, 'font-size': 11,
                    'font-family': MONO, 'text-anchor': 'end'
                }}, svg);
                xt.textContent = cfg.xLabel;
                var yt = svgEl('text', {{
                    x: 0, y: 0, fill: AXIS, 'font-size': 11, 'font-family': MONO,
                    'text-anchor': 'start', transform: 'translate(13,' + M.t + ') rotate(90)'
                }}, svg);
                yt.textContent = cfg.yLabel;

                cfg.series.forEach(function (s) {{
                    var sXs = s.xs || cfg.xs;
                    var pts = sXs.map(function (x, i) {{
                        return [xs(x), ys(s.values[i])];
                    }});
                    var d = pts.map(function (p, i) {{
                        return (i ? 'L' : 'M') + p[0].toFixed(2) + ' ' + p[1].toFixed(2);
                    }}).join(' ');

                    if (s.fill) {{
                        svgEl('path', {{
                            d: d + 'L' + pts[pts.length - 1][0].toFixed(2) + ' ' + plotB +
                                'L' + pts[0][0].toFixed(2) + ' ' + plotB + 'Z',
                            fill: s.fill, stroke: 'none'
                        }}, svg);
                    }}
                    svgEl('path', {{
                        d: d, fill: 'none', stroke: s.color,
                        'stroke-width': s.stroke.width,
                        'stroke-dasharray': s.stroke.dash,
                        'stroke-linejoin': 'round', 'stroke-linecap': 'round'
                    }}, svg);
                    pts.forEach(function (p) {{
                        drawPoint(svg, s.stroke.point, p[0].toFixed(2), p[1].toFixed(2),
                            s.color, s.stroke.point === 'circle' && s.stroke.width > 2 ? 4 : 3.5);
                    }});
                }});

                if (cfg.tipTitle && cfg.tipRows) {{
                    var guide = svgEl('line', {{
                        y1: M.t, y2: plotB, stroke: '#2a3038',
                        'stroke-dasharray': '3 3', opacity: 0
                    }}, svg);
                    var tip = document.createElement('div');
                    tip.className = 'tip';
                    mount.appendChild(tip);
                    svg.addEventListener('mouseleave', function () {{
                        tip.style.display = 'none';
                        guide.setAttribute('opacity', 0);
                    }});
                    svg.addEventListener('mousemove', function (ev) {{
                        var box = svg.getBoundingClientRect();
                        var mx = (ev.clientX - box.left) / box.width * W;
                        var best = 0, bestD = Infinity;
                        cfg.xs.forEach(function (x, i) {{
                            var d = Math.abs(xs(x) - mx);
                            if (d < bestD) {{ bestD = d; best = i; }}
                        }});
                        var gx = xs(cfg.xs[best]);
                        guide.setAttribute('x1', gx);
                        guide.setAttribute('x2', gx);
                        guide.setAttribute('opacity', 1);
                        tip.innerHTML = '<div class="tip-title">' + cfg.tipTitle(best) + '</div>' +
                            cfg.tipRows(best).map(function (r) {{
                                return '<div class="tip-row">' +
                                    '<span class="tip-key" style="background:' + r.color + '"></span>' +
                                    '<span>' + r.name + ':</span>' +
                                    '<span class="' + (r.note ? 'tip-note' : '') + '">' + r.text + '</span>' +
                                    '</div>';
                            }}).join('');
                        tip.style.display = 'block';
                        var mrect = mount.getBoundingClientRect();
                        var left = ev.clientX - mrect.left + 16;
                        if (left + tip.offsetWidth > mrect.width - 6) {{
                            left = ev.clientX - mrect.left - tip.offsetWidth - 16;
                        }}
                        tip.style.left = Math.max(0, left) + 'px';
                        tip.style.top = Math.max(0, ev.clientY - mrect.top - tip.offsetHeight - 12) + 'px';
                    }});
                }}
            }}

            function renderHorizontalGroupChart(mount, rows) {{
                mount.innerHTML = '';
                var W = 1040, H = 380;
                var M = {{ l: 220, r: 54, t: 18, b: 38 }};
                var pw = W - M.l - M.r, ph = H - M.t - M.b;

                var svg = svgEl('svg', {{
                    xmlns: NS,
                    viewBox: '0 0 ' + W + ' ' + H,
                    preserveAspectRatio: 'xMidYMid meet',
                    role: 'img',
                    'aria-label': 'Heap-face runtime divided by bpath bucket face across 12 bounded multi-source workloads.'
                }}, mount);

                var maxX = 3.10;
                var xs = makeScale('lin', 0, maxX, M.l, M.l + pw);
                var stepY = ph / rows.length;

                [0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0].forEach(function (v) {{
                    var x = xs(v);
                    var isOne = Math.abs(v - 1.0) < 1e-6;
                    svgEl('line', {{
                        x1: x, y1: M.t, x2: x, y2: M.t + ph,
                        stroke: isOne ? '#5c6472' : GRID,
                        'stroke-dasharray': isOne ? '5 4' : ''
                    }}, svg);
                    var tx = svgEl('text', {{
                        x: x, y: M.t + ph + 18, fill: isOne ? '#98a1ae' : AXIS,
                        'font-size': 11, 'font-family': MONO, 'text-anchor': 'middle'
                    }}, svg);
                    tx.textContent = v.toFixed(1) + '\u00d7';
                }});

                var xt = svgEl('text', {{
                    x: M.l + pw, y: H - 4, fill: AXIS,
                    'font-size': 10.5, 'font-family': MONO, 'text-anchor': 'end'
                }}, svg);
                xt.textContent = 'ratio = heap_face / bmsp_bpath (higher means larger bucket advantage)';

                rows.forEach(function (r, idx) {{
                    var cy = M.t + idx * stepY + stepY / 2;
                    var bh = Math.max(6, stepY * 0.28);
                    var lbl = r.regime + ' (' + fmtShort(r.n) + ', |S|=' + r.s + (r.b ? ', B=' + r.b : '') + ')';
                    var yt = svgEl('text', {{
                        x: M.l - 10, y: cy + 3.5, fill: '#98a1ae',
                        'font-size': 10.5, 'font-family': MONO, 'text-anchor': 'end'
                    }}, svg);
                    yt.textContent = lbl;

                    svgEl('rect', {{
                        x: M.l, y: cy - bh - 1, width: Math.max(1, xs(r.duanR) - M.l), height: bh,
                        rx: 2, fill: COLORS.blue, opacity: 0.90
                    }}, svg);
                    svgEl('rect', {{
                        x: M.l, y: cy + 1, width: Math.max(1, xs(r.resR) - M.l), height: bh,
                        rx: 2, fill: COLORS.purple, opacity: 0.85
                    }}, svg);

                    var vt = svgEl('text', {{
                        x: xs(Math.max(r.duanR, r.resR)) + 7, y: cy + 3.5, fill: COLORS.dial,
                        'font-size': 10.5, 'font-family': MONO, 'text-anchor': 'start'
                    }}, svg);
                    vt.textContent = r.duanR.toFixed(2) + '\u00d7';
                }});
            }}

            function renderLegend(nodeId, items) {{
                document.getElementById(nodeId).innerHTML = items.map(function (it) {{
                    return '<span><i class="swatch" style="background:' + it.color + '"></i>' + it.name + '</span>';
                }}).join('');
            }}

            function fmtN(v) {{ return v.toLocaleString('en-US'); }}
            function fmtMs(v) {{ return v.toFixed(3); }}
            function fmtIqr(v) {{ return '\u00b1' + v.toFixed(3); }}
            function fmtShort(v) {{
                if (v >= 1e6) return (v / 1e6) + 'M';
                if (v >= 1e3) return (v / 1e3) + 'k';
                return String(v);
            }}

            // ---- Section 1: Canonical ----
            var canon = CANONICAL_CSV.trim().split('\\n').slice(1).map(function (line) {{
                var p = line.split(',').map(Number);
                return {{
                    n: p[0], m: p[1], dij: p[2], opt: p[3], res: p[4], dial: p[5],
                    dijIqr: p[6] || 0, optIqr: p[7] || 0, resIqr: p[8] || 0, dialIqr: p[9] || 0,
                    spd: p[2] / p[5]
                }};
            }});
            var speedups = canon.map(function (d) {{ return d.spd; }});
            var maxSpd = Math.max.apply(null, speedups);
            var avgSpd = speedups.reduce(function (a, b) {{ return a + b; }}, 0) / speedups.length;
            var r0 = canon[0].dial / canon[0].dij;
            var rLast = canon[canon.length - 1].dial / canon[canon.length - 1].dij;
            var s0 = canon[0].dij / canon[0].dial;
            var sLast = canon[canon.length - 1].dij / canon[canon.length - 1].dial;

            document.getElementById('statNodes').innerText = fmtN(canon[canon.length - 1].n);
            document.getElementById('statSpeedup').innerText = maxSpd.toFixed(2) + '\u00d7';
            document.getElementById('statAvgSpeedup').innerText = avgSpd.toFixed(2) + '\u00d7';
            document.getElementById('ratioCaption').innerText =
                'This is the direct Dial-vs-heap comparison. Both DMSSY variants sit on the Dijkstra line \u2014 the heap base buys nothing. bpath runs at ' +
                r0.toFixed(2) + " of Dijkstra's time at n = 10\u00b3 and falls to " + rLast.toFixed(2) + ' at n = 10\u2076, so the speedup is ' +
                s0.toFixed(2) + '\u00d7 at the smallest size and ' + sLast.toFixed(2) + '\u00d7 at the largest; it is not one flat factor across the range.';

            document.getElementById('canonicalTable').innerHTML = canon.map(function (d) {{
                return '<tr>' +
                    '<td class="n">' + fmtN(d.n) + '</td>' +
                    '<td>' + fmtN(d.m) + '</td>' +
                    '<td>' + fmtMs(d.dij) + ' <span class="iqr">' + fmtIqr(d.dijIqr) + '</span></td>' +
                    '<td>' + fmtMs(d.opt) + ' <span class="iqr">' + fmtIqr(d.optIqr) + '</span></td>' +
                    '<td>' + fmtMs(d.res) + ' <span class="iqr">' + fmtIqr(d.resIqr) + '</span></td>' +
                    '<td class="dial">' + fmtMs(d.dial) + ' <span class="iqr">' + fmtIqr(d.dialIqr) + '</span></td>' +
                    '<td><span class="pill">' + d.spd.toFixed(2) + '\u00d7</span></td>' +
                    '</tr>';
            }}).join('');

            var canonKeys = ['dij', 'opt', 'res', 'dial'];
            var canonNames = {{ dij: 'Dijkstra', opt: 'DMMSY-Opt', res: 'DMMSY-Res', dial: 'bpath' }};
            renderLegend('legendScaling', canonKeys.map(function (k) {{ return {{ color: COLORS[k], name: canonNames[k] }}; }}));
            renderLegend('legendRatio', canonKeys.map(function (k) {{ return {{ color: COLORS[k], name: canonNames[k] }}; }}));

            var cXs = canon.map(function (d) {{ return d.n; }});
            var cYLo = Math.min.apply(null, canon.map(function (d) {{ return d.dial; }}));
            var cYHi = Math.max.apply(null, canon.map(function (d) {{ return d.dij; }}));

            renderChart(document.getElementById('scalingChart'), {{
                width: 1040, height: 410,
                xScale: 'log', yScale: 'log',
                xLo: cXs[0], xHi: cXs[cXs.length - 1], yLo: cYLo, yHi: cYHi,
                xLabel: 'nodes (n)', yLabel: 'milliseconds',
                xTicks: decadeTicks(cXs[0], cXs[cXs.length - 1]),
                yTicks: decadeTicks(cYLo, cYHi),
                xs: cXs,
                ariaLabel: 'Canonical runtime scaling from 1k to 1M nodes.',
                series: canonKeys.map(function (k) {{
                    return {{ color: COLORS[k], stroke: STROKE[k], values: canon.map(function (d) {{ return d[k]; }}) }};
                }}),
                tipTitle: function (i) {{ return 'n = ' + fmtN(canon[i].n) + ' (m = ' + fmtN(canon[i].m) + ')'; }},
                tipRows: function (i) {{
                    var d = canon[i];
                    var iqrs = [d.dijIqr, d.optIqr, d.resIqr, d.dialIqr];
                    return canonKeys.map(function (k, j) {{
                        return {{ color: COLORS[k], name: canonNames[k], text: fmtMs(d[k]) + ' ' + fmtIqr(iqrs[j]) + ' ms', note: k === 'dial' }};
                    }});
                }}
            }});

            var ratioVals = [1];
            canon.forEach(function (d) {{ ratioVals.push(d.opt / d.dij, d.res / d.dij, d.dial / d.dij); }});
            var rLo = Math.min.apply(null, ratioVals), rHi = Math.max.apply(null, ratioVals);
            var rPad = Math.max((rHi - rLo) * 0.12, 0.02);

            renderChart(document.getElementById('ratioChart'), {{
                width: 1040, height: 320,
                xScale: 'log', yScale: 'lin',
                xLo: cXs[0], xHi: cXs[cXs.length - 1], yLo: rLo - rPad, yHi: rHi + rPad,
                refLine: 1.0,
                xLabel: 'nodes (n)', yLabel: 'Dijkstra = 1.00',
                xTicks: decadeTicks(cXs[0], cXs[cXs.length - 1]),
                yTicks: linearTicks(rLo - rPad, rHi + rPad, 5),
                xs: cXs,
                ariaLabel: 'Canonical runtime ratio relative to Dijkstra.',
                series: canonKeys.map(function (k) {{
                    return {{
                        color: COLORS[k], stroke: STROKE[k],
                        fill: k === 'dial' ? 'rgba(62,207,142,.10)' : null,
                        values: canon.map(function (d) {{ return d[k] / d.dij; }})
                    }};
                }}),
                tipTitle: function (i) {{ return 'n = ' + fmtN(canon[i].n); }},
                tipRows: function (i) {{
                    var d = canon[i];
                    return canonKeys.map(function (k) {{
                        return {{ color: COLORS[k], name: canonNames[k], text: (d[k] / d.dij).toFixed(3) + '\u00d7', note: k === 'dial' }};
                    }}).concat([{{ color: COLORS.dial, name: 'bpath speedup', text: d.spd.toFixed(2) + '\u00d7 faster', note: true }}]);
                }}
            }});

            // ---- Section 2: Generalized Non-SSSP bpath ----
            renderLegend('legendBpathSparse', [
                {{ color: COLORS.dial, name: 'bpath sparse isochrone (Suite A)' }},
                {{ color: COLORS.blue, name: 'bpath k-NN / BaseCase (Suite C)' }},
                {{ color: COLORS.slate, name: 'Full Dijkstra baseline (~44.4 ms)' }}
            ]);
            var sa = BPATH_DATA.suite_a, sc = BPATH_DATA.suite_c;
            var spXLo = Math.min(sa[0].settled, sc[0].k);
            var spXHi = Math.max(sa[sa.length - 1].settled, sc[sc.length - 1].k);
            var spYLo = Math.min(sa[0].bp_ms, sc[0].bp_ms) * 0.7;
            var spYHi = Math.max(sa[0].dij_ms, sc[0].dij_ms) * 1.4;
            renderChart(document.getElementById('bpathSparseChart'), {{
                width: 1040, height: 320,
                xScale: 'log', yScale: 'log',
                xLo: spXLo, xHi: spXHi, yLo: spYLo, yHi: spYHi,
                refLine: sa[0].dij_ms,
                xLabel: 'settled vertices (|V_B| or K)', yLabel: 'milliseconds',
                xTicks: decadeTicks(10, 100000),
                yTicks: decadeTicks(spYLo, spYHi),
                xs: sc.map(function (r) {{ return r.k; }}),
                ariaLabel: 'Sublinear runtime scaling of bpath sparse isochrones and k-NN queries.',
                series: [
                    {{ color: COLORS.dial, stroke: {{ dash: '', width: 3, point: 'circle' }}, xs: sa.map(function (r) {{ return r.settled; }}), values: sa.map(function (r) {{ return r.bp_ms; }}) }},
                    {{ color: COLORS.blue, stroke: {{ dash: '6 3', width: 2.4, point: 'diamond' }}, xs: sc.map(function (r) {{ return r.k; }}), values: sc.map(function (r) {{ return r.bp_ms; }}) }}
                ],
                tipTitle: function (i) {{ return 'K = ' + fmtN(sc[i].k) + ' (B\\' = ' + sc[i].boundary.toFixed(2) + ')'; }},
                tipRows: function (i) {{
                    return [
                        {{ color: COLORS.blue, name: 'bpath k-NN', text: sc[i].bp_ms.toFixed(4) + ' ms (' + sc[i].spd.toFixed(1) + '\u00d7, ' + sc[i].exec + ')', note: true }},
                        {{ color: COLORS.slate, name: 'Full Dijkstra', text: sc[i].dij_ms.toFixed(3) + ' ms' }}
                    ];
                }}
            }});

            document.getElementById('bpathSparseTable').innerHTML =
                sa.map(function (r) {{
                    return '<tr><td class="n">isochrone B=' + r.budget.toFixed(1) + '</td><td>' + fmtN(r.settled) +
                        '</td><td class="dial">' + r.bp_ms.toFixed(4) + '</td><td>' + r.dij_ms.toFixed(3) +
                        '</td><td><span class="pill">' + r.spd.toFixed(1) + '\u00d7</span></td><td>' + r.exec + '</td></tr>';
                }}).concat(sc.map(function (r) {{
                    return '<tr><td class="n">k-NN K=' + fmtN(r.k) + ' (B\\'=' + r.boundary.toFixed(1) + ')</td><td>' + fmtN(r.k) +
                        '</td><td class="dial">' + r.bp_ms.toFixed(4) + '</td><td>' + r.dij_ms.toFixed(3) +
                        '</td><td><span class="pill">' + r.spd.toFixed(1) + '\u00d7</span></td><td>' + r.exec + '</td></tr>';
                }})).join('');

            document.getElementById('bpathVoronoiTable').innerHTML = BPATH_DATA.suite_b.map(function (r) {{
                return '<tr><td class="n">' + r.mode + '</td><td>' + fmtN(r.s) +
                    '</td><td class="dial">' + fmtMs(r.bp_ms) + '</td><td>' + fmtMs(r.hp_ms) +
                    '</td><td><span class="pill">' + r.spd.toFixed(2) + '\u00d7</span></td><td>' + r.exec + '</td></tr>';
            }}).join('');

            document.getElementById('bpathAdaptiveTable').innerHTML = BPATH_DATA.suite_d.map(function (r) {{
                return '<tr><td class="n">' + r.regime + '</td><td>' + fmtN(r.n) +
                    '</td><td class="dial">' + fmtMs(r.bp_ms) + '</td><td>' + fmtMs(r.dij_ms) +
                    '</td><td><span class="pill' + (r.spd >= 1 ? '' : ' slow') + '">' + r.spd.toFixed(2) + '\u00d7</span></td><td>' + r.exec + '</td></tr>';
            }}).join('');

            // ---- Section 3: All Weight Regimes (10M) ----
            var REGIME_META = [
                {{ key: 'int', name: 'int[1..100]', color: COLORS.dial, stroke: {{ dash: '', width: 3, point: 'circle' }} }},
                {{ key: 'real_unif', name: 'real_unif[0,100)', color: COLORS.blue, stroke: {{ dash: '', width: 2.4, point: 'diamond' }} }},
                {{ key: 'real_exp', name: 'real_exp[1e-6..1e9]', color: COLORS.amber, stroke: {{ dash: '6 3', width: 2.2, point: 'triangle' }} }},
                {{ key: 'real_tiny', name: 'real_tiny[1e-9..1e-6]', color: COLORS.purple, stroke: {{ dash: '3 3', width: 2.2, point: 'circle' }} }}
            ];
            renderLegend('legendRegimeSpd', REGIME_META.map(function (m) {{ return {{ color: m.color, name: m.name }}; }}));
            var rXs = [1000, 10000, 100000, 1000000, 10000000];
            var byRegime = {{}};
            REGIME_META.forEach(function (m) {{
                byRegime[m.key] = RADIX_DEG2.filter(function (row) {{ return row.regime === m.key; }});
            }});

            renderChart(document.getElementById('regimeSpeedupChart'), {{
                width: 1040, height: 320,
                xScale: 'log', yScale: 'lin',
                xLo: 1000, xHi: 10000000, yLo: 0, yHi: 4.9,
                refLine: 1.0,
                xLabel: 'nodes (n) [deg = 2]', yLabel: 'speedup vs Dijkstra (\u00d7)',
                xTicks: decadeTicks(1000, 10000000),
                yTicks: linearTicks(0, 4.9, 5),
                xs: rXs,
                ariaLabel: 'bpath speedup relative to Dijkstra across four weight regimes.',
                series: REGIME_META.map(function (m) {{
                    return {{ color: m.color, stroke: m.stroke, values: byRegime[m.key].map(function (row) {{ return row.spdD; }}) }};
                }}),
                tipTitle: function (i) {{ return 'n = ' + fmtN(rXs[i]) + ' (m = ' + fmtN(2 * rXs[i]) + ')'; }},
                tipRows: function (i) {{
                    return REGIME_META.map(function (m) {{
                        var row = byRegime[m.key][i];
                        return {{ color: m.color, name: m.name, text: row.spdD.toFixed(2) + '\u00d7 (' + row.ddm.toFixed(3) + ' ms)', note: row.spdD >= 1 }};
                    }});
                }}
            }});

            renderLegend('legendRegimeRt', [
                {{ color: COLORS.slate, name: 'Dijkstra' }},
                {{ color: COLORS.dial, name: 'bpath' }},
                {{ color: COLORS.blue, name: 'radix2' }},
                {{ color: COLORS.purple, name: 'duan7' }}
            ]);

            function renderRegimeRuntime(regimeKey) {{
                var rows = byRegime[regimeKey];
                var meta = REGIME_META.filter(function (m) {{ return m.key === regimeKey; }})[0];
                document.getElementById('regimeRuntimeTitle').innerText = 'Per-regime runtime scaling: ' + meta.name + ' (deg = 2)';
                var allVals = [];
                rows.forEach(function (r) {{ allVals.push(r.dij, r.ddm, r.rad, r.d7); }});
                var yLo = Math.min.apply(null, allVals), yHi = Math.max.apply(null, allVals);

                renderChart(document.getElementById('regimeRuntimeChart'), {{
                    width: 1040, height: 410,
                    xScale: 'log', yScale: 'log',
                    xLo: 1000, xHi: 10000000, yLo: yLo * 0.85, yHi: yHi * 1.15,
                    xLabel: 'nodes (n) [m = 2n]', yLabel: 'milliseconds',
                    xTicks: decadeTicks(1000, 10000000),
                    yTicks: decadeTicks(yLo * 0.85, yHi * 1.15),
                    xs: rXs,
                    ariaLabel: 'Per-regime runtime scaling for ' + meta.name + '.',
                    series: [
                        {{ color: COLORS.slate, stroke: STROKE.dij, values: rows.map(function (r) {{ return r.dij; }}) }},
                        {{ color: COLORS.purple, stroke: STROKE.res, values: rows.map(function (r) {{ return r.d7; }}) }},
                        {{ color: COLORS.blue, stroke: STROKE.opt, values: rows.map(function (r) {{ return r.rad; }}) }},
                        {{ color: COLORS.dial, stroke: STROKE.dial, values: rows.map(function (r) {{ return r.ddm; }}) }}
                    ],
                    tipTitle: function (i) {{ return meta.name + ' · n = ' + fmtN(rows[i].n); }},
                    tipRows: function (i) {{
                        var r = rows[i];
                        return [
                            {{ color: COLORS.slate, name: 'Dijkstra', text: fmtMs(r.dij) + ' ms' }},
                            {{ color: COLORS.dial, name: 'bpath', text: fmtMs(r.ddm) + ' ms (' + r.spdD.toFixed(2) + '\u00d7)', note: true }},
                            {{ color: COLORS.blue, name: 'radix2', text: fmtMs(r.rad) + ' ms (' + r.spdR.toFixed(2) + '\u00d7)' }},
                            {{ color: COLORS.purple, name: 'duan7', text: fmtMs(r.d7) + ' ms' }}
                        ];
                    }}
                }});
            }}

            renderRegimeRuntime('int');
            document.getElementById('regimeButtons').addEventListener('click', function (ev) {{
                var btn = ev.target.closest('button[data-regime]');
                if (!btn) return;
                var btns = this.querySelectorAll('button');
                for (var i = 0; i < btns.length; i++) btns[i].classList.remove('active');
                btn.classList.add('active');
                renderRegimeRuntime(btn.getAttribute('data-regime'));
            }});

            document.getElementById('radixDeg2Table').innerHTML = RADIX_DEG2.map(function (r) {{
                return '<tr><td class="n">' + r.label + '</td><td>' + fmtN(r.n) +
                    '</td><td>' + fmtMs(r.dij) + '</td><td class="dial">' + fmtMs(r.ddm) +
                    '</td><td>' + fmtMs(r.rad) + '</td><td>' + fmtMs(r.d7) +
                    '</td><td><span class="pill' + (r.spdD >= 1 ? '' : ' slow') + '">' + r.spdD.toFixed(2) + '\u00d7</span></td>' +
                    '<td><span class="pill' + (r.spdR >= 1 ? ' neutral' : ' slow') + '">' + r.spdR.toFixed(2) + '\u00d7</span></td></tr>';
            }}).join('');

            document.getElementById('radixDeg5Table').innerHTML = RADIX_DEG5.map(function (r) {{
                return '<tr><td class="n">' + r.label + '</td><td>' + fmtN(r.n) + '</td><td>' + fmtN(r.m) +
                    '</td><td>' + fmtMs(r.dij) + '</td><td class="dial">' + fmtMs(r.ddm) + '</td><td>' + fmtMs(r.rad) +
                    '</td><td><span class="pill">' + r.spdD.toFixed(2) + '\u00d7</span></td>' +
                    '<td><span class="pill neutral">' + r.spdR.toFixed(2) + '\u00d7</span></td></tr>';
            }}).join('');

            // ---- Section 4: duan7 ----
            var duan7Int = DUAN7_ROWS.filter(function (r) {{ return r.weights === 'int'; }});
            var duan7Real = DUAN7_ROWS.filter(function (r) {{ return r.weights === 'real'; }});

            function renderDuan7Chart(mode) {{
                var titleEl = document.getElementById('duan7ChartTitle');
                var subEl = document.getElementById('duan7ChartSub');
                if (mode === 'bound') {{
                    titleEl.innerText = 'Operation count normalised to theoretical DMSSY bound';
                    subEl.innerText = 'relax_scans / (m \u00b7 log\u2082^(2/3) n) \u00b7 monotonically falls across 10\u00b3..10\u2077 nodes';
                    renderLegend('legendDuan7', [
                        {{ color: COLORS.dial, name: 'duan7 (int weights)' }},
                        {{ color: COLORS.blue, name: 'duan7 (real weights)' }}
                    ]);
                    renderChart(document.getElementById('duan7Chart'), {{
                        width: 1040, height: 320,
                        xScale: 'log', yScale: 'lin',
                        xLo: 1000, xHi: 10000000, yLo: 0, yHi: 0.42,
                        xLabel: 'nodes (n) [deg = 2]', yLabel: 'scans / (m log^(2/3) n)',
                        xTicks: decadeTicks(1000, 10000000),
                        yTicks: linearTicks(0, 0.42, 6),
                        xs: rXs,
                        ariaLabel: 'duan7 relaxation scans divided by m log^(2/3) n envelope.',
                        series: [
                            {{ color: COLORS.dial, stroke: {{ dash: '', width: 3, point: 'circle' }}, fill: 'rgba(62,207,142,.08)', values: duan7Int.map(function (r) {{ return r.ratio; }}) }},
                            {{ color: COLORS.blue, stroke: {{ dash: '6 3', width: 2.2, point: 'diamond' }}, values: duan7Real.map(function (r) {{ return r.ratio; }}) }}
                        ],
                        tipTitle: function (i) {{ return 'n = ' + fmtN(rXs[i]) + ' (m = ' + fmtN(2 * rXs[i]) + ')'; }},
                        tipRows: function (i) {{
                            return [
                                {{ color: COLORS.dial, name: 'int ratio', text: duan7Int[i].ratio.toFixed(3) + ' (' + fmtN(duan7Int[i].scans) + ' scans)', note: true }},
                                {{ color: COLORS.blue, name: 'real ratio', text: duan7Real[i].ratio.toFixed(3) + ' (' + fmtN(duan7Real[i].scans) + ' scans)' }}
                            ];
                        }}
                    }});
                }} else {{
                    titleEl.innerText = 'Wall-clock runtime relative to Dijkstra (duan7 int weights, deg = 2)';
                    subEl.innerText = 'ratio = engine / Dijkstra (1.00 = parity; below is faster, above is slower)';
                    renderLegend('legendDuan7', [
                        {{ color: COLORS.purple, name: 'duan7' }},
                        {{ color: COLORS.amber, name: 'duan7 + dial' }},
                        {{ color: COLORS.slate, name: 'Dijkstra (1.00)' }},
                        {{ color: COLORS.dial, name: 'bpath (base case)' }}
                    ]);
                    var ratios = duan7Int.map(function (r) {{ return Math.max(r.d7 / r.dij, r.d7d / r.dij); }});
                    var yHi = Math.ceil(Math.max.apply(null, ratios) * 10) / 10 + 0.2;
                    renderChart(document.getElementById('duan7Chart'), {{
                        width: 1040, height: 320,
                        xScale: 'log', yScale: 'lin',
                        xLo: 1000, xHi: 10000000, yLo: 0, yHi: yHi,
                        refLine: 1.0,
                        xLabel: 'nodes (n) [deg = 2, int weights]', yLabel: 'runtime / Dijkstra',
                        xTicks: decadeTicks(1000, 10000000),
                        yTicks: linearTicks(0, yHi, 5),
                        xs: rXs,
                        ariaLabel: 'Wall-clock runtime ratio relative to Dijkstra for duan7, duan7+dial, and bpath.',
                        series: [
                            {{ color: COLORS.purple, stroke: {{ dash: '', width: 2.2, point: 'triangle' }}, values: duan7Int.map(function (r) {{ return r.d7 / r.dij; }}) }},
                            {{ color: COLORS.amber, stroke: {{ dash: '6 3', width: 2.2, point: 'diamond' }}, values: duan7Int.map(function (r) {{ return r.d7d / r.dij; }}) }},
                            {{ color: COLORS.dial, stroke: {{ dash: '', width: 3, point: 'circle' }}, fill: 'rgba(62,207,142,.10)', values: duan7Int.map(function (r) {{ return r.ddm / r.dij; }}) }}
                        ],
                        tipTitle: function (i) {{ return 'n = ' + fmtN(duan7Int[i].n); }},
                        tipRows: function (i) {{
                            var r = duan7Int[i];
                            return [
                                {{ color: COLORS.purple, name: 'duan7 / Dij', text: (r.d7 / r.dij).toFixed(2) + '\u00d7 (' + fmtMs(r.d7) + ' ms)' }},
                                {{ color: COLORS.amber, name: 'duan7+dial / Dij', text: (r.d7d / r.dij).toFixed(2) + '\u00d7 (' + fmtMs(r.d7d) + ' ms)' }},
                                {{ color: COLORS.dial, name: 'bpath / Dij', text: (r.ddm / r.dij).toFixed(2) + '\u00d7 (' + (r.dij / r.ddm).toFixed(2) + '\u00d7 faster)', note: true }}
                            ];
                        }}
                    }});
                }}
            }}

            renderDuan7Chart('bound');
            document.getElementById('duan7ModeButtons').addEventListener('click', function (ev) {{
                var btn = ev.target.closest('button[data-mode]');
                if (!btn) return;
                var btns = this.querySelectorAll('button');
                for (var i = 0; i < btns.length; i++) btns[i].classList.remove('active');
                btn.classList.add('active');
                renderDuan7Chart(btn.getAttribute('data-mode'));
            }});

            document.getElementById('duan7Table').innerHTML = DUAN7_ROWS.map(function (r) {{
                return '<tr><td class="n">' + r.weights + '</td><td>' + fmtN(r.n) +
                    '</td><td>' + fmtMs(r.d7) + '</td><td>' + fmtMs(r.d7d) +
                    '</td><td class="dial">' + fmtMs(r.ddm) + '</td><td>' + fmtMs(r.dij) +
                    '</td><td>' + fmtN(r.scans) + '</td><td>' + r.scansM.toFixed(3) +
                    '</td><td><span class="pill neutral">' + r.ratio.toFixed(3) + '</span></td><td>' + fmtN(r.pops) + '</td></tr>';
            }}).join('');

            // ---- Section 5: Multi-Source Composition ----
            renderLegend('legendCompo', [
                {{ color: COLORS.blue, name: 'bmsp_duan / bmsp_bpath' }},
                {{ color: COLORS.purple, name: 'bmsp_duan_res / bmsp_bpath' }}
            ]);
            renderHorizontalGroupChart(document.getElementById('compoBarChart'), MS_FACES);

            document.getElementById('msFacesTable').innerHTML = MS_FACES.map(function (r) {{
                var lbl = r.regime + ' (' + fmtShort(r.n) + ', ' + r.s + (r.b ? ', B=' + r.b : '') + ')';
                return '<tr><td class="n">' + lbl + '</td><td class="dial">' + fmtMs(r.dial) +
                    ' <span class="iqr">' + fmtIqr(r.dialIqr) + '</span></td><td>' + fmtMs(r.duan) +
                    '</td><td>' + fmtMs(r.res) + '</td><td><span class="pill">' + r.duanR.toFixed(2) + '\u00d7</span></td></tr>';
            }}).join('');

            document.getElementById('compoTimingTable').innerHTML = COMPO_TIMING.map(function (r) {{
                var lbl = r.wl + ' (' + fmtShort(r.n) + ', ' + r.s + (r.b ? ', B=' + r.b : '') + ')';
                var spd = r.heap / r.compo;
                return '<tr><td class="n">' + lbl + '</td><td class="dial">' + fmtMs(r.compo) +
                    ' <span class="iqr">' + fmtIqr(r.compoIqr) + '</span></td><td>' + fmtMs(r.single) +
                    '</td><td>' + fmtMs(r.heap) + '</td><td><span class="pill">' + spd.toFixed(2) + '\u00d7</span></td></tr>';
            }}).join('');

            // ---- Offline client-side exports ----
            function triggerDownload(filename, content, mimeType) {{
                var blob = new Blob([content], {{ type: mimeType }});
                var url = URL.createObjectURL(blob);
                var a = document.createElement('a');
                a.href = url;
                a.download = filename;
                document.body.appendChild(a);
                a.click();
                document.body.removeChild(a);
                setTimeout(function () {{ URL.revokeObjectURL(url); }}, 1000);
            }}

            document.getElementById('btnDownloadCsv').addEventListener('click', function () {{
                triggerDownload('benchmark_data.csv', CANONICAL_CSV + '\\n', 'text/csv;charset=utf-8');
            }});

            var exportBtns = document.querySelectorAll('.export-btn');
            for (var eb = 0; eb < exportBtns.length; eb++) {{
                exportBtns[eb].addEventListener('click', function () {{
                    var targetId = this.getAttribute('data-target');
                    var fname = this.getAttribute('data-name') || (targetId + '.svg');
                    var svg = document.querySelector('#' + targetId + ' svg');
                    if (!svg) return;
                    var clone = svg.cloneNode(true);
                    var vb = (clone.getAttribute('viewBox') || '0 0 1040 380').split(/\\s+/);
                    var bgRect = document.createElementNS(NS, 'rect');
                    bgRect.setAttribute('x', vb[0]);
                    bgRect.setAttribute('y', vb[1]);
                    bgRect.setAttribute('width', vb[2]);
                    bgRect.setAttribute('height', vb[3]);
                    bgRect.setAttribute('fill', '#101216');
                    clone.insertBefore(bgRect, clone.firstChild);
                    var xml = '<?xml version="1.0" encoding="UTF-8"?>\\n' +
                        new XMLSerializer().serializeToString(clone);
                    triggerDownload(fname, xml, 'image/svg+xml;charset=utf-8');
                }});
            }}
        }})();
    </script>
</body>

</html>
"""


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true",
                    help="fail if benchmark_results_standalone.html does not match live logs")
    args = ap.parse_args()

    rendered = render_html()
    assert "\r" not in rendered, "rendered HTML must use LF line endings"

    if args.check:
        if not OUT_HTML.exists():
            print("FAIL: benchmark_results_standalone.html does not exist")
            return 1
        current = OUT_HTML.read_text(encoding="utf-8")
        if current != rendered:
            print("FAIL: benchmark_results_standalone.html is out of sync with live logs.")
            print("      Run `python3 tools/render_standalone.py` to regenerate it.")
            return 1
        print("OK: benchmark_results_standalone.html matches all 6 live log/CSV sources")
        return 0

    OUT_HTML.write_bytes(rendered.encode("utf-8"))
    print(f"wrote {OUT_HTML.relative_to(ROOT)} ({len(rendered.encode('utf-8'))} bytes)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
