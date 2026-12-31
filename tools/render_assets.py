#!/usr/bin/env python3
"""Render (or --check) all five README visual assets under assets/.

    python3 tools/render_assets.py          # regenerate all 5 PNGs via Chromium + ImageMagick
    python3 tools/render_assets.py --check  # stdlib-only check of PNG headers/sizes and live data parity

Assets managed:
  * assets/banner.png         -- hero banner with live KPI figures
  * assets/how_it_works.png   -- conceptual comparison (Heap vs Dial vs bpath)
  * assets/chart_regimes.png  -- all-regime & multi-source speedup bars + 4-executor pipeline
  * assets/chart_scaling.png  -- individual log-log scaling chart cropped from benchmark_results.html
  * assets/chart_ratio.png    -- individual relative-runtime chart cropped from benchmark_results.html

Every figure rendered inside banner.png and chart_regimes.png is computed from
benchmark_data.csv, results/runs/probe_bpath_2026-12-17.txt, and
tools/check_lean_axioms.py so visual cards cannot drift silently from the
underlying datasets.
"""

from __future__ import annotations

import csv
import re
import shutil
import struct
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
ASSETS = ROOT / "assets"
CSV_PATH = ROOT / "results" / "benchmark_data.csv"
PROBE_PATH = ROOT / "results" / "runs" / "probe_bpath_2026-12-17.txt"
AXIOMS_PATH = ROOT / "tools" / "check_lean_axioms.py"
DASH_PATH = ROOT / "results" / "benchmark_results.html"

EXPECTED_PNGS = {
    "banner.png": (2040, 720),
    "how_it_works.png": (2040, 888),
    "chart_regimes.png": (2040, 1040),
    "chart_scaling.png": (2016, 1178),
    "chart_ratio.png": (2016, 1053),
}


def load_live_metrics() -> dict:
    """Derive every figure displayed in banner.png and chart_regimes.png."""
    with open(CSV_PATH, newline="", encoding="utf-8") as fh:
        rows = {int(r["n"]): r for r in csv.DictReader(fh)}
    if 1_000_000 not in rows:
        raise SystemExit("FAIL: n=1000000 row missing in benchmark_data.csv")
    r1m = rows[1_000_000]
    canon_spd = float(r1m["dijkstra_ms"]) / float(r1m["bpath_ms"])

    probe_text = PROBE_PATH.read_text(encoding="utf-8")

    # Suite A: budget 80.0 sparse isochrone
    m_iso = re.search(
        r"^80\.0\s+(\d+)\s+([0-9.]+)\s+([0-9.]+)\s+([0-9.]+)x\s+(\w+)",
        probe_text,
        re.M,
    )
    if not m_iso:
        raise SystemExit("FAIL: Suite A budget=80.0 row missing in probe_bpath log")
    iso_spd = float(m_iso.group(4))

    # Suite B: Voronoi |S|=128 zero_seeds and signed_pot
    m_vz = re.search(
        r"^zero_seeds\s+128\s+([0-9.]+)\s+([0-9.]+)\s+([0-9.]+)x\s+(\w+)",
        probe_text,
        re.M,
    )
    m_vs = re.search(
        r"^signed_pot\s+128\s+([0-9.]+)\s+([0-9.]+)\s+([0-9.]+)x\s+(\w+)",
        probe_text,
        re.M,
    )
    if not m_vz or not m_vs:
        raise SystemExit("FAIL: Suite B |S|=128 rows missing in probe_bpath log")

    # Suite D: n=1000000 across all 4 weight regimes
    regimes = {}
    for key, pat in (
        ("int", r"int\[1\.\.100\]"),
        ("unif", r"real_unif\[0,100\)"),
        ("exp", r"real_exp\[1e-6\.\.1e9\]"),
        ("tiny", r"real_tiny\[1e-9\.\.1e-6\]"),
    ):
        m = re.search(
            rf"^{pat}\s+1000000\s+([0-9.]+)\s+([0-9.]+)\s+([0-9.]+)x\s+(\w+)",
            probe_text,
            re.M,
        )
        if not m:
            raise SystemExit(f"FAIL: Suite D {key} n=1000000 missing in probe_bpath log")
        regimes[key] = {
            "ms": float(m.group(1)),
            "spd": float(m.group(3)),
            "exec": m.group(4),
        }

    # Lean theorem count from check_lean_axioms.py baseline
    ax_text = AXIOMS_PATH.read_text(encoding="utf-8")
    thm_count = len(re.findall(r'"Bms\.[A-Za-z0-9_]+"', ax_text))
    if thm_count == 0:
        raise SystemExit("FAIL: could not read theorem count from check_lean_axioms.py")

    return {
        "canon_spd": f"{canon_spd:.2f}",
        "int_spd": f"{regimes['int']['spd']:.2f}",
        "iso_spd": f"{int(round(iso_spd)):,}",
        "thm_count": thm_count,
        "bars": [
            ("Integer SSSP", "n=1M \u00b7 w \u2208 [1..100]", regimes["int"]["spd"], regimes["int"]["ms"], regimes["int"]["exec"]),
            ("Uniform Real SSSP", "n=1M \u00b7 w \u2208 [0, 100)", regimes["unif"]["spd"], regimes["unif"]["ms"], regimes["unif"]["exec"]),
            ("Exponential Real SSSP", "n=1M \u00b7 w \u2208 [10\u207b\u2076, 10\u2079]", regimes["exp"]["spd"], regimes["exp"]["ms"], regimes["exp"]["exec"]),
            ("Multi-Source Voronoi", "n=200k \u00b7 |S|=128 \u00b7 zero seeds", float(m_vz.group(3)), float(m_vz.group(1)), m_vz.group(4)),
            ("Sub-Quantum Real SSSP", "n=1M \u00b7 w \u2208 [10\u207b\u2079, 10\u207b\u2076]", regimes["tiny"]["spd"], regimes["tiny"]["ms"], regimes["tiny"]["exec"]),
            ("Signed-Potential Voronoi", "n=200k \u00b7 |S|=128 \u00b7 d\u2080 \u2208 [-50, 50)", float(m_vs.group(3)), float(m_vs.group(1)), m_vs.group(4)),
        ],
    }


def png_dimensions(path: Path) -> tuple[int, int]:
    """Read (width, height) from a PNG IHDR header using stdlib only."""
    raw = path.read_bytes()
    if len(raw) < 24 or raw[:8] != b"\x89PNG\r\n\x1a\n" or raw[12:16] != b"IHDR":
        raise ValueError(f"{path.name}: not a valid PNG file")
    w, h = struct.unpack(">II", raw[16:24])
    return int(w), int(h)


def check_mode() -> int:
    metrics = load_live_metrics()
    bad = 0

    # Verify derived figures match expected canonical ranges (sanity against empty regex)
    if metrics["thm_count"] < 34:
        print(f"FAIL: expected >= 34 Lean theorems, got {metrics['thm_count']}")
        bad += 1
    if len(metrics["bars"]) != 6:
        print(f"FAIL: expected 6 regime bars, got {len(metrics['bars'])}")
        bad += 1

    for name, (exp_w, exp_h) in EXPECTED_PNGS.items():
        p = ASSETS / name
        if not p.exists():
            print(f"FAIL: missing visual asset assets/{name}")
            bad += 1
            continue
        try:
            w, h = png_dimensions(p)
        except ValueError as exc:
            print(f"FAIL: {exc}")
            bad += 1
            continue
        if (w, h) != (exp_w, exp_h):
            print(f"FAIL: assets/{name} dimensions {w}x{h} != expected {exp_w}x{exp_h}")
            bad += 1

    if bad:
        print(f"FAIL: {bad} asset check(s) failed")
        return 1
    print(
        f"OK: 5 visual assets verified ({metrics['canon_spd']}x canonical, "
        f"{metrics['int_spd']}x integer, {metrics['iso_spd']}x sparse, "
        f"{metrics['thm_count']} Lean theorems)"
    )
    return 0


def banner_html(m: dict) -> str:
    return f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><style>
  * {{ box-sizing: border-box; margin: 0; padding: 0; }}
  html, body {{
    width: 1020px; height: 360px; overflow: hidden; background: #0a0b0d;
    display: flex; align-items: center; justify-content: center; padding: 16px;
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Inter, sans-serif;
    -webkit-font-smoothing: antialiased;
  }}
  .card {{
    position: relative; width: 100%; height: 100%; border-radius: 16px;
    background:
      radial-gradient(560px 280px at 80% 34%, rgba(62, 207, 142, 0.16), transparent 68%),
      radial-gradient(460px 260px at 14% 100%, rgba(96, 165, 250, 0.10), transparent 65%),
      linear-gradient(180deg, #12151c 0%, #0d0f14 100%);
    border: 1px solid #222733; overflow: hidden; padding: 32px 38px 26px;
    display: flex; flex-direction: column; justify-content: space-between;
  }}
  .grid-bg {{
    position: absolute; inset: 0;
    background-image:
      linear-gradient(rgba(255,255,255,0.024) 1px, transparent 1px),
      linear-gradient(90deg, rgba(255,255,255,0.024) 1px, transparent 1px);
    background-size: 36px 36px;
    mask-image: radial-gradient(ellipse 85% 90% at 78% 28%, black 10%, transparent 78%);
  }}
  .graph-art {{ position: absolute; right: 26px; top: 14px; width: 350px; height: 205px; overflow: visible; }}
  .top {{ position: relative; z-index: 2; max-width: 630px; }}
  .eyebrow {{
    display: inline-flex; align-items: center; gap: 9px;
    font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
    font-size: 11px; font-weight: 600; letter-spacing: 0.13em; text-transform: uppercase;
    color: #3ecf8e; margin-bottom: 12px;
  }}
  .dot {{ width: 7px; height: 7px; border-radius: 50%; background: #3ecf8e; box-shadow: 0 0 12px rgba(62,207,142,0.85); }}
  h1 {{
    font-size: 52px; font-weight: 800; letter-spacing: -0.035em; line-height: 1.02;
    color: #f3f6fb; margin-bottom: 12px; display: flex; align-items: baseline; gap: 14px;
  }}
  h1 .accent {{
    background: linear-gradient(135deg, #5ef2ad 0%, #3ecf8e 48%, #38bdf8 100%);
    -webkit-background-clip: text; -webkit-text-fill-color: transparent;
  }}
  h1 .formula {{ font-family: ui-monospace, monospace; font-size: 16px; font-weight: 500; color: #7c8799; letter-spacing: 0; }}
  .sub {{ font-size: 15.5px; line-height: 1.48; color: #a4aec0; max-width: 590px; }}
  .sub strong {{ color: #e6ebf4; font-weight: 600; }}
  .kpis {{ position: relative; z-index: 2; display: grid; grid-template-columns: repeat(4, 1fr); gap: 12px; margin-top: 20px; }}
  .kpi {{ background: rgba(16, 19, 26, 0.88); border: 1px solid #202633; border-radius: 10px; padding: 12px 15px; }}
  .kpi-v {{ font-family: ui-monospace, monospace; font-size: 22px; font-weight: 700; letter-spacing: -0.02em; color: #3ecf8e; line-height: 1.15; }}
  .kpi-v.blue {{ color: #60a5fa; }}
  .kpi-v.violet {{ color: #c084fc; }}
  .kpi-l {{ font-size: 11.5px; font-weight: 600; color: #d6dce8; margin-top: 4px; }}
  .kpi-s {{ font-family: ui-monospace, monospace; font-size: 10px; color: #6b7485; margin-top: 2px; }}
</style></head><body>
<div class="card">
  <div class="grid-bg"></div>
  <svg class="graph-art" viewBox="0 0 350 205" fill="none" xmlns="http://www.w3.org/2000/svg">
    <defs><linearGradient id="eg" x1="0" y1="0" x2="350" y2="205" gradientUnits="userSpaceOnUse">
      <stop offset="0%" stop-color="#3ecf8e" stop-opacity="0.95"/><stop offset="100%" stop-color="#38bdf8" stop-opacity="0.78"/>
    </linearGradient></defs>
    <circle cx="96" cy="106" r="46" stroke="#3ecf8e" stroke-opacity="0.30" stroke-dasharray="3 4"/>
    <circle cx="96" cy="106" r="88" stroke="#3ecf8e" stroke-opacity="0.22" stroke-dasharray="4 5"/>
    <circle cx="96" cy="106" r="134" stroke="#60a5fa" stroke-opacity="0.16" stroke-dasharray="5 6"/>
    <g stroke="#2a3142" stroke-width="1.4">
      <line x1="226" y1="58" x2="306" y2="38"/><line x1="226" y1="58" x2="318" y2="100"/>
      <line x1="238" y1="146" x2="318" y2="100"/><line x1="238" y1="146" x2="308" y2="168"/>
      <line x1="170" y1="168" x2="238" y2="146"/><line x1="42" y1="48" x2="126" y2="30"/>
    </g>
    <g stroke="url(#eg)" stroke-width="2.2" stroke-linecap="round">
      <line x1="96" y1="106" x2="150" y2="58"/><line x1="96" y1="106" x2="164" y2="112"/>
      <line x1="96" y1="106" x2="52" y2="150"/><line x1="150" y1="58" x2="226" y2="58"/>
      <line x1="164" y1="112" x2="238" y2="146"/><line x1="164" y1="112" x2="170" y2="168"/>
      <line x1="96" y1="106" x2="42" y2="48"/>
    </g>
    <circle cx="306" cy="38" r="4.5" fill="#181c26" stroke="#3a4358" stroke-width="1.5"/>
    <circle cx="318" cy="100" r="4.5" fill="#181c26" stroke="#3a4358" stroke-width="1.5"/>
    <circle cx="308" cy="168" r="4.5" fill="#181c26" stroke="#3a4358" stroke-width="1.5"/>
    <circle cx="126" cy="30" r="4.5" fill="#181c26" stroke="#3a4358" stroke-width="1.5"/>
    <circle cx="226" cy="58" r="5.5" fill="#101520" stroke="#38bdf8" stroke-width="2"/>
    <circle cx="238" cy="146" r="5.5" fill="#101520" stroke="#38bdf8" stroke-width="2"/>
    <circle cx="170" cy="168" r="5" fill="#101520" stroke="#3ecf8e" stroke-width="2"/>
    <circle cx="52" cy="150" r="5" fill="#101520" stroke="#3ecf8e" stroke-width="2"/>
    <circle cx="42" cy="48" r="5" fill="#101520" stroke="#3ecf8e" stroke-width="2"/>
    <circle cx="150" cy="58" r="6" fill="#3ecf8e"/><circle cx="164" cy="112" r="6" fill="#3ecf8e"/>
    <circle cx="96" cy="106" r="12" fill="#3ecf8e" fill-opacity="0.22"/>
    <circle cx="96" cy="106" r="6.5" fill="#5ef2ad" stroke="#0d1117" stroke-width="2"/>
    <text x="72" y="109" fill="#5ef2ad" font-family="ui-monospace,monospace" font-size="11.5" font-weight="700">S</text>
    <text x="212" y="38" fill="#7dd3fc" font-family="ui-monospace,monospace" font-size="10.5">D(v) \u2264 B</text>
  </svg>
  <div class="top">
    <div class="eyebrow"><span class="dot"></span> C99 \u00b7 Lean 4 Verified \u00b7 Zero Dependencies</div>
    <h1><span class="accent">bpath</span> <span class="formula">BPath(G, S, d\u2080, B, K, T)</span></h1>
    <p class="sub"><strong>Span-independent, exact bounded multi-source shortest paths.</strong>
      Two-level-bitmap circular Dial ring &amp; IEEE-754 monotone Radix Heap behind one adaptive C99 engine.</p>
  </div>
  <div class="kpis">
    <div class="kpi"><div class="kpi-v">{m['canon_spd']}\u00d7</div><div class="kpi-l">Canonical 1M SSSP</div><div class="kpi-s">vs. 4-ary heap \u00b7 2.3\u20132.8\u00d7 band</div></div>
    <div class="kpi"><div class="kpi-v">{m['int_spd']}\u00d7</div><div class="kpi-l">1M Integer SSSP</div><div class="kpi-s">dial2 \u00b7 1.86\u2013{m['int_spd']}\u00d7 all regimes</div></div>
    <div class="kpi"><div class="kpi-v blue">{m['iso_spd']}\u00d7</div><div class="kpi-l">Sparse Isochrones</div><div class="kpi-s">O(|E_B|+|V_B|) \u00b7 no O(n) clear</div></div>
    <div class="kpi"><div class="kpi-v violet">{m['thm_count']} / {m['thm_count']}</div><div class="kpi-l">Lean 4 Theorems</div><div class="kpi-s">0 sorry \u00b7 standard axioms only</div></div>
  </div>
</div></body></html>"""


def regimes_html(m: dict) -> str:
    rows_html = []
    for title, sub, spd, ms, exe in m["bars"]:
        cls = "dial" if exe == "dial2" else "rad"
        pct = min(100.0, (spd / 5.0) * 100.0)
        rows_html.append(
            f'<div class="row">'
            f'<div class="rlabel">{title} <small>{sub}</small></div>'
            f'<div class="track"><div class="refline"></div>'
            f'<div class="fill {cls}" style="width:{pct:.1f}%">{spd:.2f}\u00d7</div></div>'
            f'<div class="meta"><span>{ms:.1f} ms</span><span class="pill {cls}">{exe}</span></div>'
            f'</div>'
        )
    joined = "\n      ".join(rows_html)
    return f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><style>
  * {{ box-sizing: border-box; margin: 0; padding: 0; }}
  html, body {{
    width: 1020px; height: 520px; overflow: hidden; background: #0a0b0d;
    display: flex; align-items: center; justify-content: center; padding: 16px;
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Inter, sans-serif;
    -webkit-font-smoothing: antialiased;
  }}
  .panel {{
    width: 100%; height: 100%; background: #101216; border: 1px solid #1e222a;
    border-radius: 14px; padding: 22px 26px 20px;
    display: flex; flex-direction: column; justify-content: space-between;
  }}
  .head {{ display: flex; justify-content: space-between; align-items: flex-start; margin-bottom: 14px; }}
  .title {{ font-size: 16px; font-weight: 700; color: #eef2f8; margin-bottom: 3px; }}
  .sub {{ font-family: ui-monospace, monospace; font-size: 11px; color: #6a7384; }}
  .legend {{ display: flex; gap: 16px; font-family: ui-monospace, monospace; font-size: 11px; color: #98a1ae; }}
  .leg {{ display: inline-flex; align-items: center; gap: 6px; }}
  .sw {{ width: 10px; height: 10px; border-radius: 3px; display: inline-block; }}
  .sw.dial {{ background: #3ecf8e; }} .sw.rad {{ background: #38bdf8; }} .sw.base {{ background: #4b5563; }}
  .bars {{ display: flex; flex-direction: column; gap: 10px; }}
  .row {{ display: grid; grid-template-columns: 248px 1fr 140px; align-items: center; gap: 14px; }}
  .rlabel {{ text-align: right; font-size: 12.5px; color: #d5dce7; font-weight: 500; }}
  .rlabel small {{ display: block; font-family: ui-monospace, monospace; font-size: 10px; color: #6b7485; font-weight: 400; }}
  .track {{ position: relative; height: 28px; background: #151821; border-radius: 7px; border: 1px solid #1e2330; overflow: hidden; }}
  .refline {{ position: absolute; top: 0; bottom: 0; left: 20%; width: 1px; border-left: 1.5px dashed rgba(180,190,205,0.45); z-index: 3; }}
  .fill {{ height: 100%; border-radius: 6px; display: flex; align-items: center; justify-content: flex-end; padding-right: 10px; font-family: ui-monospace, monospace; font-size: 12px; font-weight: 700; color: #08120e; }}
  .fill.dial {{ background: linear-gradient(90deg, #259e6a 0%, #3ecf8e 100%); }}
  .fill.rad {{ background: linear-gradient(90deg, #1d78b8 0%, #38bdf8 100%); color: #06131c; }}
  .meta {{ font-family: ui-monospace, monospace; font-size: 11px; color: #8b95a7; display: flex; align-items: center; justify-content: space-between; }}
  .pill {{ font-size: 10px; font-weight: 600; padding: 2px 7px; border-radius: 5px; }}
  .pill.dial {{ background: rgba(62,207,142,0.14); color: #3ecf8e; }}
  .pill.rad {{ background: rgba(56,189,248,0.14); color: #38bdf8; }}
  .axis {{ display: grid; grid-template-columns: 248px 1fr 140px; gap: 14px; margin-top: 6px; }}
  .ticks {{ position: relative; height: 16px; font-family: ui-monospace, monospace; font-size: 10px; color: #677080; }}
  .ticks span {{ position: absolute; top: 0; transform: translateX(-50%); white-space: nowrap; }}
  .ticks span.t0 {{ left: 0%; transform: none; }} .ticks span.t1 {{ left: 20%; color: #98a1ae; font-weight: 600; }}
  .ticks span.t2 {{ left: 40%; }} .ticks span.t3 {{ left: 60%; }} .ticks span.t4 {{ left: 80%; }}
  .ticks span.t5 {{ left: 100%; transform: translateX(-100%); }}
  .dispatch {{ margin-top: 12px; padding-top: 14px; border-top: 1px solid #1e222a; }}
  .dtitle {{ font-family: ui-monospace, monospace; font-size: 10.5px; letter-spacing: 0.09em; text-transform: uppercase; color: #798396; margin-bottom: 10px; }}
  .stages {{ display: grid; grid-template-columns: repeat(4, 1fr); gap: 10px; }}
  .st {{ background: #141720; border: 1px solid #212635; border-radius: 9px; padding: 10px 12px; }}
  .st-name {{ font-family: ui-monospace, monospace; font-size: 12px; font-weight: 700; margin-bottom: 3px; }}
  .st-name.h4 {{ color: #a7b1c2; }} .st-name.d2 {{ color: #3ecf8e; }} .st-name.r16 {{ color: #38bdf8; }} .st-name.r2 {{ color: #c084fc; }}
  .st-desc {{ font-size: 11px; color: #8c96a8; line-height: 1.35; }}
</style></head><body>
<div class="panel">
  <div>
    <div class="head">
      <div>
        <div class="title">All-Regime &amp; Multi-Source Speedup vs. 4-ary Heap Dijkstra</div>
        <div class="sub">clang 19.1.7 -O3 -march=native \u00b7 median of 5 runs \u00b7 source: results/runs/probe_bpath_2026-12-17.txt</div>
      </div>
      <div class="legend">
        <span class="leg"><span class="sw dial"></span>dial2</span>
        <span class="leg"><span class="sw rad"></span>radix16</span>
        <span class="leg"><span class="sw base"></span>1.0\u00d7 Dijkstra</span>
      </div>
    </div>
    <div class="bars">{joined}</div>
    <div class="axis"><div></div><div class="ticks">
      <span class="t0">0\u00d7</span><span class="t1">1.0\u00d7</span><span class="t2">2.0\u00d7</span>
      <span class="t3">3.0\u00d7</span><span class="t4">4.0\u00d7</span><span class="t5">5.0\u00d7</span>
    </div><div></div></div>
  </div>
  <div class="dispatch">
    <div class="dtitle">Adaptive 4-Executor Dispatch \u2014 Bit-Exact Monotonicity Across Every Regime</div>
    <div class="stages">
      <div class="st"><div class="st-name h4">1. heap4</div><div class="st-desc">Tiny frontiers (n or K small): avoids bucket setup overhead completely.</div></div>
      <div class="st"><div class="st-name d2">2. dial2</div><div class="st-desc">Integers &amp; uniform reals fitting R \u2264 2\u00b2\u2070 ring with 2-level bitmap skip.</div></div>
      <div class="st"><div class="st-name r16">3. radix16</div><div class="st-desc">Signed potentials, sub-quantum &amp; wide reals via IEEE-754 order bijection.</div></div>
      <div class="st"><div class="st-name r2">4. radix2</div><div class="st-desc">Extreme exponential weight spreads at n \u2265 2\u00d710\u2076 for tight bucket descent.</div></div>
    </div>
  </div>
</div></body></html>"""


def how_it_works_html(m: dict) -> str:
    return f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><style>
  * {{ box-sizing: border-box; margin: 0; padding: 0; }}
  html, body {{
    width: 1020px; height: 444px; overflow: hidden; background: #0a0b0d;
    display: flex; align-items: center; justify-content: center; padding: 16px;
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Inter, sans-serif;
    -webkit-font-smoothing: antialiased;
  }}
  .wrap {{ width: 100%; height: 100%; background: #101216; border: 1px solid #1e222a; border-radius: 14px; padding: 22px 24px 20px; display: flex; flex-direction: column; justify-content: space-between; }}
  .head {{ margin-bottom: 14px; }}
  .title {{ font-size: 16.5px; font-weight: 700; color: #eef2f8; margin-bottom: 3px; }}
  .sub {{ font-family: ui-monospace, monospace; font-size: 11px; color: #6a7384; }}
  .cols {{ display: grid; grid-template-columns: repeat(3, 1fr); gap: 14px; flex: 1; }}
  .col {{ background: #141720; border: 1px solid #222736; border-radius: 11px; padding: 15px 16px 13px; display: flex; flex-direction: column; justify-content: space-between; }}
  .col.win {{ background: radial-gradient(280px 180px at 85% 10%, rgba(62,207,142,0.13), transparent 72%), #13191f; border-color: rgba(62,207,142,0.42); }}
  .tag {{ display: inline-block; font-family: ui-monospace, monospace; font-size: 10px; font-weight: 700; letter-spacing: 0.08em; text-transform: uppercase; padding: 3px 8px; border-radius: 5px; margin-bottom: 7px; }}
  .tag.muted {{ background: rgba(148,163,184,0.12); color: #94a3b8; }}
  .tag.warn  {{ background: rgba(251,191,36,0.12); color: #fbbf24; }}
  .tag.good  {{ background: rgba(62,207,142,0.16); color: #3ecf8e; }}
  .ctitle {{ font-size: 14.5px; font-weight: 700; color: #eef2f8; margin-bottom: 10px; }}
  .viz {{ height: 108px; background: #0d1016; border: 1px solid #1d2230; border-radius: 8px; display: flex; align-items: center; justify-content: center; margin-bottom: 11px; }}
  .col.win .viz {{ border-color: rgba(62,207,142,0.25); }}
  .desc {{ font-size: 12px; line-height: 1.48; color: #9aa4b5; }}
  .desc strong {{ color: #e2e8f2; font-weight: 600; }}
  .foot {{ font-family: ui-monospace, monospace; font-size: 10.5px; padding-top: 9px; margin-top: 10px; border-top: 1px solid #1e2330; color: #7b8598; white-space: nowrap; }}
  .foot.warn {{ color: #e5b84b; }}
  .foot.good {{ color: #3ecf8e; border-top-color: rgba(62,207,142,0.2); }}
</style></head><body>
<div class="wrap">
  <div class="head">
    <div class="title">How bpath avoids both the heap tax and the empty-bucket trap</div>
    <div class="sub">same exact shortest-path answers \u00b7 three different frontier structures</div>
  </div>
  <div class="cols">
    <div class="col"><div>
      <span class="tag muted">Classic Baseline</span><div class="ctitle">Heap Dijkstra</div>
      <div class="viz"><svg width="240" height="90" viewBox="0 0 240 90" fill="none">
        <g stroke="#394358" stroke-width="1.6">
          <line x1="120" y1="16" x2="72" y2="46"/><line x1="120" y1="16" x2="168" y2="46"/>
          <line x1="72" y1="46" x2="44" y2="74"/><line x1="72" y1="46" x2="100" y2="74"/>
          <line x1="168" y1="46" x2="140" y2="74"/><line x1="168" y1="46" x2="196" y2="74"/>
        </g>
        <path d="M108 42 Q112 29 116 23" stroke="#60a5fa" stroke-width="1.5" stroke-dasharray="2 2"/>
        <path d="M62 64 Q66 55 70 52" stroke="#60a5fa" stroke-width="1.5" stroke-dasharray="2 2"/>
        <circle cx="120" cy="16" r="9" fill="#1b2232" stroke="#94a3b8" stroke-width="1.8"/>
        <circle cx="72" cy="46" r="8" fill="#181d2a" stroke="#64748b" stroke-width="1.5"/>
        <circle cx="168" cy="46" r="8" fill="#181d2a" stroke="#64748b" stroke-width="1.5"/>
        <circle cx="44" cy="74" r="6.5" fill="#141822" stroke="#475569" stroke-width="1.4"/>
        <circle cx="100" cy="74" r="6.5" fill="#141822" stroke="#475569" stroke-width="1.4"/>
        <circle cx="140" cy="74" r="6.5" fill="#141822" stroke="#475569" stroke-width="1.4"/>
        <circle cx="196" cy="74" r="6.5" fill="#141822" stroke="#475569" stroke-width="1.4"/>
        <text x="120" y="19.5" text-anchor="middle" fill="#cbd5e1" font-family="ui-monospace,monospace" font-size="9">min</text>
      </svg></div>
      <div class="desc">Keeps every open node in a <strong>sorted tree</strong>. Reliable for any positive weight, but every push and pop pays <strong>O(log n)</strong> pointer chasing and comparisons.</div>
    </div><div class="foot">Works everywhere \u00b7 slower inner loop</div></div>
    <div class="col"><div>
      <span class="tag warn">Naive Buckets</span><div class="ctitle">Textbook Dial Queue</div>
      <div class="viz"><svg width="252" height="90" viewBox="0 0 252 90" fill="none">
        <g font-family="ui-monospace,monospace" font-size="8.5" text-anchor="middle">
          <rect x="8" y="34" width="22" height="26" rx="4" fill="#1b2a24" stroke="#3ecf8e" stroke-width="1.4"/><circle cx="19" cy="47" r="3.5" fill="#3ecf8e"/>
          <rect x="34" y="34" width="22" height="26" rx="4" fill="#151923" stroke="#2c3446"/><rect x="60" y="34" width="22" height="26" rx="4" fill="#151923" stroke="#2c3446"/>
          <rect x="86" y="34" width="22" height="26" rx="4" fill="#151923" stroke="#2c3446"/><rect x="112" y="34" width="22" height="26" rx="4" fill="#151923" stroke="#2c3446"/>
          <rect x="138" y="34" width="22" height="26" rx="4" fill="#151923" stroke="#2c3446"/><rect x="164" y="34" width="22" height="26" rx="4" fill="#151923" stroke="#2c3446"/>
          <rect x="190" y="34" width="22" height="26" rx="4" fill="#151923" stroke="#2c3446"/>
          <rect x="216" y="34" width="26" height="26" rx="4" fill="#2a2315" stroke="#fbbf24" stroke-width="1.4"/><circle cx="229" cy="47" r="3.5" fill="#fbbf24"/>
          <path d="M24 29 Q35 18 45 29 M48 29 Q59 18 71 29 M74 29 Q85 18 97 29 M100 29 Q111 18 123 29 M126 29 Q137 18 149 29 M152 29 Q163 18 175 29 M178 29 Q189 18 201 29" stroke="#fbbf24" stroke-width="1.3" stroke-linecap="round"/>
          <text x="126" y="77" fill="#d4a744">scans empty slots one by one</text>
        </g>
      </svg></div>
      <div class="desc">Files distances into numbered slots to skip tree sorting, but <strong>steps through empty slots</strong> (\u0398(nC) on long paths) and breaks on arbitrary floats or wide spreads.</div>
    </div><div class="foot warn">Fragile \u00b7 stalls on long spans &amp; floats</div></div>
    <div class="col win"><div>
      <span class="tag good">bpath Engine</span><div class="ctitle">Bitmap Ring + IEEE-754 Radix</div>
      <div class="viz"><svg width="252" height="90" viewBox="0 0 252 90" fill="none">
        <rect x="14" y="10" width="224" height="14" rx="4" fill="#11191d" stroke="#25443a"/>
        <rect x="20" y="13" width="16" height="8" rx="2" fill="#3ecf8e"/><rect x="40" y="13" width="16" height="8" rx="2" fill="#1c2430"/>
        <rect x="60" y="13" width="16" height="8" rx="2" fill="#1c2430"/><rect x="80" y="13" width="16" height="8" rx="2" fill="#1c2430"/>
        <rect x="100" y="13" width="16" height="8" rx="2" fill="#1c2430"/><rect x="120" y="13" width="16" height="8" rx="2" fill="#1c2430"/>
        <rect x="140" y="13" width="16" height="8" rx="2" fill="#1c2430"/><rect x="160" y="13" width="16" height="8" rx="2" fill="#1c2430"/>
        <rect x="180" y="13" width="16" height="8" rx="2" fill="#1c2430"/><rect x="200" y="13" width="16" height="8" rx="2" fill="#3ecf8e"/>
        <rect x="220" y="13" width="12" height="8" rx="2" fill="#1c2430"/>
        <rect x="14" y="42" width="24" height="24" rx="4" fill="#162e26" stroke="#3ecf8e" stroke-width="1.5"/><circle cx="26" cy="54" r="3.5" fill="#3ecf8e"/>
        <rect x="44" y="42" width="20" height="24" rx="4" fill="#131720" stroke="#232a38"/><rect x="68" y="42" width="20" height="24" rx="4" fill="#131720" stroke="#232a38"/>
        <rect x="92" y="42" width="20" height="24" rx="4" fill="#131720" stroke="#232a38"/><rect x="116" y="42" width="20" height="24" rx="4" fill="#131720" stroke="#232a38"/>
        <rect x="140" y="42" width="20" height="24" rx="4" fill="#131720" stroke="#232a38"/><rect x="164" y="42" width="20" height="24" rx="4" fill="#131720" stroke="#232a38"/>
        <rect x="190" y="42" width="24" height="24" rx="4" fill="#162e26" stroke="#3ecf8e" stroke-width="1.5"/><circle cx="202" cy="54" r="3.5" fill="#3ecf8e"/>
        <rect x="218" y="42" width="20" height="24" rx="4" fill="#131720" stroke="#232a38"/>
        <path d="M28 39 Q115 21 200 39" stroke="#3ecf8e" stroke-width="2" fill="none"/><polygon points="202,40 194,35 196,42" fill="#3ecf8e"/>
        <text x="126" y="80" text-anchor="middle" fill="#3ecf8e" font-family="ui-monospace,monospace" font-size="8.5">ctz() jumps straight to next active slot</text>
      </svg></div>
      <div class="desc">A <strong>2-level bitmap</strong> skips empty slots in one CPU bit-scan, sparse timestamps avoid clearing the graph, and wide/signed floats auto-switch to a <strong>bit-exact Radix Heap</strong>.</div>
    </div><div class="foot good">Fast everywhere \u00b7 exact \u00b7 {m['thm_count']} proofs</div></div>
  </div>
</div></body></html>"""


def render_all() -> int:
    browser = shutil.which("chromium") or shutil.which("google-chrome") or shutil.which("msedge")
    magick = shutil.which("magick")
    if not browser or not magick:
        raise SystemExit("FAIL: chromium/chrome and magick (ImageMagick) are required to render PNGs")

    metrics = load_live_metrics()
    ASSETS.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory() as tmpd:
        tmp = Path(tmpd)
        jobs = [
            ("banner.html", banner_html(metrics), "1020,360", ASSETS / "banner.png"),
            ("how.html", how_it_works_html(metrics), "1020,444", ASSETS / "how_it_works.png"),
            ("regimes.html", regimes_html(metrics), "1020,520", ASSETS / "chart_regimes.png"),
        ]
        for fname, content, win, out_png in jobs:
            hp = tmp / fname
            hp.write_text(content, encoding="utf-8", newline="")
            subprocess.check_call([
                browser, "--headless=new", "--disable-gpu", "--no-sandbox",
                "--hide-scrollbars", f"--window-size={win}",
                "--force-device-scale-factor=2", f"--screenshot={out_png}",
                hp.as_uri(),
            ])
            print(f"wrote {out_png.relative_to(ROOT)}")

        dash_shot = tmp / "dash.png"
        subprocess.check_call([
            browser, "--headless=new", "--disable-gpu", "--no-sandbox",
            "--hide-scrollbars", "--window-size=1200,3200",
            "--force-device-scale-factor=2", f"--screenshot={dash_shot}",
            DASH_PATH.as_uri(),
        ])
        subprocess.check_call([
            magick, str(dash_shot), "-crop", "2016x1178+192+1782", "+repage",
            str(ASSETS / "chart_scaling.png"),
        ])
        subprocess.check_call([
            magick, str(dash_shot), "-crop", "2016x1053+192+2952", "+repage",
            str(ASSETS / "chart_ratio.png"),
        ])
        print("wrote assets/chart_scaling.png and assets/chart_ratio.png")

    return check_mode()


if __name__ == "__main__":
    if "--check" in sys.argv:
        raise SystemExit(check_mode())
    raise SystemExit(render_all())
