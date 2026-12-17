#!/usr/bin/env python3
"""Re-derive the dashboard's published claims from benchmark_data.csv.

check_readme_numbers.py does this for the README, PERFORMANCE and paper
paper tables. benchmark_results.html was outside every gate, and it drifted
twice in ways a reader sees first: it advertised the published
O(m log^{2/3} n) bound as the complexity of curves that are single-source
base-case measurements, and it quoted a ratio as flat across a range where it
moves from 0.50 to 0.36. Neither could be caught by any existing check.

This is the same idea applied to the page:

  1. benchmark_data.js must embed benchmark_data.csv verbatim. The page reads
     the .js over file:// and the .csv when hosted; if they diverge, the two
     load paths show different runs and nothing says so.
  2. Every number the captions state is recomputed from the CSV and looked up
     as a rendered string. A re-run that moves a value fails here rather than
     leaving a stale caption beside a fresh chart.
  3. The complexity card must name a bound this repository implements. The
     paper's bound may appear only in the surrounding disclaimer, never in the
     card, because the card sits next to measured curves.
  4. The ratio chart's y bounds must be computed from the data. Hardcoding
     them is what silently clipped a point outside the plot area.

Run: python tools/check_dashboard.py   (exit 0 = all claims reproduce)
"""

from __future__ import annotations

import re
import shutil
import subprocess
import sys
from html.parser import HTMLParser
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
CSV = ROOT / "results" / "benchmark_data.csv"
JS = ROOT / "results" / "benchmark_data.js"
HTML = ROOT / "results" / "benchmark_results.html"

failures: list[str] = []
notes: list[str] = []


class _InlineScriptExtractor(HTMLParser):
    """Collect inline <script> blocks (those without a src attribute)."""

    def __init__(self) -> None:
        super().__init__(convert_charrefs=False)
        self.blocks: list[str] = []
        self._buf: list[str] | None = None

    def handle_starttag(
        self, tag: str, attrs: list[tuple[str, str | None]]
    ) -> None:
        if tag.lower() == "script" and not any(
            k.lower() == "src" for k, _ in attrs
        ):
            self._buf = []

    def handle_data(self, data: str) -> None:
        if self._buf is not None:
            self._buf.append(data)

    def handle_endtag(self, tag: str) -> None:
        if tag.lower() == "script" and self._buf is not None:
            self.blocks.append("".join(self._buf))
            self._buf = None


def extract_inline_scripts(html_text: str) -> list[str]:
    parser = _InlineScriptExtractor()
    parser.feed(html_text)
    parser.close()
    return parser.blocks


def check(ok: bool, name: str, detail: str = "") -> None:
    if ok:
        print(f"  ok   {name}")
    else:
        print(f"  FAIL {name}" + (f"\n         {detail}" if detail else ""))
        failures.append(name)


def load_rows():
    text = CSV.read_text(encoding="utf-8").strip().split("\n")
    header = text[0].split(",")
    rows = []
    for line in text[1:]:
        parts = [float(x) for x in line.split(",")]
        rows.append(dict(zip(header, parts)))
    return header, rows


def fmt(x: float, places: int) -> str:
    """Match the JS the page uses: Number.prototype.toFixed."""
    return f"{x:.{places}f}"


def main() -> int:
    header, rows = load_rows()
    # Captions wrap across source lines, so collapse whitespace before looking
    # for a phrase -- otherwise a sentence broken over two lines never matches
    # and the gate reports a claim the page does make.
    html_raw = HTML.read_text(encoding="utf-8")
    html = re.sub(r"\s+", " ", html_raw)
    js = JS.read_text(encoding="utf-8")
    # Comments are prose, not configuration: the axis note below deliberately
    # quotes the hardcoded max it replaces. Strip them before checking that no
    # chart bound is a literal.
    js_code = re.sub(r"/\*.*?\*/", " ", js, flags=re.S)
    js_code = re.sub(r"//[^\n]*", " ", js_code)
    # Same for HTML comments: the page's own note explaining that it stopped
    # using a charting library names that library, and a naive search would
    # then fail the page for the comment that documents the fix.
    html_nocomment = re.sub(r"<!--.*?-->", " ", html_raw, flags=re.S)

    print(f"checking benchmark_results.html against {len(rows)} dataset rows\n")

    # A header-only CSV would otherwise crash on rows[0] below: fail with the
    # cause instead, because "checking ... 0 dataset rows" and passing is the
    # silent pass this gate exists to prevent.
    if not rows:
        check(False, "dataset has rows",
              f"{CSV.name} has no data rows to check the page against")
        return 1

    # ---- 1. the two data paths must agree ---------------------------------
    print("data paths")
    m = re.search(r"`(.*?)`", js, re.S)
    check(m is not None, "benchmark_data.js holds a template literal")
    if m:
        embedded = m.group(1).strip("\n")
        expected = CSV.read_text(encoding="utf-8").strip("\n")
        check(
            embedded == expected,
            "benchmark_data.js embeds benchmark_data.csv verbatim",
            f"js has {len(embedded.splitlines())} lines, csv has "
            f"{len(expected.splitlines())}",
        )
    notes.append("the page reads benchmark_data.js over file:// and "
                 "benchmark_data.csv when hosted; both are checked above")

    # ---- 2. caption numbers must re-derive from the CSV -------------------
    print("\ncaption numbers")
    first, last = rows[0], rows[-1]
    ratio_first = last and first["bpath_ms"] / first["dijkstra_ms"]
    ratio_last = last["bpath_ms"] / last["dijkstra_ms"]
    spd_first = first["dijkstra_ms"] / first["bpath_ms"]
    spd_last = last["dijkstra_ms"] / last["bpath_ms"]

    claims = [
        (
            "bpath ratio at the smallest size",
            f"{fmt(ratio_first, 2)} of Dijkstra's time at n = 10",
        ),
        (
            "bpath ratio at the largest size",
            f"{fmt(ratio_last, 2)} at n = 10",
        ),
        ("speedup at the smallest size", f"{fmt(spd_first, 2)}\u00d7 at the smallest"),
        ("speedup at the largest size", f"{fmt(spd_last, 2)}\u00d7 at the largest"),
    ]
    for name, needle in claims:
        check(needle in html, name, f"expected the page to contain {needle!r}")

    # A ratio quoted as flat would be the same overclaim this replaces, so
    # assert the caption names the movement rather than a single factor.
    check(
        "not one flat factor" in html,
        "caption says the ratio is not flat across the range",
    )

    # ---- 3. the complexity card must claim what is implemented -----------
    print("\ncomplexity claim")
    card = re.search(
        r'<span class="kpi-label">[^<]*</span>\s*'
        r'<span class="kpi-value">(.*?)</span>',
        html,
        re.S,
    )
    check(card is not None, "complexity card is present")
    if card:
        value = re.sub(r"<[^>]+>", "", card.group(1))
        check(
            "log" not in value,
            "complexity card does not state a logarithmic bound",
            f"card reads {value!r}; the curves are single-source base-case "
            "measurements and the recurrence never runs",
        )
        check(
            "O(m + C)" in value,
            "complexity card states the bucket base-case cost",
            f"card reads {value!r}",
        )
    # The published bound is named only to be disclaimed; section 5 asserts the
    # disclaimer itself, so this is where that intent is recorded.
    if "log" in html:
        notes.append("the DMSSY paper's O(m log^{2/3} n) is quoted once, in the "
                     "disclaimer under the KPI strip, and explicitly not claimed")

    # ---- 4. chart bounds must come from the data -------------------------
    print("\nchart bounds")
    check(
        "rHi + rPad" in html and "rLo - rPad" in html,
        "ratio chart y bounds are derived from the data",
    )
    check(
        re.search(r"(?<![A-Za-z_])(?:min|max):\s*[0-9.]+", js_code) is None,
        "no hardcoded chart bound",
        "a fixed min/max clips any point outside it, silently",
    )

    # ---- 5. page invariants ----------------------------------------------
    # These are not derived from the CSV, but each one guards a way the page
    # can mislead a reader that no number check would catch.
    print("\npage invariants")
    check(
        re.search(r"kpi-value[^>]*>[^<]*log", html) is None,
        "the summary card carries no logarithmic bound",
    )
    check(
        "is not the" in html and "complexity of these curves" in html,
        "the published bound is disclaimed where it is named",
    )
    check(
        "single-source" in html,
        "the page says it measures the single-source case",
    )
    err = re.search(r"function showError\b.*?\}", html_raw, re.S)
    check(
        err is not None and err.group(0).count("innerHTML = ''") >= 3,
        "a failed load tears the rendered state down",
        "stale charts beside 'no data' read as a report of the wrong run",
    )
    check(
        "no usable rows" in html,
        "an unparseable CSV reports instead of throwing",
    )

    # ---- 6. the page must stand on its own ------------------------------
    # This is the whole reason the page no longer uses a charting library: an
    # unpinned CDN URL meant the published figure rendered with whatever that
    # package served on the day, and with nothing at all offline. A results page
    # whose rendering depends on someone else's release is not a result.
    print("\nself-containment")
    ext = re.findall(r'(?:src|href)\s*=\s*["\']https?://[^"\']+', html_raw)
    check(
        not ext,
        "no external script, stylesheet or image",
        f"found: {ext}",
    )
    check(
        "new Chart(" not in html_nocomment
        and "chart.js" not in html_nocomment.lower(),
        "no third-party chart library",
    )
    check(
        "createElementNS" in html and "function renderChart" in html,
        "charts are drawn by the page's own SVG code",
    )
    check(
        "How this was measured" in html,
        "the page states how the numbers were produced",
    )
    check(
        "AMD 7950X3D" in html and "gcc 16.2" in html,
        "the provenance names the machine and the compiler",
    )
    check(
        "<caption" in html,
        "the data table has a caption",
    )
    check(
        "csvUpload" not in html,
        "there is no control for substituting a different dataset",
        "a published results page must not let a reader replace its numbers",
    )
    if shutil.which("node"):
        for i, code in enumerate(extract_inline_scripts(html_raw)):
            tmp = ROOT / "build" / f"_check_dashboard_{i}.js"
            tmp.parent.mkdir(exist_ok=True)
            tmp.write_text(code, encoding="utf-8")
            try:
                res = subprocess.run(
                    ["node", "--check", str(tmp)],
                    capture_output=True, text=True, encoding="utf-8",
                    errors="replace",
                )
                check(res.returncode == 0, f"inline script block {i} parses",
                      (res.stdout + res.stderr).strip()[:300])
            finally:
                tmp.unlink(missing_ok=True)
    else:
        notes.append("node is not installed, so the inline script was not "
                     "syntax-checked here")

    print()
    for n in notes:
        print(f"note: {n}")

    if failures:
        print(f"\nFAIL: {len(failures)} claim(s) do not reproduce from "
              f"{CSV.name}")
        return 1
    print(f"\nOK: every claim in {HTML.name} reproduces from {CSV.name}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
