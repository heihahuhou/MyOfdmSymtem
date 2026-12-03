#!/usr/bin/env python3
"""M6 throughput/real-time benchmark driver (Python standard library only).

Runs a small fixed set of PHYSim cases, reads the generated JSON reports and writes
benchmark.json / benchmark.md with elapsed time and simulated bits/second.

Usage:
    python tools/bench.py --exe bin/phy_sim.exe --out results/benchmark --repeat 3 --threads 0
"""

import argparse
import json
import subprocess
import statistics
import sys
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

CASES = [
    {
        "name": "ofdm_awgn_qpsk",
        "args": ["--sim", "ofdm_awgn", "--qam", "qpsk", "--rb", "25",
                 "--snr", "0:5:1", "--min-slots", "200"],
    },
    {
        "name": "pdsch_coded_16qam",
        "args": ["--sim", "pdsch_coded", "--qam", "16qam", "--rb", "25",
                 "--snr", "4:8:2", "--min-slots", "100", "--code-rate", "0.5"],
    },
    {
        "name": "pdsch_mimo_2x2_amc",
        "args": ["--sim", "pdsch_mimo", "--config", "configs/nr_pdsch_mimo_2x2.json",
                 "--rb", "12", "--snr", "5:20:5", "--min-slots", "100"],
    },
]


def run_case(exe: Path, out: Path, case: dict, threads: int, repeat: int) -> dict:
    records = []
    for r in range(repeat):
        case_out = out / f"{case['name']}_r{r}"
        case_out.mkdir(parents=True, exist_ok=True)
        cmd = [str(exe), *case["args"], "--threads", str(threads), "--out", str(case_out)]
        subprocess.run(cmd, cwd=ROOT, check=True, stdout=subprocess.DEVNULL)
        reports = sorted(case_out.glob("*.json"))
        if not reports:
            raise RuntimeError(f"no JSON report for {case['name']} in {case_out}")
        data = json.loads(reports[-1].read_text(encoding="utf-8"))
        records.append({
            "elapsed_s": float(data.get("elapsed_s", 0.0)),
            "throughput_mbps": float(data.get("throughput_mbps", 0.0)),
            "points": len(data.get("points", [])),
        })
    elapsed = [x["elapsed_s"] for x in records]
    throughput = [x["throughput_mbps"] for x in records]
    return {
        "name": case["name"],
        "repeat": repeat,
        "elapsed_s_mean": statistics.fmean(elapsed),
        "elapsed_s_min": min(elapsed),
        "elapsed_s_max": max(elapsed),
        "throughput_mbps_mean": statistics.fmean(throughput),
        "throughput_mbps_min": min(throughput),
        "throughput_mbps_max": max(throughput),
        "runs": records,
    }


def render_md(results: list, meta: dict) -> str:
    lines = [
        "# PHYSim throughput benchmark",
        "",
        f"- Generated: {meta['generated_utc']}",
        f"- Threads: {meta['threads']} (0 = auto)",
        "",
        "| Case | Mean elapsed (s) | Mean sim throughput (Mbps) | Points |",
        "|---|---:|---:|---:|",
    ]
    for r in results:
        lines.append(f"| {r['name']} | {r['elapsed_s_mean']:.3f} | {r['throughput_mbps_mean']:.2f} | {r['runs'][0]['points']} |")
    lines += [
        "",
        "> Throughput is simulated TB/bit throughput divided by wall-clock time; it is a "
        "regression metric, not over-the-air capacity.",
    ]
    return "\n".join(lines) + "\n"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--exe", default=str(ROOT / "bin" / "phy_sim.exe" if sys.platform == "win32" else ROOT / "bin" / "phy_sim"))
    ap.add_argument("--out", default=str(ROOT / "results" / "benchmark"))
    ap.add_argument("--repeat", type=int, default=3)
    ap.add_argument("--threads", type=int, default=0)
    args = ap.parse_args()

    exe = Path(args.exe)
    out = Path(args.out)
    if not exe.exists():
        print(f"phy_sim not found: {exe}", file=sys.stderr)
        return 2
    out.mkdir(parents=True, exist_ok=True)
    results = [run_case(exe, out, c, args.threads, max(1, args.repeat)) for c in CASES]
    meta = {
        "generated_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "threads": args.threads,
    }
    (out / "benchmark.json").write_text(
        json.dumps({"meta": meta, "results": results}, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    (out / "benchmark.md").write_text(render_md(results, meta), encoding="utf-8")
    print(f"wrote {out / 'benchmark.json'}")
    print(f"wrote {out / 'benchmark.md'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
