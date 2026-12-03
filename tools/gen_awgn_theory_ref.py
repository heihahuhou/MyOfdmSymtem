#!/usr/bin/env python3
"""Generate the analytic uncoded QPSK AWGN BER reference for M6 conformance checks.

For unit-power QPSK with interleaved bit mapping and Es/N0 = SNR:
    Eb/N0 = SNR / 2
    Pb = Q(sqrt(2*Eb/N0)) = 0.5 * erfc(sqrt(SNR/2))

Usage:
    python tools/gen_awgn_theory_ref.py
    python tools/gen_awgn_theory_ref.py --check
"""

import argparse
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "tools" / "data" / "conformance" / "awgn_qpsk_theory.csv"
SNR_START = -5.0
SNR_STOP = 15.0
SNR_STEP = 0.5


def render() -> str:
    lines = [
        "# Analytic uncoded QPSK BER in AWGN (Pb = 0.5*erfc(sqrt(SNRlin/2))).",
        "# Not a 38.141/36.141 RMC/FRC curve: use as a math-anchored M6 baseline.",
        "snr_db,bler",
    ]
    n = int(round((SNR_STOP - SNR_START) / SNR_STEP)) + 1
    for i in range(n):
        snr_db = SNR_START + SNR_STEP * i
        snr_lin = 10.0 ** (snr_db / 10.0)
        ber = 0.5 * math.erfc(math.sqrt(snr_lin / 2.0))
        lines.append(f"{snr_db:.2f},{max(ber, 1e-15):.10e}")
    return "\n".join(lines) + "\n"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check", action="store_true", help="verify the committed CSV is up to date")
    args = ap.parse_args()
    text = render()
    if args.check:
        if not OUT.exists():
            print(f"FAIL: {OUT} missing")
            return 1
        current = OUT.read_text(encoding="utf-8").replace("\r\n", "\n")
        if current != text:
            print(f"FAIL: {OUT.name} is stale; rerun without --check")
            return 1
        print(f"OK: {OUT.relative_to(ROOT).as_posix()} is up to date")
        return 0
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(text, encoding="utf-8", newline="\n")
    print(f"wrote {OUT.relative_to(ROOT).as_posix()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
