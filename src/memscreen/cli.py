"""Command line: membrane-screen {fetch,audit,run,report}."""
from __future__ import annotations

import argparse
import json
import pathlib

ROOT = pathlib.Path(__file__).resolve().parents[2]


def main(argv=None) -> None:
    p = argparse.ArgumentParser(prog="membrane-screen")
    p.add_argument("--root", type=pathlib.Path, default=ROOT, help="repository root (default: this checkout)")
    sub = p.add_subparsers(dest="cmd", required=True)
    sub.add_parser("fetch", help="download the Bath 1709 files and verify SHA-256")
    sub.add_parser("audit", help="data audit -> results/audit.json, docs/DATA_MANIFEST.md")
    r = sub.add_parser("run", help="run the benchmark defined in docs/PROTOCOL.md")
    r.add_argument("--quick", action="store_true", help="2 repeats, 200 random subsets (smoke test only)")
    sub.add_parser("report", help="tables and figures from results/")
    a = p.parse_args(argv)
    raw = a.root / "data" / "raw"
    if a.cmd == "fetch":
        from .fetch import fetch
        print(json.dumps(fetch(raw), indent=2))
    elif a.cmd == "audit":
        from .audit import run_audit
        out = run_audit(raw, a.root / "results", a.root / "docs")
        print(json.dumps({k: out[k] for k in ("n_polymers", "structure_ok", "flags")}, indent=2))
    elif a.cmd == "run":
        from .run import run_all
        run_all(raw, a.root / "results", quick=a.quick)
    elif a.cmd == "report":
        from .report import make_report
        make_report(a.root / "results", a.root / "figures", a.root)


if __name__ == "__main__":
    main()
