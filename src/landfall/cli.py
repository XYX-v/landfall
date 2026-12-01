from __future__ import annotations

import argparse
import sys

from landfall import __version__


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="landfall",
        description="Mutation landing workbench (research/teaching only).",
    )
    parser.add_argument("--version", action="version", version=f"landfall {__version__}")
    sub = parser.add_subparsers(dest="cmd")
    sub.add_parser("serve", help="Start the local workspace (use web/ npm run dev)")
    data = sub.add_parser("data", help="Run the M1 whitelist pipeline")
    data.add_argument("--skip-chembl-download", action="store_true")
    args = parser.parse_args(argv)

    if args.cmd is None:
        parser.print_help()
        return 0
    if args.cmd == "serve":
        print("Run `npm run dev` inside web/. Demo JSON is served from web/public/demo-data/.")
        return 0
    if args.cmd == "data":
        from pathlib import Path
        import runpy

        script = Path(__file__).resolve().parents[2] / "pipeline" / "run_m1.py"
        extra = ["--skip-chembl-download"] if args.skip_chembl_download else []
        sys.argv = [str(script), *extra]
        runpy.run_path(str(script), run_name="__main__")
        return 0
    return 1


if __name__ == "__main__":
    sys.exit(main())
