"""Windows-friendly stand-in for `make` targets."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
WEB = ROOT / "web"


def run(cmd: list[str], cwd: Path) -> int:
    print("+", " ".join(cmd), f"(cwd={cwd})")
    return subprocess.call(cmd, cwd=cwd)


def cmd_test() -> int:
    code = run(["python", "-m", "pytest", "-q"], ROOT)
    if code != 0:
        return code
    npm = "npm.cmd" if sys.platform == "win32" else "npm"
    return run([npm, "test"], WEB)


def cmd_web() -> int:
    npm = "npm.cmd" if sys.platform == "win32" else "npm"
    return run([npm, "run", "dev"], WEB)


def cmd_data() -> int:
    extra = sys.argv[2:]
    return run([sys.executable, str(ROOT / "pipeline" / "run_m1.py"), *extra], ROOT)


def main() -> int:
    if len(sys.argv) < 2 or sys.argv[1] in {"-h", "--help"}:
        print("usage: python tools/dev.py [test|web|data|train]")
        return 0
    target = sys.argv[1]
    if target == "test":
        return cmd_test()
    if target == "web":
        return cmd_web()
    if target == "data":
        return cmd_data()
    if target == "train":
        return run([sys.executable, str(ROOT / "pipeline" / "train_all.py")], ROOT)
    print(f"unknown target: {target}", file=sys.stderr)
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
