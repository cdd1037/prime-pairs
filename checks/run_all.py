"""Run the finite checks independently, with assertions enabled."""
from pathlib import Path
import subprocess
import sys


def main():
    directory = Path(__file__).resolve().parent
    scripts = sorted(
        path for path in directory.glob("*.py")
        if path.name.startswith(("audit_", "check_"))
    )
    if not scripts:
        raise SystemExit("No check scripts found.")
    failed = []
    for index, script in enumerate(scripts, 1):
        print(f"\n[{index}/{len(scripts)}] {script.name}", flush=True)
        # Ignore PYTHONOPTIMIZE and avoid bytecode files in the workspace.
        result = subprocess.run(
            [sys.executable, "-E", "-B", script.name], cwd=directory
        )
        if result.returncode:
            failed.append(script.name)
    print(f"\n{len(scripts) - len(failed)}/{len(scripts)} finite checks passed.")
    if failed:
        raise SystemExit("Failed: " + ", ".join(failed))


if __name__ == "__main__":
    main()
