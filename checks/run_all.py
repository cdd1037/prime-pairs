"""Run finite checks in separate Python processes with assertions enabled."""
import argparse
from pathlib import Path
import subprocess
import sys


CORE_PAIRS = ("check_unified_pairs", "check_mixed_terms", "check_composite_pairs",
              "check_product_lines", "check_local_parity", "check_factor_swap")
GROUPS = {
    "mainline": CORE_PAIRS + ("check_joint_sieve",),
    "pairs": CORE_PAIRS + ("check_window_products",
                           "check_shift_monoid", "check_composite_ratios",
                           "check_liouville_bias",
                           "check_shift_ratios", "check_shift_tree",
                           "check_reflection_transfer", "check_unit_support"),
    "sieve": (
        "check_joint_sieve", "check_li_liu", "check_joint_weights", "check_refit",
        "check_prime_rows", "check_triple_regions", "check_factor_pairs",
        "check_five_factors", "check_six_factors", "check_seven_factors",
        "check_full_model", "check_visible_weights",
    ),
    "phases": ("check_hughes_window", "check_large_divisor_phase", "check_large_prime_audit"),
    "models": ("check_joint_obstruction", "audit_joint_checks", "check_growing_moments"),
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("group", nargs="?", choices=GROUPS, help="default: all checks")
    parser.add_argument("-v", "--verbose", action="store_true", help="show all calculations")
    args = parser.parse_args()
    directory = Path(__file__).resolve().parent
    scripts = GROUPS[args.group] if args.group else sorted(
        p.stem for p in directory.glob("*.py") if p.name.startswith(("audit_", "check_"))
    )
    if not scripts:
        raise SystemExit("No check scripts found.")

    failed = []
    for index, name in enumerate(scripts, 1):
        print(f"[{index}/{len(scripts)}] {name}.py", end="\n" if args.verbose else " ", flush=True)
        result = subprocess.run(
            [sys.executable, "-E", "-B", name + ".py"], cwd=directory,
            stdout=None if args.verbose else subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
        )
        if result.returncode:
            failed.append(name)
            print("FAILED")
            if result.stdout:
                print(result.stdout, end="")
        elif not args.verbose:
            print("ok")
    print(f"{len(scripts) - len(failed)}/{len(scripts)} finite checks passed.")
    if failed:
        raise SystemExit("Failed: " + ", ".join(failed))


if __name__ == "__main__":
    main()
