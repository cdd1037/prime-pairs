"""Run the finite checks independently, with assertions enabled."""
import argparse
from pathlib import Path
import subprocess
import sys


# A reading path across the topic groups. Keep the original sieve suite intact.
MAINLINE = ("check_unified_pairs", "check_mixed_terms", "check_composite_pairs",
            "check_product_lines", "check_shared_labels", "check_joint_weights",
            "check_reflection_errors", "check_joint_obstruction", "check_refit")

GROUPS = {
    "sieve": (
        "check_joint_sieve", "check_li_liu", "check_switch_band",
        "check_joint_weights", "check_refit",
        "check_deep_split", "check_prime_rows", "check_triple_regions",
        "check_factor_pairs", "check_five_factors", "check_six_factors",
        "check_seven_factors", "check_full_model", "check_reduced_inputs",
        "check_visible_weights",
    ),
    "pairs": ("check_unified_pairs", "check_mixed_terms", "check_composite_pairs",
              "check_product_lines", "check_shared_labels", "check_reflection_transfer",
              "check_reflection_errors", "check_unit_support"),
    "phases": ("check_hughes_window", "check_phase_split", "check_large_divisor_phase",
               "check_large_prime_audit"),
    "models": ("check_joint_obstruction", "audit_joint_checks", "check_growing_moments"),
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    selections = {"mainline": MAINLINE, **GROUPS}
    parser.add_argument("group", nargs="?", choices=selections, help="default: all checks")
    group = parser.parse_args().group
    directory = Path(__file__).resolve().parent
    if group:
        scripts = [directory / (name + ".py") for name in selections[group]]
    else:
        scripts = sorted(p for p in directory.glob("*.py")
                         if p.name.startswith(("audit_", "check_")))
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
