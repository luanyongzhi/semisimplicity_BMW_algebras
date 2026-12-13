"""Run the proof certificates with sage -python -B run_all.py."""
from pathlib import Path
import subprocess
import sys
from sage.version import version

ROOT = Path(__file__).resolve().parent
CHECKS = (
    ("3", "verify_E_columns.py"),
    ("7.1", "verify_F4_mixed.py"),
    ("7.1", "verify_F4_column.py"),
    ("8.1", "h3_diamond.py"),
    ("8.1", "h3_gram.py"),
    ("9.6", "verify_H4_singletons.py"),
    ("9.6, 9.7", "verify_H4_frames.py"),
    ("3, 9.8", "verify_odd_edges.py"),
    ("9.2, 9.3", "verify_H4_frame_det.py"),
    ("9.4", "verify_H4_column.py"),
)


def main():
    if not __debug__:
        raise SystemExit("Assertions must be enabled. Remove -O and unset PYTHONOPTIMIZE.")
    print("SageMath", version, " / Python", sys.version, flush=True)
    for refs, filename in CHECKS:
        print(f"\n[{refs}] {filename}", flush=True)
        subprocess.run([sys.executable, "-B", "-u", str(ROOT / filename)],
                       cwd=ROOT, check=True)
    print("\nAll proof certificates passed.")


if __name__ == "__main__":
    main()
