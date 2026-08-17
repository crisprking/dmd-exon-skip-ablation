# DMD exon-skipping ablation — Kaggle runner
#
# Paste into a Kaggle notebook cell. Clones the repository, verifies the frozen
# inputs, runs the offline pipeline and both test suites, and displays whichever
# release figures are present.
#
# Every step raises on failure. An earlier version ignored return codes and
# verified checksums with a print-only one-liner, so the notebook could announce
# that it was "verifying the frozen inputs" and then carry on past a mismatch.
#
# Kaggle notes:
#   * Internet must be ON in Notebook settings for the clone, and for --clinvar.
#     The core pipeline needs no network once the repository is present.
#   * No GPU, and well under a gigabyte of RAM: the analysis is ~1.5 s of CPU on
#     79 integers with one dependency. Kaggle buys a public "click to reproduce"
#     surface, not capability.

REPO = "https://github.com/USER/dmd-exon-skip-ablation"   # <- set this

import hashlib
import os
import subprocess
import sys

WORK = "/kaggle/working/dmd"


def run(cmd, cwd=None):
    """Run a command, echo its tail, and RAISE on a non-zero exit."""
    p = subprocess.run(cmd, cwd=cwd, shell=isinstance(cmd, str),
                       capture_output=True, text=True)
    if p.stdout:
        print(p.stdout[-4000:])
    if p.stderr:
        print(p.stderr[-2000:], file=sys.stderr)
    if p.returncode:
        raise RuntimeError(f"command failed with exit {p.returncode}: {cmd}")
    return p


def verify_checksums(directory):
    """Check every file listed in SHA256SUMS. Raises on any mismatch."""
    sums = os.path.join(directory, "SHA256SUMS")
    if not os.path.exists(sums):
        raise FileNotFoundError(f"{sums} is missing; cannot verify {directory}")
    bad = []
    for line in open(sums):
        if not line.strip():
            continue
        expected, name = line.split()
        path = os.path.join(directory, name)
        got = hashlib.sha256(open(path, "rb").read()).hexdigest()
        status = "OK" if got == expected else "MISMATCH"
        print(f"  {name}: {status}")
        if status == "MISMATCH":
            bad.append(name)
    if bad:
        raise ValueError(f"checksum mismatch in {directory}: {', '.join(bad)} — "
                         f"do not trust any output from this clone")


if not os.path.isdir(WORK):
    run(f"git clone --depth 1 {REPO} {WORK}")

print("verifying frozen inputs")
verify_checksums(os.path.join(WORK, "inputs"))

archive = os.path.join(WORK, "v0.1.0-clinvar-archive")
if os.path.isdir(archive):
    print("verifying frozen ClinVar evidence")
    verify_checksums(archive)

run([sys.executable, "run_all.py"], cwd=WORK)
run([sys.executable, "test_models.py"], cwd=WORK)
run([sys.executable, "test_docs.py"], cwd=WORK)

# `run_all.py` regenerates the trajectory figure. The ClinVar figure needs the
# live --clinvar analysis, so it appears here only if it was committed to the
# repository or you ran that step yourself.
from IPython.display import Image, display
shown = 0
for fig in ("dmd_rank_trajectory.png", "dmd_model2_reality_check.png"):
    path = os.path.join(WORK, fig)
    if os.path.exists(path):
        print(fig)
        display(Image(path))
        shown += 1
    else:
        print(f"{fig} not present (regenerate with: python run_all.py --clinvar)")
print(f"{shown} figure(s) displayed")

# ---------------------------------------------------------------------------
# To push regenerated outputs back to GitHub, run kaggle_push.py as a SECOND
# cell. It re-verifies the checksums and both suites before pushing, reads the
# token from a Kaggle Secret named GITHUB_TOKEN (never from a cell), derives
# owner/repo from the existing remote, redacts the token from all output, and
# scrubs it from .git/config afterwards -- .git/config ships with notebook
# output, so a token left there is a leaked token.
