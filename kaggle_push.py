# Kaggle -> GitHub push
#
# Paste as a SECOND cell, after kaggle_runner.py has cloned and verified the
# repository. It pushes regenerated outputs back to GitHub from the notebook.
#
# SECURITY — read before running:
#   1. Kaggle notebooks are PUBLIC by default. A token pasted into a cell is a
#      leaked token, permanently, even if you delete the cell afterwards.
#   2. Store the token as a Kaggle Secret: Add-ons -> Secrets -> Add secret,
#      name it GITHUB_TOKEN.
#   3. Use a FINE-GRAINED personal access token scoped to this ONE repository,
#      permission "Contents: read and write", with an expiry date. Not a classic
#      token, and never one with org-wide scope.
#   4. The token is written into the git remote URL, which lands in
#      .git/config inside /kaggle/working. Anyone who downloads your notebook
#      output can read that file, so this cell scrubs the remote at the end.
#
# This cell refuses to push unless the checksums verify and both suites pass:
# pushing outputs generated from an unverified clone would defeat the point of
# checksumming the inputs at all.

import os
import re
import subprocess
import sys

WORK = "/kaggle/working/dmd"
BRANCH = "main"
COMMIT_MESSAGE = "Regenerate outputs from a Kaggle run"


def run(cmd, cwd=WORK, secret=None):
    """Run a command, echo its tail with any secret redacted, raise on failure."""
    p = subprocess.run(cmd, cwd=cwd, shell=isinstance(cmd, str),
                       capture_output=True, text=True)

    def clean(s):
        return s.replace(secret, "***") if secret and s else s

    if p.stdout:
        print(clean(p.stdout)[-3000:])
    if p.stderr:
        print(clean(p.stderr)[-1500:], file=sys.stderr)
    if p.returncode:
        raise RuntimeError(f"command failed with exit {p.returncode}: "
                           f"{clean(str(cmd))}")
    return p


# ---------------------------------------------------------------- preconditions
if not os.path.isdir(os.path.join(WORK, ".git")):
    raise RuntimeError(f"{WORK} is not a git clone; run the first cell.")

print("re-verifying before push")
import hashlib
for directory in ("inputs", "v0.1.0-clinvar-archive"):
    path = os.path.join(WORK, directory)
    if not os.path.isdir(path):
        continue
    for line in open(os.path.join(path, "SHA256SUMS")):
        if not line.strip():
            continue
        expected, name = line.split()
        got = hashlib.sha256(open(os.path.join(path, name), "rb").read()).hexdigest()
        if got != expected:
            raise ValueError(f"{directory}/{name}: checksum mismatch — refusing "
                             f"to push outputs from an unverified clone")
print("  checksums OK")

run([sys.executable, "test_models.py"])
run([sys.executable, "test_docs.py"])
run([sys.executable, "setup_release.py", "--check-only"])

# --------------------------------------------------------------------- identity
from kaggle_secrets import UserSecretsClient

secrets = UserSecretsClient()
token = secrets.get_secret("GITHUB_TOKEN")
if not token or len(token) < 20:
    raise ValueError("GITHUB_TOKEN secret is missing or implausibly short")

# Derive owner/repo from the existing remote rather than retyping it.
origin = run("git remote get-url origin").stdout.strip()
match = re.search(r"github\.com[:/]+([^/]+)/([^/.]+)", origin)
if not match:
    raise ValueError(f"cannot parse a GitHub owner/repo from origin: {origin}")
owner, repo = match.group(1), match.group(2)
print(f"pushing to {owner}/{repo} on {BRANCH}")

run(f'git config user.name "Kaggle notebook"')
run(f'git config user.email "{owner}@users.noreply.github.com"')

# ----------------------------------------------------------------------- commit
run("git add -A")
staged = subprocess.run("git diff --cached --quiet", cwd=WORK, shell=True)
if staged.returncode == 0:
    print("nothing to commit; working tree matches HEAD")
else:
    run(["git", "commit", "-m", COMMIT_MESSAGE])

    # ------------------------------------------------------------------- push
    remote = f"https://x-access-token:{token}@github.com/{owner}/{repo}.git"
    try:
        run(["git", "remote", "set-url", "origin", remote], secret=token)
        run(["git", "push", "origin", f"HEAD:{BRANCH}"], secret=token)
        print(f"pushed to {owner}/{repo}:{BRANCH}")
    finally:
        # Never leave the token in .git/config, which ships with notebook output.
        run(["git", "remote", "set-url", "origin",
             f"https://github.com/{owner}/{repo}.git"], secret=token)
        print("remote scrubbed of credentials")

leaked = open(os.path.join(WORK, ".git", "config")).read()
assert token not in leaked, "TOKEN STILL IN .git/config — revoke it now"
print("verified: no token in .git/config")
