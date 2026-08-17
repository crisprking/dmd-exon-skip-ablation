#!/usr/bin/env bash
# One-shot publish for dmd-exon-skip-ablation v0.1.0.
#
#   ./go.sh "Your Name" you@example.org "Your Institution" \
#           0000-0000-0000-0000 https://github.com/YOURUSER/dmd-exon-skip-ablation
#
# Runs: manifest verify -> fill metadata -> release gate -> git init/commit/tag
# -> push. Stops at the first failure. Create the empty GitHub repo first.
set -euo pipefail

NAME="${1:?usage: go.sh NAME EMAIL AFFILIATION ORCID REPO_URL}"
EMAIL="${2:?missing EMAIL}"
AFFIL="${3:?missing AFFILIATION}"
ORCID="${4:?missing ORCID}"
REPO="${5:?missing REPO_URL}"

echo "==> verifying package integrity"
# setup_release.py rewrites LICENSE, CITATION.cff and SUBSTACK_ARTICLE.md, so a
# mismatch in those three is expected once the metadata has been filled. Anything
# else means the package was altered and must not be published.
python - <<'PYVERIFY'
import hashlib, os, sys
FILLABLE = {"LICENSE", "CITATION.cff", "SUBSTACK_ARTICLE.md"}
filled, altered, missing = [], [], []
for line in open("MANIFEST.sha256"):
    if not line.strip():
        continue
    expected, name = line.split()
    if name == "MANIFEST.sha256":
        continue
    if not os.path.exists(name):
        missing.append(name)
        continue
    if hashlib.sha256(open(name, "rb").read()).hexdigest() != expected:
        (filled if name in FILLABLE else altered).append(name)
if missing:
    print("    MISSING: " + ", ".join(missing))
if altered:
    print("    ALTERED (not publishable): " + ", ".join(altered))
if missing or altered:
    sys.exit(1)
if filled:
    print("    metadata already filled: " + ", ".join(sorted(filled)))
print("    all other files match MANIFEST.sha256")
PYVERIFY

echo "==> filling metadata and running the release gate"
python setup_release.py --name "$NAME" --email "$EMAIL" \
  --affiliation "$AFFIL" --orcid "$ORCID" --repo-url "$REPO"

echo "==> configuring git identity"
# init must come first: `git config --local` outside a repository is a fatal error.
if [ ! -d .git ]; then
  git init -q
  git branch -M main
fi
git config user.name "$NAME"
git config user.email "$EMAIL"

echo "==> publishing"
./publish.sh "$REPO"
