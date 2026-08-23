#!/usr/bin/env bash
# Publish v0.1.0. Run from the repository root.
#
#   ./publish.sh https://github.com/USER/dmd-exon-skip-ablation
#
# Prerequisites: the remote repository must already exist and `git push` must
# already authenticate (SSH key or credential helper). This script does NOT
# create the repository -- it deliberately avoids depending on the `gh` CLI.
#
# Every step fails loudly. A previous version used `git commit || echo "nothing
# to commit"`, which also swallowed a real failure such as an unset git identity
# or a rejecting hook, and `git tag || echo "tag exists"`, which would silently
# keep a v0.1.0 tag pointing at an older commit and then push that.
set -euo pipefail

REPO_URL="${1:?usage: publish.sh https://github.com/USER/REPO}"
TAG="v0.1.0"

echo "==> release gate"
python setup_release.py --check-only

echo "==> repository"
if [ ! -d .git ]; then
  git init -q
  git branch -M main
fi

# Git identity must be set, or the commit below fails in a confusing way.
if ! git config user.email >/dev/null || ! git config user.name >/dev/null; then
  echo "ERROR: git user.name and user.email are not configured." >&2
  echo "       git config user.name 'Your Name'" >&2
  echo "       git config user.email 'you@example.org'" >&2
  exit 1
fi

echo "==> remote"
if git remote get-url origin >/dev/null 2>&1; then
  EXISTING="$(git remote get-url origin)"
  # Compare ignoring a trailing .git and trailing slash.
  norm() { printf '%s' "${1%/}" | sed 's/\.git$//'; }
  if [ "$(norm "$EXISTING")" != "$(norm "$REPO_URL")" ]; then
    echo "ERROR: origin already points to a different repository." >&2
    echo "       origin:   $EXISTING" >&2
    echo "       argument: $REPO_URL" >&2
    echo "       Fix with: git remote set-url origin $REPO_URL" >&2
    exit 1
  fi
else
  git remote add origin "$REPO_URL"
fi

echo "==> commit"
git add -A
if git diff --cached --quiet; then
  echo "    nothing to commit (working tree matches HEAD)"
else
  git commit -m "$TAG: layered targetability model for DMD exon skipping"
fi

echo "==> tag"
if git rev-parse -q --verify "refs/tags/$TAG" >/dev/null; then
  TAG_COMMIT="$(git rev-list -n 1 "$TAG")"
  HEAD_COMMIT="$(git rev-parse HEAD)"
  if [ "$TAG_COMMIT" != "$HEAD_COMMIT" ]; then
    echo "ERROR: $TAG already exists and points to $TAG_COMMIT, not HEAD" >&2
    echo "       ($HEAD_COMMIT). Refusing to push a stale tag." >&2
    echo "       Either bump the version or: git tag -d $TAG" >&2
    exit 1
  fi
  echo "    $TAG already points at HEAD"
else
  git tag -a "$TAG" -m "$TAG — M0-M2 frozen; ClinVar evidence archived"
fi

echo "==> push"
git push -u origin main
git push origin "$TAG"

cat <<'NEXT'

Pushed. Remaining, in order:
  1. Confirm the GitHub Actions run is green (.github/workflows/tests.yml).
  2. Substack: paste SUBSTACK_ARTICLE.md, upload dmd_rank_trajectory.png after
     the M0-M2 section and dmd_model2_reality_check.png after the ClinVar
     section, then publish.
  3. X: post the thread in X_POST.md, attaching dmd_rank_trajectory.png to
     post 1. Never lead with the ClinVar figure.
  4. Freeze M0-M2: git checkout -b m3-patient-reach
  5. Before any registry data arrives, commit the exon-45 hypothesis so its
     timestamp precedes the data:
       git commit --allow-empty -m "M3 pre-registration: exon 45 is predicted to
       rise under patient-frequency weighting relative to its M2 rank of 14/28"
NEXT
