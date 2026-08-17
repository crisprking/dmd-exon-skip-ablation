#!/usr/bin/env python
"""Fill the four release placeholders, then verify the repository is publishable.

    python setup_release.py --name "Ada Lovelace" --email ada@example.org \
        --affiliation "Somewhere University" --orcid 0000-0000-0000-0000 \
        --repo-url https://github.com/USER/dmd-exon-skip-ablation

Writes LICENSE, CITATION.cff and the article's code link, then runs the full
release gate: checksums, offline pipeline, both test suites, CRLF scan. Exits
non-zero if anything fails, so it can be the last thing you run before tagging.
"""
import argparse
import hashlib
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def fill(name, email, affiliation, orcid, repo_url):
    """Replace every TODO/placeholder. Returns the list of files changed."""
    changed = []

    lic = os.path.join(HERE, 'LICENSE')
    text = open(lic).read()
    # Match a copyright line whose year is not already followed by a holder.
    # An earlier lookahead of (?!\s+\S) also rejected the end-of-line case, so
    # the name was silently never inserted -- caught only by a full rehearsal.
    updated = re.sub(r'(?m)^Copyright \(c\) (\d{4})\s*$',
                     lambda m: f'Copyright (c) {m.group(1)} {name}', text)
    if updated != text:
        open(lic, 'w').write(updated)
        changed.append('LICENSE')

    cit = os.path.join(HERE, 'CITATION.cff')
    text = open(cit).read()
    given, _, family = name.partition(' ')
    updated = text
    updated = re.sub(r'- given-names: "TODO".*', f'- given-names: "{given}"', updated)
    updated = re.sub(r'family-names: "TODO"', f'family-names: "{family or given}"', updated)
    updated = re.sub(r'affiliation: "TODO"', f'affiliation: "{affiliation}"', updated)
    updated = re.sub(r'repository-code: "TODO".*', f'repository-code: "{repo_url}"', updated)
    if orcid:
        # The template ships a placeholder ORCID URL, not the literal TODO.
        digits = orcid.rsplit('/', 1)[-1]
        updated = re.sub(r'orcid: "[^"]*"', f'orcid: "https://orcid.org/{digits}"',
                         updated)
    if email:
        updated = re.sub(r'email: "?TODO"?', f'email: "{email}"', updated)
    if updated != text:
        open(cit, 'w').write(updated)
        changed.append('CITATION.cff')

    art = os.path.join(HERE, 'SUBSTACK_ARTICLE.md')
    text = open(art).read()
    updated = text.replace('`dmd-exon-skip-ablation` *(link)*', f'<{repo_url}>')
    if updated != text:
        open(art, 'w').write(updated)
        changed.append('SUBSTACK_ARTICLE.md')

    return changed


def gate():
    """Run the full release gate. Returns a list of failures (empty = ready)."""
    failures = []

    for directory in ('inputs', 'v0.1.0-clinvar-archive'):
        path = os.path.join(HERE, directory)
        if not os.path.isdir(path):
            failures.append(f'{directory}/ is missing')
            continue
        for line in open(os.path.join(path, 'SHA256SUMS')):
            if not line.strip():
                continue
            expected, name = line.split()
            got = hashlib.sha256(open(os.path.join(path, name), 'rb').read()).hexdigest()
            if got != expected:
                failures.append(f'{directory}/{name}: checksum mismatch')

    # the pipeline must run with no network
    guard = os.path.join(HERE, '_offline_check.py')
    open(guard, 'w').write(
        "import socket, sys, runpy\n"
        "def deny(self, *a, **k):\n"
        "    raise OSError('outbound network blocked for the release gate')\n"
        "socket.socket.connect = deny\n"
        "socket.create_connection = deny\n"
        "sys.argv = ['run_all.py']\n"
        "runpy.run_path('run_all.py', run_name='__main__')\n")
    try:
        done = subprocess.run([sys.executable, guard], cwd=HERE,
                              capture_output=True, text=True)
        if done.returncode != 0:
            failures.append(f'run_all.py failed offline:\n{done.stderr[-600:]}')
    finally:
        os.remove(guard)

    for suite in ('test_models.py', 'test_docs.py'):
        done = subprocess.run([sys.executable, suite], cwd=HERE,
                              capture_output=True, text=True)
        tail = done.stdout.strip().splitlines()[-1] if done.stdout.strip() else '(no output)'
        if done.returncode != 0:
            failures.append(f'{suite}: {tail}')
        else:
            print(f'  {suite}: {tail}')

    for root, dirs, files in os.walk(HERE):
        dirs[:] = [d for d in dirs if d not in ('__pycache__', '.git', 'cache')]
        for name in files:
            if name.endswith(('.png', '.pyc')):
                continue
            if b'\r\n' in open(os.path.join(root, name), 'rb').read():
                failures.append(f'{os.path.relpath(os.path.join(root, name), HERE)}: CRLF')

    # Internal artifact placeholders never render on GitHub. The gate reported
    # READY with a {{artifact:...}} lead figure in the README, so a reader would
    # have opened the repository to a broken image.
    for name in ('README.md', 'RESEARCH_PLAN.md', 'RELEASE_READINESS.md',
                 'SUBSTACK_ARTICLE.md', 'X_POST.md'):
        text = open(os.path.join(HERE, name)).read()
        # Flag only markers carrying a real id. Prose that documents the syntax
        # (as RELEASE_READINESS.md does) is not a live reference, and an earlier
        # version failed the gate on its own explanation of the problem.
        live = re.findall(r'\{\{artifact:[A-Za-z0-9_-]{8,}\}\}', text)
        if live:
            failures.append(f'{name} contains {len(live)} internal artifact '
                            f'placeholder(s) that will not render on GitHub: '
                            f'{live[0][:48]}')
        for alt, target in re.findall(r'!\[([^\]]*)\]\(([^)]+)\)', text):
            if target.startswith(('http://', 'https://')):
                continue
            if not os.path.exists(os.path.join(HERE, target)):
                failures.append(f'{name} embeds a missing image: {target}')
            if not alt.strip():
                failures.append(f'{name} embeds {target} with no alt text')

    remaining = []
    for name in ('CITATION.cff', 'LICENSE', 'SUBSTACK_ARTICLE.md', 'README.md'):
        text = open(os.path.join(HERE, name)).read()
        if 'TODO' in text or '*(link)*' in text:
            remaining.append(name)
    if remaining:
        failures.append(f'placeholders remain in: {", ".join(remaining)}')

    # Placeholders that are not the word TODO, and so slipped through above.
    lic = open(os.path.join(HERE, 'LICENSE')).read()
    if re.search(r'(?m)^Copyright \(c\) \d{4}\s*$', lic):
        failures.append('LICENSE has a year but no copyright holder')
    cit = open(os.path.join(HERE, 'CITATION.cff')).read()
    if '0000-0000-0000-0000' in cit:
        failures.append('CITATION.cff still carries the template ORCID')
    if re.search(r'repository-code: "(TODO|)"', cit):
        failures.append('CITATION.cff has no repository URL')

    return failures


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--name', help='author name for LICENSE and CITATION.cff')
    ap.add_argument('--email', default='')
    ap.add_argument('--affiliation', default='')
    ap.add_argument('--orcid', default='')
    ap.add_argument('--repo-url', help='https://github.com/USER/REPO')
    ap.add_argument('--check-only', action='store_true',
                    help='run the release gate without editing anything')
    args = ap.parse_args()

    if not args.check_only:
        if not (args.name and args.repo_url):
            ap.error('--name and --repo-url are required unless --check-only')
        changed = fill(args.name, args.email, args.affiliation, args.orcid,
                       args.repo_url)
        print('filled:', ', '.join(changed) if changed else 'nothing (already set)')

    print('release gate:')
    failures = gate()
    if failures:
        print('\nNOT READY:')
        for f in failures:
            print(f'  - {f}')
        sys.exit(1)
    print('\nREADY. Next: git init && git add -A && git commit && git tag v0.1.0')


if __name__ == '__main__':
    main()
