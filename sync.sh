#!/usr/bin/env bash
## sync.sh -- keep this laptop and GitHub in step on targeting-multiverse-wip (main is never touched).
## Usage:  ./sync.sh                 pull only (get the latest code)
##         ./sync.sh "message"       pull, then commit your code/doc changes with that message and push
## Only R/, tests/, docs/ and top-level *.sh / *.md are ever staged. Outputs (output_*/), data and logs are never committed.
set -euo pipefail
cd "$(dirname "$0")"
BR=targeting-multiverse-wip
[ "$(git branch --show-current)" = "$BR" ] || { echo "STOP: on branch $(git branch --show-current), expected $BR"; exit 1; }

## 1. pull (local edits are stashed and re-applied). git can exit 0 when the re-apply conflicts (audit S6), so check explicitly.
NST0=$(git stash list | wc -l)
git pull --rebase --autostash origin "$BR" || { echo "STOP: pull failed (conflict?). Run 'git status' and send me the output."; exit 1; }
if [ -n "$(git diff --name-only --diff-filter=U)" ]; then echo "STOP: unmerged files after pull:"; git diff --name-only --diff-filter=U; echo "Nothing committed. Send me 'git status'."; exit 1; fi
if [ "$(git stash list | wc -l)" -gt "$NST0" ]; then echo "STOP: your local edits did not re-apply cleanly and were left in 'git stash'. Nothing committed. Send me 'git status' and 'git stash list'."; exit 1; fi

## 2. pull only
if [ $# -eq 0 ]; then echo "SYNC_OK pulled $(git log --oneline -1)"; git status -s | grep -v '^?? output' || true; exit 0; fi

## 3. stage code and docs only
git add -A R tests docs 2>/dev/null || true
for f in *.sh *.md; do [ -e "$f" ] && git add "$f"; done
if git diff --cached --name-only | grep -E '^(output|data|logs)' ; then echo "STOP: outputs or data staged; nothing committed"; git reset -q; exit 1; fi
if git diff --cached | grep -qE '^\+(<<<<<<< |>>>>>>> |=======$)'; then echo "STOP: conflict markers in staged changes; nothing committed"; git reset -q; exit 1; fi
if git diff --cached --quiet; then echo "SYNC_OK nothing to commit; up to date at $(git log --oneline -1)"; exit 0; fi

echo "Committing:"; git diff --cached --name-status
git commit -q -m "$1"
git push -q origin "$BR" || { echo "STOP: push failed. Run './sync.sh' to pull, then retry."; exit 1; }
echo "SYNC_OK pushed $(git log --oneline -1)"
