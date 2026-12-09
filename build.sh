#!/usr/bin/env bash
# Rebuild the site in place, from the checkouts inside this folder, left out of its git (run from this folder).
# The generator, codemap.py, is not public: set CODEMAP to its path.
# The C is read from git at the mapped commits (--from-commits), and the Python column from pycosmolike's legacy
# branch as committed (--twin-ref legacy), and the object-oriented version from its main branch as committed (--new,
# --new-ref main, --new-kind code), never from a working tree; the package's pages link to its lines on GitHub at the
# commit main names (--new-url). The package's _translated/ folder (the translation's code it still runs) is left out
# (--exclude). Pages of an earlier build that this one no longer writes are removed (--prune-stale).
cd "$(dirname "$0")"
if [ -z "${CODEMAP:-}" ] || [ ! -f "$CODEMAP" ]; then
  echo "build.sh: set CODEMAP to the path of codemap.py (the generator, not public)" >&2
  exit 1
fi
python3 "$CODEMAP" --lang c \
  --root cocoa-cosmolike-core --out . --notes notes --reviews reviews \
  --title "pycosmolike and CosmoLike (cocoa-cosmolike-core 3ab49b0, cocoa_roman_real 0559522)" \
  --url https://github.com/CosmoLike/cocoa-cosmolike-core --ref 3ab49b0 --from-commits \
  --extra "roman_real=cocoa_roman_real,https://github.com/CosmoLike/cocoa_roman_real,0559522" \
  --exclude '.claude' --exclude 'future_port_unfinished' --exclude 'dev_scripts' \
  --exclude 'cosmolike_notebook_utils' --exclude 'log.c' --exclude 'cocoa_*.py' \
  --exclude 'roman_real/tests' --exclude 'roman_real/scripts' --exclude 'roman_real/emulators' \
  --exclude 'roman_real/EXAMPLE_*' --exclude 'roman_real/data' --exclude 'roman_real/chains' \
  --exclude 'roman_real/example_chains' \
  --pages "notation=The papers' notation|The symbols and key equations of Krause & Eifler (2017) and Fang et al. (2020a, b), and where the papers write the same quantity differently" \
  --pages "design=The package's design|pycosmolike, CosmoLike's core in Python as a pip-installable package: why it departs from the C's structure, its parts, one run, what it covers, and how it was checked" \
  --twin pycosmolike/pycosmolike/legacy --twin-ref legacy --twin-label "Python version (pycosmolike, legacy)" \
  --new pycosmolike/pycosmolike --new-path pycosmolike --new-ref main --new-kind code --exclude '_translated' --replaced-by \
  --new-label "pycosmolike" --new-url https://github.com/kailicao/pycosmolike --prune-stale \
  --docs .claude/skills/cosmolike-dev \
  --suspected --questions-heading "Questions for the developers" \
  --banner "This site is under development and contains unvetted AI-generated content. It is not part of CosmoLike's official documentation; please refer to <a href='https://github.com/CosmoLike'>CosmoLike's repositories</a>. The code is by its authors, under the MIT License (this site's LICENSE file)." \
  "$@"
