#!/usr/bin/env python3
"""Write grammars/library.json: the grammars that xrate can load and train.

The JBrowse plugin offers these for training, fetching one at a time rather
than bundling them. Membership is decided by running xrate, not by a hand-kept
list: a grammar is in the library if `xrate -g G -x ... -noa ALIGNMENT`
succeeds and the expanded grammar declares a grammar block. That leaves out
alphabet files and chain fragments, which declare no grammar, and the
grammars that fail to load, which doc/grammars.md lists with their causes.

The entry records what is cheap and certain: where the file is, how big it is,
the grammar blocks it declares and the alphabet they use. The plugin works out
each grammar's class and parameters itself, from the file, with the code it
already has for that.

Usage: grammar-library.py [--xrate bin/xrate] [--max-bytes N] [--out FILE]
"""

import argparse
import json
import os
import re
import subprocess
import sys
import tempfile

# The alignment the expansion runs against: macros that walk the tree
# (ancestral_gc.eg) or count columns (site_specific.eg) need one.
ALIGNMENT = "tests/data/tree.stk"

# Above this, a grammar is left out: the plugin fetches these over the
# network, and the three simgenome grammars are 737 kB each of generated
# simulation model, which no one trains.
MAX_BYTES = 409600

NAME = re.compile(r"\(name\s+([^\s()]+)\s*\)")


def blocks(text, tag):
  """The text of each (tag ...) block, by balanced parentheses."""
  out = []
  for match in re.finditer(r"\(" + tag + r"\b", text):
    depth = 0
    for i in range(match.start(), len(text)):
      if text[i] == "(":
        depth += 1
      elif text[i] == ")":
        depth -= 1
        if depth == 0:
          out.append(text[match.start():i + 1])
          break
  return out


def describe(xrate, path, alignment):
  """(grammar names, alphabet names) if xrate loads it, else None."""
  with tempfile.TemporaryDirectory() as tmp:
    expanded = os.path.join(tmp, "expanded.eg")
    try:
      result = subprocess.run(
        [xrate, "-g", path, "-x", expanded, "-noa", alignment],
        capture_output=True, text=True, timeout=300, check=False,
      )
    except subprocess.TimeoutExpired:
      return None, "timed out"
    if result.returncode != 0:
      # xrate writes warnings before the error that stopped it, so report the
      # error line if there is one and the last line otherwise
      lines = [l.strip() for l in result.stderr.splitlines() if l.strip()]
      why = next((l for l in lines if "ERROR" in l), lines[-1] if lines else "failed")
      return None, why[:160]
    if not os.path.exists(expanded):
      return None, "wrote no expanded grammar"
    with open(expanded, encoding="utf-8", errors="replace") as handle:
      text = handle.read()
  grammars = [m.group(1) for b in blocks(text, "grammar") for m in [NAME.search(b)] if m]
  if not blocks(text, "grammar"):
    return None, "declares no grammar block"
  alphabets = [m.group(1) for b in blocks(text, "alphabet") for m in [NAME.search(b)] if m]
  return {"grammars": grammars, "alphabets": alphabets}, None


def main():
  parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
  parser.add_argument("--xrate", default="bin/xrate")
  parser.add_argument("--alignment", default=ALIGNMENT)
  parser.add_argument("--max-bytes", type=int, default=MAX_BYTES)
  parser.add_argument("--out", default="grammars/library.json")
  parser.add_argument("--quiet", action="store_true")
  args = parser.parse_args()

  if not os.access(args.xrate, os.X_OK):
    print(f"{args.xrate} not found or not executable: run 'make' first", file=sys.stderr)
    return 1

  paths = []
  for root, _, files in os.walk("grammars"):
    for name in sorted(files):
      if name.endswith(".eg"):
        paths.append(os.path.join(root, name))
  paths.sort()

  entries = []
  left_out = []
  for path in paths:
    size = os.path.getsize(path)
    if size > args.max_bytes:
      left_out.append((path, f"{size} bytes, over the limit"))
      continue
    described, why = describe(args.xrate, path, args.alignment)
    if described is None:
      left_out.append((path, why))
      continue
    entries.append({
      "path": os.path.relpath(path, "grammars"),
      "bytes": size,
      **described,
    })
    if not args.quiet:
      print(f"  {path}: {', '.join(described['grammars']) or '(unnamed)'}", file=sys.stderr)

  library = {
    "comment": "Written by tests/tools/grammar-library.py. The grammars xrate "
               "loads and expands against an alignment, which the JBrowse plugin "
               "offers for training.",
    "alignment": args.alignment,
    "maxBytes": args.max_bytes,
    "grammars": entries,
  }
  with open(args.out, "w", encoding="utf-8") as handle:
    json.dump(library, handle, indent=1, sort_keys=False)
    handle.write("\n")

  print(f"{args.out}: {len(entries)} grammars, "
        f"{sum(e['bytes'] for e in entries)} bytes; {len(left_out)} left out", file=sys.stderr)
  if not args.quiet:
    for path, why in left_out:
      print(f"  left out {path}: {why}", file=sys.stderr)
  return 0


if __name__ == "__main__":
  sys.exit(main())
