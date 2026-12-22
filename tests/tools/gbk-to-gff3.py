#!/usr/bin/env python3
"""Write the CDS features of a GenBank record as GFF3.

The aligner reads CDS rows to make its gap penalties frame-aware: a gap inside
a coding sequence costs less at a codon boundary than out of frame. It needs
the ranges and the strand and nothing else, so that is what this writes.

A CDS whose location is a join() becomes one GFF3 row per span, all sharing a
Name, which is how a spliced CDS and a ribosomal slippage are written; the
aligner groups them back into one CDS by that Name.

Usage: gbk-to-gff3.py <record.gbk> [more.gbk ...]
       gbk-to-gff3.py --out-dir DIR <record.gbk> [more.gbk ...]
"""

import argparse
import os
import re
import sys

LOCATION = re.compile(r"^\s{5}CDS\s+(.*)$")
CONTINUATION = re.compile(r"^\s{21}([^/].*)$")
QUALIFIER = re.compile(r'^\s{21}/([^=]+)=(.*)$')
SPAN = re.compile(r"^<?(\d+)\.\.>?(\d+)$")


def spans(location):
  """(begin, end, strand) for each span of a GenBank location, 1-based inclusive."""
  text = location.replace(" ", "")
  strand = "+"
  while True:
    if text.startswith("complement(") and text.endswith(")"):
      strand = "-" if strand == "+" else "+"
      text = text[len("complement("):-1]
    elif text.startswith("join(") and text.endswith(")"):
      text = text[len("join("):-1]
    elif text.startswith("order(") and text.endswith(")"):
      text = text[len("order("):-1]
    else:
      break
  out = []
  for part in text.split(","):
    if not part:
      continue
    if part.startswith("complement("):
      # a span of its own strand inside a join
      inner = part[len("complement("):-1]
      match = SPAN.match(inner) or re.match(r"^<?(\d+)$", inner)
      if match:
        begin = int(match.group(1))
        end = int(match.group(2)) if match.lastindex and match.lastindex > 1 else begin
        out.append((begin, end, "-" if strand == "+" else "+"))
      continue
    match = SPAN.match(part)
    if match:
      out.append((int(match.group(1)), int(match.group(2)), strand))
      continue
    single = re.match(r"^<?>?(\d+)$", part)
    if single:
      position = int(single.group(1))
      out.append((position, position, strand))
  return out


def features(path):
  """Each CDS of the record: (name, [(begin, end, strand), ...])."""
  seqid = None
  out = []
  location = None
  qualifiers = {}
  key = None

  def flush():
    if location is None:
      return
    name = (
      qualifiers.get("gene")
      or qualifiers.get("locus_tag")
      or qualifiers.get("product")
      or f"CDS_{len(out) + 1}"
    )
    out.append((name, spans(location)))

  with open(path, encoding="utf-8") as handle:
    for line in handle:
      line = line.rstrip("\n")
      if line.startswith("VERSION"):
        seqid = line.split()[1] if len(line.split()) > 1 else None
      if line.startswith("ORIGIN"):
        break
      match = LOCATION.match(line)
      if match:
        flush()
        location, qualifiers, key = match.group(1), {}, None
        continue
      if location is None:
        continue
      # a new feature of another kind ends this CDS
      if re.match(r"^\s{5}\S", line):
        flush()
        location, qualifiers, key = None, {}, None
        continue
      qualifier = QUALIFIER.match(line)
      if qualifier:
        key = qualifier.group(1)
        qualifiers[key] = qualifier.group(2).strip('"')
        continue
      continuation = CONTINUATION.match(line)
      if continuation and key is None:
        # the location wrapped onto the next line
        location += continuation.group(1)
      elif continuation and key is not None:
        qualifiers[key] = (qualifiers[key] + " " + continuation.group(1).strip('"')).strip()
  flush()
  return seqid, out


def gff3(seqid, cdses):
  """GFF3 rows for the CDSes.

  Each CDS gets its own ID, and the spans of a join() share it, because GFF3
  writes a feature with several locations as rows sharing an ID. Name is the
  gene, which several CDSes may share: the products of RNA editing, or an
  ORF1a inside an ORF1ab. A reader that grouped by Name would run one CDS's
  reading frame on into the next.
  """
  lines = ["##gff-version 3"]
  for index, (name, parts) in enumerate(cdses, start=1):
    identifier = f"cds-{index}-{name}"
    for begin, end, strand in parts:
      lines.append(
        "\t".join(
          [
            seqid or "unknown",
            "GenBank",
            "CDS",
            str(begin),
            str(end),
            ".",
            strand,
            "0",
            f"ID={identifier};Name={name}",
          ]
        )
      )
  return "\n".join(lines) + "\n"


def main():
  parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
  parser.add_argument("records", nargs="+")
  parser.add_argument("--out-dir", help="write NAME.gff3 beside each record instead of to standard output")
  args = parser.parse_args()

  for path in args.records:
    seqid, cdses = features(path)
    if not cdses:
      print(f"{path}: no CDS features", file=sys.stderr)
    text = gff3(seqid, cdses)
    if args.out_dir:
      os.makedirs(args.out_dir, exist_ok=True)
      name = os.path.splitext(os.path.basename(path))[0] + ".gff3"
      with open(os.path.join(args.out_dir, name), "w", encoding="utf-8") as handle:
        handle.write(text)
      spans_total = sum(len(parts) for _, parts in cdses)
      print(f"{name}: {len(cdses)} CDS, {spans_total} spans", file=sys.stderr)
    else:
      sys.stdout.write(text)


if __name__ == "__main__":
  main()
