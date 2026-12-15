#!/usr/bin/env python3
"""Check that a supplied BAM/CRAM or GVCF was made against --reference (contig names and lengths).

  check_contigs.py --fai reference.fa.fai --sam-header header.sam  --label SAMPLE
  check_contigs.py --fai reference.fa.fai --vcf-header header.vcf  --label SAMPLE

A different genome build otherwise fails hours later inside GATK with an obscure error or, if contig
names coincide but sequences differ (a re-scaffolded assembly), gives wrong genotypes without any
error. Exits 1 with the differences listed; contigs the file lacks entirely are allowed only with
--allow-subset (a GVCF always covers every reference contig; a BAM header lists them all too).
"""
import argparse
import re
import sys

from demorigin_version import VERSION  # noqa: E402


def read_fai(path):
    out = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 2:
                out[f[0]] = int(f[1])
    return out


def sam_contigs(path):
    out = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("@SQ"):
                tags = dict(t.split(":", 1) for t in line.rstrip("\n").split("\t")[1:] if ":" in t)
                if "SN" in tags and "LN" in tags:
                    out[tags["SN"]] = int(tags["LN"])
    return out


def vcf_contigs(path):
    out = {}
    pat = re.compile(r"##contig=<(.*)>")
    with open(path) as fh:
        for line in fh:
            m = pat.match(line.strip())
            if m:
                fields = dict(kv.split("=", 1) for kv in re.split(r",(?=\w+=)", m.group(1)) if "=" in kv)
                if "ID" in fields:
                    out[fields["ID"]] = int(fields["length"]) if fields.get("length", "").isdigit() else None
    return out


def compare(ref, got, allow_subset=False):
    """Problems as text lines (empty = compatible)."""
    if not got:
        return ["the file declares no contigs (no @SQ / ##contig lines), so it cannot be checked or used"]
    probs = []
    unknown = [c for c in got if c not in ref]
    if unknown:
        probs.append(f"{len(unknown)} contig(s) not in the reference: " + ", ".join(unknown[:5])
                     + ("…" if len(unknown) > 5 else ""))
    diff = [(c, got[c], ref[c]) for c in got if c in ref and got[c] is not None and got[c] != ref[c]]
    if diff:
        probs.append(f"{len(diff)} contig(s) differ in length: "
                     + ", ".join(f"{c} {g:,} vs {r:,} bp" for c, g, r in diff[:5]) + ("…" if len(diff) > 5 else ""))
    missing = [c for c in ref if c not in got]
    if missing and not allow_subset:
        probs.append(f"{len(missing)} reference contig(s) missing from the file: " + ", ".join(missing[:5])
                     + ("…" if len(missing) > 5 else ""))
    return probs


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fai", required=True)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--sam-header")
    g.add_argument("--vcf-header")
    ap.add_argument("--label", default="input")
    ap.add_argument("--allow-subset", action="store_true")
    ap.add_argument("--version", action="version", version=VERSION)
    a = ap.parse_args()
    ref = read_fai(a.fai)
    got = sam_contigs(a.sam_header) if a.sam_header else vcf_contigs(a.vcf_header)
    probs = compare(ref, got, a.allow_subset)
    if probs:
        kind = "BAM/CRAM" if a.sam_header else "GVCF"
        sys.exit(f"ERROR: {a.label}: the supplied {kind} was not made against --reference "
                 f"({len(ref)} contigs):\n  - " + "\n  - ".join(probs)
                 + "\nRe-align/re-call it against this reference, or give the reference it was made with.")
    print(f"{a.label}: {len(got)} contigs match the reference", file=sys.stderr)


if __name__ == "__main__":
    main()
