#!/usr/bin/env python3
"""
ancestral_alleles.py — ancestral allele (INFO/AA) for each ingroup SNP from one or
more outgroup genomes aligned to the ingroup reference.

Input: the ingroup SNP list (CHROM POS REF ALT) and, per outgroup, a table from
  bcftools mpileup -a AD ... | bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t[%AD]\\n'
For each outgroup a base is called when depth >= --min-depth and the majority base
has frequency >= --min-frac (assemblies: depth 1 is enough, see --assembly).
AA is assigned when the informative outgroups agree and the base is the ingroup REF
or ALT. Third alleles, disagreements and uncovered sites stay unpolarised.

Outputs: <out>.aa.tsv (CHROM POS AA, sorted), <out>.summary.tsv, <out>.summary.json
"""
import argparse
import json
from collections import Counter

from demorigin_version import VERSION  # noqa: E402,F401  (single source of the version)


def read_sites(path):
    sites = {}
    order = []
    with open(path) as fh:
        for line in fh:
            c, p, r, a = line.rstrip("\n").split("\t")[:4]
            if len(r) == 1 and len(a) == 1:
                sites[(c, int(p))] = (r.upper(), a.upper())
                order.append((c, int(p)))
    return sites, order


def call_outgroup(path, min_depth, min_frac):
    calls, stats = {}, Counter()
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 5:
                continue
            c, p, ref, alt, ad = f[0], int(f[1]), f[2].upper(), f[3], f[4]
            alleles = [ref] + [x.upper() for x in alt.split(",")]
            try:
                depth = [int(x) for x in ad.split(",")]
            except ValueError:
                stats["no_ad"] += 1
                continue
            tot = sum(depth)
            stats["covered"] += tot > 0
            if tot < min_depth:
                stats["low_depth"] += 1
                continue
            k = max(range(len(depth)), key=lambda i: depth[i])
            base = alleles[k] if k < len(alleles) else "<*>"
            if base in ("<*>", "N") or depth[k] / tot < min_frac:
                stats["ambiguous"] += 1
                continue
            calls[(c, p)] = base
            stats["called"] += 1
    return calls, stats


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sites", required=True)
    ap.add_argument("--pileup", nargs="+", required=True, help="name=path[:assembly|reads] per outgroup")
    ap.add_argument("--min-depth", type=int, default=3, help="min depth for read-based outgroups")
    ap.add_argument("--min-frac", type=float, default=0.9, help="min majority-base frequency")
    ap.add_argument("--out", required=True)
    ap.add_argument("--version", action="version", version=VERSION)
    a = ap.parse_args()

    sites, order = read_sites(a.sites)
    per = {}
    rows = []
    for spec in a.pileup:
        name, rest = spec.split("=", 1)
        path, _, kind = rest.partition(":")
        kind = kind or "reads"
        md = 1 if kind == "assembly" else a.min_depth
        calls, st = call_outgroup(path, md, a.min_frac)
        per[name] = calls
        on_snp = {k: v for k, v in calls.items() if k in sites}
        match = sum(1 for k, v in on_snp.items() if v in sites[k])
        rows.append({"outgroup": name, "type": kind, "snps": len(sites),
                     "covered": st["covered"], "called": len(on_snp),
                     "called_frac": round(len(on_snp) / max(len(sites), 1), 4),
                     "matches_ref_or_alt": match, "third_allele": len(on_snp) - match,
                     "low_depth": st["low_depth"], "ambiguous": st["ambiguous"]})

    aa, outcome = {}, Counter()
    for k in order:
        r, alt = sites[k]
        bases = [per[n][k] for n in per if k in per[n]]
        if not bases:
            outcome["no_outgroup_call"] += 1
            continue
        if len(set(bases)) > 1:
            outcome["outgroups_disagree"] += 1
            continue
        b = bases[0]
        if b not in (r, alt):
            outcome["third_allele"] += 1
            continue
        aa[k] = b
        outcome["aa_is_ref" if b == r else "aa_is_alt"] += 1
    with open(a.out + ".aa.tsv", "w") as fh:
        for k in order:
            if k in aa:
                fh.write(f"{k[0]}\t{k[1]}\t{aa[k]}\n")
    summ = {"version": VERSION, "snps": len(sites), "polarised": len(aa),
            "polarised_frac": round(len(aa) / max(len(sites), 1), 4), "outcomes": dict(outcome),
            "per_outgroup": rows,
            "note": ("AA = ALT means the ingroup reference carries the derived allele at that site. "
                     "A high third-allele rate means the outgroup is too divergent or poorly aligned.")}
    with open(a.out + ".summary.json", "w") as fh:
        json.dump(summ, fh, indent=2)
    cols = list(rows[0]) if rows else []
    with open(a.out + ".summary.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
        fh.write(f"ALL\tconsensus\t{len(sites)}\t\t{len(aa)}\t{summ['polarised_frac']}\t\t"
                 f"{outcome['third_allele']}\t\t{outcome['outgroups_disagree']}\n")
    print(json.dumps({k: summ[k] for k in ("snps", "polarised", "polarised_frac", "outcomes")}))


if __name__ == "__main__":
    main()
