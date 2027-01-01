#!/usr/bin/env python3
"""Build demorigin input tables from a folder of sequencing files and a metadata spreadsheet.

Three jobs, one per subcommand:

  reads   FASTQ / BAM / CRAM / GVCF files + metadata  ->  samplesheet for --input
          (one row per sequencing unit; lanes and read pairs are found from the file names)
  vcf     an existing population VCF + metadata       ->  popmap for --popmap and sample_years for --sample_years
  check   an existing samplesheet                     ->  the same checks the pipeline makes, before you launch it

Both building commands can also write --pop_coords (population centres from the specimens' coordinates)
and --sample_coords. The output format follows the extension: .tsv is tab-separated, anything else CSV;
the pipeline reads either.

The metadata table (CSV, TSV or tab-separated .txt) needs a sample column and a population column. Common
names are recognised (sample / sample_id / specimen / voucher ..., population / pop / group / region ...);
name others with --sample-col / --pop-col. Optional columns: year (or a collection date: the 4-digit year
is taken from it), is_historical, latitude, longitude, library.

Examples
  make_samplesheet.py reads --reads raw_reads/ --metadata specimens.csv --out samplesheet.tsv \\
      --pop-coords pop_coords.csv
  make_samplesheet.py vcf --vcf calls.vcf.gz --metadata specimens.csv --popmap popmap.txt \\
      --sample-years sample_years.csv --pop-coords pop_coords.csv
  make_samplesheet.py check samplesheet.tsv

Only the Python standard library is needed (Python >= 3.8).
"""
import argparse
import csv
import gzip
import math
import os
import re
import sys
from collections import Counter, OrderedDict, defaultdict

COLUMNS = ["sample", "population", "fastq_1", "fastq_2", "bam", "is_historical", "year", "library", "gvcf", "ploidy"]
NAME_OK = re.compile(r"^[A-Za-z0-9_.-]+$")
POP_OK = re.compile(r"^[A-Za-z][A-Za-z0-9_]*$")          # population names also go into model files, which take no others
FASTQ = re.compile(r"\.f(ast)?q(\.gz)?$", re.I)
BAM = re.compile(r"\.(bam|cram)$", re.I)
GVCF = re.compile(r"\.g\.?vcf\.gz$", re.I)
# read-number token just before the extension, optionally followed by Illumina's _001 chunk number
MATE = re.compile(r"^(?P<stem>.+?)[._-](?:R(?P<r>[12])|(?P<n>[12]))(?P<tail>[._-]\d{3})?$", re.I)
ILLUMINA_TAIL = re.compile(r"([._-]S\d+)?([._-]L\d{3})?$", re.I)

ALIASES = {
    "sample": ["sample", "sample_id", "sampleid", "sample_name", "specimen", "specimen_id", "voucher", "accession",
               "id", "name", "isolate", "strain"],
    "population": ["population", "pop", "population_id", "group", "cluster", "region", "deme"],
    "year": ["year", "collection_year", "year_collected", "collection_date", "date_collected", "date", "collected"],
    "is_historical": ["is_historical", "historical", "museum", "is_museum", "herbarium"],
    "latitude": ["latitude", "lat", "decimal_latitude", "decimallatitude", "y"],
    "longitude": ["longitude", "lon", "long", "lng", "decimal_longitude", "decimallongitude", "x"],
    "library": ["library", "library_id", "lib", "library_name"],
    "ploidy": ["ploidy", "sample_ploidy", "ploidy_level"],
}
TRUE = {"true", "t", "yes", "y", "1", "historical", "museum"}
FALSE = {"false", "f", "no", "n", "0", "modern", "fresh"}
NA = {"", "na", "n/a", "nan", "none", "null", "-", "?", "unknown"}


class Problems:
    """Collects errors (stop) and warnings (go on) so the user sees all of them at once."""

    def __init__(self):
        self.errors, self.warnings = [], []

    def error(self, msg):
        self.errors.append(msg)

    def warn(self, msg):
        self.warnings.append(msg)

    def report(self, stream=sys.stderr, limit=15):
        for kind, items in (("warning", self.warnings), ("ERROR", self.errors)):
            for m in items[:limit]:
                print(f"  {kind}: {m}", file=stream)
            if len(items) > limit:
                print(f"  ... and {len(items) - limit} more {kind.lower()}s", file=stream)
        return not self.errors


# ---------------------------------------------------------------- tables

def sniff_reader(path):
    """Rows of a CSV / TSV as dicts with lower-cased, stripped header names."""
    if not os.path.isfile(path):
        sys.exit(f"{path}: file not found")
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", newline="", encoding="utf-8-sig") as fh:
        text = fh.read()
    lines = [ln for ln in text.splitlines() if ln.strip() and not ln.lstrip().startswith("#")]
    if not lines:
        sys.exit(f"{path}: empty")
    head = lines[0]
    delim = "\t" if head.count("\t") >= max(1, head.count(",")) else ("," if "," in head else None)
    if delim is None:
        delim = ";" if ";" in head else "\t"
    rd = csv.reader(lines, delimiter=delim)
    rows = list(rd)
    header = [re.sub(r"[\s-]+", "_", h.strip().lower()) for h in rows[0]]
    out = []
    for r in rows[1:]:
        r = [c.strip() for c in r] + [""] * (len(header) - len(r))
        out.append(dict(zip(header, r)))
    return header, out


def write_table(path, header, rows):
    delim = "\t" if str(path).lower().endswith((".tsv", ".txt")) else ","
    d = os.path.dirname(os.path.abspath(path))
    os.makedirs(d, exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter=delim, lineterminator="\n")
        if header:
            w.writerow(header)
        for r in rows:
            w.writerow(["" if r.get(c) is None else r.get(c) for c in header] if isinstance(r, dict) else r)


def pick_column(header, field, given=None):
    if given:
        g = re.sub(r"[\s-]+", "_", given.strip().lower())
        if g not in header:
            sys.exit(f"metadata: no column '{given}' (columns: {', '.join(header)})")
        return g
    for a in ALIASES[field]:
        if a in header:
            return a
    return None


def parse_year(v):
    if v is None or v.strip().lower() in NA:
        return None
    m = re.search(r"(?<!\d)(1[0-9]{3}|20[0-9]{2})(?!\d)", v)
    return int(m.group(1)) if m else "bad"


def parse_bool(v):
    if v is None or v.strip().lower() in NA:
        return None
    s = v.strip().lower()
    return True if s in TRUE else False if s in FALSE else "bad"


def parse_coord(v, lo, hi):
    if v is None or v.strip().lower() in NA:
        return None
    try:
        x = float(v.replace("°", "").strip())
    except ValueError:
        return "bad"
    return x if lo <= x <= hi else "bad"


def clean_pop(s):
    """A population name the models can hold: letters, digits and _, starting with a letter."""
    s = re.sub(r"[^A-Za-z0-9_]+", "_", s.strip()).strip("_")
    return s if not s or s[0].isalpha() else "pop" + s


def clean_name(s):
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", s.strip()).strip("_")


def load_metadata(paths, a, prob):
    """One or more metadata tables, merged (a sample in two tables must agree on its population)."""
    if isinstance(paths, str):
        paths = [paths]
    meta = OrderedDict()
    for path in paths:
        for s, rec in load_one_metadata(path, a, prob).items():
            if s in meta:
                if meta[s]["population"] != rec["population"]:
                    prob.error(f"metadata: sample {s} is in two populations ({meta[s]['population']}, "
                               f"{rec['population']})")
                continue
            meta[s] = rec
    return meta


def load_one_metadata(path, a, prob):
    """sample -> dict(population, year, is_historical, latitude, longitude, library, raw_name, aliases)."""
    header, rows = sniff_reader(path)
    given = {"sample": a.sample_col, "population": a.pop_col, "year": a.year_col}
    cols = {f: pick_column(header, f, given.get(f)) for f in ALIASES}
    # a column claimed for one field is not reused by another ('id' as sample, 'x'/'y' as coordinates)
    if cols["latitude"] == "y" and cols["longitude"] != "x":
        cols["latitude"] = None
    if cols["longitude"] == "x" and cols["latitude"] != "y":
        cols["longitude"] = None
    if not cols["sample"]:
        sys.exit(f"metadata: no sample column found (columns: {', '.join(header)}); name it with --sample-col")
    if not cols["population"]:
        sys.exit(f"metadata: no population column found (columns: {', '.join(header)}); name it with --pop-col")
    alias_cols = []
    for c in (getattr(a, "alias_col", None) or []):
        g = re.sub(r"[\s-]+", "_", c.strip().lower())
        if g in header:
            alias_cols.append(g)
        elif not getattr(a, "_alias_seen", False):
            sys.exit(f"metadata {path}: no column '{c}' for --alias-col (columns: {', '.join(header)})")
    if alias_cols:
        a._alias_seen = True
    used = ", ".join([f"{f}={c}" for f, c in cols.items() if c] + [f"alias={c}" for c in alias_cols])
    print(f"metadata {os.path.basename(path)}: {len(rows)} rows; columns used: {used}", file=sys.stderr)
    meta = OrderedDict()
    renamed = {}
    for i, r in enumerate(rows, start=2):
        raw = r.get(cols["sample"], "")
        if not raw:
            continue
        pop_raw = r.get(cols["population"], "")
        if not pop_raw or pop_raw.lower() in NA:
            prob.warn(f"metadata row {i} ({raw}): no population, left out")
            continue
        s, p = clean_name(raw), clean_pop(pop_raw)
        if s != raw:
            renamed[raw] = s
        if p != pop_raw:
            renamed[pop_raw] = p
        rec = {"population": p, "raw_name": raw,
               "aliases": [r.get(c, "") for c in alias_cols if r.get(c, "") and r.get(c, "").lower() not in NA]}
        if cols["year"]:
            y = parse_year(r.get(cols["year"]))
            if y == "bad":
                prob.warn(f"metadata row {i} ({raw}): no 4-digit year in '{r.get(cols['year'])}', left blank")
                y = None
            rec["year"] = y
        if cols["is_historical"]:
            h = parse_bool(r.get(cols["is_historical"]))
            if h == "bad":
                prob.warn(f"metadata row {i} ({raw}): is_historical '{r.get(cols['is_historical'])}' is not "
                          "true/false, left blank (the pipeline then decides from the year)")
                h = None
            rec["is_historical"] = h
        for f, lo, hi in (("latitude", -90, 90), ("longitude", -180, 180)):
            if cols[f]:
                v = parse_coord(r.get(cols[f]), lo, hi)
                if v == "bad":
                    prob.warn(f"metadata row {i} ({raw}): {f} '{r.get(cols[f])}' not a number in [{lo}, {hi}], left out")
                    v = None
                rec[f] = v
        if cols["ploidy"]:
            v = (r.get(cols["ploidy"]) or "").strip().lower()
            pv = {"haploid": "haploid", "1": "haploid", "n": "haploid", "monokaryon": "haploid",
                  "diploid": "diploid", "2": "diploid", "2n": "diploid", "dikaryon": "diploid", "n+n": "diploid"}.get(v)
            if v and v not in NA and pv is None:
                prob.warn(f"metadata row {i} ({raw}): ploidy '{r.get(cols['ploidy'])}' is not haploid/diploid, left blank")
            rec["ploidy"] = pv
        if cols["library"]:
            lib = r.get(cols["library"], "")
            rec["library"] = clean_name(lib) if lib and lib.lower() not in NA else None
        if s in meta:
            if meta[s]["population"] != p:
                prob.error(f"metadata: sample {s} is listed in two populations ({meta[s]['population']}, {p})")
            continue
        meta[s] = rec
    if renamed:
        shown = "; ".join(f"'{k}' -> '{v}'" for k, v in list(renamed.items())[:8])
        prob.warn(f"{len(renamed)} names had characters the pipeline cannot use and were changed: {shown}"
                  + (" ..." if len(renamed) > 8 else ""))
    if a.exclude_pops:
        drop = {clean_pop(x) for x in a.exclude_pops.split(",")}
        meta = OrderedDict((k, v) for k, v in meta.items() if v["population"] not in drop)
    return meta


# ---------------------------------------------------------------- files -> units

def find_files(dirs, recursive=True):
    out = []
    for d in dirs:
        if os.path.isfile(d):
            out.append(os.path.abspath(d))
            continue
        if not os.path.isdir(d):
            sys.exit(f"--reads: {d} is not a folder or file")
        for root, subdirs, files in os.walk(d, followlinks=True):
            subdirs[:] = sorted(x for x in subdirs if not x.startswith("."))
            for f in sorted(files):
                if FASTQ.search(f) or BAM.search(f) or GVCF.search(f):
                    out.append(os.path.abspath(os.path.join(root, f)))
            if not recursive:
                break
    return out


def strip_ext(name):
    for rx in (FASTQ, GVCF, BAM):
        if rx.search(name):
            return rx.sub("", name)
    return name


def group_units(files, prob):
    """Pair FASTQ mates. Returns a list of dicts: stem, kind, fastq_1, fastq_2, bam, gvcf."""
    units = []
    fq = [f for f in files if FASTQ.search(f)]
    others = [f for f in files if not FASTQ.search(f)]
    by_key = defaultdict(dict)
    singles = []
    for f in fq:
        base = strip_ext(os.path.basename(f))
        m = MATE.match(base)
        if m:
            mate = m.group("r") or m.group("n")
            key = (os.path.dirname(f), m.group("stem") + (m.group("tail") or ""))
            if mate in by_key[key]:
                prob.error(f"two files claim to be read {mate} of {key[1]}: {by_key[key][mate]} and {f}")
            by_key[key][mate] = (f, m.group("stem"), bool(m.group("r")))
        else:
            singles.append(f)
    for (d, unit_stem), mates in sorted(by_key.items()):
        if "1" in mates and "2" in mates:
            units.append({"stem": mates["1"][1], "unit": unit_stem, "kind": "fastq",
                          "fastq_1": mates["1"][0], "fastq_2": mates["2"][0]})
        elif "1" in mates and mates["1"][2]:
            units.append({"stem": mates["1"][1], "unit": unit_stem, "kind": "fastq", "fastq_1": mates["1"][0]})
            prob.warn(f"{os.path.basename(mates['1'][0])}: no read-2 file found, used as single-end")
        elif "2" in mates and "1" not in mates:
            prob.warn(f"{os.path.basename(mates['2'][0])}: read 2 without a read-1 file, left out")
        else:
            # '_1' with no '_2' partner is more likely part of the sample name (P0_1.fastq.gz)
            f = mates["1"][0]
            units.append({"stem": strip_ext(os.path.basename(f)), "unit": strip_ext(os.path.basename(f)),
                          "kind": "fastq", "fastq_1": f})
    for f in singles:
        b = strip_ext(os.path.basename(f))
        units.append({"stem": b, "unit": b, "kind": "fastq", "fastq_1": f})
    for f in others:
        b = strip_ext(os.path.basename(f))
        units.append({"stem": b, "unit": b, "kind": "gvcf" if GVCF.search(f) else "bam",
                      ("gvcf" if GVCF.search(f) else "bam"): f})
    return units


def match_sample(stem, names, lower_map, regex=None):
    """The metadata sample a file belongs to: exact name, then the longest name the file name starts with
    (followed by _ . - or nothing), then the same ignoring case."""
    if regex:
        m = regex.search(stem)
        if not m:
            return None
        key = clean_name(m.group("sample") if "sample" in regex.groupindex else m.group(1))
        return key if key in names else lower_map.get(key.lower(), key)
    cand = [stem, ILLUMINA_TAIL.sub("", stem)]
    for c in cand:
        if c in names:
            return c
    best = None
    for n in names:
        if stem.startswith(n) and (len(stem) == len(n) or stem[len(n)] in "._-"):
            if best is None or len(n) > len(best):
                best = n
    if best:
        return best
    sl = stem.lower()
    for n_low, n in sorted(lower_map.items(), key=lambda kv: -len(kv[0])):
        if sl.startswith(n_low) and (len(sl) == len(n_low) or sl[len(n_low)] in "._-"):
            return n
    return None


def norm_id(x):
    return re.sub(r"[^a-z0-9]", "", x.lower())


def alias_map(meta, prob=None):
    """normalised alternative ID (catalog / voucher number) -> sample; IDs shared by several samples are dropped."""
    owners = defaultdict(set)
    for s, m in meta.items():
        for al in m.get("aliases", []):
            k = norm_id(al)
            if len(k) >= 3:
                owners[k].add(s)
    amb = sorted(k for k, v in owners.items() if len(v) > 1)
    if amb and prob is not None:
        prob.warn(f"{len(amb)} alternative IDs are shared by several samples and are not used for matching: "
                  f"{', '.join(amb[:6])}{' ...' if len(amb) > 6 else ''}")
    return {k: next(iter(v)) for k, v in owners.items() if len(v) == 1}


def match_alias(stem, amap):
    """A file whose name holds a sample's alternative ID as whole _-separated pieces (case and punctuation
    ignored): Genus_species_NY-1593935_R1 holds catalog NY1593935."""
    if not amap:
        return None
    toks = stem.split("_")
    hits = set()
    for i in range(len(toks)):
        for j in range(i + 1, len(toks) + 1):
            k = norm_id("".join(toks[i:j]))
            if k in amap:
                hits.add(amap[k])
    return hits.pop() if len(hits) == 1 else None


def centroid(points):
    """Mean position on the sphere (fine across the antimeridian)."""
    x = y = z = 0.0
    for la, lo in points:
        la, lo = math.radians(la), math.radians(lo)
        x += math.cos(la) * math.cos(lo)
        y += math.cos(la) * math.sin(lo)
        z += math.sin(la)
    n = len(points)
    x, y, z = x / n, y / n, z / n
    return round(math.degrees(math.atan2(z, math.hypot(x, y))), 5), round(math.degrees(math.atan2(y, x)), 5)


def write_coords(a, meta, samples, prob):
    pts = defaultdict(list)
    per_sample = []
    for s in samples:
        m = meta.get(s, {})
        if m.get("latitude") is not None and m.get("longitude") is not None:
            pts[m["population"]].append((m["latitude"], m["longitude"]))
            per_sample.append({"sample": s, "latitude": m["latitude"], "longitude": m["longitude"]})
    pops = sorted({meta[s]["population"] for s in samples if s in meta})
    if a.pop_coords:
        missing = [p for p in pops if not pts.get(p) and p != getattr(a, "outgroup_pop", None)]
        rows = [{"population": p, "latitude": centroid(pts[p])[0], "longitude": centroid(pts[p])[1]}
                for p in pops if pts.get(p)]
        if missing:
            prob.warn(f"--pop-coords: no specimen coordinates for {', '.join(missing)}; add their rows to "
                      f"{a.pop_coords} by hand (the pipeline needs every analysed population)")
        if rows:
            write_table(a.pop_coords, ["population", "latitude", "longitude"], rows)
            print(f"wrote {a.pop_coords}: {len(rows)} population centres (mean of the specimens' positions)",
                  file=sys.stderr)
        else:
            prob.warn("--pop-coords: the metadata has no latitude/longitude columns with values; nothing written")
    if a.sample_coords:
        if per_sample:
            write_table(a.sample_coords, ["sample", "latitude", "longitude"], per_sample)
            print(f"wrote {a.sample_coords}: {len(per_sample)} specimens", file=sys.stderr)
        else:
            prob.warn("--sample-coords: no specimen coordinates in the metadata; nothing written")


def summarise(rows_by_sample, meta, out=sys.stderr):
    pops = Counter(meta[s]["population"] for s in rows_by_sample)
    years = [meta[s].get("year") for s in rows_by_sample if meta[s].get("year")]
    print("\npopulation          samples", file=out)
    for p, n in sorted(pops.items()):
        print(f"  {p:<18} {n}", file=out)
    if years:
        print(f"collection years: {min(years)}–{max(years)} ({len(years)} of {len(rows_by_sample)} samples dated)",
              file=out)
    hap = sorted(s for s in rows_by_sample if meta[s].get("ploidy") == "haploid")
    if hap:
        print(f"haploid samples ({len(hap)}): {', '.join(hap)}", file=out)


# ---------------------------------------------------------------- subcommands

def cmd_reads(a):
    prob = Problems()
    meta = load_metadata(a.metadata, a, prob) if a.metadata else OrderedDict()
    files = find_files(a.reads, recursive=not a.no_recursive)
    if not files:
        sys.exit("--reads: no .fastq(.gz) / .fq(.gz) / .bam / .cram / .g.vcf.gz files found")
    units = group_units(files, prob)
    rx = re.compile(a.sample_regex) if a.sample_regex else None
    lib_rx = re.compile(a.library_regex) if a.library_regex else None
    pop_rx = re.compile(a.pop_regex) if a.pop_regex else None
    names = set(meta)
    lower = {n.lower(): n for n in names}
    amap = alias_map(meta, prob)
    rows, unmatched = defaultdict(list), []
    by_alias = []
    for u in units:
        s = match_sample(u["stem"], names, lower, rx) if (names or rx) else clean_name(ILLUMINA_TAIL.sub("", u["stem"]))
        if s is None and amap:
            s = match_alias(u["stem"], amap)
            if s:
                by_alias.append((u["stem"], s))
        if s is None or (names and s not in meta):
            unmatched.append(u)
            continue
        if s not in meta:
            if not pop_rx:
                sys.exit("without --metadata, give --pop-regex (a regular expression whose first group, or group "
                         "'pop', is the population in the file name)")
            pm = pop_rx.search(u["stem"])
            if not pm:
                unmatched.append(u)
                continue
            meta[s] = {"population": clean_pop(pm.group("pop") if "pop" in pop_rx.groupindex else pm.group(1)),
                       "raw_name": s}
        rows[s].append(u)
    if by_alias:
        print(f"{len(by_alias)} files matched by an alternative ID (check these):", file=sys.stderr)
        for stem, smp in sorted(set(by_alias)):
            print(f"    {stem}  ->  {smp}", file=sys.stderr)
    if unmatched:
        files_left = sorted(os.path.basename(u.get("fastq_1") or u.get("bam") or u.get("gvcf")) for u in unmatched)
        left = os.path.splitext(a.out)[0] + ".unmatched.txt"
        if a.out != os.devnull:
            with open(left, "w") as fh:
                fh.write("\n".join(files_left) + "\n")
        prob.warn(f"{len(unmatched)} sequencing units match no metadata sample and are left out "
                  f"(listed in {left}): {', '.join(files_left[:5])}{' ...' if len(files_left) > 5 else ''}")
    no_files = [s for s in meta if s not in rows]
    if no_files:
        prob.warn(f"{len(no_files)} metadata samples have no sequencing files: "
                  f"{', '.join(no_files[:10])}{' ...' if len(no_files) > 10 else ''}")
    out_dir = os.path.dirname(os.path.abspath(a.out))
    path = (lambda f: os.path.relpath(f, out_dir)) if a.relative else (lambda f: f)
    table = []
    for s in sorted(rows, key=lambda x: (meta[x]["population"], x)):
        us = rows[s]
        kinds = {u["kind"] for u in us}
        if "gvcf" in kinds and len(us) > 1:
            prob.error(f"{s}: a GVCF must be the sample's only file (found {len(us)} files: "
                       f"{', '.join(os.path.basename(u.get('fastq_1') or u.get('bam') or u.get('gvcf')) for u in us)})")
        m = meta[s]
        for u in sorted(us, key=lambda x: x["unit"]):
            lib = m.get("library")
            if lib_rx:
                lm = lib_rx.search(u["unit"])
                if lm:
                    lib = clean_name(f"{s}_{lm.group('lib') if 'lib' in lib_rx.groupindex else lm.group(0)}")
            hist = m.get("is_historical")
            table.append({"sample": s, "population": m["population"],
                          "fastq_1": path(u["fastq_1"]) if u.get("fastq_1") else "",
                          "fastq_2": path(u["fastq_2"]) if u.get("fastq_2") else "",
                          "bam": path(u["bam"]) if u.get("bam") else "",
                          "is_historical": "" if hist is None else str(hist).lower(),
                          "year": str(m.get("year") or ""), "library": lib or "",
                          "gvcf": path(u["gvcf"]) if u.get("gvcf") else "", "ploidy": m.get("ploidy") or ""})
    if a.outgroup_pop and a.outgroup_pop not in {r["population"] for r in table}:
        prob.warn(f"--outgroup-pop {a.outgroup_pop}: no sample of that population has files")
    check_rows(table, prob, base=out_dir, min_per_pop=a.min_per_pop, outgroup=a.outgroup_pop)
    summarise(rows, meta)
    ok = prob.report()
    if not table:
        sys.exit("no rows to write")
    if not ok and not a.force:
        sys.exit("\nnot written: fix the errors above (or --force to write anyway)")
    write_table(a.out, COLUMNS, table)
    print(f"\nwrote {a.out}: {len(table)} rows for {len(rows)} samples "
          f"({sum(1 for r in table if r['fastq_2'])} paired-end units, {sum(1 for r in table if r['bam'])} BAM/CRAM, "
          f"{sum(1 for r in table if r['gvcf'])} GVCF)", file=sys.stderr)
    prob = Problems()       # the warnings so far were printed above: only the coordinates' ones now
    write_coords(a, meta, list(rows), prob)
    prob.report()
    print(f"\nnext: nextflow run <demorigin> --input {a.out} --reference <ref.fa>"
          + (f" --pop_coords {a.pop_coords}" if a.pop_coords else " --pop_coords <coords.csv>") + " ...",
          file=sys.stderr)


def vcf_samples(path):
    opener = gzip.open if path.endswith((".gz", ".bgz")) else open
    with opener(path, "rt") as fh:
        for ln in fh:
            if ln.startswith("#CHROM"):
                return ln.rstrip("\n").split("\t")[9:]
            if not ln.startswith("#"):
                break
    sys.exit(f"{path}: no #CHROM header line (is it a VCF?)")


def cmd_vcf(a):
    prob = Problems()
    meta = load_metadata(a.metadata, a, prob)
    vs = vcf_samples(a.vcf)
    lower = {n.lower(): n for n in meta}
    amap = alias_map(meta, prob)
    keep, missing = [], []
    mapping = {}
    for v in vs:
        s = v if v in meta else lower.get(v.lower()) or lower.get(clean_name(v).lower())
        if s is None and a.match_prefix:
            s = match_sample(v, set(meta), lower)
        if s is None:
            s = match_alias(v, amap)
        if s is None:
            missing.append(v)
        else:
            keep.append(v)
            mapping[v] = s
    if missing:
        prob.warn(f"{len(missing)} VCF samples have no metadata and are left out of the popmap (the pipeline then "
                  f"drops them): {', '.join(missing[:10])}{' ...' if len(missing) > 10 else ''}")
    unused = [s for s in meta if s not in set(mapping.values())]
    if unused:
        prob.warn(f"{len(unused)} metadata samples are not in the VCF: {', '.join(unused[:10])}"
                  f"{' ...' if len(unused) > 10 else ''}")
    if not keep:
        prob.error("no VCF sample names match the metadata (check --sample-col, or try --match-prefix)")
    for v in keep:
        if not NAME_OK.match(v):
            prob.error(f"VCF sample '{v}' has characters other than letters, digits, _ . -; rename it in the VCF "
                       "(bcftools reheader -s) first")
    popmap = [[v, meta[mapping[v]]["population"]] for v in keep]
    pops = Counter(p for _, p in popmap)
    for p, n in pops.items():
        if n < a.min_per_pop and p != a.outgroup_pop:
            prob.warn(f"population {p} has {n} samples (< {a.min_per_pop}); GADMA estimates for it will be weak")
    if a.outgroup_pop and a.outgroup_pop not in pops:
        prob.warn(f"--outgroup-pop {a.outgroup_pop}: no VCF sample is in that population")
    summarise({mapping[v]: 1 for v in keep}, meta)
    if not prob.report() and not a.force:
        sys.exit("\nnot written: fix the errors above (or --force to write anyway)")
    write_table(a.popmap, None, popmap)
    print(f"\nwrote {a.popmap}: {len(popmap)} samples in {len(pops)} populations", file=sys.stderr)
    if a.sample_ploidy:
        pls = [{"sample": v, "ploidy": meta[mapping[v]].get("ploidy")} for v in keep if meta[mapping[v]].get("ploidy")]
        if pls:
            write_table(a.sample_ploidy, ["sample", "ploidy"], pls)
            print(f"wrote {a.sample_ploidy}: {sum(1 for r in pls if r['ploidy'] == 'haploid')} haploid, "
                  f"{sum(1 for r in pls if r['ploidy'] == 'diploid')} diploid", file=sys.stderr)
        else:
            print("no ploidy column in the metadata: --sample-ploidy not written", file=sys.stderr)
    if a.sample_years:
        yrs = [{"sample": v, "year": meta[mapping[v]].get("year") or "NA"} for v in keep]
        n_dated = sum(1 for r in yrs if r["year"] != "NA")
        if n_dated:
            write_table(a.sample_years, ["sample", "year"], yrs)
            print(f"wrote {a.sample_years}: {n_dated} of {len(yrs)} samples dated", file=sys.stderr)
        else:
            print("no collection years in the metadata: --sample-years not written", file=sys.stderr)
    # coordinates are keyed by the VCF names
    meta_v = {v: meta[mapping[v]] for v in keep}
    prob = Problems()
    write_coords(a, meta_v, keep, prob)
    prob.report()
    print(f"\nnext: nextflow run <demorigin> --vcf {a.vcf} --popmap {a.popmap}"
          + (f" --sample_years {a.sample_years}" if a.sample_years else "")
          + (f" --sample_ploidy {a.sample_ploidy}" if a.sample_ploidy and os.path.exists(a.sample_ploidy) else "")
          + (f" --pop_coords {a.pop_coords}" if a.pop_coords else " --pop_coords <coords.csv>") + " ...",
          file=sys.stderr)


def check_rows(table, prob, base, min_per_pop=4, outgroup=None, check_files=True):
    """The checks the pipeline makes on a samplesheet (assets/schema_input.json and parseSamplesheet)."""
    pop_of, hist_of, year_of, ploidy_of, n_rows = {}, {}, {}, {}, Counter()
    table = [{k: "" if v is None else str(v) for k, v in r.items()} for r in table]
    for i, r in enumerate(table, start=2):
        s, p = r.get("sample", ""), r.get("population", "")
        where = f"row {i} ({s or '?'})"
        if not s or not NAME_OK.match(s):
            prob.error(f"{where}: sample must be letters, digits, _ . - only")
        if not p or not POP_OK.match(p):
            prob.error(f"{where}: population must be letters, digits and _ only, starting with a letter")
        n_rows[s] += 1
        if s in pop_of and pop_of[s] != p:
            prob.error(f"{where}: rows give different populations for {s} ({pop_of[s]}, {p})")
        pop_of.setdefault(s, p)
        files = {k: r.get(k, "") for k in ("fastq_1", "fastq_2", "bam", "gvcf")}
        n_in = sum(1 for k in ("fastq_1", "bam", "gvcf") if files[k])
        if n_in == 0:
            prob.error(f"{where}: give fastq_1 (and fastq_2), bam, or gvcf")
        if n_in > 1:
            prob.error(f"{where}: give one of FASTQ, bam or gvcf per row (separate rows for separate units)")
        if files["fastq_2"] and not files["fastq_1"]:
            prob.error(f"{where}: fastq_2 without fastq_1")
        for k, rx in (("fastq_1", FASTQ), ("fastq_2", FASTQ), ("bam", BAM), ("gvcf", GVCF)):
            v = files[k]
            if not v:
                continue
            if " " in v or not rx.search(v):
                prob.error(f"{where}: {k} '{v}' does not look like a {k.split('_')[0].upper()} file (or has spaces)")
            elif check_files and "://" not in v:
                f = v if os.path.isabs(v) else os.path.normpath(os.path.join(base, v))
                if not os.path.exists(f):
                    prob.error(f"{where}: file not found: {v} (looked for {f})")
        if files["fastq_1"] and files["fastq_1"] == files["fastq_2"]:
            prob.error(f"{where}: fastq_1 and fastq_2 are the same file")
        h = parse_bool(r.get("is_historical", ""))
        if h == "bad":
            prob.error(f"{where}: is_historical must be true, false or blank")
        elif h is not None:
            if s in hist_of and hist_of[s] != h:
                prob.error(f"{where}: rows disagree on is_historical for {s}")
            hist_of.setdefault(s, h)
        y = r.get("year", "")
        if y and y.strip().lower() not in ("na", "n/a"):
            if not re.fullmatch(r"\d{4}", y.strip()) or not 1000 <= int(y) <= 2100:
                prob.error(f"{where}: year must be a four-digit year, blank or NA (got '{y}')")
            else:
                if s in year_of and year_of[s] != int(y):
                    prob.error(f"{where}: rows disagree on the year of {s}")
                year_of.setdefault(s, int(y))
        pl = r.get("ploidy", "").strip().lower()
        if pl:
            if pl not in ("haploid", "diploid", "1", "2"):
                prob.error(f"{where}: ploidy must be haploid, diploid, 1, 2 or blank (got '{pl}')")
            else:
                pv = "haploid" if pl in ("haploid", "1") else "diploid"
                if s in ploidy_of and ploidy_of[s] != pv:
                    prob.error(f"{where}: rows disagree on ploidy for {s}")
                ploidy_of.setdefault(s, pv)
        lib = r.get("library", "")
        if lib and not NAME_OK.match(lib):
            prob.error(f"{where}: library must be letters, digits, _ . - only")
    for s, n in n_rows.items():
        if n > 1 and any(r.get("gvcf") for r in table if r.get("sample") == s):
            prob.error(f"{s}: a gvcf row must be the sample's only row")
    seen = Counter((r.get("fastq_1"), r.get("bam"), r.get("gvcf")) for r in table)
    for k, n in seen.items():
        if n > 1 and any(k):
            prob.error(f"the same file appears on {n} rows: {next(x for x in k if x)}")
    pops = Counter(pop_of.values())
    for p, n in sorted(pops.items()):
        if n < min_per_pop and p != outgroup:
            prob.warn(f"population {p} has {n} samples (< {min_per_pop}); GADMA estimates for it will be weak")
    if len([p for p in pops if p != outgroup]) < 2:
        prob.warn("fewer than two ingroup populations: GADMA needs at least two")


def cmd_check(a):
    prob = Problems()
    header, rows = sniff_reader(a.samplesheet)
    if "sample" not in header or "population" not in header:
        sys.exit(f"{a.samplesheet}: needs the columns sample and population (has: {', '.join(header)})")
    extra = [h for h in header if h not in COLUMNS]
    if extra:
        prob.warn(f"columns the pipeline ignores: {', '.join(extra)}")
    order = [h for h in header if h in COLUMNS]
    if order != [c for c in COLUMNS if c in header]:
        prob.error("the pipeline reads the columns by position: put them in the order "
                   + ",".join(COLUMNS) + " (blank columns may be left out only at the end)")
    check_rows(rows, prob, base=os.path.dirname(os.path.abspath(a.samplesheet)), min_per_pop=a.min_per_pop,
               outgroup=a.outgroup_pop, check_files=not a.no_file_check)
    samples = OrderedDict()
    for r in rows:
        samples.setdefault(r["sample"], r["population"])
    pops = Counter(samples.values())
    print(f"{a.samplesheet}: {len(rows)} rows, {len(samples)} samples, {len(pops)} populations "
          f"({', '.join(f'{p} {n}' for p, n in sorted(pops.items()))})", file=sys.stderr)
    if prob.report():
        print("OK", file=sys.stderr)
    else:
        sys.exit(1)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)

    def meta_opts(p):
        p.add_argument("--alias-col", action="append", help="metadata column with another ID found in the file "
                       "names (e.g. a catalog number), used when the sample name does not match; repeatable")
        p.add_argument("--metadata", nargs="+", help="one or more CSV/TSV tables (merged), one row per sample: sample, population, and optionally year, "
                                          "is_historical, latitude, longitude, library")
        p.add_argument("--sample-col", help="metadata column holding the sample names")
        p.add_argument("--pop-col", help="metadata column holding the populations")
        p.add_argument("--year-col", help="metadata column holding the collection year or date")
        p.add_argument("--exclude-pops", help="comma-separated populations to leave out")
        p.add_argument("--outgroup-pop", help="population holding the outgroup samples (exempt from the size warning)")
        p.add_argument("--min-per-pop", type=int, default=4, help="warn below this many samples (default 4)")
        p.add_argument("--pop-coords", help="also write population centres (population,latitude,longitude)")
        p.add_argument("--sample-coords", help="also write specimen coordinates (sample,latitude,longitude)")
        p.add_argument("--force", action="store_true", help="write even when there are errors")

    r = sub.add_parser("reads", help="samplesheet for --input from FASTQ/BAM/CRAM/GVCF files",
                       formatter_class=argparse.RawDescriptionHelpFormatter, description="""
Finds sequencing files under --reads and matches each to a metadata sample: the file name must equal the
sample name or start with it followed by _ . or - (P12_S3_L001_R1_001.fastq.gz -> P12; P1 never takes P12's
files). Mates are paired from _R1/_R2, _1/_2 or .1/.2 before the extension. Several lanes or files of one
sample become several rows, which the pipeline merges.""")
    r.add_argument("--reads", nargs="+", required=True, help="folders (searched recursively) or files")
    meta_opts(r)
    r.add_argument("--out", default="samplesheet.tsv", help="output (.tsv or .csv; default samplesheet.tsv)")
    r.add_argument("--relative", action="store_true",
                   help="paths relative to the samplesheet's folder (keeps sheet and reads movable together)")
    r.add_argument("--no-recursive", action="store_true", help="do not look in sub-folders")
    r.add_argument("--sample-regex", help="regular expression whose group 'sample' (or first group) is the sample "
                                          "name in the file name, instead of prefix matching")
    r.add_argument("--pop-regex", help="without --metadata: expression whose group 'pop' (or first) is the population")
    r.add_argument("--library-regex", help="expression finding the library in the file name (group 'lib', or the "
                                           "whole match), e.g. 'lib[A-Za-z0-9]+'; default: one library per sample "
                                           "unless the metadata has a library column")
    r.set_defaults(func=cmd_reads)

    v = sub.add_parser("vcf", help="popmap (+ sample_years, coordinates) for --vcf from the VCF's sample names")
    v.add_argument("--vcf", required=True)
    meta_opts(v)
    v.add_argument("--popmap", default="popmap.txt", help="output popmap (sample<TAB>population; default popmap.txt)")
    v.add_argument("--sample-years", help="also write sample,year for --sample_years")
    v.add_argument("--sample-ploidy", help="also write sample,ploidy for --sample_ploidy (from a ploidy column)")
    v.add_argument("--match-prefix", action="store_true",
                   help="VCF names may carry suffixes (P12_sorted -> P12): match by prefix as for file names")
    v.set_defaults(func=cmd_vcf)

    c = sub.add_parser("check", help="check a samplesheet the way the pipeline will")
    c.add_argument("samplesheet")
    c.add_argument("--outgroup-pop")
    c.add_argument("--min-per-pop", type=int, default=4)
    c.add_argument("--no-file-check", action="store_true", help="do not check that the files exist")
    c.set_defaults(func=cmd_check)

    a = ap.parse_args(argv)
    if a.cmd == "vcf" and not a.metadata:
        ap.error("vcf: --metadata is required")
    a.func(a)


if __name__ == "__main__":
    main()
