"""Shared readers for the demorigin scripts (one implementation, so every step parses inputs alike).

Not a command: imported by the scripts in bin/ (Nextflow puts bin/ on PATH, and Python finds this
module next to the script that imports it).
"""
import csv
import gzip
import sys


def open_any(path):
    """Text handle for a plain or gzip/bgzip-compressed file."""
    return gzip.open(path, "rt") if str(path).endswith((".gz", ".bgz")) else open(path)


def read_popmap(path):
    """GADMA popmap: 'sample <whitespace> population' per line; blank lines, # comments and a header line ignored.
    A non-empty line without two fields is an error (it would otherwise drop a sample silently)."""
    pm = {}
    with open(path) as fh:
        for n, line in enumerate(fh, 1):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) < 2:
                sys.exit(f"popmap {path} line {n} malformed (need: sample population): {line!r}")
            if parts[1].lower() == "population" and parts[0].lower() in ("sample", "sample_id", "sample_name", "id", "individual"):
                continue
            pm[parts[0]] = parts[1]
    return pm


def read_years(path):
    """sample -> collection year (int) or None for unknown ('N/A', 'NA', blank).

    Comma- or tab-separated, delimiter taken from the header line. Column names are matched loosely:
    sample | sample_name, and year | year_collected | any column containing 'year'.
    An empty/absent path gives {}.
    """
    if not path:
        return {}
    with open(path) as fh:
        head = fh.readline()
        delim = "\t" if "\t" in head else ","
        fh.seek(0)
        rdr = csv.DictReader(fh, delimiter=delim)
        cols = {c.lower().strip(): c for c in (rdr.fieldnames or [])}
        sc = cols.get("sample") or cols.get("sample_name")
        yc = cols.get("year") or cols.get("year_collected") or next((c for k, c in cols.items() if "year" in k), None)
        if not (sc and yc):
            sys.exit(f"sample years table {path} needs columns sample and year (found: {', '.join(cols) or 'none'})")
        out = {}
        for r in rdr:
            s = (r.get(sc) or "").strip()
            if not s:
                continue
            try:
                out[s] = int(float(str(r[yc]).strip()))
            except (ValueError, TypeError):
                out[s] = None  # unknown year (e.g. 'N/A')
    return out


def median(values):
    """Median of a list (None for an empty list)."""
    v = sorted(values)
    if not v:
        return None
    k = len(v) // 2
    return v[k] if len(v) % 2 else (v[k - 1] + v[k]) / 2
