#!/usr/bin/env python3
"""Do the prebuilt images hold every command-line tool the pipeline's scripts call in them?

  image_tools.py list [docker|singularity]    one line per image: <image> <tool> <tool> ...
  image_tools.py check [docker|singularity]   looks for them in each image (needs docker, or singularity/apptainer)

The tools are read from the module scripts and the shell scripts in bin/ they call, so the list needs no upkeep. An image's
two flavours are built separately and can differ: the Singularity one had no tar, which the Docker one has.
"""
import glob
import json
import os
import re
import shutil
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# programs looked for in the scripts: those a minimal image may lack, and the bioinformatics tools
KNOWN = set("""tar gzip gunzip zcat bgzip tabix awk gawk sed grep egrep find xargs sort uniq cut tr head tail wc tee paste join comm cmp
    diff date md5sum sha256sum bc perl curl wget unzip xz bzip2 realpath readlink mktemp nproc seq column split timeout pkill stat
    du df tac rev od shuf fold cmake make python python3 bcftools samtools gatk bwa-mem2 fastp plink admixture treemix minimap2
    multiqc ps""".split())
NEXTFLOW = {"bash", "ps", "awk", "date", "grep", "sed", "tail", "tee"}      # what Nextflow's own wrapper uses in the image


def words(text):
    text = re.sub(r"(?m)^\s*(//|#(?!!)).*$", "", text)
    return {w for w in re.findall(r"(?:^|[\s;|&(`]|\$\()([a-z0-9_-]+)(?=[\s;|)`]|$)", text) if w in KNOWN}


def shell_scripts():
    out = {}
    for f in glob.glob(os.path.join(ROOT, "bin", "*")):
        if os.path.isfile(f):
            with open(f, errors="replace") as fh:
                text = fh.read()
            if re.match(r"#!.*\b(ba)?sh\b", text):
                out[os.path.basename(f)] = text
    return out


def images(engine):
    with open(os.path.join(ROOT, "assets", "containers.json")) as fh:
        prebuilt = {f"demorigin_{k}": v[engine] for k, v in json.load(fh).items() if isinstance(v, dict)}
    sh, need = shell_scripts(), {}
    for f in sorted(glob.glob(os.path.join(ROOT, "modules", "**", "main.nf"), recursive=True)):
        with open(f) as fh:
            text = fh.read()
        if "script:" not in text:
            continue
        label = re.search(r"label '(demorigin_\w+)'", text)
        if label:
            image = prebuilt[label[1]]
        else:
            named = re.findall(r"'((?:https://|oras://|quay\.io/|biocontainers/|community\.wave)[^']+)'", text.split("script:")[0])
            web = [n for n in named if n.startswith(("https://", "oras://"))]
            image = (web if engine == "singularity" else [n for n in named if n not in web] or [None])[0]
            if image and image.startswith("biocontainers/"):
                image = "quay.io/" + image
        if not image:
            sys.exit(f"{f}: no {engine} image found")
        script = text.split("script:", 1)[1].split("stub:")[0]
        tools = words(script)
        for name, body in sh.items():
            if name in script:
                tools |= words(body)
        need.setdefault(image, set(NEXTFLOW)).update(tools)
    return need


def main():
    cmd = sys.argv[1] if len(sys.argv) > 1 else "list"
    engine = sys.argv[2] if len(sys.argv) > 2 else "singularity"
    if cmd not in ("list", "check") or engine not in ("docker", "singularity"):
        sys.exit(__doc__)
    bad = 0
    for image, tools in sorted(images(engine).items()):
        if cmd == "list":
            print(image, " ".join(sorted(tools)))
            continue
        probe = "for t in " + " ".join(sorted(tools)) + "; do command -v $t >/dev/null 2>&1 || printf '%s ' $t; done"
        run = (["docker", "run", "--rm", "--entrypoint", "", image] if engine == "docker"
               else [shutil.which("singularity") or "apptainer", "exec", "--no-home", image])
        r = subprocess.run(run + ["bash", "-c", probe], stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
        missing = r.stdout.strip()
        if r.returncode:
            print(f"FAILED   {image}: {r.stderr.strip()[-400:]}")
        else:
            print(f"{'MISSING  ' + missing + '  in' if missing else 'ok      '} {image} ({len(tools)} tools)")
        bad += bool(r.returncode or missing)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
