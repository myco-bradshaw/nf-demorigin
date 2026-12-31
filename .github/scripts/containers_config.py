#!/usr/bin/env python3
"""Keep the prebuilt-image list in step with the conda environments in containers/.

  containers_config.py stale                 names the environments whose image is missing or older than its file
  containers_config.py set NAME DOCKER SING  records NAME's images (and its environment's md5)
  containers_config.py write                 writes conf/containers_{docker,singularity}.config from assets/containers.json

Used by .github/workflows/containers.yml (which builds the images with Wave) and by tests/check_consistency.py.
"""
import hashlib
import json
import os
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
JSON_PATH = os.path.join(ROOT, "assets", "containers.json")
CONFIG_PATHS = {"docker": os.path.join(ROOT, "conf", "containers_docker.config"),
                "singularity": os.path.join(ROOT, "conf", "containers_singularity.config")}
LABELS = {"python": "demorigin_python", "gadma": "demorigin_gadma", "tools": "demorigin_tools",
          "calling": "demorigin_calling", "diyabc": "demorigin_diyabc"}


def load():
    with open(JSON_PATH) as fh:
        return json.load(fh)


def md5(path):
    with open(os.path.join(ROOT, path), "rb") as fh:
        return hashlib.md5(fh.read()).hexdigest()


def stale(data):
    return [n for n in LABELS if not data[n]["docker"] or not data[n]["singularity"]
            or data[n]["md5"] != md5(data[n]["environment"])]


def config_text(data, engine):
    out = ["/*",
           f"    Prebuilt {engine} images, one per environment (Seqera community containers built by Wave from",
           "    containers/*.yml), loaded by " + ("-profile docker" if engine == "docker" else "-profile singularity / apptainer") + ".",
           "    Written by .github/scripts/containers_config.py from assets/containers.json; do not edit by hand.",
           "    --<name>_container overrides an image (a local .sif, another registry).",
           "*/",
           "process {"]
    for name, label in LABELS.items():
        img = data[name][engine]
        out.append(f"    withLabel: '{label}' {{ container = params.{name}_container ?: " + (f"'{img}'" if img else "null") + " }")
    out.append("}")
    return "\n".join(out) + "\n"


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    data = load()
    cmd = sys.argv[1]
    if cmd == "stale":
        print(" ".join(stale(data)))
    elif cmd == "set":
        name, docker, sing = sys.argv[2:5]
        if name not in LABELS:
            sys.exit(f"unknown environment {name} (choose from {', '.join(LABELS)})")
        data[name].update(docker=docker, singularity=sing, md5=md5(data[name]["environment"]))
        with open(JSON_PATH, "w") as fh:
            json.dump(data, fh, indent=4)
            fh.write("\n")
    elif cmd == "write":
        for engine, path in CONFIG_PATHS.items():
            with open(path, "w") as fh:
                fh.write(config_text(data, engine))
    elif cmd == "check":
        # the config must match the JSON (stale images are reported, not failed: they need a Wave build)
        for engine, path in CONFIG_PATHS.items():
            with open(path) as fh:
                if fh.read() != config_text(data, engine):
                    sys.exit(f"{os.path.relpath(path, ROOT)} does not match assets/containers.json: run "
                             "python .github/scripts/containers_config.py write")
        s = stale(data)
        if s:
            print(f"images to (re)build with the containers workflow: {', '.join(s)}")
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
