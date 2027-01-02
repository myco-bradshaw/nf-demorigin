#!/usr/bin/env bash
# Builds the pipeline's Singularity / Apptainer images from the definition files here. No Docker needed.
#
#   bash containers/build_singularity.sh <output folder> [python gadma tools calling diyabc]
#
# Default: all five images (calling is only needed for --input, diyabc for --demography diyabc). Existing images are kept (delete to rebuild).
# Needs internet (base image, conda packages) and the right to build: unprivileged user namespaces
# (Apptainer >= 1.1 default) or --fakeroot. If your cluster allows neither on the login node, try a compute
# node (srun --pty bash), ask the admins about fakeroot, build on another Linux machine and copy the .sif
# files over, or run the pipeline with -profile conda instead (no images at all).
# Builds need a few GB of temporary space: set APPTAINER_TMPDIR / SINGULARITY_TMPDIR if /tmp is small.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
out=${1:?give the folder to write the .sif images to}
shift || true
images=("$@"); [ ${#images[@]} -gt 0 ] || images=(python gadma tools calling diyabc)
version=$(sed -n 's/^VERSION = "\(.*\)"/\1/p' "$here/../bin/demorigin_version.py")
engine=$(command -v apptainer || command -v singularity || true)
[ -n "$engine" ] || { echo "neither apptainer nor singularity found on PATH (on a cluster: module load apptainer / singularity)" >&2; exit 1; }
mkdir -p "$out"; out="$(cd "$out" && pwd)"
cd "$here"            # %files paths in the definition files are relative to this folder
for name in "${images[@]}"; do
    def="demorigin-$name.def"; sif="$out/demorigin-$name-$version.sif"
    [ -f "$def" ] || { echo "no definition file for '$name' (choose from: python gadma tools calling diyabc)" >&2; exit 1; }
    if [ -s "$sif" ]; then echo "exists, kept: $sif"; continue; fi
    echo "== building $sif"
    log="$out/demorigin-$name-$version.build.log"
    set +e
    "$engine" build "$sif.tmp" "$def" > "$log" 2>&1; rc=$?
    # retry with --fakeroot only when the build was refused before it started (no privileges)
    if [ $rc -ne 0 ] && ! grep -q "Running post scriptlet" "$log"; then
        echo "-- build refused without privileges; retrying with --fakeroot"
        rm -f "$sif.tmp"
        "$engine" build --fakeroot "$sif.tmp" "$def" > "$log" 2>&1; rc=$?
    fi
    set -e
    if [ $rc -ne 0 ] || [ ! -s "$sif.tmp" ]; then
        rm -f "$sif.tmp"
        tail -n 25 "$log" >&2
        echo "ERROR: building $name failed (full log: $log)." >&2
        if grep -q "Running post scriptlet" "$log"; then
            echo "  The build started and failed inside the image: a package or network problem, not permissions." >&2
            echo "  Error lines from the log:" >&2
            grep -E "error:|ERROR:|critical|No such file|Could not" "$log" | grep -v "^ERROR: building" | tail -n 8 | sed 's/^/    /' >&2
        else
            echo "  The build did not start: probably permissions. See the notes at the top of $0." >&2
        fi
        exit 1
    fi
    mv "$sif.tmp" "$sif"
    "$engine" exec "$sif" python --version
done
echo "done: images in $out"
