#!/usr/bin/env bash
# Compile DIYABC's simulator from its source archives (it has no conda package).
#   build_diyabc.sh <diyabc archive.tar.gz> <dcmt archive.tar.gz> <output file> [cpus]
# Needs cmake, make and a C++ compiler; the pipeline's diyabc environment has all three. The archives are downloaded by
# Nextflow on the machine it runs on, so a compute node without internet can still build.
set -euo pipefail
src=$1 dcmt=$2 out=$(realpath -m "$3") cpus=${4:-2}
here="$PWD/diyabc_build"      # a fixed name: the program keeps this path, and should not differ between builds
rm -rf "$here"
trap 'rm -rf "$here"' EXIT
# unpacked with Python: the prebuilt Singularity image has no tar
unpack() {
    python3 - "$1" "$2" <<'PY'
import sys, tarfile
archive, folder = sys.argv[1:]
with tarfile.open(archive) as tar:
    members = []
    for m in tar.getmembers():
        m.name = m.name.partition("/")[2]                     # without the archive's top folder
        if m.name and (m.isfile() or m.isdir()):
            members.append(m)
    tar.extractall(folder, members=members)
PY
}
mkdir -p "$here/src"
unpack "$src" "$here/src"
mkdir -p "$here/src/dcmt"
unpack "$dcmt" "$here/src/dcmt"      # a git submodule, which GitHub's archives leave empty

# conda's compilers set themselves up in activation scripts, which a container started without a login shell skips
prefix=$(dirname "$(dirname "$(command -v cmake)")")
if [ -d "$prefix/etc/conda/activate.d" ]; then
    export CONDA_PREFIX="$prefix"
    unset CC CXX CFLAGS CXXFLAGS LDFLAGS CPPFLAGS
    set +eu
    for f in "$prefix"/etc/conda/activate.d/*.sh; do [ -e "$f" ] && . "$f"; done
    set -eu
fi
cd "$here/src" && mkdir -p build && cd build
{ cmake -DCMAKE_BUILD_TYPE=Release -DCMAKE_EXE_LINKER_FLAGS="${LDFLAGS:-} -static-libstdc++ -static-libgcc" .. && make -j"$cpus"; } > "$here/log" 2>&1 \
    || { tail -n 30 "$here/log" >&2; echo "ERROR: DIYABC's simulator did not compile (last lines of the log above)" >&2; exit 1; }
cp "src-JMC-C++/general" "$out"
chmod +x "$out"
