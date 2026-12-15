#!/usr/bin/env bash
# Run a GATK/Java command; if it fails with a Java out-of-memory error, exit 137 so that Nextflow's
# retry rule (conf/base.config: exit codes 130-145) reruns the task with more memory. Any other failure
# keeps its own exit code. Usage: gatk_oom.sh gatk --java-options "-Xmx..." Tool args...
set -uo pipefail
log=$(mktemp gatk_stderr.XXXXXX)
"$@" 2> >(tee "$log" >&2)
rc=$?
wait
if [ "$rc" -ne 0 ] && grep -qE "OutOfMemoryError|GC overhead limit exceeded|Cannot allocate memory|std::bad_alloc" "$log"; then
    echo "[demorigin] out of memory in: $* — exiting 137 so the task is retried with more memory" >&2
    rm -f "$log"
    exit 137
fi
rm -f "$log"
exit "$rc"
