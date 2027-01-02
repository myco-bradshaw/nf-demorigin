#!/usr/bin/env bash
# Run GADMA with periodic checkpoints so a killed or timed-out job resumes instead of restarting.
#
#   gadma_checkpointed.sh PARAMS OUTDIR CHECKPOINT_DIR INTERVAL_SECONDS KEEP_FINISHED FINGERPRINT_FILES...
#
# CHECKPOINT_DIR ("" = off) is a directory on a filesystem that outlives the task (shared disk).
# Every INTERVAL_SECONDS the GADMA output directory is copied there atomically, together with a
# fingerprint of the inputs (parameter file without CPU count or paths, the spectrum, and the GADMA
# version). A later attempt with the same fingerprint restarts GADMA with `--resume` from that copy.
# A checkpoint is never replaced by a copy holding fewer saved optimisation states than it already
# has, so a resumed run that dies early cannot destroy earlier progress. A save interrupted between its
# two renames is recovered from the previous copy (gadma.old), and a checkpoint that cannot be reused is
# moved to CHECKPOINT_DIR.discarded, not deleted.
#
# Log history: GADMA rewrites each repeat's eval_file and GADMA_GA.log when it resumes, so the
# evaluations made before a resume would be lost from the convergence diagnostics. Before every
# resume those logs are archived (once each; a checkpoint that has not moved on is not archived
# twice) and end up in OUTDIR/resume_history/segment_<k>/<repeat>/.
#
# KEEP_FINISHED (true/false): when GADMA finishes, the result is kept in CHECKPOINT_DIR/finished
# under the same fingerprint, and a later task with identical inputs reuses it instead of fitting
# again. Nextflow re-runs a task whenever its script text changes (e.g. a different CPU limit,
# which sets GADMA's process count, or an edit to this wrapper), and its cache is lost when the work
# directory is cleaned; neither changes the fit, so neither should cost a refit.
#
# Same fit, other name: CHECKPOINT_DIR is named after the population set and order, so writing a set in
# another order, or fitting fewer trees, renames it. When CHECKPOINT_DIR holds nothing for this fingerprint,
# the folders beside it are searched for it, and a match (finished first, else the one with most saved
# states) is copied here. The original is left as it is.
#
# Writes OUTDIR/runtime.tsv: cumulative seconds over all attempts, number of resumes, reused (0/1).
set -uo pipefail

params=$1; out=$2; ck=$3; interval=$4; keep_finished=$5; shift 5

gv=$(gadma --version 2>/dev/null | tail -1)
# GADMA runs through gadma_patched.py, which makes 'Ancestral state misid error: True' work for structure models.
# Fits that ask for it differ from unpatched ones, so the patch is part of their fingerprint (only theirs:
# other fits are unchanged and keep their checkpoints).
patch=""
grep -qiE '^Ancestral state misid error:[[:space:]]*True' "$params" && patch=$(gadma_patched.py --patch-id)
fp=$( { grep -Ev '^(Number of processes|Input data|Directory with bootstrap|Output directory):' "$params"; echo "gadma $gv $patch"; cat "$@"; } | md5sum | cut -d' ' -f1)

# counted by the shell itself: the prebuilt Singularity image has no find
n_saved() { ( shopt -s globstar nullglob; f=("$1"/**/save_file*); echo "${#f[@]}" ); }
n_segments() { ( shopt -s nullglob; f=("$1"/segment_*); echo "${#f[@]}" ); }
is_fp() { [ -f "$1" ] && [ "$(cat "$1" 2>/dev/null)" = "$fp" ]; }
has_finished() { is_fp "$1/finished_fingerprint" && [ -d "$1/finished" ]; }
has_state() { is_fp "$1/fingerprint" && { [ -f "$1/gadma/params_file" ] || [ -f "$1/gadma.old/params_file" ]; }; }

# ---- the same fit saved under another name: copy it here
adopt() {
    has_finished "$ck" || has_state "$ck" && return 0
    local d from="" most=-1 n tmp="$ck.adopting"
    rm -rf "$tmp"
    for d in "$(dirname "$ck")"/*/; do
        d=${d%/}
        [ "$d" = "$ck" ] && continue
        case "$d" in *.adopting) continue ;; esac
        if has_finished "$d"; then from=$d; break; fi
        if has_state "$d"; then
            n=$(n_saved "$d/gadma")
            [ "$n" -gt "$most" ] && { from=$d; most=$n; }
        fi
    done
    [ -n "$from" ] || return 0
    # the copy is checked before it is used: the fit it comes from may be running and saving right now
    if cp -r "$from" "$tmp" 2>/dev/null && { has_finished "$tmp" || has_state "$tmp"; }; then
        [ -d "$ck" ] && { rm -rf "$ck.discarded"; mv "$ck" "$ck.discarded"; }
        mv "$tmp" "$ck"
        echo "[demorigin] this fit was saved under another name: copied $from to $ck (same inputs and GADMA version)" >&2
    else
        rm -rf "$tmp"
        echo "[demorigin] $from holds this fit under another name but could not be copied: not used" >&2
    fi
}
[ -n "$ck" ] && adopt

# ---- a finished result for exactly these inputs: reuse it
if [ -n "$ck" ] && [ -f "$ck/finished_fingerprint" ] && [ "$(cat "$ck/finished_fingerprint")" = "$fp" ] && [ -d "$ck/finished" ]; then
    rm -rf "$out"
    cp -r "$ck/finished" "$out"
    if [ -f "$out/runtime.tsv" ]; then
        read -r rt nr _ < "$out/runtime.tsv"
        printf '%s\t%s\t1\n' "$rt" "$nr" > "$out/runtime.tsv"
    fi
    echo "[demorigin] reusing finished GADMA result from $ck/finished (same inputs and GADMA version)" >&2
    exit 0
fi

prev=0
n_res=0
resume=()
# A save is two renames (gadma -> gadma.old, gadma.tmp -> gadma). A job killed between them (the memory
# limit, typically during the copy) leaves the previous state only in gadma.old: put it back.
if [ -n "$ck" ] && [ ! -f "$ck/gadma/params_file" ] && [ -f "$ck/gadma.old/params_file" ]; then
    rm -rf "$ck/gadma"
    mv "$ck/gadma.old" "$ck/gadma"
    echo "[demorigin] checkpoint $ck: a save was interrupted; restored the previous saved state" >&2
fi
if [ -n "$ck" ] && [ -f "$ck/fingerprint" ] && [ "$(cat "$ck/fingerprint")" = "$fp" ] && [ -f "$ck/gadma/params_file" ]; then
    rm -rf resume_from
    cp -r "$ck/gadma" resume_from
    prev=$(cat "$ck/runtime_seconds" 2>/dev/null || echo 0)
    n_res=$(( $(cat "$ck/n_resumes" 2>/dev/null || echo 0) + 1 ))
    resume=(--resume resume_from)
    # archive the per-repeat logs this checkpoint holds (GADMA starts them afresh on resume)
    sig=$(cat resume_from/*/eval_file resume_from/*/GADMA_GA.log 2>/dev/null | md5sum | cut -d' ' -f1)
    if [ "$sig" != "$(cat "$ck/history/last_signature" 2>/dev/null)" ]; then
        k=$(n_segments "$ck/history")
        seg="$ck/history/segment_$(printf '%03d' $(( k + 1 )))"
        for r in resume_from/*/; do
            rn=$(basename "$r")
            [ -f "$r/eval_file" ] || [ -f "$r/GADMA_GA.log" ] || continue
            mkdir -p "$seg/$rn"
            for f in eval_file GADMA_GA.log; do [ -f "$r/$f" ] && cp "$r/$f" "$seg/$rn/"; done
        done
        [ -d "$seg" ] && echo "$sig" > "$ck/history/last_signature"
    fi
    echo "[demorigin] resuming GADMA from checkpoint $ck (resume #$n_res; ${prev}s already spent)" >&2
elif [ -n "$ck" ] && [ -d "$ck" ]; then
    # not reusable: kept aside (the last one only) rather than deleted, so an unexpected mismatch can be undone
    why="incomplete (no saved GADMA state)"
    [ -f "$ck/fingerprint" ] && [ "$(cat "$ck/fingerprint")" != "$fp" ] && why="from different inputs"
    [ -f "$ck/fingerprint" ] || why="incomplete (no fingerprint)"
    rm -rf "$ck.discarded"
    mv "$ck" "$ck.discarded"
    echo "[demorigin] checkpoint $ck is $why: starting fresh (old checkpoint moved to $ck.discarded)" >&2
fi
start=$(date +%s)

checkpoint() {
    [ -n "$ck" ] && [ -d "$out" ] || return 0
    [ "$(n_saved "$out")" -ge "$(n_saved "$ck/gadma")" ] || return 0
    [ "$(n_saved "$out")" -gt 0 ] || return 0
    mkdir -p "$ck" || return 0
    rm -rf "$ck/gadma.tmp"
    cp -r "$out" "$ck/gadma.tmp" 2>/dev/null || return 0
    echo "$fp" > "$ck/fingerprint"        # before the renames: a kill between them still leaves it
    rm -rf "$ck/gadma.old"
    [ -d "$ck/gadma" ] && mv "$ck/gadma" "$ck/gadma.old"
    mv "$ck/gadma.tmp" "$ck/gadma"
    rm -rf "$ck/gadma.old"
    record
}

# attempt bookkeeping, written even when no newer state could be copied (an attempt killed before
# its first checkpoint still cost time and still was a resume)
record() {
    [ -n "$ck" ] && [ -f "$ck/fingerprint" ] || return 0
    echo $(( prev + $(date +%s) - start )) > "$ck/runtime_seconds"
    echo "$n_res" > "$ck/n_resumes"
}

gadma_patched.py -p "$params" "${resume[@]}" &
gpid=$!
# GADMA runs its repeats in worker processes: stop them with it, or they keep computing as orphans
stop_gadma() { kill -TERM $(pgrep -P "$gpid" 2>/dev/null) "$gpid" 2>/dev/null; }
# The checkpoint loop. Asked to stop (TERM), it ends its sleep at once but finishes a save it is in the middle of:
# a sleep left behind holds the task's output pipe open, and the task then only ends when the sleep does (up to
# --gadma_checkpoint_minutes with its CPUs idle), and a half-made copy would collide with the final save below.
lpid=""
stop_loop() { [ -n "$lpid" ] && kill -TERM "$lpid" 2>/dev/null && wait "$lpid" 2>/dev/null; lpid=""; }
on_term() { stop_loop; checkpoint; record; stop_gadma; exit 143; }
trap on_term TERM INT

if [ -n "$ck" ]; then
    ( stop=0; nap=""
      trap 'stop=1; [ -n "$nap" ] && kill "$nap" 2>/dev/null' TERM
      trap '' INT
      while [ "$stop" -eq 0 ] && kill -0 "$gpid" 2>/dev/null; do
          sleep "$interval" > /dev/null 2>&1 & nap=$!
          wait "$nap" 2>/dev/null
          [ "$stop" -eq 0 ] && checkpoint
      done ) &
    lpid=$!
fi
rc=0
wait "$gpid" || rc=$?
stop_loop
if [ "$rc" -ne 0 ]; then
    checkpoint
    record
    exit "$rc"
fi
mkdir -p "$out"
printf '%s\t%s\t0\n' $(( prev + $(date +%s) - start )) "$n_res" > "$out/runtime.tsv"
if [ -n "$ck" ]; then
    if [ -d "$ck/history" ]; then
        mkdir -p "$out/resume_history"
        cp -r "$ck/history/"segment_* "$out/resume_history/" 2>/dev/null
    fi
    rm -rf "$ck/gadma" "$ck/gadma.tmp" "$ck/gadma.old" "$ck/history" "$ck/fingerprint" "$ck/runtime_seconds" "$ck/n_resumes"
    if [ "$keep_finished" = "true" ]; then
        mkdir -p "$ck"      # a fit shorter than one checkpoint interval never created it
        rm -rf "$ck/finished.tmp"
        if cp -r "$out" "$ck/finished.tmp" 2>/dev/null; then
            rm -rf "$ck/finished"
            mv "$ck/finished.tmp" "$ck/finished"
            echo "$fp" > "$ck/finished_fingerprint"
        fi
    else
        rm -rf "$ck"
        rmdir "$(dirname "$ck")" 2>/dev/null
    fi
fi
exit 0
