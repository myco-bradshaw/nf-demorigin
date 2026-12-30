"""bin/gadma_checkpointed.sh keeps a fit's progress when a save was interrupted, and never deletes a
checkpoint it cannot use (seen on the cluster: a job killed for memory mid-save lost 1.5 days of a fit)."""
import os
import stat
import subprocess

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
WRAPPER = os.path.join(ROOT, "bin", "gadma_checkpointed.sh")

FAKE_GADMA = "#!/usr/bin/env bash\necho 'GADMA 2.0.3'\n"
# stand-in for GADMA: records whether it was asked to resume, then writes a finished-looking output folder
FAKE_PATCHED = """#!/usr/bin/env bash
[ "$1" = "--patch-id" ] && { echo patch1; exit 0; }
params=$2; out=$(sed -n 's/^Output directory: //p' "$params")
mkdir -p "$out/1"; echo x > "$out/params_file"; echo s > "$out/1/save_file"
[ "${3:-}" = "--resume" ] && echo "resumed from $4" > "$out/resumed.txt"
exit 0
"""


def _exe(path, text):
    with open(path, "w") as fh:
        fh.write(text)
    os.chmod(path, os.stat(path).st_mode | stat.S_IEXEC)


def _setup(tmp):
    bindir = tmp / "fakebin"
    bindir.mkdir()
    _exe(str(bindir / "gadma"), FAKE_GADMA)
    _exe(str(bindir / "gadma_patched.py"), FAKE_PATCHED)
    work = tmp / "work"
    work.mkdir()
    (work / "fit.params").write_text("Output directory: fit_gadma\nNumber of repeats: 2\n")
    (work / "fit.fs").write_text("3 3 unfolded\n")
    env = dict(os.environ, PATH=f"{bindir}:{os.environ['PATH']}")
    return work, env


def _run(work, env, ck):
    return subprocess.run(["bash", WRAPPER, "fit.params", "fit_gadma", str(ck), "1", "false", "fit.fs"],
                          cwd=work, env=env, capture_output=True, text=True)


def _fingerprint(work, env, tmp):
    """The fingerprint the wrapper computes for these inputs, as a finished run records it."""
    ck = tmp / "probe_ck"
    subprocess.run(["bash", WRAPPER, "fit.params", "probe_gadma", str(ck), "1", "true", "fit.fs"],
                   cwd=work, env=env, capture_output=True, text=True, check=True)
    return (ck / "finished_fingerprint").read_text().strip()


def _checkpoint_with_old_only(ck, fp):
    (ck / "gadma.old" / "1").mkdir(parents=True)
    (ck / "gadma.old" / "params_file").write_text("x\n")
    (ck / "gadma.old" / "1" / "save_file").write_text("s\n")
    (ck / "fingerprint").write_text(fp + "\n")
    (ck / "runtime_seconds").write_text("137626\n")


def test_interrupted_save_is_recovered_and_resumed(tmp_path):
    work, env = _setup(tmp_path)
    fp = _fingerprint(work, env, tmp_path)
    assert len(fp) == 32
    ck = tmp_path / "ck"
    _checkpoint_with_old_only(ck, fp)
    r = _run(work, env, ck)
    assert r.returncode == 0, r.stderr
    assert "a save was interrupted; restored the previous saved state" in r.stderr
    assert "resuming GADMA from checkpoint" in r.stderr and "137626s already spent" in r.stderr
    assert (work / "fit_gadma" / "resumed.txt").exists()
    assert (work / "fit_gadma" / "runtime.tsv").read_text().split("\t")[1] == "1"


def test_unusable_checkpoint_is_kept_aside(tmp_path):
    work, env = _setup(tmp_path)
    ck = tmp_path / "ck"
    _checkpoint_with_old_only(ck, "0" * 32)          # another fingerprint: other inputs
    r = _run(work, env, ck)
    assert r.returncode == 0, r.stderr
    assert "from different inputs: starting fresh" in r.stderr
    assert (tmp_path / "ck.discarded" / "gadma" / "params_file").exists()   # recovered, then kept aside
    assert not (work / "fit_gadma" / "resumed.txt").exists()


def test_same_fit_under_another_name_is_resumed(tmp_path):
    # a population set written in another order (or --topologies fixed instead of all) renames its fits
    work, env = _setup(tmp_path)
    fp = _fingerprint(work, env, tmp_path)
    root = tmp_path / "cks"
    old, other, new = root / "A-B-C__C-A-B__st211", root / "A-B-C__A-B-C__st211", root / "C-A-B__C-A-B__st211"
    _checkpoint_with_old_only(old, fp)
    _checkpoint_with_old_only(other, "0" * 32)
    r = _run(work, env, new)
    assert r.returncode == 0, r.stderr
    assert f"copied {old} to {new}" in r.stderr and "137626s already spent" in r.stderr
    assert (work / "fit_gadma" / "resumed.txt").exists()
    assert (old / "gadma.old" / "params_file").exists() and (other / "fingerprint").exists()   # left as they were
    assert not (root / (new.name + ".adopting")).exists()


def test_finished_fit_under_another_name_is_reused(tmp_path):
    work, env = _setup(tmp_path)
    _fingerprint(work, env, tmp_path)               # leaves a finished fit in tmp_path/probe_ck
    (tmp_path / "ci_refit").mkdir()                 # folders without a fingerprint are ignored
    r = _run(work, env, tmp_path / "renamed")
    assert r.returncode == 0, r.stderr
    assert "saved under another name" in r.stderr and "reusing finished GADMA result" in r.stderr
    assert (work / "fit_gadma" / "runtime.tsv").read_text().split("\t")[2].strip() == "1"


def test_discarded_checkpoint_comes_back_with_its_inputs(tmp_path):
    # other inputs were run in between: the first ones find their state in <name>.discarded, and the state
    # that takes its place there is the one it replaces
    work, env = _setup(tmp_path)
    ck = tmp_path / "ck"
    _checkpoint_with_old_only(tmp_path / "ck.discarded", _fingerprint(work, env, tmp_path / "p"))
    _checkpoint_with_old_only(ck, "0" * 32)
    r = _run(work, env, ck)
    assert r.returncode == 0, r.stderr
    assert "resuming GADMA from checkpoint" in r.stderr
    assert (tmp_path / "ck.discarded" / "fingerprint").read_text().strip() == "0" * 32
