"""scripts/gadma_progress.py reads a running fit's work folder the way the pilot was checked by hand."""
import os
import subprocess
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
SCRIPT = os.path.join(ROOT, "scripts", "gadma_progress.py")


def _repeat(d, n, stages, evals, fitness):
    rd = os.path.join(d, str(n))
    os.makedirs(rd)
    for i in range(stages):
        open(os.path.join(rd, f"save_file_{i}"), "w").close()
    with open(os.path.join(rd, "eval_file"), "w") as fh:
        fh.write("x\n" * evals)
    with open(os.path.join(rd, "GADMA_GA.log"), "w") as fh:
        fh.write("Value of fitness: -20000.0\n")
        fh.write(f"Value of fitness: {fitness}\n")


def _log(d, lls, clock="[046:38:05]"):
    rows = "\n".join(f"Run {i + 1}\t{v}\t [Nanc = 1] [ model ]\tm" for i, v in enumerate(lls))
    with open(os.path.join(d, "GADMA.log"), "w") as fh:
        fh.write(f"start\n\n{clock}\nAll best by log-likelihood models\nNumber\tlog-likelihood\tModel\tUnits\n{rows}\n\n")


def _run(*args):
    return subprocess.run([sys.executable, SCRIPT, *args], capture_output=True, text=True, check=True).stdout


def test_first_batch_disagreeing(tmp_path):
    g = tmp_path / "fit__st122_gadma"
    g.mkdir()
    pilot = [-12491.83, -11478.48, -15871.27, -11455.36]          # best -11455.36: tolerance 11.5
    for i, v in enumerate(pilot, 1):
        _repeat(str(g), i, 2, 1000 * i, v)
    _log(str(g), sorted(pilot, reverse=True))
    out = _run(str(tmp_path))
    assert "== fit__st122" in out and "batch 1" in out and "46.6 h" in out
    assert "repeat   4: stage 2" in out and "-11455.36" in out
    assert "agreement: 1 of 4 repeats within 11.5 of the best (-11455.36, next best 23.1 below)" in out
    assert "need 3" in out and "another batch starts" in out


def test_second_batch_counts_merged_repeats(tmp_path):
    g = tmp_path / "fit_gadma"
    g.mkdir()
    for i, v in enumerate([-1000.0, -1050.0], 1):
        _repeat(str(g), i, 3, 10, v)
    _log(str(g), [-1000.0, -1050.0])
    b = tmp_path / "fit_gadma_b2"
    b.mkdir()
    for i, v in enumerate([-1000.5, -1000.8], 1):
        _repeat(str(b), i, 1, 5, v)
    _log(str(b), [-1000.5, -1000.8], clock="[002:30:00]")
    out = _run(str(tmp_path), "--min-agree", "3")
    assert "batch 2 (earlier batches merged: 2 repeats)" in out and "2.5 h" in out
    assert "agreement: 3 of 4" in out and "enough" in out


def test_folder_without_gadma_output(tmp_path):
    assert "no GADMA output folder" in _run(str(tmp_path))


def test_resumed_fit_shows_time_from_its_checkpoint(tmp_path):
    g = tmp_path / "fit__st211_gadma"
    g.mkdir()
    _repeat(str(g), 1, 1, 52, -13541.63)
    _log(str(g), [-13541.63], clock="[000:06:00]")
    ck = tmp_path / "ck" / "fit__st211"
    ck.mkdir(parents=True)
    (ck / "runtime_seconds").write_text("137626\n")
    (ck / "n_resumes").write_text("1\n")
    (tmp_path / ".command.sh").write_text(
        f'gadma_checkpointed.sh fit__st211.params fit__st211_gadma "{ck}" 900 true fit.fs\n'
        'gadma_checkpointed.sh batch$nb.params fit__st211_gadma_b$nb "$ckb" 900 true fit.fs\n')
    out = _run(str(tmp_path))
    assert "0.1 h since this attempt started" in out
    assert "resumed 1 time(s) from its checkpoint: 38.2 h on this batch in all" in out
