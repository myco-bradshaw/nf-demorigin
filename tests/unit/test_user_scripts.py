"""scripts/make_samplesheet.py and scripts/demorigin_setup.py (the user-facing helpers)."""
import csv
import json
import os
import subprocess
import sys

import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
SCRIPTS = os.path.join(ROOT, "scripts")
DATA = os.path.join(ROOT, "tests", "data")
sys.path.insert(0, SCRIPTS)


def run(name, *args, check=True, cwd=None):
    p = subprocess.run([sys.executable, os.path.join(SCRIPTS, name), *map(str, args)], capture_output=True,
                       text=True, cwd=cwd)
    if check and p.returncode != 0:
        raise AssertionError(f"{name} failed ({p.returncode}):\n{p.stdout}\n{p.stderr}")
    return p


def rows(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t" if str(path).endswith((".tsv", ".txt")) else ","))


def touch(d, *names):
    for n in names:
        p = d / n
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(b"")


def test_reads_pairs_lanes_and_prefix_matching(tmp):
    touch(tmp / "reads", "run1/PC12_S3_L001_R1_001.fastq.gz", "run1/PC12_S3_L001_R2_001.fastq.gz",
          "run1/PC12_S3_L002_R1_001.fastq.gz", "run1/PC12_S3_L002_R2_001.fastq.gz",
          "run1/PC1_S1_L001_R1_001.fastq.gz", "run1/PC1_S1_L001_R2_001.fastq.gz",
          "run2/pc7.1.fq.gz", "run2/pc7.2.fq.gz", "run2/Herb-1904_single.fastq.gz", "run2/PC9.bam",
          "run2/PC10.g.vcf.gz", "run2/stray_R2.fq.gz")
    (tmp / "m.csv").write_text("Sample ID,Pop,Collection date,Lat,Lon\nPC1,Asia,2019-05-02,25,100\n"
                               "PC12,Asia,2020,26,101\nPC7,Brazil,2015,-15,-47\nHerb-1904,Brazil,c. 1904,-14,-48\n"
                               "PC9,Australia,2001,-27,153\nPC10,Australia,,-28,152\nPC99,Mexico,2010,19,-99\n")
    p = run("make_samplesheet.py", "reads", "--reads", tmp / "reads", "--metadata", tmp / "m.csv",
            "--out", tmp / "o" / "sheet.tsv", "--relative", "--pop-coords", tmp / "o" / "pc.csv", "--min-per-pop", 2)
    r = rows(tmp / "o" / "sheet.tsv")
    by = {}
    for x in r:
        by.setdefault(x["sample"], []).append(x)
    assert set(by) == {"PC1", "PC12", "PC7", "Herb-1904", "PC9", "PC10"}
    assert len(by["PC12"]) == 2 and len(by["PC1"]) == 1          # PC1 does not take PC12's lanes
    assert by["PC7"][0]["fastq_2"].endswith("pc7.2.fq.gz")         # case-insensitive, .1/.2 mates
    assert by["Herb-1904"][0]["fastq_2"] == "" and by["Herb-1904"][0]["year"] == "1904"
    assert by["PC9"][0]["bam"] and by["PC10"][0]["gvcf"] and by["PC10"][0]["year"] == ""
    assert not os.path.isabs(by["PC1"][0]["fastq_1"])
    assert "stray_R2" in p.stderr and "PC99" in p.stderr
    pc = {x["population"]: x for x in rows(tmp / "o" / "pc.csv")}
    assert float(pc["Asia"]["latitude"]) == pytest.approx(25.5, abs=0.01)
    # the sheet passes its own check, with relative paths resolved from its folder
    run("make_samplesheet.py", "check", tmp / "o" / "sheet.tsv", "--min-per-pop", 2)


def test_reads_on_bundled_test_data_matches_its_samplesheet(tmp):
    src = rows(os.path.join(DATA, "calling", "samplesheet.csv"))
    seen = {}
    for r in src:
        seen.setdefault(r["sample"], r)
    with open(tmp / "meta.tsv", "w") as fh:
        fh.write("specimen\tpopulation\tyear\tmuseum\n")
        for s, r in seen.items():
            fh.write(f"{s}\t{r['population']}\t{r['year']}\t{r['is_historical']}\n")
    run("make_samplesheet.py", "reads", "--reads", os.path.join(DATA, "calling", "reads"), "--metadata",
        tmp / "meta.tsv", "--out", tmp / "s.csv", "--library-regex", "lib[A-Za-z0-9]+")
    got = rows(tmp / "s.csv")
    key = lambda x: (x["sample"], os.path.basename(x["fastq_1"]))  # noqa: E731
    assert sorted(map(key, got)) == sorted(map(key, src))
    lib = {os.path.basename(x["fastq_1"]): x["library"] for x in got}
    assert lib["P1_3_libA_R1.fastq.gz"] == "P1_3_libA" and lib["P0_0_R1.fastq.gz"] == ""
    hist = {x["sample"]: x["is_historical"] for x in got}
    assert hist["P1_3"] == "true" and hist["P0_0"] == "false" and hist["P2_3"] == ""


def test_vcf_popmap_years_coords(tmp):
    pm = dict(line.split() for line in open(os.path.join(DATA, "popmap_raw.txt")))
    yr = {r["sample"]: r["year"] for r in rows(os.path.join(DATA, "sample_years.csv"))}
    with open(tmp / "m.csv", "w") as fh:
        fh.write("voucher,pop,collection_year\n")
        for s, p in pm.items():
            fh.write(f"{s},{p},{yr.get(s, 'NA')}\n")
    run("make_samplesheet.py", "vcf", "--vcf", os.path.join(DATA, "raw.vcf.gz"), "--metadata", tmp / "m.csv",
        "--popmap", tmp / "pm.txt", "--sample-years", tmp / "y.csv", "--outgroup-pop", "OUT")
    assert dict(line.split() for line in open(tmp / "pm.txt")) == pm
    assert {r["sample"]: r["year"] for r in rows(tmp / "y.csv")} == {s: "NA" if yr.get(s, "NA") in ("NA", "N/A") else yr[s] for s in pm}


def test_check_reports_pipeline_errors(tmp):
    touch(tmp, "a_R1.fq.gz", "a_R2.fq.gz", "b.g.vcf.gz")
    (tmp / "bad.csv").write_text(
        "sample,population,fastq_1,fastq_2,bam,is_historical,year,library,gvcf\n"
        "A,P1,a_R1.fq.gz,a_R2.fq.gz,,true,1920,,\n"
        "A,P2,a_R1.fq.gz,,,false,1921,,\n"            # other population, is_historical, year; same file twice
        "B,P1,,,,,,,b.g.vcf.gz\n"
        "B,P1,missing_R1.fq.gz,,,,,,\n"               # gvcf not alone; missing file
        "C D,P1,a_R2.fq.gz,,,maybe,19x,,\n")
    p = run("make_samplesheet.py", "check", tmp / "bad.csv", check=False)
    assert p.returncode == 1
    for msg in ("different populations", "disagree on is_historical", "disagree on the year", "same file",
                "gvcf row must be the sample's only row", "file not found", "letters, digits",
                "is_historical must be", "four-digit year"):
        assert msg in p.stderr, msg


def test_metadata_name_cleaning_and_column_aliases(tmp):
    import make_samplesheet as ms
    (tmp / "m.tsv").write_text("Specimen\tRegion\tDate collected\tDecimal Latitude\tDecimal Longitude\n"
                               "PC 1\tSouth America\t12/03/1955\t-10\t-60\nPC2\tSouth America\tNA\t-12\t-62\n")
    prob = ms.Problems()

    class A:
        sample_col = pop_col = year_col = exclude_pops = None
    meta = ms.load_metadata(str(tmp / "m.tsv"), A, prob)
    assert list(meta) == ["PC_1", "PC2"]
    assert meta["PC_1"]["population"] == "South_America" and meta["PC_1"]["year"] == 1955
    assert meta["PC2"]["year"] is None and meta["PC2"]["latitude"] == -12
    assert any("were changed" in w for w in prob.warnings)
    assert ms.centroid([(0, 179), (0, -179)])[1] in (180.0, -180.0)   # across the antimeridian


def test_setup_writes_a_runnable_folder(tmp):
    pm = dict(line.split() for line in open(os.path.join(DATA, "popmap_raw.txt")))
    sc = {r["sample"]: r for r in rows(os.path.join(DATA, "sample_coords.csv"))}
    with open(tmp / "m.csv", "w") as fh:
        fh.write("sample,population,lat,lon\n")
        for s, p in pm.items():
            c = sc.get(s, {})
            fh.write(f"{s},{p},{c.get('latitude', '')},{c.get('longitude', '')}\n")
    ans = {"route": "vcf", "vcf": os.path.join(DATA, "raw.vcf.gz"), "make_tables": "y", "metadata": str(tmp / "m.csv"),
           "outgroup_pop": "OUT", "pop_sets": "P0,P2,P4", "mutation_rate": 1e-8, "callable_length": 40000000,
           "generation_time": 1, "profile": "docker", "executor": "slurm", "slurm_options": "--account=lab",
           "max_memory": "8.GB", "max_cpus": 4}
    (tmp / "a.json").write_text(json.dumps(ans))
    p = run("demorigin_setup.py", "--run-dir", tmp / "run", "--answers", tmp / "a.json", "-y", check=False)
    assert p.returncode == 0, p.stdout + p.stderr
    d = tmp / "run"
    P = json.loads((d / "params.json").read_text())
    assert P["popmap"] == str(d / "popmap.txt") and P["pop_coords"] == str(d / "pop_coords.csv")
    assert P["outgroup_pop"] == "OUT" and P["gadma_container"].startswith("demorigin-gadma:")
    assert "calling_container" not in P                       # VCF route: no calling image
    cfg = (d / "demorigin.config").read_text()
    assert "executor = 'slurm'" in cfg
    # per-task ceilings live in the config as resourceLimits, never as max_* params (nf-core convention)
    assert "resourceLimits = [ cpus: 4, memory: 8.GB, time: 72.h ]" in cfg
    assert not {"max_cpus", "max_memory", "max_time"} & set(P)
    assert "#SBATCH --account=lab" in (d / "submit_slurm.sh").read_text()
    assert "Dockerfile.gadma" in (d / "build_containers.sh").read_text()
    assert os.access(d / "run_demorigin.sh", os.X_OK)
    # a bad population set is caught before running
    ans["pop_sets"] = "P0,P9"
    (tmp / "b.json").write_text(json.dumps(ans))
    p = run("demorigin_setup.py", "--run-dir", tmp / "run2", "--answers", tmp / "b.json", "-y", check=False)
    assert p.returncode == 1 and "unknown population(s) P9" in p.stdout + p.stderr


def test_setup_interactive_prompts(monkeypatch):
    import demorigin_setup as ds
    ask = ds.Asker({}, assume_yes=False)
    ask.interactive = True
    replies = iter(["maybe", "reads", "", "abc", "2e-9", "", "0.5,0.2", "1,2"])
    monkeypatch.setattr("builtins.input", lambda prompt="": next(replies))
    assert ask.ask("route", "route", "vcf", choices=["vcf", "reads"]) == "reads"     # 'maybe' re-asked
    assert ask.ask("x", "optional", None) is None
    assert ask.ask("mu", "rate", kind="float", check=ds.positive) == 2e-9               # 'abc' re-asked
    assert ask.ask("g", "range", "", check=ds.range_check) is None
    assert ask.ask("g2", "range", "", check=ds.range_check) == "1,2"                      # '0.5,0.2' re-asked
    assert ask.answers["route"] == "reads"


def test_alias_column_matches_catalog_numbers(tmp):
    touch(tmp / "r", "Psilocybe_cubensis_NY-1593935_R1.fastq.gz", "Psilocybe_cubensis_NY-1593935_R2.fastq.gz",
          "Psilocybe_cubensis_NY-761563_Holotype_R1.fastq.gz", "Psilocybe_cubensis_NY-761563_Holotype_R2.fastq.gz",
          "Psilocybe_cubensis_C1-1_R1.fastq.gz", "Psilocybe_cubensis_C1-1_R2.fastq.gz",
          "Psilocybe_cubensis_C1-4_R1.fastq.gz", "Psilocybe_cubensis_C1-4_R2.fastq.gz", "Other_sp_X1_R1.fastq.gz")
    (tmp / "m.tsv").write_text("Sample_name\tCatalog\tGlobalPop\tYear collected \n"
                               "Psilocybe_cubensis_NY1593935\tNY-1593935\tAntilles\t1916\n"
                               "Stropharia_cubenesis_NY-761563_Holotype\tNY-761563\tAntilles\t1904\n"
                               "Psilocybe_cubensis_C1-1\tmcktag\tOceania\t2021\n"
                               "Psilocybe_cubensis_C1-4\tmcktag\tOceania\t2021\n")
    (tmp / "og.tsv").write_text("Sample_name\tGlobalPop\nOther_sp_X1\tOUTGROUP\n")
    p = run("make_samplesheet.py", "reads", "--reads", tmp / "r", "--metadata", tmp / "m.tsv", tmp / "og.tsv",
            "--pop-col", "GlobalPop", "--alias-col", "Catalog", "--out", tmp / "s.tsv", "--min-per-pop", 1)
    got = {r["sample"]: r for r in rows(tmp / "s.tsv")}
    assert got["Psilocybe_cubensis_NY1593935"]["fastq_1"].endswith("NY-1593935_R1.fastq.gz")
    assert got["Stropharia_cubenesis_NY-761563_Holotype"]["year"] == "1904"
    assert got["Psilocybe_cubensis_C1-4"]["fastq_1"].endswith("C1-4_R1.fastq.gz")   # name match, not the shared alias
    assert got["Other_sp_X1"]["fastq_2"] == ""                                     # single-end, from the 2nd table
    assert "mcktag" in p.stderr and "matched by an alternative ID" in p.stderr


def test_setup_answers_paths_are_relative_to_the_answers_file(tmp):
    import shutil
    d = tmp / "proj"
    (d / "data").mkdir(parents=True)
    for f in ("raw.vcf.gz", "popmap_raw.txt", "coords.csv"):
        shutil.copy(os.path.join(DATA, f), d / "data" / f)
    ans = {"route": "vcf", "vcf": "data/raw.vcf.gz", "make_tables": "n", "popmap": "data/popmap_raw.txt",
           "pop_coords": "data/coords.csv", "outgroup_pop": "OUT", "pop_sets": "P0,P2,P4", "profile": "conda",
           "executor": "local", "max_memory": "4.GB", "max_cpus": 2}
    (d / "answers.json").write_text(json.dumps(ans))
    p = run("demorigin_setup.py", "--run-dir", tmp / "run", "--answers", d / "answers.json", "-y", check=False,
            cwd=str(tmp))                                     # run from elsewhere
    assert p.returncode == 0, p.stdout + p.stderr
    P = json.loads((tmp / "run" / "params.json").read_text())
    assert P["vcf"] == str(d / "data" / "raw.vcf.gz") and os.path.isabs(P["pop_coords"])


def test_singularity_images_build_without_docker(tmp):
    ans = {"route": "reads", "reference": os.path.join(DATA, "calling", "reference.fa"), "make_tables": "n",
           "input": os.path.join(DATA, "calling", "samplesheet.csv"),
           "pop_coords": os.path.join(DATA, "calling", "coords.csv"), "profile": "singularity", "executor": "local",
           "max_memory": "4.GB", "max_cpus": 2}
    (tmp / "a.json").write_text(json.dumps(ans))
    p = run("demorigin_setup.py", "--run-dir", tmp / "run", "--answers", tmp / "a.json", "-y", check=False)
    assert p.returncode == 0, p.stdout + p.stderr
    b = (tmp / "run" / "build_containers.sh").read_text()
    code = [ln for ln in b.splitlines() if ln.strip() and not ln.startswith("#")]
    assert not any("docker" in ln for ln in code)
    assert "build_singularity.sh" in b and b.rstrip().endswith("python gadma tools calling")
    P = json.loads((tmp / "run" / "params.json").read_text())
    assert P["calling_container"].endswith(".sif") and "-profile test,singularity" in (tmp / "run" / "test_setup.sh").read_text()


def test_definition_files_mirror_the_dockerfiles():
    import re
    cdir = os.path.join(ROOT, "containers")
    for name, df in (("python", "Dockerfile"), ("gadma", "Dockerfile.gadma"), ("tools", "Dockerfile.tools"),
                     ("calling", "Dockerfile.calling")):
        d = open(os.path.join(cdir, df)).read()
        s = open(os.path.join(cdir, f"demorigin-{name}.def")).read()
        base = re.search(r"^FROM (\S+)", d, re.M).group(1)
        env = re.search(r"COPY .*? (environment\S*\.yml) ", d).group(1)
        # not under /tmp: Apptainer mounts a fresh /tmp over the image during %post, hiding files copied there
        assert f"From: {base}" in s and f"{env} /opt/{env}" in s and f"-f /opt/{env}" in s and "/tmp/" not in s
        assert os.path.exists(os.path.join(cdir, env))
    assert os.access(os.path.join(cdir, "build_singularity.sh"), os.X_OK)


def test_setup_tiered_clark_partitions(tmp):
    # an answers file from before 1.22.0 ("clark") still gives the tiered scheme with Clark's partitions
    ans = {"route": "vcf", "vcf": os.path.join(DATA, "raw.vcf.gz"), "make_tables": "n",
           "popmap": os.path.join(DATA, "popmap_raw.txt"), "pop_coords": os.path.join(DATA, "coords.csv"),
           "outgroup_pop": "OUT", "pop_sets": "P0,P2,P4", "profile": "singularity", "executor": "slurm",
           "slurm_scheme": "clark", "slurm_options": "--account=lab"}
    (tmp / "a.json").write_text(json.dumps(ans))
    p = run("demorigin_setup.py", "--run-dir", tmp / "run", "--answers", tmp / "a.json", "-y", check=False)
    assert p.returncode == 0, p.stdout + p.stderr
    d = tmp / "run"
    cfg = (d / "demorigin.config").read_text()
    assert f"includeConfig '{d / 'slurm_tiered.config'}'" in cfg and "--account=lab" in cfg
    assert "params.slurm_queues = 'day-long-cpu,week-long-cpu,bio'" in cfg
    assert "queue = " not in cfg                               # partitions come from the tiered file
    tiered = (d / "slurm_tiered.config").read_text()
    assert "slurm_queues" in tiered and "withName: 'GADMA'" in tiered
    # params.json must not carry max_* or it would override the tiered file's ceilings
    P = json.loads((d / "params.json").read_text())
    assert not {"max_cpus", "max_memory", "max_time"} & set(P)
    # Nextflow >= 26.04 would read options passed to these scripts (--gadma_repeats 10) as text
    for script in ("run_demorigin.sh", "test_setup.sh"):
        assert "export NXF_SYNTAX_PARSER=v1" in (d / script).read_text()
    head = (d / "submit_slurm.sh").read_text()
    assert "#SBATCH --partition=bio" in head and "--cpus-per-task=2" in head and "--time=90-00:00:00" in head


def test_setup_tiered_own_partitions_and_population_choice(tmp):
    # 1.22.0: any cluster's partitions; populations and samples chosen at setup; optional threshold year
    ans = {"route": "vcf", "vcf": os.path.join(DATA, "raw.vcf.gz"), "make_tables": "n",
           "popmap": os.path.join(DATA, "popmap_raw.txt"), "pop_coords": os.path.join(DATA, "coords.csv"),
           "outgroup_pop": "OUT", "populations": "P0, P2,P4", "exclude_samples": "s1",
           "pop_sets": "P0,P2,P4", "mutation_rate": 1e-8, "callable_length": 1000000, "generation_time": 1,
           "dating_threshold_year": 1800,
           "profile": "singularity", "executor": "slurm", "slurm_scheme": "tiered",
           "slurm_queues": "short,medium,long", "slurm_hours": "4,48,720"}
    (tmp / "a.json").write_text(json.dumps(ans))
    p = run("demorigin_setup.py", "--run-dir", tmp / "run", "--answers", tmp / "a.json", "-y", check=False)
    assert p.returncode == 0, p.stdout + p.stderr
    d = tmp / "run"
    cfg = (d / "demorigin.config").read_text()
    assert "params.slurm_queues = 'short,medium,long'" in cfg and "params.slurm_hours  = '4,48,720'" in cfg
    assert "#SBATCH --partition=long" in (d / "submit_slurm.sh").read_text()
    P = json.loads((d / "params.json").read_text())
    assert P["populations"] == "P0,P2,P4" and P["exclude_samples"] == "s1"
    assert P["dating_threshold_year"] == 1800
    # an unknown population is caught at setup
    ans["populations"] = "P0,P9"
    (tmp / "b.json").write_text(json.dumps(ans))
    p = run("demorigin_setup.py", "--run-dir", tmp / "run2", "--answers", tmp / "b.json", "-y", check=False)
    assert p.returncode != 0 and "P9" in p.stdout + p.stderr


def test_tiered_config_has_no_fixed_partition_names():
    s = open(os.path.join(ROOT, "conf", "slurm_tiered.config")).read()
    body = s[s.index("process {"):]
    assert "'day-long-cpu'" not in body and "'bio'" not in body and "params.slurm_queues" in body


def test_setup_reuses_images_built_by_an_earlier_version(tmp):
    import demorigin_setup as ds
    (tmp / "images").mkdir()
    for f in ("demorigin-python-1.9.0.sif", "demorigin-python-1.18.1.sif", "demorigin-gadma-1.18.1.sif.build.log"):
        (tmp / "images" / f).write_text("")
    assert ds.existing_image(str(tmp / "images"), "python").endswith("demorigin-python-1.18.1.sif")
    assert ds.existing_image(str(tmp / "images"), "gadma") is None
    assert ds.existing_image(str(tmp / "nowhere"), "python") is None


def test_gadma_image_can_compile_dadi():
    # dadi has no Linux wheel on PyPI: pip builds it from source, which needs gcc and libc headers
    # installed before the environment (the 1.18 images failed with "No such file or directory: 'gcc'")
    cdir = os.path.join(ROOT, "containers")
    for f in ("demorigin-gadma.def", "Dockerfile.gadma"):
        s = open(os.path.join(cdir, f)).read()
        assert "gcc libc6-dev" in s and s.index("gcc libc6-dev") < s.index("micromamba install"), f


def test_cpu_count_reaches_containers():
    # Steps that read DEMORIGIN_CPUS get it from beforeScript, on the compute node. Containers start with a
    # cleared environment, so every engine must pass it in; before 1.21.1 it did not, and GADMA, its CIs,
    # the CI refits and MUSEUM_BIAS ran on 1 CPU under Singularity (a 20-refit task took over 5 days).
    import glob
    import re
    users = []
    for f in glob.glob(os.path.join(ROOT, "modules", "local", "*", "main.nf")):
        s = open(f).read()
        if "DEMORIGIN_CPUS" in s:
            users.append(f)
            assert 'beforeScript { "export DEMORIGIN_CPUS=${task.cpus}" }' in s, f
    assert len(users) >= 4
    cfg = open(os.path.join(ROOT, "nextflow.config")).read()
    for engine in ("docker", "singularity", "apptainer"):
        m = re.search(rf"^{engine}\.envWhitelist\s*=\s*'([^']*)'", cfg, re.M)
        assert m and "DEMORIGIN_CPUS" in m.group(1).split(","), engine
