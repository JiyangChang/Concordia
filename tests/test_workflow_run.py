"""Tests that run Snakemake itself or a rule's own shell command (things unit tests of the scripts do not show)."""
import os
import re
import shutil
import signal
import subprocess
import sys
import time

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
needs_snakemake = pytest.mark.skipif(not shutil.which("snakemake"), reason="needs snakemake")

SMK = """
import sys
sys.path.insert(0, {lib!r})
from shell_script import SH
rule a:
    output: "a.txt"
    params: script="s/scripts/a.sh"
    log: out="s/logs/a.out", err="s/logs/a.err"
    shell:
        SH('''
        n=$(cat n 2>/dev/null || echo 0); n=$((n+1)); echo $n > n
        echo "out of attempt $n"; echo "err of attempt $n" >&2
        [ $n -ge 3 ] || exit 1
        touch {{output}}
        ''')
"""


@needs_snakemake
def test_failed_attempt_logs_kept(tmp_path):
    """Snakemake removes the log files before every attempt: the logs of failed ones must survive as .attempt<N>."""
    (tmp_path / "Snakefile").write_text(SMK.format(lib=os.path.join(ROOT, "workflow", "lib")))
    r = subprocess.run(["snakemake", "-c1", "-T", "2", "-d", str(tmp_path), "-s", str(tmp_path / "Snakefile")],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    logs = tmp_path / "s" / "logs"
    for k in (1, 2):
        assert f"out of attempt {k}" in (logs / f"a.out.attempt{k}").read_text()
        assert f"err of attempt {k}" in (logs / f"a.err.attempt{k}").read_text()
    assert "out of attempt 3" in (logs / "a.out").read_text()
    assert not (logs / "a.out.attempt3").exists()                       # the successful attempt is no failure


def _sh(tmp_path, cmd):
    from shell_script import SH

    class NS:
        pass
    params, log = NS(), NS()
    params.script, log.out, log.err = (str(tmp_path / x) for x in ("scripts/x.sh", "logs/x.out", "logs/x.err"))
    return SH(cmd).format(params=params, log=log, rule="x")


def test_logs_kept_on_sigterm(tmp_path):
    """scancel / time limit: SLURM sends SIGTERM to all processes of the job."""
    p = subprocess.Popen(["bash", "-euo", "pipefail", "-c", _sh(tmp_path, "echo started\nsleep 30")],
                         start_new_session=True)
    f = tmp_path / "logs" / "x.out"
    for _ in range(100):
        if f.exists() and "started" in f.read_text():
            break
        time.sleep(0.05)
    os.killpg(p.pid, signal.SIGTERM)
    assert p.wait(timeout=10) != 0
    assert "started" in (tmp_path / "logs" / "x.out.attempt1").read_text()


def _genome_input_command(inp, out):
    """The shell command of rule genome_input with input / output filled in."""
    s = open(os.path.join(ROOT, "workflow", "rules", "data.smk")).read()
    s = s[s.index("rule genome_input:"):s.index("rule rename_seqids:")]
    cmd = re.search(r'SH\("""\n(.*?)"""', s, re.S).group(1)
    return cmd.format(input=inp, output=out)


@pytest.mark.skipif(not shutil.which("seqkit"), reason="needs seqkit")
def test_genome_input_long_lines(tmp_path):
    """One line per chromosome is regular for faidx, but too long for BUSCO's stats.sh: a wrapped copy is written."""
    seq = "ACGTTGCAAC" * 110000                                           # 1.1 Mb
    cases = {"long": (f">c1\n{seq}\n>c2\nACGT\n", False), "short": (">c1\nACGTACGT\n>c2\nACGT\n", True),
             "wrapped": (">c1\n" + "ACGTACGTAC\n" * 5 + "ACG\n", True), "irregular": (">c1\nACGT\nACGTAC\nAC\n", False)}
    for name, (txt, linked) in cases.items():
        inp, out = tmp_path / f"{name}.fa", tmp_path / f"{name}.out.fa"
        inp.write_text(txt)
        for _ in range(2):                                               # a second run must not damage the input
            subprocess.run(["bash", "-euo", "pipefail", "-c", _genome_input_command(inp, out)], check=True,
                           capture_output=True)
        assert inp.read_text() == txt
        assert out.is_symlink() == linked, name
        flat = lambda t: re.sub(r"\n(?!>)", "", t.replace("\n>", "\n\n>"))  # noqa: E731
        assert flat(out.read_text()).replace("\n", "") == flat(txt).replace("\n", ""), name
        assert max(map(len, out.read_text().splitlines())) <= 60, name


def _requests(tmp_path, name, args):
    out = tmp_path / name
    cfg = open(os.path.join(ROOT, "tests", "config.test.yaml")).read()
    cfg = re.sub(r"(?m)^outdir:.*$", f"outdir: {out}", cfg)
    (tmp_path / f"{name}.yaml").write_text(cfg)
    target = f"{out}/07_Report/resource_requests.tsv"
    r = subprocess.run(["snakemake", "-s", "workflow/Snakefile", "--configfile", str(tmp_path / f"{name}.yaml"),
                        "--nolock", "-c1", target, *args], cwd=ROOT, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-2000:]
    return {f[0]: f[1:4] for f in (l.split("\t") for l in open(target))}


@needs_snakemake
def test_resources_default_with_profile(tmp_path):
    """The mem_mb of the profile's default-resources must not replace resources.default; set-resources must win."""
    pytest.importorskip("snakemake_executor_plugin_slurm")
    plain = _requests(tmp_path, "plain", [])
    prof = _requests(tmp_path, "prof", ["--profile", "profiles/slurm", "--executor", "local"])
    assert plain == prof
    assert plain["genome_input"][1] == "16384" and plain["merge_bam"][1] == "32768"
    sets = _requests(tmp_path, "sets", ["--default-resources", "mem_mb=8000", "--set-resources",
                                        "genome_input:mem_mb=9000", "genome_input:runtime=20h", "fastp:mem_mb=7000",
                                        "agat_normalize:runtime=attempt*100"])
    assert sets["genome_input"][1:] == ["9000", "1200"] and sets["fastp"][1] == "7000"
    assert sets["agat_normalize"][2] == ""                               # a real expression is left to Snakemake
    assert sets["agat_config"] == plain["agat_config"]


@needs_snakemake
@pytest.mark.parametrize("extra", [[], ["--config", "rna={short: null, long: null, allow_none: true}"],
                                   ["--resources", "mem_mb=400000"]])
def test_whole_workflow_dry_run(extra):
    """Every job's threads and resources are evaluated (type errors do not show when only the rules are parsed)."""
    r = subprocess.run(["snakemake", "-s", "workflow/Snakefile", "--configfile", "tests/config.test.yaml", "-n",
                        "--nolock", *extra], cwd=ROOT, capture_output=True, text=True)
    assert r.returncode == 0, (r.stdout + r.stderr)[-2000:]


def test_watch_snakemake(tmp_path):
    """Warn only after 3 checks in a row, and count only this workflow's step jobs (job name = SLURM run ID)."""
    b = tmp_path / "bin"
    b.mkdir()
    # squeue mock: another job of the user always runs; this workflow's job 7 runs when the file 'busy' exists
    (b / "squeue").write_text("#!/bin/bash\ncase \"$*\" in\n*--name=run-1*) [ -e busy ] && echo 7; true;;\n*) echo 99;;\nesac\n")
    (b / "sleep").write_text("#!/bin/bash\necho s >> sleeps\nn=$(wc -l < sleeps)\n[ $n -ge ${STOP:-4} ] && echo 'exit=0' >> log.txt\ntrue\n")
    for f in b.iterdir():
        os.chmod(f, 0o755)

    def watch(stop, busy):
        for x in ("sleeps", "busy"):
            if (tmp_path / x).exists():
                (tmp_path / x).unlink()
        if busy:
            (tmp_path / "busy").touch()
        log = tmp_path / "log.txt"
        log.write_text("SLURM run ID: run-1\nsubmitted\n")
        os.utime(log, (time.time() - 90000,) * 2)
        env = dict(os.environ, PATH=f"{b}:{os.environ['PATH']}", STOP=str(stop), USER="u")
        return subprocess.run(["bash", os.path.join(ROOT, "scripts", "watch_snakemake.sh"), "log.txt", "1"], cwd=tmp_path,
                              env=env, capture_output=True, text=True, timeout=30).stdout
    assert "WARNING" in watch(3, False)                  # stuck: 3 checks, although another job of the user is running
    assert "WARNING" not in watch(2, False)              # the main process went on after the 2nd check
    assert "WARNING" not in watch(6, True)               # a step job is running
