#!/usr/bin/env python3
"""SLURM child-job orchestration (rfd4/slurm.py) for the controller. Pure: subprocess is faked, so no
cluster. Checks the sbatch/sacct/squeue argv we build and the state polling — the parts that can't be
exercised locally on Gemini. Run: python tests/test_rfd4_slurm.py
"""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from episcaf_service.rfd4 import slurm  # noqa: E402
from episcaf_service.rfd4.config import ExecutionConfig  # noqa: E402


class _Fake:
    """Scriptable stand-in for subprocess.run keyed on argv[0]; records calls."""
    def __init__(self, responses):
        self.responses = responses            # {"sbatch": "123;c\n", "sacct": [...], ...}
        self.calls = []

    def run(self, argv, cwd=None, capture_output=False, text=False, check=False):
        self.calls.append(argv)
        tool = argv[0]
        resp = self.responses.get(tool, "")
        if callable(resp):
            resp = resp(argv)
        return type("R", (), {"stdout": resp, "stderr": "", "returncode": 0})()


def _patch(fake):
    orig = slurm.subprocess.run
    slurm.subprocess.run = fake.run
    return orig


def test_submit_parses_jobid_and_builds_argv():
    fake = _Fake({"sbatch": "90210;gemini\n"})
    orig = _patch(fake)
    try:
        jid = slurm.submit("echo hi", name="t", partition="gpu-a100", gres="gpu:1", qos="axshort",
                           walltime="02:00:00", cwd="/tmp", output="/tmp/o-%j.out")
    finally:
        slurm.subprocess.run = orig
    assert jid == "90210", jid                                   # id before the ';'
    argv = fake.calls[0]
    assert argv[0] == "sbatch" and "--parsable" in argv
    assert "--wrap" in argv and argv[-1] == "echo hi"            # wrap cmd is last
    for flag, val in [("--partition", "gpu-a100"), ("--gres", "gpu:1"), ("--qos", "axshort")]:
        assert val == argv[argv.index(flag) + 1], (flag, argv)
    assert "--array" not in argv                                 # plain job


def test_submit_array_flag():
    fake = _Fake({"sbatch": "7\n"})
    orig = _patch(fake)
    try:
        slurm.submit("cmd", name="t", partition="p", gres="gpu:1", qos="q", walltime="02:00:00",
                     cwd="/tmp", output="/tmp/o", array="0-9%4")
    finally:
        slurm.subprocess.run = orig
    argv = fake.calls[0]
    assert argv[argv.index("--array") + 1] == "0-9%4", argv


def test_submit_fold_array_spec_and_wrap():
    ex = ExecutionConfig(fold_chunk_size=8, array_concurrency_cap=64)
    fake = _Fake({"sbatch": "555\n"})
    orig = _patch(fake)
    try:
        jid = slurm.submit_fold_array("/run/fold_chunks/round_1", "/run/af2", 38, ex, "/run",
                                      name="episcaf-fold-abc-r1")
    finally:
        slurm.subprocess.run = orig
    assert jid == "555"
    argv = fake.calls[0]
    assert argv[argv.index("--array") + 1] == "0-37%38", argv     # 38 chunks, cap clamps to 38 (<64)
    wrap = argv[-1]
    assert "episcaf_service.rfd4.fold_task" in wrap and "--index $SLURM_ARRAY_TASK_ID" in wrap
    assert "--chunk-dir /run/fold_chunks/round_1" in wrap and "--af2-dir /run/af2" in wrap


def test_submit_fold_array_cap_clamps_to_chunks():
    ex = ExecutionConfig(array_concurrency_cap=64)
    fake = _Fake({"sbatch": "1\n"})
    orig = _patch(fake)
    try:
        slurm.submit_fold_array("/c", "/a", 3, ex, "/run", name="n")   # only 3 chunks < cap 64
    finally:
        slurm.subprocess.run = orig
    assert fake.calls[0][fake.calls[0].index("--array") + 1] == "0-2%3"


def test_submit_generation_wraps_argv():
    ex = ExecutionConfig()
    fake = _Fake({"sbatch": "42\n"})
    orig = _patch(fake)
    try:
        slurm.submit_generation(["rfd4-generate", "inputs=/x/spec.yaml", "out_dir=/x/w0",
                                 "num_replicates=300"], "/x", ex, name="episcaf-gen-abc")
    finally:
        slurm.subprocess.run = orig
    argv = fake.calls[0]
    assert argv[argv.index("--gres") + 1] == ex.gen_gres
    assert argv[argv.index("--qos") + 1] == ex.gen_qos
    assert argv[-1] == "rfd4-generate inputs=/x/spec.yaml out_dir=/x/w0 num_replicates=300"


def test_task_states_sacct_then_squeue():
    # sacct authoritative: one line per array task
    fake = _Fake({"sacct": "COMPLETED\nRUNNING\nPENDING\nFAILED\n"})
    orig = _patch(fake)
    try:
        st = slurm.task_states("9")
    finally:
        slurm.subprocess.run = orig
    assert st == ["done", "running", "pending", "failed"], st

    # sacct empty -> squeue fallback; CANCELLED suffix tolerated
    fake = _Fake({"sacct": "\n", "squeue": "RUNNING\nCANCELLED by 5\n"})
    orig = _patch(fake)
    try:
        st = slurm.task_states("9")
    finally:
        slurm.subprocess.run = orig
    assert st == ["running", "canceled"], st


def test_wait_one_terminal_and_failed():
    calls = {"n": 0}

    def states(jid):
        calls["n"] += 1
        return ["running"] if calls["n"] < 3 else ["done"]
    orig = slurm.task_states
    slurm.task_states = states
    try:
        assert slurm.wait_one("1", poll_seconds=0, _sleep=lambda *_: None) == "done"
        assert calls["n"] == 3
    finally:
        slurm.task_states = orig

    slurm.task_states = lambda jid: ["done", "failed", "done"]
    try:
        assert slurm.wait_one("1", _sleep=lambda *_: None) == "failed"   # any failed -> failed
    finally:
        slurm.task_states = orig


def test_wait_array_counts_and_progress():
    frames = [["running", "running", "pending"], ["done", "running", "done"],
              ["done", "done", "failed"]]
    i = {"n": 0}

    def states(jid):
        f = frames[min(i["n"], len(frames) - 1)]
        i["n"] += 1
        return f
    seen = []
    orig = slurm.task_states
    slurm.task_states = states
    try:
        done, failed = slurm.wait_array("1", poll_seconds=0, progress=seen.append, _sleep=lambda *_: None)
    finally:
        slurm.task_states = orig
    assert (done, failed) == (2, 1), (done, failed)
    assert seen[-1] == 2 and 0 in seen                     # progress reported 0 -> 2 completions


def main():
    fns = [v for k, v in sorted(globals().items()) if k.startswith("test_") and callable(v)]
    failed = 0
    for fn in fns:
        try:
            fn()
            print(f"ok   {fn.__name__}")
        except Exception as e:  # noqa: BLE001
            failed += 1
            print(f"FAIL {fn.__name__}: {e}")
    print(f"\n{len(fns) - failed}/{len(fns)} passed")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
