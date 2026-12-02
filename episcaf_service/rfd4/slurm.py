"""SLURM child-job orchestration for the RFD4 controller (config.ExecutionConfig.mode == "slurm").

The campaign controller runs on a CPU slot and delegates GPU work to short child jobs it submits with
`sbatch --parsable` and polls with `sacct` (falling back to `squeue` in the brief pre-accounting
window). Nested sbatch is confirmed available on Gemini. Two kinds of child job:

- generation: a gpu:1 job wrapping the exact `rfd4-generate` argv the in-process path would have run.
- fold array: `--array=0-<M-1>%<cap>` of gpu:1 tasks, each running `python -m rfd4.fold_task` on one
  chunk of designs. Tasks backfill across the whole cluster instead of serializing on one held node.

Child jobs inherit the controller's environment (sbatch `--export=ALL` default), so the activated
venv + EPISCAF_* tool paths carry through — no per-script env setup needed.

This module is pure orchestration (subprocess to sbatch/sacct/squeue/scancel); it imports nothing from
the rest of the engine, so it unit-tests with subprocess monkeypatched.
"""
from __future__ import annotations

import shlex
import subprocess
import time
from pathlib import Path

# Raw Slurm state -> coarse bucket. States can carry a suffix ("CANCELLED by 1234"); take the 1st token.
_STATE = {
    "PENDING": "pending", "CONFIGURING": "pending", "REQUEUED": "pending", "RESIZING": "pending",
    "RUNNING": "running", "COMPLETING": "running", "SUSPENDED": "running",
    "COMPLETED": "done",
    "FAILED": "failed", "NODE_FAIL": "failed", "OUT_OF_MEMORY": "failed", "BOOT_FAIL": "failed",
    "DEADLINE": "failed", "TIMEOUT": "failed",
    "CANCELLED": "canceled",
}
_TERMINAL = {"done", "failed", "canceled"}


def _coarse(raw: str) -> str:
    return _STATE.get((raw or "").split()[0].split("+")[0] if raw else "", "unknown")


def _run(argv: list[str], cwd: str | None = None) -> str:
    return subprocess.run(argv, cwd=cwd, capture_output=True, text=True, check=True).stdout


def task_states(job_id: str) -> list[str]:
    """Coarse state of each element of a job (one entry for a plain job, one per task for an array).
    `sacct -X` is authoritative; `squeue` covers the window before accounting has the job."""
    try:
        out = _run(["sacct", "-j", job_id, "-n", "-X", "-o", "State"])
        states = [_coarse(ln) for ln in out.splitlines() if ln.strip()]
        if states:
            return states
    except Exception:
        pass
    try:
        out = _run(["squeue", "-j", job_id, "-h", "-o", "%T"])
        return [_coarse(ln) for ln in out.splitlines() if ln.strip()]
    except Exception:
        return []


def submit(wrap_cmd: str, *, name: str, partition: str, gres: str, qos: str, walltime: str,
           cwd: str, output: str, array: str | None = None, mem: str = "16G", cpus: int = 4) -> str:
    """Submit one child job via `sbatch --parsable --wrap`; return its job id (the part before any ';').
    `array` e.g. "0-37%64" makes it an array job. Env is inherited (sbatch --export=ALL default)."""
    argv = ["sbatch", "--parsable", "--job-name", name, "--partition", partition, "--gres", gres,
            "--qos", qos, "--time", walltime, "--mem", mem, "--cpus-per-task", str(cpus),
            "--output", output]
    if array:
        argv += ["--array", array]
    argv += ["--wrap", wrap_cmd]
    return _run(argv, cwd=cwd).strip().split(";")[0]


def cancel(job_ids) -> None:
    """Best-effort scancel of child jobs (controller cleanup on failure); never raises."""
    for jid in job_ids:
        if not jid:
            continue
        try:
            subprocess.run(["scancel", str(jid)], capture_output=True, text=True)
        except Exception:
            pass


def wait_one(job_id: str, poll_seconds: int = 20, _sleep=time.sleep) -> str:
    """Block until a single job reaches a terminal state; return that coarse state ('done'/'failed'/
    'canceled'). Treats an empty state read (job not yet visible) as still pending."""
    while True:
        states = task_states(job_id)
        if states and all(s in _TERMINAL for s in states):
            return "failed" if any(s == "failed" for s in states) else \
                   ("canceled" if any(s == "canceled" for s in states) else "done")
        _sleep(poll_seconds)


def wait_array(job_id: str, poll_seconds: int = 20, progress=None, _sleep=time.sleep) -> tuple[int, int]:
    """Block until every array task is terminal. Calls progress(n_done) as tasks complete. Returns
    (n_done, n_failed). Does NOT raise on failed tasks — the gather step tolerates missing folds and
    can resubmit just the failures."""
    last_done = -1
    while True:
        states = task_states(job_id)
        if not states:
            _sleep(poll_seconds)
            continue
        done = sum(1 for s in states if s == "done")
        if progress and done != last_done:
            try:
                progress(done)
            except Exception:
                pass
            last_done = done
        if all(s in _TERMINAL for s in states):
            failed = sum(1 for s in states if s in ("failed", "canceled"))
            return done, failed
        _sleep(poll_seconds)


# ---- engine-facing submit helpers (ExecutionConfig-driven) ----

def submit_generation(argv: list[str], cwd: str, ex, name: str) -> str:
    """Submit one gpu:1 generation job wrapping the rfd4-generate argv the in-process path would run."""
    log = str(Path(cwd) / f"{name}-%j.out")
    return submit(shlex.join(argv), name=name, partition=ex.gen_partition, gres=ex.gen_gres,
                  qos=ex.gen_qos, walltime=ex.gen_time, cwd=cwd, output=log)


def submit_fold_array(chunk_dir: str, af2_dir: str, n_chunks: int, ex, cwd: str, name: str) -> str:
    """Submit the gpu:1 fold ARRAY: one task per chunk, each running fold_task on its chunk manifest."""
    cap = max(1, min(ex.array_concurrency_cap, n_chunks))
    arr = f"0-{n_chunks - 1}%{cap}"
    wrap = (f"python -m episcaf_service.rfd4.fold_task "
            f"--chunk-dir {shlex.quote(chunk_dir)} --af2-dir {shlex.quote(af2_dir)} "
            f"--index $SLURM_ARRAY_TASK_ID")
    log = str(Path(cwd) / f"{name}-%A_%a.out")
    return submit(wrap, name=name, partition=ex.fold_partition, gres=ex.fold_gres, qos=ex.fold_qos,
                  walltime=ex.fold_time, cwd=cwd, output=log, array=arr)
