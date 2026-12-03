"""Execute one staged RFD4-scaffold request inside Brandon's Slurm allocation.

Runs the RFD4 campaign engine on a general antigen + epitope (not a locked reference). Reads request.zip from the worker inbox
(SLURM_SUBMIT_DIR), runs episcaf_service.rfd4.campaign, and copies the ranked results back as
retained.csv + designs.zip + terminal.json — the same filenames the data-mover worker publishes.

Tool paths come from the sbatch env (handoff_rfd4.sbatch): EPISCAF_COLABFOLD, EPISCAF_AF2_DATA,
EPISCAF_RFD4_CMD. Weights/tools live on tgen_labs (home is quota-bound).
"""
import hashlib
import json
import os
import re
import shutil
import shlex
import time
from pathlib import Path
from zipfile import ZipFile

from configs.paths import WORKSPACE
from episcaf_service.rfd4 import campaign, fold
from episcaf_service.rfd4.config import DEFAULT

WORKFLOW = "rfd4-scaffold-v1"


def execute(inbox, workspace, job):
    rid = inbox.name
    if not re.fullmatch("[0-9a-f]{32}", rid) or not job.isdecimal():
        raise ValueError("Invalid run directory or Slurm ID.")
    # mkdir without exist_ok: a second submission for the same rid refuses to repeat inference.
    parent = workspace / "pilot" / "rfd4"
    parent.mkdir(parents=True, exist_ok=True)
    directory = parent / rid
    directory.mkdir(mode=0o700)

    with ZipFile(inbox / "request.zip") as archive:
        manifest = json.loads(archive.read("request.json"))
        upload = archive.read("upload")
    if (manifest["id"] != rid or manifest.get("workflow") != WORKFLOW
            or hashlib.sha256(upload).hexdigest() != manifest["sha256"]):
        raise ValueError("The staged request failed the RFD4 run checks.")
    regions = manifest["regions"]
    if not regions:
        raise ValueError("No epitope regions in the staged request.")
    epitope = ";".join(regions)
    antibody_chains = tuple(manifest.get("antibody_chains") or ())

    antigen = directory / "antigen.pdb"
    antigen.write_bytes(upload)

    # Concurrent folding across the job's GPUs: set EPISCAF_FOLD_WORKERS in the sbatch (with a matching
    # --gres=gpu:N). Default 1 = serial. The data-mover worker still tracks this one job + terminal.json.
    import dataclasses
    workers = max(1, int(os.environ.get("EPISCAF_FOLD_WORKERS", "1") or "1"))
    # EPISCAF_USE_MSA=0 -> single-sequence (no-MSA) folding; default (unset) keeps MSA on for the
    # one-to-one-with-John benchmark. Child fold_task reads the same env (inherited via --export=ALL).
    use_msa = os.environ.get("EPISCAF_USE_MSA", "1").strip().lower() not in ("0", "false", "no", "off")
    cfg = dataclasses.replace(DEFAULT, predictor=dataclasses.replace(DEFAULT.predictor,
                                                                      fold_workers=workers, use_msa=use_msa))
    # EPISCAF_EXECUTION=slurm (handoff_rfd4_controller.sbatch) -> this is the CPU controller: delegate
    # generation + folding to child gpu:1 jobs it submits. Default "inprocess" = the single-GPU-job path.
    exec_mode = os.environ.get("EPISCAF_EXECUTION", "inprocess")
    ex_over = {"mode": exec_mode}
    # Route just the FOLD array to a chosen partition/QOS/chunk (production: gpu-v100/vshort, no-MSA
    # batched folds — V100 ties A100 for these small single-sequence folds but has a shorter queue; see
    # the gpu-choice memory). Generation keeps its own (A100) defaults. All optional; unset = defaults.
    if os.environ.get("EPISCAF_FOLD_PARTITION"):
        ex_over["fold_partition"] = os.environ["EPISCAF_FOLD_PARTITION"]
    if os.environ.get("EPISCAF_FOLD_QOS"):
        ex_over["fold_qos"] = os.environ["EPISCAF_FOLD_QOS"]
    if os.environ.get("EPISCAF_FOLD_GRES"):
        ex_over["fold_gres"] = os.environ["EPISCAF_FOLD_GRES"]
    if os.environ.get("EPISCAF_FOLD_CHUNK"):
        ex_over["fold_chunk_size"] = max(1, int(os.environ["EPISCAF_FOLD_CHUNK"]))
    cfg = dataclasses.replace(cfg, execution=dataclasses.replace(cfg.execution, **ex_over))

    def progress(label):                                   # step-aware status -> inbox/progress.json
        tmp = inbox / "progress.json.tmp"
        tmp.write_text(json.dumps({"label": label, "updated": time.time()}))
        tmp.replace(inbox / "progress.json")

    predictor = fold.ColabFoldAF2(data_dir=os.environ["EPISCAF_AF2_DATA"],
                                  colabfold_bin=os.environ["EPISCAF_COLABFOLD"], cfg=cfg.predictor)
    results = campaign.run_campaign(
        str(antigen), epitope, str(directory), predictor=predictor, native_path=str(antigen),
        antibody_chains=antibody_chains,
        rfd4_cmd=tuple(shlex.split(os.environ.get("EPISCAF_RFD4_CMD", "rfd4-generate"))),
        num_replicates=manifest.get("num_replicates"), cfg=cfg, progress=progress)

    # publish under the names the data-mover worker already handles
    shutil.copyfile(directory / "final_results.csv", inbox / "retained.csv")
    shutil.copyfile(directory / "designs.zip", inbox / "designs.zip")

    scored = sum(1 for r in results if r.composite is not None)
    now = time.time()
    result = dict(id=rid, stage="completed", job_id=job, updated=now, completed=now,
                  reason=f"{scored} of {len(results)} designs scored.")
    (directory / "terminal.json").write_text(json.dumps(result))
    temp = inbox / "terminal.json.tmp"
    temp.write_text(json.dumps(result))
    temp.replace(inbox / "terminal.json")


if __name__ == "__main__":
    os.umask(0o077)
    execute(Path(os.environ["SLURM_SUBMIT_DIR"]), WORKSPACE, os.environ["SLURM_JOB_ID"])
