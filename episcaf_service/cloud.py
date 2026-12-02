"""Private Cloud Run requests and private bucket results for the Gemini manual pilot."""
from functools import lru_cache
import hmac
import json
import os
import re
import time
import uuid

from fastapi import HTTPException, Response

from episcaf_service import pilot

ATTEMPTS = 16            # cosmetic trial count shown in the review UI; the RFD4 engine ignores it
RFD4_WORKFLOW = "rfd4-scaffold-v1"


@lru_cache(maxsize=1)
def client():
    from google.cloud import storage
    return storage.Client()


def store():
    return client().bucket(os.environ["EPISCAF_REQUEST_BUCKET"])


def outputs():
    return client().bucket(os.environ["EPISCAF_RESULT_BUCKET"])


def write(blob, value, **kwargs):
    blob.upload_from_string(json.dumps(value), content_type="application/json", **kwargs)


def read(blob):
    from google.api_core.exceptions import NotFound
    try:
        return json.loads(blob.download_as_bytes())
    except NotFound:
        return None


def tester(token):
    owner = token.partition(".")[0]
    if re.fullmatch("[a-zA-Z0-9_-]{1,48}", owner):
        record = read(store().blob("testers/"+owner))
        if record and hmac.compare_digest(record.get("digest") or "", pilot.digest(token)):
            return owner
    raise HTTPException(401, "Sign in with your current tester token.")


def record_blob(owner, rid):
    if not re.fullmatch("[0-9a-f]{32}", rid):
        raise HTTPException(404, "Run unavailable.")
    return store().blob(f"runs/{owner}/{rid}")


def _rfd4_review_plan(s):
    """The review-UI plan. For the hosted RFD4 engine this plan is COSMETIC -- handoff_rfd4_job
    re-derives the epitope from `regions` and rfd4.campaign.run_campaign validates for real, handling
    multi-chain epitopes natively via its compact-input path. The growPatch-era planner, though, only
    knows how to preview a single-chain epitope that fits its length-103 contig, so it 422s on a
    perfectly valid multi-chain or large epitope (e.g. John's 10OP/11HK/3GJF/8QP6/8UDZ benchmark
    cases). We keep the rich plan when the planner can build it, but fall back to a minimal plan rather
    than block the run -- after re-checking the parts that still matter (region grammar, left<=right,
    distinctness), so genuinely malformed input is still rejected."""
    try:
        return pilot.prepare(s, trials=ATTEMPTS)   # full cosmetic plan when the planner can build it
    except HTTPException as exc:
        if exc.status_code != 422:
            raise
        from episcaf_pipeline import build_growpatch_designs as BGD
        if len(set(s.regions)) != len(s.regions):
            raise HTTPException(422, "Select one or more distinct epitope regions.") from exc
        try:
            for region in s.regions:
                islands = BGD.parse_epitope(region)            # raises ValueError on bad grammar
                if not islands or any(left > right for _c, left, right in islands):
                    raise ValueError("reversed or empty island range")
        except ValueError as bad:
            # grammar is genuinely malformed -> still a 422 (keep the input sanity the planner gave us)
            raise HTTPException(422, "Each region must be valid epitope islands, "
                                     "e.g. A:205-216;A:278-292.") from bad
        # Grammar is sound; the planner's only objection was multi-chain or scaffold-fit, which the
        # hosted engine handles. Proceed with a minimal cosmetic plan (same keys the response needs).
        return dict(filename=s.filename, chain=s.chain, regions=list(s.regions), rounds=1,
                    partial_diffusion=False, trials_per_candidate=ATTEMPTS, contigs=[], total=0)


def review(s, owner):
    # RFD4 epitope-scaffolding: any antigen + epitope islands becomes a real Gemini run. The worker
    # fires handoff_rfd4.sbatch -> the campaign engine.
    if not s.regions:
        raise HTTPException(422, "Select at least one epitope region.")
    rid = uuid.uuid4().hex
    plan = _rfd4_review_plan(s)   # cosmetic (shown in the UI); the engine re-derives + validates for real
    record = dict(id=rid, filename=s.filename, chain=s.chain, route=s.route, regions=s.regions,
                  stage="review", submitted=None, updated=None, job_id=None, reason=None,
                  completed=None, estimated_start=None, backend="manual-gemini", workflow=RFD4_WORKFLOW,
                  antibody_chains=list(getattr(s, "antibody_chains", None) or []),
                  num_replicates=int(getattr(s, "num_scaffolds", None) or 32),
                  batch_id=getattr(s, "batch_id", None))   # set only for multi-run batch submits; groups them in My runs
    # Keep the uploaded bytes private.
    store().blob(f"uploads/{owner}/{rid}").upload_from_string(s.structure, if_generation_match=0)
    write(record_blob(owner, rid), record, if_generation_match=0)
    return dict(**plan, id=rid, backend="manual-gemini")


def owned(owner, rid):
    r = read(record_blob(owner, rid))
    if not r or not r["submitted"]:
        raise HTTPException(404, "Run unavailable.")
    return r


def cancel(owner, rid):
    """Request cancellation of an in-flight Gemini run. The web account can only write the request
    bucket, so we drop a cancel marker next to the handoff bundle; the cluster worker reads it, runs
    scancel and writes a 'canceled' terminal. A manual scancel on Gemini is caught the same way (the
    worker maps the CANCELLED Slurm state to 'canceled')."""
    r = status(owner, owned(owner, rid))                 # current live stage
    if r["stage"] in ("completed", "failed", "canceled"):
        return r                                         # already finished; nothing to cancel
    if r["backend"] != "manual-gemini":
        raise HTTPException(409, "This run can't be canceled.")
    store().blob(f"inbox/{owner}/{rid}/cancel.json").upload_from_string(
        json.dumps({"requested": time.time(), "by": owner}), content_type="application/json")
    return dict(r, stage="canceling", reason="Cancellation requested; stopping the cluster job.")


def launch(owner, rid):
    blob = record_blob(owner, rid)
    r = read(blob)
    if r is None:
        raise HTTPException(404, "Run unavailable.")
    if r["backend"] in {"manual-gemini", "manual-review"}:
        from episcaf_service import handoff
        return handoff.launch(owner, r, blob)
    raise HTTPException(409, "Unknown run backend.")


def status(owner, r):
    if r["backend"] in {"manual-gemini", "manual-review"}:
        from episcaf_service import handoff
        return handoff.status(owner, r)
    return r                                             # unknown/legacy backend: nothing to poll


def runs(owner):
    records = (read(blob) for blob in store().list_blobs(prefix=f"runs/{owner}/"))
    return sorted((status(owner, r) for r in records if r and r["submitted"]),
                  key=lambda r: r["submitted"], reverse=True)


def result(owner, rid, name, download):
    r = status(owner, owned(owner, rid))
    if r["stage"] != "completed":
        raise HTTPException(409, r["reason"] or "Results are pending.")
    content = outputs().blob(rid+"/"+name).download_as_bytes()
    headers = {"Content-Disposition": f'attachment; filename="{rid}-{name}"'} if download else {}
    return Response(content, media_type="text/csv" if name.endswith(".csv") else "application/zip", headers=headers)
