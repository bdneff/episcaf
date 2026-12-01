# Cloud Run pilot

Testers sign in to the private Cloud Run site, pick an epitope, and click **Launch on Gemini**. The
operator deploys one Cloud Run service (the UI and the `/pilot` backend together); the GPU work — the
RFD4-Proteina → clash pre-filter → AF2/ColabFold → composite engine — runs on the lab's Gemini cluster,
fired automatically by a data-mover worker. There is a single pilot URL and it is the only entry point.

For the whole platform map (pages, endpoints, the engine, where files land), see `docs/PLATFORM.md`.
For standing up the two compute tools on Gemini (the RFD4 venv and localcolabfold), see `rfd4_setup.md`.

## Deploy the Cloud Run service

Select the project that owns the episcaf service in us-central1. The operator needs permission to build
a web image, deploy Cloud Run, and provision or use the private buckets and web service account.
`deploy.sh` builds a CPU web image and prints the pilot URL. Issue one token per person; reissuing a
token rotates it while keeping that person's runs.

```bash
cd "$HOME/episcaf-manual-pilot"          # or clone the repo here the first time
git pull --ff-only                       # deploy the current branch
gcloud config get-value project
bash episcaf_service/gcloud/deploy.sh
bash episcaf_service/gcloud/tester.sh issue john
```

Give John the printed pilot URL and the contents of his private token file (`~/.episcaf-pilot/<project
number>/john.token`) separately. To revoke his access, `bash episcaf_service/gcloud/tester.sh revoke
john`. Redeploying while a Gemini job is in flight is safe — they are different layers.

## Automated data-mover worker (Gemini-native)

A worker on the Gemini **data mover** polls the buckets every five minutes, submits new runs to Slurm
automatically, and keeps a live status in the result bucket that drives the **My runs** state machine
(*queued for cluster → submitted → queued on cluster → running → completed / failed / canceled*). The
data mover reaches Google Cloud Storage directly, so no laptop bridge is involved. `gcloud` runs from
the `google/cloud-sdk` singularity image with a buckets-scoped service-account key.

**Gate:** approval is per tester, not per submission. Any holder of a valid token who clicks **Launch
on Gemini** gets an auto-fired job within ~5 min. Each job asks for the scaffold count the tester set
(default 32, up to 128) and is bounded by the `handoff_rfd4.sbatch` walltime; revoking a token stops
further jobs.

### One-time cloud setup (Cloud Shell / laptop, in the pilot project)

Create a service account scoped to just the two buckets and download a key:

```bash
project=$(gcloud config get-value project)
number=$(gcloud projects describe "$project" --format='value(projectNumber)')
sa="episcaf-worker@$project.iam.gserviceaccount.com"
gcloud iam service-accounts create episcaf-worker --display-name="episcaf Gemini data-mover worker" || true
gcloud storage buckets add-iam-policy-binding "gs://episcaf-requests-$number" --member="serviceAccount:$sa" --role=roles/storage.objectViewer
gcloud storage buckets add-iam-policy-binding "gs://episcaf-results-$number"  --member="serviceAccount:$sa" --role=roles/storage.objectUser
gcloud iam service-accounts keys create sa-key.json --iam-account="$sa"
```

The worker reads the request bucket (to list `inbox/` and download each run's `reference.zip`) and
reads and writes the result bucket. **Security note:** `objectViewer` on the request bucket also lets
the key read the hashed tester digests under `testers/`; the raw tokens are never stored, but to
withhold even the digests, replace that binding with an IAM condition limited to
`resource.name.startsWith("projects/_/buckets/episcaf-requests-'"$number"'/objects/inbox/")`, or stage
requests in a separate inbox bucket. The key file is a long-lived credential: keep it `chmod 600`, in
`$HOME` on Gemini, never on shared `/scratch` or `/tgen_labs`.

### One-time Gemini setup (on `gemini-data1`)

```bash
# Repo checkout the worker and sbatch script live in:
git clone https://github.com/bdneff/episcaf.git "$HOME/episcaf-advisor"   # or: git -C "$HOME/episcaf-advisor" pull --ff-only
mkdir -p "$HOME/.episcaf-pilot" && chmod 700 "$HOME/.episcaf-pilot"
# Copy the key here from the machine that created it, then lock it down:
#   scp sa-key.json gemini-data1:~/.episcaf-pilot/sa-key.json
chmod 600 "$HOME/.episcaf-pilot/sa-key.json"
# Pull gcloud once (no install needed):
singularity pull "$HOME/.episcaf-pilot/cloud-sdk.sif" docker://google/cloud-sdk:slim
# Fill in the bucket names:
cp "$HOME/episcaf-advisor/episcaf_service/gcloud/worker.env.example" "$HOME/.episcaf-pilot/worker.env"
chmod 600 "$HOME/.episcaf-pilot/worker.env"
# edit worker.env: set EPISCAF_REQUEST_BUCKET=episcaf-requests-$number and EPISCAF_RESULT_BUCKET=episcaf-results-$number
```

The compute tools the job shells out to (the RFD4-Proteina venv at `~/RFD4-Proteina/.venv` and
localcolabfold under `$WS/tools`, with weights on tgen_labs) are a separate, one-time bring-up —
follow `rfd4_setup.md` and run its two smoke tests before the first real job. `handoff_rfd4.sbatch`
reads those paths from the sbatch env, so nothing in the worker changes once they exist.

Dry-run one tick before scheduling (reads only, submits nothing):

```bash
bash "$HOME/episcaf-advisor/episcaf_service/gcloud/run_worker.sh" --dry-run
```

Then install the schedule (fires every 5 min on the `data-mover` partition; scrontab skips a tick while
the previous one is still running):

```bash
scrontab "$HOME/episcaf-advisor/episcaf_service/gcloud/worker.scrontab"
scrontab -l            # confirm it is installed
```

Logs append to `~/.episcaf-pilot/worker.log`. To pause the worker, `scrontab -r`. The manual
`pilot_transfer.py` flow below still works and is the fallback if the worker is paused.

## Rank candidates on an uploaded antigen

On **Find candidate regions**, upload a PDB or mmCIF, choose its antigen chain, and check **Rank by
DiscoTope-3.0**. Click **Generate candidates**. Regions appear in generation order while scoring runs,
then reorder by the sum of their within-chain normalized residue scores. If scoring fails, all
candidates remain available. Scoring accepts user uploads independently of what gets submitted to the
cluster. In the hosted pilot, DiscoTope runs through BioLib (`EPISCAF_DISCOTOPE=biolib`).

## Review a submitted request in your browser

For your own upload, open **Results → My runs → View run** to see the selected regions, or **Download
submitted request (ZIP)** and open `request.json` inside it to inspect the manifest (hash, chain,
epitope islands, scaffold count, owner). To review someone else's request, use the download link in the
operator email while signed into the Google account with bucket access, or browse the request bucket's
`inbox/` folder in the Cloud Storage console. To add the link to an existing email setup, replace
Code.gs with the updated `notify.gs` and save it.

## Where each request goes

1. **Cloud Run** writes an immutable private bundle to
   `gs://episcaf-requests-PROJECT_NUMBER/inbox/OWNER/RUN_ID/reference.zip`. It holds the uploaded
   structure and a JSON manifest: its hash, the antigen chain, the epitope islands, the scaffold count
   and the owner, under `workflow=rfd4-scaffold-v1`. A tester's retry returns the same bundle. The run
   appears in My runs as **queued for cluster** until the worker picks it up.
2. **The data-mover worker** fetches the bundle into
   `$HOME/.episcaf-pilot/inbox/RUN_ID/request.zip` and `sbatch`es `handoff_rfd4.sbatch` on gpu-a100
   (this is `SLURM_SUBMIT_DIR`). It records the Slurm job id and walks the status pills. A second
   submission for the same run id exits before inference.
3. **The compute node** runs the RFD4 campaign under `$WS/pilot/rfd4/RUN_ID/`
   (`$WS = /tgen_labs/altin/alphafold3/workspace/episcaf_v2_bneff`): the antigen, RFD4 raw designs,
   AF2/ColabFold models, `final_results.csv`, `designs.zip` (with the `viewer/` tree), `campaign.json`,
   `terminal.json`. It copies the small results back to the home inbox as `retained.csv` + `designs.zip`
   + `terminal.json` for the worker to publish. The login node does not mount tgen_labs; this tree is
   reachable from the compute and data-mover nodes.
4. **The worker publishes** `retained.csv`, `designs.zip` and `terminal.json` to
   `gs://episcaf-results-PROJECT_NUMBER/RUN_ID/` (terminal last = the fully-published marker). My runs
   then offers the composite-ranked CSV and the design structures to the owner. Closing the browser has
   no effect on the job.

## Cancel a run

A tester can cancel an in-flight Gemini run from **Results → Cancel run**. Cloud Run drops a
`cancel.json` marker in the request bucket (`inbox/OWNER/RUN_ID/`, the only bucket the web account can
write); the next worker tick runs `scancel` and publishes a **canceled** terminal. A manual `scancel`
on Gemini reaches the same state — the worker maps the `CANCELLED`/`REVOKED` Slurm states to
*canceled*, so an operator who kills a job by hand does not need to touch the buckets.

## Email the operator when a tester submits

Use a private Apps Script project under a lab-approved Google account with read access to the request
bucket. Set its Code.gs to the contents of `notify.gs`. In Project Settings, show the manifest and
replace `appsscript.json` with the supplied manifest. Set the Script Properties `REQUEST_BUCKET`
(bucket name only) and `OPERATOR_EMAIL`. Run `notifyOperator` once to authorize it, then add a
time-driven, every-5-minutes trigger for that function. The script emails the tester name, run id and
scaffold count; the structure and token stay out of email. Stored run ids suppress repeat
notifications.

If your Workspace administrator disables Apps Script, list submitted bundles from a signed-in terminal:

```bash
number=$(gcloud projects describe "$(gcloud config get-value project)" --format='value(projectNumber)')
gcloud storage ls --recursive "gs://episcaf-requests-$number/inbox/"
```

## Manual fallback (worker paused)

The worker does steps 1–4 above on its own. If it is paused, the same run can be driven by hand with
`pilot_transfer.py` from the laptop checkout (needs the lab network or VPN, a gcloud login with bucket
access, and the current branch). The notification supplies OWNER and RUN_ID.

```bash
# On the laptop: fetch the staged bundle onto Gemini's home inbox.
python3 episcaf_service/gcloud/pilot_transfer.py fetch "$OWNER" "$RUN_ID"
```

```bash
# On Gemini: inspect the manifest, then submit once.
cd "$HOME/.episcaf-pilot/inbox/$RUN_ID"
unzip -p request.zip request.json
sbatch --parsable "$HOME/episcaf-advisor/episcaf_service/handoff_rfd4.sbatch"
```

If the submission response is lost, check Slurm before submitting again. On the laptop, record the
numeric receipt and publish after a successful completion:

```bash
python3 episcaf_service/gcloud/pilot_transfer.py receipt "$OWNER" "$RUN_ID" "$JOB_ID"
python3 episcaf_service/gcloud/pilot_transfer.py publish "$OWNER" "$RUN_ID" "$JOB_ID"
```

If Slurm reports failure, inspect the job log and return the explanation with
`pilot_transfer.py fail "$OWNER" "$RUN_ID" "$JOB_ID" --reason "…"`. For an upload that went to lab
review instead of the cluster, `pilot_transfer.py review "$OWNER" "$RUN_ID"` retrieves it for
inspection. Project IAM, institutional email delivery, and the GPU runtime are verified under the lab
accounts; no always-running Gemini process or Open OnDemand app is needed.
