# Deploy pending

Changes that are **pushed to `main` but not yet live** on the Cloud Run pilot.
Clear the list (delete the rows, keep the header + the two notes) right after a successful
`episcaf_service/gcloud/deploy.sh`.

Last deploy: **2026-12-01 eve** — through `40983d3` (made the batch-submit page + the 24-epitope
benchmark live). The running benchmark executes on that code; the items below are held out of the way
on purpose until those 24 jobs finish, so we don't change the live site mid-run.

| Pushed | Commit | Changes | User-facing effect |
|--------|--------|---------|--------------------|
| 2026-12-02 | `9b5bdbf` | `docs/pilot.js` | Submit errors show the real server reason (flattened FastAPI 422) instead of the generic "pilot request failed" — this is what blocked the testers |
| 2026-12-02 | `3066e98` | `docs/scaffold.html` | Scaffold page is upload-only; the example complexes (which 422'd on launch) are gone |
| 2026-12-02 | `878d814` | `docs/growpatch_tool.html` | Nav tab stays labeled "Results" (was flipping to "My runs" when signed in) |
| 2026-12-02 | `373f335` | `docs/results.html`, `docs/batch.html`, `episcaf_service/pilot.py`, `episcaf_service/cloud.py` | Batch submissions collapse into one expandable "Batch N · K runs" row in My runs (shared `batch_id`). Backend persists `batch_id` on the record |
| 2026-12-02 | `7c8b34d` | `docs/designview.js` | Design viewer splits the epitope into two toggles — Epitope (native) red + Epitope (scaffold) magenta — so both overlay to show how well the design reproduces the native placement |

Doc-only commits since the last deploy (`b298cf1`, `c9874e6`, `7634cfd`, `00060fc`, `eeb3a08`,
`07e3b17`, and the PLATFORM.md half of `7c8b34d`) touch `*.md` reference files only — they ride along
in the deploy but change no served behavior, so they don't need their own row.

**On deploy:** after `deploy.sh` succeeds, update "Last deploy" to today + the new HEAD short-SHA, and
delete the table rows. This file lives at the repo root (not `docs/`), so it is never served by the site.
