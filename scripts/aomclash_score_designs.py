#!/usr/bin/env python3
"""Compute aomclash_pred on a run's designs -- the end-of-pipeline accessibility metric.

The counterpart to the backbone pre-filter: there AOMclash prunes RFd3 backbones; here it scores the
final AF3 designs so `aomclash_pred` can be the composite's accessibility term (replacing the
cylinder) and the Results tab can rank by it. Same scorer (episcaf_analysis/aomclash/score.py), just
pointed at the AF3 output (CIF) instead of the backbones (PDB).

Cluster-side (AF3 designs live on $WS); build/test local, run there.

Inputs:
  --designs DIR   AF3 (or MPNN) design structures, named <design_id>*.{cif,pdb}
                  or the AF3 output tree <lowercase design ID>/<name>_model.cif
                  (design_id = <id>__contig<c>__seed<s>__rep<r>...)
  --contigs CSV   the designs table (build_growpatch_designs / stage01): id, contig_id,
                  contig_string, and the epitope column (growpatch_epitope or epitope)
  --antigen PDB   the native antigen (epitope frame + ref)
  --map PKL       occupancy map (default: vendored aom_map.pkl)
Output:
  --out CSV       design_id, id, epitope, aomclash_pred
  --merge CSV     optional: left-join aomclash_pred into this metrics CSV (match on design_id) and
                  write the merged table to --out instead
"""
from __future__ import annotations

import argparse
import csv
import os
import re
import sys
import warnings
from pathlib import Path

warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from episcaf_analysis.aomclash import score as S   # noqa: E402

DEFAULT_MAP = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                           "episcaf_analysis", "aomclash", "aom_map.pkl")
_DESIGN_ID = re.compile(r"^(?P<id>.+?)__contig(?P<cid>\d+)__seed(?P<seed>\d+)__rep(?P<rep>\d+)")


def score_designs(designs_dir, contigs_csv, antigen, map_path, epitope_col="",
                  resid_offset=1, exclude_pdb=None):
    """-> {design_id: aomclash_pred} plus a list of per-design rows (design_id,id,epitope,aomclash_pred)."""
    with open(contigs_csv, newline="") as fh:
        contigs = list(csv.DictReader(fh))
    if not contigs:
        raise ValueError("The contig table is empty.")
    epi_col = epitope_col or ("growpatch_epitope" if "growpatch_epitope" in contigs[0]
                              else ("epitope" if "epitope" in contigs[0] else None))
    if not epi_col:
        raise SystemExit("no epitope column in --contigs (expected growpatch_epitope or epitope)")
    by_id_cid = {(r["id"].casefold(), str(r["contig_id"])): r for r in contigs}
    if len(by_id_cid) != len(contigs):
        raise ValueError("The contig table has ambiguous design IDs.")

    targets, rows, scores = {}, [], {}
    root = Path(designs_dir)
    files = [(p.stem, p) for p in sorted(root.iterdir()) if p.suffix in {".cif", ".pdb"} and p.is_file()]
    files.extend((p.parent.name, p) for p in sorted(root.glob("*/*_model.cif")))
    seen = set()
    for did, path in files:
        m = _DESIGN_ID.match(did)
        if not m:
            continue
        row = by_id_cid.get((m.group("id").casefold(), m.group("cid")))
        if row is None:
            continue
        if did.casefold() in seen:
            raise ValueError(f"Multiple model files match {did!r}.")
        seen.add(did.casefold())
        epitope = row[epi_col]
        if epitope not in targets:
            targets[epitope] = S.build_target(antigen, epitope, map_path, exclude_pdb=exclude_pdb)
        tgt = targets[epitope]
        epi_pos = S.design_epi_positions(row["contig_string"], resid_offset)
        val = S.aomclash_score(tgt, str(path), epi_pos) if tgt is not None else None
        scores[did] = round(val, 3) if val is not None else ""
        rows.append(dict(design_id=did, id=row["id"], epitope=epitope,
                         aomclash_pred=scores[did]))
    return scores, rows


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--designs", required=True)
    ap.add_argument("--contigs", required=True)
    ap.add_argument("--antigen", required=True)
    ap.add_argument("--map", default=DEFAULT_MAP)
    ap.add_argument("--epitope-col", default="")
    ap.add_argument("--resid-offset", type=int, default=1)
    ap.add_argument("--exclude-pdb", default=None)
    ap.add_argument("--merge", default=None, help="metrics CSV to join aomclash_pred into (by design_id)")
    ap.add_argument("--out", default="aomclash_pred.csv")
    a = ap.parse_args(argv)

    scores, rows = score_designs(a.designs, a.contigs, a.antigen, a.map, a.epitope_col,
                                 a.resid_offset, a.exclude_pdb)
    n_ok = sum(r["aomclash_pred"] != "" for r in rows)

    if a.merge:
        with open(a.merge, newline="") as fh:
            src = list(csv.DictReader(fh))
        if not src:
            raise SystemExit(f"--merge {a.merge} is empty")
        idcol = next((c for c in ("design_id", "predID", "id") if c in src[0]), None)
        if not idcol:
            raise SystemExit("--merge CSV has no design_id/predID/id column to join on")
        cols = list(src[0].keys()) + (["aomclash_pred"] if "aomclash_pred" not in src[0] else [])
        by_design = {key.casefold(): value for key, value in scores.items()}
        if not any(r[idcol].casefold() in by_design for r in src):
            raise SystemExit("No model IDs matched the metrics table. Check the AF3 output directory.")
        for r in src:
            r["aomclash_pred"] = by_design.get(r[idcol].casefold(), r.get("aomclash_pred", ""))
        with open(a.out, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols)
            w.writeheader()
            w.writerows(src)
        print(f"scored {n_ok}/{len(rows)} designs; merged aomclash_pred into {len(src)} rows -> {a.out}")
    else:
        with open(a.out, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=["design_id", "id", "epitope", "aomclash_pred"])
            w.writeheader()
            w.writerows(rows)
        print(f"scored {n_ok}/{len(rows)} designs -> {a.out}")


if __name__ == "__main__":
    main()
