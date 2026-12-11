#!/usr/bin/env python3
"""Unit tests for DP5 Round-1 Gemini generation, clash filtering, and dual outputs."""
from __future__ import annotations

import csv
import gzip
import os
import shutil
import sys
import tarfile
import tempfile
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from episcaf_service.rfd4 import read as rfd4_read  # noqa: E402
from episcaf_service.rfd4 import topology  # noqa: E402
from scripts.dp5.dp5_round1_task import run_one_task  # noqa: E402
from scripts.dp5.export_round1 import export_round1  # noqa: E402
from scripts.dp5.manifest import (  # noqa: E402
    build_manifests,
    load_and_deduplicate_csv,
    make_task_key,
)
from scripts.dp5.status import summarize_ws  # noqa: E402
from scripts.dp5.structure_io import (  # noqa: E402
    ResToken,
    detect_focal_antibody_chains,
    parse_dp5_epitope,
    read_mmcif,
    read_native_structure,
    resolve_epitope_residues,
)

DP5_CSV = REPO_ROOT / "data" / "dp5" / "DP5_epiScafTasks.csv"
PDB_8PWW = REPO_ROOT / "docs" / "pdb" / "8PWW.pdb"
MAP_PKL = REPO_ROOT / "episcaf_analysis" / "aomclash" / "aom_map.pkl"


def test_parse_dp5_epitope_edge_cases():
    # Insertion-coded start (sabdb.R rule: A:60B-61 -> 60B, 61)
    isl_2wub = parse_dp5_epitope("A:60B-61;A:87-97")
    assert isl_2wub[0].expand_tokens() == (ResToken(60, "B"), ResToken(61, ""))
    assert isl_2wub[1].nominal_length == 11

    # Insertion-coded start on 8fr6
    isl_8fr6 = parse_dp5_epitope("C:321A-327")
    assert isl_8fr6[0].nominal_length == 7
    assert isl_8fr6[0].expand_tokens()[0] == ResToken(321, "A")
    assert isl_8fr6[0].expand_tokens()[-1] == ResToken(327, "")

    # Negative residue numbers (4ypg) and 3-char chain ID (6ss2)
    isl_4ypg = parse_dp5_epitope("C:-1-2;C:61-65")
    assert isl_4ypg[0].expand_tokens() == (
        ResToken(-1, ""), ResToken(0, ""), ResToken(1, ""), ResToken(2, ""),
    )
    isl_6ss2 = parse_dp5_epitope("AAA:37-51;AAA:79-86;AAA:300")
    assert [i.chain for i in isl_6ss2] == ["AAA", "AAA", "AAA"]
    assert sum(i.nominal_length for i in isl_6ss2) == 15 + 8 + 1


def test_full_dp5_csv_manifest_dedup_and_priority():
    if not DP5_CSV.is_file():
        print("  skip: data/dp5/DP5_epiScafTasks.csv not staged")
        return
    tasks = load_and_deduplicate_csv(DP5_CSV)
    # 1,021 trimmed input rows deduplicate to 1,014 unique (PDB, epitope, clashFilter) targets
    assert len(tasks) == 1014, len(tasks)
    # First 280 tasks must all be polyclonal_responses (priority 0)
    assert all(t.primary_category == "polyclonal_responses" for t in tasks[:280])
    assert tasks[280].primary_category == "mAb_scaffolding"


def test_mmcif_gz_multichar_inscode_and_focal_fab_detection():
    """Verify .cif.gz parsing with 3-char chains, insertion codes, altlocs, and entity-aware Fab detection."""
    lines = [
        "data_test",
        "loop_",
        "_atom_site.group_PDB",
        "_atom_site.label_atom_id",
        "_atom_site.auth_atom_id",
        "_atom_site.label_alt_id",
        "_atom_site.auth_comp_id",
        "_atom_site.auth_asym_id",
        "_atom_site.label_entity_id",
        "_atom_site.auth_seq_id",
        "_atom_site.pdbx_PDB_ins_code",
        "_atom_site.Cartn_x",
        "_atom_site.Cartn_y",
        "_atom_site.Cartn_z",
        "_atom_site.type_symbol",
        "_atom_site.pdbx_PDB_model_num",
    ]

    def add_res(chain, entity, seq, ins, x0, y0, z0, alt="."):
        offsets = {"N": (0.0, 0.0, 0.0), "CA": (1.4, 0.0, 0.0), "C": (2.4, 1.0, 0.0), "O": (2.4, 2.2, 0.0)}
        for aname, (dx, dy, dz) in offsets.items():
            lines.append(
                f"ATOM {aname} {aname} {alt} ALA {chain} {entity} {seq} {ins} "
                f"{x0 + dx:.3f} {y0 + dy:.3f} {z0 + dz:.3f} {aname[0]} 1"
            )

    # Epitope chain AAA (entity 1) with insertion code 60B and 61 + altloc B duplicate
    add_res("AAA", "1", 60, "B", 0.0, 0.0, 0.0, alt="A")
    add_res("AAA", "1", 60, "B", 9.0, 9.0, 9.0, alt="B")  # secondary altloc: must be ignored
    add_res("AAA", "1", 61, "?", 3.5, 0.0, 0.0, alt=".")
    add_res("AAA", "1", -1, "?", -3.5, 0.0, 0.0, alt=".")

    # Homo-dimer antigen copy BBB (ALSO entity 1, close to AAA) -> must NOT be mistaken for antibody!
    for k in range(5):
        add_res("BBB", "1", k + 1, "?", 0.5 * k, 1.5, 0.0)

    # Antibody heavy chain H (entity 2): >=10 heavy-atom pairs within 4.5 A of epitope
    for k in range(4):
        add_res("H", "2", k + 1, "?", 0.5 * k, 0.0, 3.0)

    # Antibody light chain L (entity 3): >10 A from epitope, but >=20 pairs within 4.5 A of chain H!
    for k in range(6):
        add_res("L", "3", k + 1, "?", 0.5 * k, 0.0, 5.8)

    with tempfile.TemporaryDirectory() as td:
        cif_gz = Path(td) / "synthetic.cif.gz"
        with gzip.open(cif_gz, "wt", encoding="utf-8") as fh:
            fh.write("\n".join(lines) + "\n#\n")

        struct = read_mmcif(cif_gz)
        islands = parse_dp5_epitope("AAA:-1;AAA:60B-61")
        epi_res, _ = resolve_epitope_residues(struct, islands)
        assert len(epi_res) == 3
        # Verify altloc A won over altloc B on 60B
        bb_60b = struct.residue_backbone_xyz("AAA", ResToken(60, "B"))
        assert bb_60b is not None and bb_60b.shape == (4, 3)
        assert abs(bb_60b[0, 0] - 0.0) < 1e-6

        ab_chains = detect_focal_antibody_chains(struct, islands, epi_res)
        # H contacts epitope directly, L joins via >=20 partner contacts with H, and BBB (entity 1) is excluded!
        assert ab_chains == ("H", "L"), ab_chains


def _write_fake_rfd4_cif(
    path: Path,
    struct,
    epitope_residues,
    per_island_residues,
    *,
    clash_shift_xyz: tuple[float, float, float],
    protein_length: int = 103,
    corrupt_length: bool = False,
) -> None:
    """Emit a synthetic RFD4 `*_generated.cif` placing epitope islands at known positions."""
    aa1_to_3 = {
        "A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS",
        "Q": "GLN", "E": "GLU", "G": "GLY", "H": "HIS", "I": "ILE",
        "L": "LEU", "K": "LYS", "M": "MET", "F": "PHE", "P": "PRO",
        "S": "SER", "T": "THR", "W": "TRP", "Y": "TYR", "V": "VAL",
    }
    total_L = (protein_length - 2) if corrupt_length else protein_length
    # Place islands with 8-residue scaffold gaps: gap 8, isl0, gap 8, isl1, ...
    pos_to_epi_idx: dict[int, int] = {}
    cursor = 8
    epi_cursor = 0
    for res_list in per_island_residues:
        for _ in res_list:
            pos_to_epi_idx[cursor] = epi_cursor
            cursor += 1
            epi_cursor += 1
        cursor += 8

    header = [
        "data_fake_rfd4",
        "loop_",
        "_atom_site.group_PDB",
        "_atom_site.label_atom_id",
        "_atom_site.type_symbol",
        "_atom_site.label_comp_id",
        "_atom_site.label_seq_id",
        "_atom_site.Cartn_x",
        "_atom_site.Cartn_y",
        "_atom_site.Cartn_z",
        "_atom_site.condition_sequence_1_residue",
        "_atom_site.annotation_src-coordinate-conditioned-region_1_atom",
    ]
    rows: list[str] = []
    dx_s, dy_s, dz_s = clash_shift_xyz
    bb_offsets = {"N": (0.0, 0.0, 0.0), "CA": (1.45, 0.0, 0.0), "C": (2.45, 1.0, 0.0), "O": (2.45, 2.2, 0.0)}

    for seq0 in range(total_L):
        if seq0 in pos_to_epi_idx:
            eidx = pos_to_epi_idx[seq0]
            n_ch, n_rtok = epitope_residues[eidx]
            nat_atoms = struct.residue_atoms(n_ch, n_rtok)
            comp = nat_atoms[0].comp
            src_lbl = f"A{eidx + 1}"
            for a in nat_atoms:
                if a.name in ("N", "CA", "C", "O", "CB"):
                    rows.append(
                        f"ATOM {a.name} {a.element} {comp} {seq0} "
                        f"{a.xyz[0]:.3f} {a.xyz[1]:.3f} {a.xyz[2]:.3f} {comp} {src_lbl}"
                    )
        else:
            comp = aa1_to_3["G"]
            base_x = dx_s + 0.15 * seq0
            base_y = dy_s
            base_z = dz_s
            for aname, (ox, oy, oz) in bb_offsets.items():
                rows.append(
                    f"ATOM {aname} {aname[0]} {comp} {seq0} "
                    f"{base_x + ox:.3f} {base_y + oy:.3f} {base_z + oz:.3f} <M> ."
                )

    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(header + rows) + "\n", encoding="utf-8")


def test_end_to_end_af_and_aom_waves_resume_and_dual_outputs():
    if not (PDB_8PWW.is_file() and MAP_PKL.is_file()):
        print("  skip: need docs/pdb/8PWW.pdb and aom_map.pkl")
        return

    struct = read_native_structure(PDB_8PWW)
    epitope = "A:205-216;A:278-292"
    islands = parse_dp5_epitope(epitope)
    epi_res, per_isl = resolve_epitope_residues(struct, islands)
    ab_chains = detect_focal_antibody_chains(struct, islands, epi_res)
    assert len(ab_chains) >= 1
    ab_center = struct.heavy_xyz(ab_chains).mean(axis=0)
    # Far point away from both antibody and antigen -> guaranteed 0 AF clashes & 0 AOM occupancy
    safe_point = (float(ab_center[0] + 250.0), float(ab_center[1] + 250.0), float(ab_center[2] + 250.0))
    clash_point = (float(ab_center[0]), float(ab_center[1]), float(ab_center[2]))

    with tempfile.TemporaryDirectory() as td:
        ws = Path(td) / "ws"
        sdir = ws / "structures"
        sdir.mkdir(parents=True)
        shutil.copyfile(PDB_8PWW, sdir / "8pww.pdb")

        csv_p = Path(td) / "tasks.csv"
        with csv_p.open("w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["category", "PDB", "epitope", "clashFilterToUse", "source", "designsToInclude"])
            w.writerow(["mAb_scaffolding", "8pww", epitope, "AF", "PDB_aCfi", "top10+random10"])
            w.writerow(["polyclonal_responses", "8pww", epitope, "AOM", "growPatch_PDB", "top10"])

        summary = build_manifests(csv_p, ws, target_survivors=3, max_generated=10)
        assert summary["n_pending"] == 2

        batch_tasks = load_and_deduplicate_csv(csv_p)
        # Priority 0 = polyclonal_responses (AOM), Priority 1 = mAb_scaffolding (AF)
        assert [t.clash_filter for t in batch_tasks] == ["AOM", "AF"]

        wave_calls = {"AF": 0, "AOM": 0}

        def make_fake_gen(mode: str):
            def _gen(_spec_path: Path, wave_dir: Path, n_designs: int) -> None:
                wave_calls[mode] += 1
                for j in range(n_designs):
                    # First 2 of each wave are clash-free, 3rd clashes, 4th has corrupt length (BadResidueMap)
                    if j < 2:
                        pt, bad = safe_point, False
                    elif j == 2:
                        pt, bad = clash_point, False
                    else:
                        pt, bad = safe_point, True
                    cif_p = wave_dir / "inference_samples" / "s0" / f"d_{j:03d}_generated.cif"
                    _write_fake_rfd4_cif(
                        cif_p, struct, epi_res, per_isl,
                        clash_shift_xyz=pt, corrupt_length=bad,
                    )
            return _gen

        for t in batch_tasks:
            t_dict = {
                "task_key": t.task_key,
                "pdb_id": t.pdb_id,
                "epitope": t.epitope,
                "clash_filter": t.clash_filter,
                "primary_category": t.primary_category,
                "categories": t.categories,
            }
            rec = run_one_task(
                t_dict,
                ws,
                target_survivors=3,
                wave_size_base=4,
                max_generated=12,
                generator_fn=make_fake_gen(t.clash_filter),
                ensure_cif_fn=lambda p, _od: p,
            )
            # Each wave of 4 yields 2 passers + 1 clasher + 1 dropped -> 2 waves needed to reach >=3 survivors!
            assert rec["waves_completed"] == 2, rec
            assert rec["n_generated"] == 8
            assert rec["n_generated_valid"] == 6
            assert rec["n_dropped_invalid"] == 2
            assert rec["n_passed_prefilter"] == 4
            assert rec["n_selected_for_af2"] == 3

            rdir = ws / "runs" / t.task_key
            assert (rdir / "_DONE.json").is_file()
            assert (rdir / "dropped_designs.csv").is_file()
            assert (rdir / "af2_round1_candidates.fasta").is_file()

            # Verify Appendix-A outputs parse cleanly with existing rfd4 readers
            rfd4_csv = list(csv.DictReader((rdir / "tamarind_round1" / "rfd4_designs.csv").open()))
            assert len(rfd4_csv) == 6
            top_parsed = topology.topology_from_map(rfd4_csv[0]["motif_residue_map"], len(epi_res))
            assert len(top_parsed["epitope_positions"]) == len(epi_res)

            pdb1 = rfd4_read.read_pdb(rdir / "tamarind_round1" / "config_epitope_scaffold_0_model_1.pdb")
            res_ids = sorted({a.seq_id for a in pdb1.atoms if a.chain == "A"})
            assert res_ids == list(range(1, 104))

        assert wave_calls == {"AOM": 2, "AF": 2}

        # Re-building manifest at target_survivors=3 marks both complete (0 pending)
        summary2 = build_manifests(csv_p, ws, target_survivors=3, max_generated=12)
        assert summary2["n_completed"] == 2 and summary2["n_pending"] == 0

        # Deepening AF task to target_survivors=5 reuses waves 0 and 1 from disk and runs ONLY 1 new wave!
        af_task = batch_tasks[1]
        rec_deep = run_one_task(
            {
                "task_key": af_task.task_key,
                "pdb_id": af_task.pdb_id,
                "epitope": af_task.epitope,
                "clash_filter": af_task.clash_filter,
                "primary_category": af_task.primary_category,
                "categories": af_task.categories,
            },
            ws,
            target_survivors=5,
            wave_size_base=4,
            max_generated=12,
            generator_fn=make_fake_gen("AF"),
            ensure_cif_fn=lambda p, _od: p,
        )
        assert wave_calls["AF"] == 3, wave_calls  # only 1 additional wave executed!
        assert rec_deep["waves_completed"] == 3
        assert rec_deep["n_passed_prefilter"] == 6
        assert rec_deep["n_selected_for_af2"] == 5

        rep = summarize_ws(ws)
        assert rep["n_tasks_total"] == 2
        assert make_task_key("8PWW", epitope, "af") == af_task.task_key

        # Export polyclonal_responses only (should include AOM task, exclude AF task, and bundle ONLY selected PDBs)
        aom_task = batch_tasks[0]
        exp_poly = export_round1(
            ws,
            categories={"polyclonal_responses"},
            bundle_selected_pdbs=True,
        )
        assert exp_poly["tasks_exported"] == 1
        assert exp_poly["skipped_incomplete"] == 0
        assert exp_poly["selected_rows"] == 3
        assert exp_poly["all_design_rows"] == 6

        with open(exp_poly["summary_csv"], "r", encoding="utf-8", newline="") as fh:
            sum_rows = list(csv.DictReader(fh))
        assert len(sum_rows) == 1
        assert sum_rows[0]["task_key"] == aom_task.task_key

        with gzip.open(exp_poly["selected_csv_gz"], "rt", encoding="utf-8", newline="") as fh:
            sel_rows = list(csv.DictReader(fh))
        assert len(sel_rows) == 3
        expected_pdb_arcs = {
            f"{aom_task.task_key}/{r['run_pdb_relpath'].split('/', 2)[2]}" for r in sel_rows
        }

        with gzip.open(exp_poly["all_designs_csv_gz"], "rt", encoding="utf-8", newline="") as fh:
            all_rows = list(csv.DictReader(fh))
        assert len(all_rows) == 6

        with tarfile.open(exp_poly["selected_pdbs_tar_gz"], "r:gz") as tf:
            names = set(tf.getnames())
        archived_pdbs = {n for n in names if n.endswith(".pdb")}
        assert archived_pdbs == expected_pdb_arcs
        assert f"{aom_task.task_key}/tamarind_round1/backbone_clash_filter.csv" in names
        assert not any(n.startswith(af_task.task_key) for n in names)

        # Exporting all categories exports both tasks cleanly
        exp_all = export_round1(ws, categories=None, include_all_designs=False, bundle_selected_pdbs=False)
        assert exp_all["tasks_exported"] == 2
        assert exp_all["all_designs_csv_gz"] is None
        assert exp_all["selected_pdbs_tar_gz"] is None


if __name__ == "__main__":
    for name, fn in sorted(globals().items()):
        if name.startswith("test_") and callable(fn):
            fn()
            print(f"  ok: {name}")
    print("all dp5 round-1 tests passed")
