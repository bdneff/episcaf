"""Real AOM calculation on a native lysozyme control in the final AF3 directory layout."""
import csv
import tempfile
import unittest
from pathlib import Path
import sys

from Bio.PDB import MMCIFIO, PDBParser

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from scripts.aomclash_score_designs import main


class ScoreMerge(unittest.TestCase):
    def test_nested_af3_model_matches_pred_id(self):
        fixture = ROOT / "episcaf_v3/energetics/md/3hfm_apo/structures/3hfm.pdb"
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            native = folder / "lysozyme.pdb"
            atoms = [line[:21] + "A" + line[22:] for line in fixture.read_text().splitlines()
                     if line.startswith("ATOM  ") and line[21] == "Y"]
            native.write_text("\n".join(atoms) + "\nEND\n")
            design_id = "Lysozyme__contig0__seed0__rep0_fixed_dldesign_1"
            af3 = folder / "outputs" / design_id.lower()
            af3.mkdir(parents=True)
            io = MMCIFIO()
            io.set_structure(PDBParser(QUIET=True).get_structure("control", native))
            io.save(str(af3 / (af3.name + "_model.cif")))
            contigs = folder / "contigs.csv"
            contigs.write_text("id,contig_id,contig_string,epitope\nLysozyme,0,19-19/A20-34/95-95,A:20-34\n")
            metrics = folder / "metrics.csv"
            metrics.write_text("predID,id\n" + design_id + ",Lysozyme\n")
            main(["--designs", str(af3.parent), "--antigen", str(native), "--contigs", str(contigs),
                  "--merge", str(metrics), "--out", str(metrics), "--exclude-pdb", "3hfm"])
            with metrics.open() as fh:
                row, = csv.DictReader(fh)
            self.assertEqual(row["predID"], design_id)
            self.assertEqual(float(row["aomclash_pred"]), 0.0)


if __name__ == "__main__":
    unittest.main()
