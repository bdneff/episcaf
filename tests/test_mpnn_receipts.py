"""Exercise Slurm receipts locally. No scheduler or GPU required."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

SCRIPT = Path(__file__).resolve().parents[1] / "scripts/stage03_mpnn_submit.py"


class SubmissionTest(unittest.TestCase):
    def run_batches(self, receipt, hosts=1):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            stub = root / "sbatch"
            stub.write_text("#!/bin/sh\n" + receipt)
            stub.chmod(0o700)
            inputs = root / "fixed"
            inputs.mkdir()
            for index in range(hosts):
                (inputs / f"test{index}_fixed.pdb").touch()
            return subprocess.run(
                [sys.executable, str(SCRIPT), "--fixed_pdb_dir", str(inputs),
                 "--outdir", str(root / "out"), "--batch_size", "1"],
                env={**os.environ, "PATH": str(root) + os.pathsep + os.environ["PATH"]},
                capture_output=True, text=True,
            )

    def test_federated_job_id(self):
        result = self.run_batches('test "$1" = --parsable || exit 2\necho "123;gemini"')
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("Submitted batch 0000: 123\n", result.stdout)

    def test_partial_failure(self):
        result = self.run_batches('case "$2" in *0000.sh) echo 123;; '
                                  '*) echo "invalid account" >&2; exit 1;; esac', 2)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("invalid account", result.stderr)
        self.assertIn("Previously accepted job IDs: 123", result.stderr)
        self.assertNotIn("Submitted 2 jobs", result.stdout)

    def test_unrecognized_receipt(self):
        result = self.run_batches('echo "pending"')
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Check accounting", result.stderr)


if __name__ == "__main__":
    unittest.main()
