"""Offline tests of the A71 manifest and verifier. No clinical data used."""
import csv
import hashlib
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PIN = "0cc9138746c08b304f8dac92c31983e0ef44af1d"
FILES = dict((name, digest) for digest, name in (
    row.split() for row in (ROOT / "a71/locked/inputs.sha256").read_text().splitlines()))


class Inputs(unittest.TestCase):
    def check_local(self, script, folder, code):
        run = subprocess.run([sys.executable, str(script), str(folder)],
                             capture_output=True, text=True, timeout=30)
        self.assertEqual(run.returncode, code, run.stderr)
        result = json.loads(run.stdout)
        self.assertEqual(set(result), set(FILES))
        return result

    def test_recovery_map_matches_lock_and_downloader(self):
        with (ROOT / "TCGA_INPUTS.csv").open(newline="") as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows), 9)
        self.assertEqual({r["filename"]:r["sha256"] for r in rows}, FILES)
        self.assertIn(PIN, (ROOT / "verify_inputs.py").read_text())
        for r in rows:
            self.assertEqual(r["mirror_commit"], PIN)
            self.assertEqual(r["study"], r["filename"][:-4] + "_tcga_pan_can_atlas_2018")
            self.assertEqual(r["pinned_url"], "https://media.githubusercontent.com/media/inodb/datahub/" +
                             PIN + "/public/" + r["study"] + "/data_mrna_seq_v2_rsem.txt")
            self.assertEqual(r["original_filename"],"data_mrna_seq_v2_rsem.txt")

    def test_missing_mismatch_symlink(self):
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp)
            check = ROOT / "verify_inputs.py"
            self.assertEqual(set(self.check_local(check,path,2).values()), {"MISSING"})
            p = path / "blca.tsv"
            p.write_bytes(b"fixture")
            (path / "lgg.tsv").symlink_to(p)
            r = self.check_local(check,path,2)
            self.assertEqual(r["blca.tsv"], "LOCAL_MISMATCH")
            self.assertEqual(r["lgg.tsv"], "SYMLINK")
            self.assertEqual(p.read_bytes(), b"fixture")

    def test_fixture_only(self):
        # The test uses a separate dummy manifest inside a temporary folder.
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp)
            check = path / "verify_inputs.py"
            check.write_bytes((ROOT / "verify_inputs.py").read_bytes())
            lock = path / "a71/locked/inputs.sha256"
            lock.parent.mkdir(parents=True)
            dummy = []
            for name in FILES:
                token = ("synthetic fixture " + name).encode()
                (path / name).write_bytes(token)
                dummy.append(hashlib.sha256(token).hexdigest()+"  "+name)
            lock.write_text("\n".join(dummy)+"\n")
            self.assertEqual(set(self.check_local(check,path,0).values()),{"MATCH"})


if __name__ == "__main__":
    unittest.main()
