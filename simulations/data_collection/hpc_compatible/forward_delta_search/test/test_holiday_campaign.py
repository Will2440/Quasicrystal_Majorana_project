import csv
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]
SUBMIT = ROOT / "runscripts" / "submit_holiday_campaign.sh"
COLLECT = ROOT / "analysis" / "collect_holiday_campaign.py"


class HolidayCampaignTests(unittest.TestCase):
    def test_submitter_builds_primary_and_dependent_arrays(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fake = root / "sbatch"
            fake.write_text(
                "#!/bin/bash\n"
                "printf '%s\\n' \"$*\" >> \"$MOCK_CALLS\"\n"
                "count=$(wc -l < \"$MOCK_CALLS\")\n"
                "if (( count == ${MOCK_FAIL:-0} )); then exit 1; fi\n"
                "echo \"$((1000 + count))\"\n"
            )
            fake.chmod(0o755)
            env = dict(os.environ, PATH=f"{root}:{os.environ['PATH']}",
                       MOCK_CALLS=str(root / "calls"))
            destination = root / "campaign"
            result = subprocess.run(["bash", str(SUBMIT), str(destination)],
                                    env=env, text=True, capture_output=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            calls = (root / "calls").read_text().splitlines()
            self.assertEqual(len(calls), 24)
            for i in range(0, 24, 2):
                self.assertIn("--array=0-40", calls[i])
                self.assertNotIn("--dependency=", calls[i])
                self.assertIn(f"--dependency=afterany:{1001 + i}", calls[i + 1])
            with (destination / "submitted.tsv").open() as stream:
                self.assertEqual(len(list(csv.DictReader(stream, delimiter="\t"))), 24)

            env["MOCK_CALLS"] = str(root / "failure_calls")
            env["MOCK_FAIL"] = "4"
            failed = root / "failed"
            result = subprocess.run(["bash", str(SUBMIT), str(failed)],
                                    env=env, text=True, capture_output=True)
            self.assertNotEqual(result.returncode, 0)
            with (failed / "submitted.tsv").open() as stream:
                self.assertEqual(len(list(csv.DictReader(stream, delimiter="\t"))), 3)

    def test_collector_requires_completed_frontier_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            task = root / "gold" / "dense" / "fixed" / "rho_00"
            task.mkdir(parents=True)
            marker = task / "delta_001.done"
            marker.write_text("completed\n")
            (task / "delta_001_summary.csv").write_text(
                "index,rho,Delta,n_transitions\n1,1.0,0.001,2\n")
            result = subprocess.run([sys.executable, str(COLLECT), str(root)],
                                    text=True, capture_output=True)
            self.assertNotEqual(result.returncode, 0)
            (task / "delta_001_transitions.csv").write_text("mu\n0.2\n")
            result = subprocess.run([sys.executable, str(COLLECT), str(root)],
                                    text=True, capture_output=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            with (root / "completed_frontiers.csv").open() as stream:
                rows = list(csv.DictReader(stream))
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["ratio"], "gold")
            self.assertEqual(rows[0]["n_transitions"], "2")
            result = subprocess.run([sys.executable, str(COLLECT), str(root)],
                                    text=True, capture_output=True)
            self.assertNotEqual(result.returncode, 0)


if __name__ == "__main__":
    unittest.main()
