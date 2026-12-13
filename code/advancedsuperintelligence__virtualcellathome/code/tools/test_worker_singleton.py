"""Set PYTHONPATH to client, then run this file with the worker Python. GPU-free."""
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from worker_singleton import worker_singleton


class Ownership(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name) / "worker.pid"

    def contender(self):
        script = "from worker_singleton import worker_singleton; from pathlib import Path; import sys\nwith worker_singleton(Path(sys.argv[1])): pass"
        return subprocess.run([sys.executable, "-c", script, str(self.path)], capture_output=True, text=True, timeout=15)

    def test_two_processes_and_reacquisition(self):
        with worker_singleton(self.path):
            self.assertEqual(self.path.read_text(), str(os.getpid()))
            other = self.contender()
            self.assertNotEqual(other.returncode, 0)
            self.assertIn("owns the GPU", other.stderr)
            self.assertEqual(self.path.read_text(), str(os.getpid()))
        self.assertFalse(self.path.exists())
        self.assertEqual(self.contender().returncode, 0)

    def test_legacy_live_owner_survives(self):
        # Use an independent child so the regression cannot terminate the test runner.
        owner = subprocess.Popen([sys.executable, "-c", "import sys; sys.stdin.read()"], stdin=subprocess.PIPE)
        try:
            self.path.write_text(str(owner.pid))
            other = self.contender()
            self.assertNotEqual(other.returncode, 0)
            self.assertIn("owns the worker PID file", other.stderr)
            self.assertIsNone(owner.poll())
            self.assertEqual(self.path.read_text(), str(owner.pid))
        finally:
            owner.communicate(timeout=10)

    def test_crash_recovery(self):
        script = "from worker_singleton import worker_singleton; import sys, os; from pathlib import Path\nwith worker_singleton(Path(sys.argv[1])): os._exit(17)"
        first = subprocess.run([sys.executable, "-c", script, str(self.path)], timeout=15)
        self.assertEqual(first.returncode, 17)
        self.assertTrue(self.path.exists())
        self.assertEqual(self.contender().returncode, 0)
        self.assertFalse(self.path.exists())

    def test_unreadable_legacy_pid_preserved(self):
        self.path.write_text("unknown")
        self.assertIn("Could not identify", self.contender().stderr)
        self.assertEqual(self.path.read_text(), "unknown")


if __name__ == "__main__":
    unittest.main(verbosity=2)
