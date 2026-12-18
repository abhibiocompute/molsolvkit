import os
import sys
import tempfile
import threading
import time
import unittest
from pathlib import Path

from molsolvkit import runner
from molsolvkit.runner import (
    clean_error,
    prepare_job_dir,
    run_command,
    terminate_active_processes,
)


class TestRunner(unittest.TestCase):
    def test_success_and_logs(self):
        with tempfile.TemporaryDirectory() as td:
            rc, elapsed, timed_out = run_command(
                [sys.executable, "-c", "import sys; print('hello'); print('oops', file=sys.stderr)"],
                cwd=Path(td),
                env=os.environ.copy(),
                timeout=60,
            )
            self.assertEqual(rc, 0)
            self.assertFalse(timed_out)
            self.assertGreaterEqual(elapsed, 0.0)
            self.assertIn("hello", (Path(td) / "stdout.log").read_text(encoding="utf-8"))
            self.assertIn("oops", (Path(td) / "stderr.log").read_text(encoding="utf-8"))

    def test_stdin_path_is_connected(self):
        with tempfile.TemporaryDirectory() as td:
            resp = Path(td) / "responses.txt"
            resp.write_text("12\n0.001\nq\n", encoding="utf-8")
            rc, _, timed_out = run_command(
                [sys.executable, "-c", "import sys; print(sys.stdin.read().strip())"],
                cwd=Path(td),
                env=os.environ.copy(),
                timeout=60,
                stdin_path=resp,
            )
            self.assertEqual(rc, 0)
            self.assertFalse(timed_out)
            out = (Path(td) / "stdout.log").read_text(encoding="utf-8")
            self.assertIn("12", out)
            self.assertIn("0.001", out)

    def test_timeout_kills_process(self):
        with tempfile.TemporaryDirectory() as td:
            rc, elapsed, timed_out = run_command(
                [sys.executable, "-c", "import time; time.sleep(30)"],
                cwd=Path(td),
                env=os.environ.copy(),
                timeout=0.7,
            )
            self.assertTrue(timed_out)
            self.assertLess(elapsed, 20.0)
            self.assertNotEqual(rc, 0)

    def test_terminate_active_processes(self):
        with tempfile.TemporaryDirectory() as td:
            result = {}

            def target():
                result["out"] = run_command(
                    [sys.executable, "-c", "import time; time.sleep(30)"],
                    cwd=Path(td),
                    env=os.environ.copy(),
                    timeout=0,
                )

            t = threading.Thread(target=target)
            t.start()
            deadline = time.monotonic() + 10
            while time.monotonic() < deadline:
                with runner._ACTIVE_LOCK:
                    if runner._ACTIVE_PROCS:
                        break
                time.sleep(0.05)
            terminate_active_processes()
            t.join(timeout=15)
            self.assertFalse(t.is_alive())
            self.assertIn("out", result)
            self.assertNotEqual(result["out"][0], 0)

    def test_prepare_job_dir_cleans_stale_files(self):
        with tempfile.TemporaryDirectory() as td:
            d = Path(td) / "job"
            d.mkdir()
            (d / "old.out").write_text("stale", encoding="utf-8")
            prepare_job_dir(d)
            self.assertTrue(d.is_dir())
            self.assertEqual(list(d.iterdir()), [])

    def test_clean_error(self):
        msg = clean_error("line1\n  line2\tline3 " * 20, max_len=40)
        self.assertNotIn("\n", msg)
        self.assertLessEqual(len(msg), 40)
        self.assertTrue(msg.endswith("..."))
        self.assertEqual(clean_error(None), "")


if __name__ == "__main__":
    unittest.main()
