"""Logging setup: the [info]/[warn]/[err] format stage logs are checked
for, and that log output follows stderr wherever it is redirected.

    python3 -m unittest tests.test_log
"""

from __future__ import annotations

import contextlib
import io
import logging
import sys
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))
from poa.pipeline.common.log import StderrHandler, setup_logging  # noqa: E402

log = logging.getLogger("poa.test")


class Logging(unittest.TestCase):
    def setUp(self):
        root = logging.getLogger()
        saved = root.handlers[:], root.level
        self.addCleanup(lambda: (setattr(root, "handlers", saved[0]), root.setLevel(saved[1])))
        root.handlers = []

    def test_tags(self):
        setup_logging()
        buf = io.StringIO()
        with contextlib.redirect_stderr(buf):
            log.debug("hidden")
            log.info("a: scanned=1 failed=0")
            log.warning("b")
            log.error("c")
        self.assertEqual(buf.getvalue(), "[info] a: scanned=1 failed=0\n[warn] b\n[err] c\n")

    def test_setup_twice_adds_one_handler(self):
        setup_logging()
        setup_logging()
        self.assertEqual(sum(isinstance(h, StderrHandler) for h in logging.getLogger().handlers), 1)


if __name__ == "__main__":
    unittest.main()
