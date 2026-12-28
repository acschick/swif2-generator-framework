"""Phase configuration and scan bookkeeping, without farm dependencies."""
import ast
import csv
from pathlib import Path
import tempfile
import unittest

from generators.RBHG.phase_study.phase_scan import TEMPLATE, parse_stats, summarize


class PhaseTests(unittest.TestCase):
    def test_template_configuration(self):
        # Importing the launcher would submit jobs.
        path = TEMPLATE.parents[1] / "swif2_RBHG.py"
        nodes = [n for n in ast.parse(path.read_text()).body
                 if (isinstance(n, ast.FunctionDef) and n.name == "phase_settings")
                 or (isinstance(n, ast.Assign) and isinstance(n.targets[0], ast.Name)
                     and n.targets[0].id == "PHASE_MARKER")]
        ns = {}
        exec(compile(ast.Module(body=nodes, type_ignores=[]), str(path), "exec"), ns)
        settings = ns["phase_settings"]
        old = TEMPLATE.with_name("temp_lepton_event_v113.f")
        self.assertEqual(settings(old, 16, False), {})
        with self.assertRaises(ValueError):
            settings(old, 4, True)
        for phase in [0, 1, 16, 128]:
            (key, value), = settings(TEMPLATE, phase, True).items()
            self.assertIn(f"phase_space = {phase}\n", TEMPLATE.read_text().replace(key, value))
        self.assertEqual(settings(TEMPLATE, "log", True), {ns["PHASE_MARKER"]: "-1"})
        self.assertEqual(TEMPLATE.read_text().count("jacobian=theta1*sin(theta1)*theta2*sin(theta2)"), 3)
        for invalid in [-1, 1.5, True, "4", 2**31]:
            with self.assertRaises(ValueError):
                settings(TEMPLATE, invalid, True)

    def test_vector_angles_and_gaps(self):
        try:
            import numpy as np
        except ImportError:
            self.skipTest("optional numpy dependency")
        from generators.RBHG.phase_study.check_phase_vectors import angles, cdf_gap, check_kinematics
        data = np.zeros((2, 13))
        data[:, 4] = data[:, 8] = 1
        data[0, 2] = 1
        data[1, 7] = 1
        np.testing.assert_allclose(angles(data), [[0, 45], [0, 45]])
        self.assertEqual(cdf_gap(np.array([1, 2]), np.array([1, 3])), 0.5)
        with self.assertRaises(ValueError):
            check_kinematics(data, 1, "ee")

    def test_radiation_and_recoil_diagnostics(self):
        try:
            import numpy as np
        except ImportError:
            self.skipTest("optional numpy dependency")
        from generators.RBHG.phase_study.check_phase_vectors import check_kinematics
        # Synthetic event with a missing collinear photon and a stationary recoil.
        mass = float(np.float32(.00051099))
        mt = float(np.float32(.93827208))
        e = np.hypot(1., mass)
        data = np.array([[3., e, 0., 0., 1., e, 0., 0., 1., mt, 0., 0., 0.]])
        with self.assertRaises(ValueError):
            check_kinematics(data, 1, "ee")
        check_kinematics(data, 1, "ee", radiation=True)
        data[0, 9] += 8e-6
        with self.assertRaises(ValueError):
            check_kinematics(data, 1, "ee", radiation=True)
        flagged = []
        check_kinematics(data, 1, "ee", radiation=True, flagged=flagged)
        self.assertEqual(flagged[0][0], 1)
        self.assertAlmostEqual(flagged[0][1], 8e-6)

    def test_log_mode(self):
        from generators.RBHG.phase_study.phase_scan import phase_code
        self.assertEqual(phase_code("log"), -1)
        log = """Phase space parameter = -1
        Proposal counts 100 40 2
        Total failures = 90 for 10 accepted events
        Events exceeding max xsctn = 0"""
        self.assertEqual(parse_stats(log, 10, -1)["attempts"], 100)

    def test_counts_and_ranking(self):
        log = """Phase space parameter = 16
        Proposal counts 1000 400 2
        Total failures = 900 for 10 accepted events
        Events exceeding max xsctn = 0"""
        counts = parse_stats(log, 10, 16)
        self.assertEqual(counts["efficiency"], 0.01)
        with self.assertRaises(ValueError):
            parse_stats(log, 11, 16)
        row = dict(counts, experiment="CPP", Z=82, theta_min=.3, theta_max=7,
                   phase=16, status="ok", seconds=2)
        with tempfile.TemporaryDirectory() as tmp:
            summarize([row, dict(row, phase=32, seconds=1, bad_max=1),
                       dict(row, phase=64, seconds=.1),
                       dict(row, phase=64, status="timeout", seconds=1)], Path(tmp))
            with (Path(tmp) / "fastest.csv").open() as f:
                self.assertEqual([r["phase"] for r in csv.DictReader(f)], ["16"])
