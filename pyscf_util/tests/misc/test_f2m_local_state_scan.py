"""Unit tests for pyscf_util.misc.f2m_local_state_scan (no binary needed)."""

import argparse
import unittest

from pyscf_util.misc import f2m_local_state_scan as lns

LOG_FINAL = """\
task 0 final energies:
  state  0 : -116.410994345827
"""

LOG_REDIG = """\
final space re-diagonalized : E0 = -22137.281336229644 (ncsf = 503)
task 0 final energies:
  state  0 : -22137.281336229644
"""

LOG_EIG = """\
*************** End MatrixDiag ***************
Eig[   0]  :   -116.38405772
"""


class TestParsing(unittest.TestCase):
    def test_final_energies(self):
        self.assertAlmostEqual(lns.parse_energy(LOG_FINAL), -116.410994345827, places=12)

    def test_redig(self):
        self.assertAlmostEqual(lns.parse_energy(LOG_REDIG), -22137.281336229644, places=10)

    def test_eig_fallback(self):
        self.assertAlmostEqual(lns.parse_energy(LOG_EIG), -116.38405772, places=10)

    def test_no_energy(self):
        self.assertIsNone(lns.parse_energy("nothing here"))

    def test_ncsf(self):
        self.assertEqual(lns.parse_ncsf("ncsf       = 503\ntask 0 ... ncsf = 1"), 1)
        self.assertEqual(lns.parse_ncsf("ncsf       = 503\n"), 503)
        self.assertIsNone(lns.parse_ncsf("no ncsf"))


class TestEnpt2(unittest.TestCase):
    LOG = """\
[ENPT2] ncsf = 506, e2 = -1.5195159181e-02, e2_p = -4.0397420810e-01, n_q = 2601, tasks = 236
task 0 final energies:
  state  0 : -116.387626182885
"""

    def test_parse(self):
        d = lns.parse_enpt2(self.LOG)
        self.assertIsNotNone(d)
        self.assertEqual(len(d), 1)
        self.assertEqual(d[0]["ncsf"], 506)
        self.assertAlmostEqual(d[0]["e2"], -1.5195159181e-02, places=12)
        self.assertEqual(d[0]["n_q"], 2601)
        self.assertEqual(d[0]["n_tasks"], 236)

    def test_missing(self):
        self.assertIsNone(lns.parse_enpt2("task 0 final energies:\n  state  0 : -1.0\n"))

    def test_point_e_enpt2(self):
        p = lns.Point(labels=["3", "2"], e=-116.387626182885, e2=-0.015195159181)
        self.assertAlmostEqual(p.e_enpt2, -116.402821342066, places=10)
        p2 = lns.Point(labels=["3"], e=-115.0)
        self.assertIsNone(p2.e_enpt2)


class TestCommand(unittest.TestCase):
    def test_fe2s2(self):
        s = lns.system_config("fe2s2")
        cmd = lns.build_command(s, "exe", "in", "fid")
        self.assertEqual(len(cmd), 12)
        self.assertEqual(cmd[:3], ["exe", "in", "fid"])
        self.assertEqual(cmd[3:], ["10", "3", "4", "3", "0", "0", "0", "1", "1"])

    def test_fe4s4(self):
        s = lns.system_config("fe4s4")
        cmd = lns.build_command(s, "exe", "in", "fid", prune=0)
        self.assertEqual(len(cmd), 12)
        self.assertEqual(cmd[3:], ["20", "3", "4", "3", "0", "0", "0", "1", "0"])

    def test_pcluster(self):
        s = lns.system_config("pn")
        cmd = lns.build_command(
            s, "exe", "in", "fid", init_guess_max=500, init_guess_cmin=1e-3, prune=0
        )
        self.assertEqual(len(cmd), 15)
        self.assertEqual(cmd[3:9], ["20", "3", "4", "3", "0", "1"])
        self.assertEqual(cmd[11:], ["-1", "500", "0", "1.0000000000e-03"])

    def test_femoco(self):
        s = lns.system_config("femoco")
        cmd = lns.build_command(s, "exe", "in", "fid")
        self.assertEqual(len(cmd), 15)
        self.assertEqual(cmd[3:9], ["20", "3", "4", "3", "0", "1"])
        self.assertEqual(cmd[11:], ["0", "0", "1", "0.0000000000e+00"])

    def test_input_text(self):
        s = lns.system_config("fe2s2")
        text = lns.build_input_text(s, "1e-4", "1e-6")
        self.assertIn("cmin=1e-4", text)
        self.assertIn("nsegment=0 0 10 10 0 0", text)
        self.assertIn("selection=1", text)
        self.assertIn("task=0 0 1 1", text)
        self.assertIn("nstates=1", text)
        self.assertIn("dumprdm=0", text)

    def test_input_text_nroots(self):
        s = lns.system_config("fe2s2")
        text = lns.build_input_text(s, "1e-4", "1e-6", nroots=3)
        self.assertIn("task=0 0 3 1 1 1", text)
        self.assertIn("nstates=3", text)

    def test_system_configs(self):
        self.assertEqual(sorted(lns._SYSTEMS), ["fe2s2", "fe4s4", "femoco", "p1+", "pn", "pox"])
        for key in ("fe2s2", "fe4s4", "pn", "p1+", "pox", "femoco"):
            s = lns.system_config(key)
            self.assertIn(s.kind, ("fe2s2", "fe4s4", "pcluster", "femoco"))
        for tok in lns.DEFAULT_CANDIDATES + lns.DEFAULT_BASE:
            self.assertIn(tok, lns.VALENCE_LABELS)


class TestScanStrategy(unittest.TestCase):
    @staticmethod
    def _args():
        return argparse.Namespace(
            exe=None,
            init_guess_max=0,
            init_guess_cmin=0.0,
            prune=1,
            timeout=None,
            threads=None,
            jobs=1,
        )

    def _fake_batch(self, energies):
        def fake(system, labels_list, cmin, etol, workdir, args):
            out = []
            for v in labels_list:
                e = energies.get(tuple(v))
                out.append(lns.Point(labels=list(v), e=e, ncsf=10, wall=0.0))
            return out

        return fake

    def test_forward_greedy(self):
        energies = {
            ("3",): 0.0,
            ("3", "1"): -0.005,
            ("3", "2"): -0.0012,
            ("3", "4"): -0.0008,
            ("3", "1", "2"): -0.0060,
            ("3", "1", "4"): -0.0052,
        }
        orig = lns._run_batch
        lns._run_batch = self._fake_batch(energies)
        try:
            final, points, _ = lns.forward_scan(
                lns.system_config("fe2s2"),
                "1e-2",
                "1e-6",
                "/tmp/x",
                ["3"],
                ["1", "2", "4"],
                1e-3,
                10,
                self._args(),
            )
        finally:
            lns._run_batch = orig
        # 第一轮 +1 (ΔE=5e-3)，第二轮 +2 (ΔE=1e-3，不 < 1e-3 所以加入)，第三轮无候选
        self.assertEqual(final, ["3", "1", "2"])

    def test_forward_stops_below_threshold(self):
        energies = {("3",): 0.0, ("3", "1"): -0.0005, ("3", "2"): -0.0004}
        orig = lns._run_batch
        lns._run_batch = self._fake_batch(energies)
        try:
            final, _, _ = lns.forward_scan(
                lns.system_config("fe2s2"), "1e-2", "1e-6", "/tmp/x",
                ["3"], ["1", "2"], 1e-3, 10, self._args(),
            )
        finally:
            lns._run_batch = orig
        self.assertEqual(final, ["3"])

    def test_backward(self):
        energies = {
            ("3", "1", "2"): 0.0,
            ("3", "2"): 0.0004,   # 去掉 1 的代价 4e-4 < 1e-3 -> 删掉 1
            ("3",): 0.0012,       # 去掉 2 的代价 1.2e-3 -> 保留 2
        }
        orig = lns._run_batch
        lns._run_batch = self._fake_batch(energies)
        try:
            final, _ = lns.backward_scan(
                lns.system_config("fe2s2"), "1e-2", "1e-6", "/tmp/x",
                ["3", "1", "2"], ["3"], 1e-3, self._args(),
            )
        finally:
            lns._run_batch = orig
        self.assertEqual(final, ["3", "2"])

    def test_failed_point_is_skipped(self):
        energies = {("3",): 0.0, ("3", "1"): None, ("3", "2"): -0.002}
        orig = lns._run_batch
        lns._run_batch = self._fake_batch(energies)
        try:
            final, _, _ = lns.forward_scan(
                lns.system_config("fe2s2"), "1e-2", "1e-6", "/tmp/x",
                ["3"], ["1", "2"], 1e-3, 10, self._args(),
            )
        finally:
            lns._run_batch = orig
        self.assertEqual(final, ["3", "2"])


class TestSpinArg(unittest.TestCase):
    def test_spin_cli(self):
        from pyscf_util.misc.f2m_local_state_scan import build_parser

        args = build_parser().parse_args(["--spin", "2"])
        self.assertEqual(args.spin, 2)
        self.assertIsNone(build_parser().parse_args([]).spin)


class TestCminScan(unittest.TestCase):
    def test_build_input_text(self):
        from pyscf_util.misc.f2m_cmin_scan import build_input_text
        from pyscf_util.misc.f2m_local_state_scan import system_config

        txt = build_input_text(system_config("fe2s2"), spin=2, nroots=5,
                               cmins=["1e-2", "5e-3"], etol="1e-6", perturbation=3)
        self.assertIn("cmin=1e-2 5e-3", txt)
        self.assertIn("task=2 0 5 1 1 1 1 1", txt)
        self.assertIn("spin=1.0", txt)
        self.assertIn("nstates=5", txt)
        self.assertIn("perturbation=3", txt)

    def test_parse_scan_output(self):
        from pyscf_util.misc.f2m_cmin_scan import parse_scan_output

        text = (
            "[SCAN] cmin = 1.0000000000e-02  state = 0  ncsf = 509  ncsf_q = 406214  "
            "evar = -116.394861574494  ept = -1.0728988267e-01  etot = -116.502151457169\n"
            "[SCAN] cmin = 1.0000000000e-02  state = 1  ncsf = 509  ncsf_q = 406214  "
            "evar = -116.312121144868  ept = -1.3056196325e-01  etot = -116.442683108117\n"
            "[SCAN] cmin = 5.0000000000e-03  state = 0  ncsf = 1396  ncsf_q = 455188  "
            "evar = -116.451614754402  ept = -5.7745031137e-02  etot = -116.509359785539\n"
        )
        rows = parse_scan_output(text)
        self.assertEqual(len(rows), 3)
        self.assertEqual(rows[0]["state"], 0)
        self.assertAlmostEqual(rows[0]["cmin"], 1e-2)
        self.assertEqual(rows[0]["ncsf"], 509)
        self.assertEqual(rows[0]["ncsf_q"], 406214)
        # etot / evar / ept are printed with different precision in the app
        self.assertAlmostEqual(rows[0]["etot"], rows[0]["evar"] + rows[0]["ept"], places=9)


class TestFeMoCli(unittest.TestCase):
    def test_fe5_and_mo(self):
        from pyscf_util.misc.f2m_cmin_scan import _parse_fe_env, build_parser

        args = build_parser().parse_args(["--fe5", "2L0", "--mo-valences", "3L0"])
        env = _parse_fe_env(args)
        self.assertEqual(env["FE_VALENCES_FE5"], "2L0")
        self.assertEqual(env["MO_VALENCES"], "3L0")

    def test_system_choices(self):
        from pyscf_util.misc.f2m_cmin_scan import build_parser

        parser = build_parser()
        for key in ("fe2s2", "fe4s4", "pn", "p1+", "pox", "femoco"):
            self.assertEqual(parser.parse_args(["--system", key]).system, key)


class TestLayeredTokens(unittest.TestCase):
    def test_layered_tokens(self):
        from pyscf_util.misc.f2m_local_state_scan import is_valid_valence_token

        for tok in ("3L0", "3L1", "3L2", "2L0", "-1L0", "0L1", "8L0"):
            self.assertTrue(is_valid_valence_token(tok), tok)
        for tok in ("3L3", "9L0", "3l0", "L0", "3L"):
            self.assertFalse(is_valid_valence_token(tok), tok)
        # classic / d^n forms still work
        self.assertTrue(is_valid_valence_token("3"))
        self.assertTrue(is_valid_valence_token("d6:2:2"))


class TestLayerGreedy(unittest.TestCase):
    def test_layered_parts(self):
        from pyscf_util.misc.f2m_local_state_scan import layered_parts

        self.assertEqual(layered_parts("3L1"), (3, 1))
        self.assertEqual(layered_parts("2L0"), (2, 0))
        self.assertEqual(layered_parts("-1L2"), (-1, 2))
        self.assertIsNone(layered_parts("3"))
        self.assertIsNone(layered_parts("d6:2:2"))

    def test_filter_layer_candidates(self):
        from pyscf_util.misc.f2m_local_state_scan import filter_layer_candidates

        eligible, skipped = filter_layer_candidates(["3L0"], ["3L1", "3L2", "2L0"])
        self.assertEqual(eligible, ["3L1", "2L0"])
        self.assertEqual(skipped, [("3L2", ["3L1"])])

        eligible, skipped = filter_layer_candidates([], ["3L1"])
        self.assertEqual(eligible, [])
        self.assertEqual(skipped, [("3L1", ["3L0"])])

        eligible, skipped = filter_layer_candidates(["3L0", "3L1"], ["3L2"])
        self.assertEqual(eligible, ["3L2"])
        self.assertEqual(skipped, [])


class TestLocalDynCorr(unittest.TestCase):
    def test_union_tokens(self):
        from pyscf_util.misc.f2m_local_dyn_corr import union_tokens

        self.assertEqual(union_tokens("3L0,3L1", "3L1,3L2"), "3L0,3L1,3L2")
        self.assertEqual(union_tokens("", "2L0"), "2L0")

    def test_block_env(self):
        from pyscf_util.misc.f2m_local_dyn_corr import block_env

        blocks = ["Fe1", "Fe2"]
        e0 = block_env(blocks, "3L0,3L1", None, "")
        self.assertEqual(e0["FE_VALENCES"], "3L0,3L1")
        self.assertNotIn("FE_VALENCES_FE1", e0)
        e1 = block_env(blocks, "3L0,3L1", "Fe1", "2L0")
        self.assertEqual(e1["FE_VALENCES"], "3L0,3L1")
        self.assertEqual(e1["FE_VALENCES_FE1"], "3L0,3L1,2L0")
        self.assertNotIn("FE_VALENCES_FE2", e1)
        emo = block_env(["Fe1", "Mo"], "3L0", "Mo", "4L0", mo_base="2L0")
        self.assertEqual(emo["MO_VALENCES"], "2L0,4L0")

    def test_total(self):
        from pyscf_util.misc.f2m_local_dyn_corr import total_energy

        # 2 blocks: E0 + (E1-E0) + (E2-E0) = E1 + E2 - E0
        self.assertAlmostEqual(total_energy(-10.0, [-9.0, -8.0]), -7.0)


if __name__ == "__main__":
    unittest.main()
