"""Unit tests for the FeMoco / P-cluster F2M_iCIPT2 drivers (no binary needed)."""

import os
import tempfile
import unittest

from pyscf_util.MeanField import f2micipt2_femoco as femoco
from pyscf_util.MeanField import f2micipt2_pcluster as pcluster

FCIDUMP_FEMOCO = """ &FCI NORB=  76,NELEC=113,MS2=3,   ORBSYM=1,1,1,1,
   ISYM=1,  &END
 0.0 1 1 1 1
"""

FCIDUMP_PN = """ &FCI NORB=  73,NELEC=114,MS2=0,   ORBSYM=1,1,1,1,
   ISYM=1,  &END
 0.0 1 1 1 1
"""


class TestFeMocoSolver(unittest.TestCase):
    def test_header_parser(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "FCIDUMP")
            with open(path, "w") as f:
                f.write(FCIDUMP_FEMOCO)
            self.assertEqual(femoco.read_fcidump_header(path), (76, 113, 3))

    def test_model_blocks(self):
        blocks = femoco.F2MiCIPT2FeMocoSolver.model_blocks
        self.assertEqual(len(blocks), 20)
        flat = sorted(i for _, b in blocks for i in b)
        self.assertEqual(flat, list(range(76)))

        solver = femoco.F2MiCIPT2FeMocoSolver(executable="/bin/true", mode=1)
        occ = [i for b in solver.occupied_block_ids for i in solver.model_blocks[b][1]]
        act = [i for b in solver.active_block_ids for i in solver.model_blocks[b][1]]
        self.assertEqual(sorted(occ + act), list(range(76)))
        self.assertEqual(len(set(occ) & set(act)), 0)
        # S + C 双占，Fe + Mo 活性（抽查几个块）
        self.assertTrue(all(i in occ for i in range(0, 2)))    # S1
        self.assertTrue(all(i in act for i in range(2, 7)))    # Fe1
        self.assertTrue(all(i in occ for i in range(40, 44)))  # C1
        self.assertTrue(all(i in act for i in range(68, 73)))  # Mo1
        self.assertTrue(all(i in occ for i in range(73, 76)))  # S11

    def test_defaults(self):
        solver = femoco.F2MiCIPT2FeMocoSolver(executable="/bin/true", mode=1, cmin="1e-3")
        self.assertEqual(solver.norb_model, 76)
        self.assertEqual(solver.spin, 3)
        self.assertEqual(solver.init_guess_cmin, 0.0)   # main mode: no cut
        self.assertFalse(solver.prune_init_guess)
        self.assertTrue(solver.only_ferro_antiferro)

        solver2 = femoco.F2MiCIPT2FeMocoSolver(executable="/bin/true", mode=2, cmin="1e-3")
        self.assertAlmostEqual(solver2.init_guess_cmin, 1e-4)  # cmin/10
        self.assertTrue(solver2.prune_init_guess)

    def test_cli(self):
        solver = femoco.F2MiCIPT2FeMocoSolver(
            executable="/bin/true",
            workdir="/tmp/x",
            spin=3,
            mode=1,
            cmin="1e-2",
            mx_spintwo=20,
            fe_config=3,
            init_guess_max=5000,
            init_guess_cmin=1e-3,
            prune_init_guess=False,
        )
        cmd = solver._build_cmd("inp", "FCIDUMP")
        self.assertEqual(len(cmd), 15)
        self.assertEqual(cmd[:3], ["/bin/true", "inp", "FCIDUMP"])
        self.assertEqual(cmd[3:7], ["20", "1", "1", "3"])
        self.assertEqual(cmd[8], "1")   # only_ferro_antiferro default True
        self.assertEqual(cmd[11:], ["3", "5000", "0", "1.0000000000e-03"])


class TestPClusterSolver(unittest.TestCase):
    def test_systems(self):
        self.assertEqual(sorted(pcluster.SYSTEMS_BY_NORB), [73, 75, 77])
        for norb, cfg in pcluster.SYSTEMS_BY_NORB.items():
            blocks = cfg["blocks"]
            flat = sorted(i for _, b in blocks for i in b)
            self.assertEqual(flat, list(range(norb)))
            self.assertEqual(
                sorted(cfg["occupied_block_ids"] + cfg["active_block_ids"]),
                list(range(len(blocks))),
            )
            self.assertEqual(len(cfg["active_block_ids"]), 8)  # 8 Fe

    def test_solver_by_norb(self):
        solver = pcluster.F2MiCIPT2PClusterSolver(executable="/bin/true", norb=75, mode=1)
        self.assertEqual(solver.norb_model, 75)
        self.assertEqual(solver.spin, 1)          # P^1+ MS2 = 1
        self.assertEqual(solver.nsegment, "0 0 37 38 0 0")
        self.assertEqual(solver.system_name, "P^1+")

        solver = pcluster.F2MiCIPT2PClusterSolver(executable="/bin/true", norb=77, mode=2, cmin="1e-3")
        self.assertEqual(solver.norb_model, 77)
        self.assertEqual(solver.spin, 0)
        self.assertAlmostEqual(solver.init_guess_cmin, 1e-4)
        self.assertTrue(solver.prune_init_guess)

    def test_cli(self):
        solver = pcluster.F2MiCIPT2PClusterSolver(
            executable="/bin/true",
            workdir="/tmp/x",
            norb=73,
            mode=1,
            cmin="1e-2",
            mx_spintwo=20,
            fe3_config=-1,
            init_guess_max=2000,
            init_guess_cmin=0.0,
            prune_init_guess=False,
        )
        cmd = solver._build_cmd("inp", "FCIDUMP")
        self.assertEqual(len(cmd), 15)
        self.assertEqual(cmd[11:], ["-1", "2000", "0", "0.0000000000e+00"])

    def test_invalid_norb(self):
        with self.assertRaises(ValueError):
            pcluster.F2MiCIPT2PClusterSolver(executable="/bin/true", norb=80)
        with self.assertRaises(ValueError):
            pcluster.F2MiCIPT2PClusterSolver(executable="/bin/true")

    def test_header_parser(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "FCIDUMP")
            with open(path, "w") as f:
                f.write(FCIDUMP_PN)
            self.assertEqual(pcluster.read_fcidump_header(path), (73, 114, 0))


if __name__ == "__main__":
    unittest.main()
