# coding=UTF-8
"""用 ``F2M_iCIPT2_FeMoco`` 作为 CI solver 的 [FeMo-cofactor] driver。

模型来自 ``Active-space-model-for-FeMoco``（**必须使用 reordered 的 FCIDUMP**）：

    NORB = 76, NELEC = 113, MS2 = 3 (quartet), CAS(113e, 76o)

轨道顺序（atom-contiguous，reordered FCIDUMP）::

    S1(2) Fe1(5) S2(3) S3(3) S4(3) Fe2(5) Fe3(5) Fe4(5) S5(3) S6(3) S7(3)
    C1(4) Fe5(5) Fe6(5) Fe7(5) S8(3) S9(3) S10(3) Mo1(5) S11(3)

电子结构：3 个 Fe(2+) + 4 个 Fe(3+)，Mo(3+) (4d^3, 主模式为低自旋 S=1/2)，
中心 C 2s2p 闭壳层，S 为 S(2-)。

局域态模式（累积）：

    mode 1 : 只有自旋激发（Fe2+/Fe3+，Mo3+ 低自旋）
    mode 2 : + MMCT（Fe+/Fe4+，Mo2+/Mo4+，Mo3+ 高自旋）
    mode 3 : + LMCT（配体激发，C/S 的局域激发）

程序接口（当前版本）::

    F2M_iCIPT2_FeMoco.exe <input> <FCIDUMP> <mx_spintwo> <mode> \\
        <mx_ligand_ext_level> <mx_ligand_spintwo> <calculate_dm> \\
        <only_ferro_antiferro> <hmat_brute_force_threshold> <hmat_update> \\
        <fe_config> <init_guess_max> <prune> <init_guess_cmin>

* ``fe_config``      : Fe(2+) 的放置方式（0..34；-1 = 全部 35 种都放进初猜）；
* ``init_guess_max`` : 仅用于测试：把初猜截断到前这么多个 CSF（0 = 不截断）；
* ``prune``          : selection 时是否允许剪掉初猜 CSF（1 = 允许）；
* ``init_guess_cmin``: 按 |c| > init_guess_cmin 截断初猜（0 = 不截断）。

本 driver 的默认值（按体系大小和稳定性选取）：

* ``mode``                : 1；
* ``spin``                : 3（从 FCIDUMP 的 MS2 读取，可覆盖）；
* ``mx_spintwo``          : 20；
* ``only_ferro_antiferro``: True（否则 7 个 Fe 的自旋空间太大）;
* ``fe_config``           : 0；
* ``init_guess_cmin``     : mode 1 为 0（**不截断**，保证轨道安全）；
                            mode 2/3 为 ``cmin/10``；
* ``prune_init_guess``    : mode 1 为 False，其余为 True。

注意：体系很大。做快速测试时请把 ``init_guess_max`` 设为 1000~10000 并把
``cmin`` 取大（例如 1e-2），否则第一步就会爆炸。
注意：程序在 selection 之后会对最终的 P 空间再做一次对角化，以保证
打印的最终能量、CI 向量和 RDM 互相自洽（早期版本在 FeMoco/PCluster
上缺少这一步，RDM 能量会比打印的最终能量低约 0.1 Ha，1-/2-RDM 收缩
检查也会失败）。``strict_rdm`` 默认 False 只是为了兼容旧二进制；用当前
版本时 1-/2-RDM 收缩检查可以通过。
"""

import re

from pyscf import tools

from pyscf_util.MeanField import f2micipt2 as _base
from pyscf_util.MeanField.f2micipt2 import (  # noqa: F401  (re-export)
    gauge_rotate_mo,
    mo_diagonal_weight,
    parse_ci_energies,
    parse_important_csfs,
    parse_local_states,
    parse_task_energies,
    rdm_energy,
    read_rdm1_csv,
    read_rdm2_csv,
)

# F2M_iCIPT2_FeMoco 写出的 RDM 文件名是写死的
F2M_DM1_NAME = "femoco_dm1.csv"
F2M_DM2_NAME = "femoco_dm2.csv"

# 76 个轨道 / 113 个电子
F2M_NORB = 76
F2M_NELEC = 113

#: 局域块：(name, n_orb, kind)
_BLOCK_SPEC = (
    ("S1", 2, "S"),
    ("Fe1", 5, "Fe"),
    ("S2", 3, "S"),
    ("S3", 3, "S"),
    ("S4", 3, "S"),
    ("Fe2", 5, "Fe"),
    ("Fe3", 5, "Fe"),
    ("Fe4", 5, "Fe"),
    ("S5", 3, "S"),
    ("S6", 3, "S"),
    ("S7", 3, "S"),
    ("C1", 4, "C"),
    ("Fe5", 5, "Fe"),
    ("Fe6", 5, "Fe"),
    ("Fe7", 5, "Fe"),
    ("S8", 3, "S"),
    ("S9", 3, "S"),
    ("S10", 3, "S"),
    ("Mo1", 5, "Mo"),
    ("S11", 3, "S"),
)


def _build_blocks(spec):
    blocks = []
    kinds = []
    iorb = 0
    for name, n_orb, kind in spec:
        blocks.append((name, list(range(iorb, iorb + n_orb))))
        kinds.append(kind)
        iorb += n_orb
    return tuple(blocks), tuple(kinds)


_BLOCKS, _BLOCK_KINDS = _build_blocks(_BLOCK_SPEC)
assert len(_BLOCKS) == 20 and sum(len(b[1]) for b in _BLOCKS) == F2M_NORB

_HEADER_RE = re.compile(
    r"NORB\s*=\s*(\d+)\s*,\s*NELEC\s*=\s*(\d+)\s*,\s*MS2\s*=\s*(\d+)"
)


def read_fcidump_header(path):
    """只读 FCIDUMP 的 &FCI 头（很快），返回 (norb, nelec, ms2)。"""
    with open(path) as f:
        head = f.read(200000)
    m = _HEADER_RE.search(head.replace("\n", " "))
    if m is None:
        raise ValueError(
            "Cannot parse NORB/NELEC/MS2 from the FCIDUMP header of %s" % path
        )
    return int(m.group(1)), int(m.group(2)), int(m.group(3))


class F2MiCIPT2FeMocoSolver(_base.F2MiCIPT2Solver):
    """把 ``F2M_iCIPT2_FeMoco`` 包装成 PySCF 的 FCI solver。

    参数与 :class:`~pyscf_util.MeanField.f2micipt2.F2MiCIPT2Solver` 相同，
    另外支持 FeMoco 特有的 ``fe_config`` / ``init_guess_max`` /
    ``init_guess_cmin``。
    """

    model_name = "FeMoco"
    model_tag = "FeMoco"
    norb_model = F2M_NORB
    nelec_model = F2M_NELEC
    dm1_name = F2M_DM1_NAME
    dm2_name = F2M_DM2_NAME
    default_nsegment = "0 0 38 38 0 0"
    default_mx_spintwo = 20
    exe_env = "F2M_ICIPT2_FEMOCO"
    exe_name = "F2M_iCIPT2_FeMoco.exe"

    #: 局域块 (name, orbitals)
    model_blocks = _BLOCKS
    #: 双占（占据）与活性块：mode 1/2 时 S/C 闭壳层，Fe/Mo 活性
    occupied_block_ids = tuple(i for i, k in enumerate(_BLOCK_KINDS) if k in ("S", "C"))
    active_block_ids = tuple(i for i, k in enumerate(_BLOCK_KINDS) if k in ("Fe", "Mo"))

    def __init__(
        self,
        executable=None,
        workdir=None,
        spin=3,
        nroots=1,
        weights=None,
        cmin=1e-4,
        etol=1e-10,
        mx_spintwo=None,
        mode=1,
        mx_ligand_ext_level=1,
        mx_ligand_spintwo=3,
        nsegment=None,
        nvalelec=2,
        irrep=0,
        selection=1,
        calc_rdm=True,
        dumprdm=None,
        energy_source="rdm",
        only_ferro_antiferro=True,
        hmat_brute_force_threshold=0,
        hmat_update=True,
        fe_config=0,
        init_guess_max=0,
        init_guess_cmin=None,
        prune_init_guess=None,
        strict_rdm=False,
        perturbation=None,
        omp_num_threads=None,
        print_ci_each_call=True,
        n_top_csf=3,
        vector_following=False,
        istate=0,
        nbuf0=None,
        davidson=None,
        init_cfgspace=None,
        init_local_states=None,
        verbose=None,
    ):
        if mode not in (1, 2, 3):
            raise ValueError("mode must be 1, 2 or 3 (got %r)" % (mode,))

        if prune_init_guess is None:
            # main mode: 不剪初猜（保证轨道优化稳定）；其余模式允许剪
            prune_init_guess = mode != 1
        if init_guess_cmin is None:
            # main mode: 不截断；MMCT/LMCT: 建议 cut 到 cmin/10
            init_guess_cmin = 0.0 if mode == 1 else float(cmin) / 10.0
        if float(init_guess_cmin) < 0:
            raise ValueError("init_guess_cmin must be >= 0")

        super().__init__(
            executable=executable,
            workdir=workdir,
            spin=spin,
            nroots=nroots,
            weights=weights,
            cmin=cmin,
            etol=etol,
            mx_spintwo=mx_spintwo,
            mode=mode,
            mx_ligand_ext_level=mx_ligand_ext_level,
            mx_ligand_spintwo=mx_ligand_spintwo,
            nsegment=nsegment,
            nvalelec=nvalelec,
            irrep=irrep,
            selection=selection,
            calc_rdm=calc_rdm,
            dumprdm=dumprdm,
            energy_source=energy_source,
            only_ferro_antiferro=only_ferro_antiferro,
            hmat_brute_force_threshold=hmat_brute_force_threshold,
            hmat_update=hmat_update,
            prune_init_guess=prune_init_guess,
            strict_rdm=strict_rdm,
            perturbation=perturbation,
            omp_num_threads=omp_num_threads,
            print_ci_each_call=print_ci_each_call,
            n_top_csf=n_top_csf,
            vector_following=vector_following,
            istate=istate,
            nbuf0=nbuf0,
            davidson=davidson,
            init_cfgspace=init_cfgspace,
            init_local_states=init_local_states,
            verbose=verbose,
        )

        self.fe_config = int(fe_config)
        self.init_guess_max = int(init_guess_max)
        self.init_guess_cmin = float(init_guess_cmin)

    def dump_flags(self, verbose=None):
        super().dump_flags(verbose)
        log = _base.logger.new_logger(self, verbose)
        log.info("fe_config       = %d", self.fe_config)
        log.info("init_guess_max  = %d", self.init_guess_max)
        log.info("init_guess_cmin = %.3e", self.init_guess_cmin)
        log.info("")
        return self

    def _build_cmd(self, inputfile, integralfile):
        # 基类前缀到 hmat_update；本体系额外插入 fe_config / init_guess_*，
        # 最后再附上 vector following 的初始快照参数（如有）
        cmd = self._common_cmd_args(inputfile, integralfile)
        cmd += [
            str(self.fe_config),
            str(self.init_guess_max),
            "1" if self.prune_init_guess else "0",
            "%.10e" % self.init_guess_cmin,
        ]
        cmd += self._snapshot_cmd_args()
        return cmd


def kernel(
    fcidump,
    ncas=None,
    nelecas=None,
    active_orbs=None,
    executable=None,
    workdir=None,
    spin=None,
    cmin=1e-4,
    etol=1e-10,
    mx_spintwo=None,
    mode=1,
    mx_ligand_ext_level=1,
    mx_ligand_spintwo=3,
    nsegment=None,
    nvalelec=2,
    selection=1,
    nroots=1,
    weights=None,
    calc_rdm=True,
    dumprdm=None,
    energy_source="rdm",
    only_ferro_antiferro=True,
    hmat_brute_force_threshold=0,
    hmat_update=True,
    fe_config=0,
    init_guess_max=0,
    init_guess_cmin=None,
    prune_init_guess=None,
    strict_rdm=False,
    perturbation=None,
    omp_num_threads=None,
    print_ci_each_call=True,
    n_top_csf=3,
    vector_following=False,
    istate=0,
    nbuf0=None,
    davidson=None,
    init_cfgspace=None,
    init_local_states=None,
    mc_conv_tol=1e-7,
    mc_max_macro=32,
    run_mcscf=True,
    internal_rotation=True,
    gauge_after_macro=True,
    gauge_partition=None,
    print_summary=False,
    dump_mo=True,
    solver=None,
    verbose=None,
):
    """FeMoco 的 MCSCF/CASCI driver。

    ``spin=None``（默认）时从 FCIDUMP 的 MS2 读取总自旋（FeMoco 是 3）。
    其余参数见 :class:`F2MiCIPT2FeMocoSolver` /
    :func:`pyscf_util.MeanField.f2micipt2.kernel`。

    体系很大：测试时请给 ``init_guess_max``（1000~10000）和较大的 ``cmin``。
    """
    if spin is None:
        _, _, ms2 = read_fcidump_header(fcidump)
        spin = ms2

    if solver is None:
        solver = F2MiCIPT2FeMocoSolver(
            executable=executable,
            workdir=workdir,
            spin=spin,
            nroots=nroots,
            weights=weights,
            cmin=cmin,
            etol=etol,
            mx_spintwo=mx_spintwo,
            mode=mode,
            mx_ligand_ext_level=mx_ligand_ext_level,
            mx_ligand_spintwo=mx_ligand_spintwo,
            nsegment=nsegment,
            nvalelec=nvalelec,
            selection=selection,
            calc_rdm=calc_rdm,
            dumprdm=dumprdm,
            energy_source=energy_source,
            only_ferro_antiferro=only_ferro_antiferro,
            hmat_brute_force_threshold=hmat_brute_force_threshold,
            hmat_update=hmat_update,
            fe_config=fe_config,
            init_guess_max=init_guess_max,
            init_guess_cmin=init_guess_cmin,
            prune_init_guess=prune_init_guess,
            strict_rdm=strict_rdm,
            perturbation=perturbation,
            omp_num_threads=omp_num_threads,
            print_ci_each_call=print_ci_each_call,
            n_top_csf=n_top_csf,
            vector_following=vector_following,
            istate=istate,
            nbuf0=nbuf0,
            davidson=davidson,
            init_cfgspace=init_cfgspace,
            init_local_states=init_local_states,
            verbose=verbose,
        )

    return _base.kernel(
        fcidump,
        ncas=ncas,
        nelecas=nelecas,
        active_orbs=active_orbs,
        executable=executable,
        workdir=workdir,
        spin=spin,
        cmin=cmin,
        etol=etol,
        mx_spintwo=mx_spintwo,
        mode=mode,
        mx_ligand_ext_level=mx_ligand_ext_level,
        mx_ligand_spintwo=mx_ligand_spintwo,
        nsegment=nsegment,
        nvalelec=nvalelec,
        selection=selection,
        weights=weights,
        calc_rdm=calc_rdm,
        dumprdm=dumprdm,
        energy_source=energy_source,
        only_ferro_antiferro=only_ferro_antiferro,
        hmat_brute_force_threshold=hmat_brute_force_threshold,
        hmat_update=hmat_update,
        prune_init_guess=prune_init_guess,
        strict_rdm=strict_rdm,
        perturbation=perturbation,
        omp_num_threads=omp_num_threads,
        print_ci_each_call=print_ci_each_call,
        n_top_csf=n_top_csf,
        mc_conv_tol=mc_conv_tol,
        mc_max_macro=mc_max_macro,
        run_mcscf=run_mcscf,
        internal_rotation=internal_rotation,
        gauge_after_macro=gauge_after_macro,
        gauge_partition=gauge_partition,
        print_summary=print_summary,
        dump_mo=dump_mo,
        solver=solver,
        verbose=verbose,
    )
