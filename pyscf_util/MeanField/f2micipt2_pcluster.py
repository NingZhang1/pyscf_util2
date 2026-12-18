# coding=UTF-8
"""用 ``F2M_iCIPT2_PCluster`` 作为 CI solver 的 P-cluster driver。

模型来自 ``Active-space-model-for-PClusters``（**必须使用 reordered 的
FCIDUMP**）。支持三个体系，程序按 FCIDUMP 的 NORB/NELEC 自动识别：

=========  =========  ==========  =============================================
体系        NORB/NELEC  MS2        说明
=========  =========  ==========  =============================================
``P^N``     73 / 114    0           8 x Fe(2+)
``P^1+``    75 / 117    1           7 x Fe(2+) + 1 x Fe(3+)  (Fe1 = Fe3+)
``P^OX``    77 / 120    0           6 x Fe(2+) + 2 x Fe(3+)  (Fe1, Fe2 = Fe3+)
=========  =========  ==========  =============================================

轨道顺序是 atom-contiguous 的，S 组（2 或 3 个轨道）和 8 个 Fe 3d 组（5 个）
交替排列；具体见 :data:`SYSTEMS`。

局域态模式（与 Fe2S2/Fe4S4/FeMoco 一致）：

    mode 1 : 只有自旋激发（Fe2+/Fe3+）
    mode 2 : + MMCT（Fe+/Fe4+）
    mode 3 : + LMCT（配体激发）

程序接口（当前版本）::

    F2M_iCIPT2_PCluster.exe <input> <FCIDUMP> <mx_spintwo> <mode> \\
        <mx_ligand_ext_level> <mx_ligand_spintwo> <calculate_dm> \\
        <only_ferro_antiferro> <hmat_brute_force_threshold> <hmat_update> \\
        <fe3_config> <init_guess_max> <prune> <init_guess_cmin>

* ``fe3_config``     : Fe(3+) 的放置方式（-1 = 全部放进初猜，默认）；
* ``init_guess_max`` : 仅用于测试：把初猜截断到前这么多个 CSF（0 = 不截断）；
* ``prune``          : selection 时是否允许剪掉初猜 CSF（1 = 允许）；
* ``init_guess_cmin``: 按 |c| > init_guess_cmin 截断初猜（0 = 不截断）。

本 driver 的默认值：

* ``spin``                : 从 FCIDUMP 的 MS2 读取；
* ``mx_spintwo``          : 20；
* ``only_ferro_antiferro``: True（否则 8 个 Fe 的自旋空间太大）；
* ``init_guess_cmin``     : mode 1 为 0（不截断），mode 2/3 为 ``cmin/10``；
* ``prune_init_guess``    : mode 1 为 False，其余为 True。

体系很大。快速测试时请把 ``init_guess_max`` 设为 1000~10000，并把 ``cmin``
取大（例如 1e-2），否则第一步就会爆炸。
注意：程序在 selection 之后会对最终的 P 空间再做一次对角化，以保证
打印的最终能量、CI 向量和 RDM 互相自洽（早期版本在 FeMoco/PCluster
上缺少这一步，RDM 能量会比打印的最终能量低约 0.1 Ha，1-/2-RDM 收缩
检查也会失败）。``strict_rdm`` 默认 False 只是为了兼容旧二进制；用当前
版本时 1-/2-RDM 收缩检查可以通过。
"""

import re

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

# F2M_iCIPT2_PCluster 写出的 RDM 文件名是写死的
F2M_DM1_NAME = "pcluster_dm1.csv"
F2M_DM2_NAME = "pcluster_dm2.csv"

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


def _build_blocks(spec):
    blocks = []
    kinds = []
    iorb = 0
    for name, n_orb, kind in spec:
        blocks.append((name, list(range(iorb, iorb + n_orb))))
        kinds.append(kind)
        iorb += n_orb
    return tuple(blocks), tuple(kinds)


#: 每个体系的局域块：(name, n_orb, kind)，kind = "S" 或 "Fe"
_PN_SPEC = (
    ("S1", 2, "S"),
    ("S2", 2, "S"),
    ("Fe1", 5, "Fe"),
    ("S3", 3, "S"),
    ("S4", 3, "S"),
    ("Fe2", 5, "Fe"),
    ("S5", 3, "S"),
    ("Fe3", 5, "Fe"),
    ("Fe4", 5, "Fe"),
    ("S6", 3, "S"),
    ("S7", 2, "S"),
    ("S8", 2, "S"),
    ("Fe5", 5, "Fe"),
    ("Fe6", 5, "Fe"),
    ("S9", 3, "S"),
    ("S10", 3, "S"),
    ("S11", 3, "S"),
    ("Fe7", 5, "Fe"),
    ("Fe8", 5, "Fe"),
    ("S12", 2, "S"),
    ("S13", 2, "S"),
)
_P1PLUS_SPEC = (
    ("S1", 2, "S"),
    ("S2", 2, "S"),
    ("Fe1", 5, "Fe"),
    ("S3", 3, "S"),
    ("S4", 3, "S"),
    ("S5", 3, "S"),
    ("Fe2", 5, "Fe"),
    ("Fe3", 5, "Fe"),
    ("Fe4", 5, "Fe"),
    ("S6", 3, "S"),
    ("S7", 2, "S"),
    ("S8", 2, "S"),
    ("Fe5", 5, "Fe"),
    ("Fe6", 5, "Fe"),
    ("S9", 3, "S"),
    ("S10", 3, "S"),
    ("S11", 3, "S"),
    ("Fe7", 5, "Fe"),
    ("Fe8", 5, "Fe"),
    ("S12", 2, "S"),
    ("S13", 2, "S"),
    ("S14", 2, "S"),
)
_POX_SPEC = (
    ("S1", 2, "S"),
    ("S2", 2, "S"),
    ("Fe1", 5, "Fe"),
    ("S3", 3, "S"),
    ("S4", 3, "S"),
    ("S5", 3, "S"),
    ("Fe2", 5, "Fe"),
    ("Fe3", 5, "Fe"),
    ("Fe4", 5, "Fe"),
    ("S6", 3, "S"),
    ("S7", 2, "S"),
    ("S8", 2, "S"),
    ("S9", 2, "S"),
    ("Fe5", 5, "Fe"),
    ("Fe6", 5, "Fe"),
    ("S10", 3, "S"),
    ("S11", 3, "S"),
    ("S12", 3, "S"),
    ("Fe7", 5, "Fe"),
    ("Fe8", 5, "Fe"),
    ("S13", 2, "S"),
    ("S14", 2, "S"),
    ("S15", 2, "S"),
)


def _make_system(name, norb, nelec, ms2, nsegment, spec):
    blocks, kinds = _build_blocks(spec)
    assert sum(len(b[1]) for b in blocks) == norb
    return dict(
        name=name,
        norb=norb,
        nelec=nelec,
        ms2=ms2,
        nsegment=nsegment,
        blocks=blocks,
        kinds=kinds,
        occupied_block_ids=tuple(i for i, k in enumerate(kinds) if k == "S"),
        active_block_ids=tuple(i for i, k in enumerate(kinds) if k == "Fe"),
    )


SYSTEMS = {
    "P^N": _make_system("P^N", 73, 114, 0, "0 0 36 37 0 0", _PN_SPEC),
    "P^1+": _make_system("P^1+", 75, 117, 1, "0 0 37 38 0 0", _P1PLUS_SPEC),
    "P^OX": _make_system("P^OX", 77, 120, 0, "0 0 38 39 0 0", _POX_SPEC),
}

#: 按 NORB 索引
SYSTEMS_BY_NORB = {s["norb"]: s for s in SYSTEMS.values()}


def system_from_norb(norb):
    if norb not in SYSTEMS_BY_NORB:
        raise ValueError(
            "Unsupported P-cluster NORB = %d (supported: %s)"
            % (norb, sorted(SYSTEMS_BY_NORB))
        )
    return SYSTEMS_BY_NORB[norb]


class F2MiCIPT2PClusterSolver(_base.F2MiCIPT2Solver):
    """把 ``F2M_iCIPT2_PCluster`` 包装成 PySCF 的 FCI solver。

    参数与 :class:`~pyscf_util.MeanField.f2micipt2.F2MiCIPT2Solver` 相同，
    另外需要 ``norb``（73/75/77，用于选择 P^N / P^1+ / P^OX 的模型），
    并支持 ``fe3_config`` / ``init_guess_max`` / ``init_guess_cmin``。
    """

    model_name = "PCluster"
    model_tag = "PCluster"
    exe_env = "F2M_ICIPT2_PCLUSTER"
    exe_name = "F2M_iCIPT2_PCluster.exe"

    def __init__(
        self,
        executable=None,
        workdir=None,
        spin=None,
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
        fe3_config=-1,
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
        norb=None,
        system=None,
        verbose=None,
    ):
        if mode not in (1, 2, 3):
            raise ValueError("mode must be 1, 2 or 3 (got %r)" % (mode,))
        if system is None:
            if norb is None:
                raise ValueError("PCluster solver needs `norb` (73/75/77) or `system`")
            system = system_from_norb(int(norb))
        cfg = SYSTEMS[system] if isinstance(system, str) else system

        # 逐实例覆盖模型常量
        self.norb_model = cfg["norb"]
        self.nelec_model = cfg["nelec"]
        self.default_nsegment = cfg["nsegment"]
        self.default_mx_spintwo = 20
        self.model_blocks = cfg["blocks"]
        self.occupied_block_ids = cfg["occupied_block_ids"]
        self.active_block_ids = cfg["active_block_ids"]
        if spin is None:
            spin = cfg["ms2"]

        if prune_init_guess is None:
            prune_init_guess = mode != 1
        if init_guess_cmin is None:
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

        self.system_name = cfg["name"]
        self.fe3_config = int(fe3_config)
        self.init_guess_max = int(init_guess_max)
        self.init_guess_cmin = float(init_guess_cmin)

    def dump_flags(self, verbose=None):
        super().dump_flags(verbose)
        log = _base.logger.new_logger(self, verbose)
        log.info("P-cluster system = %s", self.system_name)
        log.info("fe3_config       = %d", self.fe3_config)
        log.info("init_guess_max   = %d", self.init_guess_max)
        log.info("init_guess_cmin  = %.3e", self.init_guess_cmin)
        log.info("")
        return self

    def _build_cmd(self, inputfile, integralfile):
        # 基类前缀到 hmat_update；本体系额外插入 fe3_config / init_guess_*，
        # 最后再附上 vector following 的初始快照参数（如有）
        cmd = self._common_cmd_args(inputfile, integralfile)
        cmd += [
            str(self.fe3_config),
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
    fe3_config=-1,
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
    """P-cluster 的 MCSCF/CASCI driver。

    体系（P^N / P^1+ / P^OX）按 FCIDUMP 的 NORB 自动识别；``spin=None`` 时
    从 MS2 读取。其余参数见 :class:`F2MiCIPT2PClusterSolver` /
    :func:`pyscf_util.MeanField.f2micipt2.kernel`。

    体系很大：测试时请给 ``init_guess_max``（1000~10000）和较大的 ``cmin``。
    """
    norb, nelec, ms2 = read_fcidump_header(fcidump)
    if spin is None:
        spin = ms2

    if solver is None:
        solver = F2MiCIPT2PClusterSolver(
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
            fe3_config=fe3_config,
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
            norb=norb,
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
