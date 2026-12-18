# coding=UTF-8
"""用 ``F2M_iCIPT2_Fe4S4`` 作为 CI solver 的 MCSCF driver。

``F2M_iCIPT2_Fe4S4`` 是 ``F2M_iCIPT2_Fe2S2`` 的 [4Fe-4S] 版本
(``src/app/F2M_iCIPT2_Fe4S4.cpp``)：36 个轨道、54 个电子，轨道顺序为

    0, 1                     S  (peripheral)
    2 .. 6                   Fe 1
    7 .. 11                  Fe 2
    12 .. 23                 S  (4 x 3p, bridging)
    24 .. 28                 Fe 3
    29 .. 33                 Fe 4
    34, 35                   S  (peripheral)

局域态模型支持三种累加模式：

============  ==========================================================
mode 1        spin excitation only: Fe(3+) (d^5) / Fe(2+) (d^6)
mode 2        + MMCT: 额外 Fe(+) (d^7) / Fe(4+) (d^4, high spin)
mode 3        + LMCT: 配体 S 3p 的局域激发，激发等级和自旋上限由
              ``mx_ligand_ext_level`` / ``mx_ligand_spintwo`` 控制
============  ==========================================================

程序接口（当前版本）::

    F2M_iCIPT2_Fe4S4.exe <input> <FCIDUMP> <mx_spintwo> <mode> \\
                         <mx_ligand_ext_level> <mx_ligand_spintwo> \\
                         <calculate_dm> <only_ferro_antiferro> \\
                         <hmat_brute_force_threshold> <hmat_update> \\
                         <prune_init_guess>

RDM 输出由输入文件的 ``dumprdm`` 控制（0/1/2/7），收敛后的文件为
``fe4s4_dm1.csv`` / ``fe4s4_dm2.csv``。

本模块只是 :mod:`pyscf_util.MeanField.f2micipt2` 的一个子类：模型相关的
常量 (轨道数、RDM 文件名、默认 ``nsegment`` / ``mx_spintwo``、可执行文件
环境变量) 通过类属性覆盖。用法见
``examples/15-F2M-iCIPT2-Fe4S4-MCSCF.py``。
"""

from pyscf_util.MeanField import f2micipt2 as _fe2s2
from pyscf_util.MeanField.f2micipt2 import (  # noqa: F401  (re-export)
    _write_fcidump,
    extract_important_csf,
    parse_ci_energies,
    parse_important_csfs,
    parse_local_states,
    parse_task_energies,
    rdm_energy,
    read_rdm1_csv,
    read_rdm2_csv,
)

# F2M_iCIPT2_Fe4S4 写出的 RDM 文件名是写死的
F2M_DM1_NAME = "fe4s4_dm1.csv"
F2M_DM2_NAME = "fe4s4_dm2.csv"

# F2M_iCIPT2_Fe4S4 内部写死的模型：36 个轨道
F2M_NORB = 36

# 三种局域态模式
MODES = {
    1: "spin excitation only (Fe2+/Fe3+)",
    2: "MMCT (Fe+/Fe4+ included)",
    3: "LMCT (ligand excitations included)",
}


class F2MiCIPT2Fe4S4Solver(_fe2s2.F2MiCIPT2Solver):
    """把 ``F2M_iCIPT2_Fe4S4`` 包装成 PySCF 的 FCI solver。

    参数与基类 :class:`~pyscf_util.MeanField.f2micipt2.F2MiCIPT2Solver`
    相同，模型相关的默认值由下面的类属性给出。
    """

    model_name = "Fe4S4"
    model_tag = "Fe4S4"
    norb_model = F2M_NORB
    dm1_name = F2M_DM1_NAME
    dm2_name = F2M_DM2_NAME
    default_nsegment = "0 0 18 18 0 0"
    #: 新版本 Fe4S4 app 在 perturbation=3（ext_ENPT2）时才会在 selection 后跑 ENPT2；
    #: 默认关闭（ENPT2 的 Q 空间很大，MCSCF 每次 CI 调用都会跑）；需要时传
    #: ``kernel(..., perturbation=3)`` 或在输入文件里写 ``perturbation=3``。
    default_perturbation = 0
    default_mx_spintwo = 20
    exe_env = "F2M_ICIPT2_FE4S4"
    exe_name = "F2M_iCIPT2_Fe4S4.exe"

    #: 局域块 ``(name, orbital indices)``，顺序与 F2M_iCIPT2_Fe4S4 一致
    model_blocks = (
        ("S_peri_1", [0]),
        ("S_peri_2", [1]),
        ("Fe_1", [2, 3, 4, 5, 6]),
        ("Fe_2", [7, 8, 9, 10, 11]),
        ("S_3", [12, 13, 14]),
        ("S_4", [15, 16, 17]),
        ("S_5", [18, 19, 20]),
        ("S_6", [21, 22, 23]),
        ("Fe_3", [24, 25, 26, 27, 28]),
        ("Fe_4", [29, 30, 31, 32, 33]),
        ("S_peri_3", [34]),
        ("S_peri_4", [35]),
    )
    #: 双占（占据）块与活性块在 ``model_blocks`` 中的编号
    occupied_block_ids = (0, 1, 4, 5, 6, 7, 10, 11)
    active_block_ids = (2, 3, 8, 9)


def kernel(
    fcidump,
    ncas=None,
    nelecas=None,
    active_orbs=None,
    executable=None,
    workdir=None,
    spin=0,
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
    only_ferro_antiferro=False,
    hmat_brute_force_threshold=0,
    hmat_update=True,
    prune_init_guess=True,
    strict_rdm=True,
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
    """MCSCF driver: Fe4S4 FCIDUMP -> PySCF CASSCF，CI solver 用 F2M_iCIPT2_Fe4S4。

    参数含义与 :func:`pyscf_util.MeanField.f2micipt2.kernel` 相同，另外：

    mode : int
        1: 只有自旋激发 (Fe2+/Fe3+)；
        2: 允许 MMCT (Fe+/Fe4+)；
        3: 允许 LMCT (配体激发，自旋上限由 ``mx_ligand_spintwo`` 控制)。
    mx_ligand_ext_level, mx_ligand_spintwo :
        mode 3 下配体局域激发的等级和最大局域自旋。
    selection : int
        0 = 不做 selection；1 = 做 selection（由 cmin 控制）。
    only_ferro_antiferro : bool
        只保留铁磁/反铁磁耦合（对 4Fe-4S 很有用）。

    Returns
    -------
    mc : pyscf.mcscf.CASSCF
    """
    if solver is None:
        solver = F2MiCIPT2Fe4S4Solver(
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
            prune_init_guess=prune_init_guess,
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

    return _fe2s2.kernel(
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
        omp_num_threads=omp_num_threads,
        print_ci_each_call=print_ci_each_call,
        n_top_csf=n_top_csf,
        vector_following=vector_following,
        istate=istate,
        nbuf0=nbuf0,
        davidson=davidson,
        init_cfgspace=init_cfgspace,
        init_local_states=init_local_states,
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


if __name__ == "__main__":
    import os
    import sys

    if len(sys.argv) > 1:
        fcidump = sys.argv[1]
    else:
        _repo = os.path.abspath(
            os.path.join(os.path.dirname(__file__), "..", "..", "..")
        )
        fcidump = os.path.join(
            _repo,
            "Active-space-model-for-Iron-Sulfur-Clusters",
            "Fe2S2_and_Fe4S4",
            "Fe4S4",
            "fe4s4",
        )
        if not os.path.isfile(fcidump):
            raise SystemExit(
                "FCIDUMP not found: %s\n\nUsage: python f2micipt2_fe4s4.py <FCIDUMP>"
                % fcidump
            )

    mc = kernel(fcidump, cmin=1e-1, etol=1e-4, mode=1, verbose=4, print_summary=True)
    print("E = ", mc.e_tot)
