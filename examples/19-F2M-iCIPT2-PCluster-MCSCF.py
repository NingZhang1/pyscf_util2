"""用 F2M_iCIPT2_PCluster 作为 CI solver 计算 P-cluster 的 MCSCF/CASCI 能量。

FCIDUMP 来自 ``Active-space-model-for-PClusters``（**必须用 reordered 的
文件**，先 ``unzip *_reordered.zip``）。三个体系：

    P^N  : 73 轨道 / 114 电子, MS2 = 0
    P^1+ : 75 轨道 / 117 电子, MS2 = 1
    P^OX : 77 轨道 / 120 电子, MS2 = 0

体系（P^N / P^1+ / P^OX）由 FCIDUMP 的 NORB 自动识别。

体系非常大。**测试时**务必把 ``INIT_GUESS_MAX`` 设成 1000~10000、
``CMIN`` 取大（例如 1e-2）。生产计算时：

* ``mode 1``（main）：``INIT_GUESS_CMIN = 0``（不截断初猜），
  ``prune_init_guess = False``；
* ``mode 2/3``（MMCT/LMCT）：``INIT_GUESS_CMIN = cmin/10``。

运行前：
    unzip Active-space-model-for-PClusters/FCIDUMP_pN_reordered.zip -d <dir>
    export F2M_ICIPT2_PCLUSTER=/path/to/iCIPT2_Loong/bin/F2M_iCIPT2_PCluster.exe

用法:
    python 19-F2M-iCIPT2-PCluster-MCSCF.py
"""

import os
import time

import numpy

from pyscf_util.MeanField import f2micipt2_pcluster

_here = os.path.dirname(os.path.abspath(__file__))
_REPO = os.path.abspath(os.path.join(_here, "..", ".."))

#: 体系: "P^N" / "P^1+" / "P^OX"
SYSTEM = "P^N"

_SYSTEM_FILE = {
    "P^N": "FCIDUMP_pN_reordered",
    "P^1+": "FCIDUMP_p+_reordered",
    "P^OX": "FCIDUMP_pOX_reordered",
}

FCIDUMP = os.environ.get(
    "PCLUSTER_FCIDUMP",
    os.path.join(_REPO, "Active-space-model-for-PClusters", _SYSTEM_FILE[SYSTEM]),
)

EXECUTABLE = os.environ.get("F2M_ICIPT2_PCLUSTER")
WORKDIR = os.path.join(os.getcwd(), "f2m_icipt2_pcluster")

#: 局域态模式 (1/2/3)
MODE = 1

#: selection threshold；测试用大一些，生产用 1e-4 .. 1e-3
CMIN = "2e-1"
ETOL = "1e-3"

#: Fe(3+) 的放置方式：-1 = 全部放进初猜（程序默认）
FE3_CONFIG = -1

#: 只保留铁磁/反铁磁耦合（否则 8 个 Fe 的自旋空间太大）
ONLY_FERRO_ANTIFERRO = True

#: 测试用：把初猜截断到前这么多个 CSF；0 = 不截断（生产）
INIT_GUESS_MAX = 500

#: 按 |c| > INIT_GUESS_CMIN 再截断；None = 默认（mode 1 -> 0, mode 2/3 -> cmin/10）
INIT_GUESS_CMIN = 1e-2

MX_SPINTWO = 20

RUN_MCSCF = False


def main():
    if not os.path.isfile(FCIDUMP):
        raise SystemExit(
            "FCIDUMP not found: %s\n"
            "Unzip Active-space-model-for-PClusters/%s.zip first, or set "
            "PCLUSTER_FCIDUMP." % (FCIDUMP, _SYSTEM_FILE[SYSTEM])
        )

    t0 = time.time()
    mc = f2micipt2_pcluster.kernel(
        FCIDUMP,
        executable=EXECUTABLE,
        workdir=WORKDIR,
        spin=None,  # 从 FCIDUMP 的 MS2 读取
        cmin=CMIN,
        etol=ETOL,
        mx_spintwo=MX_SPINTWO,
        mode=MODE,
        fe3_config=FE3_CONFIG,
        only_ferro_antiferro=ONLY_FERRO_ANTIFERRO,
        init_guess_max=INIT_GUESS_MAX,
        init_guess_cmin=INIT_GUESS_CMIN,
        mc_conv_tol=1e-6,
        mc_max_macro=8,
        run_mcscf=RUN_MCSCF,
        print_summary=True,
        verbose=4,
    )

    print("")
    print("=" * 70)
    print("system                   = %s" % SYSTEM)
    print("mode                     = %d" % MODE)
    print("F2M_iCIPT2_PCluster energy = %.10f" % mc.e_tot)
    print("ncas / nelecas           = %d / %s" % (mc.ncas, mc.nelecas))
    print("wall time                = %.1f s" % (time.time() - t0))
    print("=" * 70)

    dm1 = mc.fcisolver.make_rdm1()
    occ = numpy.linalg.eigvalsh(dm1)[::-1]
    print("natural occupations:")
    print(numpy.array2string(occ, precision=4, suppress_small=True))
    return mc


if __name__ == "__main__":
    main()
