"""用 F2M_iCIPT2_FeMoco 作为 CI solver 计算 [FeMo-cofactor] 的 MCSCF/CASCI 能量。

FCIDUMP 来自 ``Active-space-model-for-FeMoco``（**必须用 reordered 的文件**，
先 ``unzip FCIDUMP_reordered.zip``）：

    76 轨道 / 113 电子，MS2 = 3 (quartet)，CAS(113e, 76o)

局域态模式（累积）：

    mode 1 : 只有自旋激发（Fe2+/Fe3+，Mo3+ 低自旋）
    mode 2 : + MMCT（Fe+/Fe4+，Mo2+/Mo4+，Mo3+ 高自旋）
    mode 3 : + LMCT（配体激发）

体系非常大（初猜 CSF 数可达数百万到上千万）。**测试时**务必把
``INIT_GUESS_MAX`` 设成 1000~10000、``CMIN`` 取大（例如 1e-2），否则第一步
就会爆炸。生产计算时：

* ``mode 1``（main）：``INIT_GUESS_CMIN = 0``（不截断初猜，保证轨道安全），
  ``prune_init_guess = False``；
* ``mode 2/3``（MMCT/LMCT）：``INIT_GUESS_CMIN = cmin/10``，允许剪初猜。

运行前：
    unzip Active-space-model-for-FeMoco/FCIDUMP_reordered.zip -d <dir>
    export F2M_ICIPT2_FEMOCO=/path/to/iCIPT2_Loong/bin/F2M_iCIPT2_FeMoco.exe

用法:
    python 18-F2M-iCIPT2-FeMoco-MCSCF.py
"""

import os
import time

import numpy

from pyscf_util.MeanField import f2micipt2_femoco

_here = os.path.dirname(os.path.abspath(__file__))
_DEFAULT_FCIDUMP = os.path.abspath(
    os.path.join(
        _here,
        "..",
        "..",
        "Active-space-model-for-FeMoco",
        "FCIDUMP_reordered",
    )
)
FCIDUMP = os.environ.get("FEMOCO_FCIDUMP", _DEFAULT_FCIDUMP)

EXECUTABLE = os.environ.get("F2M_ICIPT2_FEMOCO")
WORKDIR = os.path.join(os.getcwd(), "f2m_icipt2_femoco")

# ------------------------------------------------------------------
# 计算设置
# ------------------------------------------------------------------

#: 局域态模式 (1/2/3)
MODE = 1

#: selection threshold；测试用大一些，生产用 1e-4 .. 1e-3
CMIN = "2e-1"
ETOL = "1e-3"

#: Fe(2+) 的放置方式：0..34；-1 = 全部 35 种都放进初猜（很大）
FE_CONFIG = 0

#: 只保留铁磁/反铁磁耦合（否则 7 个 Fe 的自旋空间太大）
ONLY_FERRO_ANTIFERRO = True

#: 测试用：把初猜截断到前这么多个 CSF；0 = 不截断（生产）
INIT_GUESS_MAX = 500

#: 按 |c| > INIT_GUESS_CMIN 再截断一次；None = 默认
#: （mode 1 -> 0，mode 2/3 -> cmin/10）
INIT_GUESS_CMIN = 1e-2

#: 最大中间自旋
MX_SPINTWO = 20

#: 是否做 MCSCF（False = 只做一次 CASCI，适合快速验证）
RUN_MCSCF = False


def main():
    if not os.path.isfile(FCIDUMP):
        raise SystemExit(
            "FCIDUMP not found: %s\n"
            "Unzip Active-space-model-for-FeMoco/FCIDUMP_reordered.zip first, "
            "or set FEMOCO_FCIDUMP." % FCIDUMP
        )

    t0 = time.time()
    mc = f2micipt2_femoco.kernel(
        FCIDUMP,
        executable=EXECUTABLE,
        workdir=WORKDIR,
        spin=None,  # 从 FCIDUMP 的 MS2 读取 (FeMoco: 3)
        cmin=CMIN,
        etol=ETOL,
        mx_spintwo=MX_SPINTWO,
        mode=MODE,
        fe_config=FE_CONFIG,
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
    print("mode                     = %d" % MODE)
    print("F2M_iCIPT2_FeMoco energy = %.10f" % mc.e_tot)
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
