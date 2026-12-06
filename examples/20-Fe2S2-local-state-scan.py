"""Fe2S2 的 Fe 价态局域态筛选（LNS）扫描。

按约定协议：固定 cmin（生产 1e-4）、配体 ``mx_ligand_ext_level=4``、
``mx_ligand_spintwo=3``；从 Fe(3+) 高自旋态出发，逐个加入候选价态
（Fe(+)、Fe(0)、Fe(-)、Fe(2+) 的高/低自旋与 2211 类、Fe(4+)、Fe(5+)、
Fe(3+) 的 S=3/2 与 3-open 类），每轮取能量降低最多者，直到降低量 < 1 mEh。

用法::

    # 分层写法（推荐）：L0/L1/L2
    python examples/20-Fe2S2-local-state-scan.py --base 3L0,3L1 --candidates 2L0,2L1,2L2,3L0,3L1,3L2 --cmin 1e-2 --rounds 1

    # 生产参数（cmin=1e-4，较慢）
    python examples/20-Fe2S2-local-state-scan.py

    # 快速试跑
    python examples/20-Fe2S2-local-state-scan.py --cmin 1e-2 --timeout 1800

    # 只做第一轮 pairwise 屏幕
    python examples/20-Fe2S2-local-state-scan.py --cmin 1e-2 --rounds 1

    # 加上 backward 必要性检查
    python examples/20-Fe2S2-local-state-scan.py --cmin 1e-4 --backward

    # 用 ENPT2 修正后的能量做判据（新版本 app 在 selection 之后自动跑 ENPT2）
    python examples/20-Fe2S2-local-state-scan.py --cmin 1e-3 --criterion enpt2

任何额外参数都会透传给 ``pyscf_util.misc.f2m_local_state_scan``。
"""

import os
import sys

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

from pyscf_util.misc.f2m_local_state_scan import main

if __name__ == "__main__":
    sys.exit(main(["--system", "fe2s2"] + sys.argv[1:]))
