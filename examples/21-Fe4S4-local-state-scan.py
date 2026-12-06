"""Fe4S4 的 Fe 价态局域态筛选（LNS）扫描。

协议与 Fe2S2 相同：固定 cmin（生产 1e-4）、配体 ext=4 / spin=3，
从 Fe(3+) 高自旋出发贪心加入候选价态，直到能量降低 < 1 mEh。

Fe4S4 有 36 轨道 / 54 电子，单点比 Fe2S2 贵得多；建议先
``--cmin 1e-2`` + ``--timeout`` 快速试跑，再上生产参数。

用法::

    # 分层写法（推荐）：L0/L1/L2
    python examples/21-Fe4S4-local-state-scan.py --base 3L0,3L1 --candidates 2L0,2L1,2L2,3L0,3L1,3L2 --cmin 1e-2 --rounds 1

    python examples/21-Fe4S4-local-state-scan.py --cmin 1e-2 --timeout 3600
    python examples/21-Fe4S4-local-state-scan.py --cmin 1e-4 --backward

    # 新版本 app 在 selection 之后自动跑 ENPT2；可用 ENPT2 修正能量做判据
    python examples/21-Fe4S4-local-state-scan.py --cmin 1e-3 --criterion enpt2

任何额外参数都会透传给 ``pyscf_util.misc.f2m_local_state_scan``。
"""

import os
import sys

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

from pyscf_util.misc.f2m_local_state_scan import main

if __name__ == "__main__":
    sys.exit(main(["--system", "fe4s4"] + sys.argv[1:]))
