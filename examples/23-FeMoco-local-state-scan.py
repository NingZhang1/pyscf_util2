"""FeMoco 的 Fe 价态局域态筛选（LNS）扫描。

FeMoco 是 76 轨道 / 113 电子，**非常大**。务必先用大 cmin + 截断初猜快速试跑::

    python examples/23-FeMoco-local-state-scan.py --cmin 1e-2 --init-guess-max 500 --timeout 3600

生产参数（cmin=1e-4、不截断初猜）单点可能需要数小时，请按机器情况加
``--threads``、``--timeout``，并用 ``--jobs 1``（内存占用高，别并行太多）。

分层写法（推荐）：``--base 3L0,3L1 --candidates 2L0,2L1,2L2,3L0,3L1,3L2``。

FeMoco 的 ``fe_config`` 默认为 0（一种 Fe(2+) 放置方式）；可用
``--fcidump`` 指定解压后的 reordered FCIDUMP。
"""

import os
import sys

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

from pyscf_util.misc.f2m_local_state_scan import main

if __name__ == "__main__":
    sys.exit(main(["--system", "femoco"] + sys.argv[1:]))
