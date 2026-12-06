"""P-cluster 的 Fe 价态局域态筛选（LNS）扫描。

支持 P^N（73/114）、P^1+（75/117）、P^OX（77/120），默认 P^N::

    python examples/22-PCluster-local-state-scan.py --cmin 1e-2 --init-guess-max 1000
    python examples/22-PCluster-local-state-scan.py --system p1+ --cmin 1e-4
    python examples/22-PCluster-local-state-scan.py --system pox --cmin 1e-4

分层写法（推荐）：``--base 3L0,3L1 --candidates 2L0,2L1,2L2,3L0,3L1,3L2``。

注意：FCIDUMP 必须先解压（``FCIDUMP_pN_reordered.zip`` 等），默认路径见
``pyscf_util.misc.f2m_local_state_scan.SYSTEMS``；也可以用 ``--fcidump`` 指定。
P-cluster 有 8 个 Fe、~500 个局部态，单点较贵，建议先 ``--init-guess-max``。
"""

import os
import sys

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

from pyscf_util.misc.f2m_local_state_scan import main

if __name__ == "__main__":
    args = sys.argv[1:]
    if not any(a == "--system" or a.startswith("--system=") for a in args):
        args = ["--system", "pn"] + args
    sys.exit(main(args))
