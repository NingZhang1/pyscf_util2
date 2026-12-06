"""Fe2S2 单点（支持多个 cmin，一次 app 运行，读出所有信息）。

运行示例::

    python examples/24-Fe2S2-triplet-single-point.py \
        --spin 2 --nroots 5 --perturbation 3 \
        --cmin 1e-2,5e-3,2e-3,1e-3 \
        --fe1 "3L0,3L1" --fe2 "3L0,3L1,3L2" \
        --workdir /tmp/fe2s2_triplet --threads 2

对每个 cmin、每个态打印::

    cmin  state  ncsf  ncsf_q  evar  ept  etot

其中 ``ncsf`` = P 空间 CSF 数，``ncsf_q`` = ENPT2 的 Q 空间 CSF 数，
``evar`` = 变分 CI 能量，``ept`` = ENPT2 修正，``etot = evar + ept``；
并给出每个态的线性外推 ``E0``。

Fe 构型用环境变量传给 app（``FE_VALENCES`` / ``FE_VALENCES_FE1`` ...），
脚本里用 ``--fe1/--fe2/--fe3/--fe4`` 或 ``--fe-env FE5=...``。

这个脚本是 ``pyscf_util.misc.f2m_cmin_scan`` 的薄包装；多次 cmin 在
**一次** app 运行里完成（app 对每个 cmin 都做 selection + re-diag + ENPT2）。
"""

import os
import sys

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

from pyscf_util.misc import f2m_cmin_scan


def main() -> int:
    return f2m_cmin_scan.main(sys.argv[1:])


if __name__ == "__main__":
    raise SystemExit(main())
