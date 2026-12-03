# coding=UTF-8
"""Fe 价态局域态筛选（local-state screening, LNS）扫描。

协议（与用户约定）
------------------
* 固定 ``cmin``（生产建议 ``1e-4``）、配体 ``mx_ligand_ext_level = 4``、
  ``mx_ligand_spintwo = 3``，保证配体在每一轮都能充分激发；
* 从基础集出发（默认：Fe2S2 为 ``3`` = Fe(3+) 高自旋；Fe4S4/PCluster/FeMoco
  为参考占据对应的 Fe(2+)/Fe(3+) 组合，见 :data:`_SYSTEMS`，可用 ``--base`` 覆盖）；
* 第一轮逐个测试 ``基础集 + 候选价态``（例如 {Fe3+, Fe1+}、{Fe3+, Fe}、
  {Fe3+, Fe2+}、{Fe3+, Fe4+}、{Fe3+, Fe-1} ...），取能量降低最多者加入；
* 之后每轮对剩余候选重复，直到所有候选带来的能量降低都小于阈值
  （默认 ``1e-3 Ha`` = 1 mEh）；
* 可选 ``--backward``：对最终集合逐个移除非基础成员，若移除后能量升高
  仍小于阈值，则认为该价态不必要并删掉。

价态 token（对应 app 的 ``FE_VALENCES`` 环境变量）::

    -1   Fe(-)  d9 高自旋 (S=1/2)
    0    Fe(0)  d8 高自旋 (S=1)
    1    Fe(+)  d7 高自旋
    2    Fe(2+) d6 高自旋 (2 1 1 1 1, S=2)
    2ls  Fe(2+) d6 同一占据耦合到 S=0
    2s1  Fe(2+) d6 同一占据耦合到 S=1
    2211 Fe(2+) d6 "2 2 1 1 0" 类 (S=1)
    2x   把 Fe(2+) 所有非高自旋 d6 态合并成一个集合 (2ls + 2s1 + 2211)
    3    Fe(3+) d5 高自旋 (S=5/2)
    3s   Fe(3+) d5 "1 1 1 1 1" 耦合到 S=3/2
    3o   Fe(3+) d5 "2 1 1 1 0" 类 (S=3/2)
    3x   把 Fe(3+) 所有非高自旋 d5 态合并成一个集合 (3s + 3o)
    4    Fe(4+) d4 高自旋
    5    Fe(5+) d3 高自旋

用法
----
::

    # Fe2S2，生产参数（cmin=1e-4，可能较慢）
    python -m pyscf_util.misc.f2m_local_state_scan --system fe2s2 --cmin 1e-4

    # 快速试跑：大 cmin + 截断初猜
    python -m pyscf_util.misc.f2m_local_state_scan --system fe2s2 \
        --cmin 1e-2 --init-guess-max 1000 --timeout 1800

    # 只测第一轮的 pairwise 屏幕
    python -m pyscf_util.misc.f2m_local_state_scan --system fe2s2 --cmin 1e-2 --rounds 1

    # 每价态阶梯：每轮每个价态只出一个候选（L0 入选后下次出 L1，再入选出 L2）
    python -m pyscf_util.misc.f2m_local_state_scan --system fe2s2 --layers 0,1,2

    # P-cluster 三个体系
    python -m pyscf_util.misc.f2m_local_state_scan --system pn --cmin 1e-4
    python -m pyscf_util.misc.f2m_local_state_scan --system p1+ --cmin 1e-4
    python -m pyscf_util.misc.f2m_local_state_scan --system pox --cmin 1e-4

    # FeMoco（体系很大，务必先 --init-guess-max 做快速测试）
    python -m pyscf_util.misc.f2m_local_state_scan --system femoco \
        --cmin 1e-2 --init-guess-max 500 --timeout 3600

运行目录里会写出 ``scan_results.json``、``scan_table.csv``，每个点的
输入/日志在 ``<workdir>/<label>/``。
"""

import argparse
import concurrent.futures
import json
import os
import re
import subprocess
import sys
import time
from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Tuple

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))

#: 价态 token -> 人类可读标签
VALENCE_LABELS = {
    "-1": "Fe(-) d9",
    "0": "Fe(0) d8",
    "1": "Fe(+) d7",
    "2": "Fe(2+) d6 HS",
    "2ls": "Fe(2+) d6 LS",
    "2s1": "Fe(2+) d6 S=1",
    "2211": "Fe(2+) d6 2211",
    "2x": "Fe(2+) d6 dyn (2ls+2s1+2211)",
    "1x": "Fe(+) d7 dyn (all except HS)",
    "0x": "Fe(0) d8 dyn (all except HS)",
    "3": "Fe(3+) d5 HS",
    "3s": "Fe(3+) d5 S=3/2",
    "3o": "Fe(3+) d5 3-open",
    "3x": "Fe(3+) d5 dyn (3s+3o)",
    "4": "Fe(4+) d4 HS",
    "5": "Fe(5+) d3 HS",
}

#: 默认候选池（除基础 3 以外的所有价态）
#: 默认候选池：每个价态的高自旋态单独一个 token；非高自旋的“动态关联”态
#: 合并成 2x / 3x（用户建议：3s 与 3o 合并、2ls/2s1/2211 合并）。
DEFAULT_CANDIDATES = ["1", "0", "-1", "2", "2x", "4", "5", "3x"]

#: 默认基础集：Fe(3+) 高自旋
DEFAULT_BASE = ["3"]

#: 分层 token（与 iCIPT2_Loong 的 fe_valence_env.h 一致）
#:   Fe: "<v>L<k>"   n = 8 - v
#:   Mo: "M<v>L<k>"  n = 6 - v
#:   nmax = min(n, 10 - n)
#:   L0 = {(nmax, nmax)}
#:   L1 = {(nmax, nmax-2), (nmax-2, nmax-2)}
#:   L2 = 其余；Mo(3+) 特例：L0 = {(3,3),(3,1)}, L1 = {(1,1)}
_LAYER_FE_RE = re.compile(r"^(-?\d+)L([012])$")
_LAYER_MO_RE = re.compile(r"^M(-?\d+)L([012])$")
_MO_FULL_RE = re.compile(r"^M\d+$")


def _layer_nmax(nelec: int) -> int:
    return min(nelec, 10 - nelec)


def _layer_exists(mo: bool, v: int, layer: int) -> bool:
    """token 对应的层在 app 里是否存在（空层会让 app FATAL）。"""
    nelec = (6 - v) if mo else (8 - v)
    if not (0 <= nelec <= 10):
        return False
    if mo and v == 3:
        return layer in (0, 1)
    nmax = _layer_nmax(nelec)
    if layer == 0:
        return True
    if layer == 1:
        return nmax >= 2
    return nmax >= 4


def _split_tokens(tokens):
    """拆成 (Fe token 列表, Mo token 列表)，Mo 去掉前缀 'M'。"""
    fe, mo = [], []
    for t in tokens:
        if _LAYER_MO_RE.match(t) or _MO_FULL_RE.match(t):
            mo.append(t[1:])
        else:
            fe.append(t)
    return fe, mo


def _token_label(t: str) -> str:
    """人类可读标签；未知 token 回退为原字符串。"""
    if t in VALENCE_LABELS:
        return VALENCE_LABELS[t]
    m = _LAYER_MO_RE.match(t)
    if m:
        return "Mo(%d+) d%d layer%d" % (int(m.group(1)), 6 - int(m.group(1)), int(m.group(2)))
    m = _LAYER_FE_RE.match(t)
    if m:
        return "Fe(%d+) d%d layer%d" % (int(m.group(1)), 8 - int(m.group(1)), int(m.group(2)))
    return t


def _next_layer_candidates(system: "System", current, max_layer: int):
    """每个价态本轮只给一个候选：它当前最高层的下一层（未入选 -> L0）。

    例：vL0 已在集合里，则本轮给 vL1；vL1 也已入选则给 vL2。
    """
    cands = []
    have = set(current)
    groups = [(False, system.valences, "")]
    if system.kind == "femoco":
        groups.append((True, system.mo_valences, "M"))
    for mo, vlist, prefix in groups:
        for v in vlist:
            level = -1
            for k in range(0, max_layer + 1):
                if ("%s%dL%d" % (prefix, v, k)) in have:
                    level = k
            nxt = level + 1
            if nxt > max_layer:
                continue
            if not _layer_exists(mo, v, nxt):
                continue
            cands.append("%s%dL%d" % (prefix, v, nxt))
    return cands


def _validate_tokens(system: "System", tokens) -> None:
    d_token = re.compile(r"^d[1-9](:([0-9]+|dyn)(:[0-9]+)?)?$")
    has_mo = system.kind == "femoco"
    for t in tokens:
        if t in VALENCE_LABELS or d_token.match(t):
            continue
        m = _LAYER_FE_RE.match(t)
        if m:
            v, k = int(m.group(1)), int(m.group(2))
            if not (-2 <= v <= 8):
                raise SystemExit("Fe layered token %r: v out of range (-2..8)" % t)
            if not _layer_exists(False, v, k):
                raise SystemExit("Fe layered token %r: layer L%d is empty" % (t, k))
            continue
        m = _LAYER_MO_RE.match(t)
        if m:
            if not has_mo:
                raise SystemExit("%s has no Mo block; token %r is invalid" % (system.name, t))
            v, k = int(m.group(1)), int(m.group(2))
            if not (-4 <= v <= 6):
                raise SystemExit("Mo layered token %r: v out of range (-4..6)" % t)
            if not _layer_exists(True, v, k):
                raise SystemExit("Mo layered token %r: layer L%d is empty" % (t, k))
            continue
        if _MO_FULL_RE.match(t):
            if not has_mo:
                raise SystemExit("%s has no Mo block; token %r is invalid" % (system.name, t))
            continue
        raise SystemExit(
            "unknown valence token %r (valid: named tokens, d<n>[:...], <v>L<k> for Fe, M<v>L<k> for Mo)"
            % t
        )


@dataclass
class System:
    """一个 F2M_iCIPT2 体系的扫描配置。"""

    key: str
    name: str
    kind: str  # "fe2s2" | "fe4s4" | "pcluster" | "femoco"
    exe_env: str
    exe_name: str
    fcidump: str
    nsegment: str
    spin: int  # 2S（FCIDUMP 的 MS2）
    mx_spintwo: int
    mode: int = 3
    ligand_ext: int = 4
    ligand_spin: int = 3
    only_fa: int = 0
    config_index: int = 0  # fe_config (FeMoco) / fe3_config (PCluster)
    base: str = ",".join(DEFAULT_BASE)  # 默认基础集
    valences: Tuple[int, ...] = tuple(range(-2, 9))  # Fe 价态候选（L 层扫描）
    mo_valences: Tuple[int, ...] = ()  # Mo 价态候选（仅 FeMoco）
    extra_hint: str = ""


def _repo(*parts):
    return os.path.join(REPO_ROOT, *parts)


_SYSTEMS: Dict[str, System] = {
    "fe2s2": System(
        key="fe2s2",
        name="Fe2S2",
        kind="fe2s2",
        exe_env="F2M_ICIPT2_FE2S2",
        exe_name="F2M_iCIPT2_Fe2S2.exe",
        fcidump=_repo(
            "Active-space-model-for-Iron-Sulfur-Clusters",
            "Fe2S2_and_Fe4S4",
            "Fe2S2",
            "fe2s2",
        ),
        nsegment="0 0 10 10 0 0",
        spin=0,
        mx_spintwo=10,
        base="3L0",  # Fe2S2: Fe(3+) 静态层（L0 = d5 高自旋）
    ),
    "fe4s4": System(
        key="fe4s4",
        name="Fe4S4",
        kind="fe4s4",
        exe_env="F2M_ICIPT2_FE4S4",
        exe_name="F2M_iCIPT2_Fe4S4.exe",
        fcidump=_repo(
            "Active-space-model-for-Iron-Sulfur-Clusters",
            "Fe2S2_and_Fe4S4",
            "Fe4S4",
            "fe4s4",
        ),
        nsegment="0 0 18 18 0 0",
        spin=0,
        mx_spintwo=20,
        base="2L0,3L0",  # Fe4S4: 参考占据是 Fe(2+)/Fe(3+) 混合
    ),
    "pn": System(
        key="pn",
        name="P^N",
        kind="pcluster",
        exe_env="F2M_ICIPT2_PCLUSTER",
        exe_name="F2M_iCIPT2_PCluster.exe",
        fcidump=_repo("Active-space-model-for-PClusters", "FCIDUMP_pN_reordered"),
        nsegment="0 0 36 37 0 0",
        spin=0,
        mx_spintwo=20,
        only_fa=1,
        config_index=-1,
        base="2L0",  # P^N: 8 x Fe(2+)
        extra_hint="需要先 unzip Active-space-model-for-PClusters/FCIDUMP_pN_reordered.zip",
    ),
    "p1+": System(
        key="p1+",
        name="P^1+",
        kind="pcluster",
        exe_env="F2M_ICIPT2_PCLUSTER",
        exe_name="F2M_iCIPT2_PCluster.exe",
        fcidump=_repo("Active-space-model-for-PClusters", "FCIDUMP_p+_reordered"),
        nsegment="0 0 37 38 0 0",
        spin=1,
        mx_spintwo=20,
        only_fa=1,
        config_index=-1,
        base="2L0,3L0",  # P^1+: 7 x Fe(2+) + 1 x Fe(3+)
        extra_hint="需要先 unzip Active-space-model-for-PClusters/FCIDUMP_p+_reordered.zip",
    ),
    "pox": System(
        key="pox",
        name="P^OX",
        kind="pcluster",
        exe_env="F2M_ICIPT2_PCLUSTER",
        exe_name="F2M_iCIPT2_PCluster.exe",
        fcidump=_repo("Active-space-model-for-PClusters", "FCIDUMP_pOX_reordered"),
        nsegment="0 0 38 39 0 0",
        spin=0,
        mx_spintwo=20,
        only_fa=1,
        config_index=-1,
        base="2L0,3L0",  # P^OX: 6 x Fe(2+) + 2 x Fe(3+)
        extra_hint="需要先 unzip Active-space-model-for-PClusters/FCIDUMP_pOX_reordered.zip",
    ),
    "femoco": System(
        key="femoco",
        name="FeMoco",
        kind="femoco",
        exe_env="F2M_ICIPT2_FEMOCO",
        exe_name="F2M_iCIPT2_FeMoco.exe",
        fcidump=_repo("Active-space-model-for-FeMoco", "FCIDUMP_reordered"),
        nsegment="0 0 38 38 0 0",
        spin=3,
        mx_spintwo=20,
        only_fa=1,
        config_index=0,
        base="2L0,3L0,M3L0",  # FeMoco: 3 x Fe(2+) + 4 x Fe(3+) + Mo(3+) 静态层
        mo_valences=tuple(range(-4, 7)),
        extra_hint="需要先 unzip Active-space-model-for-FeMoco/FCIDUMP_reordered.zip",
    ),
}


def system_config(key: str) -> System:
    if key not in _SYSTEMS:
        raise KeyError(
            "unknown system %r (choose from %s)" % (key, ", ".join(_SYSTEMS))
        )
    return _SYSTEMS[key]


###########################################################
# 日志解析
###########################################################

_TASK_HEAD_RE = re.compile(r"^task\s+\d+\s+final energies:\s*$", re.M)
_STATE_LINE_RE = re.compile(
    r"^\s*state\s+(\d+)\s*:\s*(-?\d+\.\d+(?:[eE][-+]?\d+)?)\s*$", re.M
)
_REDIG_RE = re.compile(
    r"final space re-diagonalized\s*:\s*E0\s*=\s*(-?\d+\.\d+(?:[eE][-+]?\d+)?)"
)
_EIG_RE = re.compile(r"Eig\[\s*0\s*\]\s*:\s*(-?\d+\.\d+(?:[eE][-+]?\d+)?)")
_NCSF_RE = re.compile(r"ncsf\s*=\s*(\d+)")


def parse_energy(text: str) -> Optional[float]:
    """从 app 的 stdout 中取最终能量（state 0）。"""
    headers = list(_TASK_HEAD_RE.finditer(text))
    if headers:
        body = text[headers[-1].end() :]
        m = _STATE_LINE_RE.findall(body)
        if m:
            return float(m[0][1])
    m = _REDIG_RE.search(text)
    if m:
        return float(m.group(1))
    eig = _EIG_RE.findall(text)
    if eig:
        return float(eig[-1])
    return None


def parse_ncsf(text: str) -> Optional[int]:
    vals = _NCSF_RE.findall(text)
    return int(vals[-1]) if vals else None


_ENPT2_RE = re.compile(
    r"\[ENPT2\]\s+ncsf\s*=\s*(\d+),\s*e2\s*=\s*([-+0-9.eE]+),\s*"
    r"e2_p\s*=\s*([-+0-9.eE]+),\s*n_q\s*=\s*(\d+),\s*tasks\s*=\s*(\d+)"
)


def parse_enpt2(text):
    """解析 ``[ENPT2] ncsf = ..., e2 = ..., e2_p = ..., n_q = ..., tasks = ...``。

    新版本 Fe2S2/Fe4S4 app 在 selection 之后自动运行 ENPT2；没有这一行的
    体系（PCluster/FeMoco）返回 ``None``。
    """
    matches = _ENPT2_RE.findall(text)
    if not matches:
        return None
    ncsf, e2, e2_p, n_q, n_tasks = matches[-1]
    return dict(
        ncsf=int(ncsf),
        e2=float(e2),
        e2_p=float(e2_p),
        n_q=int(n_q),
        n_tasks=int(n_tasks),
    )


###########################################################
# 命令行 / 输入文件
###########################################################


def build_input_text(system: System, cmin: str, etol: str) -> str:
    # Fe2S2 app 无条件跑 ENPT2；Fe4S4/PCluster/FeMoco 只有 perturbation=3
    # （ext_ENPT2）才跑（Q 空间很大，扫描里默认关闭，可用 --perturbation 打开）。
    perturbation = globals().get("_PERTURBATION_OVERRIDE", "0 0")
    return (
        "cmin=%s\n"
        "etol=%s\n"
        "nsegment=%s\n"
        "nvalelec=2\n"
        "rotatemo=0\n"
        "inputcfg=3\n"
        "davidson=0\n"
        "selection=1\n"
        "dumprdm=0\n"
        "relative=0\n"
        "perturbation=%s\n"
        "task=%d 0 1 1\n"
        "print=11\n"
        "spin=%.1f\n"
        "nstates=1\n"
        % (cmin, etol, system.nsegment, perturbation, system.spin, system.spin / 2.0)
    )


def build_command(
    system: System,
    executable: str,
    inputfile: str,
    fcidump: str,
    init_guess_max: int = 0,
    init_guess_cmin: float = 0.0,
    prune: int = 1,
) -> List[str]:
    """构造 app 的命令行（参数顺序与 C++ 源码一致）。"""
    cmd = [
        executable,
        inputfile,
        fcidump,
        str(system.mx_spintwo),
        str(system.mode),
        str(system.ligand_ext),
        str(system.ligand_spin),
        "0",  # calculate_dm (ignored by the program)
        str(int(system.only_fa)),
        "0",  # hmat_brute_force_threshold
        "1",  # hmat_update
    ]
    if system.kind in ("pcluster", "femoco"):
        cmd += [
            str(system.config_index),
            str(int(init_guess_max)),
            "1" if prune else "0",
            "%.10e" % float(init_guess_cmin),
        ]
    else:
        cmd += ["1" if prune else "0"]
    return cmd


def _locate_executable(system: System, explicit: Optional[str] = None) -> str:
    if explicit:
        return os.path.abspath(os.path.expanduser(explicit))
    env = os.environ.get(system.exe_env)
    if env:
        return os.path.abspath(os.path.expanduser(env))
    here = os.path.join(REPO_ROOT, "iCIPT2_Loong", "bin", system.exe_name)
    if os.path.isfile(here):
        return here
    raise FileNotFoundError(
        "Cannot find %s; set %s or pass --exe." % (system.exe_name, system.exe_env)
    )


###########################################################
# 单个扫描点
###########################################################


@dataclass
class Point:
    labels: List[str]
    e: Optional[float] = None
    ncsf: Optional[int] = None
    wall: float = 0.0
    status: str = "ok"
    logfile: str = ""
    #: ENPT2（Fe2S2/Fe4S4 的 app 会自动跑；PCluster/FeMoco 没有）
    e2: Optional[float] = None
    e2_p: Optional[float] = None
    n_q: Optional[int] = None
    n_tasks: Optional[int] = None

    @property
    def e_enpt2(self):
        if self.e is None or self.e2 is None:
            return None
        return self.e + self.e2

    @property
    def label(self) -> str:
        return ",".join(self.labels)


def run_point(
    system: System,
    valences: Sequence[str],
    cmin: str,
    etol: str,
    workdir: str,
    executable: Optional[str] = None,
    init_guess_max: int = 0,
    init_guess_cmin: float = 0.0,
    prune: int = 1,
    timeout: Optional[float] = None,
    omp_threads: Optional[int] = None,
    verbose: bool = True,
) -> Point:
    """跑一个 FE_VALENCES 组合，返回能量/ncsf。失败时 e=None。"""
    labels = list(valences)
    label = ",".join(labels)
    point_dir = os.path.join(workdir, label)
    os.makedirs(point_dir, exist_ok=True)

    inputfile = os.path.join(point_dir, "input")
    with open(inputfile, "w") as f:
        f.write(build_input_text(system, cmin, etol))

    exe = _locate_executable(system, executable)
    if not os.path.isfile(system.fcidump):
        raise FileNotFoundError(
            "FCIDUMP not found: %s\n%s" % (system.fcidump, system.extra_hint)
        )

    cmd = build_command(
        system,
        exe,
        inputfile,
        system.fcidump,
        init_guess_max=init_guess_max,
        init_guess_cmin=init_guess_cmin,
        prune=prune,
    )

    env = os.environ.copy()
    fe_tokens, mo_tokens = _split_tokens(labels)
    if fe_tokens:
        env["FE_VALENCES"] = ",".join(fe_tokens)
    if mo_tokens:
        env["MO_VALENCES"] = ",".join(mo_tokens)
    if omp_threads is not None:
        env["OMP_NUM_THREADS"] = str(int(omp_threads))

    logfile = os.path.join(point_dir, "run.log")
    t0 = time.time()
    point = Point(labels=labels, logfile=logfile)
    try:
        with open(logfile, "w") as log:
            subprocess.run(
                cmd,
                cwd=point_dir,
                env=env,
                stdout=log,
                stderr=subprocess.STDOUT,
                timeout=timeout,
                check=False,
            )
    except subprocess.TimeoutExpired:
        point.status = "timeout"
        point.wall = time.time() - t0
        if verbose:
            print("  [%s] TIMEOUT after %.0f s" % (label, point.wall))
        return point
    point.wall = time.time() - t0

    text = open(logfile, errors="replace").read()
    point.e = parse_energy(text)
    point.ncsf = parse_ncsf(text)
    enpt2 = parse_enpt2(text)
    if enpt2 is not None:
        point.e2 = enpt2["e2"]
        point.e2_p = enpt2["e2_p"]
        point.n_q = enpt2["n_q"]
        point.n_tasks = enpt2["n_tasks"]
    if point.e is None:
        point.status = "failed"
    if verbose:
        print(
            "  [%-16s] E = %s  P(ncsf) = %s  Q(n_q) = %s  E+E2 = %s  (%.0f s, %s)"
            % (
                label,
                "None" if point.e is None else "%.12f" % point.e,
                point.ncsf,
                point.n_q,
                "N/A" if point.e_enpt2 is None else "%.12f" % point.e_enpt2,
                point.wall,
                point.status,
            )
        )
    return point


###########################################################
# 扫描策略
###########################################################


def _run_batch(system, labels_list, cmin, etol, workdir, args, verbose=True):
    """按 --jobs 并发跑一批点。"""
    jobs = max(1, int(args.jobs))
    if jobs == 1:
        return [
            run_point(
                system, v, cmin, etol, workdir, **args_kwargs(args), verbose=verbose
            )
            for v in labels_list
        ]

    points = [None] * len(labels_list)

    def work(i, v):
        return i, run_point(
            system, v, cmin, etol, workdir, **args_kwargs(args), verbose=False
        )

    with concurrent.futures.ThreadPoolExecutor(max_workers=jobs) as ex:
        futs = [ex.submit(work, i, v) for i, v in enumerate(labels_list)]
        for fut in concurrent.futures.as_completed(futs):
            i, pt = fut.result()
            points[i] = pt
            if verbose:
                print(
                    "  [%-16s] E = %s  P(ncsf) = %s  Q(n_q) = %s  (%.0f s, %s)"
                    % (
                        pt.label,
                        "None" if pt.e is None else "%.12f" % pt.e,
                        pt.ncsf,
                        pt.n_q,
                        pt.wall,
                        pt.status,
                    )
                )
    return points


def args_kwargs(args):
    """把 argparse 的扫描参数转成 run_point 的 kwargs。"""
    return dict(
        executable=args.exe,
        init_guess_max=args.init_guess_max,
        init_guess_cmin=args.init_guess_cmin,
        prune=args.prune,
        timeout=args.timeout,
        omp_threads=args.threads,
    )


def forward_scan(
    system: System,
    cmin: str,
    etol: str,
    workdir: str,
    base: Sequence[str],
    candidates: Sequence[str],
    threshold: float,
    max_rounds: int,
    args,
) -> Tuple[List[str], List[Point], Dict[str, Point]]:
    """贪心地逐个加入价态，直到能量降低 < threshold。"""
    current = list(base)
    all_points: List[Point] = []
    by_label: Dict[str, Point] = {}

    if system.kind in ("pcluster", "femoco") and args.init_guess_max == 0:
        print(
            "[warn] %s 体系很大：建议先加 --init-guess-max（1000~10000）和较大的 --cmin 试跑。"
            % system.name
        )

    print("\n== round 0: base = %s" % ",".join(current))
    base_pt = _run_batch(system, [current], cmin, etol, workdir, args)[0]
    all_points.append(base_pt)
    by_label[base_pt.label] = base_pt
    if base_pt.e is None:
        print("[error] base point failed; see %s" % base_pt.logfile)
        return current, all_points, by_label

    criterion = getattr(args, "criterion", "ci")

    def score(pt):
        if criterion == "enpt2" and pt.e_enpt2 is not None:
            return pt.e_enpt2
        return pt.e

    remaining = [c for c in candidates if c not in current]
    for round_id in range(1, max(1, int(max_rounds)) + 1):
        if not remaining:
            break
        trials = [current + [c] for c in remaining]
        print(
            "\n== round %d: testing %s"
            % (round_id, ["%s+%s" % (",".join(current), c) for c in remaining])
        )
        pts = _run_batch(system, trials, cmin, etol, workdir, args)
        for pt in pts:
            all_points.append(pt)
            by_label[pt.label] = pt

        ok = [p for p in pts if p.e is not None]
        if not ok:
            print("[warn] all candidates failed in this round; stop.")
            break
        best = min(ok, key=score)
        delta = score(base_pt) - score(best)
        print(
            "   best: +%s  E = %.12f  E+E2 = %s  lowering = %.6f Ha (%.3f mEh)"
            % (
                best.labels[-1],
                best.e,
                "N/A" if best.e_enpt2 is None else "%.12f" % best.e_enpt2,
                delta,
                delta * 1000.0,
            )
        )
        if delta < threshold:
            print("   lowering < threshold %.3e Ha -> stop." % threshold)
            break
        current = list(best.labels)
        base_pt = best
        remaining = [c for c in remaining if c not in current]

    return current, all_points, by_label


def forward_scan_ladder(
    system: System,
    cmin: str,
    etol: str,
    workdir: str,
    base: Sequence[str],
    max_layer: int,
    threshold: float,
    max_rounds: int,
    args,
) -> Tuple[List[str], List[Point], Dict[str, Point]]:
    """每价态阶梯贪心：每轮每个价态只测“它的下一层”。

    L0 被选中后，该价态下一轮就出 L1；L1 再被选中则出 L2，直到 max_layer。
    未被选中的价态保持出 L0。每轮取降能最多的那个加入，直到 < threshold。
    """
    current = list(base)
    all_points: List[Point] = []
    by_label: Dict[str, Point] = {}

    if system.kind in ("pcluster", "femoco") and args.init_guess_max == 0:
        print(
            "[warn] %s 体系很大：建议先加 --init-guess-max（1000~10000）和较大的 --cmin 试跑。"
            % system.name
        )

    print("\n== round 0: base = %s" % ",".join(current))
    base_pt = _run_batch(system, [current], cmin, etol, workdir, args)[0]
    all_points.append(base_pt)
    by_label[base_pt.label] = base_pt
    if base_pt.e is None:
        print("[error] base point failed; see %s" % base_pt.logfile)
        return current, all_points, by_label

    criterion = getattr(args, "criterion", "ci")

    def score(pt):
        if criterion == "enpt2" and pt.e_enpt2 is not None:
            return pt.e_enpt2
        return pt.e

    for round_id in range(1, max(1, int(max_rounds)) + 1):
        cands = _next_layer_candidates(system, current, max_layer)
        if not cands:
            print("\n[info] 所有价态都已到 L%d（或无下一层），停止" % max_layer)
            break
        trials = [current + [c] for c in cands]
        print(
            "\n== round %d: testing %s"
            % (round_id, ["%s+%s" % (",".join(current), c) for c in cands])
        )
        pts = _run_batch(system, trials, cmin, etol, workdir, args)
        for pt in pts:
            all_points.append(pt)
            by_label[pt.label] = pt

        ok = [p for p in pts if p.e is not None]
        if not ok:
            print("[warn] all candidates failed in this round; stop.")
            break
        best = min(ok, key=score)
        delta = score(base_pt) - score(best)
        print(
            "   best: +%s  E = %.12f  E+E2 = %s  lowering = %.6f Ha (%.3f mEh)"
            % (
                best.labels[-1],
                best.e,
                "N/A" if best.e_enpt2 is None else "%.12f" % best.e_enpt2,
                delta,
                delta * 1000.0,
            )
        )
        if delta < threshold:
            print("   lowering < threshold %.3e Ha -> stop." % threshold)
            break
        current = list(best.labels)
        base_pt = best

    return current, all_points, by_label


def backward_scan(
    system: System,
    cmin: str,
    etol: str,
    workdir: str,
    final: Sequence[str],
    base: Sequence[str],
    threshold: float,
    args,
) -> Tuple[List[str], List[Point]]:
    """逐个移除非基础成员：若移除后能量升高 < threshold，则删掉。"""
    final = list(final)
    extra_points: List[Point] = []
    ref_pt = _run_batch(system, [final], cmin, etol, workdir, args)[0]
    extra_points.append(ref_pt)
    if ref_pt.e is None:
        return final, extra_points
    # 以“完整最终集合”的能量为基准：去掉某个态带来的能量升高 < threshold 才删。
    # （不能把 ref 更新成删除后的能量，否则多次小幅度删除会累积超过阈值。）
    ref0 = ref_pt.e

    print("\n== backward: checking necessity")
    for v in [x for x in final if x not in base]:
        trial = [x for x in final if x != v]
        pt = _run_batch(system, [trial], cmin, etol, workdir, args)[0]
        extra_points.append(pt)
        if pt.e is None:
            print("   drop %s: trial failed, keep it" % v)
            continue
        cost = pt.e - ref0
        print(
            "   drop %s: E = %.12f  cost = %+.6f Ha (%.3f mEh)"
            % (v, pt.e, cost, cost * 1000.0)
        )
        if cost < threshold:
            final = trial
            print("     -> %s is not necessary, dropped" % v)
    return final, extra_points


###########################################################
# 输出
###########################################################


def _fmt_list(vals):
    return ",".join(vals)


def write_outputs(workdir, system, args, final, points):
    results = {
        "system": system.key,
        "name": system.name,
        "cmin": args.cmin,
        "etol": args.etol,
        "threshold": args.threshold,
        "criterion": getattr(args, "criterion", "ci"),
        "base": args.base,
        "candidates": args.candidates,
        "final": final,
        "app_args": {
            "mx_spintwo": system.mx_spintwo,
            "mode": system.mode,
            "ligand_ext": system.ligand_ext,
            "ligand_spin": system.ligand_spin,
            "only_fa": system.only_fa,
            "config_index": system.config_index,
            "init_guess_max": args.init_guess_max,
            "init_guess_cmin": args.init_guess_cmin,
            "prune": args.prune,
        },
        "points": [
            {
                "labels": p.labels,
                "e": p.e,
                "e2": p.e2,
                "e_enpt2": p.e_enpt2,
                "ncsf": p.ncsf,
                "n_q": p.n_q,
                "n_tasks": p.n_tasks,
                "wall": p.wall,
                "status": p.status,
                "logfile": p.logfile,
            }
            for p in points
        ],
    }
    with open(os.path.join(workdir, "scan_results.json"), "w") as f:
        json.dump(results, f, indent=2, ensure_ascii=False)

    with open(os.path.join(workdir, "scan_table.csv"), "w") as f:
        f.write("labels,E,E_plus_E2,e2,ncsf,n_q,wall_s,status\n")
        for p in points:
            f.write(
                "%s,%s,%s,%s,%s,%.1f,%s\n"
                % (
                    p.label,
                    "" if p.e is None else "%.12f" % p.e,
                    "" if p.e_enpt2 is None else "%.12f" % p.e_enpt2,
                    "" if p.e2 is None else "%.10e" % p.e2,
                    "" if p.ncsf is None else p.ncsf,
                    p.wall,
                    p.status,
                )
            )
    return results


###########################################################
# CLI
###########################################################


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="Fe valence local-state screening for F2M_iCIPT2.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--system", default="fe2s2", choices=sorted(_SYSTEMS))
    p.add_argument(
        "--cmin", default="1e-4", help="selection threshold (production: 1e-4)"
    )
    p.add_argument("--etol", default="1e-6")
    p.add_argument(
        "--threshold",
        type=float,
        default=1e-3,
        help="energy lowering threshold in Ha (1 mEh)",
    )
    p.add_argument(
        "--criterion",
        choices=("ci", "enpt2"),
        default="ci",
        help="greedy 判据：ci = F2M CI 能量；enpt2 = CI + ENPT2 修正（仅 Fe2S2/Fe4S4）",
    )
    p.add_argument(
        "--base",
        default=None,
        help="comma separated base valence tokens (default: per-system, e.g. 3 for Fe2S2)",
    )
    p.add_argument(
        "--candidates",
        default=None,
        help="comma separated candidate tokens (overrides the layer-driven candidates)",
    )
    p.add_argument(
        "--layers",
        default="0,1,2",
        help="每个价态最深扫到哪一层（取列表最大值）；'0,1' 表示只到 L1（默认 0,1,2）",
    )
    p.add_argument("--rounds", type=int, default=32, help="max forward rounds")
    p.add_argument(
        "--backward", action="store_true", help="check necessity of each non-base state"
    )
    p.add_argument("--workdir", default=None)
    p.add_argument("--exe", default=None, help="override the F2M executable")
    p.add_argument(
        "--threads", type=int, default=None, help="OMP_NUM_THREADS for the app"
    )
    p.add_argument(
        "--timeout", type=float, default=None, help="per-point timeout in seconds"
    )
    p.add_argument(
        "--jobs",
        type=int,
        default=1,
        help="parallel points (memory-heavy for big systems)",
    )
    p.add_argument(
        "--init-guess-max",
        type=int,
        default=0,
        help="testing only: truncate the init guess",
    )
    p.add_argument(
        "--init-guess-cmin",
        type=float,
        default=0.0,
        help="truncate the init guess by |c|",
    )
    p.add_argument("--prune", type=int, default=1, choices=(0, 1))
    p.add_argument(
        "--perturbation",
        default=None,
        help="input keyword 'perturbation' (e.g. 3 = ext_ENPT2; default 0 0 = off)",
    )
    p.add_argument("--mode", type=int, default=None, help="override mode (default 3)")
    p.add_argument(
        "--ligand-ext",
        type=int,
        default=None,
        help="override mx_ligand_ext_level (default 4)",
    )
    p.add_argument(
        "--ligand-spin",
        type=int,
        default=None,
        help="override mx_ligand_spintwo (default 3)",
    )
    p.add_argument("--fcidump", default=None, help="override the FCIDUMP path")
    return p


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = build_parser().parse_args(argv)
    system = system_config(args.system)
    if args.perturbation is not None:
        global _PERTURBATION_OVERRIDE
        _PERTURBATION_OVERRIDE = str(args.perturbation)

    if args.fcidump:
        system.fcidump = os.path.abspath(os.path.expanduser(args.fcidump))
    if args.mode is not None:
        system.mode = args.mode
    if args.ligand_ext is not None:
        system.ligand_ext = args.ligand_ext
    if args.ligand_spin is not None:
        system.ligand_spin = args.ligand_spin

    base = [
        t.strip()
        for t in (args.base if args.base is not None else system.base).split(",")
        if t.strip()
    ]
    explicit = args.candidates is not None
    candidates = (
        [t.strip() for t in args.candidates.split(",") if t.strip()] if explicit else []
    )
    _validate_tokens(system, base + candidates)

    workdir = args.workdir or os.path.join(
        os.getcwd(), "f2m_lns_%s_%s" % (system.key, time.strftime("%Y%m%d_%H%M%S"))
    )
    os.makedirs(workdir, exist_ok=True)

    print("=" * 78)
    print("F2M local-state screening (LNS): %s" % system.name)
    print("  FCIDUMP   = %s" % system.fcidump)
    print(
        "  cmin/etol = %s / %s   threshold = %.3e Ha"
        % (args.cmin, args.etol, args.threshold)
    )
    print(
        "  mode/lig  = %d / ext %d / spin %d   mx_spintwo = %d"
        % (system.mode, system.ligand_ext, system.ligand_spin, system.mx_spintwo)
    )
    print("  base      = %s" % _fmt_list(base))
    if explicit:
        print("  candidates= %s" % _fmt_list(candidates))
    else:
        print("  max layer = %s (per-valence ladder: L0 -> L1 -> L2)" % args.layers)
    print("  workdir   = %s" % workdir)
    print("=" * 78)

    points = []
    final = list(base)

    if explicit:
        final, pts, _ = forward_scan(
            system,
            args.cmin,
            args.etol,
            workdir,
            final,
            candidates,
            args.threshold,
            args.rounds,
            args,
        )
        points += pts
    else:
        max_layer = max(int(x) for x in str(args.layers).split(",") if x.strip() != "")
        if not (0 <= max_layer <= 2):
            raise SystemExit("--layers values must be 0, 1 or 2")
        final, pts, _ = forward_scan_ladder(
            system,
            args.cmin,
            args.etol,
            workdir,
            final,
            max_layer,
            args.threshold,
            args.rounds,
            args,
        )
        points += pts

    if args.backward and final != base:
        final, extra = backward_scan(
            system, args.cmin, args.etol, workdir, final, base, args.threshold, args
        )
        points = points + extra

    results = write_outputs(workdir, system, args, final, points)

    print("\n" + "=" * 78)
    print("final local-state set: %s" % _fmt_list(final))
    print("  " + "; ".join("%s = %s" % (t, _token_label(t)) for t in final))
    print("results written to %s" % os.path.join(workdir, "scan_results.json"))
    print("=" * 78)
    return 0


if __name__ == "__main__":
    sys.exit(main())
