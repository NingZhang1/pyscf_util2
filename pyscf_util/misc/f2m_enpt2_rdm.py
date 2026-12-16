"""Convenient wrapper for the extended-local-state F2M_iCIPT2 drivers.

The BUGA module provides three apps per system:

    F2M_iCIPT2_<sys>.exe         selection + CI + ENPT2 + RDM (full run)
    F2M_iCIPT2_<sys>_ENPT2.exe   ENPT2 only, P space mapped into an EXTENDED
                                 local-state table (reads cfgspace.bin +
                                 local_states.bin written by a previous run)
    F2M_iCIPT2_<sys>_RDM.exe     RDM1/RDM2 only, same mapping

This module wraps the two "extended local-state" apps: it builds the input
file, launches the app with the snapshot arguments, streams stdout/stderr into
``<workdir>/<job>/app.out`` (like ``f2m_cmin_scan``), parses the result lines
and writes JSON/CSV summaries.

Snapshot discovery
------------------
A normal F2M run writes, inside its work directory, ``cmin_dumps/local_states.bin``
and one ``task<itask>_cmin<idx>_<cmin>.cfgspace.bin`` per successful cmin
(env ``BUGA_CMIN_DUMP_DIR`` / ``BUGA_CMIN_DUMP_PREFIX``).  Give either

    --cfgspace FILE --local-states FILE

or

    --scan-workdir DIR [--cmin VALUE] [--task-index N]

to pick the cfgspace snapshot from ``DIR/cmin_dumps`` automatically.

Examples
--------
ENPT2 only on the cmin=1e-2 snapshot of a previous scan::

    python -m pyscf_util.misc.f2m_enpt2_rdm \\
        --system fe2s2 --job enpt2 \\
        --scan-workdir /tmp/fe2s2_scan --cmin 1e-2 \\
        --spin 0 --nroots 1 --threads 4 --workdir /tmp/fe2s2_enpt2

RDM1/RDM2 on the same snapshot::

    python -m pyscf_util.misc.f2m_enpt2_rdm \\
        --system fe2s2 --job rdm \\
        --scan-workdir /tmp/fe2s2_scan --cmin 1e-2 \\
        --spin 0 --nroots 1 --workdir /tmp/fe2s2_rdm

Both jobs, extended Fe local-state set::

    python -m pyscf_util.misc.f2m_enpt2_rdm \\
        --system fe2s2 --job both --fe-valences "3L0,3L1" \\
        --cfgspace /tmp/scan/cmin_dumps/task0_cmin0_1.000000e-02.cfgspace.bin \\
        --local-states /tmp/scan/cmin_dumps/local_states.bin \\
        --workdir /tmp/fe2s2_ext
"""

from __future__ import annotations

import os as _os
import sys as _sys

if __package__ in (None, ""):
    _sys.path.insert(
        0,
        _os.path.abspath(
            _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..")
        ),
    )

import argparse
import csv
import json
import os
import re
import subprocess
import sys
import time
from typing import Dict, List, Optional, Sequence, Tuple

from pyscf_util.misc.f2m_cmin_scan import _parse_fe_env, build_input_text, make_env
from pyscf_util.misc.f2m_local_state_scan import (
    System,
    _locate_executable,
    system_config,
)

ENPT2_STATE_RE = re.compile(
    r"\[ENPT2-MAPPED\]\s+state\s*=\s*(\d+)\s+ncsf\s*=\s*(\d+)\s+ncsf_q\s*=\s*(\d+)\s+"
    r"evar\s*=\s*([-+0-9.eE]+)\s+ept\s*=\s*([-+0-9.eE]+)\s+etot\s*=\s*([-+0-9.eE]+)"
)
ENPT2_WALL_RE = re.compile(
    r"\[ENPT2\]\s+ncsf\s*=\s*(\d+),\s*roots\s*=\s*(\d+),\s*wall\s*=\s*([-+0-9.eE]+)\s*s"
)
RDM_STATE_RE = re.compile(
    r"\[RDM\]\s+state\s+(\d+)\s*:\s*RDM2 energy\s*=\s*([-+0-9.eE]+),\s*"
    r"CI energy\s*=\s*([-+0-9.eE]+),\s*diff\s*=\s*([-+0-9.eE]+)"
)
RDM_WROTE_RE = re.compile(r"\[RDM\]\s+wrote\s+(\S+)")


def _variant_executable(
    system: System, variant: str, explicit: Optional[str] = None
) -> str:
    """Locate ``F2M_iCIPT2_<sys>_<VARIANT>.exe`` (ENPT2 / RDM)."""
    if explicit:
        return os.path.abspath(os.path.expanduser(explicit))
    env_name = "%s_%s" % (system.exe_env, variant.upper())
    env = os.environ.get(env_name)
    if env:
        return os.path.abspath(os.path.expanduser(env))
    main_exe = _locate_executable(system)
    if main_exe.endswith(".exe"):
        cand = main_exe[:-4] + "_" + variant.upper() + ".exe"
    else:
        cand = main_exe + "_" + variant.upper()
    if os.path.isfile(cand):
        return cand
    raise FileNotFoundError(
        "Cannot find the %s app for %s (looked for %s); set %s or pass --exe-%s."
        % (variant, system.name, cand, env_name, variant.lower())
    )


def _resolve_snapshots(args: argparse.Namespace) -> Tuple[str, str]:
    """Return (cfgspace_path, local_states_path)."""
    if args.cfgspace:
        cfgspace = os.path.abspath(os.path.expanduser(args.cfgspace))
        if args.local_states:
            local_states = os.path.abspath(os.path.expanduser(args.local_states))
        else:
            local_states = os.path.join(os.path.dirname(cfgspace), "local_states.bin")
        if not os.path.isfile(cfgspace):
            raise SystemExit("cfgspace snapshot not found: %s" % cfgspace)
        if not os.path.isfile(local_states):
            raise SystemExit("local-states snapshot not found: %s" % local_states)
        return cfgspace, local_states

    dump_dir = args.dump_dir
    if dump_dir is None and args.scan_workdir is not None:
        dump_dir = os.path.join(
            os.path.abspath(os.path.expanduser(args.scan_workdir)), "cmin_dumps"
        )
    if dump_dir is None:
        raise SystemExit(
            "provide --cfgspace/--local-states, or --scan-workdir (cmin_dumps) / --dump-dir"
        )
    dump_dir = os.path.abspath(os.path.expanduser(dump_dir))
    local_states = os.path.abspath(
        os.path.expanduser(
            args.local_states or os.path.join(dump_dir, "local_states.bin")
        )
    )
    if not os.path.isdir(dump_dir):
        raise SystemExit("snapshot directory not found: %s" % dump_dir)
    if not os.path.isfile(local_states):
        raise SystemExit("local-states snapshot not found: %s" % local_states)

    prefix = "task%d_cmin" % args.task_index
    cands = sorted(
        f
        for f in os.listdir(dump_dir)
        if f.startswith(prefix) and f.endswith(".cfgspace.bin")
    )
    if args.cmin is not None:
        label = "%.6e" % float(args.cmin)
        cands = [f for f in cands if label in f]
    if not cands:
        raise SystemExit(
            "no cfgspace snapshot found in %s (prefix %s%s)"
            % (
                dump_dir,
                prefix,
                (", cmin=%s" % args.cmin) if args.cmin is not None else "",
            )
        )
    if len(cands) > 1:
        raise SystemExit(
            "several cfgspace snapshots match; use --cmin to select one:\n  "
            + "\n  ".join(cands)
        )
    return os.path.join(dump_dir, cands[0]), local_states


def _build_variant_command(
    executable: str,
    inputfile: str,
    fcidump: str,
    cfgspace: str,
    local_states: str,
    system: System,
) -> List[str]:
    return [
        executable,
        inputfile,
        fcidump,
        cfgspace,
        local_states,
        str(system.mx_spintwo),
        str(system.mode),
        str(system.ligand_ext),
        str(system.ligand_spin),
        "0",  # calculate_dm (ignored; RDM output is controlled by dumprdm)
        str(int(system.only_fa)),
        "0",  # hmat_brute_force_threshold
        "1",  # hmat_update
    ]


def _write_input(system: System, path: str, args: argparse.Namespace) -> None:
    cmins = [args.cmin] if args.cmin is not None else ["1e-2"]
    text = build_input_text(
        system,
        args.spin,
        args.nroots,
        cmins,
        args.etol,
        args.perturbation,
        args.nsegment,
    )
    text = re.sub(r"(?m)^dumprdm=.*$", "dumprdm=%d" % int(args.dumprdm), text)
    with open(path, "w") as f:
        f.write(text)


def _run_variant(
    variant: str,  # "enpt2" | "rdm"
    system: System,
    executable: str,
    fcidump: str,
    cfgspace: str,
    local_states: str,
    args: argparse.Namespace,
    env: Dict[str, str],
    workdir: str,
) -> Tuple[Dict[str, object], str]:
    jobdir = os.path.join(workdir, variant)
    os.makedirs(jobdir, exist_ok=True)
    inputfile = os.path.join(jobdir, "input")
    _write_input(system, inputfile, args)
    cmd = _build_variant_command(
        executable, inputfile, fcidump, cfgspace, local_states, system
    )
    outfile = os.path.join(jobdir, "app.out")
    cmdfile = os.path.join(jobdir, "app.cmd")
    with open(cmdfile, "w") as f:
        f.write(" ".join(cmd) + "\n")
    t0 = time.time()
    try:
        with open(outfile, "w") as out:
            proc = subprocess.run(
                cmd,
                cwd=jobdir,
                env=env,
                stdout=out,
                stderr=subprocess.STDOUT,
                text=True,
                timeout=args.timeout,
            )
    except subprocess.TimeoutExpired:
        raise RuntimeError(
            "%s timed out after %s s; partial output kept in %s"
            % (variant, args.timeout, outfile)
        )
    wall = time.time() - t0
    text = open(outfile, errors="replace").read()

    result: Dict[str, object] = {
        "variant": variant,
        "system": system.key,
        "cfgspace": cfgspace,
        "local_states": local_states,
        "command": cmd,
        "wall": wall,
        "returncode": proc.returncode,
        "output": outfile,
    }
    if variant == "enpt2":
        rows = []
        for m in ENPT2_STATE_RE.finditer(text):
            rows.append(
                {
                    "state": int(m.group(1)),
                    "ncsf": int(m.group(2)),
                    "ncsf_q": int(m.group(3)),
                    "evar": float(m.group(4)),
                    "ept": float(m.group(5)),
                    "etot": float(m.group(6)),
                }
            )
        result["rows"] = rows
        m = ENPT2_WALL_RE.search(text)
        if m:
            result["enpt2_ncsf"] = int(m.group(1))
            result["enpt2_roots"] = int(m.group(2))
            result["enpt2_wall"] = float(m.group(3))
    else:
        rows = []
        for m in RDM_STATE_RE.finditer(text):
            rows.append(
                {
                    "state": int(m.group(1)),
                    "rdm2_energy": float(m.group(2)),
                    "ci_energy": float(m.group(3)),
                    "diff": float(m.group(4)),
                }
            )
        result["rows"] = rows
        result["rdm_files"] = RDM_WROTE_RE.findall(text)

    if proc.returncode != 0:
        tail = "\n".join(text.splitlines()[-20:])
        raise RuntimeError(
            "%s app failed (rc=%d); last lines:\n%s\n(full output: %s)"
            % (variant, proc.returncode, tail, outfile)
        )
    return result, outfile


def _write_summary(workdir: str, variant: str, result: Dict[str, object]) -> str:
    path = os.path.join(workdir, variant, "result.json")
    with open(path, "w") as f:
        json.dump(result, f, indent=2, default=str)
    rows = result.get("rows", [])
    csv_path = os.path.join(workdir, variant, "result.csv")
    if rows:
        with open(csv_path, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
    return path


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    p.add_argument(
        "--system",
        default="fe2s2",
        choices=["fe2s2", "fe4s4", "pn", "p1+", "pox", "femoco"],
    )
    p.add_argument("--job", default="enpt2", choices=["enpt2", "rdm", "both"])
    p.add_argument("--fcidump", default=None)
    p.add_argument("--cfgspace", default=None, help="P-space snapshot (.cfgspace.bin)")
    p.add_argument("--local-states", default=None, help="local-state snapshot (.bin)")
    p.add_argument(
        "--scan-workdir",
        default=None,
        help="work directory of a previous F2M run (uses <dir>/cmin_dumps)",
    )
    p.add_argument(
        "--dump-dir",
        default=None,
        help="snapshot directory (overrides <scan-workdir>/cmin_dumps)",
    )
    p.add_argument(
        "--cmin", default=None, help="cmin value used to pick the cfgspace snapshot"
    )
    p.add_argument("--task-index", type=int, default=0)
    p.add_argument("--workdir", default=None)
    p.add_argument("--threads", type=int, default=None)
    p.add_argument("--timeout", type=float, default=None)
    p.add_argument("--spin", type=int, default=0, help="2S (0 = singlet, 2 = triplet)")
    p.add_argument("--nroots", type=int, default=1)
    p.add_argument("--perturbation", type=int, default=3)
    p.add_argument("--etol", default="1e-6")
    p.add_argument("--nsegment", default=None)
    p.add_argument(
        "--dumprdm",
        type=int,
        default=2,
        help="input keyword 'dumprdm' (1 = 1RDM, 2 = 1+2RDM, 7 = per-state)",
    )
    p.add_argument("--fe-valences", default=None)
    for i in range(1, 9):
        p.add_argument("--fe%d" % i, default=None)
    p.add_argument("--mo-valences", default=None)
    p.add_argument("--fe-env", action="append", default=None)
    p.add_argument("--mode", type=int, default=None)
    p.add_argument("--ligand-ext", type=int, default=None)
    p.add_argument("--ligand-spin", type=int, default=None)
    p.add_argument("--exe-enpt2", default=None)
    p.add_argument("--exe-rdm", default=None)
    return p


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = build_parser().parse_args(argv)
    system = system_config(args.system)
    if args.mode is not None:
        system.mode = args.mode
    if args.ligand_ext is not None:
        system.ligand_ext = args.ligand_ext
    if args.ligand_spin is not None:
        system.ligand_spin = args.ligand_spin
    if args.nsegment:
        system.nsegment = args.nsegment

    fcidump = os.path.abspath(os.path.expanduser(args.fcidump or system.fcidump))
    cfgspace, local_states = _resolve_snapshots(args)
    fe_env = _parse_fe_env(args)
    env = make_env(args, fe_env)
    workdir = os.path.abspath(
        os.path.expanduser(
            args.workdir
            or os.path.join(
                os.getcwd(),
                "f2m_ext_%s_%s" % (system.key, time.strftime("%Y%m%d_%H%M%S")),
            )
        )
    )
    os.makedirs(workdir, exist_ok=True)

    jobs = ["enpt2", "rdm"] if args.job == "both" else [args.job]
    print("=" * 78)
    print("F2M extended local-state: %s (%s)" % (system.name, ", ".join(jobs)))
    print("  cfgspace     = %s" % cfgspace)
    print("  local states = %s" % local_states)
    print("  FCIDUMP      = %s" % fcidump)
    print("  Fe env       = %s" % (fe_env or "(app default)"))
    print("  workdir      = %s" % workdir)
    print("=" * 78)

    for job in jobs:
        exe = _variant_executable(
            system, job.upper(), args.exe_enpt2 if job == "enpt2" else args.exe_rdm
        )
        result, outfile = _run_variant(
            job, system, exe, fcidump, cfgspace, local_states, args, env, workdir
        )
        summary = _write_summary(workdir, job, result)
        print("\n--- %s: %s (wall %.2f s) ---" % (job, outfile, result["wall"]))
        if job == "enpt2":
            print(
                "%6s  %6s  %9s  %18s  %14s  %18s"
                % ("state", "ncsf", "ncsf_q", "evar", "ept", "etot")
            )
            for r in result["rows"]:
                print(
                    "%6d  %6d  %9d  %18.12f  %14.8e  %18.12f"
                    % (
                        r["state"],
                        r["ncsf"],
                        r["ncsf_q"],
                        r["evar"],
                        r["ept"],
                        r["etot"],
                    )
                )
        else:
            print(
                "%6s  %18s  %18s  %12s" % ("state", "RDM2 energy", "CI energy", "diff")
            )
            for r in result["rows"]:
                print(
                    "%6d  %18.12f  %18.12f  %12.2e"
                    % (r["state"], r["rdm2_energy"], r["ci_energy"], r["diff"])
                )
            print("  RDM files: %s" % (result.get("rdm_files") or "(none reported)"))
        print("  summary: %s" % summary)
    return 0


if __name__ == "__main__":
    sys.exit(main())
