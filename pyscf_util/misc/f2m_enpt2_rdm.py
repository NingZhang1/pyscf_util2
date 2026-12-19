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

Every cmin snapshot of a previous run in one go (ENPT2 for all cmins)::

    python -m pyscf_util.misc.f2m_enpt2_rdm \
        --system fe4s4 --job enpt2 --all-cmins \
        --scan-workdir /tmp/fe4s4_scan \
        --spin 0 --nroots 1 --threads 4 --workdir /tmp/fe4s4_enpt2_all

With ``--all-cmins`` every ``task<idx>_cmin*_*.cfgspace.bin`` under
``<scan-workdir>/cmin_dumps`` is processed in one run (``--cmin a,b`` restricts
the selection to those cmin values).  Each cmin gets its own
``<workdir>/<job>/<cmin>/{input,app.cmd,app.out,result.json,result.csv}`` and the
per-cmin rows are aggregated into ``<workdir>/<job>/all_result.{json,csv}``.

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
SNAP_RE = re.compile(r"task(\d+)_cmin(\d+)_(.+)\.cfgspace\.bin$")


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


def _resolve_all_snapshots(
    args: argparse.Namespace,
) -> Tuple[List[Tuple[str, str]], str]:
    """Return ([(cmin_label, cfgspace_path), ...], local_states_path)."""
    dump_dir = args.dump_dir
    if dump_dir is None and args.scan_workdir is not None:
        dump_dir = os.path.join(
            os.path.abspath(os.path.expanduser(args.scan_workdir)), "cmin_dumps"
        )
    if dump_dir is None:
        raise SystemExit("--all-cmins needs --scan-workdir (cmin_dumps) or --dump-dir")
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

    wanted = None
    if args.cmin:
        wanted = set()
        for tok in str(args.cmin).split(","):
            tok = tok.strip()
            if tok:
                wanted.add("%.6e" % float(tok))

    snaps: List[Tuple[str, str]] = []
    for name in sorted(os.listdir(dump_dir)):
        m = SNAP_RE.match(name)
        if not m:
            continue
        if int(m.group(1)) != int(args.task_index):
            continue
        label = m.group(3)
        if wanted is not None and label not in wanted:
            continue
        snaps.append((label, os.path.join(dump_dir, name)))
    if not snaps:
        raise SystemExit(
            "no cfgspace snapshot found in %s%s"
            % (dump_dir, (" for cmin=%s" % args.cmin) if args.cmin else "")
        )
    return snaps, local_states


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


def _write_input(
    system: System,
    path: str,
    args: argparse.Namespace,
    cmin_value: Optional[str] = None,
) -> None:
    cmins = [
        (
            cmin_value
            if cmin_value is not None
            else (args.cmin if args.cmin is not None else "1e-2")
        )
    ]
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
    if getattr(args, "istate", None) is not None:
        text += "istate=%d\n" % int(args.istate)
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
    jobdir: str,
    cmin_value: Optional[str] = None,
) -> Tuple[Dict[str, object], str]:
    os.makedirs(jobdir, exist_ok=True)
    inputfile = os.path.join(jobdir, "input")
    _write_input(system, inputfile, args, cmin_value)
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


def _write_summary(run_dir: str, variant: str, result: Dict[str, object]) -> str:
    path = os.path.join(run_dir, "result.json")
    with open(path, "w") as f:
        json.dump(result, f, indent=2, default=str)
    rows = result.get("rows", [])
    csv_path = os.path.join(run_dir, "result.csv")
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
    p.add_argument(
        "--all-cmins",
        action="store_true",
        help="run every cmin snapshot found in the snapshot directory",
    )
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
    p.add_argument("--istate", type=int, default=None,
                   help="use only this (0-based) root of a multi-root cfgspace snapshot")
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
    if args.all_cmins:
        cfgspace, local_states = None, None
    else:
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

    if args.all_cmins:
        snaps, local_states = _resolve_all_snapshots(args)
        print("=" * 78)
        print(
            "F2M extended local-state (all cmins, %d snapshots): %s (%s)"
            % (len(snaps), system.name, ", ".join(jobs))
        )
        print("  local states = %s" % local_states)
        if getattr(args, "istate", None) is not None:
            print("  istate       = %d (single root)" % int(args.istate))
        print("  FCIDUMP      = %s" % fcidump)
        print("  Fe env       = %s" % (fe_env or "(app default)"))
        print("  workdir      = %s" % workdir)
        print("=" * 78)

        for job in jobs:
            exe = _variant_executable(
                system, job.upper(), args.exe_enpt2 if job == "enpt2" else args.exe_rdm
            )
            all_rows: List[Dict[str, object]] = []
            run_infos: List[Dict[str, object]] = []
            for label, cs in snaps:
                run_dir = os.path.join(workdir, job, label)
                try:
                    result, outfile = _run_variant(
                        job,
                        system,
                        exe,
                        fcidump,
                        cs,
                        local_states,
                        args,
                        env,
                        run_dir,
                        cmin_value=label,
                    )
                except Exception as exc:
                    print("\n--- %s cmin=%s FAILED: %s" % (job, label, exc))
                    run_infos.append({"cmin": label, "cfgspace": cs, "error": str(exc)})
                    continue
                _write_summary(run_dir, job, result)
                for r in result["rows"]:
                    rr = dict(r)
                    rr["cmin"] = label
                    rr["cfgspace"] = cs
                    all_rows.append(rr)
                run_infos.append(
                    {
                        "cmin": label,
                        "cfgspace": cs,
                        "wall": result["wall"],
                        "output": outfile,
                        "nrows": len(result["rows"]),
                    }
                )
                print(
                    "  %-14s %s  wall %.2f s  (%d rows)"
                    % (label, "ok", result["wall"], len(result["rows"]))
                )

            agg_dir = os.path.join(workdir, job)
            os.makedirs(agg_dir, exist_ok=True)
            with open(os.path.join(agg_dir, "all_result.json"), "w") as f:
                json.dump(
                    {"rows": all_rows, "runs": run_infos}, f, indent=2, default=str
                )
            if all_rows:
                with open(
                    os.path.join(agg_dir, "all_result.csv"), "w", newline=""
                ) as f:
                    w = csv.DictWriter(f, fieldnames=list(all_rows[0].keys()))
                    w.writeheader()
                    w.writerows(all_rows)
            print("\n=== %s: all cmins ===" % job)
            if job == "enpt2":
                print(
                    "%12s  %5s  %6s  %9s  %18s  %14s  %18s"
                    % ("cmin", "state", "ncsf", "ncsf_q", "evar", "ept", "etot")
                )
                for r in all_rows:
                    print(
                        "%12s  %5d  %6d  %9d  %18.12f  %14.8e  %18.12f"
                        % (
                            r["cmin"],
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
                    "%12s  %5s  %18s  %18s  %12s"
                    % ("cmin", "state", "RDM2 energy", "CI energy", "diff")
                )
                for r in all_rows:
                    print(
                        "%12s  %5d  %18.12f  %18.12f  %12.2e"
                        % (
                            r["cmin"],
                            r["state"],
                            r["rdm2_energy"],
                            r["ci_energy"],
                            r["diff"],
                        )
                    )
            print("  aggregate: %s" % os.path.join(agg_dir, "all_result.json"))
        return 0

    print("=" * 78)
    print("F2M extended local-state: %s (%s)" % (system.name, ", ".join(jobs)))
    print("  cfgspace     = %s" % cfgspace)
    print("  local states = %s" % local_states)
    if getattr(args, "istate", None) is not None:
        print("  istate       = %d (single root)" % int(args.istate))
    print("  FCIDUMP      = %s" % fcidump)
    print("  Fe env       = %s" % (fe_env or "(app default)"))
    print("  workdir      = %s" % workdir)
    print("=" * 78)

    for job in jobs:
        exe = _variant_executable(
            system, job.upper(), args.exe_enpt2 if job == "enpt2" else args.exe_rdm
        )
        run_dir = os.path.join(workdir, job)
        result, outfile = _run_variant(
            job, system, exe, fcidump, cfgspace, local_states, args, env, run_dir
        )
        summary = _write_summary(run_dir, job, result)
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
