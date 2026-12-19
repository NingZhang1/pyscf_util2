"""Fixed-spin / fixed-nstates F2M_iCIPT2 cmin scan in ONE app run.

The F2M_iCIPT2 app accepts ``cmin=<v1> <v2> ...`` and (after the per-cmin
ENPT2 change) prints for every cmin and every state a machine-readable line::

    [SCAN] cmin = 1.0000000000e-02  state = 0  ncsf = 509  ncsf_q = 406214  evar = ...  ept = ...  etot = ...

``evar`` is the variational CI energy, ``ept`` the ENPT2 correction and
``etot = evar + ept``; ``ncsf`` is the P-space size and ``ncsf_q`` the number
of Q CSFs used by ENPT2.

This module runs the app ONCE with the full cmin list, parses all ``[SCAN]``
lines, writes a CSV/JSON table and (optionally) extrapolates ``E0`` per state
with a linear least-squares fit ``etot(cmin) = E0 + a*cmin``.

The app is started with the work directory as cwd and its stdout/stderr are
streamed into files there (no ``subprocess.PIPE`` capture), so the run can be
inspected at any time::

    <workdir>/input      the app input file
    <workdir>/app.cmd    the exact command line
    <workdir>/app.out    the app stdout + stderr
    <workdir>/cmin_scan.csv / cmin_scan.json   the parsed results

Example (Fe2S2 triplet, 5 states, ENPT2, two different Fe configurations)::

    python -m pyscf_util.misc.f2m_cmin_scan \\
        --system fe2s2 --spin 2 --nroots 5 --perturbation 3 \\
        --cmin 1e-2,5e-3,2e-3,1e-3 \\
        --fe1 "3L0,3L1" --fe2 "3L0,3L1,3L2" \\
        --workdir /tmp/fe2s2_triplet_scan

Fe configurations are environment variables read by the app (there is no
input-file keyword for them): ``FE_VALENCES`` (all Fe blocks) and
``FE_VALENCES_FE<n>`` (per block; see ``--fe1 .. --fe8``, ``--mo-valences``,
``--fe-env``).  The PCluster/FeMoco presets are supported too (they add the
``fe_config init_guess_max prune init_guess_cmin`` argv).

Command line
------------
Only the options that this one-run cmin scan can use are defined here
(``--system --spin --nroots --perturbation --cmin --etol --nsegment
--fe-valences --fe1..--fe8 --mo-valences --fe-env --fcidump --exe
--threads --workdir --timeout --mode --ligand-ext --ligand-spin
--init-guess-max --init-guess-cmin --prune``).
"""

from __future__ import annotations

import os as _os
import sys as _sys

# Make ``python3 <this file>.py`` work from any directory: the package root
# (the directory that contains ``pyscf_util/``) has to be importable.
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

from pyscf_util.misc.f2m_local_state_scan import (
    System,
    _locate_executable,
    build_command,
    system_config,
)

SCAN_RE = re.compile(
    r"\[SCAN\]\s+cmin\s*=\s*([-+0-9.eE]+)\s+state\s*=\s*(\d+)\s+"
    r"ncsf\s*=\s*(\d+)\s+ncsf_q\s*=\s*(\d+)\s+"
    r"evar\s*=\s*([-+0-9.eE]+)\s+ept\s*=\s*([-+0-9.eE]+)\s+etot\s*=\s*([-+0-9.eE]+)"
)


def build_input_text(
    system: System,
    spin: int,
    nroots: int,
    cmins: Sequence[str],
    etol: str,
    perturbation: int,
    nsegment: Optional[str] = None,
    vector_following: bool = False,
    istate: int = 0,
    nbuf0: Optional[int] = None,
    davidson: Optional[int] = None,
) -> str:
    task = "%d 0 %d %s" % (spin, nroots, " ".join(["1"] * nroots))
    lines = [
        "cmin=%s" % " ".join(cmins),
        "etol=%s" % etol,
        "nsegment=%s" % (nsegment or system.nsegment),
        "nvalelec=2",
        "rotatemo=0",
        "inputcfg=3",
        "davidson=%d" % (0 if davidson is None else int(davidson)),
        "selection=1",
        "dumprdm=0",
        "relative=0",
        "perturbation=%d" % int(perturbation),
        "task=%s" % task,
        "print=11",
        "spin=%.1f" % (spin / 2.0),
        "nstates=%d" % nroots,
    ]
    if vector_following:
        lines.append("vector_following=1")
        lines.append("istate=%d" % int(istate))
    if nbuf0 is not None:
        lines.append("nbuf0=%d" % int(nbuf0))
    return "\n".join(lines) + "\n"


def parse_scan_output(text: str) -> List[Dict[str, object]]:
    """Parse every ``[SCAN]`` line into ``{cmin, state, ncsf, ncsf_q, evar, ept, etot}``."""
    rows: List[Dict[str, object]] = []
    for m in SCAN_RE.finditer(text):
        rows.append(
            {
                "cmin": float(m.group(1)),
                "state": int(m.group(2)),
                "ncsf": int(m.group(3)),
                "ncsf_q": int(m.group(4)),
                "evar": float(m.group(5)),
                "ept": float(m.group(6)),
                "etot": float(m.group(7)),
            }
        )
    return rows


def _parse_fe_env(args: argparse.Namespace) -> Dict[str, str]:
    env: Dict[str, str] = {}
    for i in range(1, 9):
        value = getattr(args, "fe%d" % i, None)
        if value:
            env["FE_VALENCES_FE%d" % i] = value
    if getattr(args, "mo_valences", None):
        env["MO_VALENCES"] = args.mo_valences
    for item in args.fe_env or []:
        if "=" not in item:
            raise SystemExit("--fe-env expects NAME=VALUE (got %r)" % (item,))
        key, value = item.split("=", 1)
        key = key.strip()
        if not key.startswith("FE_VALENCES"):
            key = "FE_VALENCES_" + key
        env[key] = value.strip()
    return env


def make_env(args: argparse.Namespace, fe_env: Dict[str, str]) -> Dict[str, str]:
    env = os.environ.copy()
    if args.threads:
        env["OMP_NUM_THREADS"] = str(int(args.threads))
    if args.fe_valences:
        env["FE_VALENCES"] = args.fe_valences
    for key, value in fe_env.items():
        env[key] = value
    return env


def run_scan(
    system: System,
    executable: str,
    fcidump: str,
    spin: int,
    nroots: int,
    cmins: Sequence[str],
    etol: str,
    perturbation: int,
    workdir: str,
    env: Dict[str, str],
    nsegment: Optional[str] = None,
    timeout: Optional[float] = None,
    init_guess_max: int = 0,
    init_guess_cmin: float = 0.0,
    prune: int = 1,
    vector_following: bool = False,
    istate: int = 0,
    nbuf0: Optional[int] = None,
    davidson: Optional[int] = None,
    init_cfgspace: Optional[str] = None,
    init_local_states: Optional[str] = None,
) -> Tuple[List[Dict[str, object]], str]:
    """Run the app once with all cmins and return the parsed ``[SCAN]`` rows."""
    # cwd is set to the work directory below, so the input path must not stay
    # relative to the caller's directory.
    workdir = os.path.abspath(os.path.expanduser(str(workdir)))
    os.makedirs(workdir, exist_ok=True)
    inputfile = os.path.join(workdir, "input")
    with open(inputfile, "w") as f:
        f.write(
            build_input_text(
                system,
                spin,
                nroots,
                cmins,
                etol,
                perturbation,
                nsegment,
                vector_following=vector_following,
                istate=istate,
                nbuf0=nbuf0,
                davidson=davidson,
            )
        )
    cmd = build_command(
        system,
        executable,
        inputfile,
        fcidump,
        init_guess_max=init_guess_max,
        init_guess_cmin=init_guess_cmin,
        prune=prune,
        init_cfgspace=init_cfgspace,
        init_local_states=init_local_states,
    )
    # The app output is streamed straight into a file in the work directory
    # (not captured through subprocess.PIPE), so it can be inspected while the
    # calculation is still running and survives a crash or a timeout.
    #   <workdir>/input     the app input file
    #   <workdir>/app.cmd   the exact command line
    #   <workdir>/app.out   the app stdout + stderr
    outfile = os.path.join(workdir, "app.out")
    cmdfile = os.path.join(workdir, "app.cmd")
    with open(cmdfile, "w") as f:
        f.write(" ".join(cmd) + "\n")
    try:
        with open(outfile, "w") as out:
            proc = subprocess.run(
                cmd,
                cwd=workdir,
                env=env,
                stdout=out,
                stderr=subprocess.STDOUT,
                text=True,
                timeout=timeout,
            )
    except subprocess.TimeoutExpired:
        raise RuntimeError(
            "F2M_iCIPT2 timed out after %s s; partial output kept in %s"
            % (timeout, outfile)
        )
    text = open(outfile, errors="replace").read()
    rows = parse_scan_output(text)
    if proc.returncode != 0:
        tail = "\n".join(text.splitlines()[-15:])
        raise RuntimeError(
            "F2M_iCIPT2 failed (rc=%d); last lines:\n%s\n(full output: %s)"
            % (proc.returncode, tail, outfile)
        )
    if not rows:
        raise RuntimeError("no [SCAN] line found in %s" % outfile)
    return rows, outfile


def extrapolate(
    rows: Sequence[Dict[str, object]], nroots: int
) -> Dict[int, Dict[str, float]]:
    """Linear least-squares ``etot = e0 + a*cmin`` for each state."""
    out: Dict[int, Dict[str, float]] = {}
    for k in range(nroots):
        xs = [float(r["cmin"]) for r in rows if int(r["state"]) == k]
        ys = [float(r["etot"]) for r in rows if int(r["state"]) == k]
        if len(xs) < 2:
            out[k] = {
                "e0": ys[0] if ys else float("nan"),
                "slope": float("nan"),
                "n_points": len(xs),
            }
            continue
        xm = sum(xs) / len(xs)
        ym = sum(ys) / len(ys)
        den = sum((x - xm) ** 2 for x in xs)
        slope = (sum((x - xm) * (y - ym) for x, y in zip(xs, ys)) / den) if den else 0.0
        out[k] = {"e0": ym - slope * xm, "slope": slope, "n_points": len(xs)}
    return out


def _write_outputs(workdir: str, rows, fits, system, args, fe_env) -> Tuple[str, str]:
    csv_path = os.path.join(workdir, "cmin_scan.csv")
    json_path = os.path.join(workdir, "cmin_scan.json")
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(
            f, fieldnames=["cmin", "state", "ncsf", "ncsf_q", "evar", "ept", "etot"]
        )
        w.writeheader()
        w.writerows(rows)
    with open(json_path, "w") as f:
        json.dump(
            {
                "system": system.key,
                "spin": args.spin,
                "nroots": args.nroots,
                "perturbation": args.perturbation,
                "fe_env": fe_env,
                "rows": rows,
                "fits": {str(k): v for k, v in fits.items()},
            },
            f,
            indent=2,
        )
    return csv_path, json_path


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--system",
        default="fe2s2",
        choices=["fe2s2", "fe4s4", "pn", "p1+", "pox", "femoco"],
    )
    p.add_argument("--fcidump", default=None)
    p.add_argument("--exe", default=None)
    p.add_argument("--workdir", default=None)
    p.add_argument("--threads", type=int, default=None)
    p.add_argument("--timeout", type=float, default=None)
    p.add_argument("--spin", type=int, default=0, help="2S (0 = singlet, 2 = triplet)")
    p.add_argument("--nroots", type=int, default=1)
    p.add_argument(
        "--perturbation",
        type=int,
        default=3,
        help="input keyword 'perturbation' (0 = off, 3 = ext_ENPT2)",
    )
    p.add_argument(
        "--cmin",
        default="1e-2,5e-3,2e-3,1e-3",
        help="comma-separated cmin values (one app run)",
    )
    p.add_argument("--etol", default="1e-6")
    p.add_argument(
        "--nsegment", default=None, help="override the system 'nsegment' keyword"
    )
    p.add_argument("--fe-valences", default=None, help="FE_VALENCES (all Fe blocks)")
    for i in range(1, 9):
        p.add_argument("--fe%d" % i, default=None, help="FE_VALENCES_FE%d" % i)
    p.add_argument("--mo-valences", default=None, help="MO_VALENCES (Mo block, FeMoco)")
    p.add_argument(
        "--fe-env",
        action="append",
        default=None,
        help="extra FE_VALENCES_*/MO_VALENCES (NAME=VALUE)",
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
        "--vector-following",
        action="store_true",
        help="input keyword vector_following=1 (track one excited state)",
    )
    p.add_argument(
        "--istate",
        type=int,
        default=0,
        help="0-based target state for vector following",
    )
    p.add_argument(
        "--nbuf0",
        type=int,
        default=None,
        help="vector-following basis size (input keyword nbuf0)",
    )
    p.add_argument(
        "--davidson",
        type=int,
        default=None,
        choices=(0, 1, 2),
        help="diagonalization driver: 0=LOBPCG, 1=Davidson, 2=iVI",
    )
    p.add_argument(
        "--init-cfgspace",
        default=None,
        help="initial cfgspace snapshot for vector following",
    )
    p.add_argument(
        "--init-local-states",
        default=None,
        help="local-state snapshot matching --init-cfgspace",
    )
    p.add_argument("--mode", type=int, default=None, help="override mode (default 3)")
    p.add_argument(
        "--ligand-ext", type=int, default=None, help="override mx_ligand_ext_level"
    )
    p.add_argument(
        "--ligand-spin", type=int, default=None, help="override mx_ligand_spintwo"
    )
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
    fcidump = (
        os.path.abspath(os.path.expanduser(args.fcidump))
        if args.fcidump
        else system.fcidump
    )
    executable = _locate_executable(system, args.exe)
    workdir = args.workdir or os.path.join(
        os.getcwd(), "f2m_cmin_%s_%s" % (system.key, time.strftime("%Y%m%d_%H%M%S"))
    )
    if getattr(args, "vector_following", False) and int(args.nroots) != 1:
        print("[warn] --vector-following tracks a single target state; forcing --nroots 1")
        args.nroots = 1
    cmins = [x.strip() for x in args.cmin.split(",") if x.strip()]
    fe_env = _parse_fe_env(args)
    env = make_env(args, fe_env)

    print("=" * 78)
    print("F2M_iCIPT2 cmin scan (one run): %s" % system.name)
    print(
        "  spin(2S) = %d   nroots = %d   perturbation = %d"
        % (args.spin, args.nroots, args.perturbation)
    )
    print("  cmin     = %s" % ", ".join(cmins))
    print("  FE env   = %s" % (fe_env or "(app default)"))
    print("  workdir  = %s" % workdir)
    print("=" * 78)

    rows, outfile = run_scan(
        system,
        executable,
        fcidump,
        args.spin,
        args.nroots,
        cmins,
        args.etol,
        args.perturbation,
        workdir,
        env,
        args.nsegment,
        args.timeout,
        init_guess_max=args.init_guess_max,
        init_guess_cmin=args.init_guess_cmin,
        prune=args.prune,
        vector_following=args.vector_following,
        istate=args.istate,
        nbuf0=args.nbuf0,
        davidson=args.davidson,
        init_cfgspace=args.init_cfgspace,
        init_local_states=args.init_local_states,
    )
    fits = extrapolate(rows, args.nroots)
    csv_path, json_path = _write_outputs(workdir, rows, fits, system, args, fe_env)

    print(
        "\n%8s  %5s  %6s  %9s  %18s  %16s  %18s"
        % ("cmin", "state", "ncsf", "ncsf_q", "evar", "ept", "etot")
    )
    for r in rows:
        print(
            "%8.3e  %5d  %6d  %9d  %18.12f  %16.9e  %18.12f"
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

    print("\n=== linear extrapolation etot(cmin) = E0 + a*cmin ===")
    for k in range(args.nroots):
        f = fits[k]
        print(
            "  state %d: E0 = %.12f   a = %.6e   (%d points)"
            % (k, f["e0"], f["slope"], f["n_points"])
        )
    print("\nwritten: %s\n         %s\napp output: %s" % (csv_path, json_path, outfile))
    return 0


if __name__ == "__main__":
    sys.exit(main())
