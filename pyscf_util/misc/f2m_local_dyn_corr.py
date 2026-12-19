"""Local dynamic correlation: E0 + sum_I (E_I - E0), with cmin extrapolation.

Scheme (per spin state, multi-root supported)
---------------------------------------------
Given a **base** local-state set ``B`` (applied to every Fe/Mo block) and an
**extra** set ``X`` (the remaining local states), and a list of cmin values:

1. ``E0`` : every block uses ``B`` (one app run with all cmins).
2. ``E_I``: block ``I`` uses ``B + X``, every other block keeps ``B``
   (one app run per block; e.g. 4 Fe -> 4 runs).
3. The local dynamic correlation is approximated by ``E_I - E0``, so

       E_total = E0 + sum_I (E_I - E0) = sum_I E_I - (N_blocks - 1) * E0

4. Every ``E0``/``E_I`` is extrapolated to ``cmin -> 0`` (per state, linear
   least-squares ``E(cmin) = E0 + a*cmin``), and ``E_total`` is built from the
   extrapolated values.  The per-cmin total and its own fit are also written.

Fe/Mo configurations are environment variables (the app has no input-file
keyword): ``FE_VALENCES`` (all Fe blocks), ``FE_VALENCES_FE<n>`` (one Fe block)
and ``MO_VALENCES`` (Mo, FeMoco).  The layered token syntax is used:
``<v>L0`` / ``<v>L1`` / ``<v>L2`` (see docs/fe_local_states.md).

Example (Fe2S2, triplet, 2 Fe blocks, 5 states, 3 cmin values)::

    python -m pyscf_util.misc.f2m_local_dyn_corr \\
        --system fe2s2 --spin 2 --nroots 5 --cmin 1e-2,5e-3,2e-3 \\
        --base "3L0,3L1,3L2" --extra "2L0,2L1,2L2" \\
        --blocks Fe1,Fe2 --workdir /tmp/fe2s2_ldc

Example (Fe4S4):  ``--blocks Fe1,Fe2,Fe3,Fe4`` (default for fe4s4).
Example (FeMoco): ``--blocks Fe1,Fe2,Fe3,Fe4,Fe5,Fe6,Fe7,Mo`` with ``--mo-base``.

Every calculation gets its own sub directory under ``--workdir`` with the
app input, command and captured output (``input``, ``app.cmd``, ``app.out``),
so each step can be inspected at any time::

    <workdir>/E0/     all blocks at the base set
    <workdir>/Fe1/    Fe1 = base + extra
    <workdir>/Fe2/    ...

Command line
------------
Only the options that the per-block dyn-corr scheme can use are defined here
(``--system --spin --nroots --perturbation --cmin --etol --nsegment --base
--extra --mo-base --extra-mo --blocks --fe-env --fcidump --exe --threads
--workdir --timeout --mode --ligand-ext --ligand-spin --init-guess-max
--init-guess-cmin --prune``).  The Fe/Mo pools are driven by
``--base / --extra / --mo-base / --extra-mo``.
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
import sys
import time
from typing import Dict, List, Optional, Sequence, Tuple

from pyscf_util.misc.f2m_cmin_scan import extrapolate as _fit_rows, run_scan
from pyscf_util.misc.f2m_local_state_scan import _locate_executable, system_config

DEFAULT_BLOCKS = {
    "fe2s2": ["Fe1", "Fe2"],
    "fe4s4": ["Fe1", "Fe2", "Fe3", "Fe4"],
    "pn": ["Fe1", "Fe2", "Fe3", "Fe4", "Fe5", "Fe6", "Fe7", "Fe8"],
    "p1+": ["Fe1", "Fe2", "Fe3", "Fe4", "Fe5", "Fe6", "Fe7", "Fe8"],
    "pox": ["Fe1", "Fe2", "Fe3", "Fe4", "Fe5", "Fe6", "Fe7", "Fe8"],
    "femoco": ["Fe1", "Fe2", "Fe3", "Fe4", "Fe5", "Fe6", "Fe7", "Mo"],
}


def union_tokens(base: str, extra: str) -> str:
    """``base`` + ``extra`` without duplicates, order preserved."""
    seen, out = set(), []
    for text in (base, extra):
        for token in (text or "").split(","):
            token = token.strip()
            if token and token not in seen:
                seen.add(token)
                out.append(token)
    return ",".join(out)


def block_env(
    blocks: Sequence[str],
    base: str,
    target: Optional[str],
    extra: str,
    mo_base: Optional[str] = None,
    extra_mo: Optional[str] = None,
) -> Dict[str, str]:
    """Environment for one calculation.

    ``target=None``  -> E0 (every block uses its base set)
    ``target=Fe<n>`` -> Fe block n uses ``base + extra``; the others keep base
    ``target=Mo``    -> Mo uses ``mo_base + extra_mo``; the Fe blocks keep base
    """
    env: Dict[str, str] = {}
    if any(b.startswith("Fe") for b in blocks):
        env["FE_VALENCES"] = base
    if "Mo" in blocks:
        env["MO_VALENCES"] = mo_base or base
    if target is None:
        return env
    if target == "Mo":
        env["MO_VALENCES"] = union_tokens(
            mo_base or base, extra_mo if extra_mo is not None else extra
        )
        return env
    # Fe<n>
    env["FE_VALENCES_%s" % target.upper()] = union_tokens(base, extra)
    return env


def calc_env(
    system,
    blocks: Sequence[str],
    base: str,
    target: Optional[str],
    extra: str,
    mo_base: Optional[str],
    extra_mo: Optional[str],
) -> Dict[str, str]:
    env = os.environ.copy()
    env.update(block_env(blocks, base, target, extra, mo_base, extra_mo))
    return env


def total_energy(e0: float, e_blocks: Sequence[float]) -> float:
    """E0 + sum_I (E_I - E0) = sum_I E_I - (N-1) * E0."""
    n = len(e_blocks)
    return sum(e_blocks) - (n - 1) * e0


def per_cmin_totals(
    rows: Sequence[Dict[str, object]], nblocks: int
) -> List[Dict[str, float]]:
    """Given the concatenated per-cmin rows of all calculations (field *calc*),
    compute the per-cmin total for every state."""
    by_calc: Dict[str, Dict[Tuple[float, int], float]] = {}
    for r in rows:
        by_calc.setdefault(r["calc"], {})[(float(r["cmin"]), int(r["state"]))] = float(
            r["etot"]
        )
    if not by_calc:
        return []
    keys = sorted(by_calc["E0"].keys())
    out = []
    for cmin, state in keys:
        e0 = by_calc["E0"][(cmin, state)]
        es = [by_calc[c][(cmin, state)] for c in by_calc if c != "E0"]
        if len(es) != nblocks:
            continue
        out.append({"cmin": cmin, "state": state, "etot": total_energy(e0, es)})
    return out


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--system", default="fe2s2", choices=sorted(DEFAULT_BLOCKS))
    p.add_argument("--fcidump", default=None)
    p.add_argument("--exe", default=None)
    p.add_argument("--workdir", default=None)
    p.add_argument("--threads", type=int, default=None)
    p.add_argument("--timeout", type=float, default=None)
    p.add_argument("--spin", type=int, default=0, help="2S")
    p.add_argument("--nroots", type=int, default=1)
    p.add_argument("--perturbation", type=int, default=3)
    p.add_argument("--cmin", default="1e-2,5e-3,2e-3,1e-3")
    p.add_argument("--etol", default="1e-6")
    p.add_argument("--nsegment", default=None)
    p.add_argument(
        "--base",
        required=True,
        help="base local-state set (all blocks), layered tokens",
    )
    p.add_argument(
        "--extra",
        default="",
        help="extra local-state set added to ONE block per calculation",
    )
    p.add_argument("--mo-base", default=None, help="base set of the Mo block (FeMoco)")
    p.add_argument(
        "--extra-mo", default=None, help="extra set of the Mo block (default: --extra)"
    )
    p.add_argument(
        "--blocks", default=None, help="comma-separated blocks (default per system)"
    )
    p.add_argument(
        "--fe-env", action="append", default=None, help="extra env NAME=VALUE"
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
    if getattr(args, "vector_following", False) and int(args.nroots) != 1:
        print("[warn] --vector-following tracks a single target state; forcing --nroots 1")
        args.nroots = 1
    blocks = (
        [b.strip() for b in args.blocks.split(",") if b.strip()]
        if args.blocks
        else DEFAULT_BLOCKS[args.system]
    )
    for b in blocks:
        if b != "Mo" and not b.startswith("Fe"):
            raise SystemExit("unknown block %r (use Fe1..FeN or Mo)" % (b,))
    fcidump = (
        os.path.abspath(os.path.expanduser(args.fcidump))
        if args.fcidump
        else system.fcidump
    )
    executable = _locate_executable(system, args.exe)
    cmins = [x.strip() for x in args.cmin.split(",") if x.strip()]
    workdir = os.path.abspath(
        os.path.expanduser(
            args.workdir
            or os.path.join(
                os.getcwd(),
                "f2m_ldc_%s_%s" % (system.key, time.strftime("%Y%m%d_%H%M%S")),
            )
        )
    )
    os.makedirs(workdir, exist_ok=True)

    extra_env = {}
    for item in args.fe_env or []:
        if "=" not in item:
            raise SystemExit("--fe-env expects NAME=VALUE")
        k, v = item.split("=", 1)
        extra_env[
            (
                k
                if k.startswith("FE_VALENCES") or k.startswith("MO_VALENCES")
                else "FE_VALENCES_" + k
            )
        ] = v.strip()

    print("=" * 78)
    print("F2M local dynamic correlation: %s" % system.name)
    print(
        "  spin(2S) = %d   nroots = %d   perturbation = %d"
        % (args.spin, args.nroots, args.perturbation)
    )
    print("  blocks   = %s" % ", ".join(blocks))
    print("  base     = %s" % args.base)
    print("  extra    = %s" % (args.extra or "(none)"))
    if "Mo" in blocks:
        print(
            "  mo-base  = %s   extra-mo = %s"
            % (args.mo_base or "(=base)", args.extra_mo or "(=extra)")
        )
    print("  cmin     = %s" % ", ".join(cmins))
    print("  workdir  = %s" % workdir)
    print("=" * 78)

    def run_one(
        calc: str,
    ) -> Tuple[List[Dict[str, object]], Dict[int, Dict[str, float]]]:
        target = None if calc == "E0" else calc
        extra = (
            ""
            if calc == "E0"
            else (
                args.extra_mo
                if target == "Mo" and args.extra_mo is not None
                else args.extra
            )
        )
        env = calc_env(
            system, blocks, args.base, target, extra or "", args.mo_base, args.extra_mo
        )
        env.update(extra_env)
        if args.threads:
            env["OMP_NUM_THREADS"] = str(int(args.threads))
        subdir = os.path.join(workdir, calc)
        print("  files: %s/{input,app.cmd,app.out}" % subdir)
        rows, _ = run_scan(
            system,
            executable,
            fcidump,
            args.spin,
            args.nroots,
            cmins,
            args.etol,
            args.perturbation,
            subdir,
            env,
            nsegment=args.nsegment,
            timeout=args.timeout,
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
        for r in rows:
            r["calc"] = calc
        fits = _fit_rows(rows, args.nroots)
        return rows, fits

    all_rows: List[Dict[str, object]] = []
    fits: Dict[str, Dict[int, Dict[str, float]]] = {}

    print("\n--- E0 (all blocks at base) ---")
    rows, f = run_one("E0")
    all_rows += rows
    fits["E0"] = f
    for k in range(args.nroots):
        print("  state %d: E0 = %.12f" % (k, f[k]["e0"]))

    for b in blocks:
        print("\n--- E_%s (%s + extra) ---" % (b, b))
        rows, f = run_one(b)
        all_rows += rows
        fits[b] = f
        for k in range(args.nroots):
            print(
                "  state %d: E_%s = %.12f  (dE = %.12e)"
                % (k, b, f[k]["e0"], f[k]["e0"] - fits["E0"][k]["e0"])
            )

    totals = {}
    print("\n=== E_total = E0 + sum_I (E_I - E0) ===")
    for k in range(args.nroots):
        e0 = fits["E0"][k]["e0"]
        es = [fits[b][k]["e0"] for b in blocks]
        totals[k] = total_energy(e0, es)
        print("  state %d: E_total = %.12f" % (k, totals[k]))

    # per-cmin total and its own fit
    pc = per_cmin_totals(all_rows, len(blocks))
    pc_fits = _fit_rows(pc, args.nroots) if pc else {}
    if pc_fits:
        print("\n=== per-cmin total (raw) and its extrapolation ===")
        for k in range(args.nroots):
            print(
                "  state %d: E_total(0) = %.12f   a = %.6e"
                % (k, pc_fits[k]["e0"], pc_fits[k]["slope"])
            )

    # write outputs
    with open(os.path.join(workdir, "ldc_rows.csv"), "w", newline="") as fh:
        w = csv.DictWriter(
            fh,
            fieldnames=[
                "calc",
                "cmin",
                "state",
                "ncsf",
                "ncsf_q",
                "evar",
                "ept",
                "etot",
            ],
        )
        w.writeheader()
        for r in all_rows:
            w.writerow({k: r.get(k) for k in w.fieldnames})
    summary = {
        "system": system.key,
        "spin": args.spin,
        "nroots": args.nroots,
        "blocks": blocks,
        "base": args.base,
        "extra": args.extra,
        "cmin": cmins,
        "fits": {c: {str(k): v for k, v in f.items()} for c, f in fits.items()},
        "total": {str(k): v for k, v in totals.items()},
        "per_cmin_total_fit": {str(k): v for k, v in pc_fits.items()},
    }
    with open(os.path.join(workdir, "ldc_summary.json"), "w") as fh:
        json.dump(summary, fh, indent=2)
    print(
        "\nwritten: %s, %s"
        % (
            os.path.join(workdir, "ldc_rows.csv"),
            os.path.join(workdir, "ldc_summary.json"),
        )
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
