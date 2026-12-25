"""Computes and plots the periodic-orbit bifurcation diagram of the classical kicked top.

All periodic-orbit finding and stability analysis (monodromy trace Tr(DF^p)) is
computed by the Fortran executable `build/kicked_top_bifurcation`; Python writes
the namelist, runs the Fortran code, reads `bifurcation.dat`, and plots the
stable (solid) and unstable (dashed) branches for periods 1, 2 and 4.
"""

import argparse
from pathlib import Path
import re
import subprocess

import matplotlib
import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent

PERIOD_STYLES = {
    1: ("C0", "period 1"),
    2: ("C1", "period 2"),
    4: ("C2", "period 4"),
}


def ensure_executable(exe_path):
    """Builds build/kicked_top_bifurcation via Make if the executable does not exist."""
    exe_path = Path(exe_path)
    if exe_path.exists():
        return exe_path
    rel = exe_path.resolve().relative_to(REPO_ROOT)
    subprocess.run(["make", str(rel)], cwd=REPO_ROOT, check=True)
    return exe_path


def write_namelist(nml_path, out_dir, h, k_min, k_max, n_k, n_theta, n_phi):
    """Writes a bifurcation namelist file."""
    escaped_dir = str(out_dir).replace("'", "''")
    nml_path.write_text(
        f"&bifurcation\n"
        f"  h       = {h:.16f}\n"
        f"  k_min   = {k_min:.16f}\n"
        f"  k_max   = {k_max:.16f}\n"
        f"  n_k     = {n_k}\n"
        f"  n_theta = {n_theta}\n"
        f"  n_phi   = {n_phi}\n"
        f"/\n"
        f"&output\n"
        f"  out_dir = '{escaped_dir}'\n"
        f"/\n"
    )


def parse_header(dat_path):
    """Reads '# h = ..., k = ... .. ...' from bifurcation.dat."""
    with dat_path.open() as f:
        header = f.readline().strip()
    m = re.search(
        r"h\s*=\s*([^\s,]+)\s*,\s*k\s*=\s*([^\s,]+)\s*\.\.\s*([^\s,]+)", header
    )
    if not m:
        raise ValueError(f"cannot parse header in {dat_path}: {header!r}")
    return float(m.group(1)), float(m.group(2)), float(m.group(3))


def validate_cached(dat_path, h, k_min, k_max):
    """Checks that cached bifurcation.dat matches the requested (h, k_min, k_max)."""
    if not dat_path.exists():
        raise SystemExit(f"Missing cached file {dat_path}; rerun without --skip-compute.")
    h_f, kmin_f, kmax_f = parse_header(dat_path)
    if not (
        np.isclose(h_f, h, atol=1e-5, rtol=0)
        and np.isclose(kmin_f, k_min, atol=1e-5, rtol=0)
        and np.isclose(kmax_f, k_max, atol=1e-5, rtol=0)
    ):
        raise SystemExit(
            f"Cached {dat_path} has h={h_f:.6f}, k={kmin_f:.6f}..{kmax_f:.6f}, "
            f"expected h={h:.6f}, k={k_min:.6f}..{k_max:.6f}; "
            f"rerun without --skip-compute or pass matching --h/--k-min/--k-max."
        )


def format_h(h):
    if np.isclose(h, np.pi / 2):
        return r"\pi/2"
    if np.isclose(h, np.pi):
        return r"\pi"
    return f"{h:.4g}"


def build_polylines(rows, y_col, max_sphere_step=0.12, wrap_y=False, skip_poles=False):
    """Chains consecutive k-slices into continuous polylines for one (period, stable) group.

    Matches points between adjacent k values by nearest Euclidean distance on S^2
    (columns 5, 6, 4 = X, Y, Z) so solid and dashed lines render cleanly along branches.
    """
    if skip_poles and len(rows) > 0:
        rows = rows[np.abs(rows[:, 4]) < 1.0 - 1e-6]
    if len(rows) == 0:
        return []

    ks, idx = np.unique(rows[:, 0], return_index=True)
    if len(ks) < 2:
        return []

    slices = np.split(rows, idx[1:])
    dk_typ = np.median(np.diff(ks))

    # Active polylines keyed by point index in the current slice.
    finished = []
    active = {i: [(slices[0][i, 0], slices[0][i, y_col])] for i in range(len(slices[0]))}

    for s0, s1 in zip(slices[:-1], slices[1:]):
        if s1[0, 0] - s0[0, 0] > 2.5 * dk_typ:
            for line in active.values():
                if len(line) >= 2:
                    finished.append(line)
            active = {j: [(s1[j, 0], s1[j, y_col])] for j in range(len(s1))}
            continue

        xyz0 = s0[:, [5, 6, 4]]
        xyz1 = s1[:, [5, 6, 4]]
        dists = np.linalg.norm(xyz0[:, None, :] - xyz1[None, :, :], axis=2)

        # Greedy 1-to-1 matching by shortest distance on S^2
        pairs = []
        for i in range(len(s0)):
            j = int(np.argmin(dists[i]))
            d = float(dists[i, j])
            if d <= max_sphere_step:
                pairs.append((d, i, j))
        pairs.sort()

        used_i, used_j = set(), set()
        next_active = {}
        for _, i, j in pairs:
            if i in used_i or j in used_j:
                continue
            y0, y1 = s0[i, y_col], s1[j, y_col]
            if wrap_y and abs(y1 - y0) > np.pi:
                continue
            used_i.add(i)
            used_j.add(j)
            line = active[i]
            line.append((s1[j, 0], y1))
            next_active[j] = line

        for i, line in active.items():
            if i not in used_i and len(line) >= 2:
                finished.append(line)

        for j in range(len(s1)):
            if j not in used_j:
                next_active[j] = [(s1[j, 0], s1[j, y_col])]

        active = next_active

    for line in active.values():
        if len(line) >= 2:
            finished.append(line)

    return finished


def plot_bifurcation(dat_path, h, k_min, k_max, out_path, dpi, show):
    """Reads bifurcation.dat and plots Z vs k and phi vs k."""
    if not show:
        matplotlib.use("Agg")
    from matplotlib.collections import LineCollection
    from matplotlib.lines import Line2D
    import matplotlib.pyplot as plt

    data = np.loadtxt(dat_path, ndmin=2)
    h_label = format_h(h)

    fig, (ax_z, ax_phi) = plt.subplots(
        2, 1, figsize=(9, 6.8), sharex=True, constrained_layout=True
    )

    # Draw period 4 first, then period 2, then period 1 on top so primary branches stay crisp.
    for period in (4, 2, 1):
        color, _ = PERIOD_STYLES[period]
        for stable, ls, lw, alpha in ((0, "--", 1.0, 0.7), (1, "-", 1.6, 0.95)):
            mask = (data[:, 1] == period) & (data[:, 2] == stable)
            sub = data[mask]
            if len(sub) == 0:
                continue
            lines_z = build_polylines(sub, y_col=4, wrap_y=False, skip_poles=False)
            lines_phi = build_polylines(sub, y_col=3, wrap_y=True, skip_poles=True)
            if lines_z:
                ax_z.add_collection(
                    LineCollection(lines_z, colors=color, linestyles=ls, linewidths=lw, alpha=alpha)
                )
            if lines_phi:
                ax_phi.add_collection(
                    LineCollection(lines_phi, colors=color, linestyles=ls, linewidths=lw, alpha=alpha)
                )

    ax_z.set_xlim(k_min, k_max)
    ax_z.set_ylim(-1.05, 1.05)
    ax_z.set_ylabel(r"$Z = \cos\theta$")
    ax_z.set_title(rf"Classical kicked top periodic-orbit bifurcation diagram ($h = {h_label}$)")

    ax_phi.set_ylim(-np.pi, np.pi)
    ax_phi.set_yticks(
        [-np.pi, -np.pi / 2, 0, np.pi / 2, np.pi],
        [r"$-\pi$", r"$-\pi/2$", "0", r"$\pi/2$", r"$\pi$"],
    )
    ax_phi.set_ylabel(r"$\phi$")
    ax_phi.set_xlabel(r"$k$")

    handles = [
        Line2D([0], [0], color=color, lw=1.6, ls="-", label=label)
        for _, (color, label) in PERIOD_STYLES.items()
    ] + [
        Line2D([0], [0], color="0.25", lw=1.6, ls="-", label=r"stable ($|\mathrm{Tr}\,M| < 2$)"),
        Line2D([0], [0], color="0.25", lw=1.1, ls="--", label=r"unstable ($|\mathrm{Tr}\,M| > 2$)"),
    ]
    ax_z.legend(handles=handles, loc="upper right", ncol=2, fontsize=9, framealpha=0.9)

    if out_path is not None:
        out_path = Path(out_path)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(out_path, dpi=dpi)

    if show:
        plt.show()
    else:
        plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--h", type=float, default=np.pi / 2, help="kick angle h in radians (default: pi/2)")
    parser.add_argument("--k-min", type=float, default=0.0, help="starting torsion k (default: 0.0)")
    parser.add_argument("--k-max", type=float, default=7.0, help="ending torsion k (default: 7.0)")
    parser.add_argument("--n-k", type=int, default=351, help="number of k values (default: 351)")
    parser.add_argument("--n-theta", type=int, default=16, help="seed grid points in Z (default: 16)")
    parser.add_argument("--n-phi", type=int, default=16, help="seed grid points in phi (default: 16)")
    parser.add_argument("--dpi", type=int, default=200, help="figure DPI (default: 200)")
    parser.add_argument(
        "--out",
        default="output/bifurcation.png",
        help="output figure path (default: output/bifurcation.png)",
    )
    parser.add_argument(
        "--work-dir",
        default="output/bifurcation",
        help="directory for namelist and bifurcation.dat (default: output/bifurcation)",
    )
    parser.add_argument(
        "--exe",
        default=str(REPO_ROOT / "build" / "kicked_top_bifurcation"),
        help="path to Fortran executable (default: build/kicked_top_bifurcation)",
    )
    parser.add_argument(
        "--skip-compute",
        action="store_true",
        help="reuse existing bifurcation.dat in --work-dir",
    )
    parser.add_argument("--show", action="store_true", help="display the figure interactively")
    args = parser.parse_args()

    work_dir = Path(args.work_dir)
    dat_path = work_dir / "bifurcation.dat"

    if args.skip_compute:
        validate_cached(dat_path, args.h, args.k_min, args.k_max)
    else:
        exe = ensure_executable(args.exe)
        work_dir.mkdir(parents=True, exist_ok=True)
        nml_path = work_dir / "config_bifurcation.nml"
        write_namelist(
            nml_path, work_dir, args.h, args.k_min, args.k_max, args.n_k, args.n_theta, args.n_phi
        )
        subprocess.run([str(exe), str(nml_path)], check=True)

    plot_bifurcation(dat_path, args.h, args.k_min, args.k_max, args.out, args.dpi, args.show)
    print(f"Saved {args.out}")


if __name__ == "__main__":
    main()
