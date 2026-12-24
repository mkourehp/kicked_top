"""Computes and animates the classical kicked top Poincare section from integrable to chaotic.

All phase-space evolution is computed by the Fortran executable `build/kicked_top`;
Python writes a namelist per frame, runs the Fortran code, reads `phase_space.dat`,
and renders the animation.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import re
import subprocess

import matplotlib
import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent


def ensure_executable(exe_path):
    """Builds build/kicked_top via Make if the executable does not exist."""
    exe_path = Path(exe_path)
    if exe_path.exists():
        return exe_path
    rel = exe_path.resolve().relative_to(REPO_ROOT)
    subprocess.run(["make", str(rel)], cwd=REPO_ROOT, check=True)
    return exe_path


def write_namelist(nml_path, out_dir, h, k, n_theta, n_phi, n_kicks):
    """Writes a classical kicked top namelist for one k value."""
    escaped_dir = str(out_dir).replace("'", "''")
    nml_path.write_text(
        f"&system\n"
        f"  h = {h:.16f}\n"
        f"  k = {k:.16f}\n"
        f"/\n"
        f"&simulation\n"
        f"  n_kicks = {n_kicks}\n"
        f"  n_transient = 0\n"
        f"  save_every = 1\n"
        f"/\n"
        f"&initial\n"
        f"  mode = 'grid'\n"
        f"  n_theta = {n_theta}\n"
        f"  n_phi = {n_phi}\n"
        f"/\n"
        f"&output\n"
        f"  out_dir = '{escaped_dir}'\n"
        f"/\n"
        f"&lyapunov\n"
        f"  enabled = .false.\n"
        f"/\n"
    )


def compute_frames(exe_path, work_dir, h, k_values, n_theta, n_phi, n_kicks, workers):
    """Runs the Fortran kicked_top executable for each k value and returns frame dirs."""
    work_dir = Path(work_dir)
    work_dir.mkdir(parents=True, exist_ok=True)
    frame_dirs = [work_dir / f"frame_{i:04d}" for i in range(len(k_values))]

    env = os.environ.copy()
    if workers > 1:
        env["OMP_NUM_THREADS"] = "1"

    def run_one(args):
        i, k = args
        fdir = frame_dirs[i]
        fdir.mkdir(parents=True, exist_ok=True)
        nml_path = fdir / "config.nml"
        write_namelist(nml_path, fdir, h, k, n_theta, n_phi, n_kicks)
        subprocess.run(
            [str(exe_path), str(nml_path)],
            check=True,
            stdout=subprocess.DEVNULL,
            env=env,
        )

    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(run_one, enumerate(k_values)))

    return frame_dirs


def parse_header_hk(phase_space_path):
    """Reads the '# h = ..., k = ...' header written by Fortran io_mod."""
    with phase_space_path.open() as f:
        header = f.readline().strip()
    m = re.search(r"h\s*=\s*([^\s,]+)\s*,\s*k\s*=\s*([^\s,]+)", header)
    if not m:
        raise ValueError(f"cannot parse h, k header in {phase_space_path}: {header!r}")
    return float(m.group(1)), float(m.group(2))


def validate_cached_frames(frame_dirs, h, k_values):
    """Ensures cached phase_space.dat files match the requested (h, k) sweep."""
    for fdir, k_req in zip(frame_dirs, k_values):
        ps_path = fdir / "phase_space.dat"
        if not ps_path.exists():
            raise SystemExit(
                f"Missing cached frame {ps_path}; rerun without --skip-compute."
            )
        h_file, k_file = parse_header_hk(ps_path)
        if not (np.isclose(h_file, h, atol=1e-5, rtol=0) and np.isclose(k_file, k_req, atol=1e-5, rtol=0)):
            raise SystemExit(
                f"Cached frame {ps_path} has h={h_file:.6f}, k={k_file:.6f}, "
                f"expected h={h:.6f}, k={k_req:.6f}; rerun without --skip-compute "
                f"or pass matching --h/--k-min/--k-max/--n-frames."
            )


def format_h(h):
    if np.isclose(h, np.pi / 2):
        return r"\pi/2"
    if np.isclose(h, np.pi):
        return r"\pi"
    return f"{h:.4g}"


def animate_poincare(frame_dirs, h, k_values, n_orbits, out_path, fps, dpi, show):
    """Reads phase_space.dat from each frame directory and builds the animation."""
    if not show:
        matplotlib.use("Agg")
    import matplotlib.animation as animation
    import matplotlib.pyplot as plt

    h_label = format_h(h)
    first = np.loadtxt(frame_dirs[0] / "phase_space.dat", usecols=(0, 2, 3))

    fig, ax = plt.subplots(figsize=(8, 5))
    sc = ax.scatter(
        first[:, 1],
        first[:, 2],
        c=first[:, 0],
        s=0.35,
        cmap="turbo",
        vmin=1,
        vmax=n_orbits,
        edgecolors="none",
        rasterized=True,
    )
    ax.set_xlim(-np.pi, np.pi)
    ax.set_ylim(-1, 1)
    ax.set_xticks(
        [-np.pi, -np.pi / 2, 0, np.pi / 2, np.pi],
        [r"$-\pi$", r"$-\pi/2$", "0", r"$\pi/2$", r"$\pi$"],
    )
    ax.set_xlabel(r"$\phi$")
    ax.set_ylabel(r"$Z = \cos\theta$")
    title = ax.set_title(
        rf"Classical kicked top Poincaré section ($h = {h_label}$, $k = {k_values[0]:.2f}$)"
    )
    fig.tight_layout()

    def update(i):
        data = np.loadtxt(frame_dirs[i] / "phase_space.dat", usecols=(0, 2, 3))
        sc.set_offsets(data[:, 1:3])
        sc.set_array(data[:, 0])
        title.set_text(
            rf"Classical kicked top Poincaré section ($h = {h_label}$, $k = {k_values[i]:.2f}$)"
        )
        return (sc, title)

    anim = animation.FuncAnimation(
        fig,
        update,
        frames=len(frame_dirs),
        interval=1000 / fps,
        blit=False,
    )

    if out_path is not None:
        out_path = Path(out_path)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        suffix = out_path.suffix.lower()
        if suffix == ".gif":
            writer = animation.PillowWriter(fps=fps)
        else:
            writer = animation.FFMpegWriter(
                fps=fps,
                codec="libx264",
                extra_args=[
                    "-vf",
                    "pad=ceil(iw/2)*2:ceil(ih/2)*2:color=white",
                    "-pix_fmt",
                    "yuv420p",
                ],
            )
        anim.save(out_path, writer=writer, dpi=dpi)

    if show:
        plt.show()
    else:
        plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--h", type=float, default=np.pi / 2, help="kick angle h in radians (default: pi/2)")
    parser.add_argument("--k-min", type=float, default=0.0, help="starting torsion k (integrable, default: 0.0)")
    parser.add_argument("--k-max", type=float, default=7.0, help="ending torsion k (fully chaotic, default: 7.0)")
    parser.add_argument("--n-frames", type=int, default=71, help="number of k frames (default: 71)")
    parser.add_argument("--n-theta", type=int, default=16, help="grid points in Z = cos(theta) (default: 16)")
    parser.add_argument("--n-phi", type=int, default=16, help="grid points in phi (default: 16)")
    parser.add_argument("--n-kicks", type=int, default=400, help="kicks per orbit (default: 400)")
    parser.add_argument("--fps", type=int, default=10, help="frames per second (default: 10)")
    parser.add_argument("--dpi", type=int, default=150, help="figure DPI (default: 150)")
    parser.add_argument(
        "--out",
        default="output/poincare_animation.mp4",
        help="output animation file (.mp4 or .gif, default: output/poincare_animation.mp4)",
    )
    parser.add_argument(
        "--work-dir",
        default="output/poincare_frames",
        help="directory for per-frame Fortran outputs (default: output/poincare_frames)",
    )
    parser.add_argument(
        "--exe",
        default=str(REPO_ROOT / "build" / "kicked_top"),
        help="path to the classical Fortran executable (default: build/kicked_top)",
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=os.cpu_count() or 1,
        help="parallel Fortran workers (default: CPU count)",
    )
    parser.add_argument(
        "--skip-compute",
        action="store_true",
        help="reuse existing phase_space.dat files in --work-dir",
    )
    parser.add_argument("--show", action="store_true", help="display the animation interactively")
    args = parser.parse_args()

    k_values = np.linspace(args.k_min, args.k_max, args.n_frames)
    work_dir = Path(args.work_dir)

    if args.skip_compute:
        frame_dirs = [work_dir / f"frame_{i:04d}" for i in range(args.n_frames)]
        validate_cached_frames(frame_dirs, args.h, k_values)
    else:
        exe = ensure_executable(args.exe)
        frame_dirs = compute_frames(
            exe,
            work_dir,
            args.h,
            k_values,
            args.n_theta,
            args.n_phi,
            args.n_kicks,
            args.workers,
        )

    animate_poincare(
        frame_dirs=frame_dirs,
        h=args.h,
        k_values=k_values,
        n_orbits=args.n_theta * args.n_phi,
        out_path=args.out,
        fps=args.fps,
        dpi=args.dpi,
        show=args.show,
    )
    print(f"Saved {args.out} ({args.n_frames} frames, k = {args.k_min:g} .. {args.k_max:g})")


if __name__ == "__main__":
    main()
