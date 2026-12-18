"""Add minimum-area time-series plots to the 19 archived ratio cases."""

import argparse
from pathlib import Path
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


ROOT = Path(__file__).resolve().parents[1]


def load_minimum_area(run):
    manifest = dict(line.split(" = ", 1) for line in
                    (run / "snapshot/txt/manifest.txt").read_text().splitlines()
                    if " = " in line)
    dt = float(manifest["dt_s"])
    path = run / "snapshot/dat/area.dat"
    with path.open() as stream:
        if "area[mm^2]" not in stream.readline():
            raise ValueError(f"Unknown area units: {path}")
    data = np.loadtxt(path, comments="#", ndmin=2)
    if data.shape[1] != 51 or len(data) < 2:
        raise ValueError(f"Expected step + 50 sections: {path}")
    steps = data[:, 0]
    if not np.isfinite(dt) or dt <= 0 or not np.isfinite(steps).all() or not (np.diff(steps) > 0).all():
        raise ValueError(f"Invalid time axis: {path}")
    # Match the archived waveform analysis: exclude both boundary sections.
    interior = data[:, 2:50]
    finite = np.isfinite(interior)
    if np.isinf(interior).any() or (interior[finite] < 0).any():
        raise ValueError(f"Invalid interior area: {path}")
    minimum = np.min(np.where(finite, interior, np.inf), axis=1)
    minimum[~finite.any(axis=1)] = np.nan
    if not np.isfinite(minimum).any():
        raise ValueError(f"No valid interior areas: {path}")
    return steps * dt, minimum


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=ROOT / "analysis_runs/manual_run_archive")
    args = parser.parse_args()
    runs = [args.archive / f"r{i // 100}p{i % 100:02d}_P900" for i in range(10, 101, 5)]
    prepared = []
    for run in runs:
        output = run / "minimum_area_timeseries.png"
        if output.exists():
            raise FileExistsError(f"Plot already exists: {output}")
        time, area = load_minimum_area(run)
        prepared.append((run, output, time, area))
    for run, output, time, area in prepared:
        ratio = re.fullmatch(r"r(\d+)p(\d+)_P900", run.name)
        value = float(f"{ratio[1]}.{ratio[2]}")
        fig, ax = plt.subplots(figsize=(11, 3.8), layout="constrained")
        ax.plot(time, area, color="#0072B2", linewidth=0.7)
        ax.set(xlabel="Time [s]", ylabel="Minimum area [mm²]",
               title=f"r = {value:.2f}, P = 900 Pa — minimum over 48 interior sections",
               xlim=(time[0], time[-1]))
        ax.set_ylim(bottom=0)
        ax.grid(alpha=0.25)
        # Exclusive creation keeps existing archive figures intact.
        with output.open("xb") as stream:
            fig.savefig(stream, format="png", dpi=180)
        plt.close(fig)
    print(f"Saved {len(prepared)} plots; time range {prepared[0][2][0]:g}–{prepared[0][2][-1]:g} s.")


if __name__ == "__main__":
    main()
