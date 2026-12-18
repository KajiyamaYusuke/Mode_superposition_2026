"""Calculate left/right displacement amplitude ratios for archived runs."""

import argparse
import csv
import math
from pathlib import Path
import sys

import numpy as np


DEFAULT_ARCHIVE = Path(__file__).resolve().parent.parent / "analysis_runs/manual_run_archive"


def calc_amplitude_ratio(path, start=0.5, end=1.0):
    data = np.loadtxt(path, comments="#", ndmin=2)
    if data.shape[1] < 5:
        raise ValueError("5列以上の変位データが必要です")

    time = data[:, 0]
    mask = (time >= start) & (time < end)
    left = data[mask, 2]
    right = data[mask, 4]

    if len(left) < 2:
        raise ValueError("解析区間のデータが不足しています")
    if not np.isfinite(time).all() or not np.isfinite(left).all() or not np.isfinite(right).all():
        raise ValueError("時刻または解析区間の変位に非有限値があります")

    rmsL = np.std(left)
    rmsR = np.std(right)
    ratio_rms = rmsR / rmsL if rmsL > 0 else np.nan

    ampL = np.percentile(left, 95) - np.percentile(left, 5)
    ampR = np.percentile(right, 95) - np.percentile(right, 5)
    ratio_amp = ampR / ampL if ampL > 0 else np.nan
    return ratio_rms, ratio_amp


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=DEFAULT_ARCHIVE,
                        help="runディレクトリを含むアーカイブ")
    parser.add_argument("--start", type=float, default=0.5, help="解析開始時刻 [s]（含む）")
    parser.add_argument("--end", type=float, default=1.0, help="解析終了時刻 [s]（含まない）")
    args = parser.parse_args(argv)
    if not math.isfinite(args.start) or not math.isfinite(args.end) or args.start >= args.end:
        parser.error("解析区間は有限値で、start < end としてください")
    if not args.archive.is_dir():
        parser.error(f"アーカイブが見つかりません: {args.archive}")

    runs = sorted(path for path in args.archive.iterdir() if path.is_dir())
    if not runs:
        print(f"runディレクトリがありません: {args.archive}", file=sys.stderr)
        return 1

    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["run", "rms_ratio_right_left", "amplitude_ratio_right_left", "status"])
    failed = False
    for run in runs:
        path = run / "snapshot/dat/displace_xy.dat"
        try:
            rms, amplitude = calc_amplitude_ratio(path, args.start, args.end)
        except (OSError, ValueError) as exc:
            writer.writerow([run.name, "", "", str(exc)])
            failed = True
        else:
            writer.writerow([run.name, rms, amplitude, "OK"])
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
