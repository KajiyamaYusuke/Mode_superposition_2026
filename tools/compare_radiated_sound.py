#!/usr/bin/env python3
"""Compare the full-rate SI data in radiation_acoustics.csv."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import signal

from dynamics_common import (
    cycle_table, detect_events, local_variation, read_key_value_file,
    validate_time_series, write_json,
)
from output_layout import output_path, result_path


PRESSURE_REFERENCE_PA = 20e-6
COLUMNS = (
    "step", "time_s", "glottal_flow_m3_s", "lip_flow_m3_s",
    "lip_flow_derivative_m3_s2", "outlet_pressure_Pa", "radiated_pressure_Pa",
)
SIGNALS = {"outlet": "outlet_pressure_Pa", "radiated": "radiated_pressure_Pa"}
LABELS = {"outlet": "Outlet pressure", "radiated": "Radiated pressure"}
COLORS = {"outlet": "tab:blue", "radiated": "tab:orange"}


def load_radiation(run_dir):
    manifest = read_key_value_file(result_path(run_dir, "manifest.txt"))
    if manifest.get("radiation_output_active") != "1":
        raise ValueError("manifest must identify an active radiation output run")
    frame = pd.read_csv(result_path(run_dir, "radiation_acoustics.csv"), float_precision="round_trip")
    if not all(column in frame for column in COLUMNS):
        raise ValueError("radiation_acoustics.csv is missing required columns")
    time = frame["time_s"].to_numpy(dtype=float)
    validate_time_series(time, frame[list(COLUMNS)].to_numpy(dtype=float), "radiation_acoustics.csv")
    if not np.array_equal(frame.step.to_numpy(), np.arange(len(frame))):
        raise ValueError("expected exactly one row per fluid step, starting at step zero")
    if len(frame) != int(manifest["nstep"]):
        raise ValueError("radiation CSV is incomplete or belongs to a different run")
    dt = time[1] - time[0]
    if not np.allclose(time, frame.step.to_numpy() * dt, rtol=1e-12, atol=dt * 1e-10):
        raise ValueError("radiation CSV time grid is inconsistent")
    if "radiation_dt_s" in manifest and not np.isclose(dt, float(manifest["radiation_dt_s"]), rtol=1e-12, atol=0):
        raise ValueError("radiation CSV does not match the manifest time step")
    distance = float(manifest["radiation_distance_m"])
    rho = float(manifest.get("radiation_density_kg_m3", manifest["rho_kg_m3"]))
    if not np.isfinite([dt, rho, distance]).all() or min(dt, rho, distance) <= 0:
        raise ValueError("invalid radiation distance, density or time step")
    return frame, dt, rho, distance


def amplitude_spectrum(values, window, nfft):
    # One-sided peak amplitude, corrected for the Hann window's coherent gain.
    centered = values - np.mean(values)
    amplitude = 2.0 * np.abs(np.fft.rfft(centered * window, nfft)) / window.sum()
    amplitude[0] *= 0.5
    if nfft % 2 == 0:
        amplitude[-1] *= 0.5
    return amplitude


def to_db(amplitude, reference=1.0):
    result = np.full_like(amplitude, np.nan, dtype=float)
    positive = amplitude > 0
    result[positive] = 20.0 * np.log10(amplitude[positive] / reference)
    return result


def spectrum_ratio_db(numerator, denominator, minimum_ratio):
    # Both signals must have appreciable amplitude before taking their ratio.
    valid = ((numerator > 0) & (denominator > 0) &
             (numerator >= minimum_ratio * numerator.max()) &
             (denominator >= minimum_ratio * denominator.max()))
    result = np.full_like(numerator, np.nan, dtype=float)
    result[valid] = to_db(numerator[valid]) - to_db(denominator[valid])
    return result


def peak_normalized(values):
    peak = np.max(np.abs(values))
    return values / peak if peak > 0 else np.zeros_like(values)


def fallback_voice_metrics(time, values, dt, floor, ceiling):
    # Use the repository's ACF proposal and existing cycle/local-variation
    # definitions for exploratory estimates when Praat is unavailable.
    from analyze_airflow_metrics import pitch_candidates

    pitch = pitch_candidates(values, 1 / dt, {"pitch_min_hz": floor, "pitch_max_hz": ceiling})
    result = {"method": "ACF/peak-cycle estimate (no Praat)", "f0_hz": None,
              "jitter_local_pct": None, "shimmer_local_pct": None,
              "hnr_db": None, "cpps_db": None, "status": pitch["status"],
              "flags": pitch["flags"]}
    period = pitch["period_s"]
    if period is None:
        return result
    result["f0_hz"] = 1 / period
    prominence = 0.1 * (np.percentile(values, 95) - np.percentile(values, 5))
    events, _ = detect_events(time, values, "peak", min_peak_distance=0.8 * period,
                              prominence=prominence)
    intervals = np.diff(events)
    if (len(intervals) < 2 or np.any(intervals < 0.65 * period) or
            np.any(intervals > 1.45 * period)):
        result["status"] = "INSUFFICIENT_OR_AMBIGUOUS_CYCLES"
        return result
    cycles = cycle_table(time, values, events)
    result["jitter_local_pct"] = 100 * local_variation(intervals)
    result["shimmer_local_pct"] = 100 * local_variation(cycles.amplitude_mm2.to_numpy())
    return result


def voice_metrics(time, values, dt, floor, ceiling):
    try:
        import parselmouth
        from parselmouth.praat import call
    except ImportError:
        return fallback_voice_metrics(time, values, dt, floor, ceiling)

    fs = 1 / dt
    result = {"method": f"Parselmouth {parselmouth.__version__} / Praat {parselmouth.PRAAT_VERSION}",
              "f0_hz": None, "jitter_local_pct": None, "shimmer_local_pct": None,
              "hnr_db": None, "cpps_db": None, "voiced_fraction": None, "errors": []}
    centered = values - np.mean(values)
    if not np.any(centered):
        result["status"] = "NO_OSCILLATION"
        return result
    sound = parselmouth.Sound(peak_normalized(centered), sampling_frequency=fs)

    try:
        pitch = sound.to_pitch_cc(pitch_floor=floor, pitch_ceiling=ceiling)
        frequencies = pitch.selected_array["frequency"]
        voiced = frequencies[frequencies > 0]
        result["voiced_fraction"] = len(voiced) / len(frequencies)
        if len(voiced):
            result["f0_hz"] = float(np.median(voiced))
            points = call([sound, pitch], "To PointProcess (cc)")
            args = (0, 0, 1 / ceiling, 1 / floor, 1.3)
            result["jitter_local_pct"] = 100 * call(points, "Get jitter (local)", *args)
            result["shimmer_local_pct"] = 100 * call([sound, points], "Get shimmer (local)", *args, 1.6)
    except parselmouth.PraatError as error:
        result["errors"].append(f"Pitch/perturbation: {error}")
    try:
        harmonicity = sound.to_harmonicity_cc(time_step=0.01, minimum_pitch=floor)
        result["hnr_db"] = call(harmonicity, "Get mean", 0, 0)
    except parselmouth.PraatError as error:
        result["errors"].append(f"HNR: {error}")
    try:
        cepstrogram = call(sound, "To PowerCepstrogram", floor, 0.002, min(5000., fs / 2), 50.)
        result["cpps_db"] = call(cepstrogram, "Get CPPS", False, 0.01, 0.001, floor, ceiling,
                                  0.05, "Parabolic", 0.001, 0.0, "Straight", "Robust")
    except parselmouth.PraatError as error:
        result["errors"].append(f"CPPS: {error}")
    return result


def harmonic_metrics(frequency, amplitude, f0):
    # Preserve the fft_vt.py spectral peak selection and harmonic search bands.
    result = {"h1_hz": None, "h2_hz": None, "h2000_hz": None,
              "h1_h2_db": None, "h1_h2000_db": None, "harmonic_pitch_status": "UNDEFINED"}
    band = np.flatnonzero(frequency > 50.)
    if len(band) < 3 or amplitude[band].max() == 0:
        return result
    peaks, _ = signal.find_peaks(amplitude[band], height=0.1 * amplitude[band].max(), distance=5)
    if not len(peaks):
        return result
    h1 = band[peaks[0]]
    fundamental = frequency[h1]

    def band_peak(target, half_width):
        inside = band[np.abs(frequency[band] - target) < half_width]
        if len(inside) == 0:
            return None
        index = inside[np.argmax(amplitude[inside])]
        return index if amplitude[index] > 1e-6 * amplitude.max() else None

    h2 = band_peak(2 * fundamental, 20.)
    h2000 = band_peak(2000., fundamental / 2) if frequency[-1] >= 2000. else None
    if h2000 is None and frequency[-1] >= 2000. and not np.any(np.abs(frequency[band] - 2000.) < fundamental / 2):
        closest = band[np.argmin(np.abs(frequency[band] - 2000.))]
        if amplitude[closest] > 1e-6 * amplitude.max():
            h2000 = closest
    if f0 is not None and np.isfinite(f0):
        result["harmonic_pitch_status"] = (
            "MATCH" if abs(fundamental - f0) <= max(20., frequency[1] - frequency[0]) else "F0_MISMATCH"
        )
    else:
        result["harmonic_pitch_status"] = "NO_INDEPENDENT_F0"
    for name, index in (("h1", h1), ("h2", h2), ("h2000", h2000)):
        if index is not None:
            result[name + "_hz"] = float(frequency[index])
    if h1 is not None:
        for name, index in (("h1_h2_db", h2), ("h1_h2000_db", h2000)):
            if index is not None:
                result[name] = float(20 * np.log10(amplitude[h1] / amplitude[index]))
    return result


def save_figures(out_dir, time, values, frequency, spectra, max_frequency):
    def save(fig, filename):
        for axis in fig.axes:
            axis.grid(alpha=0.22)
        fig.tight_layout()
        fig.savefig(output_path(out_dir, filename), dpi=180)
        plt.close(fig)

    fig, axes = plt.subplots(2, 1, sharex=True, figsize=(9, 5))
    for axis, name in zip(axes, SIGNALS):
        axis.plot(time, values[name], color=COLORS[name], linewidth=0.9)
        axis.set_ylabel(f"{LABELS[name]} [Pa]")
    axes[-1].set_xlabel("Time [s]")
    save(fig, "pressure_waveform_comparison.png")

    fig, axes = plt.subplots(2, 1, sharex=True, figsize=(9, 5))
    axes[0].plot(time, values["lip"], color="tab:green", linewidth=0.9)
    axes[0].set_ylabel("Lip flow [m³/s]")
    axes[1].plot(time, values["derivative"], color="tab:purple", linewidth=0.9)
    axes[1].set(xlabel="Time [s]", ylabel="dU/dt [m³/s²]")
    save(fig, "lip_flow_and_derivative.png")

    fig, ax = plt.subplots(figsize=(9, 3.5))
    for name in SIGNALS:
        ax.plot(time, peak_normalized(values[name]), label=LABELS[name], color=COLORS[name],
                linestyle="--" if name == "radiated" else "-", linewidth=0.9)
    ax.set(xlabel="Time [s]", ylabel="Pressure / peak absolute pressure")
    ax.legend()
    save(fig, "normalized_waveform_comparison.png")

    fig, ax = plt.subplots(figsize=(8.5, 4))
    visible = (frequency > 0) & (frequency <= max_frequency)
    for name in SIGNALS:
        ax.plot(frequency[visible], spectra[name + "_db_re_20uPa"][visible],
                label=LABELS[name], color=COLORS[name])
    ax.set(xlim=(0, max_frequency), xlabel="Frequency [Hz]", ylabel="Peak amplitude [dB re 20 µPa]")
    ax.legend()
    save(fig, "spectrum_comparison.png")

    fig, ax = plt.subplots(figsize=(8.5, 4.5))
    positive = frequency > 0
    ax.semilogx(frequency[positive], spectra["continuous_gain_db"][positive], label="Continuous theory")
    ax.semilogx(frequency[positive], spectra["backward_gain_db"][positive], "--", label="Backward difference theory")
    observed = positive & np.isfinite(spectra["measured_gain_db"])
    ax.semilogx(frequency[observed], spectra["measured_gain_db"][observed], ".", ms=3, label="Measured (masked)")
    ax.set(xlabel="Frequency [Hz]", ylabel="Pressure / lip flow [dB re 1 Pa·s/m³]")
    ax.legend()
    save(fig, "radiation_transfer_function.png")

    fig, ax = plt.subplots(figsize=(8.5, 4))
    ax.plot(frequency[visible], spectra["radiated_minus_outlet_db"][visible], ".", ms=3)
    ax.axhline(0, color="0.5", linewidth=0.8)
    ax.set(xlim=(0, max_frequency), xlabel="Frequency [Hz]", ylabel="Radiated − outlet [dB]")
    save(fig, "outlet_to_radiation_spectrum_difference.png")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, default=Path("output"))
    parser.add_argument("--out-dir", type=Path)
    parser.add_argument("--start-time", type=float, help="First time in the evaluation window (inclusive)")
    parser.add_argument("--end-time", type=float, help="End time in the evaluation window (exclusive)")
    parser.add_argument("--fft-length", type=int, help="FFT length, at least the number of samples (default: N)")
    parser.add_argument("--pitch-min-hz", type=float, default=60.)
    parser.add_argument("--pitch-max-hz", type=float, default=400.)
    parser.add_argument("--max-plot-frequency-hz", type=float, default=5000.)
    parser.add_argument("--ratio-min-amplitude-db", type=float, default=-60.)
    args = parser.parse_args()

    frame, dt, rho, distance = load_radiation(args.run_dir)
    start = 0.0 if args.start_time is None else args.start_time
    end = len(frame) * dt if args.end_time is None else args.end_time
    if not (0 <= start < end <= len(frame) * dt + dt * 1e-8):
        parser.error("analysis window must be inside the recorded duration")
    if not (0 < args.pitch_min_hz < args.pitch_max_hz < 0.5 / dt):
        parser.error("pitch limits must lie inside the Nyquist interval")
    if not (np.isfinite(args.max_plot_frequency_hz) and args.max_plot_frequency_hz > 0
            and np.isfinite(args.ratio_min_amplitude_db) and args.ratio_min_amplitude_db < 0):
        parser.error("invalid plot frequency or ratio threshold")
    selected = frame[(frame.time_s >= start) & (frame.time_s < end)]
    time = selected.time_s.to_numpy()
    if len(time) < 4:
        parser.error("analysis window must contain at least four samples")
    nfft = len(time) if args.fft_length is None else args.fft_length
    if nfft < len(time):
        parser.error("FFT length must be at least the number of selected samples")

    out_dir = args.out_dir or args.run_dir / "radiation_comparison"
    values = {name: selected[column].to_numpy() for name, column in SIGNALS.items()}
    values["lip"] = selected.lip_flow_m3_s.to_numpy()
    values["derivative"] = selected.lip_flow_derivative_m3_s2.to_numpy()
    window = np.hanning(len(time))
    frequency = np.fft.rfftfreq(nfft, dt)
    amplitude = {name: amplitude_spectrum(data, window, nfft) for name, data in values.items()}
    scale = rho / (4 * np.pi * distance)
    threshold = 10 ** (args.ratio_min_amplitude_db / 20)
    spectra = {"frequency_hz": frequency,
               "outlet_amplitude_pa": amplitude["outlet"], "radiated_amplitude_pa": amplitude["radiated"],
               "lip_flow_amplitude_m3_s": amplitude["lip"], "derivative_amplitude_m3_s2": amplitude["derivative"],
               "continuous_gain_db": to_db(scale * 2 * np.pi * frequency),
               "backward_gain_db": to_db(scale * 2 * np.abs(np.sin(np.pi * frequency * dt)) / dt),
               "measured_gain_db": spectrum_ratio_db(amplitude["radiated"], amplitude["lip"], threshold),
               "radiated_minus_outlet_db": spectrum_ratio_db(amplitude["radiated"], amplitude["outlet"], threshold)}
    spectra["measured_gain_db"][0] = np.nan
    spectra["radiated_minus_outlet_db"][0] = np.nan
    quality = []
    for name in SIGNALS:
        spectra[name + "_db_re_20uPa"] = to_db(amplitude[name], PRESSURE_REFERENCE_PA)
        metrics = voice_metrics(time, values[name], dt, args.pitch_min_hz, args.pitch_max_hz)
        metrics.update(harmonic_metrics(frequency, amplitude[name], metrics["f0_hz"]))
        power = amplitude[name] ** 2
        power_sum = np.sum(power)
        quality.append({"signal": name, **metrics,
                        "peak_abs_pa": float(np.max(np.abs(values[name]))),
                        "ac_rms_pa": float(np.std(values[name])),
                        "power_fraction_above_5000_hz": float(np.sum(power[frequency > 5000]) / power_sum)
                        if power_sum > 0 and frequency[-1] > 5000 else None})
    pd.DataFrame(spectra).to_csv(output_path(out_dir, "radiation_spectrum.csv"), index=False)
    pd.DataFrame(quality).to_csv(output_path(out_dir, "voice_quality_comparison.csv"), index=False)
    metadata = {
        "run_dir": str(args.run_dir.resolve()), "start_s": start, "end_s_exclusive": end,
        "samples": len(time), "dt_s": dt, "sample_rate_hz": 1 / dt, "fft_length": nfft,
        "frequency_spacing_hz": 1 / (dt * nfft), "fft_window": "symmetric Hann, mean removed",
        "fft_amplitude": "single-sided peak amplitude divided by Hann coherent gain",
        "pressure_reference_pa": PRESSURE_REFERENCE_PA, "ratio_min_amplitude_db_relative_to_each_peak": args.ratio_min_amplitude_db,
        "max_plot_frequency_hz": min(args.max_plot_frequency_hz, frequency[-1]),
        "radiation_distance_m": distance, "density_kg_m3": rho,
        "pitch_range_hz": [args.pitch_min_hz, args.pitch_max_hz],
        "harmonics": "fft_vt.py: first spectral peak >50 Hz within 20 dB of maximum, peak distance 5 bins; "
                     "H2 within ±20 Hz of twice H1, H2000 within ±H1/2 of 2000 Hz; "
                     "flag mismatch with independent F0; mask weak harmonics below -120 dB relative to peak",
        "praat": {"jitter_shimmer_max_period_factor": 1.3, "shimmer_max_amplitude_factor": 1.6,
                  "cpps_smoothing_time_s": 0.01, "cpps_smoothing_quefrency_s": 0.001,
                  "cpps_max_frequency_hz": min(5000., 0.5 / dt)},
        "quality": quality,
    }
    write_json(output_path(out_dir, "radiation_comparison.json"), metadata)
    save_figures(out_dir, time, values, frequency, spectra, min(args.max_plot_frequency_hz, frequency[-1]))
    print(f"Saved radiation comparison in {out_dir}")


if __name__ == "__main__":
    main()
