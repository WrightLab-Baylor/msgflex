#!/usr/bin/env python3

import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pyteomics import mzml
from msgflex.core import offline_psims_cv

def generate_tic_plot(input_mzml, output_png, *, max_minutes: float=999.0, dpi=300):
    """
    Generate TIC plot using Pyteomics
    """
    input_mzml = Path(input_mzml)
    output_png = Path(output_png)

    if not input_mzml.exists():
        raise FileNotFoundError(f"mzML file not found: {input_mzml}")

    retention_times = []
    intensities = []

    n_decoded = 0
    with mzml.MzML(str(input_mzml), use_index=False, decode_binary=False,
               cv=offline_psims_cv()) as reader:
        for spectrum in reader:
            if spectrum.get("ms level") != 1:
                continue

            scan = spectrum["scanList"]["scan"][0]
            rt = float(scan["scan start time"])
            unit = getattr(scan["scan start time"], "unit_info", None) or scan.get("unitName")
            if unit == "second":
                rt = rt / 60.0

            tic = spectrum.get("total ion current")
            if tic is None:
                arr = spectrum.get("intensity array")
                if arr is None:
                    continue
                if hasattr(arr, "decode"):
                    arr = arr.decode()
                tic = np.sum(arr)
                n_decoded += 1

            retention_times.append(rt)
            intensities.append(float(tic))

    if not retention_times:
        raise ValueError(f"No MS1 spectra found in {input_mzml}")

    retention_times = np.array(retention_times)
    intensities = np.array(intensities)

    # Normalize RT to start at 0
    retention_times = retention_times - retention_times[0]

    # Filter by max_minutes
    mask = retention_times < max_minutes
    retention_times = retention_times[mask]
    intensities = intensities[mask]

    if len(retention_times) == 0:
        raise ValueError("No data left after RT filtering")

    # Plot
    plt.figure(figsize=(6, 4))
    plt.plot(retention_times, intensities, color="#00283F", linestyle='-')

    plt.xlabel("Time (min)")
    plt.ylabel("Intensity (cps)")
    plt.xlim([0, float(retention_times.max())])
    plt.ylim(float(intensities.min()), float(intensities.max()))

    plt.tight_layout()
    plt.savefig(output_png, dpi=dpi)
    plt.close()

def main():
    if len(sys.argv) != 3:
        print("Usage: tic_plot.py <input.mzML> <output.png>")
        sys.exit(1)

    generate_tic_plot(sys.argv[1], sys.argv[2])

if __name__ == "__main__":
    main()