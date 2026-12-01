import argparse
import os
import numpy as np
import pandas as pd
from pyteomics import mzml


def ppm_distance(mz1, mz2):
    """Calculate ppm distance between two m/z values."""
    return abs(mz1 - mz2) / mz1 * 1e6


def align_peaks(mz_array, ppm_tol=10.0):
    """Group MS1 peaks within specified ppm tolerance."""
    if len(mz_array) == 0:
        return []

    sorted_mz = np.sort(mz_array)
    aligned = []
    current_group = [sorted_mz[0]]

    for mz in sorted_mz[1:]:
        if ppm_distance(mz, current_group[-1]) <= ppm_tol:
            current_group.append(mz)
        else:
            aligned.append(np.mean(current_group))
            current_group = [mz]

    if current_group:
        aligned.append(np.mean(current_group))

    return aligned


def find_closest_peak(mz, aligned_peaks, ppm_tol=10.0):
    """Find closest aligned MS1 peak within ppm tolerance."""
    if not aligned_peaks:
        return mz, None

    ppm_diffs = ppm_distance(mz, np.array(aligned_peaks))
    min_idx = np.argmin(ppm_diffs)

    if ppm_diffs[min_idx] <= ppm_tol:
        return aligned_peaks[min_idx], ppm_diffs[min_idx]
    return mz, None


def extract_ms2_precursors(input_mzml, output_dir, ppm_tol=10.0, mz_decimals=4):
    os.makedirs(output_dir, exist_ok=True)

    ms1_peaks = []
    ms2_records = []
    parent_ion_counts = {}
    parent_ion_rt_list = {}

    # First pass: collect MS1 peaks
    print("Collecting MS1 peaks...")
    with mzml.read(input_mzml) as reader:
        for spectrum in reader:
            if spectrum.get("ms level") == 1 and "m/z array" in spectrum:
                ms1_peaks.extend(spectrum["m/z array"])

    print(f"Aligning {len(ms1_peaks)} MS1 peaks...")
    aligned_peaks = align_peaks(np.array(ms1_peaks), ppm_tol=ppm_tol)
    print(f"Reduced to {len(aligned_peaks)} aligned MS1 peaks.")

    # Second pass: extract MS2 precursor m/z and retention times
    print("Processing MS2 spectra...")
    with mzml.read(input_mzml) as reader:
        for spectrum in reader:
            if spectrum.get("ms level") == 2:
                try:
                    precursor = spectrum["precursorList"]["precursor"][0]
                    precursor_ion = precursor["selectedIonList"]["selectedIon"][0]
                    parent_mz = precursor_ion["selected ion m/z"]
                    rt = spectrum["scanList"]["scan"][0]["scan start time"]

                    aligned_mz, ppm_diff = find_closest_peak(
                        parent_mz, aligned_peaks, ppm_tol=ppm_tol
                    )
                    rounded_mz = round(aligned_mz, mz_decimals)

                    parent_ion_counts[rounded_mz] = parent_ion_counts.get(rounded_mz, 0) + 1
                    parent_ion_rt_list.setdefault(rounded_mz, []).append(rt)

                    ms2_records.append({
                        "Spectrum_ID": spectrum.get("id", "N/A"),
                        "Original_mz": parent_mz,
                        "Aligned_mz": aligned_mz,
                        "Rounded_mz": rounded_mz,
                        "RT_minutes": rt,
                        "PPM_diff": ppm_diff if ppm_diff is not None else np.nan,
                        "MS1_Aligned": ppm_diff is not None,
                    })
                except KeyError as e:
                    print(f"Skipping spectrum due to missing key: {e}")

    df = pd.DataFrame(ms2_records)

    summary_data = []
    for parent_mz, count in parent_ion_counts.items():
        rt_list = sorted(parent_ion_rt_list.get(parent_mz, []))
        summary_data.append({
            "Parent_mz": parent_mz,
            "MS2_Count": count,
            "Retention_Times": rt_list,
            "RT_min": min(rt_list) if rt_list else np.nan,
            "RT_max": max(rt_list) if rt_list else np.nan,
            "RT_mean": np.mean(rt_list) if rt_list else np.nan,
            "Retention_Times_String": ";".join(f"{rt:.4f}" for rt in rt_list),
        })

    count_df = pd.DataFrame(summary_data).sort_values("MS2_Count", ascending=False)

    extracted_csv = os.path.join(output_dir, "Extracted.csv")
    counts_csv = os.path.join(output_dir, "parent_ion_counts_summary.csv")
    rt_summary_csv = os.path.join(output_dir, "parent_ion_RT_summary.csv")

    df.to_csv(extracted_csv, index=False)
    count_df.drop(columns=["Retention_Times"]).to_csv(counts_csv, index=False)
    count_df.drop(columns=["Retention_Times"]).to_csv(rt_summary_csv, index=False)

    print(f"Processed {len(ms2_records)} MS2 spectra across {len(parent_ion_counts)} unique parent ions.")
    print(f"Saved: {extracted_csv}")
    print(f"Saved: {counts_csv}")
    print(f"Saved: {rt_summary_csv}")


def main():
    parser = argparse.ArgumentParser(description="Extract MS2 precursor m/z and retention times from mzML.")
    parser.add_argument("--input", required=True, help="Path to input .mzML file")
    parser.add_argument("--output-dir", default="outputs", help="Directory to save output CSV files")
    parser.add_argument("--ppm", type=float, default=10.0, help="Mass tolerance in ppm (default: 10.0)")
    parser.add_argument("--decimals", type=int, default=4, help="Decimal places for rounded m/z (default: 4)")
    args = parser.parse_args()

    extract_ms2_precursors(
        input_mzml=args.input,
        output_dir=args.output_dir,
        ppm_tol=args.ppm,
        mz_decimals=args.decimals,
    )


if __name__ == "__main__":
    main()