import argparse
import os
import numpy as np
import pandas as pd


def filter_non_lipid_precursors(
    ref_excel,
    extracted_csv,
    output_dir,
    obs_col="ObsMz",
    mz_col="Rounded_mz",
    rt_col="RT_minutes",
    ppm_tol=10.0,
    include_unmatched_ref=False,
):
    os.makedirs(output_dir, exist_ok=True)

    df_excel = pd.read_excel(ref_excel)
    if obs_col not in df_excel.columns:
        raise ValueError(f"Column '{obs_col}' not found in {ref_excel}. Available: {list(df_excel.columns)}")
    obs_mz = pd.to_numeric(df_excel[obs_col], errors="coerce").dropna().unique()

    df_csv = pd.read_csv(extracted_csv)
    rounded_mz = pd.to_numeric(df_csv[mz_col], errors="coerce").dropna().unique()

    mz_to_rts = {}
    for m_val, rt_val in zip(
        pd.to_numeric(df_csv[mz_col], errors="coerce"),
        pd.to_numeric(df_csv[rt_col], errors="coerce"),
    ):
        if pd.notna(m_val) and pd.notna(rt_val):
            mz_to_rts.setdefault(m_val, []).append(float(rt_val))

    results = []
    for mz in rounded_mz:
        if len(obs_mz) > 0:
            ppm_diffs = np.abs((obs_mz - mz) / mz) * 1e6
            has_match = np.any(ppm_diffs < ppm_tol)
        else:
            has_match = False

        if not has_match:
            rt_list = sorted(mz_to_rts.get(mz, []))
            results.append({
                "mz_value": mz,
                "source": os.path.basename(extracted_csv),
                "MS2_count": len(rt_list),
                "retention_times": rt_list,
                "RT_min": min(rt_list) if rt_list else np.nan,
                "RT_max": max(rt_list) if rt_list else np.nan,
                "RT_mean": float(np.mean(rt_list)) if rt_list else np.nan,
                "RT_std": float(np.std(rt_list)) if len(rt_list) > 1 else 0.0,
            })

    if include_unmatched_ref:
        for mz in obs_mz:
            if len(rounded_mz) > 0:
                ppm_diffs = np.abs((rounded_mz - mz) / mz) * 1e6
                has_ms2 = np.any(ppm_diffs < ppm_tol)
            else:
                has_ms2 = False

            if not has_ms2:
                results.append({
                    "mz_value": mz,
                    "source": os.path.basename(ref_excel),
                    "MS2_count": 0,
                    "retention_times": [],
                    "RT_min": np.nan,
                    "RT_max": np.nan,
                    "RT_mean": np.nan,
                    "RT_std": np.nan,
                })

    results_df = pd.DataFrame(results)
    if len(results_df) > 0:
        results_df_display = results_df.copy()
        results_df_display["retention_times_str"] = results_df_display["retention_times"].apply(
            lambda x: ";".join(f"{rt:.4f}" for rt in x) if isinstance(x, list) and len(x) > 0 else ""
        )
        results_df_export = results_df_display.drop(columns=["retention_times"])
    else:
        results_df_export = pd.DataFrame(
            columns=["mz_value", "source", "MS2_count", "RT_min", "RT_max", "RT_mean", "RT_std", "retention_times_str"]
        )

    csv_out = os.path.join(output_dir, "Non_duplicate_results.csv")
    json_out = os.path.join(output_dir, "Non_duplicate_results_detailed.json")

    results_df_export.to_csv(csv_out, index=False)
    results_df.to_json(json_out, orient="records", indent=2)

    non_dup_count = len(results_df[results_df["source"] == os.path.basename(extracted_csv)]) if len(results_df) > 0 else 0
    print(f"Found {non_dup_count} non-matching precursor m/z values from {os.path.basename(extracted_csv)}.")
    print(f"Saved: {csv_out}")
    print(f"Saved: {json_out}")


def main():
    parser = argparse.ArgumentParser(description="Filter non-lipid precursor ions against a lipid reference table.")
    parser.add_argument("--ref-excel", required=True, help="Path to lipid reference Excel file containing ObsMz")
    parser.add_argument("--extracted-csv", required=True, help="Path to Extracted.csv from step 1")
    parser.add_argument("--output-dir", default="outputs", help="Directory to save output files")
    parser.add_argument("--obs-col", default="ObsMz", help="Column name for reference m/z in Excel (default: ObsMz)")
    parser.add_argument("--ppm", type=float, default=10.0, help="Mass tolerance in ppm (default: 10.0)")
    parser.add_argument("--include-unmatched-ref", action="store_true", help="Also include reference m/z without MS2")
    args = parser.parse_args()

    filter_non_lipid_precursors(
        ref_excel=args.ref_excel,
        extracted_csv=args.extracted_csv,
        output_dir=args.output_dir,
        obs_col=args.obs_col,
        ppm_tol=args.ppm,
        include_unmatched_ref=args.include_unmatched_ref,
    )


if __name__ == "__main__":
    main()