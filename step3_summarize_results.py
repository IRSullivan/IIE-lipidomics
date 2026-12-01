import argparse
import os
import numpy as np
import pandas as pd


def summarize_interferences(counts_csv, non_dup_csv, extracted_csv, output_dir):
    os.makedirs(output_dir, exist_ok=True)

    parent_ion_df = pd.read_csv(counts_csv)
    non_duplicate_df = pd.read_csv(non_dup_csv)
    extracted_df = pd.read_csv(extracted_csv)

    mz_to_rts = {}
    for rounded_mz, rt in zip(
        pd.to_numeric(extracted_df["Rounded_mz"], errors="coerce"),
        pd.to_numeric(extracted_df["RT_minutes"], errors="coerce"),
    ):
        if pd.notna(rounded_mz) and pd.notna(rt):
            mz_to_rts.setdefault(rounded_mz, []).append(float(rt))

    merged_df = pd.merge(
        parent_ion_df,
        non_duplicate_df,
        left_on="Parent_mz",
        right_on="mz_value",
        how="inner",
    )
    merged_df["retention_times"] = merged_df["Parent_mz"].apply(lambda mz: sorted(mz_to_rts.get(mz, [])))

    expanded_rows = []
    for _, row in merged_df.iterrows():
        parent_mz = row["Parent_mz"]
        rt_list = row["retention_times"]
        if rt_list:
            for rt in rt_list:
                expanded_rows.append({"Parent_mz": parent_mz, "Retention_Times": rt})
        else:
            expanded_rows.append({"Parent_mz": parent_mz, "Retention_Times": np.nan})

    expanded_df = pd.DataFrame(expanded_rows)
    if len(expanded_df) > 0:
        expanded_df = expanded_df.sort_values(["Parent_mz", "Retention_Times"])

    summary_df = pd.DataFrame({
        "Parent_mz": merged_df["Parent_mz"],
        "MS2_Count": merged_df["retention_times"].apply(len),
    }).sort_values("MS2_Count", ascending=False)

    expanded_out = os.path.join(output_dir, "matched_results_with_RT_expanded.csv")
    summary_out = os.path.join(output_dir, "matched_results_summary.csv")

    expanded_df.to_csv(expanded_out, index=False)
    summary_df.to_csv(summary_out, index=False)

    print("=" * 72)
    print("NON-LIBRARY PRECURSOR IONS SUMMARY")
    print("=" * 72)
    print(f"Found {len(merged_df)} non-library precursor ions")
    print(f"Total MS2 spectra from these ions: {summary_df['MS2_Count'].sum() if len(summary_df) > 0 else 0}")
    if len(summary_df) > 0:
        print(f"Average MS2 spectra per ion: {summary_df['MS2_Count'].mean():.1f}")
        print(f"Maximum MS2 spectra for a single ion: {summary_df['MS2_Count'].max()}")
        print("\nTop 10 most frequent non-library precursor ions:")
        print(summary_df.head(10).to_string(index=False))
    print(f"\nSaved: {expanded_out}")
    print(f"Saved: {summary_out}")
    print("=" * 72)


def main():
    parser = argparse.ArgumentParser(description="Summarize non-library precursor ions and expand retention times.")
    parser.add_argument("--counts-csv", required=True, help="Path to parent_ion_counts_summary.csv")
    parser.add_argument("--non-dup-csv", required=True, help="Path to Non_duplicate_results.csv")
    parser.add_argument("--extracted-csv", required=True, help="Path to Extracted.csv")
    parser.add_argument("--output-dir", default="outputs", help="Directory to save summary CSV files")
    args = parser.parse_args()

    summarize_interferences(
        counts_csv=args.counts_csv,
        non_dup_csv=args.non_dup_csv,
        extracted_csv=args.extracted_csv,
        output_dir=args.output_dir,
    )


if __name__ == "__main__":
    main()