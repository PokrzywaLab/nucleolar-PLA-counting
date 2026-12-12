"""
Assign nucleoli and spots to their nearest nucleus based on 3D Euclidean distance.

Input: three Imaris "Detailed" position export CSVs (nuclei, nucleoli, spots),
each with columns: Position X, Position Y, Position Z, Unit, Category, Collection, Time, ID

Output: one CSV with columns: Nucleus_ID, Num_Nucleoli, Num_Spots
(every nucleus is included, even if it has zero nucleoli or spots assigned)

Usage:
    python assign_to_nuclei.py nuclei.csv nucleoli.csv spots.csv -o output.csv
"""

import argparse
import sys
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree


def load_imaris_positions(path):
    """
    Load an Imaris 'Detailed' position export CSV.

    These files have a few junk lines before the real header
    (blank line, 'Detailed', a row of '=' characters), and a
    trailing comma on every line that creates a spurious empty
    last column. This function finds the real header row
    automatically and strips the empty column.
    """
    with open(path, "r", encoding="utf-8-sig") as f:
        lines = f.readlines()

    header_idx = None
    for i, line in enumerate(lines):
        if line.strip().startswith("Position X"):
            header_idx = i
            break
    if header_idx is None:
        raise ValueError(f"Could not find 'Position X' header row in {path}")

    df = pd.read_csv(path, skiprows=header_idx, encoding="utf-8-sig")
    # drop the spurious empty trailing column from the trailing comma
    df = df.loc[:, ~df.columns.str.match(r"^Unnamed")]
    df.columns = [c.strip() for c in df.columns]
    return df


def assign_nearest(query_df, reference_df, ref_id_col="ID"):
    """
    For each row in query_df, find the nearest point in reference_df
    (by 3D Euclidean distance) and return the matching reference ID
    for every query row, plus the distance to that nearest reference point.
    """
    ref_coords = reference_df[["Position X", "Position Y", "Position Z"]].to_numpy()
    query_coords = query_df[["Position X", "Position Y", "Position Z"]].to_numpy()

    tree = cKDTree(ref_coords)
    distances, indices = tree.query(query_coords, k=1)

    assigned_ids = reference_df.iloc[indices][ref_id_col].to_numpy()
    return assigned_ids, distances


def main():
    parser = argparse.ArgumentParser(
        description="Assign nucleoli and spots to nearest nucleus by 3D Euclidean distance."
    )
    parser.add_argument("nuclei_csv", help="Path to nuclei positions Detailed CSV")
    parser.add_argument("nucleoli_csv", help="Path to nucleoli positions Detailed CSV")
    parser.add_argument("spots_csv", help="Path to spots positions Detailed CSV")
    parser.add_argument(
        "-o", "--output", default="nucleus_summary.csv",
        help="Output summary CSV path (default: nucleus_summary.csv)"
    )
    parser.add_argument(
        "--max-distance", type=float, default=None,
        help="Optional distance threshold for a QC warning, in the same units as the "
             "coordinates (typically micrometres). Objects farther than this threshold "
             "remain assigned to the nearest nucleus and are included in the counts."
    )
    args = parser.parse_args()

    nuclei = load_imaris_positions(args.nuclei_csv)
    nucleoli = load_imaris_positions(args.nucleoli_csv)
    spots = load_imaris_positions(args.spots_csv)

    print(f"Loaded {len(nuclei)} nuclei, {len(nucleoli)} nucleoli, {len(spots)} spots")

    nucleoli_ids, nucleoli_dist = assign_nearest(nucleoli, nuclei)
    spots_ids, spots_dist = assign_nearest(spots, nuclei)

    nucleoli = nucleoli.copy()
    spots = spots.copy()
    nucleoli["Assigned_Nucleus_ID"] = nucleoli_ids
    nucleoli["Distance_to_Nucleus"] = nucleoli_dist
    spots["Assigned_Nucleus_ID"] = spots_ids
    spots["Distance_to_Nucleus"] = spots_dist

    # Flag distant assignments if a max distance was given, but still assign them
    # (per the requirement that no spots/nucleoli exist outside nuclei) unless
    # you'd rather review/exclude them -- these are just flagged for QC here.
    if args.max_distance is not None:
        n_far_nucleoli = (nucleoli["Distance_to_Nucleus"] > args.max_distance).sum()
        n_far_spots = (spots["Distance_to_Nucleus"] > args.max_distance).sum()
        if n_far_nucleoli or n_far_spots:
            print(
                f"WARNING: {n_far_nucleoli} nucleoli and {n_far_spots} spots are "
                f"farther than {args.max_distance} from their nearest nucleus. "
                f"Check the *_detailed_assignments.csv outputs to review these."
            )

    # Per-nucleus counts, including nuclei with zero assigned nucleoli/spots
    nucleoli_counts = (
        nucleoli.groupby("Assigned_Nucleus_ID").size().rename("Num_Nucleoli")
    )
    spots_counts = (
        spots.groupby("Assigned_Nucleus_ID").size().rename("Num_Spots")
    )

    summary = pd.DataFrame({"Nucleus_ID": nuclei["ID"].to_numpy()})
    summary = summary.merge(
        nucleoli_counts, left_on="Nucleus_ID", right_index=True, how="left"
    )
    summary = summary.merge(
        spots_counts, left_on="Nucleus_ID", right_index=True, how="left"
    )
    summary[["Num_Nucleoli", "Num_Spots"]] = summary[["Num_Nucleoli", "Num_Spots"]].fillna(0).astype(int)
    summary = summary.sort_values("Nucleus_ID").reset_index(drop=True)

    summary.to_csv(args.output, index=False)
    print(f"Wrote per-nucleus summary to {args.output}")

    # Also save detailed per-object assignment tables, useful for QC / spot-checking
    detailed_nucleoli_path = args.output.replace(".csv", "_nucleoli_detailed.csv")
    detailed_spots_path = args.output.replace(".csv", "_spots_detailed.csv")
    nucleoli.to_csv(detailed_nucleoli_path, index=False)
    spots.to_csv(detailed_spots_path, index=False)
    print(f"Wrote detailed nucleoli assignments to {detailed_nucleoli_path}")
    print(f"Wrote detailed spots assignments to {detailed_spots_path}")


if __name__ == "__main__":
    main()
