#!/usr/bin/env python3
"""Search a compound library for molecules similar to query SMILES.

Uses RDKit Morgan fingerprints (radius 2, 2048 bits) and Tanimoto similarity.

Required Notice: Copyright (c) 2026 The Rockefeller University (https://www.rockefeller.edu/ddrc/)

Distributed under the PolyForm Noncommercial License 1.0.0.
See LICENSE.md, or https://polyformproject.org/licenses/noncommercial/1.0.0
Commercial use requires a separate license from The Rockefeller University.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path
from typing import Sequence

import pandas as pd
from rdkit import Chem, rdBase
from rdkit.Chem import rdFingerprintGenerator
from rdkit.DataStructs import BulkTanimotoSimilarity


def detect_delimiter(file_path: str | Path) -> str:
    """Detect comma, tab, semicolon, or pipe delimiter from a text file."""
    path = Path(file_path)
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        sample = handle.read(8192)
    try:
        return csv.Sniffer().sniff(sample, delimiters=",\t;|").delimiter
    except csv.Error:
        return "\t"


def load_smiles(file_path: str | Path, column_name: str):
    """Return the input dataframe, valid SMILES, and original row indices."""
    path = Path(file_path)
    if not path.is_file():
        raise FileNotFoundError(f"Input file does not exist: {path}")

    delimiter = detect_delimiter(path)
    df = pd.read_csv(path, sep=delimiter, encoding="utf-8-sig")
    print(f"\nFile: {path.name}")
    print(f"Detected delimiter: {delimiter!r}")
    print(f"Columns detected: {df.columns.tolist()}")

    if column_name not in df.columns:
        raise ValueError(
            f"Column {column_name!r} was not found in {path}. "
            f"Available columns: {df.columns.tolist()}"
        )

    valid_smiles: list[str] = []
    valid_indices: list[int] = []
    invalid_count = 0
    for idx, value in df[column_name].items():
        if pd.isna(value) or not str(value).strip():
            invalid_count += 1
            continue
        smiles = str(value).strip()
        if Chem.MolFromSmiles(smiles) is not None:
            valid_smiles.append(smiles)
            valid_indices.append(idx)
        else:
            invalid_count += 1

    print(f"Valid SMILES: {len(valid_smiles):,} of {len(df):,} rows")
    if invalid_count:
        print(f"Blank/invalid SMILES skipped: {invalid_count:,}")
    return df, valid_smiles, valid_indices


def generate_fingerprints(smiles_list: Sequence[str], label: str = "compounds"):
    """Generate Morgan fingerprints (radius 2, 2048 bits)."""
    generator = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    fingerprints = []
    total = len(smiles_list)
    for n, smiles in enumerate(smiles_list, start=1):
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:  # Defensive check; load_smiles validates input first.
            raise ValueError(f"Could not parse SMILES during fingerprinting: {smiles!r}")
        fingerprints.append(generator.GetFingerprint(mol))
        if total >= 10_000 and (n % 10_000 == 0 or n == total):
            print(f"  {label}: generated fingerprints for {n:,} / {total:,}")
    return fingerprints


def similarity_search(
    query_fps,
    library_fps,
    query_df: pd.DataFrame,
    library_df: pd.DataFrame,
    query_indices: Sequence[int],
    library_indices: Sequence[int],
    threshold: float = 0.95,
):
    """Return every query/library pair with similarity >= threshold."""
    results = []
    total_queries = len(query_fps)
    for i, query_fp in enumerate(query_fps, start=1):
        similarities = BulkTanimotoSimilarity(query_fp, library_fps)
        query_row = query_df.loc[query_indices[i - 1]].to_dict()
        for j, similarity in enumerate(similarities):
            if similarity >= threshold:
                library_row = library_df.loc[library_indices[j]].to_dict()
                results.append({
                    **{f"Query_{key}": value for key, value in query_row.items()},
                    **{f"Library_{key}": value for key, value in library_row.items()},
                    "Similarity": float(similarity),
                })
        if total_queries >= 10 and (i % 10 == 0 or i == total_queries):
            print(f"  Search progress: {i:,} / {total_queries:,} query compounds")
    return results


def result_columns(query_df: pd.DataFrame, library_df: pd.DataFrame) -> list[str]:
    """Return stable output columns, including when there are no matches."""
    return (
        [f"Query_{column}" for column in query_df.columns]
        + [f"Library_{column}" for column in library_df.columns]
        + ["Similarity"]
    )


def tanimoto_similarity_search(
    query_file: str | Path,
    library_file: str | Path,
    column_name: str,
    output_file: str | Path,
    threshold: float = 0.95,
) -> int:
    """Run the search, write a CSV result, and return the number of matches."""
    if not 0.0 <= threshold <= 1.0:
        raise ValueError("Similarity threshold must be between 0.0 and 1.0 inclusive.")

    print(f"Using RDKit version: {rdBase.rdkitVersion}")
    print("\n" + "=" * 70)
    print("SMILES SIMILARITY SEARCH")
    print("=" * 70)
    print(f"Query file:        {query_file}")
    print(f"Library file:      {library_file}")
    print(f"SMILES column:     {column_name}")
    print(f"Similarity cutoff: {threshold:.2f}\n")

    query_df, query_smiles, query_indices = load_smiles(query_file, column_name)
    library_df, library_smiles, library_indices = load_smiles(library_file, column_name)
    output_path = Path(output_file)

    if not query_smiles or not library_smiles:
        reason = "query" if not query_smiles else "library"
        print(f"No valid {reason} SMILES found. Search stopped.")
        # Preserve a predictable output schema even when no search is possible.
        pd.DataFrame(columns=result_columns(query_df, library_df)).to_csv(output_path, index=False)
        return 0

    print("\nGenerating query fingerprints...")
    query_fps = generate_fingerprints(query_smiles, label="Query")
    print("\nGenerating library fingerprints...")
    library_fps = generate_fingerprints(library_smiles, label="Library")
    print(
        f"\nSearching {len(query_fps):,} query compounds against "
        f"{len(library_fps):,} library compounds..."
    )
    print(f"Reporting matches with Tanimoto similarity >= {threshold:.2f}\n")

    results = similarity_search(
        query_fps, library_fps, query_df, library_df,
        query_indices, library_indices, threshold,
    )
    output_df = pd.DataFrame(results, columns=result_columns(query_df, library_df))
    if not output_df.empty:
        output_df = output_df.sort_values("Similarity", ascending=False)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_df.to_csv(output_path, index=False)

    print("\n" + "=" * 70)
    print("SEARCH COMPLETE")
    print(f"Matches found: {len(output_df):,}")
    print(f"Results saved to: {output_path}")
    print("=" * 70)
    return len(output_df)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Find library compounds similar to query SMILES using Morgan fingerprints."
    )
    parser.add_argument("--query", default="query.csv", help="Query compounds file (default: query.csv)")
    parser.add_argument("--library", default="library.csv", help="Compound library file (default: library.csv)")
    parser.add_argument("--smiles-column", default="smiles", help="SMILES column name (default: smiles)")
    parser.add_argument("--output", default="similarity_results.csv", help="Output CSV path")
    parser.add_argument("--threshold", type=float, default=0.95, help="Minimum Tanimoto similarity, 0.0–1.0 (default: 0.95)")
    return parser


def main() -> int:
    args = build_parser().parse_args()
    try:
        tanimoto_similarity_search(
            args.query, args.library, args.smiles_column, args.output, args.threshold
        )
    except (FileNotFoundError, ValueError, pd.errors.ParserError) as exc:
        raise SystemExit(f"Error: {exc}") from exc
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
