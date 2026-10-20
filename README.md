# SMILES-similarity-search
A Python tool for chemical structure similarity searching using RDKit Morgan fingerprints (radius 2, 2048 bits) and Tanimoto similarity. Compare query compounds against a molecular library, apply a configurable similarity threshold, and export ranked matches to CSV.
# SMILES Similarity Search

A command-line Python utility for finding compounds in a delimited chemical library that meet a specified Tanimoto-similarity threshold relative to query compounds.

## Method

- Parse and validate molecular SMILES using RDKit.
- Generate **Morgan fingerprints with radius 2 and 2,048 bits**.
- Calculate Tanimoto similarity between each query fingerprint and the library fingerprints.
- Report every query–library pair at or above the selected threshold, sorted from highest to lowest similarity.

The similarity score is a fingerprint-based comparison, not a prediction of biological activity, binding affinity, or functional equivalence. Results depend on molecular representation and fingerprint settings; a cutoff should be selected for the intended application rather than treated as a universal definition of chemical similarity.

## Requirements

- Python 3.10 or newer
- RDKit
- pandas

Install dependencies in the Python environment used to run the program. RDKit installation methods vary by platform; see the [RDKit installation documentation](https://www.rdkit.org/docs/Install.html).

```bash
python -m pip install -r requirements.txt
```

## Input files

The query and library files can be CSV, TSV, or other text-delimited files using comma, tab, semicolon, or pipe separators. The delimiter is detected automatically. Both files must contain a column with the same configured name (default: `smiles`). Other columns are retained in the results with `Query_` and `Library_` prefixes.

Blank and invalid SMILES entries are skipped and counted in the console output. Keep a copy of source data and review skipped entries when data completeness matters.

## Run

Place `query.csv` and `library.csv` in the working directory, then run:

```bash
python smiles_similarity_search.py
```

Defaults are `query.csv`, `library.csv`, SMILES column `smiles`, output `similarity_results.csv`, and threshold `0.95`.

Options can be set without editing the script:

```bash
python smiles_similarity_search.py \
  --query examples/query.csv \
  --library examples/library.csv \
  --smiles-column SMILES \
  --output results/similarity_results.csv \
  --threshold 0.80
```

Use `python smiles_similarity_search.py --help` to see all options. The threshold must be between 0 and 1 inclusive. A lower threshold generally returns more matches.

## Output

The output CSV contains one row for each qualifying query–library pair, the original fields prefixed with `Query_` and `Library_`, and a `Similarity` column. Rows are sorted by decreasing similarity. If no matches are found, an empty CSV with the expected column headers is written.

## Example data

Tiny illustrative input files are provided in `examples/`. They are for demonstrating program behavior only and are not intended as a reference chemical dataset.

## Tests

Run the test suite from the repository root:

```bash
python -m unittest discover -s tests -v
```

## License

This project is distributed under the **Creative Commons Attribution-NonCommercial-ShareAlike 4.0 International (CC BY-NC-SA 4.0)** license. See [`LICENSE`](LICENSE) for the license text. The license permits sharing and adaptation for noncommercial purposes under its conditions; it does not grant permission for commercial use.

## Scientific and operational limitations

- Similarity depends on the selected fingerprint representation and parameters.
- A high Tanimoto score does not establish equivalent biological activity or safety.
- Input validation checks whether RDKit can parse a SMILES string; it does not perform a full review of chemical identity, salt handling, tautomer standardization, stereochemistry policy, or data provenance.
- Large query/library combinations can require substantial computation and memory, particularly because all qualifying pairs are collected before writing the output.

## Acknowledgment

This software uses [RDKit](https://www.rdkit.org/), an open-source cheminformatics toolkit. RDKit is distributed under its own license; see the RDKit project for details.
## Author and Attribution

**Author:** J. Fraser Glickman  
**Affiliation:** The Rockefeller University  
**Contact:** fglickman@rockefeller.edu

If you use this software in research, please acknowledge the software in your methods or other appropriate documentation and cite the repository.

## License

This project is licensed under the Creative Commons Attribution-NonCommercial-ShareAlike 4.0 International (CC BY-NC-SA 4.0) license. See the `LICENSE` file for details.

Copyright © 2026 J. Fraser Glickman. All rights reserved except as expressly permitted under the applicable license.
