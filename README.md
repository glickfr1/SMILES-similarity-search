# SMILES Similarity Search

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25402109.svg)](https://doi.org/10.5281/zenodo.25402109)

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
  --smiles-column smiles \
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

## Scientific and operational limitations

- Similarity depends on the selected fingerprint representation and parameters.
- A high Tanimoto score does not establish equivalent biological activity or safety.
- Input validation checks whether RDKit can parse a SMILES string; it does not perform a full review of chemical identity, salt handling, tautomer standardization, stereochemistry policy, or data provenance.
- Large query/library combinations can require substantial computation and memory, particularly because all qualifying pairs are collected before writing the output.

## Acknowledgment

This software uses [RDKit](https://www.rdkit.org/), an open-source cheminformatics toolkit. RDKit is distributed under its own license; see the RDKit project for details.

## Author and attribution

Developed at the Fisher Drug Discovery Resource Center, The Rockefeller University, by J. Fraser Glickman, Francesca Curreli, Loreto Carvallo-Torres and Chloe Larson.

Contact: fglickman@rockefeller.edu

## Citation

If this software contributes to your work, please cite it. A suggested methods sentence:

> Chemical similarity searching was performed using SMILES Similarity Search v1.0.0 (Glickman JF, Curreli F, Carvallo-Torres L, Larson C; Fisher Drug Discovery Resource Center, The Rockefeller University; RRID:SCR_020985), DOI [10.5281/zenodo.25402109](https://doi.org/10.5281/zenodo.25402109), using RDKit Morgan fingerprints (radius 2, 2048 bits) and Tanimoto similarity.

The DOI above is the concept DOI: it always resolves to the most recent archived version, and each release also has its own version DOI.

Structured citation metadata is in [`CITATION.cff`](CITATION.cff); GitHub's "Cite this repository" button will generate APA or BibTeX from it.

## Working with the DDRC

This tool searches whatever library you give it. Searching against a curated screening collection, choosing a threshold suited to the question, and deciding what to do with the matches is the work that follows — and it is what the Fisher Drug Discovery Resource Center does.

If that is your problem rather than this one, [get in touch](https://www.rockefeller.edu/ddrc/request-a-technical-consultation/).

## License

Copyright © 2026 The Rockefeller University.

This project is distributed under the **[PolyForm Noncommercial License 1.0.0](https://polyformproject.org/licenses/noncommercial/1.0.0)**. See [`LICENSE.md`](LICENSE.md) for the full license text.

In short: you may use, modify and redistribute this software for any **noncommercial** purpose. Use by universities, academic medical centres, government institutions and other public research or nonprofit organizations is permitted regardless of how that work is funded.

**Commercial use requires a separate license.** For commercial licensing, contact The Rockefeller University's Office of Technology Transfer.

Note that this is a source-available, not an open-source, license: it restricts the field of use, so it does not meet the Open Source Initiative definition and GitHub will not display an open-source license badge for it.
