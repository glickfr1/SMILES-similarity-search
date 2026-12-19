import tempfile
import unittest
from pathlib import Path

import pandas as pd
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator
from rdkit.DataStructs import TanimotoSimilarity

import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import smiles_similarity_search as sss


class SimilaritySearchTests(unittest.TestCase):
    def test_detect_delimiter(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "input.tsv"
            path.write_text("id\tsmiles\na\tCCO\n", encoding="utf-8")
            self.assertEqual(sss.detect_delimiter(path), "\t")

    def test_fingerprint_identical_smiles_has_similarity_one(self):
        fps = sss.generate_fingerprints(["CCO", "CCO"])
        self.assertEqual(TanimotoSimilarity(fps[0], fps[1]), 1.0)

    def test_similarity_search_threshold(self):
        generator = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
        query_fps = [generator.GetFingerprint(Chem.MolFromSmiles("CCO"))]
        library_fps = [
            generator.GetFingerprint(Chem.MolFromSmiles("CCO")),
            generator.GetFingerprint(Chem.MolFromSmiles("CCCCCCCC")),
        ]
        qdf = pd.DataFrame([{"smiles": "CCO"}])
        ldf = pd.DataFrame([{"smiles": "CCO"}, {"smiles": "CCCCCCCC"}])
        results = sss.similarity_search(query_fps, library_fps, qdf, ldf, [0], [0, 1], 1.0)
        self.assertEqual(len(results), 1)
        self.assertEqual(results[0]["Similarity"], 1.0)

    def test_threshold_validation(self):
        with self.assertRaises(ValueError):
            sss.tanimoto_similarity_search("missing.csv", "missing2.csv", "smiles", "out.csv", 1.1)


if __name__ == "__main__":
    unittest.main()
