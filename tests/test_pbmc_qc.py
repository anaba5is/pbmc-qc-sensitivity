import io
import unittest

from pbmc_qc import CellMetrics, Policy, evaluate, histogram, read_cell_metrics


class MatrixTests(unittest.TestCase):
    def test_sparse_counts_accumulate_per_barcode(self):
        matrix = io.StringIO(
            "%%MatrixMarket matrix coordinate integer general\n"
            "% synthetic data\n"
            "3 3 5\n"
            "3 1 4\n"
            "1 1 7\n"
            "1 2 2\n"
            "2 2 1\n"
            "3 2 2\n"
        )
        cells = read_cell_metrics(matrix, {3}, (3, 3))
        self.assertEqual(cells, [CellMetrics(2, 11, 4), CellMetrics(3, 5, 2), CellMetrics()])

    def test_rejects_count_mismatch(self):
        matrix = io.StringIO("%%MatrixMarket matrix coordinate integer general\n2 2 2\n1 1 1\n")
        with self.assertRaisesRegex(ValueError, "declared 2 entries and supplied 1"):
            read_cell_metrics(matrix, set(), (2, 2))


class PolicyTests(unittest.TestCase):
    def test_threshold_edges_and_overlapping_failures(self):
        cells = [
            CellMetrics(200, 100, 4),     # lower gene edge is included
            CellMetrics(2499, 1000, 49),  # both upper cutoffs are almost met
            CellMetrics(199, 100, 0),     # below the lower edge
            CellMetrics(2500, 100, 4),    # exact upper gene cutoff
            CellMetrics(2500, 100, 5),    # exact both upper cutoffs
            CellMetrics(1000, 100, 5),    # exact upper mitochondrial cutoff
            CellMetrics(),               # below lower edge and zero UMIs
        ]
        result = evaluate(cells, Policy(2500, 5))

        self.assertEqual(result.input_barcodes, 7)
        self.assertEqual(result.retained, 2)
        self.assertEqual(result.retained_pct, "28.5714")
        self.assertEqual(result.excluded_any, 5)
        self.assertEqual(result.below_min_genes, 2)
        self.assertEqual(result.at_or_above_max_genes, 2)
        self.assertEqual(result.at_or_above_max_mito_pct, 2)
        self.assertEqual(result.zero_umis, 1)
        self.assertEqual(result.failed_multiple, 2)


class HistogramTests(unittest.TestCase):
    def test_bins_are_lower_inclusive_and_upper_exclusive(self):
        self.assertEqual(histogram([0, 0.999, 1, 1.999], (0, 1, 2)), [2, 2])
        with self.assertRaisesRegex(ValueError, "falls outside"):
            histogram([2], (0, 1, 2))


if __name__ == "__main__":
    unittest.main()
