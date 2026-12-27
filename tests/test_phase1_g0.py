"""Small, network-free G0 tests independent of patient files."""

import unittest

import numpy as np

from src.phase1.g0_intake_and_detectability import (
    classify,
    disks,
    predictor_matrix,
    validate_cells,
)


class TestIntake(unittest.TestCase):
    def test_empty(self):
        with self.assertRaises(ValueError):
            validate_cells([], np.empty((0, 2)), "um")

    def test_duplicate_or_blank_id(self):
        for ids in (["x", "x"], ["x", " "], ["x", None]):
            with self.subTest(ids=ids), self.assertRaises(ValueError):
                validate_cells(ids, np.zeros((2, 2)), "um")

    def test_nonfinite(self):
        for value in [np.nan, np.inf, -np.inf]:
            with self.subTest(value=value), self.assertRaises(ValueError):
                validate_cells(["x"], np.array([[1, value]]), "um")

    def test_pixels(self):
        with self.assertRaises(ValueError):
            validate_cells(["x"], np.zeros((1, 2)), "px")
        validate_cells(["x"], np.zeros((1, 2)), "microns")

    def test_mask_before_normalization(self):
        x = np.array([[1, 5, 3], [0, 2, 0], [4, 100, 0]])
        args = (["A", "held", "B"], {"held"})
        before = predictor_matrix(x, *args)
        x[:, 1] = [500000, 0, 1]
        after = predictor_matrix(x, *args)
        self.assertEqual(before.tobytes(), after.tobytes())
        np.testing.assert_allclose(before, np.log1p([[2500, 7500], [0, 0], [10000, 0]]))

    def test_disk_boundary_and_retained_zeros(self):
        d = disks(
            np.array([[0.0, 0], [65, 0], [131, 0]]),
            ["T_cell", "other_immune", "unknown"],
        )
        self.assertEqual(d["n_disks"], 3)
        self.assertEqual(d["disk_t_cell_fraction_zero"], 1 / 3)
        self.assertEqual(d["disk_tumor_fraction_zero"], 1)
        self.assertEqual(d["disk_immune_median"], 2)

    def test_missing_gene(self):
        for missing in (None, {"panel_present": False}):
            self.assertEqual(
                classify(missing, {"panel_present": True}, 100),
                ("NOT_TESTABLE", "panel_absent"),
            )

    def test_floor_boundaries(self):
        g = dict(panel_present=True, detection_rate=0.01)
        for n, reason in [
            (24, "insufficient_t_cells_lt_25"),
            (25, "insufficient_t_cells_lt_100_low_power"),
            (99, "insufficient_t_cells_lt_100_low_power"),
            (100, "testable_meets_g0_floor"),
        ]:
            self.assertEqual(classify(g, g, n)[1], reason)
        self.assertEqual(
            classify(g, g, 100, True)[1], "single_patient_n1_no_pop_inference"
        )
        self.assertEqual(
            classify(g, dict(g, near_background=True), 100)[1],
            "near_background_negprobe",
        )
        self.assertEqual(
            classify(g, dict(g, detection_rate=0.0099), 100)[1],
            "extreme_sparsity_lt_1pct",
        )


if __name__ == "__main__":
    unittest.main()
