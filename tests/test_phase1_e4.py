"""Network-free tests for the dry-run E4 spatial-ablation contract."""

import unittest

import numpy as np
import pandas as pd

from src.phase1.e4_spatial_ablation_contract import (
    BOOTSTRAP_DRAWS,
    BOOTSTRAP_SEED,
    GRAPH_SCALE_LADDER,
    LOCAL_RAM_LIMIT_BYTES,
    LOCAL_VRAM_LIMIT_BYTES,
    _symmetric_edge_index,
    evaluate_e4_stop_rule,
    profile_section_graphs,
    rewire_edge_index_by_degree_distance,
)


class TestMemoryProfiler(unittest.TestCase):
    def setUp(self):
        self.xy = np.array([
            [0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [1.0, 1.0],
            [3.0, 0.0], [4.0, 0.0], [3.0, 1.0], [4.0, 1.0],
            [6.0, 0.0], [7.0, 0.0], [6.0, 1.0], [7.0, 1.0],
            [20.0, 20.0],
        ])
        self.meta = {
            "patient_ids": ["P1"] * len(self.xy),
            "section_ids": ["S1"] * len(self.xy),
            "fov_ids": ["N13"] * 8 + ["N14"] * 5,
            "component_ids": ["c1"] * 4 + ["c2"] * 4 + ["c3"] * 4 + ["c4"],
        }

    def test_exact_ladder_bytes_isolation_and_partitions(self):
        result = profile_section_graphs(self.xy, feature_count=7, **self.meta)
        self.assertEqual(tuple(result["graph"]), tuple(item[0] for item in GRAPH_SCALE_LADDER))
        self.assertEqual(result["n_nodes"].tolist(), [13] * len(GRAPH_SCALE_LADDER))
        self.assertEqual(result["feature_matrix_bytes_float32"].tolist(), [13 * 7 * 4] * 8)
        self.assertTrue((result["n_cross_partition_edges"] == 0).all())
        for column in (
            "n_cross_patient_edges",
            "n_cross_section_edges",
            "n_cross_fov_edges",
            "n_cross_component_edges",
        ):
            self.assertTrue((result[column] == 0).all())
        self.assertTrue((result["isolated_node_fraction"] > 0).all())
        self.assertTrue((result["graph_density"] >= 0).all())
        for row in result.itertuples(index=False):
            self.assertEqual(
                row.edge_index_bytes_int64,
                row.n_directed_edges * 2 * np.dtype(np.int64).itemsize,
            )
            self.assertEqual(row.n_directed_edges, 2 * row.n_undirected_edges)
            self.assertEqual(row.gpu_limit_bytes, LOCAL_VRAM_LIMIT_BYTES)
            self.assertEqual(row.ram_limit_bytes, LOCAL_RAM_LIMIT_BYTES)
            self.assertEqual(row.gpu_budget_status, "PASS_GRAPH_INPUTS_ONLY")
            self.assertEqual(row.ram_budget_status, "PASS_GRAPH_INPUTS_ONLY")

    def test_invalid_inputs_are_rejected(self):
        with self.assertRaises(ValueError):
            profile_section_graphs(self.xy, feature_count=0, **self.meta)
        with self.assertRaises(ValueError):
            profile_section_graphs(self.xy, feature_count=2, patient_ids=["P1"] * 12 + ["P2"])
        with self.assertRaises(ValueError):
            profile_section_graphs(np.array([[0.0, 0.0], [0.0, 0.0]]), feature_count=1)

    def test_over_budget_feature_estimates_warn_without_allocating(self):
        result = profile_section_graphs(self.xy, feature_count=1_000_000_000, **self.meta)
        self.assertTrue((result["gpu_budget_status"] == "WARN_EXCEEDS_8GB_VRAM").all())
        self.assertTrue((result["ram_budget_status"] == "WARN_EXCEEDS_16GB_RAM").all())


class TestStratifiedRewiring(unittest.TestCase):
    def setUp(self):
        angles = np.arange(6) * (2 * np.pi / 6)
        left = np.column_stack((np.cos(angles), np.sin(angles)))
        right = left + np.array([6.0, 0.0])
        self.xy = np.vstack((left, right))
        pairs = np.array(
            [(i, (i + 1) % 6) for i in range(6)]
            + [(6 + i, 6 + (i + 1) % 6) for i in range(6)],
            dtype=np.int64,
        )
        self.edge_index = _symmetric_edge_index(pairs)
        self.patient = ["P1"] * 12
        self.section = ["S1"] * 12
        self.fov = ["F1"] * 6 + ["F2"] * 6
        self.component = ["c1"] * 6 + ["c2"] * 6

    def test_rewire_preserves_degree_distance_bins_and_isolation(self):
        before_degree = np.bincount(self.edge_index.ravel(), minlength=len(self.xy))
        rewired, report = rewire_edge_index_by_degree_distance(
            self.xy,
            self.edge_index,
            patient_ids=self.patient,
            section_ids=self.section,
            fov_ids=self.fov,
            component_ids=self.component,
            target_swaps=20,
            max_attempts=2000,
            seed=42,
            distance_bin_edges_um=(0.0, 2.0, np.inf),
        )
        after_degree = np.bincount(rewired.ravel(), minlength=len(self.xy))
        np.testing.assert_array_equal(after_degree, before_degree)
        self.assertGreater(report["accepted_swaps"], 0)
        self.assertTrue(report["degree_preserved"])
        self.assertTrue(report["distance_bin_counts_preserved"])
        self.assertEqual(report["n_self_loops"], 0)
        self.assertEqual(report["cross_patient_edges"], 0)
        self.assertEqual(report["cross_section_edges"], 0)
        self.assertEqual(report["cross_fov_edges"], 0)
        self.assertEqual(report["cross_component_edges"], 0)
        self.assertEqual(rewired.shape, self.edge_index.shape)

    def test_invalid_cross_fov_or_self_loop_edges_are_rejected(self):
        cross_fov = self.edge_index.copy()
        cross_fov = np.column_stack((cross_fov, np.array([[0, 8], [8, 0]])))
        with self.assertRaises(ValueError):
            rewire_edge_index_by_degree_distance(
                self.xy,
                cross_fov,
                patient_ids=self.patient,
                section_ids=self.section,
                fov_ids=self.fov,
                component_ids=self.component,
                target_swaps=1,
            )

        self_loop = np.column_stack((self.edge_index, np.array([[0, 0], [0, 0]])))
        with self.assertRaises(ValueError):
            rewire_edge_index_by_degree_distance(
                self.xy,
                self_loop,
                patient_ids=self.patient,
                section_ids=self.section,
                fov_ids=self.fov,
                component_ids=self.component,
                target_swaps=1,
            )


class TestStopRule(unittest.TestCase):
    @staticmethod
    def scores(deltas):
        n = len(deltas)
        return pd.DataFrame({
            "patient_id": [f"P{i:02d}" for i in range(n)],
            "graph_score": np.full(n, 0.5) + np.asarray(deltas),
            "baseline_score": np.full(n, 0.5),
        })

    def test_locked_delta_r2_gate_unlocks_only_after_both_conditions(self):
        positive = evaluate_e4_stop_rule(
            self.scores(np.full(13, 0.02)),
            baseline_name="strongest E3 tabular/DeepSets",
            metric_name="delta_r2",
        )
        self.assertEqual(positive["verdict"], "UNLOCK_ESCALATION")
        self.assertEqual(positive["practical_threshold"], 0.01)
        self.assertEqual(positive["bootstrap_draws"], BOOTSTRAP_DRAWS)
        self.assertEqual(positive["seed"], BOOTSTRAP_SEED)
        self.assertGreater(positive["paired_patient_bootstrap_ci95_lower"], 0)

        small = evaluate_e4_stop_rule(
            self.scores(np.full(13, 0.005)),
            baseline_name="strongest E3 tabular/DeepSets",
            metric_name="delta_r2",
        )
        self.assertEqual(small["verdict"], "REJECT_GNN_USE_TABULAR")
        self.assertGreater(small["paired_patient_bootstrap_ci95_lower"], 0)
        self.assertLess(small["point_estimate_graph_minus_baseline"], 0.01)

        negative = evaluate_e4_stop_rule(
            self.scores(np.full(13, -0.01)),
            baseline_name="strongest E3 tabular/DeepSets",
            metric_name="delta_r2",
        )
        self.assertEqual(negative["verdict"], "REJECT_GNN_USE_TABULAR")
        self.assertLessEqual(negative["paired_patient_bootstrap_ci95_lower"], 0)

    def test_bootstrap_is_deterministic_and_binary_threshold_is_explicit(self):
        scores = self.scores(np.linspace(0.02, 0.04, 13))
        first = evaluate_e4_stop_rule(
            scores,
            baseline_name="strongest E3 DeepSets",
            metric_name="average_precision",
            practical_threshold=0.01,
        )
        second = evaluate_e4_stop_rule(
            scores.sample(frac=1.0, random_state=3),
            baseline_name="strongest E3 DeepSets",
            metric_name="average_precision",
            practical_threshold=0.01,
        )
        self.assertEqual(first["paired_patient_bootstrap_ci95_lower"], second["paired_patient_bootstrap_ci95_lower"])
        self.assertEqual(first["paired_patient_bootstrap_ci95_upper"], second["paired_patient_bootstrap_ci95_upper"])
        with self.assertRaises(ValueError):
            evaluate_e4_stop_rule(
                scores,
                baseline_name="strongest E3 DeepSets",
                metric_name="average_precision",
            )
        with self.assertRaises(ValueError):
            evaluate_e4_stop_rule(
                scores,
                baseline_name="strongest E3 DeepSets",
                metric_name="delta_r2",
                practical_threshold=0.02,
            )
        with self.assertRaises(ValueError):
            evaluate_e4_stop_rule(
                scores,
                baseline_name="strongest E3 DeepSets",
                metric_name="average_precision",
                practical_threshold="0.01",
            )

    def test_duplicate_patients_and_nonfinite_scores_are_rejected(self):
        duplicate = self.scores([0.02, 0.03])
        duplicate.loc[1, "patient_id"] = duplicate.loc[0, "patient_id"]
        with self.assertRaises(ValueError):
            evaluate_e4_stop_rule(
                duplicate,
                baseline_name="E3",
                metric_name="delta_r2",
            )
        invalid = self.scores([0.02, np.nan])
        with self.assertRaises(ValueError):
            evaluate_e4_stop_rule(
                invalid,
                baseline_name="E3",
                metric_name="delta_r2",
            )


if __name__ == "__main__":
    unittest.main()
