"""Small deterministic checks for the streamed breast analysis."""

import unittest
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from scipy.spatial import distance_matrix
from src.phase1 import e1_e2_gse311609_breast as b


class Kernel(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        rng = np.random.default_rng(505)
        cls.xy = rng.uniform(0, 350, (240, 2))
        cls.lab = np.arange(240, dtype=np.int8) % 5
        cls.off, cls.nbr, cls.idx = b.graph(cls.xy)
        genes = sorted(set(sum([a.split("-") for a in b.AXES], []) + b.S))
        cls.x = pd.DataFrame(rng.integers(0, 4, (240, len(genes))), columns=genes)
        cls.perms = b.shuffle_labels(cls.lab, cls.xy, 42, 5)

    def test_permutation_contract(self):
        np.testing.assert_array_equal(
            self.perms, b.shuffle_labels(self.lab, self.xy, 42, 5)
        )
        np.testing.assert_array_equal(self.lab, self.perms[0])
        blocks = np.floor((self.xy - self.xy.min(0)) / 200)
        for lab in self.perms:
            np.testing.assert_array_equal(np.sort(lab), np.sort(self.lab))
        for tile in np.unique(blocks, axis=0):
            m = (blocks == tile).all(1)
            for lab in self.perms[6:]:
                np.testing.assert_array_equal(np.sort(lab[m]), np.sort(self.lab[m]))

    def test_kernel_bruteforce(self):
        draws = b.statistics(self.perms, self.off, self.nbr, self.x)
        dist = distance_matrix(self.xy, self.xy)
        for r in range(8):
            if r < 6:
                graph = (dist > 0) & (dist <= b.RADII[r])
            else:
                graph = np.zeros_like(dist, dtype=bool)
                for i in range(len(dist)):
                    graph[i, self.nbr[self.off[i, r] : self.off[i, r + 1]]] = True
                self.assertTrue((graph == graph.T).all())
                self.assertFalse(graph.diagonal().any())
                self.assertLessEqual(dist[graph].max(), 20 if r == 6 else 50)
            for j, labels in enumerate(self.perms):
                for a, pair in enumerate(b.AXES):
                    l, rec = pair.split("-")
                    u = labels == b.SEND[a]
                    v = labels == b.RECV[a]
                    i, k = np.nonzero(graph & u[:, None] & v[None, :])
                    expected = [
                        len(i),
                        self.x[l].values[i] @ self.x[rec].values[k],
                        self.x[l].values[u].mean() * self.x[rec].values[v].mean(),
                    ]
                    np.testing.assert_allclose(draws[j, r, a], expected)

    def test_anchor_agreement(self):
        cells = pd.DataFrame({"cell_area": np.linspace(40, 195, len(self.xy))})
        sf = np.arange(len(cells)) + 25
        labels = pd.Series(np.array(b.TYPES)[self.lab])
        inside = b.locked.spatial_compartment(self.xy, labels)
        ref, _ = b.locked.anchor_table(
            self.xy,
            labels,
            cells.cell_area.values,
            b.RADII,
            self.x[b.S].values,
            sf,
            b.S,
            intratumoral=inside,
        )
        ref = b.locked.finalise(ref, b.S)
        result = pd.concat(
            b.anchors_for(
                "GSM9509156",
                cells,
                self.xy,
                self.x,
                self.lab,
                sf,
                self.off,
                self.nbr,
                self.idx,
                b.S,
            )
        )
        for col in [
            "n_T",
            "n_cells",
            "n_T_intratumoral",
            "E_exclusion",
            "S_suppression",
            "no_compartment_support",
        ]:
            np.testing.assert_allclose(
                result[col], ref[col], atol=1e-10, equal_nan=True
            )
        for _, d in result.groupby("radius_um"):
            self.assertAlmostEqual(d.S_resid.sum(), 0)
            self.assertAlmostEqual(np.log1p(d.n_cells) @ d.S_resid, 0)
            self.assertTrue(d.is_immune_desert.eq(d.n_T < 5).all())

    def test_cluster_bootstrap_weighted_midranks(self):
        rng = np.random.default_rng(111)
        g = np.repeat(np.arange(17), np.arange(3, 20))
        x, y = rng.integers(0, 8, (2, len(g)))
        mult = np.vstack(
            [np.ones(17, dtype=int), rng.multinomial(17, np.ones(17) / 17, size=50)]
        )
        pooled = b.pooled_bootstrap(x, y, g, mult)
        brute = []
        for m in mult:
            ix = np.repeat(np.arange(len(g)), m[g])
            brute.append(spearmanr(x[ix], y[ix]).statistic)
        np.testing.assert_allclose(pooled, brute, atol=1e-12)
        data = [np.column_stack([x[g == i], y[g == i]]) for i in range(17)]
        a = b.association(data, mult)
        self.assertAlmostEqual(a["pooled"]["rho"], brute[0])
        self.assertAlmostEqual(
            a["equal_patient"]["rho"],
            np.mean([spearmanr(*v.T).statistic for v in data]),
        )
        self.assertEqual(a["pooled"]["valid_draws"], 50)

    def test_empty_clusters_and_constant_scores(self):
        m = np.array([[1, 1, 1], [0, 2, 1], [3, 0, 0], [1, 0, 2]])
        d = [np.empty((0, 2)), np.array([[0, 1], [1, 3], [2, 4]]), np.ones((3, 2))]
        report = b.association(d, m)
        self.assertEqual(report["n_patients_with_defined_rho"], 1)
        self.assertEqual(report["equal_patient"]["valid_draws"], 1)
        # Draws two and three contain no observations or only constant scores.
        self.assertEqual(report["pooled"]["valid_draws"], 1)

    def test_patient_aggregation_and_multiplicity(self):
        rng = np.random.default_rng(19)
        states = []
        for v in [1.0, 2.0, 9.0]:
            arr = rng.uniform(0.5, 1.5, (401, 8, 6, 3))
            arr[0, ...] = v
            states.append(
                dict(dist=arr, counts=np.full((8, 6), 11), det=np.ones((6, 2)))
            )
        out = b.lr_family("B1", ["B1_1", "B1_2", "B1_3"], states, set(b.AXES))
        self.assertEqual(len(out), 48)
        for row in out:
            self.assertEqual(row["n_sections"], 3)
            self.assertEqual(row["Q_obs"], 4.0)
            self.assertAlmostEqual(row["Q_block200_q"], 1 / 201)
            self.assertEqual(row["verdict"], "SUPPORTED")
        sparse = b.lr_family("B1", ["B1_1"], states[:1], set())
        self.assertTrue(all(x["verdict"] == "NOT_TESTABLE" for x in sparse))

    def test_locked_sets(self):
        # Compare locked panel membership against the independent intake registry.
        self.assertEqual(set(b.S), set(b.intake.S))
        self.assertEqual(len(b.S), 9)
        self.assertEqual(len(set(b.AXES)), 6)
        self.assertTrue((b.SEND != b.RECV).all())

    def test_all_nine_masked_before_normalization(self):
        import h5py
        from tempfile import TemporaryDirectory
        from pathlib import Path
        from unittest.mock import patch
        from scipy.sparse import csc_matrix

        gsm = "GSM9509156"
        genes = sorted(set(self.x.columns) | set(sum(b.locked.TYPING.values(), [])))
        x = pd.DataFrame(1, index=np.arange(5), columns=genes)
        with TemporaryDirectory() as root, patch.object(b.intake, "RAW", Path(root)):
            p = Path(root) / b.intake.expected(gsm, b.intake.SUFFIXES[0])["path"]
            p.parent.mkdir()

            def run():
                with h5py.File(p, "w") as f:
                    m = f.create_group("matrix")
                    a = csc_matrix(x.values.T)
                    for key in ["shape", "indices", "indptr", "data"]:
                        m[key] = getattr(a, key)
                    m["barcodes"] = np.array(["c" + str(i) for i in x.index], dtype="S")
                    m["features/name"] = np.array(genes, dtype="S")
                    m["features/feature_type"] = np.array(
                        ["Gene Expression"] * len(genes), dtype="S"
                    )
                cells = pd.DataFrame(
                    dict(
                        cell_id=["c" + str(i) for i in x.index],
                        transcript_counts=x.sum(1),
                        x_centroid=x.index,
                        y_centroid=x.index,
                    )
                )
                with patch.object(b.intake, "load_parquet", return_value=cells):
                    return b.load(gsm)[-2:]

            labels, sf = run()
            x.loc[:, b.S] = np.arange(45).reshape(5, 9)
            labels2, sf2 = run()
            np.testing.assert_array_equal(labels, labels2)
            np.testing.assert_array_equal(sf, sf2)
            np.testing.assert_array_equal(sf, x.drop(columns=b.S).sum(axis=1))
