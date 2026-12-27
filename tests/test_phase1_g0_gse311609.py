"""Offline G0b contract and multiplicity checks."""

import unittest
from tempfile import TemporaryDirectory
from pathlib import Path
import pandas as pd
from src.phase1 import g0_gse311609_intake as g


def fixture():
    sections = []
    rows = []
    for gsm, (patient, section) in g.MAP.items():
        base = dict(
            cohort=g.COHORT,
            gsm=gsm,
            patient_id=patient,
            section_id=section,
            n_cells=100,
        )
        sections.append(
            dict(
                **base,
                n_genes=len(g.FOCUS),
                median_area_um2=50,
                x_min_um=0,
                x_max_um=10,
                y_min_um=1,
                y_max_um=10,
            )
        )
        for gene in g.FOCUS:
            n = 3 if section == "B1_1" else 0
            rows.append(
                dict(
                    **base,
                    gene=gene,
                    on_panel=True,
                    n_detected=n,
                    detection_rate=n / 100,
                    lt_1pct=n < 1,
                    lt_10pct=n < 10,
                )
            )
    return pd.DataFrame(sections), pd.DataFrame(rows)


class G0b(unittest.TestCase):
    def test_multiplicity(self):
        c, d = fixture()
        g.cohort_check(c)
        self.assertEqual((len(c), c.patient_id.nunique()), (19, 17))
        self.assertEqual(c.patient_id.eq("B1").sum(), 3)
        c.loc[c.section_id == "B1_2", "patient_id"] = "B18"
        with self.assertRaises(ValueError):
            g.cohort_check(c)

    def test_isolation(self):
        for cohort in ["pdac_cosmx_16sec_13tum", "breast_xenium_2fov_n1"]:
            c, d = fixture()
            c.loc[0, "cohort"] = d.loc[0, "cohort"] = cohort
            with self.assertRaises(ValueError):
                g.cohort_check(c)
            with self.assertRaises(ValueError):
                g.screen(d)

    def test_patient_weight_and_absence(self):
        _, d = fixture()
        d.loc[d.gene == "TGFB1", "on_panel"] = False
        a, r = g.screen(d)
        self.assertEqual(r.at["B1", "PDCD1"], 0.01)
        row = a.query("patient_id=='ALL' and axis_name=='PDCD1'").iloc[0]
        self.assertEqual(row.n_patients_ge_1pct, 1)
        self.assertEqual(row.limiting_detection_rate, 0)
        absent = a[a.axis_name == "TGFB1-TGFBR1"]
        self.assertTrue(absent.limiting_detection_rate.isna().all())
        self.assertTrue(absent.primary_reason.eq("panel_absent").all())

    def test_schema(self):
        c, d = fixture()
        a, _ = g.screen(d)
        g.validate(c, d, a)
        self.assertEqual(len(a), 756)
        for bad in [a.iloc[1:], a.drop(columns="status")]:
            with self.assertRaises(ValueError):
                g.validate(c, d, bad)
        with self.assertRaises(ValueError):
            g.validate(c, d.drop(columns="detection_rate"), a)

    def test_integrity(self):
        with TemporaryDirectory() as root:
            root = Path(root)
            rows = []
            for gsm in g.MAP:
                for kind in g.SUFFIXES:
                    r = g.expected(gsm, kind)
                    p = root / r["path"]
                    p.parent.mkdir(exist_ok=True)
                    p.write_bytes(b"abcd")
                    rows.append(dict(r, bytes=4, sha256=g.sha(p)))
            g.verify(rows, root)
            p.write_bytes(b"abce")
            with self.assertRaisesRegex(ValueError, "checksum"):
                g.verify(rows, root)
            with self.assertRaises(ValueError):
                g.verify(rows[:-1], root)

    def test_download_allowlist(self):
        chunks = []
        for gsm in g.MAP:
            chunks.append(f"^SAMPLE = {gsm}\n!Sample_title = breast cancer")
            for kind in [
                *g.SUFFIXES,
                "transcripts.parquet.gz",
                "morphology.ome.tif.gz",
            ]:
                chunks.append(
                    "!Sample_supplementary_file = "
                    + g.expected(gsm, kind)["url"].replace("https:", "ftp:")
                )
        text = "\n".join(chunks)
        rows = g.discover(text)
        self.assertEqual(len(rows), 76)
        self.assertTrue(
            all(r["url"].startswith("https:") and r["kind"] in g.SUFFIXES for r in rows)
        )
        with self.assertRaises(ValueError):
            g.discover(text.replace("breast cancer", "nonmatching title", 1))


if __name__ == "__main__":
    unittest.main()
