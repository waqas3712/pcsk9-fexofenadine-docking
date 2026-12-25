import json
import tempfile
import unittest
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
import workflow as w

class WorkflowTests(unittest.TestCase):
    def test_supplied_data(self):
        with tempfile.TemporaryDirectory() as tmp:
            out=Path(tmp)/"results"
            w.analyze(w.ROOT/"data/original",out)
            j=json.loads((out/"summary.json").read_text())
            self.assertEqual([m["rows"] for m in j["metrics"]],[201,573,201])
            for m,x in zip(j["metrics"],[0.15546522786069653,0.0702783595113438,3.5870646766169156]):
                self.assertAlmostEqual(m["mean"],x)
            self.assertEqual(j["hydrogen_bond_diagnostic"]["frames_where_hbonds_exceed_reported_pairs"],60)
            with self.assertRaises(ValueError): w.analyze(w.ROOT/"data/original",out)

    def test_md_effort(self):
        p=w.md_plan(8,12,.002,50)
        self.assertEqual(p["estimated_feasible_ns"],3.2)
        self.assertEqual(p["estimated_feasible_steps"],1600000)
        self.assertEqual(p["target_estimated_hours_excluding_reserve"],150)

    def test_dock_budget(self):
        p=w.docking_profiles(4,120,2)["profiles"]
        self.assertEqual([x["rough_estimated_minutes"] for x in p],[2.0,24.0,80.0])
        self.assertTrue(all(x["fits_budget_with_20pct_reserve"] for x in p))

    def test_example_rejects_unfilled_box(self):
        with self.assertRaisesRegex(ValueError,"center"):
            w.load_dock(w.ROOT/"config/docking.example.json")

    def test_benchmark_parser(self):
        with tempfile.TemporaryDirectory() as tmp:
            log=Path(tmp)/"run.log"
            log.write_text("Performance:        8.000     3.000\n")
            self.assertEqual(w.performance_from_log(log),8)
            log.write_text("no performance")
            with self.assertRaises(ValueError): w.performance_from_log(log)

    def test_no_missing_tpr(self):
        with self.assertRaisesRegex(ValueError,"validated"):
            w.md_run(Path("absent.tpr"),Path("unused"),1,False,False,"gmx",None)

    def test_bad_xvg(self):
        with tempfile.TemporaryDirectory() as tmp:
            f=Path(tmp)/"bad.xvg"
            f.write_text("0 nan\n")
            with self.assertRaises(ValueError): w.xvg(f,2)

if __name__=="__main__":
    unittest.main()
