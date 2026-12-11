import unittest

import numpy as np
import pandas as pd
from numpy.testing import assert_allclose

from SUAR_Model import substances, suar_system
from individual_dtmc import STATES, absorb, exact, sample, transition
from run_all import CONFIG, GROUPS, MONTHS, ONE, ROOT, modify
from suard import A, S, U, College, integrate


class RevisionChecks(unittest.TestCase):
    def test_population(self):
        for name, info in substances.items():
            with self.subTest(name=name):
                model = College.build(info, ONE)
                rates = model.rates[0]
                initial = np.array(info["y0"])/1000
                normalized = integrate(lambda t,y: suar_system(t,y,*rates), (0,4), initial)
                ts = np.linspace(0,4,49)
                result = model.solve().sol(ts)
                assert_allclose(result,1000*normalized.sol(ts),atol=2e-6)
                assert_allclose(result.sum(axis=0),1000)
                self.assertGreaterEqual(result.min(),0)
                assert_allclose(result,model.solve(tol=2e-11).sol(ts),atol=2e-6)
                matches = model.homogeneous_branches()["Positive initiation"]
                assert_allclose(model.equilibrium(),matches,atol=1e-7)

    def test_markov_and_income_assignment(self):
        self.assertEqual(STATES, ("S","U","A","R"))
        for name, info in substances.items():
            rates = College.build(info, ONE).rates[0]
            lower,higher = [modify(rates,group) for group in GROUPS]
            assert_allclose(lower[:6],higher[:6])
            self.assertLess(lower[6],higher[6])
            for group in GROUPS:
                baseline = modify(rates,group)
                targeted = modify(rates,group,"Targeted",.5)
                assert_allclose(targeted[:6],baseline[:6])
                if group == "Higher income":
                    assert_allclose(baseline,targeted)
                else:
                    assert_allclose(targeted[6:],baseline[6:]*[1.5,.8])
                for rate in (baseline,targeted):
                    p,_ = transition(rate,np.array([.25,.1]))
                    self.assertGreaterEqual(p.min(),0)
                    assert_allclose(p.sum(axis=1),1)
                    assert_allclose(np.linalg.matrix_power(p,0),np.eye(4))
                    assert_allclose(absorb(p,A)[A],np.eye(4)[A])
                    metrics = exact([p]*MONTHS)
                    assert_allclose(metrics["EndA"],np.linalg.matrix_power(p,MONTHS)[:,A])
                    assert_allclose(sum(metrics[f"Months{s}"] for s in STATES),MONTHS)
            uniforms=np.random.default_rng(CONFIG["seed"]).random((100,MONTHS))
            states=np.full(100,A)
            p,_=transition(lower,np.array([.25,.1]))
            first=sample(p,states,uniforms)
            assert_allclose(first,sample(p,states,uniforms))
            self.assertEqual(first.shape,(100,49))

    def test_generated_results_and_mc(self):
        path=ROOT/"outputs"
        tab = lambda name: pd.read_csv(path/"tables"/f"{name}.csv")
        analytic=tab("individual")
        for row in tab("simulation").itertuples(index=False):
            match=analytic.query("Substance == @row.Substance and Income == @row.Income and Start == @row.Start")
            v=match[row.Outcome].item()
            self.assertLess(abs(v-row.Estimate),5*row.SE+1/row.N)
        paths=tab("trajectories")
        self.assertEqual(len(paths),4000)
        self.assertTrue((paths.groupby(["Substance","Income"]).size()==500).all())
        matrices=pd.read_csv(path/"matrices/monthly.csv")
        assert_allclose(matrices[list(STATES)].sum(axis=1),1)
        self.assertTrue((matrices[list(STATES)]>=0).all().all())
        self.assertEqual(len(matrices.query("Scenario == 'Baseline'")),32)
        for row in matrices.query("Scenario == 'Baseline'").groupby(["Substance","Income"]):
            self.assertEqual(tuple(row[1].From),STATES)
        intervention=tab("interventions").query("Income == 'Higher income' and Scenario == 'Targeted'")
        assert_allclose(intervention["ChangeMonthsA"],0,atol=1e-13)
        assert_allclose(intervention["ChangeEverA"],0,atol=1e-13)
        mixed=analytic.query("Start == 'Mixed'")
        self.assertTrue((mixed.ContinuousEverA+1e-12>=mixed.EverA).all())
        eq=tab("equilibria")
        self.assertTrue((eq.MaxEigenvalue<0).all())
        self.assertTrue(((eq.R0*eq.CriticalMultiplier-1).abs()<1e-8).all())


if __name__=="__main__":
    unittest.main()
