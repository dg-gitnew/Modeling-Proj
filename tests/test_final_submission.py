import unittest

import numpy as np
import pandas as pd
from numpy.testing import assert_allclose

from SUAR_Model import substances
from final_model.analysis import SUBMISSION
from final_model.model import (annual_incidence, campus, first_passage, metrics, monthly,
                               simulate_sequence, transient_fundamental)
from suard import A, R, S, U


class FinalSubmissionTests(unittest.TestCase):
    def test_unreachable_first_hit(self):
        seq = [np.eye(4)]*48
        cdf, masses, conditional, restricted = first_passage(seq,A)
        assert_allclose(cdf[-1],[0,0,1,0])
        assert_allclose(masses,0)
        assert np.isnan(conditional).all()
        assert_allclose(restricted,[48,48,0,48])

    def test_known_chronological_product(self):
        first=np.eye(4)
        second=np.eye(4)
        first[S]=np.eye(4)[U]
        second[U]=np.eye(4)[A]
        result=metrics([first,second])
        assert result["EndA"][S]==1 and result["ConditionalMonthsToA"][S]==2
        assert result["MonthsS"][S]==1 and result["MonthsU"][S]==1
        assert result["MonthsA"][S]==0 and result["EntriesA"][S]==1
        assert metrics([second,first])["EndA"][S]==0
        ids,n,b=transient_fundamental([first,second],A)
        assert b[ids.index(S)]==1 and n[ids.index(S)].sum()==2
        paths=simulate_sequence([first,second],np.array([S,R]),np.full((2,2),.5))
        assert_allclose(paths,[[S,U,A],[R,R,R]])

    def test_invalid_step_fails(self):
        r=campus(substances["Alcohol"]).rates[0]
        with self.assertRaises(ValueError):
            monthly(r,np.array([[.5,.2]]),step=100)

    def test_calibration_and_results(self):
        data=SUBMISSION/"data"
        fit=pd.read_csv(data/"calibration.csv")
        for name,rows in fit.groupby("Substance"):
            before=((rows.Original-rows.Observed)/rows.SE)**2
            after=((rows.Final-rows.Observed)/rows.SE)**2
            assert after[rows.Role=="Fit"].sum()<before[rows.Role=="Fit"].sum()
            assert set(rows.query("Role=='Holdout'").Year)=={4}
            scale=pd.read_csv(data/"refinement.csv").set_index("Substance").loc[name,"Scale"]
            assert_allclose(annual_incidence(campus(substances[name],scale)),rows.Final,atol=1e-10)
        summary=pd.read_csv(data/"cohort_summary.csv").pivot(index="Substance",columns="Measure",values="Expected")
        assert_allclose(summary.PriorUse+summary.NewUse,summary.EverUse)
        assert (summary.EndActive<=summary.EverUse).all()
        assert (summary.NewA<=summary.EverA).all()
        subgroup=pd.read_csv(data/"interventions.csv")
        untouched=subgroup.query("Scope=='Targeted' and Group.str.contains('High access')",engine="python")
        assert_allclose(untouched.DeltaMonthsA,0)
        assert len(pd.read_csv(data/"trajectories.csv"))==4000


if __name__=="__main__":
    unittest.main()
