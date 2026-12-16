import unittest
from functools import lru_cache
import numpy as np
import pandas as pd
from hydro import Plant, dispatch, estimate_flow

def enumerate_cycles(q, prices, capacity, p):
    """Independent exhaustive recursion; no cumulative sums or searchsorted."""
    normal=p.power(np.minimum(q,p.q_max)); target=float(p.power(p.q_target))
    dt=p.dt_seconds/3600
    @lru_cache(None)
    def recurse(t,full):
        if t==len(q): return -np.inf if full else 0.
        best=recurse(t+1,full)
        if not full and q[t]>0:
            remaining=capacity; gain=0.
            for j in range(t,len(q)):
                remaining-=q[j]*p.dt_seconds
                gain-=prices[j]*normal[j]*dt
                if remaining<=1e-8:
                    best=max(best,gain+recurse(j+1,True));break
        elif full and q[t]<p.q_target:
            remaining=capacity;gain=0.
            for j in range(t,len(q)):
                d=max(p.q_target-q[j],0)*p.dt_seconds
                frac=min(1.,remaining/d) if d>0 else 1.
                gain+=frac*prices[j]*(target-normal[j])*dt
                remaining-=min(remaining,d)
                if remaining<=1e-8:
                    best=max(best,gain+recurse(j+1,False));break
        return best
    return recurse(0,False)

class StudyTests(unittest.TestCase):
    def test_pelton(self):
        p=Plant()
        q,w=p.curve()
        self.assertTrue(np.all(np.diff(w)>0))
        self.assertAlmostEqual(w[0],0)
        self.assertAlmostEqual(w[-1],8.025)
        self.assertAlmostEqual(p.power(p.q_target),7.75)
        self.assertAlmostEqual(max(p.efficiency(q/p.q_max)),.9)
    def test_exact_against_enumeration(self):
        p=Plant();rng=np.random.default_rng(59)
        for i in range(50):
            q=rng.choice([0,.4,.8,1.3,2.4,4.2,4.5],12)
            price=rng.choice([-30,0,20,80,150],12)
            cap=float(rng.choice([500,1200,2400]))
            r=dispatch(q,price,cap,p)
            actual=(r.revenue_eur-r.baseline_revenue_eur).sum()
            self.assertAlmostEqual(actual,enumerate_cycles(q,price,cap,p),places=7)
            np.testing.assert_allclose(q*p.dt_seconds+r.released_m3,
                r.turbine_m3+r.stored_m3+r.spill_m3,atol=1e-7)
            self.assertAlmostEqual(r.storage_end_m3.iloc[-1],0,places=7)
    def test_fractional_discharge_and_fill(self):
        p=Plant(q_max=2.,q_target=2.0)
        r=dispatch([1.,1.],[-100.,200.],450,p)
        self.assertEqual(list(r['mode']),['FILL','DISCHARGE'])
        self.assertAlmostEqual(r.discharge_fraction.iloc[-1],.5)
        self.assertAlmostEqual(r.power_mw.iloc[0],0)
        self.assertAlmostEqual(r.spill_m3.iloc[0],450)
    def test_zero_storage_normal(self):
        r=dispatch([.5,3],[-30,300],0)
        np.testing.assert_allclose(r.power_mw,r.baseline_power_mw)
    def test_gap_imputation_preserves_observations(self):
        q=np.linspace(.25,3,200)
        power=Plant().power(q)
        power[8:10]=np.nan
        power[80:100]=np.nan
        raw=pd.DataFrame(dict(timestamp_utc=pd.date_range("2024-01-01",periods=200,freq="15min",tz="UTC"),observed_power_mw=power))
        f=estimate_flow(raw)
        mask=f.quality=='inverted'
        np.testing.assert_allclose(f.q_est_m3s[mask],q[mask])
        self.assertTrue(np.isfinite(f.q_est_m3s).all())
        zero=estimate_flow(raw,scenario="zero")
        self.assertTrue((zero.q_est_m3s[~mask]==0).all())
    def test_invalid_input(self):
        with self.assertRaises(ValueError): dispatch([1,-1],[1,1],1000)

if __name__=="__main__": unittest.main()
