"""Independent, reproducible full-cycle reservoir scheduling benchmark."""
from dataclasses import dataclass
import numpy as np
import pandas as pd

@dataclass(frozen=True)
class Plant:
    """Illustrative design with ESHA two-nozzle Pelton efficiency."""
    head_m: float = 234.43047097193252
    q_max: float = 4.25
    q_target: float = 4.055020011215794
    dt_seconds: int = 900
    peak: float = .90
    generator: float = .97
    loss: float = .05

    def efficiency(self,x):
        # Approximate visual readings from ESHA (2004), Fig. 6.30.
        # Linear bridge across the two branches. See FORMULATION.md.
        flow=[0,.05,.10,.15,.20,.25,.30,.35,.40,.45,.48,.52,.60,.70,.80,.90,.95,1.]
        ratio=[0,.65,.78,.88,.92,.95,.97,.983,.988,.99,.987,.953,.972,.989,.998,1.,.998,.99]
        return self.peak*np.interp(x,flow,ratio)

    def curve(self):
        x=np.linspace(0,1,1001)
        q=x*self.q_max
        head=self.head_m*(1-self.loss*x**2)
        power=1000*9.81*q*head*self.efficiency(x)*self.generator/1e6
        if not np.all(np.diff(power)>0):
            raise ValueError("P(Q) must be strictly increasing for inversion.")
        return q, power

    def power(self, q):
        x,y = self.curve()
        return np.interp(q,x,y)

def estimate_flow(frame, plant=Plant(), scenario="seasonal_median"):
    """Invert monotone P(Q). Use known-only data to impute missing samples."""
    obs = frame.observed_power_mw.to_numpy()
    q_curve,p_curve = plant.curve()
    good = np.isfinite(obs) & (obs>=0) & (obs<=p_curve[-1])
    if not good.any(): raise ValueError("No valid power observations")
    q = np.full(len(obs),np.nan); q[good]=np.interp(obs[good],p_curve,q_curve)
    original=q.copy(); quality=np.where(good,"inverted","missing").astype(object)
    if scenario=="strict":
        if (~good).any(): raise ValueError("Missing or out-of-range observations")
    elif scenario=="zero":
        q[~good]=0; quality[~good]="zero_assumption"
    elif scenario=="seasonal_median":
        month=frame.timestamp_utc.dt.month.to_numpy()
        for start,end in zip(np.flatnonzero(np.diff(np.r_[False,~good,False].astype(int))==1),
                             np.flatnonzero(np.diff(np.r_[False,~good,False].astype(int))==-1)):
            if (end-start<=8 and start>0 and end<len(q)
                and abs(original[start-1]-original[end])<=.3*max(original[start-1],original[end],1e-9)):
                q[start:end]=np.linspace(original[start-1],original[end],end-start+2)[1:-1]
                quality[start:end]="short_interpolation"
            else:
                local=original[max(0,start-7*96):min(len(q),end+7*96)]
                local=local[np.isfinite(local)]
                if len(local)<12: local=original[(month==month[start])&good]
                if not len(local): local=original[good]
                q[start:end]=np.median(local); quality[start:end]="seasonal_median"
    else: raise ValueError("Unknown scenario")
    out=frame.copy(); out["q_proxy_m3s"]=original;out["q_est_m3s"]=q;out["quality"]=quality
    return out

def endpoint(cumulative, capacity):
    """First end boundary reaching inventory increment, for each start."""
    targets=cumulative[:-1]+capacity
    return np.searchsorted(cumulative,targets-1e-8,side="left")

def dispatch(inflow, price, capacity, plant=Plant()):
    """Exact longest path for fixed complete cycles (not a general MILP)."""
    q=np.asarray(inflow,float); price=np.asarray(price,float)
    if (q.ndim!=1 or price.shape!=q.shape or len(q)==0 or not np.isfinite(q).all()
        or not np.isfinite(price).all() or np.any(q<0) or not np.isfinite(capacity) or capacity<0):
        raise ValueError("Invalid input")
    if not 0<plant.q_target<=plant.q_max or plant.dt_seconds<=0:
        raise ValueError("Invalid plant parameters")
    n=len(q); sec=plant.dt_seconds; dt=sec/3600
    baseline=plant.power(np.minimum(q,plant.q_max)); target=float(plant.power(plant.q_target))
    # Water per slot; normal-mode value and incremental discharge value.
    incoming=q*sec; deficit=np.maximum(plant.q_target-q,0)*sec
    normal_revenue=price*baseline*dt; premium=price*(target-baseline)*dt
    cum=lambda v: np.r_[0,np.cumsum(v)]
    ca,cd,cr,cp=map(cum,(incoming,deficit,normal_revenue,premium))
    inventory=np.zeros(n+1); mode=np.full(n,"NORMAL",dtype="U9")
    fraction=np.zeros(n); stored=np.zeros(n); released=np.zeros(n)
    if capacity:
        fill_end=endpoint(ca,capacity); discharge_end=endpoint(cd,capacity)
        # States index 0 empty, 1 full. Edges lead strictly forward in time.
        value=np.full((2,n+1),-np.inf); value[0,-1]=0
        jump=np.zeros((2,n),int)
        for t in range(n-1,-1,-1):
            value[:,t]=value[:,t+1]
            j=fill_end[t]
            if incoming[t]>0 and t<j<=n:
                v=value[1,j]- (cr[j]-cr[t])
                if v>value[0,t]+1e-9:
                    value[0,t]=v; jump[0,t]=j
            j=discharge_end[t]
            if deficit[t]>0 and t<j<=n:
                last=j-1
                if deficit[last]>0:
                    f=np.clip((capacity-(cd[last]-cd[t]))/deficit[last],0,1)
                    v=value[0,j]+cp[last]-cp[t]+f*premium[last]
                    if v>value[1,t]+1e-9:
                        value[1,t]=v; jump[1,t]=j
        t=0; state=0
        while t<n:
            j=jump[state,t]
            if j==0:
                inventory[t+1]=inventory[t];t+=1;continue
            if state==0:
                mode[t:j]="FILL"
                for k in range(t,j):
                    stored[k]=min(incoming[k],max(capacity-inventory[k],0))
                    inventory[k+1]=inventory[k]+stored[k]
                state=1
            else:
                mode[t:j]="DISCHARGE"
                for k in range(t,j):
                    fraction[k]=min(1,inventory[k]/deficit[k]) if deficit[k]>0 else 1
                    released[k]=fraction[k]*deficit[k]
                    inventory[k+1]=max(0,inventory[k]-released[k])
                state=0
            t=j
        optimal_increment=float(value[0,0])
    else: optimal_increment=0.
    # FILL remains off through the final full interval; fractional discharge
    # returns to baseline for the rest of the final interval.
    normal_fraction=1-(mode=="FILL")-fraction
    power=baseline*normal_fraction+target*fraction
    turbine=(np.minimum(q,plant.q_max)*normal_fraction+plant.q_target*fraction)*sec
    spill=incoming+released-stored-turbine
    revenue=price*power*dt
    residual=np.diff(inventory)-stored+released
    water_error=np.max(np.abs(residual))
    if (abs(inventory[-1])>1e-5 or inventory.max()>capacity+1e-5 or spill.min()<-1e-5
        or water_error>1e-5 or abs(np.sum(revenue-normal_revenue)-optimal_increment)>1e-4):
        raise AssertionError("Infeasible schedule or objective reconstruction mismatch")
    return pd.DataFrame({"mode":mode,"discharge_fraction":fraction,"storage_end_m3":inventory[1:],
        "stored_m3":stored,"released_m3":released,"turbine_m3":turbine,"spill_m3":spill,
        "baseline_power_mw":baseline,"power_mw":power,"baseline_revenue_eur":normal_revenue,
        "revenue_eur":revenue,"water_residual_m3":residual})
