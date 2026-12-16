"""Generate two independent annual cases, sensitivity and publication figures."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from hydro import Plant, estimate_flow, dispatch

def plot_flow(frame,year,out):
    origin="scaled power"
    import matplotlib.dates as dates
    t=pd.to_datetime(frame.timestamp_utc,utc=True)
    q=frame.q_est_m3s
    fig,(ax,info)=plt.subplots(1,2,figsize=(12,4.7),width_ratios=[3.5,1],layout="constrained")
    fig.suptitle(f"Estimated turbine flow  |  {year} {origin}",fontsize=17,fontweight="bold",color="#162e43")
    ax.plot(t,q,color="#94bcd6",lw=.55,label="15-minute estimate")
    ax.plot(t,q.rolling(96,center=True,min_periods=1).mean(),color="#d0771d",lw=1.6,label="24-hour moving average")
    ax.xaxis.set_major_locator(dates.MonthLocator())
    ax.xaxis.set_major_formatter(dates.DateFormatter("%b"))
    ax.set(xlim=(t.iloc[0],t.iloc[-1]),ylim=(0,5.1),ylabel="Estimated flow [m³/s]",xlabel="UTC   ·   Only the 15-minute estimates enter the optimiser")
    ax.grid(alpha=.15)
    ax.legend(ncol=2,loc="upper center",frameon=False,fontsize=10)
    info.set_facecolor("#edf8f7")
    info.set(xticks=[],yticks=[])
    for sp in info.spines.values(): sp.set_visible(False)
    info.text(.08,.9,f"{len(q):,} intervals",weight="bold",color="#116864",fontsize=13)
    for i,(tag,label) in enumerate([("inverted","From "+origin),("short_interpolation","Short interpolation"),("seasonal_median","Median imputation")]):
        n=(frame.quality==tag).sum()
        info.text(.08,.71-i*.265,f"{n:,}   ·   {n/len(q):.2%}",fontsize=14,color="#162e43",weight="bold")
        info.text(.08,.63-i*.265,label,fontsize=10)
    fig.savefig(out/f"inflow_{year}.png",dpi=155)
    plt.close(fig)

def plot_window(example,out,hours):
    from matplotlib.patches import Patch
    r=example.iloc[:hours*4]
    t=pd.to_datetime(r.timestamp_utc,utc=True).dt.tz_convert("Europe/Athens")
    edges=np.arange(len(r)+1)/4
    fig,axes=plt.subplots(3,1,figsize=(12,7),sharex=True)
    fig.subplots_adjust(left=.1,right=.97,top=.81,bottom=.12,hspace=.16)
    fig.suptitle(f"How storage shifts generation  |  {hours} hours",fontsize=18,fontweight="bold",color="#162e43")
    source="Greek DAM prices"
    fig.text(.5,.905,f"{source}  ·  Inferred flow  ·  36,000 m³  ·  High-uplift example from annual dispatch",ha="center")
    a,b,c=axes
    def step(ax,y,color,label):
        return ax.step(edges,np.r_[y,y.iloc[-1]],where="post",color=color,label=label,lw=1.8)[0]
    step(a,r.price_eur_mwh,"#624a96","Price")
    base=step(b,r.baseline_power_mw,"#8794a2","Without storage")
    opt=step(b,r.power_mw,"#007c80","With storage")
    initial=r.storage_end_m3.iloc[0]-r.stored_m3.iloc[0]+r.released_m3.iloc[0]
    c.plot(edges,np.r_[initial,r.storage_end_m3]/1000,color="#007c80",lw=2)
    a.set_ylabel("Price [€/MWh]")
    b.set(ylabel="Power [MW]",ylim=(-.4,8.5))
    c.set(ylabel="Storage [10³ m³]",ylim=(-2,38),yticks=[0,12,24,36])
    keys=[base,opt]
    for mode,color in [("FILL","#d6f1e7"),("DISCHARGE","#ffe7c0")]:
        keys.append(Patch(color=color,label=mode.title()))
        mask=(r["mode"]==mode).to_numpy()
        for i,j in np.flatnonzero(np.diff(np.r_[False,mask,False])).reshape(-1,2):
            for ax in axes: ax.axvspan(edges[i],edges[j],color=color,lw=0,zorder=-2)
    fig.legend(handles=keys,loc="upper center",bbox_to_anchor=(.5,.89),ncol=4,frameon=False)
    for ax in axes: ax.grid(alpha=.17)
    ticks=np.arange(0,hours+1,3 if hours==24 else 8)
    c.set_xticks(ticks,[(t.iloc[0]+pd.Timedelta(hours=int(h))).strftime("%d %b\n%H:%M") for h in ticks])
    c.set(xlim=(0,hours),xlabel="Greek local time")
    fig.savefig(out/("dispatch_window.png" if hours==72 else "dispatch_day.png"),dpi=150)
    plt.close(fig)

def study(root=Path("."), source=Path("../local_data")):
    source=Path(source)
    root=Path(root); out=root/"local_results"; out.mkdir(parents=True,exist_ok=True)
    p=Plant(); capacities=[0,12000,24000,36000]; years=[2024,2025]
    rows=[]; monthly=[]; audits=[]; example=None; colors=["#9aa8b2","#225f79","#198f87","#e29a42"]
    for year in years:
        data=pd.read_csv(source/"inputs"/f"{year}.csv.gz")
        raw=data[["timestamp_utc","observed_power_mw"]].copy()
        raw["timestamp_utc"]=pd.to_datetime(raw.timestamp_utc,utc=True)
        market=pd.read_csv(source/"prices"/f"{year}.csv")
        clock=pd.to_datetime(market.utc_start,utc=True)
        expected=pd.date_range(str(year),str(year+1),freq="15min",inclusive="left",tz="Europe/Brussels").tz_convert("UTC")
        if not expected.equals(pd.DatetimeIndex(clock)) or not np.isfinite(market.dam_eur_mwh).all():
            raise ValueError("Check timestamps or prices")
        pd.testing.assert_series_equal(raw.timestamp_utc,clock,check_names=False)
        raw["price_eur_mwh"]=market.dam_eur_mwh
        daily=raw.set_index("timestamp_utc").price_eur_mwh.tz_convert("Europe/Brussels").resample("D").mean()
        fig,ax=plt.subplots(figsize=(11,3.8),layout="constrained")
        ax.plot(daily.index,daily,color="#87adbf",lw=1,label="Daily mean")
        ax.plot(daily.index,daily.rolling(30,min_periods=1).mean(),color="#076e6d",lw=2,label="Trailing 30-day mean")
        ax.set(title=f"Greek day-ahead market   |   {year}",ylabel="Price [EUR/MWh]",xlabel="Delivery date (Europe/Brussels)")
        ax.grid(alpha=.2)
        ax.legend(ncol=2,frameon=False)
        fig.savefig(out/f"dam_{year}.png",dpi=145)
        plt.close(fig)
        for scenario in ["seasonal_median","zero"]:
            frame=estimate_flow(raw,p,scenario)
            if scenario=="seasonal_median":
                np.testing.assert_allclose(frame.q_est_m3s,data.q_est_m3s,atol=1e-9)
                np.testing.assert_allclose(p.power(frame.q_est_m3s),data.baseline_mw,atol=1e-9)
            audits.extend({"year":year,"scenario":scenario,"quality":q,"intervals":int(n)} for q,n in frame.quality.value_counts().items())
            for cap in capacities:
                r=dispatch(frame.q_est_m3s,frame.price_eur_mwh,cap,p)
                delta=r.revenue_eur-r.baseline_revenue_eur
                starts=(r['mode']=="FILL") & (r['mode'].shift(1)!="FILL")
                rows.append(dict(year=year,scenario=scenario,capacity_m3=cap,intervals=len(r),
                    baseline_eur=r.baseline_revenue_eur.sum(),revenue_eur=r.revenue_eur.sum(),
                    uplift_eur=delta.sum(),energy_mwh=r.power_mw.sum()*p.dt_seconds/3600,
                    baseline_energy_mwh=r.baseline_power_mw.sum()*p.dt_seconds/3600,
                    cycles=int(starts.sum()),max_balance_residual_m3=float(r.water_residual_m3.abs().max())))
                if scenario=="seasonal_median":
                    m=pd.DataFrame({"month":frame.timestamp_utc.dt.tz_convert("Europe/Brussels").dt.month,"baseline_eur":r.baseline_revenue_eur,"optimized_eur":r.revenue_eur,"uplift_eur":delta}).groupby("month").sum().reset_index()
                    monthly.append(m.assign(year=year,capacity_m3=cap))
                    if cap==36000 and year==2024:
                        # Representative 72 h window selected objectively by largest
                        # block uplift, disclosed rather than presented as average.
                        blocks=np.arange(len(r))//288
                        idx=int(delta.groupby(blocks).sum().idxmax())*288
                        idx=min(idx,len(r)-288)
                        example=pd.concat([frame.iloc[idx:idx+288].reset_index(drop=True),r.iloc[idx:idx+288].reset_index(drop=True)],axis=1)
                        example.to_csv(out/"dispatch_example.csv",index=False)
            if scenario=="seasonal_median":
                plot_flow(frame,year,out)
                fig,axes=plt.subplots(2,1,figsize=(12,6),sharex=True,layout="constrained")
                fig.suptitle(f"{year}   |   No-storage generation and inferred flow",weight="bold",fontsize=17)
                for ax,v,label in zip(axes,[data.baseline_mw,data.q_est_m3s],["Power [MW]","Flow [m³/s]"]):
                    t=frame.timestamp_utc
                    mask=frame.quality!="inverted"
                    ax.plot(t,v,color="#a4c7da",lw=.6,label="15 min")
                    ax.plot(t,v.rolling(96,center=True,min_periods=1).mean(),color="#006c74",lw=1.6,label="24 h mean")
                    ax.scatter(t[mask],v[mask],s=4,color="#e19939",label="Imputed",zorder=4)
                    ax.set(ylabel=label,xlim=(t.iloc[0],t.iloc[-1]),ylim=(0,1.15*v.max()))
                    ax.grid(alpha=.15)
                axes[0].legend(ncol=3,loc="upper right",fontsize=9)
                axes[1].set_xlabel("UTC   ·   Derived from scaled operating data")
                fig.savefig(out/f"baseline_{year}.png",dpi=145)
                plt.close(fig)
                frame.to_csv(out/f"model_inputs_{year}.csv.gz",index=False,compression={"method":"gzip","mtime":0})
    summary=pd.DataFrame(rows)
    summary["marginal_eur"]=summary.groupby(["year","scenario"]).uplift_eur.diff().fillna(0)
    summary["marginal_eur_per_m3"]=summary.marginal_eur/12000
    summary["uplift_pct"]=100*summary.uplift_eur/summary.baseline_eur
    summary.to_csv(out/"annual_summary.csv",index=False)
    m=pd.concat(monthly,ignore_index=True);m.to_csv(out/"monthly_summary.csv",index=False)
    pd.DataFrame(audits).to_csv(out/"data_quality.csv",index=False)
    plt.rcParams.update({"font.size":11,"axes.spines.top":False,"axes.spines.right":False,
                         "axes.titleweight":"bold","figure.facecolor":"white"})
    a=summary[summary.scenario=="seasonal_median"]; b=summary[summary.scenario=="zero"]
    fig,ax=plt.subplots(1,2,figsize=(11,4.7),layout="constrained")
    for i,(year,g) in enumerate(a.groupby("year")):
        ax[0].plot(g.capacity_m3/1000,g.uplift_eur/1000,marker="o",lw=2.5,color=colors[i+1],label=str(year))
        z=b[b.year==year];ax[0].plot(z.capacity_m3/1000,z.uplift_eur/1000,ls="--",color=colors[i+1],alpha=.5)
        g=g.iloc[1:];offset=(-.18 if i==0 else .18)
        bars=ax[1].bar(np.arange(1,4)+offset,g.marginal_eur/1000,width=.34,color=colors[i+1],label=str(year))
        ax[1].bar_label(bars,fmt="%.1f",padding=3,fontsize=9)
    ax[0].set(xlabel="Storage capacity [thousand m³]",ylabel="Annual added gross revenue [k€]",xticks=[0,12,24,36])
    ax[0].set_title("Total value of reservoir storage");ax[0].legend(loc="lower right")
    ax[0].text(.03,.94,"Dashed: zero-flow sensitivity",transform=ax[0].transAxes,va="top",fontsize=9)
    ax[1].set(xlabel="Additional 12,000 m³ chamber",ylabel="Incremental gross revenue [k€ / year]",xticks=[1,2,3],ylim=(min(0,a.marginal_eur.min()*.00125),a.marginal_eur.max()*.0013))
    ax[1].set_title("Value of each additional chamber");ax[1].legend()
    for x in ax: x.grid(axis="y",alpha=.22);x.set_axisbelow(True)
    fig.suptitle("Reservoir sizing | Greek DAM prices and inferred flows",fontsize=16,fontweight="bold")
    fig.savefig(out/"capacity_value.png",dpi=170);plt.close(fig)
    for hours in (24,72): plot_window(example,out,hours)
    q,power=p.curve()
    x=q/p.q_max
    eta=p.efficiency(x)
    pd.DataFrame(dict(relative_flow=x,q_m3s=q,turbine_efficiency=eta,
        net_head_m=p.head_m*(1-p.loss*x*x),power_mw=power)).to_csv(out/"pelton_curve.csv",index=False)
    fig,ax=plt.subplots(1,2,figsize=(11,4.4),layout="constrained")
    ax[0].plot(x*100,eta*100,color=colors[2],lw=2.5)
    ax[0].axvspan(48,52,color=colors[3],alpha=.3,label="Interpolation across branches")
    ax[0].set(xlabel="Design flow [%]",ylabel="Turbine efficiency [%]",title="Two-nozzle Pelton")
    ax[1].plot(q,power,lw=2.7,color=colors[1])
    ax[1].scatter(p.q_target,p.power(p.q_target),color=colors[3],zorder=3,label=f"Discharge target {p.power(p.q_target):.2f} MW")
    ax[1].set(xlabel="Turbine flow [m³/s]",ylabel="Electrical power [MW]",title="Power versus flow")
    for axis in ax:
        axis.legend(loc="lower right",fontsize=9)
        axis.grid(alpha=.2)
    fig.suptitle("ESHA efficiency approximation | 234.43 m gross head",fontweight="bold")
    fig.savefig(out/"power_flow_curve.png",dpi=160);plt.close(fig)
    subset=m[(m.year==2024)&(m.capacity_m3==36000)]
    fig,ax=plt.subplots(figsize=(10,4.5),layout="constrained")
    ax.bar(subset.month,subset.uplift_eur/1000,color=colors[2]);ax.set(xlabel="Month",ylabel="Additional gross revenue [k€]",xticks=np.arange(1,13),title="Monthly storage value | 36,000 m³, 2024 DAM")
    ax.grid(axis="y",alpha=.2);ax.set_axisbelow(True)
    fig.savefig(out/"monthly_uplift.png",dpi=160);plt.close(fig)
    return summary

if __name__=="__main__":
    import argparse
    parser=argparse.ArgumentParser(description="Run historical full-year dispatch.")
    parser.add_argument("--historical",action="store_true",help="Historical operation is the default.")
    parser.add_argument("--source",type=Path,default=Path("../local_data"))
    args=parser.parse_args()
    print(study(source=args.source).to_string(index=False))
