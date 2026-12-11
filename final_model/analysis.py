"""Regenerate the final submission's data and scientific figures."""
import argparse
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from numpy.testing import assert_allclose
from scipy.optimize import root

from SUAR_Model import param_names, substances
from suard import A, R, S, U
from run_all import population_results
from final_model.model import (GROUPS, MONTH, annual_incidence, campus, environment,
    expected_outcomes, first_passage, fit, metrics, monthly, outcome_arrays, simulate_sequence,
    transient_fundamental)

ROOT = Path(__file__).resolve().parents[1]
SUBMISSION = ROOT/"final_submission"
LABELS = ("Alcohol","Vaping","Marijuana","Opioids")
SEED = 4470
GROUP_SIZE = 250
REPEATS = 150
METRICS = ("NewUse","EndActive","NewA","EndA","MonthsA")


def validation(model, sequence, values):
    result = model.solve()
    times = np.linspace(0,4,49)
    assert_allclose(result.sol(times).sum(axis=0),1000)
    assert result.sol(times).min()>=0
    assert_allclose(result.sol(times),model.solve(tol=2e-11).sol(times),atol=0.00003)
    z = model.equilibrium()
    assert_allclose(z,model.homogeneous_branches()["Positive initiation"],atol=2e-7)
    u = z[0,1:]
    numeric = root(model.reduced_rhs,u*1.07)
    assert numeric.success
    assert_allclose(numeric.x,u,atol=1e-6)
    jac=model.jacobian(z)
    dx=np.eye(3)*1e-3
    numerical_jac=np.column_stack([(model.reduced_rhs(u+e)-model.reduced_rhs(u-e))/.002 for e in dx])
    assert_allclose(jac,numerical_jac,atol=1e-8)
    assert np.linalg.eigvals(jac).real.max()<0
    for ratio in (.96,1.04):
        sweep=type(model)(model.rates.copy(),model.initial,model.groups)
        sweep.rates[0,1]=0
        sweep.rates[0,2:4]*=ratio/model.threshold()
        branches=sweep.homogeneous_branches()
        zero=np.linalg.eigvals(sweep.jacobian(branches["Substance-free"])).real.max()
        active=np.linalg.eigvals(sweep.jacobian(branches["Nonzero branch"])).real.max()
        assert (ratio-1)*zero>0 and (ratio-1)*active<0
    assert_allclose(sum(values[f"Months{s}"] for s in "SUAR"),48)
    assert_allclose(sum(values[f"End{s}"] for s in "SUAR"),1)
    forward=np.linalg.multi_dot(list(sequence))
    assert_allclose(forward[:,A],values["EndA"])
    if not np.allclose(sequence[0],sequence[-1]):
        assert np.max(np.abs(forward-np.linalg.multi_dot(list(sequence[::-1]))))>1e-6
    cdf,mass,conditional,restricted=first_passage(sequence,A)
    assert mass.min()>=-1e-14 and cdf.max()<=1+1e-14
    assert np.isnan(conditional[A]) and restricted[A]==0
    assert_allclose(mass.sum(axis=0),cdf[-1]-cdf[0])
    transient,n,exits=transient_fundamental(sequence,A)
    assert_allclose(exits,cdf[-1,transient])
    assert_allclose(n.sum(axis=1),restricted[transient])
    assert_allclose(values["EntriesA"],values["EndA"]-np.eye(4)[:,A]+values["Recoveries"])


def samples(rng, sequence, initial, labels, exact_counts, records):
    n=GROUP_SIZE*REPEATS
    starts=rng.choice(4,n,p=initial)
    uniforms=rng.random((n,len(sequence)))
    paths=simulate_sequence(sequence,starts,uniforms)
    assert_allclose(paths[:10],simulate_sequence(sequence,starts[:10],uniforms[:10]))
    assert paths.shape==(n,49)
    for i,path in enumerate(paths[:GROUP_SIZE],1):
        records["trajectories"].append(dict(**labels,Student=i,
            **{f"M{m}":"SUAR"[state] for m,state in enumerate(path)}))
    for key, samples in outcome_arrays(paths).items():
        mean=samples.mean()
        se=samples.std(ddof=1)/np.sqrt(n)
        assert abs(mean-exact_counts[key])<=5*se+1/n
        totals=samples.reshape(REPEATS,GROUP_SIZE).sum(axis=1)
        if key.startswith("Months"):
            totals=totals/GROUP_SIZE
        else:
            variance=GROUP_SIZE*exact_counts[key]*(1-exact_counts[key])
            assert abs(totals.var(ddof=1)-variance)<.45*variance+1
        for i,count in enumerate(totals,1):
            records["repetitions"].append(dict(**labels,Replicate=i,Measure=key,Value=count))


def alternative_models(name,group,model,base,initial,records):
    labels=dict(Substance=name,Group=group)
    factors=GROUPS[group]
    rates=model.rates[0]
    peers=environment(model.solve())
    simulations = [("Average peers", rates,np.repeat(peers.mean(axis=0)[None,:],48,axis=0),MONTH,factors,initial),
        ("Weekly",rates,environment(model.solve(),1/52),1/52,factors,initial),
        ("All initially S",rates,peers,MONTH,factors,np.eye(4)[S])]
    all_s=type(model)(model.rates.copy(),np.array([[1000.,0,0,0]]),model.groups)
    simulations.append(("Campus starts all S",rates,environment(all_s.solve()),MONTH,factors,initial))
    for i,tune in enumerate(param_names):
        for multiplier in (.8,1.2):
            varied=type(model)(model.rates.copy(),model.initial,model.groups)
            varied.rates[0,i]*=multiplier
            simulations.append((f"{tune} x {multiplier:g}",varied.rates[0],
                                 environment(varied.solve()),MONTH,factors,initial))
    for i,label in enumerate(("susceptibility","access")):
        for multiplier in (.8,1.2):
            varied=list(factors)
            varied[i]*=multiplier
            simulations.append((f"{label} x {multiplier:g}",rates,peers,MONTH,varied,initial))
    for scenario,r,exposure,step,factor,mix in simulations:
        outcomes=expected_outcomes(metrics(monthly(r,exposure,step,factor),step),mix)
        records["robustness"].append(dict(**labels,Scenario=scenario,**outcomes,
            **{f"Delta{k}":outcomes[k]-base[k] for k in METRICS}))
    for mechanism in ("Prevention","Progression","Recovery support"):
        for strength in (.2,.4):
            for scope in ("Individual only","Campus and individual","Targeted"):
                if scope=="Targeted" and mechanism!="Recovery support":
                    continue
                modified=rates.copy()
                if scope!="Targeted" or factors[1]<1:
                    if mechanism=="Prevention":
                        modified[1:4]*=1-strength
                    elif mechanism=="Progression":
                        modified[4]*=1-strength
                    else:
                        modified[6]*=1+strength
                        modified[7]*=1-strength/2
                exposure=peers
                if scope=="Campus and individual":
                    exposure=environment(type(model)(modified[None,:],model.initial,model.groups).solve())
                if scope=="Targeted" and factors[1]>1:
                    assert_allclose(modified,rates)
                sequence=monthly(modified,exposure,factors=factors)
                values=expected_outcomes(metrics(sequence),initial)
                records["interventions"].append(dict(**labels,Mechanism=mechanism,Strength=strength,Scope=scope,
                    **values,**{f"Delta{k}":values[k]-base[k] for k in METRICS}))


def analyze(out=SUBMISSION, targets_path=None):
    out=Path(out)
    data=out/"data"
    data.mkdir(parents=True,exist_ok=True)
    targets=pd.read_csv(targets_path or SUBMISSION/"data/initiation_targets.csv")
    records=defaultdict(list,{key:[] for key in ("population","equilibria","threshold_branches",
                                                  "population_sensitivity","population_intervention")})
    rng=np.random.default_rng(SEED)
    provenance=[]
    for name,info in substances.items():
        selection=targets[targets.Substance==name].sort_values("Year")
        scale,diagnostics=fit(info,selection) if len(selection) else (1,[])
        original=campus(info)
        final=campus(info,scale)
        pop=final.solve()
        peers=environment(pop)
        initial=final.initial[0]/1000
        old_peers=environment(original.solve())
        old_pop=original.solve().sol(4)
        new_pop=pop.sol(4)
        records["refinement"].append(dict(Substance=name,Scale=scale,OriginalR0=original.threshold(),
            FinalR0=final.threshold(),OriginalCampusActive=old_pop[1:3].sum(),FinalCampusActive=new_pop[1:3].sum()))
        for row,old,new in zip(selection.itertuples(),annual_incidence(original),annual_incidence(final)):
            records["calibration"].append(dict(Substance=name,StudyMeasure=row.StudyMeasure,
                Year=row.Year,Role=row.Role,Observed=row.Incidence,SE=row.SE,Original=old,Final=new))
        for start,(sol,loss,jac) in zip((.1,1,2,4),diagnostics):
            records["optimizer"].append(dict(Substance=name,Start=start,Scale=sol,Loss=loss,JacobianNorm=jac))
        population_results(name,dict(info,params=dict(zip(param_names,final.rates[0]))),final,final.equilibrium()[0],pop,records)
        for group,factors in GROUPS.items():
            labels=dict(Substance=name,Group=group)
            sequence=monthly(final.rates[0],peers,factors=factors)
            values=metrics(sequence)
            validation(final,sequence,values)
            expected=expected_outcomes(values,initial)
            old_values=metrics(monthly(original.rates[0],old_peers,factors=factors))
            records["group_cohort"].append(dict(**labels,**expected))
            records["original_group_cohort"].append(dict(**labels,**expected_outcomes(old_values,initial)))
            for n,p in enumerate(sequence):
                for state,row in zip("SUAR",p):
                    records["monthly_matrices"].append(dict(**labels,Month=n,From=state,**dict(zip("SUAR",row))))
            cdf,mass,_,_=first_passage(sequence,A)
            for state,i in (("S",S),("U",U),("A",A),("R",R)):
                records["individual"].append(dict(**labels,Start=state,**{k:v[i] for k,v in values.items()}))
                for n,y in enumerate(cdf[:,i]):
                    records["first_passage"].append(dict(**labels,Start=state,Month=n,CDF=y,
                                                         Mass=mass[n-1,i] if n else y))
            samples(rng,sequence,initial,labels,expected,records)
            alternative_models(name,group,final,expected,initial,records)
        provenance.extend(provenance_rows(name,info,final,scale,bool(len(selection))))
    frames={key:pd.DataFrame(values) for key,values in records.items()}
    frames["cohort_summary"]=cohort_summary(frames["repetitions"],frames["group_cohort"])
    frames["elasticity"]=elasticities(frames["robustness"],frames["group_cohort"])
    for key, frame in frames.items():
        frame.to_csv(data/f"{key}.csv",index=False,float_format="%.10g")
    pd.DataFrame(provenance).to_csv(out/"Parameter_Provenance.csv",index=False,float_format="%.10g")
    figures(frames,out)
    (data/"validation.txt").write_text("Passed conservation, nonnegativity, equilibrium root, reduced Jacobian, "
        "stability exchange, matrix stochasticity (every scenario), chronological propagation, first-passage masses, "
        "restricted and conditional time, occupation, transition counts, cohort variance, reproducibility and Monte Carlo checks.\n")
    return frames


def provenance_rows(name,info,final,scale,fitted):
    rows=[]
    definitions=("turnover","independent initiation","peer influence from U","peer influence from A",
                 "progression U to A","cessation U to R","recovery A to R","relapse R to U")
    doi="https://doi.org/10.1080/00952990.2017.1310219"
    for i,(key,desc) in enumerate(zip(param_names,definitions)):
        original=info["params"][key]
        value=final.rates[0,i]
        estimated=fitted and i in (1,2,3)
        rows.append(dict(Substance=name,Symbol=key,Definition=desc,Unit="per year",Original=original,
                         Final=value,ScenarioLow=.8*value,ScenarioHigh=1.2*value,
                         Source=doi if estimated else "Historical SUAR assumptions",
                         Observation="Table 1 years 2–3 among previous never-users" if estimated else "",
                         Method=f"Shared initiation scale {scale:.6f}" if estimated else "Retained baseline",
                         Assumption="Historical component ratio fixed" if estimated else "Hypothetical",
                         Status="Indirectly calibrated" if estimated else "Assumed",
                         Limitation=("Proxy: nonmedical prescription analgesics" if estimated and "Opioids" in name
                          else "Historical single campus; components not separately identified" if estimated
                          else "Scenario perturbations are not confidence bounds")))
    for symbol,value in zip("SUAR",info["y0"]):
        rows.append(dict(Substance=name,Symbol=f"{symbol}(0)",Definition="Entry count under baseline state definition",
            Unit="students",Original=value,Final=value,Source="Historical SUAR starting mix",
            Method="Held fixed; all-S alternative",Assumption="Equal mix across groups",Status="Assumed",
            Limitation="No matched entrant data combining lifetime initiation, current use and addiction"))
    for group,f in GROUPS.items():
        for label,value in zip(("Peer modifier","Recovery modifier"),f):
            rows.append(dict(Substance=name,Symbol=f"{label}: {group}",Definition="Rate multiplier",
                Unit="dimensionless",Original=1,Final=value,ScenarioLow=.8*value,ScenarioHigh=1.2*value,
                Source="Centered factorial scenario",Method="Hypothetical 0.75 / 1.25",
                Assumption="Equal 250 students per group",Status="Assumed",
                Limitation="No data estimating the model's specific rate multiplier"))
    return rows


def cohort_summary(repetitions, group):
    aggregated=repetitions.groupby(["Substance","Measure","Replicate"]).Value.sum().reset_index()
    summary=[]
    for (name,key),rows in aggregated.groupby(["Substance","Measure"]):
        month=key.startswith("Months")
        weights=group.loc[group.Substance==name,key]
        expected=weights.mean()*(1 if month else 1000)
        values=rows.Value/(4 if month else 1)
        sd=values.std(ddof=1)
        se=sd/np.sqrt(REPEATS)
        if not month:
            analytic_sd=np.sqrt(GROUP_SIZE*(weights*(1-weights)).sum())
            assert abs(values.mean()-expected)<5*se+.01
        else:
            analytic_sd=np.nan
        summary.append(dict(Substance=name,Measure=key,Expected=expected,Demo=values.iloc[0],
            MCMean=values.mean(),MCSE=se,MCLow95=values.mean()-1.96*se,MCHigh95=values.mean()+1.96*se,
            CohortSD=sd,AnalyticalCohortSD=analytic_sd,CohortLow95=values.quantile(.025),
            CohortHigh95=values.quantile(.975)))
    return pd.DataFrame(summary)


def elasticities(robustness, group):
    rows=[]
    for row in group.itertuples(index=False):
        frame=robustness[(robustness.Substance==row.Substance)&(robustness.Group==row.Group)].set_index("Scenario")
        for parameter in (*param_names,"susceptibility","access"):
            for outcome in METRICS:
                baseline=getattr(row,outcome)
                diff=frame.loc[f"{parameter} x 1.2",outcome]-frame.loc[f"{parameter} x 0.8",outcome]
                rows.append(dict(Substance=row.Substance,Group=row.Group,Parameter=parameter,Outcome=outcome,
                    Baseline=baseline,RawDifference=diff,Elasticity=diff/(.4*baseline) if abs(baseline)>1e-9 else np.nan))
    return pd.DataFrame(rows)


def figures(frames,out):
    folder=out/"figures"
    folder.mkdir(exist_ok=True)
    plt.rcParams.update({"font.size":11,"axes.spines.top":False,"axes.spines.right":False})
    colors=[item["color"] for item in substances.values()]

    def save(fig,name):
        fig.savefig(folder/f"{name}.png",dpi=220,bbox_inches="tight")
        plt.close(fig)

    fig,axes=plt.subplots(2,2,figsize=(10,6),layout="constrained")
    for ax,name in zip(axes.flat,substances):
        frame=frames["population"].query("Substance==@name and Scenario=='Open baseline'")
        for state,color in zip("SUAR",colors):
            ax.plot(frame.Year,frame[state],color=color,label=state)
        ax.set(title=name,xlabel="Year",ylabel="Students",ylim=(0,1000))
    axes[0,0].legend(ncol=4,frameon=False)
    save(fig,"Population")

    fig,axes=plt.subplots(1,4,figsize=(12,3),layout="constrained")
    for ax,(name,short,color) in zip(axes,zip(substances,LABELS,colors)):
        frame=frames["threshold_branches"].query("Substance==@name and Physical")
        for branch in ("Substance-free","Nonzero branch"):
            f=frame.query("AlphaRatio==0 and Branch==@branch")
            for stable,style in ((True,"-"),(False,"--")):
                values=f[f.MaxEigenvalue<=1e-9] if stable else f[f.MaxEigenvalue>=-1e-9]
                ax.plot(values.Multiplier,values.ActivePercent,style,color=color,lw=2)
        positive=frame.query("AlphaRatio==1")
        ax.plot(positive.Multiplier,positive.ActivePercent,":",color="#6c7788",lw=1.8)
        threshold=frames["equilibria"].query("Substance==@name").CriticalMultiplier.item()
        ax.axvline(threshold,color=".34",alpha=.6,lw=.8)
        ax.set(title=f"{short}: {threshold:.2f}×",xlabel="Peer-rate multiplier")
    axes[0].set_ylabel("Active use (%)")
    save(fig,"Bifurcations")

    fig,axs=plt.subplots(1,2,figsize=(10,3.4),layout="constrained")
    for ax,key,scale,title in zip(axs,("DeltaNewA","DeltaMonthsA"),(100,1),
            ("Fewer new addiction cases per 100","Fewer addicted months per student")):
        frame=frames["interventions"].query("Strength==.4 and Scope=='Individual only'")
        grid=frame.groupby(["Substance","Mechanism"])[key].mean().unstack().reindex(substances)
        for i,(mechanism,cl) in enumerate(zip(("Prevention","Progression","Recovery support"),
                                              ("#15766c","#b75138","#675e9a"))):
            ax.bar(np.arange(4)+.23*(i-1),-scale*grid[mechanism],width=.21,color=cl,label=mechanism)
        ax.axhline(0,color=".3",lw=.7)
        ax.set(title=title,xticks=range(4),xticklabels=LABELS)
    axs[0].legend(frameon=False,fontsize=9)
    save(fig,"Interventions")

    fig,axes=plt.subplots(1,2,figsize=(9,3.5),layout="constrained")
    for ax,(name,frame) in zip(axes,frames["calibration"].groupby("Substance",sort=False)):
        ax.errorbar(frame.Year,100*frame.Observed,yerr=100*frame.SE,fmt="o",label="Observed ± SE")
        ax.plot(frame.Year,100*frame.Original,"--s",label="Original")
        ax.plot(frame.Year,100*frame.Final,"-^",label="Revised")
        ax.axvspan(3.7,4.3,color=".85",alpha=.5)
        ax.set(title=name,xticks=(2,3,4),xlabel="Study year",ylabel="New use among never-users (%)")
    axes[0].legend(frameon=False,fontsize=9)
    save(fig,"Calibration")

    fig,axes=plt.subplots(1,2,figsize=(10,3.8),layout="constrained")
    for ax,outcome,title in zip(axes,("NewA","MonthsA"),("New addiction","Addicted months")):
        e=frames["elasticity"].query("Outcome==@outcome and Group=='Low peer / Low access'")
        grid=e.pivot(index="Parameter",columns="Substance",values="Elasticity").reindex(columns=substances)
        vmax=np.abs(grid.to_numpy()).max()
        m=ax.imshow(grid,cmap="RdBu_r",vmin=-vmax,vmax=vmax,aspect="auto")
        ax.set(title=title,yticks=range(len(grid)),yticklabels=grid.index,xticks=range(4),xticklabels=LABELS)
        fig.colorbar(m,ax=ax,shrink=.65)
    save(fig,"Sensitivity")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=SUBMISSION)
    args=parser.parse_args()
    analyze(args.output)
