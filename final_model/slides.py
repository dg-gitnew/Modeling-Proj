"""Build the ten final slides and their companion script."""
import matplotlib.pyplot as plt
from presentation.build_slides import INK,MUTED,PALE,TEAL,Slides
from final_model.analysis import SUBMISSION
from final_model.documents import compile_document,read,short


def formulas(name,lines,figsize,size):
    fig=plt.figure(figsize=figsize)
    for i,tex in enumerate(lines):
        fig.text(.015,1-(i+.75)/len(lines),"$"+tex+"$",fontsize=size,color=INK)
    fig.savefig(SUBMISSION/"figures"/f"{name}.png",transparent=True,dpi=260,bbox_inches="tight",pad_inches=.04)
    plt.close(fig)


def symbolic_matrix():
    entries = [
        (r"1-h\lambda_{g,n}", r"h\lambda_{g,n}", "0", "0"),
        ("0", r"1-h(\gamma+\delta_1)", r"h\gamma", r"h\delta_1"),
        ("0", "0", r"1-h\delta_{2,g}", r"h\delta_{2,g}"),
        ("0", r"h\rho", "0", r"1-h\rho"),
    ]
    fig, ax = plt.subplots(figsize=(7, 2))
    ax.set(xlim=(0, 7), ylim=(0, 2))
    ax.axis("off")
    columns = (1.65, 3.25, 4.73, 6.12)
    ax.text(.02, .84, r"$P_{g,n}=$", fontsize=15, color=INK)
    for x,label in zip(columns,"SUAR"):
        ax.text(x,1.87,label,ha="center",fontsize=13,color=TEAL)
    for y,label,row in zip((1.47,1.08,.69,.30),"SUAR",entries):
        ax.text(.85,y,label,ha="center",va="center",fontsize=13,color=TEAL)
        for x,entry in zip(columns,row):
            ax.text(x,y,"$"+entry+"$",ha="center",va="center",fontsize=14,color=INK)
    for x,sign in ((1.02,1),(6.88,-1)):
        ax.plot([x+.10*sign,x,x,x+.10*sign],[1.69,1.69,.1,.1],color=INK,lw=1.3)
    fig.savefig(SUBMISSION/"figures"/"Slide_Matrix.png",transparent=True,dpi=260,bbox_inches="tight",pad_inches=.04)
    plt.close(fig)


def deck():
    formulas("Slide_ODE",[
        r"S'=\mu N-(\mu+\lambda)S",r"U'=\lambda S+\rho R-(\mu+\gamma+\delta_1)U",
        r"A'=\gamma U-(\mu+\delta_2)A",r"R'=\delta_1 U+\delta_2 A-(\mu+\rho)R",
        r"\lambda=\alpha+\beta_U U/N+\beta_A A/N"],(7,2.6),19)
    formulas("Slide_Markov",[
        r"h=1/12,\quad t_n=n/12,\quad u_n=U(t_n)/N,\quad a_n=A(t_n)/N",
        r"\lambda_{g,n}=\alpha+c_g(\beta_Uu_n+\beta_Aa_n),\quad \delta_{2,g}=d_g\delta_2",
        r"\phi_{g,n+1}=\phi_{g,n}P_{g,n}"],(7,1.35),17)
    symbolic_matrix()
    formulas("Slide_Methods",[
        r"(s,u,a,r)=(S,U,A,R)/N",
        r"a^*=ku^*,\quad r^*=\ell u^*,\quad s^*=1-Hu^*",
        r"k=\frac{\gamma}{\mu+\delta_2},\quad\ell=\frac{\delta_1+\delta_2k}{\mu+\rho}",
        r"H=1+k+\ell,\quad B=\beta_U+k\beta_A,\quad R_0=\frac{B}{\mu H}"],(5,2.3),17)
    formulas("Slide_Individual_Tools",[
        r"\phi_{48}=\phi_0P_0P_1\cdots P_{47}",
        r"\Pr(T_A\leq n)=\widetilde{\phi}_{n}^{\,A}",
        r"M_A=\sum_{n=0}^{47}\mathbf{1}_{\{X_n=A\}},\quad \mathrm{E}[M_A]=\sum_{n=0}^{47}\phi_n^A"],(5,1.7),17)
    formulas("Slide_Fit",[
        r"\min_{0.01\leq c\leq5}\sum_{j=2}^{3}\left(\frac{\widehat y_j(c)-y_j}{\mathrm{SE}_j}\right)^2"],(5,.6),19)
    s=Slides(SUBMISSION,SUBMISSION/"figures","Speaker_Notes.md","Presentation")
    s.start("1 · Statement of the problem","Modeling substance use among college students")
    s.text(.75,2.12,"How do peers, student traits and substance-specific",27,INK,True)
    s.text(.75,2.71,"rates shape use, and where can intervention help?",27,INK,True)
    s.rect(.74,4.00,11.85,1.37,PALE)
    for x,name,line in ((1.01,"1,000 students","Campus counts and student paths"),
        (4.86,"Four substances","Alcohol · vaping · marijuana · opioids"),
        (9.06,"Four years","Monthly student observations")):
        s.text(x,4.21,name,22,TEAL,True)
        s.text(x,4.77,line,12,MUTED)
    s.end()

    s.start("2 · Mathematical model","Population SUAR: an open campus")
    for x,state,label in zip((.9,3.94,6.98,10.02),"SUAR",("Never used","Casual use","Addicted","Recovered")):
        s.rect(x,1.9,2.42,.95,PALE)
        s.text(x+.14,2.0,state,24,TEAL,True)
        s.text(x+.67,2.16,label,14)
    for y,line in ((3.10,"μ  Student turnover       α  Independent initiation"),
                   (3.52,"β_U, β_A  Peer effects from casual and addicted users"),
                   (3.94,"γ  Progression       δ₁  Casual-use cessation"),
                   (4.36,"δ₂  Addiction recovery       ρ  Relapse")):
        s.text(.90,y,line,15)
    s.text(.90,5.10,"1,000 campus places · Homogeneous mixing",16,TEAL,True)
    s.text(.90,5.53,"Susceptible arrivals replace departures.",15)
    s.text(.90,5.94,"Mean residence: 4 years · Substance-specific rates",14,MUTED)
    s.image("Slide_ODE",7.04,3.03,5.55,3.30)
    s.end()

    s.start("2 · Mathematical model","Monthly probabilities track changing peers")
    s.image("Slide_Markov",.71,1.78,6.83,1.10)
    s.image("Slide_Matrix",.71,3.08,6.83,2.27)
    s.text(7.77,1.88,"Four groups · 250 students each",17,TEAL,True)
    s.text(7.77,2.26,"c: peer susceptibility   ·   d: recovery access",12,MUTED)
    s.table(7.85,2.78,[(0,"Peer / access"),(2.72,"c"),(3.59,"d")],
            [("Low / low","0.75","0.75"),("Low / high","0.75","1.25"),
             ("High / low","1.25","0.75"),("High / high","1.25","1.25")],.44,4.77)
    s.text(7.77,5.30,"Hypothetical multipliers.",13,MUTED)
    s.text(.84,6.06,"48 transitions in a fixed cohort · Each edge uses annual rate × one month",15,TEAL,True)
    s.end()

    s.start("3 · Mathematical techniques and tools","Equilibria, first passage and calibration")
    s.text(.80,1.89,"Population · Equilibrium reduction",18,TEAL,True)
    s.image("Slide_Methods",.76,2.25,5.58,2.09)
    s.text(.81,4.51,"Jacobian eigenvalues test local stability.",14,MUTED)
    s.text(6.60,1.89,"Student · Ordered monthly products",18,TEAL,True)
    s.image("Slide_Individual_Tools",6.56,2.29,5.88,1.70)
    s.text(6.63,4.09,"Tₐ: first month in A · Mₐ: months spent in A",13)
    s.text(6.63,4.45,"Make A absorbing for first passage.",13,MUTED)
    s.rect(.74,5.08,11.90,1.48,PALE)
    s.text(.93,5.25,"Fit one shared initiation scale",15,TEAL,True)
    s.image("Slide_Fit",.93,5.71,4.73,.69)
    scales=read("refinement").set_index("Substance").Scale
    s.text(6.22,5.33,f"Marijuana: {scales['Marijuana']:.3f}   ·   Opioid proxy: {scales['Unprescribed Opioids']:.3f}",15)
    s.text(6.22,5.74,"Fit Years 2–3; withhold Year 4.",13,MUTED)
    s.text(6.22,6.07,"Predicted vs. observed incidence, weighted by 1/SE².",12,MUTED)
    s.end()

    s.start("4 · Results of the model","Peer feedback has a threshold")
    op=read("equilibria").query("Substance=='Unprescribed Opioids'").iloc[0]
    s.text(.78,1.92,f"Opioid proxy: peer-only R₀ = {op.R0:.2f}, critical multiplier = {op.CriticalMultiplier:.2f}×.",20,TEAL,True)
    s.image("Bifurcations",.75,2.53,11.86,3.37)
    s.text(.81,5.97,"Colored α = 0: solid stable, dashed unstable · Gray dotted α > 0",15,MUTED)
    active=read("refinement").query("Substance=='Unprescribed Opioids'").FinalCampusActive.item()
    s.text(.81,6.37,f"Baseline with independent initiation: about {active:.0f} active opioid users at year four.",14,TEAL,True)
    s.end()

    s.start("4 · Results of the model","Use among 1,000 students by graduation")
    c=read("cohort_summary")
    rows=[]
    for name,values in c.groupby("Substance",sort=False):
        v=values.set_index("Measure")
        rows.append((short(name),f"{v.loc['PriorUse','Expected']:.0f}",f"{v.loc['NewUse','Expected']:.0f}",
            f"{v.loc['EverUse','Expected']:.0f}",f"{v.loc['EverUse','MCMean']:.0f}",f"{v.loc['NewA','Expected']:.0f}"))
    s.table(.9,2.22,[(0,"Substance"),(3.05,"Used at entry"),(4.85,"New use"),(6.32,"Ever use"),
        (7.78,"Ever use · MC"),(9.68,"New addiction")],rows,.60,11.5)
    s.text(.87,5.72,"Fixed cohort: four groups of 250. Counts are expected unless marked MC.",16,TEAL,True)
    s.text(.87,6.13,"MC averages 150 simulated cohorts. Ever use includes prior use and new initiation.",14,MUTED)
    s.end()

    s.start("4 · Results of the model","Interventions act on different outcomes")
    s.text(.78,1.87,"Prevention: initiation −40%   ·   Early intervention: progression −40%",16)
    s.text(.78,2.22,"Recovery support: recovery +40% and relapse −20%",16)
    s.image("Interventions",.76,2.72,11.82,3.50)
    s.text(.79,6.42,"Controlled scenarios use the same external peer exposure.",14,MUTED)
    s.end()

    s.start("5 · Interpretation of results","Likelihood, speed and persistence")
    a=read("individual").query("Group=='Low peer / Low access' and Start in ['S','U']")
    a=a[a.Substance.isin(["Nicotine (Vaping)","Unprescribed Opioids"])]
    rows=[(short(r.Substance),r.Start,f"{r.FirstNewA:.1%}",f"{r.ConditionalMonthsToA:.1f}",f"{r.MonthsA:.1f}")
          for r in a.itertuples()]
    s.text(.86,1.73,"Starting state · Low peer and low access",14,TEAL,True)
    s.table(.87,2.15,[(0,"Substance"),(2.25,"Start"),(3.75,"First addiction"),
        (6.18,"Months to hit*"),(8.85,"Months addicted†")],rows,.40,11.4)
    s.text(.87,4.43,"*Among those who hit A.  †Average across all students in the row.",12,MUTED)
    cohort=read("group_cohort").set_index(["Substance","Group"])
    low, peer, access = ("Low peer / Low access","High peer / Low access","Low peer / High access")
    vaping=cohort.loc["Nicotine (Vaping)","EverUse"]
    marijuana=cohort.loc["Marijuana","EndA"]
    s.rect(.74,4.94,11.84,1.64,PALE)
    s.text(.90,5.07,f"Peer susceptibility · Vaping ever-use: {vaping[low]:.1%} → {vaping[peer]:.1%}",16,TEAL,True)
    s.text(.90,5.51,f"Recovery access · Marijuana addicted at graduation: {marijuana[low]:.1%} → {marijuana[access]:.1%}",16,TEAL,True)
    s.text(.90,6.04,"One factor changes at a time. Recovery changes persistence; first-addiction risk is unchanged.",13)
    s.end()

    s.start("6 · Assessment of the model","What the calibration and checks support")
    s.image("Calibration",.72,1.83,7.62,4.53)
    r=read("robustness").query("Scenario=='Weekly'")
    diff=100*r.DeltaNewA.abs().max()
    mc=read("cohort_summary").query("Measure=='EverUse'")
    gap=(mc.MCMean-mc.Expected).abs().max()
    s.text(8.51,1.99,"Held-out Year 4",18,TEAL,True)
    holdout=read("calibration").query("Role=='Holdout'")
    for y,row in zip((2.40,3.07),holdout.itertuples()):
        label="Marijuana" if row.Substance=="Marijuana" else "Opioid proxy"
        s.text(8.51,y,label,13,INK,True)
        s.text(8.51,y+.27,f"{row.Original:.2%} → {row.Final:.2%}  |  observed {row.Observed:.1%}",13)
    s.text(8.51,4.02,f"Ever-use MC gap: ≤{gap:.1f} students.",14)
    s.text(8.51,4.44,f"Weekly steps: ≤{diff:.2f} pp in new addiction.",13)
    s.text(8.51,5.12,"Only two initiation scales fitted.",14,TEAL,True)
    s.text(8.51,5.47,"Peer vs. independent effects unresolved.\nGroup modifiers are hypothetical.",12,MUTED)
    s.end()

    s.start("6 · Assessment of the model","Different mechanisms shape use and addiction")
    for y,title,detail in ((2.04,"Campus","Peers can sustain use above a threshold. Independent initiation keeps use positive."),
        (3.22,"Student","Prior use changes first-addiction risk. Peer susceptibility shifts who starts using."),
        (4.41,"Recovery and intervention","Recovery access changes persistence. Prevention and treatment target different edges.")):
        s.text(.82,y,title,19,TEAL,True)
        s.text(.83,y+.44,detail,16)
    s.text(.83,6.08,"Next evidence needed: longitudinal progression, recovery and socioeconomic data.",14,MUTED)
    s.end()
    s.save()


if __name__=="__main__":
    deck()
    notes=(SUBMISSION/"Speaker_Notes.md").read_text()
    compile_document("---\ntitle: Speaker notes\nsubtitle: MATH 4470 final presentation\ngeometry: margin=0.9in\n---\n\n"+notes,
                    "Speaker_Notes","notes_validation.txt")
