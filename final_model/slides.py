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


def deck():
    formulas("Slide_ODE",[
        r"S'=\mu N-(\mu+\lambda)S",r"U'=\lambda S+\rho R-(\mu+\gamma+\delta_1)U",
        r"A'=\gamma U-(\mu+\delta_2)A",r"R'=\delta_1 U+\delta_2 A-(\mu+\rho)R",
        r"\lambda=\alpha+\beta_U U/N+\beta_A A/N"],(7,2.6),19)
    formulas("Slide_Markov",[r"\phi_{g,n+1}=\phi_{g,n}P_{g,n}",
                           r"p_{SU}(g,n)=h\lambda_{g,n},\quad h=1/12"],(5,1.0),20)
    formulas("Slide_Methods",[r"H B(u^*)^2+(\mu H+H\alpha-B)u^*-\alpha=0",
       r"\Pr(T_A\leq n)=\widetilde{\phi}_{n}^{\,A},\quad \mathrm{E}[M_A]=\sum_{n=0}^{47}\phi_n^A"],(7,1.35),20)
    s=Slides(SUBMISSION,SUBMISSION/"figures","Speaker_Notes.md","Presentation")
    s.start("1 · Statement of the problem","Modeling substance use among college students")
    s.text(.75,2.12,"How do peers and student characteristics shape use,",27,INK,True)
    s.text(.75,2.71,"and where can intervention help?",27,INK,True)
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
    s.text(.9,3.12,"S → U → A → R",24,TEAL,True)
    s.text(.9,3.70,"U → R   cessation",16)
    s.text(.9,4.10,"R → U   relapse",16)
    s.text(.9,4.82,"Susceptible entrants replace departing students.",16)
    s.text(.9,5.48,"Campus prevalence drives the student peer term.",16,MUTED)
    s.image("Slide_ODE",6.95,3.0,5.35,3.35)
    s.end()

    s.start("2 · Mathematical model","A different transition matrix each month")
    m=read("monthly_matrices").query("Substance=='Alcohol' and Group=='Low peer / Low access' and Month==0")
    s.text(.82,1.84,"Example: alcohol, month 0, low-peer / low-access group",15,TEAL,True)
    s.table(.94,2.36,[(0,"From"),(1.1,"S"),(2.45,"U"),(3.8,"A"),(5.15,"R")],
            [(r.From,*[f"{getattr(r,k):.4f}" for k in "SUAR"]) for r in m.itertuples()],.48,6.55)
    s.image("Slide_Markov",7.63,2.30,4.66,1.55)
    s.text(7.67,4.12,"48 months in a fixed cohort",18,TEAL,True)
    s.text(7.67,4.56,"Peer susceptibility scales initiation.\nRecovery access scales the A → R edge.",15)
    s.text(.9,6.05,"Annual rate × one month gives the first-order probability for an allowed edge.",16,MUTED)
    s.end()

    s.start("3 · Mathematical techniques and tools","From equations to measurable outcomes")
    s.text(.78,1.94,"Campus",20,TEAL,True)
    s.text(.78,2.33,"Equilibrium quadratic, reduced Jacobian and peer threshold",17)
    s.text(.78,3.10,"Student",20,TEAL,True)
    s.text(.78,3.49,"Ordered matrix products, first hits, occupation and repeated Monte Carlo",17)
    s.image("Slide_Methods",.8,4.0,7.1,1.45)
    s.text(.78,5.73,"Empirical refinement",19,TEAL,True)
    s.text(.78,6.12,"One bounded initiation scale per data-supported substance; other rates held fixed.",15)
    s.end()

    s.start("4 · Results of the model","Peer feedback has a threshold")
    op=read("equilibria").query("Substance=='Unprescribed Opioids'").iloc[0]
    s.text(.78,1.92,f"Opioid proxy: peer-only R₀ = {op.R0:.2f}, critical multiplier = {op.CriticalMultiplier:.2f}×.",20,TEAL,True)
    s.image("Bifurcations",.75,2.53,11.86,3.37)
    s.text(.81,5.97,"Solid stable · Dashed unstable · Dotted gray positive independent initiation",15,MUTED)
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
    s.text(.87,5.72,"Fixed cohort. Counts are analytical expectations unless marked MC.",16,TEAL,True)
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
    rows=[(short(r.Substance),r.Start,f"{r.FirstNewA:.1%}",f"{r.ConditionalMonthsToA:.1f}",f"{r.MonthsA:.1f}")
         for r in a.itertuples()]
    s.text(.86,1.78,"Low peer susceptibility · Low recovery access",13,TEAL,True)
    s.table(.87,2.12,[(0,"Substance"),(2.95,"Start"),(4.13,"First addiction"),
        (6.24,"Months to hit*"),(8.93,"Months addicted")],rows,.40,11.4)
    s.text(.87,6.00,"Opioids rank below vaping from S but above vaping from U.",17,TEAL,True)
    s.text(.87,6.35,"*Among students with a hit. Months addicted averages across all students in that row.",13,MUTED)
    s.end()

    s.start("6 · Assessment of the model","What the calibration and checks support")
    s.image("Calibration",.72,1.83,7.62,4.53)
    r=read("robustness").query("Scenario=='Weekly'")
    diff=100*r.DeltaNewA.abs().max()
    mc=read("cohort_summary").query("Measure=='EverUse'")
    gap=(mc.MCMean-mc.Expected).abs().max()
    s.text(8.51,2.22,"Fit Years 2–3",20,TEAL,True)
    s.text(8.51,2.73,"Year 4 was held out.",16)
    s.text(8.51,3.44,f"Ever-use MC gap: ≤{gap:.1f} students.",15)
    s.text(8.51,4.18,f"Weekly steps: ≤{diff:.2f} pp change",15)
    s.text(8.51,4.50,"in first addiction across groups.",15)
    s.text(8.51,5.35,"Historical cohort · opioid proxy",14,MUTED)
    s.end()

    s.start("6 · Assessment of the model","What changes the outcome?")
    for y,title,detail in ((2.04,"Peer environment","Peer influence can sustain use above a threshold."),
        (3.21,"Starting state","Conditional addiction risk depends strongly on prior use."),
        (4.38,"Intervention","Preventing transitions and shortening episodes serve different goals.")):
        s.text(.82,y,title,20,TEAL,True)
        s.text(.82,y+.44,detail,18)
    s.text(.83,6.08,"Priority for refinement: longitudinal estimates of progression and recovery.",15,MUTED)
    s.end()
    s.save()


if __name__=="__main__":
    deck()
    notes=(SUBMISSION/"Speaker_Notes.md").read_text()
    compile_document("---\ntitle: Speaker notes\nsubtitle: MATH 4470 final presentation\ngeometry: margin=0.9in\n---\n\n"+notes,
                    "Speaker_Notes","notes_validation.txt")
