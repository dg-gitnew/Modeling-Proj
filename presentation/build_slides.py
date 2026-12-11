"""Build editable slides and matching PDF from the analysis tables."""
from pathlib import Path
import re

import pandas as pd
from PIL import Image
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.util import Inches, Pt
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

ROOT = Path(__file__).resolve().parents[1]
HERE = ROOT/"presentation"
DATA = ROOT/"outputs"
W,H = 13.333,7.5
INK, MUTED, TEAL, PAPER, PALE, LINE = "#18283c","#4b6078","#08766b","#faf9f6","#e4f2ed","#d8e0e3"
NAMES = {"Alcohol":"Alcohol","Nicotine (Vaping)":"Nicotine vaping","Marijuana":"Marijuana",
         "Unprescribed Opioids":"Unprescribed opioids"}


class Slides:
    def __init__(self, folder=HERE, figures=DATA/"figures", notes="speaker_notes.md", stem="slides"):
        self.folder = folder
        self.figures = figures
        self.stem = stem
        self.deck=Presentation()
        self.deck.slide_width=Inches(W)
        self.deck.slide_height=Inches(H)
        self.pdf=Canvas(str(folder/(stem+".pdf")),pagesize=(72*W,72*H))
        import matplotlib
        font=Path(matplotlib.get_data_path())/"fonts"/"ttf"
        for name,file in (("Body","DejaVuSans.ttf"),("Bold","DejaVuSans-Bold.ttf")):
            pdfmetrics.registerFont(TTFont(name,str(font/file)))
        self.number=0
        self.notes=re.split(r"^## ",(folder/notes).read_text(),flags=re.M)[1:]

    def start(self,kicker,title):
        self.slide=self.deck.slides.add_slide(self.deck.slide_layouts[6])
        self.number+=1
        self.rect(0,0,W,H,PAPER)
        self.rect(.58,.48,.08,.35,TEAL)
        self.text(.76,.52,kicker.upper(),12,TEAL,True)
        self.text(.73,.95,title,32,INK,True)
        self.rect(.73,6.95,11.87,.015,LINE)
        self.text(.73,7.07,"MATH 4470     /     BOSTON COLLEGE",9,MUTED)
        self.text(12.05,7.00,f"{self.number:02d} / 10",10,MUTED)
        note=self.notes[self.number-1].split("\n",1)[1].strip()
        self.slide.notes_slide.notes_text_frame.text=note

    def end(self):
        self.pdf.showPage()

    def rect(self,x,y,w,h,color):
        shape=self.slide.shapes.add_shape(MSO_SHAPE.RECTANGLE,Inches(x),Inches(y),Inches(w),Inches(h))
        shape.fill.solid()
        shape.fill.fore_color.rgb=RGBColor.from_string(color[1:])
        shape.line.fill.background()
        self.pdf.setFillColor(HexColor(color))
        self.pdf.rect(72*x,72*(H-y-h),72*w,72*h,fill=1,stroke=0)

    def text(self,x,y,value,size,color=INK,bold=False):
        font="Bold" if bold else "Body"
        for i,line in enumerate(value.split("\n")):
            row=y+i*size*1.35/72
            width=pdfmetrics.stringWidth(line,font,size)/72
            if x+width>W-.2 or row+size/72>H:
                raise ValueError(f"Slide {self.number} exceeds bounds: {line}")
            box=self.slide.shapes.add_textbox(Inches(x),Inches(row),Inches(min(W-x,width+.2)),Inches(size*1.34/72))
            frame=box.text_frame
            frame.word_wrap=False
            frame.margin_top=frame.margin_left=frame.margin_right=frame.margin_bottom=0
            run=frame.paragraphs[0].add_run()
            run.text=line
            run.font.name="DejaVu Sans"
            run.font.size=Pt(size)
            run.font.bold=bold
            run.font.color.rgb=RGBColor.from_string(color[1:])
            self.pdf.setFont(font,size)
            self.pdf.setFillColor(HexColor(color))
            self.pdf.drawString(72*x,72*(H-row)-size*.96,line)

    def image(self,name,x,y,w,h):
        filename=self.figures/f"{name}.png"
        with Image.open(filename) as im:
            ratio=im.width/im.height
        scale=min(w/ratio,h)
        width=ratio*scale
        x += (w-width)/2
        y += (h-scale)/2
        self.slide.shapes.add_picture(str(filename),Inches(x),Inches(y),width=Inches(width),height=Inches(scale))
        self.pdf.drawImage(str(filename),72*x,72*(H-y-scale),72*width,72*scale,mask="auto")

    def table(self,x,y,columns,rows,spacing,width):
        self.rect(x-.12,y-.08,width,.47,TEAL)
        for offset, label in columns:
            self.text(x+offset,y,label,13,"#ffffff",True)
        for i,row in enumerate(rows):
            top=y+.55+i*spacing
            if i%2==0:
                self.rect(x-.12,top-.03,width,spacing-.02,PALE)
            for (offset,_),text in zip(columns,row):
                self.text(x+offset,top,str(text),16,bold=(offset==0))

    def save(self):
        self.deck.save(self.folder/(self.stem+".pptx"))
        self.pdf.save()


def read(name):
    return pd.read_csv(DATA/"tables"/f"{name}.csv")


def build():
    s=Slides()
    eq=read("equilibria")
    pop=read("population").query("Year == 4 and Scenario == 'Open baseline'")
    individual=read("individual")
    cohort=read("cohort_summary")
    s.start("Research question","Modeling substance use among college students")
    s.text(.74,2.02,"How do peer influence and recovery access",29,INK,True)
    s.text(.74,2.61,"shape use and addiction?",29,INK,True)
    s.rect(.73,3.78,11.87,1.64,PALE)
    s.text(1.02,4.04,"1,000 students",24,TEAL,True)
    s.text(4.9,4.04,"Four substances",24,TEAL,True)
    s.text(9,4.04,"Two models",24,TEAL,True)
    s.text(1.03,4.60,"Open campus and fixed cohort",13,MUTED)
    s.text(4.91,4.60,"Alcohol · vaping · marijuana · opioids",13,MUTED)
    s.text(9.01,4.60,"Population ODE and student paths",13,MUTED)
    s.end()

    s.start("Population model","Four states, one open campus")
    for x,c,label in zip((.75,3.85,6.95,10.05),"SUAR",("Never used","Casual use","Addicted","Recovered")):
        s.rect(x,2,2.45,1.13,PALE)
        s.text(x+.17,2.13,c,29,TEAL,True)
        s.text(x+.17,2.66,label,14)
    s.text(.75,3.47,"S → U     initiation",20)
    s.text(.75,3.94,"U → A     progression",20)
    s.text(6.95,3.47,"U → R and A → R     cessation / recovery",18)
    s.text(6.95,3.94,"R → U     relapse",18)
    s.text(.75,5.03,"Initiation rate = independent initiation + peer influence from U and A",19,TEAL,True)
    s.text(.75,5.74,"Departing students are replaced by incoming students in S.",17,MUTED)
    s.end()

    s.start("Equilibria and bifurcation","When can peers sustain use?")
    alcohol=eq.iloc[0]
    s.text(.75,2.13,f"Alcohol threshold: {alcohol.CriticalMultiplier:.2f}× baseline peer rates",22,TEAL,True)
    s.text(.76,2.67,"With zero independent initiation, the zero-use branch exchanges stability.",17)
    s.image("bifurcations",.7,3.15,11.95,2.9)
    s.text(.76,6.26,"Solid: stable   ·   Dashed: unstable   ·   Gray: positive independent initiation",13,MUTED)
    s.end()

    s.start("Population results","Year-four counts across four substances")
    s.table(.88,2.12,[(0,"Substance"),(4.2,"Active at year 4"),(6.75,"Addicted at year 4"),(9.30,"Active at equilibrium")],
        [(NAMES[row.Substance],f"{row.Active:.0f}",f"{row.A:.0f}",f"{e.Active:.0f}")
        for row,e in zip(pop.itertuples(),eq.itertuples())],.58,11.7)
    s.text(.88,5.5,"Active use includes both casual use and addiction.",18,TEAL,True)
    s.text(.88,6.07,"Expected per 1,000 places in the open campus under baseline rates.",16,MUTED)
    s.end()

    s.start("Individual motivation","Prevalence and individual risk")
    for y,title,detail in (
        (2.03,"Campus snapshot","What fraction of the campus is addicted now?"),
        (3.43,"Conditional endpoint","Is a student who started in S addicted at graduation?"),
        (4.83,"First passage","Did that student ever reach A during college?")):
        s.rect(.73,y,11.87,1.04,PALE)
        s.text(.96,y+.12,title,18,TEAL,True)
        s.text(.96,y+.54,detail,16)
    s.end()

    s.start("Individual model","One matrix per substance and income group")
    m=pd.read_csv(DATA/"matrices"/"monthly.csv").query(
        "Substance == 'Alcohol' and Income == 'Lower income' and Scenario == 'Baseline'")
    s.text(.76,1.95,"Example: alcohol, lower-income scenario",15,TEAL,True)
    s.table(.88,2.45,[(0,"From"),(1.05,"S"),(2.45,"U"),(3.85,"A"),(5.25,"R")],
        [(r.From,*[f"{getattr(r,k):.4f}" for k in "SUAR"]) for r in m.itertuples()],.50,6.65)
    s.text(8.05,2.56,"48 monthly transitions",22,TEAL,True)
    s.text(8.05,3.14,"Read across the current-state row.\nMultiply by P each month.\nStay enrolled through year four.",16)
    s.text(.89,5.8,"The monthly probabilities come from the yearly rates and average campus peer exposure.",15,MUTED)
    s.end()

    s.start("Socioeconomic scenarios","Vary recovery access and sample paths")
    s.table(.87,2.06,[(0,"Income scenario"),(3.6,"Students"),(5.25,"Recovery rate")],
        [("Lower income",500,"0.75× baseline"),("Higher income",500,"1.25× baseline")],.6,8.3)
    s.text(.87,4.15,"Start state → Monthly random draw → Next state",22,TEAL,True)
    ex=cohort.query("Substance == 'Alcohol' and Outcome == 'EverA'").iloc[0]
    s.text(.87,5.03,f"Alcohol example: {ex.DemoCount:.0f} observed ever addicted in one cohort;",19)
    s.text(.87,5.46,f"the matching matrix calculation expects {ex.ExpectedCount:.0f} per 1,000.",19)
    s.text(.87,6.20,"Income split and recovery modifiers are illustrative.",14,MUTED)
    s.end()

    s.start("Individual results","Starting state changes addiction risk")
    s.image("individual",.68,1.77,11.96,4.38)
    op=individual.query("Substance == 'Unprescribed Opioids' and Income == 'Lower income'")
    a=op.query("Start == 'S'").EverA.item()
    b=op.query("Start == 'U'").EverA.item()
    s.text(.84,6.30,f"Opioids, lower-income scenario: first observed addiction {a:.1%} from S vs. {b:.1%} from U.",17,TEAL,True)
    s.end()

    s.start("Intervention and sensitivity","Help-center support reduces time addicted")
    s.image("help_center",.72,1.75,8.1,4.82)
    s.text(9.0,2.15,"Covered students",20,TEAL,True)
    s.text(9.0,2.68,"+50% recovery rate\n−20% relapse rate",18)
    s.text(9.0,4.05,"Targeted access covers\nthe lower-income group.",16)
    alcohol_peer=read("scenarios").query("Substance == 'Alcohol' and Income == 'Lower income'")
    initial_months=alcohol_peer.query("Scenario == 'Initial'").FromSMonthsA.item()
    equilibrium_months=alcohol_peer.query("Scenario == 'Equilibrium'").FromSMonthsA.item()
    s.text(9.0,5.15,"Peer sensitivity · alcohol",14,TEAL,True)
    s.text(9.0,5.54,f"{initial_months:.2f} vs. {equilibrium_months:.2f} addicted months\nfrom S under initial vs.\nequilibrium peer exposure.",13,MUTED)
    s.end()

    s.start("Conclusions","Which outcome are we trying to change?")
    for y,title,detail in (
        (2.02,"Campus","Peer feedback can create a threshold when independent initiation is zero."),
        (3.24,"Student","A student's starting state changes the chance of first addiction."),
        (4.46,"Intervention","The recovery scenario lowers time addicted under the assumed rate changes.")):
        s.text(.78,y,title,20,TEAL,True)
        s.text(.79,y+.45,detail,18)
    s.text(.79,6.06,"Illustrative rates · Fixed peer environment · No explicit network or joint use",15,MUTED)
    s.end()
    s.save()


if __name__=="__main__":
    build()
