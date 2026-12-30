"""Regenerate the comparison from the measurement and history CSVs."""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator,ScalarFormatter

base=Path(__file__).resolve().parent
def rows(folder,name):
    with (base/folder/name).open(encoding="utf-8") as f:return list(csv.DictReader(f))

def draw():
    ink="#172E41"
    blue="#026A85"
    rust="#BC4928"
    gray="#748390"
    gold="#9C6E12"
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"text.color":ink,
         "axes.spines.top":False,"axes.spines.right":False,"axes.edgecolor":"#91A4B0",
         "axes.labelcolor":ink,"xtick.color":ink,"ytick.color":ink,
         "legend.frameon":False,"axes.titleweight":"bold","axes.titlesize":12,
         "axes.axisbelow":True,"axes.labelpad":5,"mathtext.fontset":"dejavusans"})
    fig,(a,b,c)=plt.subplots(1,3,figsize=(13.5,4.15),gridspec_kw={"width_ratios":[1.22,1.,1.]})
    fig.subplots_adjust(wspace=.34,bottom=.20,top=.84,right=.98,left=.056)
    for ax in (a,b,c):
        ax.grid(axis="y",color="#DFE7EC",lw=.7)
        ax.tick_params(length=3,pad=5)
    for ax in (a,c):ax.axhline(0,color=gray,lw=1)
    for folder,color,ls,label in [
         ("restricted",gold,"-","Restricted"),
         ("main",blue,"-","Release at 12"),
         ("half",rust,"--","Half step"),
         ("full",gray,":","Full from start")]:
        h=rows(folder,"history.csv")
        s,r=[np.array([float(v["e"]) for v in h if v["start"]==tag]) for tag in ("stripe","both")]
        x=np.arange(len(r))/(2 if folder=="half" else 1)
        a.plot(x,1000*(r-s),color=color,ls=ls,lw=2.4 if folder=="main" else 1.9,label=label)
    a.set_title("a   Which start is lower?",loc="left",pad=13)
    a.set_yscale("symlog",linthresh=1)
    a.set_xlim(12,60)
    a.set_ylim(-1.28,10)
    a.set_xticks([12,24,36,48,60])
    a.yaxis.set_major_locator(FixedLocator([-1,-.5,0,.5,1,3,9]))
    a.set_yticklabels(["−1","−0.5","0","0.5","1","3","9"])
    a.set_ylabel(r"$10^3\,(e_C-e_S)$")
    a.set_xlabel("Updates at equivalent step size")
    a.legend(loc="center right",bbox_to_anchor=(1.01,.575),ncol=2,fontsize=8.3,columnspacing=.8,handlelength=1.6,frameon=True,facecolor="white",edgecolor="white",framealpha=1)
    a.scatter([16],[-.058942],s=26,color=blue,zorder=6)
    b.set_title("b   Pair signal after release",loc="left",pad=13)
    b.axvline(12,color=gray,lw=1.1,ls="--")
    h=rows("main","measurements.csv")
    for tag,color,label in (("both",blue,"Coexisting start"),("d",rust,"Uniform paired start")):
        r=[v for v in h if v["start"]==tag]
        b.semilogy([int(v["i"]) for v in r],[float(v["Q"]) for v in r],
                   "-o",color=color,lw=2.,ms=4.,label=label)
    b.set_xlim(-1,61)
    b.set_ylim(1.2e-6,1.5e-2)
    b.set_xticks([0,12,24,36,48,60])
    b.set_xlabel("Update in main run")
    b.set_ylabel(r"Connected $Q_{16}$")
    b.text(30,.003,"Uniform paired",color=rust,fontsize=9.5)
    b.text(30,7e-6,"Coexisting",color=blue,fontsize=9.5)
    b.text(10,1e-5,"Release",rotation=90,color=gray,ha="right",va="bottom",fontsize=9)
    c.set_title("c   Phase at fixed one-body data",loc="left",pad=13)
    row=next(v for v in rows("main","phase.csv") if v["i"]=="60")
    x=np.array([0.,2.])
    c.plot(x,1000*(float(row["delta"])+x*float(row["slope_e"])),lw=2.4,color=blue)
    c.axvline(float(row["xcross"]),color=gray,lw=1.1,ls="--")
    c.scatter([float(row["xcross"])],[0.],s=32,color=rust,zorder=5)
    c.text(.63,-.22,r"$x \simeq 0.5047$",color=rust)
    c.text(.60,1.29,"Stripe start lower",color=ink)
    c.text(.76,-.45,"Coexisting start lower",color=ink,fontsize=9.5)
    c.set_xlim(0,2)
    c.set_xticks([0,.5,1,1.5,2])
    c.set_yticks([-.5,0,.5,1,1.5])
    c.set_ylim(-.65,1.75)
    c.set_xlabel(r"$x=1-\cos\theta$")
    c.set_ylabel(r"$10^3\,(e_{C(\theta)}-e_S)$")
    fig.savefig(base/"comparison.png",dpi=180)
    plt.close(fig)
if __name__=="__main__":draw()
