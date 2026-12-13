"""Data summaries and plotting primitives reused from the Figure 3 candidate designs."""

from dataclasses import dataclass

import numpy as np

from matplotlib import colors

from matplotlib.patches import PathPatch, Rectangle

CD14, CD16, DC, PDC = "CD14 Mono", "CD16 Mono", "DC", "pDC"

NAIVE, MEMORY, ACT, CD8, NK = "CD4 Naive T", "CD4 Memory T", "T activated", "CD8 T", "NK"

B, BA, MK, ER = "B", "B Activated", "Mk", "Eryth"

MYELOID = (CD14, CD16, DC)

TSTATES = (NAIVE, MEMORY, ACT)

LABELS = (CD14, CD16, DC, PDC, NAIVE, MEMORY, ACT, CD8, NK, B, BA, MK, ER)

I = {name:i for i, name in enumerate(LABELS)}

SHORT = {CD14:"CD14 Mono", CD16:"CD16 Mono", DC:"DC", PDC:"pDC",
         NAIVE:"Naive CD4 T", MEMORY:"Memory CD4 T", ACT:"T activated",
         CD8:"CD8 T", NK:"NK", B:"B", BA:"B Activated", MK:"Mk", ER:"Eryth",
         "other":"Other labels"}

ABBR = {**SHORT, CD14:"CD14", CD16:"CD16", NAIVE:"Naive CD4", MEMORY:"Memory CD4",
        BA:"B Act.", ACT:"T Act.", "other":"Other"}

METHODS = ("scANVI", "scSorter")

PURPLE, TEAL = "#76245F", "#087F81"

MC = (PURPLE, TEAL)

INK, DIM, RULE = "#192B3B", "#516475", "#D4DDE2"

CC = {CD14:"#C98238",CD16:"#36729B",DC:"#856CA5",PDC:"#AD7599",
      NAIVE:"#5879A7",MEMORY:"#B37246",ACT:"#8D709C",CD8:"#C29744",NK:"#568F95",
      B:"#647FAB",BA:"#C47E6A",MK:"#74738F",ER:"#C8AE85","other":"#A7B3BD"}

@dataclass
class Immune:
    counts: np.ndarray  # reference label x scANVI call x scSorter call
    byfold: list

    @property
    def ref(self):
        return self.counts.sum((1,2))

    @property
    def matrices(self):
        return np.array([self.counts.sum(2), self.counts.sum(1)])

def summary(cells):
    d = cells.loc[cells.dataset.eq("IFNB")]
    assert len(d)==13999 and not d.cell_id.duplicated().any()
    k = d[["truth","scanvi","scsorter"]].apply(lambda c:c.map(I))
    if k.isna().any().any():
        raise ValueError("Unrecognized archived immune label")
    k = k.to_numpy(int)
    def cube(arr):
        tab = np.zeros((len(I),)*3,dtype=int)
        np.add.at(tab,tuple(arr.T),1)
        return tab
    folds = [(f,cube(k[d.fold.to_numpy()==f])) for f in sorted(d.fold.unique())]
    return Immune(cube(k),folds)

def tint(color, strength):
    return tuple(1+(np.array(colors.to_rgb(color))-1)*strength)

def txt(ax,x,y,s,size=8.1,c=INK,align="left",bold=False,**kwargs):
    ax.text(x,y,s,ha=align,va="center",fontsize=size,color=c,
            fontweight="bold" if bold else "normal",**kwargs)

def rect(ax,x,y,w,h,c):
    ax.add_patch(Rectangle((x,y),w,h,linewidth=0,facecolor=c))

def groups(keys):
    keep = [I[x] for x in keys]
    return [[k] for k in keep]+[[k for k in range(len(I)) if k not in keep]]
