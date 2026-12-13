"""Data summaries and plotting primitives reused from the Figure 3 candidate designs."""

import numpy as np

import pandas as pd

DS = ["Baron","Baron_mouse","Darmanis","Silver","Zhengmix4eq","BATCH","IFNB","MARROW","PANCREAS"]

NAIVE, MEMORY = "CD4+/CD45RA+/CD25- Naive T", "CD4+/CD45RO+ Memory"

_cache = (None,None)

def _summary(cells):
    global _cache
    if _cache[0] is cells:
        return _cache[1]
    rows=[]
    for ds,cohort in cells.groupby("dataset",sort=False):
        calls={m:cohort[m].value_counts() for m in ("scanvi","scsorter")}
        for label,g in cohort.groupby("truth",sort=True):
            aa,ss = g.scanvi.eq(label),g.scsorter.eq(label)
            ca,cs=int(calls["scanvi"].get(label,0)),int(calls["scsorter"].get(label,0))
            a,s,n = int(aa.sum()),int(ss.sum()),len(g)
            rows.append(dict(ds=ds,label=label,n=n,a=a,s=s,ca=ca,cs=cs,
                             ra=100*a/n,rs=100*s/n,pa=100*a/ca if ca else np.nan,
                             ps=100*s/cs if cs else np.nan,gap=100*(a-s)/n,delta=a-s,
                             both=int((aa&ss).sum()),aonly=int((aa&~ss).sum()),
                             sonly=int((~aa&ss).sum()),neither=int((~aa&~ss).sum()),
                             samewrong=int((~aa&~ss&g.scanvi.eq(g.scsorter)).sum())))
    t=pd.DataFrame(rows).set_index(["ds","label"],drop=False)
    assert len(t)==79 and t.n.sum()==len(cells)==42481
    assert np.all(t.n==t.both+t.aonly+t.sonly+t.neither)
    assert np.all(t.aonly-t.sonly==t.delta)
    _cache=cells,(t,cells)
    return _cache[1]

def _choose(t,sel):
    if not isinstance(sel,str):
        return t.loc[sel]
    wide=t[t.n>=50]
    if sel.startswith("extreme"):
        key="delta" if sel=="extreme_n" else "gap"
        ranked=wide.sort_values(key,kind="stable")
        return pd.concat([ranked.tail(3).iloc[::-1],ranked.head(2)])
    if sel=="ties":
        return t[t.delta==0].sort_values("n",ascending=False)
    if sel=="high":
        z=wide[wide.rs>=95].assign(shortfall=lambda g:g.rs-g.ps)
        return z.sort_values("shortfall",ascending=False).head(5)
    if sel=="small":
        w=t[t.n<20].sort_values("gap",kind="stable")
        return pd.concat([w.tail(2).iloc[::-1],w.head(2)])
    if sel=="low":
        return wide.assign(combined=(wide.a+wide.s)/(2*wide.n)).nsmallest(5,"combined")
    if sel=="disjoint":
        return wide.assign(discord=(wide.aonly+wide.sonly)/wide.n).nlargest(5,"discord")
    if sel=="agreement":
        return wide.assign(shared=wide.both/wide.n).nlargest(5,"shared")
    if sel=="cd34":
        return t.loc[[("Silver","CD34+"),("Silver","CD19+ B"),("Silver","CD56+ NK")]]
    raise KeyError(sel)

def dsname(s):
    return {"Baron_mouse":"Baron mouse"}.get(s,s)
