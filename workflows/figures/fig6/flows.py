from collections import Counter
from mono_data import METHODS, FLOW_ORDER
STATE = {"14":"#057870", "16":"#83467F", "Other":"#637987",
         "Both":"#BB792E", "Neither":"#6C777D", "Mono":"#285992",
         "NC":"#7B3B78", "DC":"#B24F32", "pDC":"#713225"}


def _order(m):
    if m<4:
        return "14","16","Other"
    if m<6:
        return "14","Both","16","Neither"
    return "Mono","NC","DC","pDC"


def _positions(frame,top,height):
    ns={m:Counter(frame[m]) for m in frame}
    gap=6.4
    max_levels=max(map(len,ns.values()))
    unit=(height-(max_levels-1)*gap)/len(frame)
    nodes={}
    for i in FLOW_ORDER:
        method=METHODS[i]
        start=top+(max_levels-len(ns[method]))*gap/2
        bounds={}
        for code in _order(i):
            n=ns[method][code]
            if n:
                bounds[code]=(start,n*unit,n)
                start+=n*unit+gap
        assert sum(n for _,_,n in bounds.values())==len(frame)
        nodes[method]=bounds
    return nodes,unit
