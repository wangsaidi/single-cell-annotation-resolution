"""Check the supplementary workbook using only Python 3.10+ and openpyxl.
Usage: python audit_sensitivity.py "Supplementary Tables.xlsx"
The source is opened read-only. No archived cell records or network access required.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from math import comb, isclose, lcm
from pathlib import Path
from statistics import median
import json, sys
from openpyxl import load_workbook
from openpyxl.utils.cell import range_boundaries


def read(wb, key):
    (sheet,address), = wb.defined_names["Table_"+key].destinations
    x0,y0,x1,y1=range_boundaries(address)
    table=wb[sheet].iter_rows(min_col=x0,max_col=x1,min_row=y0+1,max_row=y1,values_only=True)
    return list(table)


def close(a,b):
    assert isclose(a,b,abs_tol=1e-9,rel_tol=1e-9),(a,b)


def maxima(blocks, eligible, restricted):
    support=Counter()
    for block in blocks.values():
        support.update(block)
    n,k=sum(support.values()),len(support)
    # Scale the recall sum to integers so primary ties are exact.
    factor=lcm(*support.values())
    scaled=factor*k
    first=second=first_at_second=second_at_first=incompatible=forced=0
    frontier={0:0}
    for state,counts in blocks.items():
        codes=eligible[state] if restricted else support.keys()
        if not codes:
            forced+=sum(counts.values())
        choices={(counts[y],counts[y]*(factor//support[y])) for y in codes} or {(0,0)}
        m,r=max(choices)
        b,a=max((y,x) for x,y in choices)
        first+=m
        second+=b
        first_at_second+=a
        second_at_first+=r
        incompatible+=int(b>r)
        updated={}
        for x,y in choices:
            for cost,score in frontier.items():
                loss=cost+m-x
                if loss<=n//100:
                    updated[loss]=max(updated.get(loss,-1),score+y)
        frontier=updated
    assert frontier[0]==second_at_first
    assert (max(frontier.values())==second)==(first-first_at_second<=n//100)
    return (n,k,len(blocks),sum(sum(b.values())==1 for b in blocks.values()),
            first,Fraction(second,scaled),incompatible,100*(second-second_at_first)/scaled,
            100*(first-first_at_second)/n,first_at_second,n//100,100*(second-max(frontier.values()))/scaled,forced)


def objectives(wb):
    blocks=defaultdict(lambda:defaultdict(Counter))
    eligible=defaultdict(dict)
    counts=read(wb,"S7H")
    for d,w,state,label,cells,allowed in counts:
        key=d,w
        assert cells>0 and label not in blocks[key][state]
        blocks[key][state][label]=cells
        if w in ("scGate","AUCell"):
            assert allowed!="all"
            codes=set() if allowed=="none" else set(x.strip()for x in allowed.split(","))
            assert eligible[key].setdefault(state,codes)==codes
        else:
            assert allowed=="all"
    assert counts and blocks
    baseline={(d,w):r for d,w,*r in read(wb,"S7D")}
    outcomes=read(wb,"S7I")
    combos=set()
    bad=[]
    conflicts=Counter()
    active=0
    groups=Counter()
    for d,w,rule,group,*values in outcomes:
        key=d,w
        assert rule in ("Free","Active only") and (d,w,rule) not in combos
        combos.add((d,w,rule))
        answer=maxima(blocks[key],eligible[key],rule=="Active only")
        assert len(answer)==len(values)
        for x,y in zip(answer,values):
            close(x,y)
        n,k,states,single,maximum,BA,conflict,bloss,aloss,mb,limit,loss,forced=answer
        if rule=="Free":
            base=baseline[key]
            assert base[:5]==[n,k,states,single,maximum]
            assert Fraction(base[8])==BA and base[10]==group and base[11]==conflict
            close(base[12],float(BA)-bloss/100)
            close(base[13],mb/n)
            close(base[14],bloss)
            close(base[15],aloss)
            if conflict:
                conflicts[d,w]=conflict
                groups[group]+=1
                bad.append((bloss,aloss,loss))
        else:
            assert w in ("scGate","AUCell")
            active+=int(conflict>0)
    assert set(blocks) == set(baseline)
    assert combos == {(d,w,"Free") for d,w in blocks} | {
        (d,w,"Active only") for d,w in blocks if w in ("scGate","AUCell")}
    return {"within_budget":sum(z==0 for x,y,z in bad),"combinations":len(blocks),"incompatible_states":sum(conflicts.values()),
            "affected_by_group":groups,"restricted_affected":active,
            "median_losses_pp_BA_accuracy_residual":[median(x)for x in zip(*bad)]}


def conditional(wb):
    entries=read(wb,"S7F")
    tests=read(wb,"S7J")
    total14 = sum(row[2] for row in entries)
    total16 = sum(row[3] for row in entries)
    # Each hypergeometric marginal is evaluated exactly with integer combinations.
    for idx,pattern in enumerate([[],["CD14 Mono"],["CD16 Mono"],["CD14 Mono","CD16 Mono"]]):
        rows=[(x,y)for _,p,x,y,*r in entries if json.loads(p)==pattern]
        n14,n16=map(sum,zip(*rows))
        def score(x,y):
            return (max(x,y),50*max(Fraction(x,total14),Fraction(y,total16)))
        base=score(n14,n16)
        exp=[-v for v in base]
        obs=[-v for v in base]
        for x,y in rows:
            size=x+y
            obs=[a+b for a,b in zip(obs,score(x,y))]
            for hit in range(max(0,size-n16),min(size,n14)+1):
                mass=Fraction(comb(n14,hit)*comb(n16,size-hit),comb(n14+n16,size))
                exp=[a+mass*b for a,b in zip(exp,score(hit,size-hit))]
        assert list(tests[idx][1:5])==[n14,n16,len(rows),sum(x+y==1 for x,y in rows)]
        for a,b in zip(tests[idx][5:],[obs[0],exp[0],obs[1],exp[1]]):
            close(a,b)
    assert len(tests)==5
    for i in range(1,9):
        close(tests[-1][i],sum(t[i]for t in tests[:-1]))
    return tests[-1]


def markers(wb):
    joint=read(wb,"S4G")
    assert joint and all(row[3]>0 for row in joint)
    more=Counter()
    for reference,first,second,cells in joint:
        if first!="CD16 Mono" and second=="CD16 Mono":
            more[reference]+=cells
    assert sum(more.values()) == sum(row[3] for row in joint if row[2]=='CD16 Mono') - sum(row[3] for row in joint if row[1]==row[2]=='CD16 Mono')
    coverage=read(wb,"S4H")
    assert all(row[3]==row[4]+row[5] for row in coverage)
    assert sum(row[3] for row in coverage)>sum(row[4] for row in coverage)>0
    panel=read(wb,"S4I")
    full=read(wb,"S4F")
    total=full[2][2]
    assert total==sum(row[4]for row in panel[:4])
    for q in range(4):
        assert panel[q][4]==panel[q+4][4]==panel[q][6]+panel[q+4][6]
    for g in range(2):
        strata=panel[4*g:4*g+4]
        for j in range(2):
            assert sum(row[7+j]for row in strata)==full[g][3+2*j]
            rate=sum(row[4]/total*row[7+j]/row[6] for row in strata)
            close(rate,panel[8+g][9+j])
    return {"additional_CD16_calls":more,"standardised_fractions":[row[9:11]for row in panel[-2:]]}



def transfer(wb):
    """Check the deletion identity from the multiplicities of output blocks."""
    pooled = {(d,w): n for d,w,rule,group,num,k,size,one,n,*tail in read(wb,"S7I")
              if rule=="Free"}
    rows = read(wb, "S7N")
    hist = defaultdict(Counter)
    for method,n,top,tied,below,preferred,freq in read(wb,"S7O"):
        assert 1 <= top <= n and tied >= 1 and freq >= 1
        assert top*tied+(top-1)*below <= n
        a = hist[method]
        a["n"] += n*freq
        a["cap"] += top*freq
        if n == 1:
            a["single"] += freq
        elif tied > 1:
            a["ties"] += top*freq
        else:
            a["expected"] += Fraction(top*freq,below+1)
            if below:
                preferred = int(preferred)
                assert preferred in (0,1)
                a["margin"] += (1-preferred)*top*freq
    methods = set()
    for d,w,n,base,cap,right,single,tie,gap,fallback,expected,avg,q05,q95,unseen,half_cap in rows:
        assert cap-right == single+tie+gap
        assert n >= cap >= base and cap >= fallback >= right >= 0
        assert 0 <= unseen <= n and 0 <= q05 <= q95 <= n
        assert 0 <= avg <= half_cap+1e-8 <= n+1e-8
        if d != "All":
            assert base == pooled.pop((d,w))
            continue
        methods.add(w)
        a = hist[w]
        assert (a["n"],a["cap"],a["single"],a["ties"],a["margin"]) == (n,cap,single,tie,gap)
        close(a["expected"], expected)
        parts = [r for r in rows if r[1]==w and r[0]!="All"]
        for i,value in enumerate([n,base,cap,right,single,tie,gap,fallback,expected,
                                  avg,q05,q95,unseen,half_cap],2):
            if i not in (12,13): # quantiles do not add
                close(sum(r[i] for r in parts), value)
    assert not pooled and methods==set(hist)
    for w,src,dest,n,limit,hit,missing,backup,loss in read(wb,"S7P"):
        assert src!=dest and w in methods
        assert hit <= backup <= limit <= n
        assert hit+loss <= n-missing and 0 <= limit-hit-loss <= missing
    return {k:dict(v,expected=float(v["expected"])) for k,v in hist.items()}


def pairings_check(wb):
    from pairing import summary
    expected = list(summary(read(wb,"S7M")))
    observed = read(wb,"S7L")
    assert len(expected)==len(observed)
    for left,right in zip(expected,observed):
        assert len(right)==16
        for x,y in zip(left,right):
            if x in ("",None):
                assert y in ("",None,"n.a.","N/A","–")
            elif isinstance(x,str):
                assert x==y,(x,y)
            else:
                close(x,y)
    return {"comparisons":len(observed)}


def profiles_check(wb):
    groups=read(wb,"S4J")
    strata=read(wb,"S4K")
    folds=read(wb,"S4M")
    for d,l,r,n,ra,rb,a,b,c,t,q1,q3,adj in groups:
        assert n==a+b and ra+rb<=n and q1<=t<=q3
        subset=[v for v in folds if (v[0],v[2],v[3])==(d,l,r)]
        assert [sum(v[j] for v in subset)for j in (4,5,6)]==[n,b,c]
        s=[v for v in strata if tuple(v[:3])==(d,l,r)]
        if s:
            assert [sum(v[j]for v in s) for j in (7,8,9)]==[n,b,c]
            close(sum(v[6]*v[8]/v[7] for v in s)/sum(v[6]for v in s),adj)
    for d,f,deleted,retained,na,nb,total,q in read(wb,"S4L"):
        assert deleted+retained==1000 and 0<q<=total
        assert sum(v[4] for v in folds if (v[0],v[1])==(d,f))==q
    within=read(wb,"S4N")
    for v in within:
        if v[3]!="all":
            continue
        for tag in ("quartile","fold"):
            parts=[a for a in within if a[0]==v[0] and a[3]==tag]
            for i in (5,7,8,10):
                assert sum(a[i]for a in parts)==v[i]
    return {"paired_groups":len(groups),"within_reference_rows":len(within)}


def check(path):
    wb=load_workbook(path,read_only=True,data_only=True)
    try:
        result=dict(objectives=objectives(wb),conditional=conditional(wb),markers=markers(wb))
        if "Table_S7L" in wb.defined_names:
            result.update(pairings=pairings_check(wb),transfer=transfer(wb),
                          profiles=profiles_check(wb))
        return result
    finally:
        wb.close()


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Do not use -O for verification.")
    print(json.dumps(check(Path(sys.argv[1])),indent=2))
