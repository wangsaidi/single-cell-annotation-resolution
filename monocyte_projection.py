"""Reproduce the IFNB projection check from the staged archive. Run with Python 3.10+."""
import argparse,json
from collections import Counter,defaultdict
from pathlib import Path
from check_transfer import verified,loo,mode,halves,tabulate,apply,REPS,summarize_halves
import numpy as np

def projection(records):
    types = {"CD14 Mono","CD16 Mono"}
    pairs = {False: defaultdict(Counter), True: defaultdict(Counter)}
    final = {False: Counter(), True: Counter()}
    sims = {focus:np.zeros((REPS,3),dtype=np.int64) for focus in (False,True)}
    details=[]
    backed_off=0
    for (dataset,fold),calls in sorted(records.items()):
        if dataset != "IFNB":
            continue
        ids = sorted(cid for cid,entry in calls.items() if entry['AUCell'][1] in types)
        masks = halves(dataset,fold,ids,len(ids)//2)
        for focal in (False, True):
            blocks=defaultdict(Counter)
            values=[]
            for cid in ids:
                entry=calls[cid]
                state,y = entry["AUCell"]
                if y not in types:
                    continue
                active = json.loads(state)
                group = tuple(k for k in active if not focal or k in types)
                values.append((group,y))
                blocks[group][y]+=1
                pairs[focal][group][y]+=1
            count=tabulate(values)
            totals=count(slice(None))
            for j,mask in enumerate(masks):
                a=count(mask)
                b=totals-a
                sims[focal][j]+=(apply(a,b)+apply(b,a))[:3]
            numbers = loo(blocks,Counter())
            if not focal:
                coarse = defaultdict(Counter)
                for group, counts in blocks.items():
                    coarse[tuple(k for k in group if k in types)].update(counts)
                for group, counts in blocks.items():
                    if sum(counts.values()) == 1:
                        label=next(iter(counts))
                        other=coarse[tuple(k for k in group if k in types)]-counts
                        backed_off += int(mode(other)==label)
            details.append(dict(fold=fold,form="indicators" if focal else "full",
                **{k:numbers[k] for k in ["n","fold_ceiling","loo_matches","fallback_matches",
                "singleton_loss","tied_loss","one_vote_loss"]}))
            numbers["blocks"]=len(blocks)
            final[focal].update(numbers)
    response={}
    for focal in (False,True):
        stats = final[focal]
        stats["states"]=len(pairs[focal])
        stats["pooled_ceiling"]=sum(max(x.values()) for x in pairs[focal].values())
        stats["random_tie_expected"]=float(stats["random_tie_expected"])
        response["indicators" if focal else "full"] = dict(stats)
        response['indicators' if focal else 'full'].update(summarize_halves(sims[focal]))
    response['full']['indicator_fallback_matches']=response['full']['loo_matches']+backed_off
    response['by_fold']=details
    return response

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--staged",type=Path,required=True)
    options=p.parse_args()
    print(json.dumps(projection(verified(options.staged/"source_data")),indent=2))
