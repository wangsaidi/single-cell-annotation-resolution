"""Current panels for the matched comparisons. All inputs stay in the staged directory."""
import csv


def update_metadata(root):
    """Update the two affected records before computing or plotting the new panels."""
    for figure, label, title, stem, question, metric, unit in [
        (2, 'a1', 'CellTypist errors', 'A1_voting',
         'How do observed errors compare with optima by cluster and by pooled vote?',
         'Observed errors, conditional minima and signed changes', 'cells'),
        (6, 'b2', 'BA loss at maximum accuracy', 'B_objectives',
         'Can the same mapping optimise both scores?',
         'Maximum BA minus highest BA at maximum accuracy', 'percentage points'),
    ]:
        path = root / f'fig{figure}' / 'metadata' / 'claim_to_evidence_matrix.tsv'
        with path.open(encoding='utf-8-sig', newline='') as stream:
            reader = csv.DictReader(stream, delimiter='\t')
            columns = reader.fieldnames
            entries = list(reader)
        row, = [r for r in entries if r['panel_id'] == label]
        data = f'source_data/{stem}.csv'
        row.update(
            panel_title_internal=title, visible_panel_title_or_label=title,
            panel_scientific_question=question, evidence_role=metric,
            panel_claim_type='Empirical and theoretical' if figure == 2 else 'Theoretical',
            evidence_grade='E2 + T2' if figure == 2 else 'T2',
            data_source_class='D2 + D6' if figure == 2 else 'D6',
            empirical_or_simulation_or_model_or_theoretical_or_conceptual='Archived outcomes and conditional limits',
            unique_contribution=metric, counts_toward_evidence_panel_target='yes',
            analytical_derivation_path='../resolution.py', theoretical_model_code_path='../matched_bounds.py',
            numerical_solver_output_path=data, plot_data_path=data, source_data_file=data,
            analysis_code_path='../matched_bounds.py', statistics_code_path='../resolution.py',
            plotting_code_path='../current_panels.py', metric=metric, unit=unit, effect_size=metric,
            analytical_equations_or_model='Sum of row maxima of counts or reference-normalised counts',
            analytical_assumptions='One assignment per state within each dataset. All observed classes allowed.',
            solver_settings='Exact rational arithmetic with secondary objective tie breaking',
            theoretical_uncertainty_or_solver_tolerance='Exact before display rounding',
            reviewer_risk='Reference-conditioned maxima do not estimate prediction on unseen cells.',
            panel_decision='Keep the distinction between archived decisions and retrospective optima explicit.')
        with path.open('w', encoding='utf-8', newline='') as stream:
            writer = csv.DictWriter(stream, fieldnames=columns, delimiter='\t')
            writer.writeheader()
            writer.writerows(entries)


def voting_table(root, datasets):
    import gzip
    from collections import defaultdict
    import pandas as pd
    from matched_bounds import voting_limits

    records = defaultdict(list)
    with gzip.open(root / "fig2" / "data" / "cells.csv.gz", "rt", encoding="utf-8-sig") as stream:
        for row in csv.DictReader(stream):
            records[row["dataset"].rsplit("/", 1)[-1]].append(row)
    assert set(records) == set(datasets)
    data = []
    for ds in datasets:
        limits = voting_limits(records[ds])
        n = len(records[ds])
        raw = n - limits["raw"]
        c = limits["clusters"]["min_errors"]
        v = limits["pooled"]["min_errors"]
        voted = n - limits["observed"]
        data.append([ds, raw, c, v, voted, c - raw, v - c, voted - v])
    tab = pd.DataFrame(data, columns=["dataset", "raw", "cluster", "pooled", "voted",
                                     "cluster_step", "pool_step", "vote_step"]).set_index("dataset")
    tab.loc["All"] = tab.sum()
    return tab


def error_panel(ax, text, rect, rule, name, tab):
    import numpy as np
    assert tab.iloc[:,1:4].sub(tab.iloc[:,:3].to_numpy()).equals(
        tab.iloc[:,4:].set_axis(tab.columns[1:4],axis=1))
    ink,sub,rule_col="#142F42","#40576A","#C9D7E0"
    cols=["#A44506","#1F527B","#6F4282","#952548"]
    xpos=[52,77,103,128]
    change_x=[155,190,225]
    text(ax,135,4,"* Theoretical minimum",5.65,sub,"right")
    text(ax,0,13,"Dataset",5.7,ink,b=True)
    for x,h,c in zip(xpos,["Raw","Cluster*","Pooled*","Voted"],cols):
        text(ax,x,13,h,5.65,c,"center",True)
    for x,h,c in zip(change_x,["Cluster","Pooling","Vote"],cols[1:]):
        text(ax,x,13,h,5.65,c,"center",True)
    rule(ax,138.4,9.4,138.4,82,rule_col,.6)
    rule(ax,0,17,245,17,rule_col,.42)
    rule(ax,0,74.6,245,74.6,rule_col,.5)
    for i,(ds,r) in enumerate(tab.iterrows()):
        total=ds=="All"
        special=ds=="Silver"
        y=20.9+i*7.14+1.45*total
        if special: rect(ax,-.2,y-3.48,135.8,6.96,"#FEF0D4")
        if not total and i in [1,3,5,7]: rect(ax,-.2,y-3.48,135.8,6.96,"#F2F6F9")
        text(ax,0,y,name(ds),5.7,ink,b=special or total)
        for x,v,c in zip(xpos,r.iloc[:4],cols):
            text(ax,x,y,v,5.9 if total else 5.65,c if total else ink,"center",special or total)
        for x,v,c in zip(change_x,r.iloc[4:],cols[1:]):
            col="#006F61" if v<0 else c
            if not total:
                # A common signed scale in all three columns, clipped at neither end.
                start=x-11.5
                width=v*0.103
                rule(ax,start,y-2.3,start,y+2.3,"#AEBECA",.45)
                if v:
                    rect(ax,min(start,start+width),y-1.55,abs(width),3.10,col)
                lab=f"{v:+d}".replace("-","−") if v else "0"
                text(ax,x+15.4,y,lab,5.55,col if v else sub,"right",v!=0)
            else:
                text(ax,x,y,f"{v:+d}",5.9,col,"center",True)


def contrast_panel(p, methods, datasets, fg, root):
    import numpy as np
    import pandas as pd
    from matplotlib.colors import LinearSegmentedColormap
    from matched_bounds import read_staged

    _, bounds = read_staged(root.parent.parent, methods)
    tab = pd.DataFrame([dict(dataset=ds, method=method, **{
        key: float(value) if key.endswith("_pp") else value for key, value in values.items()
    }) for (ds, method), values in bounds.items()])
    tab.to_csv(root / "source_data" / "B_objectives.csv", index=False)
    t=tab.pivot(index="method",columns="dataset",values="ba_loss_pp").loc[list(methods),list(datasets)]
    z=t.to_numpy()
    n=int((z>0).sum())
    assert n == (~tab.joint_optimum).sum() and z.max() < 13 and np.all(z >= 0)
    # A linear pale-to-dark sequential scale. Exact zero is separately labelled.
    ramp=LinearSegmentedColormap.from_list("ba_penalty",["#FAE4CA","#E6A670","#C95F42","#8A233D"],N=512)
    p.header(382,17.4,"b2","BA loss at max. accuracy (pp)")
    p.t(433,25.6,f"Theoretical   ·   {n}/{z.size} positive",5.8,"#43606B","center")
    left=382.0
    width=(484.5-left)/8
    for j in range(8):
        p.t(left+(j+.5)*width,33.4,j+1,5.85,"#142F3D","center",True)
    for i,vv in enumerate(z):
        for j,val in enumerate(vv):
            y=39+i*8.68
            x=left+j*width
            color=ramp(val/13) if val else "#EDF2F4"
            p.box(x+.26,y+.27,width-.52,8.68-.54,color)
            p.t(x+width/2,y+8.68/2,f"{val:.1f}" if val else "0",5.55,
                fg(color) if val else "#546773","center",bool(val and val<10))
