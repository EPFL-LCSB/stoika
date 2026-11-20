"""Recorded robustness, fair benchmarking and bounded task applications."""
from collections import Counter
import statistics
from matplotlib.colors import ListedColormap
from _lib.kit import evidence,load_json,rel,setup_axes

REPORT=evidence("participation_study","summary.json")
SOURCES=[REPORT]
COLORS={"fba":"#0072B2","tfa":"#D55E00"}
METHODS=["membership","expansion","max_coverage","hybrid","reaction_enum","enumeration"]
SHORT=["Member","Expand","Cover","Hybrid","State flip","Cuts"]


def load():
    data=load_json(REPORT)
    assert not data["audit_failures"] and not data["truth_failures"]
    return data


def style(ax,title):
    setup_axes(ax);ax.tick_params(labelsize=6)
    ax.set_title(title,loc="left",fontsize=7.2,pad=10)
    ax.xaxis.label.set_fontsize(6.2);ax.yaxis.label.set_fontsize(6.2)


def source(ctx,label,x,y,measure,**kwargs):
    ctx.src.src(ctx.panel,label,x,y,measure,rel(REPORT),**kwargs)


def records(data,stage):return [d for d in data["contexts"] if d["stage"]==stage]


def floor(ax,ctx):
    for arm in ["fba","tfa"]:
        for i,eps in enumerate(["1e-05","1e-06","1e-07"]):
            d=next(r for r in records(ctx.data,"robustness") if r["context"]=="floor_"+eps+"_"+arm)
            g=next(r for r in d["relative_bounds"] if r["slack"]==3)
            lo,hi=len(g["a_minus"]),len(g["a_plus"]);x=i+(-.07 if arm=="fba" else .07)
            ax.plot([x,x],[lo,hi],color=COLORS[arm],lw=1.2)
            ax.plot(x,lo,"o",color=COLORS[arm],ms=4,label=arm.upper() if i==0 else None)
            if hi>lo:ax.plot(x,hi,"_",color=COLORS[arm],ms=7)
            source(ctx,arm+"/"+eps,lo,hi,"union_size_bracket",slack=3)
    ax.set_xticks([0,1,2],["$10^{-5}$","$10^{-6}$","$10^{-7}$"])
    ax.set(xlabel="Activity floor (physical flux units)",ylabel="Union size at m=3",ylim=(61,77),xlim=(-.35,2.35))
    ax.legend(frameon=False,fontsize=6)
    style(ax,"Activity-floor sensitivity")


def directions(ax,ctx):
    labels=[];y=0
    for variant,short in [("floor_1e-05","Native / "),("loopless","Loopless / "),("strict_dg","")]:
        for arm in ["fba","tfa"]:
            ds=[d for d in records(ctx.data,"robustness") if d["context"]==variant+"_"+arm]
            if not ds:continue
            d=ds[0];g=next(r for r in d["relative_bounds"] if r["slack"]==3)
            lo,hi=len(g["a_minus"]),len(g["a_plus"])
            ax.plot([lo,hi],[y,y],color=COLORS[arm],lw=2)
            ax.plot(lo,y,"o",color=COLORS[arm],ms=4)
            if hi>lo:ax.plot(hi,y,"|",color=COLORS[arm],ms=8)
            k=d["minimum_bracket"]["lower"]
            name="FBA" if arm=="fba" else ("TFA, δ > 0" if variant=="strict_dg" else "TFA, δ = 0")
            labels.append(f"{short}{name}\nk*={k}, K={k+3}")
            source(ctx,variant+"/"+arm,lo,hi,"union_size_bracket",minimum=k,absolute_ceiling=k+3)
            y+=1
    ax.set_yticks(range(y),labels);ax.invert_yaxis()
    ax.set(xlim=(59,77),xlabel="Union size; relative allowance m=3")
    style(ax,"Direction policies change the family")


def rejection(ax,ctx):
    ds=records(ctx.data,"robustness")
    variants=[("floor_1e-05",r"Floor $10^{-5}$"),("floor_1e-06",r"Floor $10^{-6}$"),("floor_1e-07",r"Floor $10^{-7}$"),("presolve","Presolve 2"),("scale100","Units ×100"),("loopless","Loopless"),("strict_dg","TFA, δ > 0")]
    for i,(key,label) in enumerate(variants):
        rows=[r for d in ds if d["info"]["variant"]==key for r in d["runs"]]
        rejected=sum(r["invalid"] for r in rows)
        ax.barh(i,rejected,color="#CC79A7",height=.65)
        ax.text(rejected+.12,i,f"{rejected}/{len(rows)}",va="center",fontsize=6)
        source(ctx,key,len(rows),rejected,"rejected_policy_runs")
    ax.set_yticks(range(len(variants)),[x[1] for x in variants]);ax.invert_yaxis()
    ax.set(xlim=(0,5.4),xlabel="Rejected run / attempts")
    style(ax,"Rejected robustness runs")


def independent(ax,ctx):
    rows=ctx.data["independent_checks"]
    values=[sum(r["agrees_with_gurobi"] is True for r in rows),
            sum(r["agrees_with_gurobi"] is None and r["audit_valid"] is not False for r in rows),
            sum(r["audit_valid"] is False or r["agrees_with_gurobi"] is False for r in rows)]
    labels=["Corroborated","Unresolved","Rejected / conflict"]
    ax.barh(range(3),values,color=["#009E73","#D9DEE3","#CC79A7"],height=.6)
    for i,n in enumerate(values):ax.text(n+.2,i,str(n),fontsize=6,va="center")
    ax.set_yticks(range(3),labels);ax.invert_yaxis()
    ax.set(xlabel="Selected SCIP checks",xlim=(0,max(18,max(values)+3)))
    style(ax,"Independent solver checks")
    for label,n in zip(labels,values):source(ctx,label,n,n,"independent_solver_outcome")


def analytical_calls(ax,ctx):
    ds=[d for d in records(ctx.data,"benchmark") if d["info"].get("q")==16]
    for offset,coupled,color,name in [(-.17,True,"#0072B2","2 networks"),(.17,False,"#E69F00","65,536 networks")]:
        for i,method in enumerate(METHODS):
            rows=[r for d in ds if d["info"]["coupled"]==coupled for r in d["runs"]
                  if r["method"]==method and r["absolute_ceiling"]==d["info"]["truth_k"]]
            n=statistics.median(r["solver_calls"] for r in rows)
            closed=sum(r["union_closed"] for r in rows)
            ax.bar(i+offset,n,width=.3,color=color,alpha=.85,label=name if i==0 else None,
                   hatch="" if closed==len(rows) else "//")
            source(ctx,name+"/"+method,n,closed,"median_calls_and_closed_count",n_repeats=len(rows))
    ax.set_xticks(range(6),SHORT,rotation=45,ha="right")
    ax.set(ylabel="Median additional native calls",xlabel="Same k*=16, same union size=32",ylim=(0,105))
    ax.legend(frameon=False,fontsize=5.8)
    style(ax,"Queries at a common union target")


def closure(ax,ctx):
    ds=records(ctx.data,"benchmark")
    for offset,analytical,color,name in [(-.17,True,"#0072B2","Analytical"),(.17,False,"#D55E00","Metabolic")]:
        for i,method in enumerate(METHODS):
            rows=[r for d in ds if (d["info"]["model_id"]=="analytical")==analytical for r in d["runs"] if r["method"]==method]
            n=sum(r["union_closed"] for r in rows);total=len(rows)
            ax.bar(i+offset,n/total,width=.3,color=color,label=name if i==0 else None)
            ax.text(i+offset,n/total+.025,f"{n}/{total}",rotation=90,ha="center",va="bottom",fontsize=5.3)
            source(ctx,name+"/"+method,total,n,"closure_count")
    ax.set_xticks(range(6),SHORT,rotation=45,ha="right");ax.set_ylim(0,1.30)
    ax.set(ylabel="Fraction of targets with certified union")
    ax.legend(frameon=False,fontsize=5.8,loc="upper right")
    style(ax,"Closure under equal budgets")


def paired_cost(ax,ctx):
    pairs=ctx.data["benchmark_pairs"]
    for i,method in enumerate(METHODS[1:]):
        rows=[r for r in pairs if r["method"]==method and r["both_closed"]]
        values=[r["wall_ratio_to_membership"] for r in rows]
        for j,val in enumerate(values):
            ax.plot(i+(j%7-3)*.035,val,"o",color="#0072B2",ms=2.5,alpha=.5)
        if values:ax.plot(i,statistics.median(values),"D",color="#D55E00",ms=4)
        ax.text(i,.035,f"n={len(rows)}",ha="center",fontsize=5.8)
        source(ctx,method,len(rows),statistics.median(values) if values else None,"paired_wall_ratio")
    ax.axhline(1.,color="#7F8C8D",lw=.8,ls="--")
    ax.set_yscale("log");ax.set_ylim(.025,40)
    ax.set_xticks(range(5),SHORT[1:],rotation=45,ha="right")
    ax.set(ylabel="Query wall time / optimised membership")
    style(ax,"Paired cost conditional on closure")


def metabolic_budget(ax,ctx):
    groups=[("glucose","fba"),("glucose","tfa"),("acetate","fba")]
    grid=[]
    for carbon,arm in groups:
        ds=[d for d in records(ctx.data,"benchmark") if d["info"]["model_id"]=="core" and d["info"]["carbon"]==carbon and d["info"]["arm"]==arm]
        grid.append([[r for d in ds for r in d["runs"] if r["method"]==method and r["slack"]==3] for method in METHODS])
    ax.imshow([[sum(r["union_closed"] for r in rows)/len(rows) for rows in line] for line in grid],
              cmap=ListedColormap(["#E5E8EB","#E7D0A5","#D1E9DE","#A3D4C3"]),vmin=0,vmax=1,aspect="auto")
    for y,line in enumerate(grid):
        for x,rows in enumerate(line):
            wall=statistics.median(r["wall_sec"] for r in rows);n=sum(r["union_closed"] for r in rows)
            ax.text(x,y,f"{wall:.1f}s\n{n}/3",ha="center",va="center",fontsize=5.5)
            source(ctx,str(groups[y])+"/"+METHODS[x],wall,n,"median_time_and_closure",slack=3)
    ax.set_xticks(range(6),SHORT,rotation=45,ha="right",fontsize=5.6)
    ax.set_yticks(range(3),["Glucose FBA","Glucose TFA","Acetate FBA"])
    ax.set_xlabel("Median time; closed / 3 seeds",fontsize=5.7)
    style(ax,"Core-model closure at m=3")


def task_minimum(ax,ctx):
    ds=records(ctx.data,"tasks");labels=[]
    for y,d in enumerate(ds):
        b=d["minimum_bracket"];L,U=b["lower"],b["upper"]
        label=d["context"].replace("iML1515_","E. coli / ").replace("iJN1462_","P. putida / ").replace("_"," ")
        labels.append(label)
        if U is None:
            ax.plot(L,y,"x",color="#7F8C8D",ms=5);ax.text(L+2,y,"no audited incumbent",va="center",fontsize=5.6)
        else:
            ax.plot([L,U],[y,y],color=COLORS[d["info"]["arm"]],lw=1.7)
            ax.plot(L,y,"o",color=COLORS[d["info"]["arm"]],ms=3)
            if L!=U:ax.plot(U,y,"|",color=COLORS[d["info"]["arm"]],ms=7)
        source(ctx,d["context"],L,U,"minimum_cardinality_bracket")
    ax.set_yticks(range(len(ds)),labels);ax.invert_yaxis()
    ax.set(xlabel="Minimum active reaction count")
    style(ax,"Independent task minimum bounds")
    ax.tick_params(axis="y",labelsize=5.0)


def task_unions(ax,ctx):
    ds=records(ctx.data,"tasks")
    for y,d in enumerate(ds):
        for m,offset in [(0,-.12),(1,.12)]:
            groups=[g for g in d["relative_bounds"] if g["slack"]==m]
            if not groups:continue
            g=groups[0];lo,hi=len(g["a_minus"]),len(g["a_plus"]);J=len(d["case"]["counted"])
            color="#0072B2" if m==0 else "#E69F00"
            ax.plot([lo/J*100,hi/J*100],[y+offset,y+offset],color=color,lw=1.4)
            ax.plot(lo/J*100,y+offset,"o",color=color,ms=3,label=f"m={m}" if y==0 else None)
            if hi>lo:ax.plot(hi/J*100,y+offset,"|",color=color,ms=7)
            source(ctx,d["context"]+f"/m{m}",lo,hi,"true_near_minimum_union_bracket",counted_size=J)
    ax.set_yticks(range(len(ds)),[d["context"].replace("iML1515_","").replace("iJN1462_","Pp ").replace("_"," ") for d in ds])
    ax.invert_yaxis();ax.set(xlim=(-3,105),xlabel="Participation bound (% of counted universe)")
    ax.legend(frameon=False,fontsize=5.7,loc="lower right")
    style(ax,"Whole-network union uncertainty")
    ax.tick_params(axis="y",labelsize=5.3)


def withheld(ax,ctx):
    rows=ctx.data["uncertain_controls"][0]["relative_bounds"]
    for y,r in enumerate(rows):
        lo,hi=len(r["a_minus"]),len(r["a_plus"])
        ax.plot([lo,hi],[y,y],color="#0072B2",lw=2)
        ax.plot(lo,y,"o",color="#0072B2",ms=4)
        if lo!=hi:ax.plot(hi,y,"|",color="#0072B2",ms=8)
        source(ctx,f"L{r['minimum_lower']}U{r['minimum_upper']}m{r['slack']}",lo,hi,"withheld_certificate_union_bounds")
    ax.set_yticks(range(len(rows)),[f"k* in [{r['minimum_lower']},{r['minimum_upper']}], m={r['slack']}" for r in rows])
    ax.invert_yaxis();ax.set(xlim=(-.3,4.5),xticks=[0,1,2,3,4],xlabel="Inner–outer union size")
    ax.text(.02,.04,"F4: certificate deliberately withheld;\nnot a naturally interrupted minimum",transform=ax.transAxes,fontsize=5.8)
    style(ax,"Closure with an open minimum")


def energy(ax,ctx):
    rows=ctx.data["energy_controls"]
    labels=[]
    for y,r in enumerate(rows):
        value={"substrate_free_atp_feasible":1,"substrate_free_atp_infeasible":0,"unresolved":.5}[r["outcome"]]
        color="#CC79A7" if value==1 else "#009E73" if value==0 else "#E69F00"
        ax.plot(value,y,"o",color=color,ms=5)
        labels.append(r["context"].replace("iML1515_","").replace("iJN1462_","Pp ").replace("_atp","").replace("_"," "))
        source(ctx,r["context"],value,value,"no_substrate_atp_outcome",outcome=r["outcome"])
    ax.set_yticks(range(len(rows)),labels);ax.invert_yaxis()
    ax.set_xticks([0,.5,1],["Infeasible","Unresolved","Feasible"])
    ax.set(xlim=(-.18,1.18),xlabel="ATP demand without external substrates")
    style(ax,"ATP without external substrates")


PANELS={"floor":floor,"directions":directions,"rejection":rejection,"independent":independent,
        "analytical_calls":analytical_calls,"closure":closure,"paired_cost":paired_cost,"metabolic_budget":metabolic_budget,
        "task_minimum":task_minimum,"task_unions":task_unions,"withheld":withheld,"energy":energy}
