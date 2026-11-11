#!/usr/bin/env python3
"""Four short visual explanations of the completed seven-LP editing example."""
from pathlib import Path
from datetime import datetime,timezone
import hashlib,json,os
os.environ.setdefault('MPLCONFIGDIR','/tmp/strata-clarity-v12-edit')
os.environ.setdefault('SOURCE_DATE_EPOCH','0')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle,Rectangle,FancyBboxPatch,FancyArrowPatch
from matplotlib.text import Text
ROOT=Path(__file__).resolve().parents[4]


def _recorded_names():
    """(folder here, folder as recorded) from recorded_paths.json, longest first."""
    import json
    import os
    spec = os.path.join(os.path.dirname(os.path.abspath(__file__)), "recorded_paths.json")
    with open(spec, encoding="utf-8") as handle:
        prefixes = json.load(handle)["prefixes"]
    pairs = [(new.rstrip("/"), old.rstrip("/")) for old, new in prefixes.items()
             if old.startswith(("results/", "configs/", "data/"))]
    return sorted(pairs, key=lambda pair: -len(pair[0]))


_RECORDED_NAMES = _recorded_names()


def recorded_name(rel):
    """Name a path of this layout as the measurement records name it (the
    working layout they were measured in); other paths are returned unchanged."""
    for new, old in _RECORDED_NAMES:
        if rel == new or rel.startswith(new + "/"):
            return old + rel[len(new):]
    return rel

OUT=ROOT/'figures/strata/figure_manifests/workflow';WORK=ROOT/'results/strata/figure_manifests/workflow'
INK,MUTED,LIGHT,GREEN,ORANGE,BLUE,RED='#183047','#586773','#c5cdd2','#009E73','#E69F00','#0072B2','#D55E00'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main():
    source=ROOT/'results/strata/edit_routes/edit_routes/edit_routes_report.json';d=json.loads(source.read_text())
    assert d['status']=='passed_checked_edit_routes'and d['counts']['gurobi_optimizations']==7
    routes=d['PGI_restoration_routes'];matrix=[[r['biological_state']['PGI_present']for r in routes],
        [r['P_has_PGI']for r in routes],['PGI'in r['result']['fluxes']for r in routes]]
    assert matrix==[[True,False,False],[True,True,False],[True,True,True]]
    c=d['custom_constraint'];assert c['saved_P_mathematical_identity_preserved']and c['N_only_edit_dropped_by_unchanged_P_reconstruction']
    assert d['profile_rejection_before_solve']['optimizations_while_mismatched']==0
    plt.rcParams.update({'font.family':['Liberation Sans','DejaVu Sans'],'font.size':8.5,'pdf.fonttype':42,'svg.fonttype':'none',
        'svg.hashsalt':'strata-figure-clarity-v12-edit','figure.facecolor':'white','savefig.facecolor':'white','text.color':INK})
    fig=plt.figure(figsize=(170/25.4,178/25.4));ax=fig.add_axes([0,0,1,1]);ax.set(xlim=(0,170),ylim=(178,0));ax.axis('off')
    def text(x,y,s,size=8.5,bold=False,ha='left',va='top',color=INK):
        return ax.text(x,y,s,fontsize=size,fontweight='bold'if bold else'normal',ha=ha,va=va,color=color,linespacing=1.12)
    def panel(y,letter,title):text(3,y,letter,11,True);text(11,y,title,9.5,True)
    def line(points,color=INK,lw=.85):ax.plot([p[0]for p in points],[p[1]for p in points],color=color,lw=lw,solid_capstyle='round')
    def arrow(x1,y1,x2,y2,color=MUTED):ax.add_patch(FancyArrowPatch((x1,y1),(x2,y2),arrowstyle='-|>',mutation_scale=8,lw=.9,color=color))
    def badge(x,y,n,col):
        ax.add_patch(Circle((x,y),2.05,fc=col,ec='none'));text(x,y,str(n),9,True,'center','center','white'if col==GREEN else INK)
    def document(x,y,label='P',relation=False):
        ax.add_patch(FancyBboxPatch((x-5.5,y-6),11,12,boxstyle='round,pad=0,rounding_size=.7',fc='#f7f9fa',ec=INK,lw=.9))
        for dy in [-2.7,0,2.7]:line([(x-3.6,y+dy),(x+3.6,y+dy)],LIGHT,.8)
        text(x,y-11,label,9,True,'center')
        if relation:text(x+6.4,y,'+',11,True,'left','center',GREEN)
    def solver(x,y,label='N',relation=False):
        for i in range(3):
            for j in range(3):ax.add_patch(Rectangle((x-4.8+j*3.5,y-4.6+i*3.3),2.3,2.2,fc=INK if(i+j)%2==0 else'#e3e8ec',ec='none'))
        for s in [-1,1]:line([(x+s*5.8,y-5.5),(x+s*6.6,y-5.5),(x+s*6.6,y+5.5),(x+s*5.8,y+5.5)])
        text(x,y-11,label,9,True,'center')
        if relation:text(x+7.5,y,'+',11,True,'left','center',GREEN)
    def organism(x,y):
        ax.add_patch(FancyBboxPatch((x-10,y-5),20,10,boxstyle='round,pad=0,rounding_size=5',fc='#f7f9fa',ec=INK,lw=.9))
        pts=[(x-6,y+1),(x-2,y-2),(x+2,y+1),(x+6,y-2)];line(pts,lw=.7)
        for px,py in pts:ax.add_patch(Circle((px,py),.8,fc='white',ec=INK,lw=.7))
        text(x,y-11,'θ',10,True,'center')
    def tick(x,y,state=True):
        if state:line([(x-1.5,y),(x-.3,y+1.2),(x+2,y-1.7)],INK,1.2)
        else:line([(x-1.5,y),(x+1.7,y)],LIGHT,1.2)
    panel(3,'A','Choose where to restore PGI')
    for x,kind,action in [(30,'theta','Restore reaction'),(85,'P','Add flux + coefficients'),(140,'N','Add flux + coefficients')]:
        {'theta':organism,'P':document,'N':solver}[kind](x,24)
        text(x,32,action,8.5,False,'center')
    badge(22,42,4,GREEN);arrow(25,42,35,42);badge(39,42,5,ORANGE)
    badge(85,42,5,ORANGE)
    # A pencil indicates a direct native edit; it is not an eighth operation.
    line([(136,43.5),(143,38.5)],INK,1.5);line([(136,43.5),(135.5,44.2),(137,44)],INK,.7)
    panel(51,'B','Where is PGI recorded?')
    for x,label in zip([82,116,150],['Edit θ','Edit P','Edit N']):text(x,60,label,8.5,True,'center')
    for i,(label,states)in enumerate(zip(['PGI in θ','PGI flux in P','PGI flux in N'],matrix)):
        y=69+i*7;text(10,y,label,8.5,False,'left','center')
        for x,state in zip([82,116,150],states):tick(x,y,state)
    panel(91,'C','Reuse a saved flux relation')
    text(85,99,r'$v_{\mathrm{G6PDH2r}}\geq 0.8\,v_{\mathrm{GLCpts}}$',9,False,'center')
    text(6,114,'Edit P',8.5,True,va='center');document(44,116,relation=True)
    arrow(56,116,75,116);text(65,108,'Save / load',8.5,False,'center')
    document(88,116,label='Saved P',relation=True);arrow(101,116,130,116,ORANGE);badge(116,116,5,ORANGE)
    solver(145,116,label='New N',relation=True)
    text(6,134,'Edit N',8.5,True,va='center');solver(44,136,relation=True)
    document(88,136,label='Unchanged P');arrow(101,136,130,136,ORANGE);badge(116,136,5,ORANGE)
    solver(145,136,label='New N');tick(158,136,False)
    panel(150,'D','Check numerical settings')
    for i in range(3):
        y=161+i*2.3;line([(20,y),(40,y)],INK,.85);ax.add_patch(Circle((25+4*i,y),1,fc='white',ec=INK,lw=.8))
    document(85,164,label='');ax.add_patch(Circle((145,164),5,fc='white',ec=INK,lw=.9));tick(145,164)
    arrow(48,164,72,164);arrow(98,164,133,164)
    for x,label in [(30,'Set'),(85,'Read'),(145,'Check')]:text(x,171,label,8.5,False,'center')
    fig.canvas.draw();renderer=fig.canvas.get_renderer();small=[];outside=[]
    for t in fig.findobj(Text):
        if not t.get_visible()or not t.get_text().strip():continue
        b=t.get_window_extent(renderer)
        if t.get_fontsize()<8.49:small.append(t.get_text())
        if b.x0<-.5 or b.y0<-.5 or b.x1>fig.bbox.width+.5 or b.y1>fig.bbox.height+.5:outside.append(t.get_text())
    assert not small and not outside,{'small':small,'outside':outside}
    OUT.mkdir(parents=True,exist_ok=True);formats={}
    for ext in ['pdf','svg','png']:
        p=OUT/('fig6_edit_routes.'+ext);meta={'Creator':'STRATA figure clarity revision','CreationDate':None,'ModDate':None}if ext=='pdf'else{'Creator':'STRATA figure clarity revision','Date':None}if ext=='svg'else{'Software':'STRATA figure clarity revision'}
        fig.savefig(p,dpi=450,metadata=meta,bbox_inches=None);formats[ext]={'path':recorded_name(str(p.relative_to(ROOT))),'sha256':sha(p)}
    plt.close(fig)
    facts={'record_matrix':matrix,'restored_PGI_growth':[r['result']['objective']for r in routes],
        'constraint_expression':c['expression'],'selected_ratio_is_illustrative_software_test':.8,
        'P_saved_reloaded_identity_preserved':True,'N_only_edit_absent_after_reconstruction_from_unchanged_P':True,
        'mismatched_settings_stop_only_when_explicit_check_invoked':True,'comparative_usability_or_error_rate_measured':False,
        'historical_solver_calls':7,'new_solver_calls':0}
    record={'latex_labels':['fig:edit_routes'],'pdf':formats['pdf']['path'],'formats':formats,
        'panels':['A: three PGI editing entry points','B: PGI records in theta P N','C: saved mathematical relation versus solver-only edit','D: explicit numerical-setting readback and check'],
        'caption_facts':facts,'qa':{'passed':True,'minimum_text_pt':8.5,'text_below_minimum':small,'text_outside_canvas':outside},
        'width_mm':170,'height_mm':178}
    report={'status':'rendered_awaiting_independent_review','created_utc':datetime.now(timezone.utc).isoformat(),
        'producer':recorded_name(str(Path(__file__).relative_to(ROOT))),'producer_sha256':sha(__file__),
        'input_sha256':{recorded_name(str(source.relative_to(ROOT))):sha(source)},'new_solver_calls':0,'figures':{'fig6_edit_routes':record}}
    (WORK/'manifest_edit_routes.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({'figures':1,'panels':4,'new_solver_calls':0}))
if __name__=='__main__':main()
