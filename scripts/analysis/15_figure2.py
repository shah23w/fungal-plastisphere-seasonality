"""Figure 2, rebuilt. Fixes two faults in 02_figure5.py:
   (1) the panel-a legend sat on top of the scatter;
   (2) panel a drew a pooled OLS fit, which Figure 1c explicitly refuses to do
       because pooling across sites is where Simpson's paradox enters this corpus.
       The line drawn here is the mean WITHIN-SITE slope through the arm centroid,
       which is the quantity tested in panel b and reported in the text.
   Cleanliness is computed, not eyeballed: every text bbox is tested against every
   drawn point and every other text bbox."""
import json, os, sys, itertools
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy import stats

RES='/Volumes/Shah_Drive/WR/analysis/results'; FIG='/Volumes/Shah_Drive/WR/figures'
N=json.load(open(f'{RES}/NUMBERS.json')); d=pd.read_csv(f'{RES}/block_level_by_arm.tsv',sep='\t')
plt.rcParams.update({'font.family':'Arial','pdf.fonttype':42,'ps.fonttype':42,
                     'axes.linewidth':0.8,'xtick.major.width':0.8,'ytick.major.width':0.8})
INK,GREY='#1A1A1A','#6E6E6E'
C={'MP':'#B8521F','NP':'#1E63B4','RW':'#8A8F94'}
LAB={'MP':'Microplastic','NP':'Natural particle','RW':'River water'}
fails=[]
def chk(c,m):
    print(('[ OK ] ' if c else '[FAIL] ')+m)
    if not c: fails.append(m)

fig=plt.figure(figsize=(11.2,4.15))
gs=fig.add_gridspec(1,3,width_ratios=[1.45,1.0,1.0],wspace=0.34,
                    left=0.062,right=0.988,top=0.80,bottom=0.155)
pts=[]   # every plotted marker, in display coords, for the collision test

# (a) every block against water temperature; line = mean within-site slope
axa=fig.add_subplot(gs[0])
xs=np.linspace(d.temp_C.min(),d.temp_C.max(),50)
for arm in ['RW','NP','MP']:
    sub=d[['temp_C',arm,'site']].dropna()
    axa.scatter(sub.temp_C,sub[arm],s=17,c=C[arm],alpha=.55,lw=0,zorder=2)
    pts += list(zip(sub.temp_C.values,sub[arm].values,[axa]*len(sub)))
    k=np.mean([np.polyfit(g.temp_C,g[arm],1)[0] for _,g in sub.groupby('site')
               if len(g)>=3 and g.temp_C.std()>0])
    axa.plot(xs,k*(xs-sub.temp_C.mean())+sub[arm].mean(),color=C[arm],lw=2.0,
             zorder=3,label=LAB[arm])
    chk(abs(k-N[f'{arm}_slope_all']['slope'])<5e-3,
        f'panel a {arm} line slope {k:+.3f} = tested within-site slope')
axa.set_xlabel('water temperature (°C)',fontsize=10.5)
axa.set_ylabel('log$_2$ fungal read fraction',fontsize=10.5)
axa.set_title('a',loc='left',fontsize=12,fontweight='bold',pad=22)
leg=axa.legend(frameon=False,fontsize=9.5,handlelength=1.5,ncol=3,columnspacing=1.1,
               handletextpad=0.5,loc='lower left',bbox_to_anchor=(-0.005,1.005),
               borderaxespad=0)

# (b) per-site temperature slope, by arm
axb=fig.add_subplot(gs[1]); rng=np.random.default_rng(0)
for i,arm in enumerate(['MP','NP','RW']):
    sl=[np.polyfit(g.temp_C,g[arm],1)[0] for _,g in d.groupby('site')
        if g[arm].notna().sum()>=3 and g.temp_C.std()>0]
    xj=i+rng.uniform(-.17,.17,len(sl))
    axb.scatter(xj,sl,s=20,c=C[arm],alpha=.6,lw=0,zorder=2)
    pts += list(zip(xj,sl,[axb]*len(sl)))
    m_=np.mean(sl); ci=stats.t.ppf(.975,len(sl)-1)*stats.sem(sl)
    axb.plot([i-.3,i+.3],[m_,m_],c=C[arm],lw=2.4,zorder=4)
    axb.plot([i,i],[m_-ci,m_+ci],c=C[arm],lw=1.4,zorder=4)
    p=N[f'{arm}_slope_all']['P']
    axb.text(i,1.70,'P < 0.0001' if p<1e-4 else f'P = {p:.2f}',ha='center',
             fontsize=8.8,color=C[arm] if p<.05 else GREY)
axb.axhline(0,color=GREY,lw=.8,ls=':')
axb.set_xticks(range(3)); axb.set_xticklabels(['MP','NP','RW'],fontsize=10)
axb.set_ylabel('within-site slope\n(log$_2$ per °C)',fontsize=10.5)
axb.set_ylim(-1.35,2.05); axb.set_title('b',loc='left',fontsize=12,fontweight='bold',pad=22)

# (c) winter -> summer paired change, by arm
axc=fig.add_subplot(gs[2])
for i,arm in enumerate(['MP','NP','RW']):
    s=N[f'{arm}_winter_to_summer']; y=s['mean_log2']
    axc.bar(i,y,.56,color=C[arm],zorder=3)
    axc.text(i,y+(.20 if y>0 else -.46),f"{s['fold']:.2f}×",ha='center',
             fontsize=10,fontweight='bold',color=INK)
    axc.text(i,-1.62,f"{s['n_rise']}/{s['n']} sites",ha='center',fontsize=8.6,color=GREY)
axc.axhline(0,color=INK,lw=.9)
axc.set_xticks(range(3)); axc.set_xticklabels(['MP','NP','RW'],fontsize=10)
axc.set_ylabel('winter → summer change\n(log$_2$)',fontsize=10.5)
axc.set_ylim(-2.1,4.9); axc.set_title('c',loc='left',fontsize=12,fontweight='bold',pad=22)

for a in fig.axes:
    for s_ in ('top','right'): a.spines[s_].set_visible(False)
    a.tick_params(colors=INK,labelsize=9.5)

fig.canvas.draw()
R=fig.canvas.get_renderer()

# ── computed cleanliness, not eyeballed
texts=[t for a in fig.axes for t in a.texts]+list(leg.get_texts())
labels=[a.xaxis.label for a in fig.axes]+[a.yaxis.label for a in fig.axes]
boxes=[(t.get_text(),t.get_window_extent(R)) for t in texts+labels if t.get_text()]
hit=[]
for name,bb in boxes:
    pad=bb.expanded(1.02,1.10)
    for x,y,ax in pts:
        px,py=ax.transData.transform((x,y))
        if pad.x0<=px<=pad.x1 and pad.y0<=py<=pad.y1: hit.append((name,round(x,2),round(y,2)))
chk(not hit,f'no text label overlaps a plotted point ({len(hit)} overlaps)'+
    ('' if not hit else ' e.g. '+str(hit[:4])))
ov=[(a[0],b[0]) for (a,b) in itertools.combinations(boxes,2)
    if a[1].overlaps(b[1]) and a[0]!=b[0]]
chk(not ov,f'no two text labels overlap ({len(ov)})'+('' if not ov else ' e.g. '+str(ov[:4])))
fb=fig.get_window_extent(R)
out=[n for n,bb in boxes if bb.x0<fb.x0-1 or bb.x1>fb.x1+1 or bb.y0<fb.y0-1 or bb.y1>fb.y1+1]
chk(not out,f'every label inside the canvas ({len(out)} outside)'+('' if not out else f' {out}'))
chk(not any('×' not in t.get_text() and 'x' in t.get_text() for t in axc.texts),
    'panel c uses the multiplication sign, never the letter x')

for ext in ('pdf','png','tif'):
    p=f'{FIG}/Figure2.{ext}'
    fig.savefig(p,dpi=600 if ext!='pdf' else None,facecolor='white')
    chk(os.path.exists(p) and os.path.getsize(p)>8000,f'figures/Figure2.{ext} written')
plt.close(fig)
print(f'\nSUMMARY checks_failed={len(fails)}'); sys.exit(1 if fails else 0)
