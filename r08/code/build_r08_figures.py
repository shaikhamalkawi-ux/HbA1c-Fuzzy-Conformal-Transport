"""Render vector scientific figures and LaTeX tables from aggregate R07/R08 evidence."""
from pathlib import Path
import numpy as np,pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib.lines import Line2D
import argparse
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'ps.fonttype':42,'axes.labelcolor':'#203747','text.color':'#203747','xtick.color':'#203747','ytick.color':'#203747','axes.edgecolor':'#526d7a','savefig.facecolor':'white'})
NAVY='#134f76';TEAL='#00867c';GOLD='#bb6424';GRAY='#647784';RED='#ad423b';PURPLE='#7355a2'
def save(fig,path):
    fig.savefig(path,bbox_inches='tight',pad_inches=.07);plt.close(fig)
def framework(p):
    f,ax=plt.subplots(figsize=(9,3.8));ax.set_xlim(0,10);ax.set_ylim(0,5);ax.axis('off')
    def node(x,y,w,h,title,sub,col=NAVY,fs=9):
        a=FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.06,rounding_size=.1',fc='#f1f6f8',ec=col,lw=1.2);ax.add_patch(a)
        ax.text(x+w/2,y+h*.67,title,ha='center',va='center',weight='bold',fontsize=fs,color=col)
        ax.text(x+w/2,y+h*.28,sub,ha='center',va='center',fontsize=7.6)
    def arrow(a,b,col=GRAY):
        ax.add_patch(FancyArrowPatch(a,b,arrowstyle='-|>',color=col,mutation_scale=11,lw=1.2,connectionstyle='arc3,rad=0'))
    node(.1,3.62,2.85,1.0,'Source: NHANES J','2,219 measured outcomes')
    node(3.57,3.62,2.85,1.0,'First-visit anchor','8,070 nonrepeat report pairs',TEAL)
    node(7.03,3.62,2.85,1.0,'External outcomes','34,513 full; 10,760 reduced',GOLD)
    node(.1,2.14,2.85,.9,'Fit + tune + calibrate','Reference interval; risk α')
    node(3.57,2.14,2.85,.9,'Develop + calibrate','Report region; risk δ',TEAL)
    node(7.03,2.14,2.85,.9,'Actual paired outcome audit','Chile 1,179; NHANES III 733',GOLD)
    for x in (1.525,4.995,8.455):arrow((x,3.61),(x,3.08))
    node(1.88,.60,3.9,.92,'Observable feasible set','Exact union or interval hull')
    node(6.45,.60,3.43,.92,'Coverage, width, score','Retain misses and abstentions',GOLD)
    arrow((1.525,2.13),(2.75,1.56));arrow((4.995,2.13),(4.60,1.56));arrow((5.82,1.07),(6.41,1.07));arrow((8.455,2.13),(8.455,1.56))
    ax.text(5,.12,'Reduced-panel cohorts test predictor transport only; they do not validate report contracts.',ha='center',fontsize=8,color=GRAY)
    save(f,p)
def geometry(p):
    fig,ax=plt.subplots(1,2,figsize=(8.6,2.9),gridspec_kw={'width_ratios':[1.15,1]})
    a=ax[0]; a.set_title('A  A gap can open and close',loc='left',fontweight='bold')
    for i,(r,seg) in enumerate([(5,[(4,5)]),(12,[(4,5),(7,8)]),(20,[(4,8)])]):
        y=2-i; a.hlines(y,min(x[0] for x in seg),max(x[1] for x in seg),color='#c3ced3',lw=12,zorder=1)
        for lo,hi in seg:a.hlines(y,lo,hi,color=TEAL,lw=8,zorder=2);a.plot([lo,hi],[y,y],'|',ms=9,color=NAVY,zorder=3)
    a.annotate('internal gap = 2',xy=(6,1),xytext=(6,1.48),ha='center',fontsize=8,arrowprops={'arrowstyle':'-','color':GRAY})
    a.set(ylim=(-.6,2.6),xlim=(3.8,8.2),yticks=[2,1,0],yticklabels=['r = 5%','r = 12%','r = 20%'],xlabel='Synthetic response value')
    a.spines[['left']].set_visible(False);a.tick_params(axis='y',length=0)
    a.legend(handles=[Line2D([0],[0],color=TEAL,lw=6,label='Exact union'),Line2D([0],[0],color='#c3ced3',lw=8,label='Hull')],loc='lower center',bbox_to_anchor=(.5,-.43),ncol=2,frameon=False,fontsize=8)
    b=ax[1];b.set_title('B  Gap-length event profile',loc='left',fontweight='bold')
    r1=100*(1-100/110);r2=100*(1-100/120)
    b.step([0,r1,r2,24],[0,2,0,0],where='post',color=NAVY,lw=2.5);b.fill_between([0,r1,r2,24],[0,2,0,0],step='post',alpha=.16,color=TEAL)
    for r,t in [(r1,'9.09%'),(r2,'16.67%')]:b.axvline(r,color=GRAY,ls='--',lw=1);b.text(r,2.2,t,ha='center',fontsize=8)
    b.set(xlabel='Symmetric contract radius (%)',ylabel='Hull minus union length',ylim=(-.05,2.55),xlim=(0,24),yticks=[0,1,2]);b.grid(alpha=.15)
    fig.tight_layout(w_pad=2);save(fig,p)
def simplot(s,p):
    z=s[s.level==.9];fig,axs=plt.subplots(2,3,figsize=(9.1,4.7),sharex=True,sharey=True)
    for i,sd in enumerate((.15,.6)):
      for j,dep in enumerate((1,3,6)):
        ax=axs[i,j];q=z[(z.noise_sd==sd)&(z.depth==dep)].pivot(index='trees',columns='radius',values='disconnected').reindex(index=[1,8,24],columns=[.01,.05,.1,.2])
        im=ax.imshow(100*q,aspect='auto',vmin=0,vmax=100,cmap='YlGnBu')
        for a in range(3):
          for b in range(4):
            v=100*q.iloc[a,b];ax.text(b,a,f'{v:.0f}',ha='center',va='center',fontsize=8,color='white' if v>54 else '#183043')
        ax.set_xticks(range(4),['1','5','10','20']);ax.set_yticks(range(3),['1','8','24']);ax.set_title(f'SD {sd:g}  |  depth {dep}',fontsize=9,fontweight='bold')
        if j==0:ax.set_ylabel('Trees')
        if i==1:ax.set_xlabel('Report radius (%)')
    fig.subplots_adjust(left=.075,right=.88,bottom=.12,top=.91,wspace=.23,hspace=.4);cb=fig.colorbar(im,cax=fig.add_axes([.91,.19,.018,.62]));cb.set_label('Disconnected sets (%)')
    save(fig,p)
labels={'naive_bins':'Naive (bins)','naive_global':'Naive (global)','report_resampled':'Report-resampled','local_normalized':'Local normalized','weighted_unlabeled':'Weighted, unlabeled','sym_selected':'Symmetric selected','asym_selected':'Asymmetric selected','sym_fixed':'Symmetric fixed','asym_fixed':'Asymmetric fixed','uniform_width':'Uniform width'}
styles={'naive_bins':(GRAY,'o'),'naive_global':(GRAY,'x'),'report_resampled':(GOLD,'v'),'local_normalized':(PURPLE,'D'),'weighted_unlabeled':('#aa7a18','^'),'sym_selected':(NAVY,'o'),'asym_selected':(TEAL,'s'),'sym_fixed':(NAVY,'P'),'asym_fixed':(TEAL,'X'),'uniform_width':(RED,'*')}
def frontier(a,p):
    d=a[(a.bootstrap==False)&(a.level==.9)];fig,axs=plt.subplots(2,2,figsize=(9.1,6.4),sharey=True,sharex=True)
    for i,m in enumerate(('affine_fasting','tree_cqr')):
      for j,c in enumerate(('Chile','NHANES III')):
        ax=axs[i,j];q=d[(d.model==m)&(d.cohort==c)].sort_values('width')
        xx=q.width.to_numpy();yy=q.coverage_all.to_numpy()*100;front=np.r_[True,yy[1:]>np.maximum.accumulate(yy[:-1])+1e-10]
        ax.plot(xx[front],yy[front],color='#a8b8c0',lw=1.1,ls=':',zorder=1)
        for x in q.itertuples():
            col,mark=styles[x.method];ax.scatter(x.width,100*x.coverage_all,s=53 if x.method!='uniform_width' else 85,marker=mark,color=col,edgecolor='white' if mark!='x' else None,linewidth=.5,zorder=3)
        ax.axhline(90,color='#6b7983',ls='--',lw=.85);ax.set_title(f'{["A5","T5"][i]} · {c}',loc='left',fontweight='bold')
        ax.grid(alpha=.15);ax.set_ylim(71,100.8);ax.set_xlim(1.2,4.1)
        if j==0:ax.set_ylabel('Empirical coverage (%)')
        if i==1:ax.set_xlabel('Mean issued width (HbA1c pp)')
    h=[Line2D([0],[0],marker=styles[k][1],ls='',color=styles[k][0],label=v,markersize=7) for k,v in labels.items()]
    h.append(Line2D([0],[0],color='#a8b8c0',ls=':',label='Empirical nondominated'))
    fig.legend(handles=h,ncol=3,loc='lower center',bbox_to_anchor=(.5,.005),fontsize=7.5,frameon=False);fig.subplots_adjust(left=.095,right=.98,bottom=.22,top=.95,wspace=.12,hspace=.23);save(fig,p)
def domain_plot(app,p):
    import json
    D=json.loads(app.read_text())['external'];fig,ax=plt.subplots(figsize=(8.6,3.2)); cs=['Bangladesh','India','Japan','Dalian, China']; x=np.arange(4)
    for model,col,marker,dx in [('A4',GRAY,'o',-.17),('Q4',NAVY,'s',0),('B4',TEAL,'D',.17)]:
        vals=[next(q for q in D if q['cohort']==c and q['model']==model)['coverage']*100 for c in cs]
        ax.scatter(x+dx,vals,s=55,color=col,marker=marker,label=model,zorder=3)
    ax.axhline(90,color=RED,ls='--',lw=1,label='Nominal 90%');ax.set_ylabel('Clean outcome coverage (%)');ax.set_xticks(x,['Bangladesh\nn=268','India\nn=167','Japan\nn=147','Dalian, China\nn=10,178']);ax.set_ylim(65,101.5)
    ax.grid(axis='y',alpha=.2);ax.legend(frameon=False,loc='lower center',bbox_to_anchor=(.5,-.32),ncol=4);fig.tight_layout();save(fig,p)
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--results',required=True);ap.add_argument('--latex',required=True);ap.add_argument('--app',required=True);a=ap.parse_args();r=Path(a.results);l=Path(a.latex)
    d=pd.read_csv(r/'r08_comparison_aggregate.csv');s=pd.read_csv(r/'r08_simulation_aggregate.csv');framework(l/'r08_framework.pdf');geometry(l/'r08_geometry.pdf');simplot(s,l/'r08_simulation.pdf');frontier(d,l/'r08_frontier.pdf');domain_plot(Path(a.app),l/'r08_external.pdf')
if __name__=='__main__':main()
