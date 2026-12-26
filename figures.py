"""Original plots from the generated analysis tables. Values in captions are verified separately."""
from pathlib import Path
import argparse
import numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.colors import to_rgb
from PIL import Image
from io import BytesIO
p=argparse.ArgumentParser()
p.add_argument('--results',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
import fitz,json
import matplotlib.patheffects as pe
p.add_argument('--assets',type=Path,required=True)
p.add_argument('--only',nargs='+',choices=list('1234G'),default=list('1234G'))
p.add_argument('--tiff',action='store_true')
a=p.parse_args();out=a.out;out.mkdir(exist_ok=True,parents=True)
def read(t):return pd.read_csv(a.results/(t+'.csv'))
ink='#172836';slate='#50636b';gray='#d3dbdd';L='#c34b17';H='#007681';mark='#774285';light='#e4edef'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':8.4,'text.color':ink,'axes.labelcolor':ink,'axes.edgecolor':ink,
    'axes.labelsize':8.5,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.65,'xtick.labelsize':7.7,'ytick.labelsize':7.7,
    'xtick.color':ink,'ytick.color':ink,'xtick.major.size':3,'ytick.major.size':3,'xtick.major.width':.6,'ytick.major.width':.6,
    'pdf.fonttype':42,'pdf.compression':9,'savefig.facecolor':'white','mathtext.default':'regular'})
g=read('phenotypes').set_index('variant');drugs=['Imatinib','Nilotinib','Bosutinib','Ponatinib','Asciminib']
pub=read('assay_estimates');paired=read('assay_contrasts')

faint='#d7e0e5';pale='#eaf0f3'
berry,blue,gold,sea='#9b376e','#1d5293','#9e5800','#007863'
K,C='#253946','#8a477e'
names=['K285N','K285R','V289L','E292G']
def page(h,w=7.28):
    global f,ins
    f=plt.figure(figsize=(w,h))
    ins=[]
def txt(x,y,s,fs=8.4,c=ink,b=False,ha='left',**kw):
    return f.text(x,y,s,fontsize=fs,color=c,weight='bold' if b else 'regular',ha=ha,va='center',**kw)
def header(x,y,ch,s,sz=9.45):
    txt(x,y+.002,ch,13.3,ink,True)
    txt(x+.036,y,s,sz,ink,True)
def line(x,y,x2,y2,color=faint,lw=.6):
    f.add_artist(Line2D([x,x2],[y,y2],lw=lw,color=color,transform=f.transFigure))
def axis(rect):
    ax=f.add_axes(rect)
    ax.set_axisbelow(True)
    return ax
def noframe(ax):
    for s in ax.spines.values():s.set_visible(False)
    ax.tick_params(length=0)
def blanc(rect):
    ax=axis(rect);ax.set_axis_off();ax.set(xlim=(0,1),ylim=(0,1));return ax
def chem(name,rect):ins.append((name,rect))
def save(k):
    nm='Figure'+k if k!='G' else 'Graphical_Abstract'
    stream=BytesIO()
    f.savefig(stream,format='pdf',metadata={'Creator':'Matplotlib','Title':nm,'CreationDate':None,'ModDate':None})
    plt.close(f)
    doc=fitz.open(stream=stream.getvalue(),filetype='pdf');p=doc[0];w=p.rect.width;h=p.rect.height
    for drug,(x,y,b,t) in ins:
        with fitz.open(a.assets/'ligands'/(drug+'.pdf')) as d:
            p.show_pdf_page(fitz.Rect(w*x,h*(1-y-t),w*(x+b),h*(1-y)),d,0,keep_proportion=True)
    doc.save(out/(nm+'.pdf'),garbage=4,deflate=True,no_new_id=True)
    doc.close()
    with fitz.open(out/(nm+'.pdf')) as d:
        d[0].get_pixmap(dpi=137).save(out/(nm+'.png'))
        if a.tiff:
            pm=d[0].get_pixmap(dpi=600,alpha=False)
            im=Image.frombytes('RGB',(pm.width,pm.height),pm.samples)
            im.save(out/(nm+'.tif'),compression='tiff_lzw',dpi=(600,600))
    print(nm,flush=True)
cl=read('five_class')

def ranks(ax,h,ga=False):
    d=g[g.high==h];c=(L,H)[h]
    x,y=[(d[t].rank(ascending=False)-.5)/len(d) for t in ('Krank','Crank')]
    ax.plot([0,1],[0,1],lw=.85,color='#9bacb4',ls=(0,(4,3)),zorder=0)
    ax.scatter(x,y,s=21 if ga else 23,ec='white',lw=.5,fc=c,alpha=.88,zorder=2)
    ax.set(aspect='equal',xlim=(-.015,1.015),ylim=(-.015,1.015),xticks=[0,.5,1],yticks=[0,.5,1],
           xticklabels=['0','0.5','1'],yticklabels=['0','0.5','1'])
    if ga:return
    ax.set(xlabel='K562 fractional rank',ylabel='KCL22 fractional rank')
    spec={'I293L':(.351,.90),'I293M':(.87,.049)} if not h else {'K285N':(.075,.82),'K285R':(.10,.55),'V289L':(.44,.84),'E292G':(.763,.38)}
    for v,pt in spec.items():
        xx,yy=x.loc[v],y.loc[v]
        col=berry if h else blue
        ax.scatter(xx,yy,s=38,marker='D',fc=col,ec='white',lw=.55,zorder=5)
        ax.annotate(v,(xx,yy),xytext=pt,ha='center',va='center',fontsize=7.6,color=col,weight='bold',zorder=4,
             bbox=dict(fc='white',alpha=.93,ec='none',pad=.6),
             arrowprops=dict(arrowstyle='-',color=col,lw=.68,shrinkA=1.3,shrinkB=3))
def rho(h):
    d=g[g.high==h]
    r=d.Krank.corr(d.Crank,method='spearman')
    return ('ρ = %.3f'%r).replace('-','−')
def heat(ax,h):
    z=read('class_matrix');m=z[z.high==h].n.values.reshape(3,3);cols=['S','I','R']
    for i,j in np.ndindex(m.shape):
        v=m[i,j];fr=(v/z.n.max())**.56
        c=(1-fr)*np.array(to_rgb('#f4f5f4'))+fr*np.array(to_rgb([L,H][h]))
        ax.add_patch(Rectangle((j-.5,i-.5),1,1,facecolor=c,ec='white',lw=1.35))
        ax.text(j,i,str(v),ha='center',va='center',size=11,weight='bold' if v else 'normal',color='white' if fr>.55 else ink if v else '#879497')
    ax.add_patch(Rectangle((1.54,-.46),.92,.92,facecolor='none',ec=berry,lw=1.55))
    ax.set(xlim=(-.5,2.5),ylim=(2.5,-.5),xticks=[0,1,2],yticks=[0,1,2],xticklabels=cols,yticklabels=cols,xlabel='KCL22 call',ylabel='K562 call')
    for sp in ax.spines.values():sp.set_visible(False)
    ax.tick_params(length=0,pad=3)
def fig1():
    page(8.28)
    for h in range(2):
        off=h*.49;c=(L,H)[h]
        header(.02+off,.974,'ab'[h],['Lower','Higher'][h]+f' growth   (n = {(g.high==h).sum()})')
        txt(.455+off,.974,rho(h),10,c,True,'right')
        ranks(axis([.101+off,.635,.35,.308]),h)
        header(.02+off,.544,'cd'[h],['Lower growth','Higher growth'][h]+'   ·   imatinib calls')
        heat(axis([.128+off,.315,.295,.195]),h)
    txt(.5,.244,'S   sensitive                 I   intermediate                 R   resistant',8,slate,False,'center')
    line(.017,.218,.983,.218)
    header(.02,.191,'e','Pairs with reversed imatinib ranks across cell lines')
    rv=read('reversals')
    for j,(s,title) in enumerate([('all','All replicate-stable pairs'),('both_SS','Both variants sensitive in both lines')]):
        off=j*.49
        txt(.022+off,.145,title,8.25,ink,True)
        for h in range(2):
            r=rv.query('scale=="counts" and high==@h and scope==@s').iloc[0]
            y=.098-.055*h;c=[L,H][h]
            txt(.022+off,y,['Lower','Higher'][h],8.1,c,True)
            x=off+.115
            for n,color in [(1,pale),(r.rate,c)]:
                f.add_artist(Rectangle((x,y-.011),.166*n,.022,transform=f.transFigure,fc=color))
            txt(.298+off,y,f'{r.rate:.1%}',9.35,c,True)
            txt(.477+off,y,f'{r.flip}/{r.stable}',7.95,ink,False,'right')
    save('1')

def fig2():
    page(9.22)
    balanced_n=pub.query('analysis=="published" and mode=="balanced"').n.unique().item()
    header(.016,.975,'a','ABL1 inhibitors')
    header(.333,.975,'b','Rank agreement',9)
    header(.557,.975,'c','Opposite calls',9)
    header(.795,.975,'d','Stop gains',9)
    txt(.019,.945,'Parent structures',7.9,slate)
    txt(.335,.945,f"Balanced Δρ   (n = {balanced_n})",7.8,slate)
    txt(.558,.945,f'Lower ({(g.high==0).sum()})',7.45,L,True)
    txt(.671,.945,f'Higher ({(g.high==1).sum()})',7.45,H,True)
    txt(.796,.945,'Resistant in KCL22',7.55,slate)
    top=.922;dy=.111;bot=top-dy*5
    for i in range(6):line(.017,top-i*dy,.982,top-i*dy)
    for j,drug in enumerate(drugs):
        y=top-dy*j
        txt(.021,y-.016,drug,8.8,ink,True)
        chem(drug,[.016,y-dy+.006,.295,dy-.034])
    u=pub.query('analysis=="published" and mode=="balanced"').set_index('drug').loc[drugs]
    ax=axis([.347,bot,.177,dy*5])
    ax.set(xlim=(-.05,1.58),ylim=(4.5,-.5),yticks=[],xticks=[0,.5,1,1.5],xticklabels=['0','0.5','1','1.5'])
    ax.spines['left'].set_visible(False)
    ax.axvline(0,lw=.7,color=slate,ls=(0,(3,2)))
    for i,r in enumerate(u.itertuples()):
        ax.plot([r.ci_low,r.ci_high],[i+.08]*2,color=ink,lw=1.3,ms=5,marker='|',mew=.8)
        ax.scatter(r.gap,i+.08,s=35,color=ink,ec='white',lw=.6,zorder=3)
        ax.text(r.gap,i-.13,f'{r.gap:.3f}',weight='bold',size=8.3,ha='center',va='center')
    ax=axis([.565,bot,.199,dy*5])
    ax.set(xlim=(0,27),xticks=[0,5,10,15,20,25],ylim=(4.5,-.5),yticks=[])
    ax.spines['left'].set_color('#b6c4cc')
    for h,c in enumerate([L,H]):
        z=cl[cl.high==h].set_index('drug').loc[drugs]
        for i,t in enumerate(z.itertuples()):
            count=t.SR+t.RS;y=i-.142+.284*h
            ax.barh(y,count,height=.185,color=c)
            ax.text(count+.9,y,str(count),ha='left',va='center',size=8.5,weight='bold',color=c)
    v=read('regional_controls').query('kind=="Nonsense" and cell=="C"').set_index('drug').loc[drugs]
    ax=axis([.798,bot,.18,dy*5]);noframe(ax)
    ax.set(xlim=(-.6,10.6),ylim=(4.5,-.5),xticks=[],yticks=[])
    for i,r in enumerate(v.itertuples()):
        ax.scatter(range(r.n),[i+.08]*r.n,marker='s',s=43,ec='none',c=[berry]*r.R+[faint]*(r.n-r.R))
        ax.text(5,i-.14,f'{r.R}/{r.n}',va='center',ha='center',size=8.5,color=berry if r.R else slate,weight='bold')
    txt(.434,.329,'Higher minus lower',7.85,ink,False,'center')
    txt(.667,.329,'Substitutions (n)',7.9,ink,False,'center')
    header(.016,.285,'e','Asciminib bound to ABL1')
    header(.494,.285,'f','Direction of asciminib conflicts')
    model('8ssn_overview',[.01,.003,.451,.258])
    txt(.506,.24,'K562 resistant',7.8,ink,True)
    txt(.978,.24,'KCL22 resistant',7.8,ink,True,'right')
    ax=axis([.509,.07,.452,.139])
    ax.set(xlim=(-9,24),ylim=(-.53,1.53),xticks=[-5,0,5,10,15,20],xticklabels=['5','0','5','10','15','20'],yticks=[],xlabel='Conflicting substitutions (n)')
    ax.axvline(0,color=ink,lw=.7);ax.spines['left'].set_visible(False)
    for h,c in enumerate([L,H]):
        z=cl[(cl.drug=='Asciminib') & (cl.high==h)].iloc[0]
        y=1-h
        for j,m in [(-1,z.RS),(1,z.SR)]:
            ax.barh(y,j*m,height=.32,color=c)
            ax.text(j*(m+.57),y,str(int(m)),color=c,weight='bold',ha='left' if j>0 else 'right',va='center',size=9.8)
        ax.text(0,y+.345,('Lower' if h==0 else 'Higher')+' growth',color=c,weight='bold',ha='left',va='center',size=8.2,bbox=dict(fc='white',ec='none',pad=.4))
    save('2')

def fig3():
    page(7.82)
    header(.017,.972,'a','Imatinib in the ABL1 kinase domain')
    txt(.54,.972,'2HYY',8.3,slate,False,'right')
    model('2hyy_detail',[.016,.55,.531,.3955])
    ss=sorted(set(z[:4] for z in g.index),key=lambda v:int(v[1:]))
    ax=blanc([.016,.422,.531,.11])
    ax.set(xlim=(274.5,303.5),ylim=(0,1))
    ax.plot([278.55,292.45],[.755]*2,color=sea,lw=2.6,solid_capstyle='butt')
    ax.text(285.5,.92,'αC helix',color=sea,ha='center',va='center',weight='bold',size=8)
    for s in ss:
        i=int(s[1:]);special=i in [285,289,292,293]
        co=blue if i==293 else berry if special else ink
        ax.add_patch(Rectangle((i-.49,.41),.98,.24,facecolor=co if special else '#e1efec' if 279<=i<=292 else pale,ec='white',lw=.65))
        ax.text(i,.53,s[0],ha='center',va='center',color='white' if special else ink,weight='bold' if special else 'normal',size=7.25)
        if special or i in [275,303]:
            t={292:291,293:294.4}.get(i,i)
            if i==275:t+=.7
            if i==303:t-=.7
            ax.plot([i,t],[.40,.254],color=co,lw=.65)
            ax.text(t,.16,str(i),ha='center',va='center',color=co,weight='bold' if special else 'normal',size=7.35)
    header(.57,.972,'b','Both lines sensitive')
    header(.57,.75,'c','K562 sensitive, KCL22 resistant',8.75)
    for j,vs in enumerate([['I293L','I293M'],names]):
        ax=axis([.674,.822 if j==0 else .496,.292,.112 if j==0 else .22])
        for i,n in enumerate(vs):
            for k,(key,c) in enumerate([('KIU',K),('CIU',C)]):
                x=g.loc[n,[key+'1',key+'2']].to_numpy(dtype=float); y=i+(.162 if k else -.162)
                ax.plot(x,[y,y],lw=1.35,color=c)
                ax.scatter(x,[y,y],s=24,ec=c,fc=[c,'white'],lw=1,zorder=3)
        ax.axvline(0,color=slate,lw=.72,ls=(0,(3,2)));ax.set_yticks(range(len(vs)),vs);ax.tick_params(axis='y',length=0,pad=5)
        for lab in ax.get_yticklabels():lab.set_color(berry if j else blue);lab.set_weight('bold')
        ax.spines['left'].set_visible(False);ax.set_ylim(len(vs)-.51,-.49)
        if j:ax.set_xlabel('Imatinib / vehicle (log₂)')
        ax.set_xlim(*([-.74,.05] if not j else [-.256,.45]))
        ax.set_xticks([-.6,-.4,-.2,0] if not j else [-.2,0,.2,.4])
    for x,c,s in [(.026,K,'K562'),(.159,C,'KCL22')]:
        line(x,.388,x+.04,.388,c,1.55);txt(x+.052,.388,s,8.2,c,True)
    txt(.336,.388,'Filled, replicate 1       Open, replicate 2',8.2,slate)
    line(.016,.356,.984,.356)
    header(.017,.324,'d','Growth under imatinib in Ba/F3')
    header(.535,.324,'e','KCL22-only enrichment')
    ax=axis([.109,.081,.381,.204]);gg=read('case_growth')
    for n,c,m,dy in [('K285N',H,'o',4.1),('K285R',ink,'s',-4.1),('V289L',berry,'^',0),('E292G',L,'D',1)]:
        w=gg[gg.variant==n].sort_values('dose')
        ax.vlines(w.dose,1000*w.repmin,1000*w.repmax,color=c,lw=.88,alpha=.88)
        ax.plot(w.dose,w.raw*1000,marker=m,ms=4.35,color=c,lw=1.25,mec='white',mew=.42)
        y=1000*w.raw.iloc[-1]
        ax.plot([1220,1290],[y,y+dy],color=c,lw=.67)
        ax.text(1318,y+dy,n,ha='left',va='center',color=c,size=7.55,weight='bold')
    ax.axhline(0,lw=.55,color=slate,ls=(0,(3,2)))
    ax.set(xlim=(-40,1710),ylim=(-28,70),xticks=[0,300,600,1200],xlabel='Imatinib (nM)',ylabel='Net growth (10⁻³ per hour)')
    ax=axis([.631,.104,.35,.181]);th=read('thresholds').query('group=="SR" and mode=="pool"')
    for j,(_,row) in enumerate(th.iterrows()):
        for i,n in enumerate(names):
            yes=n in str(row.C_only_SR)
            ax.add_patch(Rectangle((j-.48,i-.48),.96,.96,facecolor=berry if yes else pale))
            if yes:ax.text(j,i,'+',ha='center',va='center',color='white',weight='bold',size=11)
    ax.set(ylim=(3.5,-.5),xlim=(-.5,6.5),yticks=range(4),yticklabels=names,xticks=range(7),xticklabels=['0','0.1','0.2','0.3','90','95','97.5'])
    noframe(ax);ax.tick_params(labelsize=7.6,pad=4)
    line(.632,.069,.826,.069,slate);line(.834,.069,.979,.069,slate)
    txt(.73,.044,'Log₂ cutoff',7.6,ink,False,'center')
    txt(.906,.044,'Syn. percentile',7.6,ink,False,'center')
    ax.axvline(3.5,lw=2.65,color='white')
    save('3')

def forest(ax,df,labels,lim,colors,xlabel,ticks,digits=2,zero=True):
    if zero:ax.axvline(0,color=slate,lw=.75,ls=(0,(3,2)))
    for j,(_,s) in enumerate(df.iterrows()):
        x=s.gap;c=colors[j]
        ax.plot([s.ci_low,s.ci_high],[j,j],lw=1.35,color=c)
        ax.plot([s.ci_low,s.ci_high],[j,j],ls='none',marker='|',ms=5,mew=.85,color=c)
        ax.scatter(x,j,s=34,fc=c,ec='white',lw=.55,zorder=3)
        ax.text(1.055,j,f'{x:.{digits}f}',transform=ax.get_yaxis_transform(),ha='left',va='center',size=8.25,color=c,weight='bold')
    ax.set_yticks(range(len(labels)),labels);ax.set_ylim(len(labels)-.49,-.51);ax.set_xlim(*lim)
    ax.set_xticks(ticks)
    ax.spines['left'].set_visible(False);ax.tick_params(axis='y',length=0,pad=6)
    ax.set_xlabel(xlabel)
    ax.grid(axis='x',color=pale,lw=.6)
def fig4():
    page(6.05)
    header(.018,.961,'a','Rank distance across cell lines')
    header(.515,.961,'b','Error at held-out positions')
    ax=axis([.105,.582,.344,.315]);b=read('model_predictions').query('panel=="all_167"')
    q=read('model_overlap').query('panel=="all_167"')
    r=read('initial_abundance').set_index('variant').loc[b.variant].log10_initial.values
    for i,c,m in [(0,L,'o'),(1,H,'^')]:
        mask=b.high.values==i
        ax.scatter(r[mask],b.observed_pp.values[mask],marker=m,s=20,ec='white',lw=.4,color=c,alpha=.82,label=['Lower growth','Higher growth'][i])
    x=np.log10(q.upper_min_count.iloc[0])
    ax.axvline(x,lw=.75,color=slate,ls=(0,(3,2)),zorder=-1)
    ax.text(x+.06,77,f'{q.upper_min_count.iloc[0]:,.0f} reads',va='top',color=slate,size=7.4)
    ax.set(xticks=[2,3,4,5],ylim=(-2,82),ylabel='Absolute rank distance (pp)',xlabel='K562 day-0 count (log₁₀)')
    ax.legend(loc='upper right',borderaxespad=.12,frameon=False,fontsize=7.4,handletextpad=.2,handlelength=.85,bbox_to_anchor=(1,.8))
    ax=axis([.644,.582,.26,.315])
    ma=read('model_mae').query('panel=="all_167"').iloc[:4].rename(columns=dict(mae_pp='gap',ci_low_pp='ci_low',ci_high_pp='ci_high'))
    forest(ax,ma,['Intercept','Count','Growth','Both'],(4,18),[ink,ink,ink,H],'Mean absolute error (pp)',[5,10,15],2,False)
    line(.02,.471,.98,.471)
    header(.018,.423,'c','Cell lines versus editing systems')
    header(.515,.423,'d','Comparison with external assays')
    ax=axis([.134,.11,.267,.25]);q=paired.query('analysis=="editing" and mode=="balanced" and pair=="KC" and minus_pair=="KM"')
    forest(ax,q,drugs,(-.88,1.43),[ink]*5,'Paired difference in Δρ',[-.5,0,.5,1],3)
    ax=axis([.661,.11,.24,.25]);q=pub.query('analysis=="lentiviral" and mode=="balanced" and pair!="KC"')
    z=read('asciminib_overlap').query('mode=="balanced" and pair!="KC"').rename(columns=dict(lo='ci_low',hi='ci_high'))
    forest(ax,pd.concat([q,z]),['IM   K562','IM   KCL22','ASC   K562','ASC   KCL22'],(-1.33,1.67),[ink,ink,berry,berry],'Balanced Δρ',[-1,0,1],3)
    save('4')

def figG():
    page(3.82,9.66)
    txt(.024,.925,f'Imatinib response in {len(g)} ABL1 variants',15,ink,True)
    txt(.978,.925,'K562 versus KCL22',12,slate,True,'right')
    line(.022,.855,.978,.855)
    model('2hyy_overview',[.016,.192,.315,.646])
    txt(.029,.255,'2HYY',8.7,slate)
    chem('Imatinib',[.04,.02,.27,.161])
    for h in range(2):
        x=.505+.315*h;c=(L,H)[h]
        txt(x,.77,('Lower' if not h else 'Higher')+' Ba/F3 growth',11.7,c,True,'center')
        ranks(axis([x-.091,.272,.182,.46]),h,True)
        txt(x,.147,rho(h),12.5,c,True,'center')
        r=cl[(cl.high==h)&(cl.drug=='Imatinib')].iloc[0]
        txt(x,.053,f'{r.SR+r.RS}/{r.n} opposite calls',10.6,ink,True,'center')
    txt(.358,.501,'KCL22 rank',9.3,ink,False,'center',rotation=90)
    txt(.663,.223,'K562 rank',9.3,slate,False,'center')
    save('G')

def model(name,rect):
    root=a.assets/'structure'
    meta=json.loads((root/(name+'.json')).read_text('utf8'))
    im=plt.imread(root/(name+'.png'))
    ax=blanc(rect);h,w=im.shape[:2]
    ax.imshow(im,extent=(0,1,1,0),origin='upper',aspect=h/w,interpolation='none')
    ax.set(xlim=(0,1),ylim=(1,0))
    def call(s,xy,dest,c,fs=8.8,ha='center'):
        t=ax.annotate(s,xy,xytext=dest,ha=ha,va='center',color=c,size=fs,weight='bold',
            annotation_clip=False,clip_on=False,zorder=6,arrowprops=dict(arrowstyle='-',lw=.75,color=c,shrinkA=1.2,shrinkB=2.5))
        t.set_path_effects([pe.withStroke(linewidth=2.9,foreground='white')])
        t.arrow_patch.set_path_effects([pe.withStroke(linewidth=1.9,foreground='white')])
    def label(k,pos,col,word=None,size=8.8,ha='center'):
        call(word or k,meta['labels'][k],pos,col,size,ha)
    if name=='2hyy_detail':
        label('K285',(.75,.074),berry,size=10)
        label('V289',(.765,.28),berry,size=10)
        label('E292',(.923,.63),berry,size=10)
        label('I293',(.60,.788),blue,size=10)
        label('STI',(.188,.357),gold,'Imatinib',10)
        call('αC helix',(.466,.117),(.219,.127),sea,9)
    elif name=='8ssn_overview':
        label('AY7',(.078,.769),gold,'Asciminib',8.4)
        label('SKI',(.061,.375),slate,'SKI',8.4)
        call('275–303',(.584,.102),(.20,.069),sea,8.3)
        label('I293',(.971,.413),blue,size=8.4)
        ax.text(.99,.942,'8SSN',color=slate,fontsize=7.75,ha='right',va='center')
    else:
        label('STI',(.04,.64),gold,'Imatinib',10)
        call('275–303',(.421,.081),(.119,.099),sea,9.8)
        label('I293',(.96,.359),blue,size=9.7)
        label('K285',(.835,.041),berry,size=9.7)
        label('E292',(.96,.224),berry,size=9.7)
        label('V289',(.34,.247),berry,size=9.7)

for k in a.only:globals()['fig'+k]()