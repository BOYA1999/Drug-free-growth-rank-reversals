"""Recreate nine ABL1 figures and their source tables from numerical results."""
from base import *
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.ticker import FixedLocator, NullLocator, FuncFormatter
from matplotlib import font_manager
import fitz,sys,io
from PIL import Image
from pathlib import Path
F=P/'figures'; T=P/'tiff'; S=P/'source_data'
for d in [F,T,S]:d.mkdir(exist_ok=True)
W=174
BLACK='#19191b';GREY='#585963';FAINT='#b8bcc0'
LO='#bf522b';HI='#24659d';LOWBG='#f5d4bf';HIGHBG='#c5dcef'
PUR='#7c488e';MOSS='#168071';DARK='#343740';LIGHT='#e5e7e8'
COLS=[LO,HI]
CM=LinearSegmentedColormap.from_list('enrichment',['#244e95','#679cc6','#c1d8e9','#f8f8f6','#f4d1b8','#dc8051','#a62a23'])
FONT='Arial' if 'Arial' in {x.name for x in font_manager.fontManager.ttflist} else 'DejaVu Sans'
mpl.rcParams.update({'font.family':FONT,'font.size':7.4,'axes.labelsize':7.5,'axes.titlesize':8.2,'axes.linewidth':.65,
 'axes.spines.top':False,'axes.spines.right':False,'axes.labelpad':2.8,'text.color':BLACK,'axes.labelcolor':BLACK,
 'axes.edgecolor':BLACK,'xtick.color':BLACK,'ytick.color':BLACK,'xtick.major.pad':2.3,'ytick.major.pad':2.3,
 'xtick.labelsize':7,'ytick.labelsize':7,'xtick.major.size':2.5,'ytick.major.size':2.5,
 'xtick.major.width':.65,'ytick.major.width':.65,'pdf.fonttype':42,'pdf.compression':9,'svg.fonttype':'none',
 'mathtext.fontset':'custom','mathtext.rm':FONT,'mathtext.it':FONT+':italic','mathtext.bf':FONT+':bold',
 'axes.unicode_minus':True,'lines.solid_capstyle':'round','legend.frameon':False,'legend.borderpad':.1,'legend.handletextpad':.5,
 'legend.fontsize':7,'legend.handlelength':1.3,'legend.columnspacing':1.2,'image.composite_image':False})
def fmt(x,d=3):return f'{x:.{d}f}'.replace('-','−')
def one(tbl,**kw):
    g=get(tbl)
    for k,v in kw.items():g=g[g[k]==v]
    assert len(g)==1,(tbl,kw,len(g))
    return g.iloc[0]
def source(df,name):df.to_csv(S/(name+'.csv'),index=False,float_format='%.12g',lineterminator='\n')
def symbol(col,shape='o',ms=4,fill=True):
    return Line2D([],[],color=col,marker=shape,ls='none',ms=ms,mfc=col if fill else 'white',mew=.75)
def guide(a,h=0,c='#a6a8ad',v=False,ls=(0,(2.3,2.3)),lw=.58):
    (a.axvline if v else a.axhline)(h,ls=ls,lw=lw,c=c,zorder=0)
def noframe(a):
    for i in a.spines.values():i.set_visible(False)
    a.tick_params(length=0)
def xy(a,x,y,s,**kw):
    style=dict(ha='center',va='center',size=7,clip_on=False)
    style.update(kw);return a.text(x,y,s,**style)
class Plate:
    def __init__(self,h):
        self.h=h
        self.f=plt.figure(figsize=(W/25.4,h/25.4),dpi=144,facecolor='white')
    def ax(self,x,y,w,h):
        return self.f.add_axes([x/W,1-(y+h)/self.h,w/W,h/self.h])
    def text(self,x,y,s,size=7.5,ha='left',c=BLACK,b=False,**kw):
        return self.f.text(x/W,1-y/self.h,s,va='center',ha=ha,fontsize=size,weight='bold' if b else 'normal',color=c,**kw)
    def panel(self,x,y,k,s='',offset=6):
        self.text(x,y,k,10.4,b=True)
        if s:self.text(x+offset,y+.23,s,8.2,b=True)
    def legend(self,x,y,items,fs=7):
        self.f.legend(handles=[v[1] for v in items],labels=[v[0]for v in items],bbox_to_anchor=(x/W,1-y/self.h),
           loc='center left',ncol=len(items),fontsize=fs,borderaxespad=0)
    def export(self,name,structure=False):
        self.f.canvas.draw();ren=self.f.canvas.get_renderer()
        u,v=self.f.get_size_inches()*self.f.dpi
        for item in self.f.findobj(mpl.text.Text):
            if not item.get_visible() or not item.get_text():continue
            b=item.get_window_extent(ren)
            if b.width and b.height and min(b.x0,b.y0,u-b.x1,v-b.y1)<-0.6:
                print('Out of bounds',name,item.get_text(),np.round([b.x0,b.y0,u-b.x1,v-b.y1],1))
        out=io.BytesIO()
        self.f.savefig(out,format='pdf',metadata={'CreationDate':None,'Title':name});plt.close(self.f)
        doc=fitz.open(stream=out.getvalue(),filetype='pdf')
        if structure:
            f=P/'structure'/'Leu248_views.pdf'
            if not f.exists():raise FileNotFoundError(f)
            with fitz.open(f)as views:
                b=views[0].rect
                assert abs(b.width/b.height-174/62)<.08
                doc[0].show_pdf_page(fitz.Rect(0,0,doc[0].rect.width,62*72/25.4),views,0)
        doc.save(F/(name+'.pdf'),deflate=True,garbage=4,no_new_id=True)
        pix=doc[0].get_pixmap(dpi=204,alpha=False)
        pix.save(F/(name+'.png'))
        if '--proof' not in sys.argv:
            pix=doc[0].get_pixmap(dpi=600,alpha=False)
            im=Image.frombytes('RGB',(pix.width,pix.height),pix.samples)
            im.save(T/(name+'.tif'),compression='tiff_lzw',dpi=(600,600))
        doc.close()
        print(name,self.h,'mm',flush=True)

def mapdata():
    g=get('paired_raw').sort_values(['pos','raw0','variant']).copy()
    g['alt']=g.variant.str[-1];g['native']=g.variant.str[0]
    g['row']=g.groupby('pos').cumcount()+1
    g['shared']=g.groupby('pos').high.transform('nunique').eq(2)
    g['rank_gap']=(g.groupby('high').KIU.rank()-g.groupby('high').CIU.rank()).abs()
    g['callout']=g.groupby('high').rank_gap.rank(method='first',ascending=False).le(2)
    assert len(g)==167 and g.shared.sum()==99 and g.row.max()==7
    return g

def seq(a,g,k=None,cn=1.9,bottom=True):
    for v in g.itertuples():
        val=getattr(v,k) if k else None
        bg=(HIGHBG if v.high else LOWBG) if k is None else CM(.5+val/(2*cn))
        a.add_patch(Rectangle((v.pos-.5,v.row-.5),1,1,facecolor=bg,ec='white',lw=.56))
        xy(a,v.pos,v.row,v.alt,size=6.5,color='white' if k and abs(val)>.64*cn else BLACK)
    for v in g.drop_duplicates('pos').itertuples():
        xy(a,v.pos,0,v.native,size=7,weight='bold')
        if bottom and v.shared: a.plot(v.pos,7.99,'k^',ms=3.2,clip_on=False)
    for q in [275,280,285,290,295,300,303]:
        xy(a,q,-1.1,str(q),size=6.6,color=GREY)
    a.set(xlim=(274.5,303.5),ylim=(8.42 if bottom else 7.6,-1.6));a.axis('off')
    xy(a,274.17,0,'WT',ha='right',size=7,weight='bold')
    xy(a,273.79,4,'Mutant',rotation=90,size=7)
def f1():
    g=mapdata()
    p=Plate(143)
    p.panel(.7,3.3,'a','Ba/F3 basal growth at ABL1 residues 275–303')
    p.legend(84,3.45,[('Lower',symbol(LOWBG,'s',5.4)),('Higher',symbol(HIGHBG,'s',5.4)),('Both strata at position',symbol(BLACK,'^',3.1))])
    seq(p.ax(12,7.1,160.4,39),g)
    for j,(flag,t) in enumerate(g.groupby('high')):
        c=COLS[j];x=14+72*j
        p.panel(x-13 if j==0 else x-8,51.3,'bc'[j],('Lower' if j==0 else 'Higher')+' growth  (n = '+str(len(t))+')')
        a=p.ax(x,56.8,59,49)
        guide(a);guide(a,v=True)
        a.scatter(t.KIU,t.CIU,fc=c,ec='white',s=14,linewidth=.34,alpha=.89,zorder=2)
        a.set(xlim=(-2,2),ylim=(-2.02,1.35),xticks=range(-2,3),yticks=range(-2,2),xlabel='K562  log$_2$(imatinib / vehicle)')
        if not j:a.set_ylabel('KCL22  log$_2$(imatinib / vehicle)')
        xy(a,-1.82,1.045,'ρ = '+fmt(rho(t.KIU,t.CIU)),ha='left',color=BLACK,size=8.1)
        offsets={'L301I':(-1.44,.60),'E286K':(1.03,-.94),'A288T':(1.08,-.48),'K285N':(-.96,.67)}
        for v in t[t.callout].itertuples():
            a.scatter(v.KIU,v.CIU,s=14,ec=BLACK,fc=c,lw=.55,zorder=4)
            a.annotate(v.variant,xy=(v.KIU,v.CIU),xytext=offsets[v.variant],ha='center',va='center',size=6.7,
              arrowprops=dict(arrowstyle='-',lw=.56,color=GREY,shrinkB=2.2,shrinkA=1))
    # Observed fractions use both-stable pairs, never all possible pairs.
    a=p.ax(150.8,56.8,21.5,49)
    p.panel(148.3,51.25,'d','Reversals')
    q=get('raw_pairs').query("endpoint=='IU' and scope=='all'").sort_values('high')
    vals=(100*q.reverse/q.both).values
    a.bar([0,1],vals,color=COLS,width=.62)
    for j,z in enumerate(vals):xy(a,j,z+3.7,fmt(z,1)+'%',size=7)
    a.set(xlim=(-.6,1.6),ylim=(0,70),yticks=[0,20,40,60],xticks=[0,1],xticklabels=['Low','High'])
    a.yaxis.tick_right();a.spines['right'].set_visible(False);a.spines['left'].set_visible(False)
    a.set_yticks([])
    p.panel(.7,122,'e','Correlation difference')
    q=get('cluster_estimates').query("comparison=='IM_counts'").set_index('mode').loc[['pooled','overlap','balanced']]
    a=p.ax(78,119.5,79.0,14.5);guide(a,v=True)
    for j,(nm,row) in enumerate(q.iterrows()):
        yy=2-j;c=BLACK if j==2 else '#60656b'
        xy(a,-.055,yy,['All 29 positions','Shared positions','Shared, equal weights'][j],ha='right',size=7.1)
        a.plot([row.ci_low,row.ci_high],[yy]*2,color=c,lw=1.15)
        a.plot(row.gap,yy,'o',mec=c,mfc=c if j==2 else 'white',mew=.86,ms=4.0)
        xy(a,1.56,yy,fmt(row.gap),ha='left',size=7.2)
    a.set(ylim=(-.55,2.55),xlim=(-.01,1.45),xticks=[0,.5,1,1.5],yticks=[])
    a.spines['left'].set_visible(False)
    p.text(6.8,128,'Higher − lower growth',7.1);p.text(6.8,133,'95% cluster intervals',7.1,c=GREY)
    source(g[['variant','pos','native','alt','row','raw0','high','shared','KIU','CIU','rank_gap','callout','KAU','CAU','KPU','CPU']],'Fig1_substitutions')
    p.export('Fig1_imatinib')

def hist(a,name,limits,top=3.6,annotate=True):
    r=one('exact_overlap',comparison=name)
    z=pd.read_csv(S/'conditional_bins.csv');z=z[z.comparison==name]
    b=z[z['count']>0]
    assert b['count'].sum()==r.assignments and limits[0]<=b.left.min() and limits[1]+1e-6>=b.right.max()
    a.bar(z.left,100*z.frequency,width=.01001,align='edge',color='#bcc4d0',ec='none',zorder=1)
    guide(a,r.null_median,GREY,True,lw=.9)
    a.axvline(r.observed,c=PUR,lw=1.25,zorder=2)
    a.set(xlim=limits,ylim=(0,top))
    if annotate:
        xy(a,r.observed+.025,top*.97,'Observed\n'+fmt(r.observed),size=7.1,ha='left',va='top',color=PUR)
        xy(a,limits[0]+.02,top*.94,'P = '+fmt(r.two_sided),ha='left',size=7.4)
        xy(a,limits[0]+.02,top*.81,'Median '+fmt(r.null_median),ha='left',size=6.9,color=GREY)

def f2():
    t=get('three_way')
    h=t.groupby(['pos','high']).size().unstack(fill_value=0);h.columns=['lower','higher']
    h['shared']=h.min(axis=1).gt(0)
    assert h.shared.sum()==7
    p=Plate(118)
    p.panel(.7,3,'a','Substitutions at each position')
    p.legend(59,3.2,[('Lower',symbol(LO,'s',4.4)),('Higher',symbol(HI,'s',4.4))])
    a=p.ax(12.5,10.4,83,40.5)
    for idx,r in enumerate(h.itertuples()):
        if r.shared:a.axvspan(idx-.45,idx+.45,color='#f0edf3',ec='none',zorder=-1)
    for k,co,s in [('lower',LO,-1),('higher',HI,1)]:
        a.bar(np.arange(len(h)),s*h[k],color=co,width=.59)
    a.axhline(0,c=BLACK,lw=.7)
    a.set(ylim=(-7.55,7.55),yticks=np.arange(-6,7,2),yticklabels=[str(abs(q))for q in range(-6,7,2)],xlim=(-.6,15.6),
           xticks=range(16),xticklabels=h.index,ylabel='Substitutions')
    a.spines['bottom'].set_visible(False);a.tick_params(axis='x',labelsize=6.65,length=0)
    for tick,g in zip(a.get_xticklabels(),h.shared):
        if g:tick.set_weight('bold');tick.set_color(PUR)
    a.set_xlabel('ABL1 position')
    p.panel(101.8,3,'b','Omit one shared position')
    a=p.ax(114,10.4,57.9,40.5);q=get('cluster_omissions').query("comparison=='across_teams_lines' and mode=='balanced'").sort_values('omit')
    base=one('cluster_estimates',comparison='across_teams_lines',mode='balanced').gap
    guide(a,0,BLACK,True,'-',.56);guide(a,base,PUR,True,lw=.9)
    for j,v in enumerate(q.itertuples()):
        c=PUR if v.omit in [277,290]else GREY
        a.plot([v.gap,base],[j,j],c=c,lw=1.15);a.plot(v.gap,j,'o',ms=4,color=c)
        if v.omit in [277,290]:
            xy(a,v.gap+.042*(1 if v.omit==277 else -1),j-.4,fmt(v.gap),ha='left'if v.omit==277 else'right',size=7.1,color=c,weight='bold')
    a.set(xlim=(-.35,.63),ylim=(6.65,-.95),yticks=range(7),yticklabels=q.omit,xticks=[-.3,0,.3,.6],xlabel='Balanced Δρ after omission')
    a.spines['left'].set_visible(False);a.tick_params(axis='y',length=0)
    p.panel(.7,66.3,'c','Asciminib in two studies')
    a=p.ax(14,73,63.5,33.8)
    for j,(h1,g) in enumerate(t.groupby('high')):
        a.scatter(g.CAU,g.norm,s=13,marker=['^','o'][j],c=COLS[j],ec='white',lw=.34,alpha=.87)
        xy(a,-.99,100-15*j,('Lower'if j==0 else'Higher')+'   ρ = '+fmt(rho(g.CAU,g.norm)),ha='left',size=7,color=COLS[j])
    a.set(xlim=(-1.1,2.92),ylim=(-5,110),xlabel='KCL22  log$_2$(asciminib / vehicle)',ylabel='K562 growth (%)',xticks=[-1,0,1,2],yticks=[0,25,50,75,100])
    p.panel(87.8,66.3,'d','Within-position reassignment')
    a=p.ax(101.5,73,70,33.8)
    hist(a,'across_teams_lines',(.4,1.26),3.8)
    a.set(xlabel='Unweighted Δρ for 92 substitutions',ylabel='Assignments (%)',xticks=[.4,.6,.8,1,1.2],yticks=[0,1,2,3])
    source(h.reset_index().merge(q[['omit','gap']].rename(columns={'omit':'pos','gap':'delta_rho_if_omitted'}),on='pos',how='left'),'Fig2_positions')
    p.export('Fig2_overlap')


def matrix(a,arr,lim=1,dec=2,fs=6.7):
    data=np.asarray(arr);noframe(a)
    for (i,j),v in np.ndenumerate(data):
        if not np.isfinite(v):continue
        a.add_patch(Rectangle((j-.5,i-.5),1,1,facecolor=CM(.5+v/(2*lim)),ec='white',lw=.76))
        xy(a,j,i,fmt(v,dec),size=fs,color='white' if abs(v)>.69*lim else BLACK)
    a.set(xlim=(-.5,len(data[0])-.5),ylim=(len(data)-.5,-.5))
def f3():
    cov=pd.DataFrame({'position':np.arange(242,506)})
    for name,t in [('reference',read('imatinib_match')),('two_lines',get('paired_raw')),('two_teams',get('external_matched')),('intersection',get('three_way'))]:
        cov[name]=cov.position.map(t.groupby('pos').size()).fillna(0).astype(int)
        assert cov[name].sum()==len(t)
    source(cov,'Fig3_coverage')
    p=Plate(136)
    p.panel(.7,3.1,'a','Coverage of the ABL1 kinase region')
    p.legend(76,3.35,[('Growth reference',symbol('#c3c8ce','s',5)),('Two K562 studies',symbol(MOSS,'s',5))])
    a=p.ax(12.5,9,158.7,21)
    for k,co in [('reference','#c9cdd1'),('two_teams',MOSS)]:a.bar(cov.position,cov[k],width=.99,color=co,lw=0)
    a.axvspan(274.5,303.5,color=PUR,alpha=.092,lw=0)
    a.plot([274.5,274.5,303.5,303.5],[7.35,7.80,7.80,7.35],color=PUR,lw=.85)
    xy(a,289,8.85,'275–303',size=7.25,weight='bold',color=PUR)
    for q,lab in [(248.6,'242–249'),(349.5,'346–353'),(465.5,'458–473'),(500,'497–505')]:
        xy(a,q,8.26,lab,size=6.75,color='#096b60')
    a.set(xlim=(239,509),ylim=(0,9.55),yticks=[0,2,4,6],ylabel='Substitutions',xticks=[242,275,303,350,400,450,475,505],xlabel='ABL1 residue')
    t=get('trend');t=t[t['mode']=='recompute']
    sets=[('human_lines',['KIU','KIA'],['Imatinib / vehicle','Imatinib / asciminib'],'Two cell lines, 167 substitutions'),
          ('human_studies',['A','I'],['Asciminib / day 0','Imatinib / day 0'],'Two K562 studies, 325 substitutions')]
    for i,(key,features,names,heading)in enumerate(sets):
        off=i*87.4
        p.panel(.7+off,46,'bc'[i],heading)
        a=p.ax(13.4+off,57.4,68,29.6)
        guide(a);handles=[]
        for j,col in enumerate(features):
            d=t[(t.cohort==key)&(t.x==col)].iloc[0]
            u,lo,hi=[np.array([d['q'+str(q)+tag]for q in range(1,5)])for tag in ['','_l','_h']]
            clr=[MOSS,DARK][j]
            handle=a.errorbar(np.arange(1,5)+(j-.5)*.128,u,yerr=np.vstack([u-lo,hi-u]),color=clr,ecolor=clr,marker=['o','s'][j],
              lw=1.02,ms=4.1,mfc=[MOSS,'white'][j],mew=.75,capsize=2.4,elinewidth=.75,ls=['-','--'][j])
            handles.append((names[j],handle.lines[0]))
        p.legend(11.5+off,51.6,handles,6.85)
        a.set(xticks=[1,2,3,4],xticklabels=['Q1','Q2','Q3','Q4'],yticks=[-.5,0,.5,1],xlim=(.61,4.39),ylim=(-.61,1.04),xlabel='Basal growth quartile',ylabel='Spearman ρ')
    p.panel(.7,103,'d','K562 asciminib growth versus enrichment from day 0')
    labels=['All 325','Without Leu248','Within 275–303','Outside 275–303']
    rows=['human_studies','studies_no_248','studies_overlap','studies_outside']
    u=t[t.x=='A'].set_index('cohort').loc[rows]
    a=p.ax(30,110.8,60,22.5);matrix(a,u[['q1','q2','q3','q4']])
    a.set(yticks=range(4),yticklabels=labels,xticks=range(4),xticklabels=['Q1','Q2','Q3','Q4']);a.xaxis.tick_top()
    a=p.ax(100,110.8,59,22.5);guide(a,v=True)
    a.spines['left'].set_visible(False);a.spines['bottom'].set_visible(False);a.spines['top'].set_visible(True);a.xaxis.tick_top()
    a.set(xticks=[0,.5,1],yticks=[],ylim=(3.5,-.5),xlim=(-.17,1.045))
    for j,(_,r) in enumerate(u.iterrows()):
        a.plot([r.q4_minus_q1_l,r.q4_minus_q1_h],[j,j],color=DARK,lw=.87)
        a.plot(r.q4_minus_q1,j,'o',color=DARK,ms=3.7)
        xy(a,1.125,j,fmt(r.q4_minus_q1),ha='left')
    p.text(129,101.4,'Q4 − Q1, 95% interval',7.4,'center',b=True)
    source(t[t.cohort.isin(['human_lines',*rows])],'Fig3_quartiles')
    p.export('Fig3_growth')


def f4():
    g=get('paired_raw');p=Plate(127.5)
    p.panel(.7,3.1,'a','Imatinib enrichment')
    p.legend(41,3.3,[('Lower',symbol(LO)),('Higher',symbol(HI))])
    a=p.ax(13.3,11.3,62.5,41.4);guide(a)
    rng=np.random.default_rng(735)
    for j,key in enumerate(['KIU','CIU']):
        for k,(_,gr)in enumerate(g.groupby('high')):
            x=j*2.5+k;v=gr[key].values;color=COLS[k]
            a.scatter(x+rng.uniform(-.26,.26,len(v)),v,s=5.8,fc=color,ec='none',alpha=.50)
            a.boxplot(v,positions=[x],widths=.45,whis=1.5,showfliers=False,patch_artist=True,
              medianprops=dict(lw=1.1,color=BLACK),boxprops=dict(lw=.68,ec=BLACK,fc='#ffffff80'),
              whiskerprops=dict(color=BLACK,lw=.68),capprops=dict(color=BLACK,lw=.68))
    a.set(xlim=(-.66,4.16),xticks=[.5,3],xticklabels=['K562','KCL22'],ylim=(-2.04,2.06),yticks=range(-2,3),ylabel='log$_2$(imatinib / vehicle)')
    p.panel(84,3.1,'b','Agreement among drugs and cell lines')
    names=['K562  I','K562  A','K562  P','KCL22  I','KCL22  A','KCL22  P']
    keys=['KIU','KAU','KPU','CIU','CAU','CPU']
    low,high=[d[keys].corr(method='spearman').values for _,d in g.groupby('high')]
    u=np.where(np.triu(np.ones_like(low),1)>0,high,low);np.fill_diagonal(u,np.nan)
    a=p.ax(101,11.3,67.2,41.5);matrix(a,u,fs=6.9)
    a.set(xticks=range(6),xticklabels=['I','A','P']*2,yticks=range(6),yticklabels=names)
    a.axvline(2.5,c=BLACK,lw=.64);a.axhline(2.5,c=BLACK,lw=.64)
    a.tick_params(axis='y',labelsize=6.85)
    xy(a,1,6.76,'K562',weight='bold',size=7);xy(a,4,6.76,'KCL22',weight='bold',size=7)
    for j in range(6):
        a.add_patch(Rectangle((j-.5,j-.5),1,1,fc='#ececed',ec='white',lw=.6))
        xy(a,j,j,'—',size=6.35,color=GREY)
    p.text(101,8,'Lower growth below diagonal',6.6,c=BLACK)
    p.text(169,8,'Higher above',6.6,'right',c=BLACK)
    source(pd.concat([pd.DataFrame(v,index=keys,columns=keys).rename_axis('outcome').reset_index().assign(group=n) for n,v in [('lower',low),('higher',high)]]),'Fig4_correlations')
    p.panel(.7,67.5,'c','Reliability correction')
    p.panel(88,67.5,'d','Other-drug adjustment')
    for i,(tbl,comparisons,metrics,txt) in enumerate([
            ('repeat_model',[('IM_167','I/U, 167'),('IA_167','I/A, 167'),('AU_ext_314','A/U, 314')],['composite','adjusted'],['Rank composite','Corrected']),
            ('other_drugs',[('IM_167','I/U, 167'),('Asc_167','A/U, 167'),('C_92','A/U, 92')],['observed','residual'],['Observed','Residual'])]):
        o=i*87.3
        p.legend(13.5+o,73.8,[(txt[0],symbol(GREY,'o',4,False)),(txt[1],symbol(PUR,'s',4))])
        a=p.ax(18+o,80,65,35.5)
        guide(a,v=True);a.spines['left'].set_visible(False);a.tick_params(axis='y',length=0)
        tab=get(tbl);tab=tab[(tab.stratum=='gap')&(tab['mode']=='pooled')]
        if i:tab=tab[tab.target_repeat=='average']
        for j,(nm,label) in enumerate(comparisons):
            for k,key in enumerate(metrics):
                v=tab[(tab.comparison==nm)&(tab.metric==key)].iloc[0]
                x=v.value;y=j-.137+.274*k;c=[GREY,PUR][k]
                a.plot([v.cluster_low,v.cluster_high],[y,y],lw=.96,color=c)
                a.plot(x,y,marker=['o','s'][k],ms=4.05,mew=.86,mfc=['white',PUR][k],mec=c)
        a.set(yticks=range(3),yticklabels=[s[1]for s in comparisons],xticks=[0,.5,1,1.5],xlim=(-.33,1.7),ylim=(2.5,-.5),xlabel='Correlation difference (higher − lower)')
    p.export('Fig4_reliability')



def f5():
    drugs=['Imatinib','Nilotinib','Bosutinib','Ponatinib','Asciminib']
    u=get('panel_248').set_index('drug').loc[drugs]
    t=get('case_label_intervals').query("left=='L248R'").set_index('drug').loc[drugs]
    source(u.join(t[['pooled','equal','p025','p975']]).reset_index(),'Fig5_Leu248')
    p=Plate(131)
    p.panel(.7,68,'c','Single-mutant Ba/F3 cells')
    p.panel(88.7,68,'d','K562 competition')
    p.legend(17.5,75.6,[('WT',symbol(GREY,'^',4,False)),('L248V',symbol(MOSS,'s',3.85)),('L248R',symbol(PUR,'o',4.45))])
    p.legend(104,75.6,[('Pooled counts',symbol(DARK,'o',3.8)),('Equal labels',symbol(PUR,'D',3.8))])
    a=p.ax(17.7,81.6,64.2,38.5);a.set_xscale('log')
    for j,v in enumerate(u.itertuples()):
        a.plot([min(v.WT,v.R,v.V),max(v.WT,v.R,v.V)],[j,j],c='#adb1b1',lw=.87,zorder=1)
        a.plot(v.WT,j,'^',ms=4,mec=GREY,mfc='white',mew=.85)
        a.plot(v.V,j,'s',c=MOSS,ms=4,mec='white',mew=.35)
        if v.R_bound:
            a.annotate('',xy=(v.R*2.34,j),xytext=(v.R,j),arrowprops=dict(arrowstyle='->',lw=1.05,color=PUR,shrinkA=0,shrinkB=0,mutation_scale=7))
        a.plot(v.R,j,'o',ms=4.5,mec=PUR if v.R_bound else 'white',mfc='white' if v.R_bound else PUR,mew=.95 if v.R_bound else .35)
    a.set(yticks=range(5),yticklabels=drugs,ylim=(4.55,-.55),xlim=(.7,26500),xticks=[1,10,100,1000,10000],xticklabels=['1','10','100','1,000','10,000'],xlabel=r'IC$_{50}$ (nM)')
    a.xaxis.set_minor_locator(NullLocator())
    a.tick_params(axis='y',length=0,pad=4);a.spines['left'].set_visible(False)
    a=p.ax(105.7,81.6,65.8,38.5);guide(a,0,BLACK,True,'-',.68)
    for j,v in enumerate(t.itertuples()):
        a.plot([v.pooled,v.equal],[j-.15,j+.15],lw=.7,color=FAINT,zorder=1)
        a.plot(v.pooled,j-.15,'o',ms=4,c=DARK)
        a.plot([v.p025,v.p975],[j+.15]*2,c=PUR,lw=1)
        a.plot(v.equal,j+.15,'D',ms=4.4,c=PUR,mec='white',mew=.35)
    a.set(yticks=range(5),yticklabels=drugs,ylim=(4.55,-.55),xlim=(-2.48,.27),xticks=[-2,-1.5,-1,-.5,0],xlabel=r'log$_2$(L248R / L248V) enrichment')
    a.tick_params(axis='y',length=0,pad=4);a.spines['left'].set_visible(False)
    p.export('Fig5_L248',structure=True)

def f6():
    names=['L248R','L248V','Y253N','Y253F','Y253H']
    u=read('K_anchors');u=u[u.variant.isin(names)].copy()
    assert (u.day01==u.day02).all()
    u['label']=u.groupby('variant').day01.rank(ascending=False,method='first').astype(int)
    source(u,'Fig6_labels')
    z=u.pivot(index='variant',columns='label',values='day01').reindex(names).fillna(0).astype(int)
    p=Plate(123.7)
    p.panel(.7,3.2,'a','Nucleotide labels at day 0')
    lbl1='#465871';lbl2='#b8cce0'
    p.legend(13.7,11.1,[('Label 1',symbol(lbl1,'s',5)),('Label 2',symbol(lbl2,'s',5))])
    p.text(68.4,11.3,'Initial counts',7.1,'center',b=True)
    a=p.ax(13.8,16,41.6,34.3)
    for j,(n,m) in enumerate(z.to_numpy()):
        pct=100*n/(n+m)
        a.barh(j,pct,height=.57,color=lbl1)
        if m:a.barh(j,100-pct,left=pct,height=.57,color=lbl2)
        xy(a,124,j,format(n,','),ha='right',size=7.1)
        xy(a,158,j,format(m,',') if m else '–',ha='right',size=7.1)
    p.text(65.4,15,'1',6.7,'right',c=GREY)
    p.text(79.4,15,'2',6.7,'right',c=GREY)
    a.set(yticks=range(5),yticklabels=names,ylim=(4.53,-.53),xlim=(0,100),xticks=[0,50,100],xlabel='Share of initial counts (%)')
    a.tick_params(axis='y',length=0,pad=4);a.spines['left'].set_visible(False)
    t=get('case_label_grid')
    p.panel(87.7,3.2,'b','L248R versus L248V by label pair')
    a=p.ax(111,16,61,34.3)
    keys=['left1_right1','left2_right1','left1_right2','left2_right2']
    dat=np.hstack([t[(t.left=='L248R')&(t.drug==d)].set_index('method').loc[keys,['r1','r2']] for d in ['Imatinib','Asciminib']])
    assert dat.shape==(len(keys),4) and np.isfinite(dat).all()
    matrix(a,dat,lim=2.4,dec=3,fs=7.1)
    a.axvline(1.5,lw=1.8,c='white')
    a.axhline(1.5,lw=1.8,c='white')
    a.set(yticks=range(4),yticklabels=[f'R{r}   /   V{v}' for v in (1,2) for r in (1,2)],xticks=range(4),xticklabels=['Rep. 1','Rep. 2']*2,xlabel=r'log$_2$(L248R / L248V) enrichment')
    for j,d in enumerate(['Imatinib','Asciminib']):xy(a,.5+2*j,-.91,d,weight='bold',size=7.3)
    p.panel(.7,67.6,'c','Viability in Ba/F3 cells')
    p.panel(87.7,67.6,'d','Y253N in K562 under imatinib')
    u=read('f3');sel=u[u.species.isin(['Wt','Y253N','L248R'])]
    source(sel,'Fig6_dose_response')
    a=p.ax(13.8,81.2,67.4,31.3)
    p.legend(12.8,74.8,[('WT',symbol(GREY,'^',3.6)),('Y253N',symbol(MOSS,'s',3.4)),('L248R',symbol(PUR,'o',3.6))])
    for j,(name,c,sym) in enumerate([('Wt',GREY,'^'),('Y253N',MOSS,'s'),('L248R',PUR,'o')]):
        q=sel[sel.species==name].iloc[:,2:]
        x=q.columns.astype(int).to_numpy()
        for y in q.to_numpy():a.plot(x,y,sym,ms=2.6,mew=0,c=c,alpha=.43)
        a.plot(x,q.mean(axis=0),'-'+sym,c=c,lw=1.1,ms=3.7,mec='white',mew=.28)
    a.set_xscale('log',base=2)
    a.set(ylim=(-.075,1.68),yticks=[0,.5,1,1.5],xlim=(33,11500),xticks=x[::2],xticklabels=['39','156','625','2,500','10,000'],ylabel='Relative viability',xlabel='Imatinib (nM)')
    a=p.ax(107.4,81.2,64.5,31.3);guide(a,2.5,FAINT)
    p.legend(105.6,74.8,[('Repeat',symbol(GREY,'o',3.9,False)),('Mean',symbol(BLACK,'D',3.8))])
    sub=t[(t.left=='Y253N')&(t.drug=='Imatinib')]
    source(sub,'Fig6_Y253N')
    for j,r in enumerate(['Y253F','Y253H']):
        for i,v in enumerate(sub[sub.right==r].set_index('method').loc[['pooled','left1','left2']].itertuples()):
            y=j*3+i
            a.plot([v.r1,v.r2],[y,y],'-o',color=GREY,mfc='white',mew=.72,ms=3.9,lw=.8)
            a.plot(v.mean,y,'D',ms=3.6,c=BLACK,mew=.32,mec='white')
        xy(a,-1.41,3*j+1,'vs '+r,ha='right',size=7,weight='bold') if j==0 else xy(a,-3.23,4,'vs '+r,ha='left',size=7,weight='bold')
    a.set(ylim=(5.6,-.6),xlim=(-3.28,-1.38),yticks=range(6),yticklabels=['Pooled','N1','N2']*2,xticks=[-3,-2.5,-2,-1.5],xlabel=r'log$_2$(Y253N / comparator) enrichment')
    a.spines['left'].set_visible(False);a.tick_params(axis='y',length=0,pad=4)
    p.export('Fig6_labels')



def fS1():
    p=Plate(192)
    g=mapdata()
    letters='GAVILMFYWSTCPNQDEKRH'
    u=g.drop_duplicates('pos')
    assert g.variant.is_unique and len(u)==29 and set(g.alt)==set(letters)
    order={n:i for i,n in enumerate(letters)}
    co=mpl.colormaps['RdBu_r']
    normal=Normalize(-2.75,2.75)
    p.text(.6,3.7,r'log$_2$(drug / vehicle)',7.7,b=True)
    bar=mpl.colorbar.ColorbarBase(p.ax(29,1.9,67,3.5),cmap=co,norm=normal,ticks=[-2,-1,0,1,2],orientation='horizontal')
    bar.outline.set_visible(False);bar.ax.tick_params(labelsize=6.65,pad=1,length=1.9)
    p.legend(104,3.7,[('Wild type',symbol(BLACK,'o',2.32)),('No matched value',symbol('#d9dadd','s',5))],6.9)
    for j,d in enumerate(['Imatinib','Asciminib','Ponatinib']):
        for i,cell in enumerate(['K562','KCL22']):
            x=i*87.8;y=j*60.2
            p.panel(x+.6,y+13,'abcdef'[2*j+i],d+'   '+cell)
            a=p.ax(x+8.6,y+22,76.2,48.1)
            k='KC'[i]+d[0]+'U'
            mat=np.full((20,29),np.nan)
            for v in g.itertuples():mat[order[v.alt],v.pos-275]=getattr(v,k)
            assert np.isfinite(mat).sum()==167 and np.nanmax(abs(mat))<normal.vmax
            a.pcolormesh(np.arange(30)-.5,np.arange(21)-.5,mat,edgecolors='white',linewidth=.32,cmap=co.with_extremes(bad='#d9dadd'),norm=normal)
            for v in u.itertuples():
                a.plot(v.pos-275,order[v.native],'o',c=BLACK,mew=0,ms=2.55)
                xy(a,v.pos-275,-1.23,v.native,size=6.2,weight='bold')
                if v.pos in [275,280,285,290,295,300,303]:xy(a,v.pos-275,-2.58,str(v.pos),size=6.27)
            a.set(xlim=(-.5,28.5),ylim=(19.5,-.5),xticks=[],yticks=range(20),yticklabels=list(letters))
            noframe(a);a.tick_params(axis='y',labelsize=6.25,pad=2)
            xy(a,-1.48,-1.23,'WT',size=5.8,weight='bold')
    p.export('FigS1_landscape')

def fS2():
    p=Plate(185)
    t=get('three_way')[['variant','pos','high','KAU','CAU','norm']].copy()
    for c in ['KAU','CAU','norm']:
        t[c+'_rank']=(t.groupby('high')[c].rank()-.5)/t.groupby('high')[c].transform('size')
    source(t,'FigS2_asciminib')
    names={'KAU':'Jung K562','CAU':'Jung KCL22','norm':'Sokirniy K562'}
    for i,(x,y,k) in enumerate([('KAU','CAU','both_Jung'),('KAU','norm','both_K562'),('CAU','norm','across_teams_lines')]):
        off=i*57.5
        for j,(flag,g) in enumerate(t.groupby('high')):
            a=p.ax(11.45+off,10.2+j*63.6,43,43)
            p.panel(.6+off,3.4+j*63.6,'abcdef'[j*3+i],('Higher' if flag else 'Lower')+' growth,  n = '+str(len(g)))
            a.plot([0,1],[0,1],ls=(0,(3,2)),c='#989da5',lw=.75,zorder=1)
            a.scatter(g[x+'_rank'],g[y+'_rank'],s=13.8,c=COLS[j],lw=.35,ec='white',alpha=.90,zorder=2)
            xy(a,.02,1.012,'ρ = '+fmt(rho(g[x],g[y])),ha='left',size=7.15,va='bottom')
            a.set(xlim=(-.04,1.04),ylim=(-.04,1.14),xticks=[0,.5,1],yticks=[0,.5,1],xlabel=names[x],ylabel=names[y])
        p.panel(.6+off,133,'ghi'[i],['Two cell lines','Two K562 studies','Different lines and teams'][i])
        a=p.ax(11.45+off,143.6,43,30)
        hist(a,k,(-.1,1.30),4.25,False)
        a.set(yticks=[0,2,4],xticks=[0,.5,1],xlabel='Unweighted Δρ',ylabel='Assignments (%)' if i==0 else '')
        r=one('exact_overlap',comparison=k)
        p.text(11.45+off,138.7,'Δρ = '+fmt(r.observed)+'      P = '+fmt(r.two_sided,4),7.05,c=PUR)
    p.export('FigS2_ranks')

def fS3():
    p=Plate(175)
    t=get('cluster_estimates')
    p.panel(.6,3.4,'a','Growth contrast by endpoint')
    p.legend(74.7,3.6,[('All',symbol(GREY,'o',3.8,False)),('Shared',symbol(MOSS,'^',3.8)),('Balanced',symbol(PUR,'s',3.6))])
    keys=['IM_counts','Asc_counts','IM_Asc','across_teams_lines','external_all','external_outside']
    source(t[t.comparison.isin(keys)],'FigS3_by_position')
    a=p.ax(61,13.3,81,61.5)
    guide(a,0,BLACK,True,'-',.65)
    a.set(xlim=(-1.3,1.78),ylim=(5.55,-.55),xticks=[-1,-.5,0,.5,1,1.5],yticks=[],xlabel='Spearman ρ in higher − lower growth')
    a.spines['left'].set_visible(False)
    p.text(1,9.7,'Human cell lines',7.15,b=True);p.text(39.8,9.7,'Endpoint',7.15,b=True)
    p.text(160.4,9.7,'n  /  sites',7.15,'center',b=True)
    for j,key in enumerate(keys):
        z=t[t.comparison==key].set_index('mode').loc[['pooled','overlap','balanced']]
        if j in [3,4]:a.plot([-3.55,2.89],[j-.5]*2,lw=.6,c=FAINT,clip_on=False,zorder=-1)
        yy=13.3+(j+.55)*61.5/6.10
        p.text(1,yy,'K562 and KCL22' if j<3 else ['KCL22 vs K562','K562 across teams','K562 outside 275–303'][j-3],7)
        p.text(40,yy,['I/U','A/U','I/A','A/U vs N','A/U vs N','A/U vs N'][j],7)
        for k,r in enumerate(z.itertuples()):
            c=[GREY,MOSS,PUR][k];s=['o','^','s'][k];y=j+(k-1)*.288
            a.plot([r.ci_low,r.ci_high],[y,y],c=c,lw=.9)
            a.plot(r.gap,y,marker=s,ms=3.65,mfc='white' if not k else c,mec=c,mew=.75)
            xy(a,2.47,y,f'{r.n}  /  {r.sites}',size=6.65)
    p.legend(24.6,90,[('Repeat',symbol(GREY,'o',3.65,False)),('Mean',symbol(BLACK,'D',3.6)),('Equal-label resampling',Line2D([],[],c=PUR,lw=1.8))])
    data=get('case_label_grid')
    sub=[]
    for i,(l,r,d) in enumerate([('L248R','L248V','Imatinib'),('L248R','L248V','Asciminib'),('Y253N','Y253F','Imatinib'),('Y253N','Y253H','Imatinib')]):
        off=43*i
        p.panel(.5+off,97,'bcde'[i],d)
        p.text(6.55+off,103,l+' / '+r,7.05)
        tab=data[(data.left==l)&(data.right==r)&(data.drug==d)].set_index('method')
        lim=one('case_label_intervals',left=l,right=r,drug=d)
        a=p.ax(12.8+off,108.8,29,51.4)
        guide(a,0,BLACK,True,'-',.64)
        labels=['Pooled','Equal',l[-1]+'1',l[-1]+'2',r[-1]+'1',r[-1]+'2']
        idx=['pooled','equal','left1','left2','right1','right2']
        if r=='Y253F':labels=labels[:4];idx=idx[:4]
        sub.append(tab.loc[idx].reset_index())
        for j,m in enumerate(idx):
            v=tab.loc[m]
            if j==1:a.plot([lim.p025,lim.p975],[j+.29]*2,lw=1.7,c=PUR)
            a.plot([v.r1,v.r2],[j,j],'-o',ms=3.6,color=GREY,mew=.67,mfc='white',lw=.79)
            a.plot(v['mean'],j,'D',mec='white',mew=.26,ms=3.7,c=BLACK)
        a.set(xlim=(-3.42,.38),ylim=(5.58,-.54),yticks=range(len(idx)),yticklabels=labels,xticks=[-3,-2,-1,0])
        a.tick_params(axis='y',length=0,labelsize=6.6);a.spines['left'].set_visible(False)
    p.text(87,170.9,r'log$_2$ ratio of drug / vehicle enrichment',7.55,ha='center')
    source(pd.concat(sub),'FigS3_repeats')
    p.export('FigS3_sensitivity')

if __name__=='__main__':
    for draw in (f1,f2,f3,f4,f5,f6,fS1,fS2,fS3):draw()

