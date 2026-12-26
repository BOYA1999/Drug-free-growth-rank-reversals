"""Two orthographic molecular views generated from deposited heavy atoms.
Run python render.py. No network access, docking, modelling, or trajectory input.
"""
import numpy as np, json,math,sys
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter1d
from scipy.spatial.distance import cdist
from PIL import Image
from numba import njit
from pathlib import Path
from functools import lru_cache
import fitz,os,io

P=Path(__file__).resolve().parent
data=json.loads((P/'coordinates.json').read_text(encoding='utf8'))

@njit
def raster(vertices,normals,faces,rgb,zbuf,buf):
    h,w=zbuf.shape
    for i in range(len(faces)):
        a,b,c=faces[i]
        x0,y0,z0=vertices[a]
        x1,y1,z1=vertices[b]
        x2,y2,z2=vertices[c]
        xlo=max(0,int(math.ceil(min(x0,x1,x2))))
        xhi=min(w,int(math.floor(max(x0,x1,x2)))+1)
        ylo=max(0,int(math.ceil(min(y0,y1,y2))))
        yhi=min(h,int(math.floor(max(y0,y1,y2)))+1)
        if xlo>=xhi or ylo>=yhi:continue
        d=(x1-x0)*(y2-y0)-(x2-x0)*(y1-y0)
        if abs(d)<1e-8:continue
        for y in range(ylo,yhi):
            for x in range(xlo,xhi):
                v=((x-x0)*(y2-y0)-(x2-x0)*(y-y0))/d
                q=((x1-x0)*(y-y0)-(x-x0)*(y1-y0))/d
                u=1-v-q
                if min(u,v,q)<-1e-8:continue
                z=u*z0+v*z1+q*z2
                if z<zbuf[y,x]:continue
                zbuf[y,x]=z
                for k in range(3):
                    buf[y,x,k]=u*normals[a,k]+v*normals[b,k]+q*normals[c,k]
                    buf[y,x,3+k]=rgb[a,k]*u+rgb[b,k]*v+rgb[c,k]*q

@njit
def shade(buf,depth,off,zoom,protein):
    h,w=depth.shape
    out=np.full((h,w,3),255,np.uint8)
    for y in range(h):
        for x in range(w):
            z=depth[y,x]
            if z<-1e5:continue
            nx,ny,nz=buf[y,x,:3]
            norm=math.sqrt(nx*nx+ny*ny+nz*nz)+1e-9
            if nz<0:norm=-norm
            nx/=norm;ny/=norm;nz/=norm
            a=0.
            for dx,dy in off:
                xx=x+dx;yy=y+dy
                if xx>=w or xx<0 or yy<0 or yy>=h:continue
                dz=(depth[yy,xx]-z)*zoom
                if dz<=0.:continue
                r=math.sqrt(dx*dx+dy*dy+dz*dz)
                a+=max(.0,(nx*dx-ny*dy+nz*dz)/r-0.03)*max(.0,1.-r/(zoom*6.))
            ao=min(.55,a/len(off)*1.6)
            diffuse=max(.0,-.37*nx+.48*ny+.79*nz)
            spec=max(.0,-.195*nx+.253*ny+.948*nz)**30
            if protein:
                val=(.66+.3*diffuse+.09*nz)*(1.-ao)
                fog=min(.84,max(.25,.47-z*.013))
                shine=.036*spec
            else:
                val=(.47+.49*diffuse+.14*nz)*(1.-ao)
                fog=.01
                shine=.33*spec
            for k in range(3):
                base=buf[y,x,3+k]*val
                color=base+(255.-base)*(shine+fog)
                out[y,x,k]=min(255,max(0,int(color+.5)))
    return out

def unit(x):
    return x/np.maximum(np.linalg.norm(x,axis=-1,keepdims=True),1e-10)

@lru_cache(None)
def grid(n,m):
    i=np.arange((n-1)*m)
    j=(i+1)%m+i//m*m
    return np.stack([np.stack([i,j,i+m],1),np.stack([j,i+m,j+m],1)],1).reshape(-1,3)

def mesh(v,n,rgb):
    points=v.reshape(-1,3)
    return points,n.reshape(-1,3),grid(*v.shape[:2]),np.broadcast_to(rgb,points.shape).astype(float)

def sphere(at,r,c):
    phi,theta=np.mgrid[0:np.pi:19j,0:2*np.pi:33j]
    t=theta[:,:-1];p=phi[:,:-1]
    n=np.stack([np.sin(p)*np.cos(t),np.sin(p)*np.sin(t),np.cos(p)],axis=2)
    return mesh(at+r*n,n,c)

def cyl(a,b,r,c):
    e=unit(b-a)
    u=unit(np.cross(e,np.eye(3)[np.argmin(abs(e))]))
    v=np.cross(e,u)
    t=np.linspace(0,2*np.pi,28,endpoint=False)[:,None]
    n=np.cos(t)*u+np.sin(t)*v
    return mesh(np.array([a,b])[:,None]+r*n,np.tile(n,(2,1,1)),c)

def ribbon(ca,ox,co,res,sheets,helices):
    # Interpolate contiguous C-alpha traces. The oxygen positions orient
    # strands, and local helix axes define the width of helical ribbons.
    n=len(ca)
    t=np.arange(n)
    q=np.linspace(0,n-1,11*(n-1)+1)
    width=np.full(n,.255);thick=np.full(n,.247)
    dirs=unit(ox-co)
    smooth=ca.copy()
    for chain,lo in [(sheets,1),(helices,0)]:
        for beg,end in chain:
            ii=np.where((res>=beg)&(res<=end))[0]
            if len(ii)<2:continue
            if lo:
                width[ii]=.94;thick[ii]=.18
                smooth[ii]=gaussian_filter1d(ca,.62,axis=0)[ii]
                if len(ii)>2:
                    width[ii[-2:]]=[1.49,.11]
            else:
                width[ii]=1.1;thick[ii]=.19
                ax=unit(np.gradient(gaussian_filter1d(ca,1.24,axis=0),axis=0))
                dirs[ii]=ax[ii]
                smooth[ii]=gaussian_filter1d(ca,.32,axis=0)[ii]
    smooth[res==248]=ca[res==248]
    # Parallel signs avoid 180-degree twists of neighboring peptide planes.
    for i in range(1,n):
        if np.dot(dirs[i-1],dirs[i])<0:dirs[i]*=-1
    pos=CubicSpline(t,smooth)(q)
    e=unit(np.gradient(pos,axis=0))
    d=unit(CubicSpline(t,dirs)(q))
    v=unit(np.cross(e,d));u=unit(np.cross(v,e))
    w=np.interp(q,t,width)[:,None]
    h=np.interp(q,t,thick)[:,None]
    ang=np.linspace(0,2*np.pi,22,endpoint=False)[None,:,None]
    # Elliptical ribbon section with smooth normals
    rel=(w*u)[:,None]*np.cos(ang)+(h*v)[:,None]*np.sin(ang)
    norm=unit((u/w)[:,None]*np.cos(ang)+(v/h)[:,None]*np.sin(ang))
    return mesh(pos[:,None]+rel,norm,[198.,205.,213.])

def geometry(idx):
    z=data[idx]
    residues={int(k):v for k,v in z['backbone'].items() if set(v)>={'CA','C','O'}}
    res=np.array(sorted(residues))
    ca,ox,co=[np.array([residues[i][k]for i in res]) for k in ('CA','O','C')]
    split=(np.diff(res)>1)|(np.linalg.norm(np.diff(ca,axis=0),axis=1)>4.2)
    back=[]
    for ii in np.split(np.arange(len(res)),np.where(split)[0]+1):
        if len(ii)>=3:
            back.append(ribbon(ca[ii],ox[ii],co[ii],res[ii],z['sheets'],z['helices']))
    side={k:np.array(z['Leu248'][k])for k in ('CA','CB','CG','CD1','CD2')}
    ligand={k:np.array(v[1:]) for k,v in z['drug'].items()}
    x,y=tuple(side.values())[-2:],tuple(ligand.values())
    dist=cdist(x,y);i,j=np.unravel_index(dist.argmin(),dist.shape)
    assert np.isfinite(dist).all() and dist[i,j]>0
    terminal=("CD1","CD2")[i]
    focus=[]
    for nodes,bonds,r,carbon in [(side,[('CA','CB'),('CB','CG'),('CG','CD1'),('CG','CD2')],.236,[139.,63.,184.]),
                                (ligand,z['bonds'],.195,[0.,149.,141.])]:
        colors={'C':carbon,'N':[54.,93.,190.],'O':[211.,55.,44.],'F':[121.,185.,170.],'CL':[79.,163.,70.]}
        def color(k):return colors[z['drug'][k][0]] if nodes is ligand else carbon
        for k,v in nodes.items():focus.append(sphere(v,r*(1.16 if k!='CL' else 1.53),color(k)))
        for u,v in bonds:
            mid=(nodes[u]+nodes[v])/2
            for k in (u,v):focus.append(cyl(nodes[k],mid,r,color(k)))
    out={**{'Leu'+k:v for k,v in side.items()},**ligand}
    return back,focus,out,dist[i,j],(terminal,list(ligand)[j])

def drawparts(parts,mat,center,W,H,zoom,protein,samples):
    depth=np.full((H,W),-1.e6,np.float32)
    buf=np.zeros((H,W,6),np.float32)
    for verts,norm,faces,colors in parts:
        vec=(verts@mat.T-center)*[zoom,-zoom,1]+[W/2,H/2,0]
        raster(vec,norm@mat.T,faces,colors,depth,buf)
    s=np.arange(1,samples+1)
    a=s*2.3999632
    radius=(s/samples)**1.25*zoom*(3.25 if protein else 1.22)
    off=np.round(np.stack([np.cos(a),np.sin(a)],axis=1)*radius[:,None]).astype(np.int32)
    return shade(buf,depth,off,zoom,protein),depth>-1e5

def frame(parts,mat,W=800,H=544,span=None,shift=(0,0),samples=14):
    back,focus,atoms,dist,end=parts
    coords=np.array(list(atoms.values()))@mat.T
    center=(coords.max(0)+coords.min(0))/2
    if span is None:span=max(coords[:,0].ptp(),coords[:,1].ptp()*W/H)*1.27
    zoom=W/span
    center[:2]+=shift
    out,_=drawparts(back,mat,center,W,H,zoom,True,samples)
    fg,hit=drawparts(focus,mat,center,W,H,zoom,False,samples)
    out[hit]=fg[hit]
    labels={k:(v@mat.T-center)[:2]*[zoom,-zoom]+[W/2,H/2] for k,v in atoms.items()}
    return Image.fromarray(out),labels,dist,end,span

# Independent rotations in each deposited coordinate frame.
MATRICES=[np.array([[-0.8202269014906062, 0.2467498533477464, 0.5160836559551027], [0.5194093447324676, -0.05673759401278238, 0.8526398876608043], [0.2396701121869556, 0.9674168467100964, -0.08162647870504913]]),
 np.array([[-0.8602347933665706, 0.4436959901982972, 0.2512567781444442], [0.355747200181874, 0.8752641539424106, -0.3276531556176955], [-0.36529444266828304, -0.19247474926708874, -0.9107762848527842]])]
WIDTH=85.5
HEIGHT=56.
SPAN=26.7
MM=72./25.4
fontdir=Path(os.getenv('WINDIR',''))/'Fonts'
fn=[fontdir/'arial.ttf',fontdir/'arialbd.ttf']

def compose(dpi=600):
    doc=fitz.open()
    page=doc.new_page(width=174*MM,height=62*MM)
    fts=[]
    for i,file in enumerate(fn):
        if file.exists():
            tag='ar'+str(i)
            page.insert_font(fontname=tag,fontfile=str(file));font=fitz.Font(fontfile=str(file))
        else:
            tag=['helv','hebo'][i]
            page.insert_font(fontname=tag);font=fitz.Font(tag)
        fts.append((tag,font))
    def label(x,y,s,sz=8,b=0,anchor=0,halo=True):
        tag,font=fts[b];X=(ox+x)*MM-anchor*font.text_length(s,fontsize=sz)
        if halo:
            page.insert_text((X,y*MM),s,fontname=tag,fontsize=sz,render_mode=1,border_width=.15,color=(1,1,1))
        page.insert_text((X,y*MM),s,fontname=tag,fontsize=sz,color=(.07,.07,.08))
    def line(a,b,stroke=.55,dash=False):
        p,q=[tuple((v+np.array([ox,0]))*MM)for v in (a,b)]
        ds="[1.85 1.27] 0" if dash else None
        page.draw_line(p,q,color=(1,1,1),width=stroke+1.22,dashes=ds)
        page.draw_line(p,q,color=(.02,.02,.02),width=stroke,dashes=ds)
    for i,(z,mat) in enumerate(zip(data,MATRICES)):
        assert np.allclose(mat@mat.T,np.eye(3)) and abs(np.linalg.det(mat)-1)<1e-8
        ox=i*88.5
        w,h=[round(q*dpi/25.4) for q in [WIDTH,HEIGHT]]
        im,pts,d,end,span=frame(geometry(i),mat,W=w,H=h,span=SPAN,samples=52 if dpi>=500 else 12)
        loc={k:v*[WIDTH/w,HEIGHT/h]+[0,6] for k,v in pts.items()}
        terminal,end=end
        pt0,pt1=loc['Leu'+terminal],loc[end]
        print(z['pdb'],'L248',248+z['offset'],terminal,z['ligand'],end,d,pt0,pt1,w,h,flush=True)
        box=fitz.Rect(ox*MM,6*MM,(ox+WIDTH)*MM,62*MM)
        stream=io.BytesIO();im.save(stream,format='PNG')
        page.insert_image(box,stream=stream.getvalue(),keep_proportion=False)
        label(.1,3.9,'ab'[i],10,1,halo=False)
        label(5.2,3.9,['Imatinib','Asciminib'][i],8,1,halo=False)
        label(WIDTH-.2,3.9,'PDB '+z['pdb']+', chain A',7.6,anchor=1,halo=False)
        dr=unit(pt1-pt0)
        line(pt0+dr*.93,pt1-dr*(1.16 if i else .81),.72,True)
        if i==0:
            label(8.1,32.6,'%.2f Å'%d,8.0)
            label(15.8,17.6,'Leu248',8.0)
        else:
            label(29.0,42.0,'%.2f Å'%d,8.0)
            label(22.8,17.4,'Leu248',8.0)
        # The bar represents screen-plane coordinates, not atom separation.
        line(np.array([3.6,58.2]),np.array([3.6+5*WIDTH/SPAN,58.2]),1.15)
        label(3.6+2.5*WIDTH/SPAN,56.7,'5 Å',7.6,anchor=.5)
    doc.set_metadata({'title':'Leu248 in two deposited ABL1 structures','subject':'Separate crystal views, 2HYY A and 8SSN A'})
    doc.subset_fonts()
    doc.save(P/'Leu248_views.pdf',garbage=4,deflate=True)
    page.get_pixmap(dpi=230).save(P/'Leu248_preview.png')
    doc.close()

if __name__=='__main__':compose(int(sys.argv[1]) if len(sys.argv)>1 else 600)
