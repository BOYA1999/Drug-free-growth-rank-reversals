"""Reproducible orthographic views of the deposited human ABL1 kinase domain.

Run python structure3d.py --coords DIR --out DIR. Inputs in DIR are 2hyy.cif
and 8ssn.cif (RCSB PDB). No network, modelling or docking is used. The alpha
channel is transparent outside the projection. Labels are supplied in the
companion JSON in image coordinates with the origin in the upper left.

The rendering uses angularly sampled occlusion on an interpolated cartoon
and ball-and-stick meshes. The grey context is drawn first, the local ribbon
second, and the selected atom meshes last as a cutaway for visibility. Depth
testing is retained within each layer. Distances use the crystal coordinates,
never the projected illustration. Cartoon traces stop at unresolved residues.
"""
from pathlib import Path
import argparse
import json
import math
import hashlib
from collections import defaultdict
from functools import lru_cache

import numpy as np
from scipy.interpolate import CubicSpline, PchipInterpolator
from scipy.ndimage import gaussian_filter1d
from scipy.spatial.distance import cdist
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from PIL import Image
from numba import njit


TARGET = {285: ('K285','LYS'), 289: ('V289','VAL'), 292: ('E292','GLU'), 293: ('I293','ILE')}
LIGANDS = {'2hyy':['STI'], '8ssn':['AY7','SKI']}
COLOR = {'ribbon':'249183', 'rest':'b2c5d6', 'STI':'e09a21', 'AY7':'e09a21',
         'SKI':'6e7891', 'K285':'9d477e', 'V289':'9d477e', 'E292':'9d477e',
         'I293':'215a9d', 'N':'305fc6', 'O':'df372e', 'CL':'57aa56', 'F':'5bb6a8'}


def vector(v):
    return v / np.maximum(1.e-12, np.linalg.norm(v, axis=-1, keepdims=True))


def rgb(name):
    return np.array(list(bytes.fromhex(COLOR[name])), float)


def read(path):
    token = path.stem.lower()
    cif = MMCIF2Dict(path)
    def records(category, fields):
        return zip(*(cif[category+'.'+f] for f in fields.split()))
    adj = next(int(first)-int(firstdb) for first,firstdb,chain in records(
        '_struct_ref_seq','pdbx_auth_seq_align_beg db_align_beg pdbx_strand_id') if 'A' in chain)
    assert adj == {'2hyy':0,'8ssn':19}[token]
    backbone = defaultdict(dict)
    atoms, elements, comp = defaultdict(dict), defaultdict(dict), {}
    source = dict(entry=token.upper(), chain="A", resolution_A=float(cif['_refine.ls_d_res_high'][0]),
                  sha256=hashlib.sha256(path.read_bytes()).hexdigest(), author_minus_ABL1=adj,
                  domain=[228,498], region=[275,303])
    for group,chain,id_,name,atom,el,alt,x,y,z in records('_atom_site',
        'group_PDB auth_asym_id auth_seq_id auth_comp_id auth_atom_id type_symbol '
        'label_alt_id Cartn_x Cartn_y Cartn_z'):
        if chain != 'A' or alt not in ('.','A') or el in ('H','D'):
            continue
        n = int(id_) - adj
        p = np.array([x,y,z], float)
        if group=='ATOM' and 228<=n<=498:
            if atom in ('CA','O','C'):
                backbone[n][atom] = p
            if n not in TARGET or atom in ('N','C','O','OXT'):
                continue
            k,expected = TARGET[n]
            assert name == expected
        elif group=='HETATM' and name in LIGANDS[token]:
            k = name
        else:
            continue
        assert atom not in atoms[k]
        atoms[k][atom] = p
        elements[k][atom] = el
        comp[k] = name
    assert set(atoms) == {x for x,_ in TARGET.values()}.union(LIGANDS[token])
    assert len(atoms['K285']) == (2 if token=='2hyy' else 6)
    assert len(atoms['E292'])==6 and len(atoms['I293'])==5 and len(atoms['V289'])==4
    for k in LIGANDS[token]:
        assert len(atoms[k]) == {'STI':37,'AY7':31,'SKI':28}[k]
    bonds = defaultdict(list)
    for name,one,two in records('_chem_comp_bond','comp_id atom_id_1 atom_id_2'):
        for k,chem in comp.items():
            if name==chem and one in atoms[k] and two in atoms[k]:
                bonds[k].append((one,two))
    for k,a in atoms.items():
        assert set(u for edge in bonds[k] for u in edge)==set(a)
    def limits(key):
        return [(int(i)-adj,int(j)-adj) for i,j,c in records(key,
                'beg_auth_seq_id end_auth_seq_id beg_auth_asym_id') if c=='A' and
                int(j)-adj >= 228 and int(i)-adj <= 498]
    helices = limits('_struct_conf')
    sheets = limits('_struct_sheet_range')
    source['helix_intervals'] = helices
    source['sheet_intervals'] = sheets
    source['missing_region_CA'] = [i for i in range(275,304) if 'CA' not in backbone.get(i, {})]
    source['measured_side_chains'] = {k:list(a) for k,a in atoms.items() if k not in LIGANDS[token]}
    source['closest_resolved_side_chain_to_ligand'] = {}
    for k in source['measured_side_chains']:
        side = {a:x for a,x in atoms[k].items() if a!='CA'}
        for ligand in LIGANDS[token]:
            distance = cdist(list(side.values()), list(atoms[ligand].values()))
            i,j = np.unravel_index(distance.argmin(),distance.shape)
            source['closest_resolved_side_chain_to_ligand'][k+'_'+ligand] = dict(
                side_atom=list(side)[i],ligand_atom=list(atoms[ligand])[j],angstrom=float(distance[i,j]))
    return source,backbone,atoms,elements,bonds


@lru_cache(None)
def tessellate(n,m):
    first=np.arange((n-1)*m, dtype=np.int32)
    second=first+1-((first%m)==m-1)*m
    return np.stack([np.stack([first,second,first+m],1),np.stack([second,second+m,first+m],1)],1).reshape(-1,3)


def mesh(x,n,c):
    verts=x.reshape(-1,3)
    return verts,n.reshape(-1,3),tessellate(*x.shape[:2]),np.broadcast_to(c,verts.shape)


def join(items):
    parts=[[],[],[],[]]
    offset=0
    for v,n,f,c in items:
        for idx,u in enumerate([v,n,f+offset,c]):
            parts[idx].append(u)
        offset+=len(v)
    return tuple(np.ascontiguousarray(np.concatenate(a), dtype=np.int32 if i==2 else np.float32)
                 for i,a in enumerate(parts))


@lru_cache(None)
def geodesic(n):
    p=np.linspace(0,np.pi,n+1)[:,None]
    a=np.linspace(0,np.pi*2,2*n,endpoint=False)[None,:]
    return np.stack([np.sin(p)*np.cos(a), np.sin(p)*np.sin(a),np.cos(p)*np.ones_like(a)],2)


def sphere(point,r,c,n):
    norm=geodesic(n)
    return mesh(point+norm*r,norm,c)


def cylinder(a,b,r,c,n):
    e=vector(b-a)
    u=vector(np.cross(e,np.eye(3)[np.argmin(np.abs(e))]))
    v=np.cross(e,u)
    phi=np.linspace(0,2*np.pi,2*n,endpoint=False)[:,None]
    normal=np.cos(phi)*u+np.sin(phi)*v
    centers=np.linspace(a,b,2+n//4)
    vert=centers[:,None]+normal*r
    return mesh(vert,np.broadcast_to(normal,vert.shape),c)


def sticks(atoms,el,bonds,detail,quick):
    parts=[]
    precision=10 if quick else 22
    for k,a in atoms.items():
        residue=k in ('K285','V289','E292','I293')
        r=(.217 if detail else .285) if residue else (.169 if detail else .221)
        def color(x):
            return rgb(k if el[k][x]=='C' else el[k][x])
        for x,p in a.items():
            rad=r*{'N':1.55,'O':1.59,'CL':1.86,'F':1.41}.get(el[k][x],1.50)
            parts.append(sphere(p,rad,color(x),precision))
        for i,j in bonds[k]:
            middle=(a[i]+a[j])/2
            for x in [i,j]:
                parts.append(cylinder(a[x],middle,r,color(x),precision))
    return join(parts)


def cartoons(source,backbone,quick):
    # Sheets use carbonyl directions. The local helix axis controls its ribbon.
    # Spline interpolation is confined to contiguous stretches of deposited CA.
    res=np.array(sorted(i for i,bb in backbone.items() if len(bb)==3))
    ca,ox,co=[np.array([backbone[i][k] for i in res]) for k in ('CA','O','C')]
    split=(np.diff(res)>1)|(np.linalg.norm(np.diff(ca,axis=0),axis=1)>4.2)
    pieces=[[],[]]
    for ii in np.split(np.arange(len(res)),np.flatnonzero(split)+1):
        if len(ii)<3:
            continue
        xyz=ca[ii]
        t=res[ii].astype(float)
        n=len(t)
        width=np.full(n,.255)
        thick=np.full(n,.255)
        expo=np.ones(n)
        dirs=vector(ox[ii]-co[ii])
        smooth=gaussian_filter1d(xyz,.50,axis=0)
        axis=vector(np.gradient(gaussian_filter1d(xyz,1.46,axis=0),axis=0))
        for b,e in source['helix_intervals']:
            idx=np.where((t>=b)&(t<=e))[0]
            if len(idx)<3:
                continue
            width[idx]=1.15
            thick[idx]=.194
            expo[idx]=.45
            dirs[idx]=axis[idx]
            smooth[idx]=gaussian_filter1d(xyz,.34,axis=0)[idx]
        for b,e in source['sheet_intervals']:
            idx=np.where((t>=b)&(t<=e))[0]
            if len(idx)<2:
                continue
            width[idx]=1.02
            thick[idx]=.172
            expo[idx]=.47
            smooth[idx]=gaussian_filter1d(xyz,.68,axis=0)[idx]
            if len(idx)>2:
                width[idx[-2:]]=[1.61,.075]
                thick[idx[-1]]=.074
        for pos in TARGET:
            smooth[t==pos]=xyz[t==pos]
        for i in range(1,n):
            if np.dot(dirs[i-1],dirs[i])<0:
                dirs[i]*=-1
        q=np.linspace(t[0],t[-1],(n-1)*(10 if quick else 21)+1)
        curve=CubicSpline(t,smooth)
        center=curve(q)
        tangent=vector(curve(q,1))
        direction=vector(CubicSpline(t,dirs)(q))
        v=vector(np.cross(tangent,direction))
        u=vector(np.cross(v,tangent))
        w,h,power=[PchipInterpolator(t,x)(q)[:,None,None] for x in (width,thick,expo)]
        # Smoothly bevel the edges of the wide ribbons with superellipse sections.
        theta=np.linspace(0,2*np.pi,24 if quick else 48,endpoint=False)[None,:,None]
        def shape(x): return np.sign(x)*np.abs(x)**power
        verts=center[:,None]+w*u[:,None]*shape(np.cos(theta))+h*v[:,None]*shape(np.sin(theta))
        normals=vector(np.cross(np.roll(verts,-1,axis=1)-np.roll(verts,1,axis=1),np.gradient(verts,axis=0)))
        start,stop=source['highlighted_ribbon']
        region=((q[1:]+q[:-1])*.5>=start-.5)&((q[1:]+q[:-1])*.5<=stop+.5)
        for ix in np.split(np.arange(len(q)-1),np.flatnonzero(np.diff(region))+1):
            group=int(region[ix[0]])
            sel=slice(ix[0],ix[-1]+2)
            pieces[group].append(mesh(verts[sel],normals[sel],rgb('ribbon' if group else 'rest')))
    return [join(group) for group in pieces]


def camera(azimuth,elevation,roll):
    a,b,c=np.radians([azimuth,elevation,roll])
    toward=np.array([np.sin(a)*np.cos(b),np.cos(a)*np.cos(b),np.sin(b)])
    across=np.array([np.cos(a),-np.sin(a),0.])
    up=np.cross(toward,across)
    mat=np.array([across*np.cos(c)+up*np.sin(c),up*np.cos(c)-across*np.sin(c),toward])
    assert np.isclose(np.linalg.det(mat),1.)
    return mat


@njit
def raster(verts,faces,depth,attr,buf,write):
    height,width=depth.shape
    for i in range(len(faces)):
        a,b,c=faces[i]
        x0,y0,z0=verts[a]
        x1,y1,z1=verts[b]
        x2,y2,z2=verts[c]
        xl=max(0,math.ceil(min(x0,x1,x2)))
        xr=min(width,math.floor(max(x0,x1,x2))+1)
        yl=max(0,math.ceil(min(y0,y1,y2)))
        yr=min(height,math.floor(max(y0,y1,y2))+1)
        if xl>=xr or yl>=yr: continue
        det=(x1-x0)*(y2-y0)-(x2-x0)*(y1-y0)
        if abs(det)<1.e-10:continue
        for y in range(yl,yr):
            for x in range(xl,xr):
                v=((x-x0)*(y2-y0)-(x2-x0)*(y-y0))/det
                w=((x1-x0)*(y-y0)-(x-x0)*(y1-y0))/det
                u=1.-v-w
                if min(u,v,w)<-1.e-6: continue
                z=u*z0+v*z1+w*z2
                if z<depth[y,x]:continue
                depth[y,x]=z
                if write:
                    for k in range(4):
                        buf[y,x,k]=min(255,max(0,int(.5+u*attr[a,k]+v*attr[b,k]+w*attr[c,k])))


@njit
def project(verts,mat,org,zoom,width,height):
    out=np.empty_like(verts)
    for i in range(len(verts)):
        for k in range(3):
            e=verts[i,0]*mat[k,0]+verts[i,1]*mat[k,1]+verts[i,2]*mat[k,2]-org[k]
            out[i,k]=(e*zoom+(width-1)/2 if k==0 else -e*zoom+(height-1)/2 if k==1 else e)
    return out


@njit
def accumulate(v,n,light,depth,energy,zoom):
    h,w=depth.shape
    for i in range(len(v)):
        x,y,z=v[i]
        ix,iy=round(x),round(y)
        dot=n[i,0]*light[0]+n[i,1]*light[1]+n[i,2]*light[2]
        if dot<0. or ix<0 or ix>=w or iy<0 or iy>=h:continue
        shadow=depth[iy,ix]-z
        energy[i,1]+=dot
        if shadow>max(.050,.73/(zoom*max(.18,dot))):
            energy[i,0]+=dot*min(1.,(shadow-.025)*5.)/(1.+.011*shadow*shadow)


def occlusion(layers,num):
    """Cosine-weighted local occlusion using uniform Fibonacci light directions."""
    whole=join(layers)
    verts,norm,faces,_=whole
    energy=np.zeros((len(verts),2))
    origin=verts.mean(0)
    extent=2*np.linalg.norm(verts-origin,axis=1).max()+2
    resolution=980
    depth=np.empty((resolution,resolution),np.float32)
    dummy=np.zeros((1,1,4),np.uint8)
    attr=np.zeros((1,4),np.float32)
    for j in range(num):
        mat=camera(j*137.50776405,np.degrees(np.arcsin(2*(j+.5)/num-1)),0.)
        zoom=resolution/extent
        points=project(verts,mat,mat@origin,zoom,resolution,resolution)
        depth.fill(-1.e6)
        raster(points,faces,depth,attr,dummy,False)
        accumulate(points,norm,mat[2],depth,energy,zoom)
    occ=energy[:,0]/np.maximum(energy[:,1],1.e-12)
    for j in range(2):
        value=np.zeros_like(occ)
        count=np.zeros_like(occ)
        for i in (0,1,2):
            value+=np.bincount(faces[:,i],weights=occ[faces[:,(i+1)%3]],minlength=len(occ))
            count+=np.bincount(faces[:,i],minlength=len(occ))
        occ=.3*occ+.7*value/np.maximum(count,1.)
    return np.split(occ,np.cumsum([len(v) for v,n,f,c in layers])[:-1])


def colorize(layer,mat,depth,occ,kind,detail):
    _,n,_,rgb_=layer
    nrm=n@mat.T
    key=np.array([-.415,.600,.685])
    warm=np.maximum(nrm@vector(key),0.)
    fill=np.maximum(nrm@vector(np.array([.68,.06,.49])),0.)
    rim=np.maximum(nrm@vector(np.array([.34,.6,-.48])),0.)
    gloss=np.maximum(nrm@vector(key+[0.,0.,1.]),0.)**(36 if kind==2 else 22)
    if kind==2:
        lit=(.50+.52*warm+.092*fill+.20*rim+.06*nrm[:,2])*(1.-.49*occ)
        shine=.39*gloss+.145*rim**3
        alpha=np.ones_like(warm)
    else:
        lit=(.62+.39*warm+.076*fill+.13*rim+.046*nrm[:,2])*(1.-.50*occ)
        shine=.11*gloss+.08*rim**2
        alpha=np.full_like(warm,.46 if detail and kind==0 else 1.)
    result=rgb_*lit[:,None]
    result+=(255.-result)*shine[:,None]
    if kind==0:
        fog=np.clip(.18-depth*.012,.08,.48)
        result+=(255.-result)*fog[:,None]
    return np.column_stack([result,255.*alpha]).astype(np.float32)


def display(scene,params,width,height,quick=False):
    info,atoms,layers,occs=scene
    az,el,roll,detail,pad,sx,sy=params
    mat=camera(az,el,roll)
    pts=np.array([v for a in atoms.values() for v in a.values()])@mat.T
    if not detail:
        pts=np.vstack([v for v,n,f,c in layers])@mat.T
    center=.5*(pts.max(0)+pts.min(0))
    center[:2]+=[sx,sy]
    span=max(np.ptp(pts[:,0]),np.ptp(pts[:,1])*width/height)*pad
    zoom=width/span
    out=Image.new('RGBA',(width,height))
    for group,layer in enumerate(layers):
        verts,n,faces,c=layer
        points=project(verts,mat,center,zoom,width,height)
        depth=np.full((height,width),-1.e6,np.float32)
        target=np.zeros((height,width,4),dtype=np.uint8)
        attr=colorize(layer,mat,points[:,2],occs[group],group,detail)
        raster(points,faces,depth,attr,target,True)
        out.alpha_composite(Image.fromarray(target))
    anchor={'K285':'CB' if info['entry']=='2HYY' else 'NZ','V289':'CG2',
            'I293':'CD1','E292':'CD','STI':'C11','AY7':'C12','SKI':'C03'}
    def location(p):
        q=p@mat.T-center
        return [round(.5+q[0]/span,6),round(.5-q[1]*width/(span*height),6)]
    marks={k:{key:location(p) for key,p in a.items()} for k,a in atoms.items()}
    metadata=dict(info,span_A=span,camera_deg=[az,el,roll],
                  labels={k:a[anchor[k]] for k,a in marks.items()},atom_xy=marks)
    return out,metadata


def scene_for(path,detail,quick,sampling):
    source,backbone,atoms,el,bonds=read(path)
    source['highlighted_ribbon']=[279,293] if detail else source['region']
    layers=cartoons(source,backbone,quick)+[sticks(atoms,el,bonds,detail,quick)]
    shadows=occlusion(layers,sampling) if not quick else [np.zeros(len(v)) for v,n,f,c in layers]
    return source,atoms,layers,shadows


VIEWS = {
    '2hyy_detail':(-8,6,166,True,1.29,0,0),
    '2hyy_overview':(-8,6,146,False,1.06,0,0),
    '8ssn_overview':(163,52,-9,False,1.06,0,0)
}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--coords',type=Path,required=True)
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--view',choices=list(VIEWS)+['all'],default='all')
    ap.add_argument('--quick',action='store_true',help='Small preview without ambient occlusion')
    ap.add_argument('--sampling',type=int,default=112,help='Number of light directions')
    opt=ap.parse_args()
    opt.out.mkdir(parents=True,exist_ok=True)
    for name,params in VIEWS.items():
        if opt.view not in ('all',name):continue
        pdb=name[:4]
        detail=params[3]
        w,h=(2500,2000) if detail else (2300,2100)
        scene=scene_for(opt.coords/(pdb+'.cif'),detail,opt.quick,opt.sampling)
        if opt.quick:w,h=w//4,h//4
        im,metadata=display(scene,params,w*2,h*2,opt.quick)
        im=im.resize((w,h),Image.Resampling.LANCZOS)
        im.save(opt.out/(name+'.png'),dpi=(600,600))
        metadata.update(width=w,height=h)
        (opt.out/(name+'.json')).write_text(json.dumps(metadata,indent=2),encoding='utf8')
        print(name,metadata['labels'],flush=True)


if __name__=='__main__':
    main()
