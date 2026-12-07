"""Extract and cross-check Fig. 10 of Alonso-Álvarez et al., arXiv:2311.06341v2."""
import argparse
import csv
import hashlib
from pathlib import Path

import fitz

PANELS = {
    'I': ('benchmark1.pdf','5765590c9b8dc808870b48201bc21c6d6cc6a4cc7b1b3f378cec860805b5d846',
          (938,966,560,700),967,932,[(5,.001),(4,.01),(3,.05),(2,.1),(1,.2)],927),
    'II': ('benchmark2.pdf','21c95c76c0e3b122c8bc9243c9157936f240c7f63dacbee41723bf1ffecde7de',
           (816,836,600,700),839,812,[(3,.001),(2,.01),(1,.05)],807),
}


def determinant(u,v):
    return u.x*v.y-u.y*v.x


def crosses(p,q,a,b):
    v,w = q-p,b-a
    det = determinant(v,w)
    if abs(det)>1e-10:
        t = determinant(a-p,w)/det
        u = determinant(a-p,v)/det
        if 0<=t<=1 and 0<=u<=1:
            return p+v*t


def inside(p, polygon):
    hit = False
    for a,b in zip(polygon,polygon[1:]+polygon[:1]):
        if (a.y>p.y)!=(b.y>p.y) and p.x < a.x+(b.x-a.x)*(p.y-a.y)/(b.y-a.y):
            hit = not hit
    return hit


def clipped(p,q,rect):
    # Limit the parameter interval of p + t(q-p) to the four frame boundaries.
    lo,hi = 0.,1.
    for a,b,low,high in [(p.x,q.x,rect.x0,rect.x1),(p.y,q.y,rect.y0,rect.y1)]:
        if b==a:
            if not low<=a<=high:
                return
        else:
            t,u=sorted([(low-a)/(b-a),(high-a)/(b-a)])
            lo,hi=max(lo,t),min(hi,u)
    if hi>lo:
        return p+(q-p)*lo, p+(q-p)*hi


def extract(folder, dest):
    dest.mkdir(parents=True,exist_ok=True)
    segments,points,bench=[],[],[]
    frames={}
    for panel,(file,sha,xticks,yi,frame_index,greens,black_start) in PANELS.items():
        pdf=folder/file
        if hashlib.sha256(pdf.read_bytes()).hexdigest()!=sha:
            raise ValueError(f'Unexpected source PDF: {file}')
        with fitz.open(pdf) as doc:
            paths=doc[0].get_drawings()
        i,j,xlo,xhi=xticks
        x0,x1=[paths[n]['rect'].x0 for n in (i,j)]
        y0,y1=[paths[n]['rect'].y0 for n in (yi,yi+4)]
        def phys(p):
            return ((p.x-x0)/(x1-x0)*(xhi-xlo)+xlo,
                    (p.y-y0)/(y1-y0)*200+50)
        bottom,side = (paths[n]['rect'] for n in (frame_index,frame_index+1))
        frame = fitz.Rect(bottom.x0,side.y0,bottom.x1,side.y1)
        frames[panel]=[phys(frame.tl)[0],phys(frame.br)[0]]
        masks=[]
        for path in paths:
            color=tuple(round(c,2) for c in (path['fill'] or []))
            if color in ((1.,.85,.85),(.9,.9,.9)):
                vertices=[]
                for kind,*args in path['items']:
                    if kind=='l':
                        vertices.extend(args if not vertices else [args[1]])
                    elif kind in ('qu','re'):
                        quad=args[0]
                        vertices=([quad.ul,quad.ur,quad.lr,quad.ll] if kind=='qu' else
                                  [quad.tl,quad.tr,quad.br,quad.bl])
                    else:
                        raise ValueError(kind)
                masks.append(('cmb' if color[0]==1 else 'lambda1',path['rect'],vertices))
        def mask(p):
            return '+'.join(sorted({name for name,r,poly in masks if p in r and inside(p,poly)})) or 'unshaded'
        groups={'r_min':greens,'delta_neff':[(black_start-i,v) for i,v in enumerate((.1,.2,.3))]}
        lines={}
        for family,strokes in groups.items():
            for idx,level in strokes:
                lines[family,level]=[]
                for n,(kind,p,q) in enumerate(paths[idx]['items']):
                    assert kind=='l'
                    edge=clipped(p,q,frame)
                    if edge:
                        a,b=edge
                        lines[family,level].append(edge)
                        segments.append((panel,family,level,n,*phys(a),*phys(b)))
        # Classify the nearest labelled bands at T_A,R = 150 MeV, Delta N = 0.2.
        y150=(y0+y1)/2.
        hleft,hright=fitz.Point(frame.x0,y150),fitz.Point(frame.x1,y150)
        def at_150(edges):
            return [point for a,b in edges if (point:=crosses(a,b,hleft,hright)) is not None]
        for point in at_150(lines['delta_neff',.2]):
            horizontal=sorted((p.x,r) for _,r in greens for p in at_150(lines['r_min',r]))
            left=[r for x,r in horizontal if x<point.x];right=[r for x,r in horizontal if x>point.x]
            if left and right:
                bench.append((panel,.2,*phys(point),left[-1],right[0],mask(point)))
        for _,r in greens:
            for d in (.1,.2,.3):
                for a,b in lines['r_min',r]:
                    for u,v in lines['delta_neff',d]:
                        p=crosses(a,b,u,v)
                        if p is not None:
                            m,t=phys(p)
                            points.append((panel,d,r,m,t,mask(p),t/4400))
    def write(name,fields,rows):
        with (dest/name).open('w',newline='') as stream:
            out=csv.writer(stream,lineterminator='\n');out.writerow(fields);out.writerows(rows)
    write('figure10_segments.csv',('panel','curve','level','segment','m0_GeV','T0_MeV','m1_GeV','T1_MeV'),segments)
    write('figure10_crossings.csv',('panel','delta_neff','r_min','m_N1_GeV','T_AR_MeV','published_fill','T_AR_over_4p4GeV'),points)
    write('figure10_same_point.csv',('panel','delta_neff','m_GeV','T_MeV','r_low','r_high','published_fill'),bench)
    # Verify the overlap of the two independently calibrated black curve families.
    checks=[]
    for level in (.1,.2,.3):
        for t in (50.,75.,100.,125.,150.,175.,200.,225.):
            ms={}
            for panel in PANELS:
                ms[panel]=sorted(m+(n-m)*(t-a)/(b-a) for p,f,l,_,m,a,n,b in segments
                                 if (p,f,l)==(panel,'delta_neff',level) and min(a,b)<=t<max(a,b))
            lo=max(bounds[0] for bounds in frames.values()); hi=min(bounds[1] for bounds in frames.values())
            l,r=([x for x in ms[p] if lo<x<hi] for p in PANELS)
            if l and len(l)==len(r):
                checks.extend((level,t,m,n,n-m) for m,n in zip(l,r))
    assert checks and max(abs(row[-1]) for row in checks)<0.02
    write('figure10_overlap.csv',('delta_neff','T_AR_MeV','m_I_GeV','m_II_GeV','II_minus_I_GeV'),checks)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source',type=Path);parser.add_argument('output',type=Path)
    args=parser.parse_args();extract(args.source,args.output)
