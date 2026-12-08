"""[수치만] Recover the original vector path from Fig. 2 (T=0) for an external check."""
import csv
from math import sqrt
from pathlib import Path
from bisect import bisect_left
import pdfplumber
ROOT=Path(__file__).absolute().parent

def linear(x,y):
    a=sum(x)/len(x)
    b=sum(y)/len(y)
    slope=sum((v-a)*(u-b) for v,u in zip(x,y))/sum((v-a)**2 for v in x)
    return slope,b-a*slope

def main():
    with pdfplumber.open(ROOT/'paper-source.pdf') as doc:
        page=doc.pages[2]
        xt=[l['x0'] for l in page.lines if 95<l['x0']<180 and abs(l['x1']-l['x0'])<.01 and 163.60<l['top']<163.65]
        yt=[l['top'] for l in page.lines if abs(l['x0']-100.1522)<.002 and abs(l['x1']-104.5241)<.002 and 65<l['top']<166]
        ax,bx=linear(sorted(xt),[.8,.7,.6])
        ay,by=linear(sorted(yt,reverse=True),[0,.05,.1,.15,.2])
        paths=[c['pts'] for c in page.curves if c['stroking_color']==(.8,.47451,.654902) and c['x0']<200 and len(c['pts'])==88]
        assert len(xt)==3 and len(yt)==5 and len(paths)==1
        data=[(u,v,ax*u+bx,ay*v+by) for u,v in paths[0]]
    with (ROOT/'tap-curve.csv').open() as f:
        rate=sorted((float(row['depth']),float(row['Sigma_TAP'])) for row in csv.DictReader(f))
    with (ROOT/'figure2-check.csv').open('w') as f:
        c=csv.writer(f);c.writerow(['x_pt','y_pt','figure_depth','figure_complexity','eq_interp','figure_minus_eq_interp'])
        inside=[]
        for x,y,e,v in data:
            i=bisect_left(rate,(e,-1.))
            if 0<i<len(rate):
                e0,v0=rate[i-1];e1,v1=rate[i]
                interp=v0+(e-e0)/(e1-e0)*(v1-v0)
                inside.append(v-interp)
            else:interp=None
            c.writerow([x,y,e,v,interp,None if interp is None else v-interp])
    print('page',3,'ticks',sorted(xt),sorted(yt),'affine',ax,bx,ay,by)
    print('vertices',len(data),'inside',len(inside),'rms',sqrt(sum(v*v for v in inside)/len(inside)),'max_abs',max(map(abs,inside)))
    print('curve endpoints',data[0][2:],data[-1][2:])

if __name__=='__main__':main()
