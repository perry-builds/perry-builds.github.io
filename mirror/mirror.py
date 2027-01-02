#!/usr/bin/env python3
"""One mirror, five pictures at five distances. Needs numpy, scipy and pillow; takes a few minutes.
   python3 mirror.py          the egg that hatches, as pictures in hatching.png
   python3 mirror.py quick    smaller and rougher, under a minute
Light comes straight down on a surface h. The ray that hits at r lands at r + D * slope(r). The picture is where the rays pile up.
The loop compares the pile with the picture wanted at every distance, asks each ray which way it should have gone, and tilts the surface.
It starts from a crumpled surface on purpose: from a flat one it gets stuck. By Perry, perry-builds.github.io. Do what you like with it."""
import sys,time
import numpy as np
from scipy.fft import rfft2,irfft2,rfftfreq,fftfreq
from scipy.ndimage import gaussian_filter,map_coordinates
from PIL import Image,ImageDraw
class M:
    def __init__(s,N,S=2):
        s.N=N; s.S=S; n=N*S; s.n=n          # S rays per cell edge
        k=(np.arange(n)+.5)/S-.5; s.Y,s.X=np.meshgrid(k,k,indexing='ij')
        ky=2*np.pi*fftfreq(N)[:,None]; kx=2*np.pi*rfftfreq(N)[None]; s.ky=ky; s.kx=kx; s.k2=ky**2+kx**2
    def grad(s,h):
        H=rfft2(h); return irfft2(1j*s.kx*H,(s.N,s.N)),irfft2(1j*s.ky*H,(s.N,s.N))
    def up(s,a): return map_coordinates(a,[s.Y,s.X],order=1,mode='wrap')
    def land(s,h,D):
        gx,gy=s.grad(h); return s.X+D*s.up(gx),s.Y+D*s.up(gy)
    def splat(s,x,y):
        N=s.N; xi=np.floor(x).astype(int); yi=np.floor(y).astype(int); fx=x-xi; fy=y-yi; I=np.zeros(N*N)
        for a in(0,1):
            for b in(0,1):
                w=(fx if a else 1-fx)*(fy if b else 1-fy)
                I+=np.bincount((((yi+b)%N)*N+(xi+a)%N).ravel(),w.ravel(),N*N)
        return I.reshape(N,N)/s.S**2
    def image(s,h,D,blur=0):
        I=s.splat(*s.land(h,D)); return gaussian_filter(I,blur,mode='wrap') if blur else I
    def poisson(s,T,D):
        "height whose first-order picture at distance D is T (mean 1): I = 1 - D lap h"
        R=rfft2(T-1); k=s.k2.copy(); k[0,0]=1; H=R/(D*k); H[0,0]=0; return irfft2(H,(s.N,s.N))
def score(I,T): return np.corrcoef(I.ravel(),T.ravel())[0,1]

def norm(a,lo=.45): a=a/a.max(); a=lo+(1-lo)*a; return a/a.mean()
def cv(N): im=Image.new('L',(N*4,N*4),0); return im,ImageDraw.Draw(im),N*4
def fin(im,N,b=1.0): return gaussian_filter(np.asarray(im.resize((N,N),Image.LANCZOS),float),b,mode='wrap')
def egg(N):
    im,d,n=cv(N); pts=[]
    for t in np.linspace(0,2*np.pi,400): pts.append((n*(.5+.21*np.cos(t)*(1+.18*np.sin(t))),n*(.52-.28*np.sin(t)*-1)))
    d.polygon(pts,fill=255); return fin(im,N)
def bird(N):
    im,d,n=cv(N); p=lambda *q:[(n*x,n*y) for x,y in q]
    d.ellipse(p((.33,.42),(.67,.68)),fill=255); d.ellipse(p((.57,.28),(.75,.46)),fill=255)
    d.polygon(p((.73,.34),(.86,.385),(.73,.41)),fill=255); d.polygon(p((.37,.5),(.12,.40),(.16,.55),(.36,.62)),fill=255)
    d.polygon(p((.42,.50),(.30,.20),(.60,.46)),fill=255)
    for x in(.46,.55): d.line(p((x,.66),(x,.82)),fill=255,width=int(n*.02)); d.line(p((x-.03,.82),(x+.06,.82)),fill=255,width=int(n*.02))
    d.ellipse(p((.665,.335),(.695,.365)),fill=0); return fin(im,N)
def save(rows,fn,s=2):
    r=[np.hstack([np.pad(np.clip(a,0,1),4,constant_values=1) for a in row]) for row in rows]
    a=np.vstack(r); Image.fromarray((a*255).astype('uint8')).resize((a.shape[1]*s,a.shape[0]*s),Image.LANCZOS).save(fn)

def solve(m,Ts,Ds,u0=None,iters=600,sig=(8,1),lr=.02,seed=0,noise=0.,tmax=900,log=0):
    N=m.N; rng=np.random.default_rng(seed); D0=max(map(abs,Ds)); k2=m.k2.copy(); k2[0,0]=1
    def h_of(u): H=rfft2(u)/(D0*k2); H[0,0]=0; return irfft2(H,(N,N))
    u=np.zeros((N,N)) if u0 is None else u0.copy()
    if noise: u+=noise*gaussian_filter(rng.standard_normal((N,N)),1.5,mode='wrap')*5
    a=np.zeros_like(u); b=np.zeros_like(u); t0=time.time()
    down=lambda g: np.bincount(((np.round(m.Y).astype(int)%N)*N+np.round(m.X).astype(int)%N).ravel(),g.ravel(),N*N).reshape(N,N)/m.S**2
    for it in range(iters):
        f=it/(iters-1); s=sig[0]*(sig[1]/sig[0])**min(1,f/.7); h=h_of(u); gx,gy=m.grad(h); ux,uy=m.up(gx),m.up(gy); dx=dy=0; L=[]
        for T,D in zip(Ts,Ds):
            x,y=m.X+D*ux,m.Y+D*uy; R=m.splat(x,y)-T; w=np.exp(-s*s*m.k2)   # blur twice
            Q=rfft2(R)*w; L.append((R*irfft2(Q,(N,N))).mean()/((T-1)**2).mean())
            qx,qy=irfft2(1j*m.kx*Q,(N,N)),irfft2(1j*m.ky*Q,(N,N))
            dx=dx+D*map_coordinates(qx,[y,x],order=1,mode='wrap'); dy=dy+D*map_coordinates(qy,[y,x],order=1,mode='wrap')
        gh=-(irfft2(1j*m.kx*rfft2(down(dx))+1j*m.ky*rfft2(down(dy)),(N,N)))
        G=rfft2(gh)/(D0*k2); G[0,0]=0; g=irfft2(G,(N,N))
        a=.9*a+.1*g; b=.99*b+.01*(g*g).mean(); st=lr*(1 if f<.7 else (1-f)/.3+.05)
        u-=st*(a/(1-.9**(it+1)))/np.sqrt(b/(1-.99**(it+1))+1e-30)
        if log and it%log==0: print(it,round(s,2),[round(v,4) for v in L],round(time.time()-t0,1),flush=True)
        if time.time()-t0>tmax: break
    return h_of(u),u

def frames(N):
    def eggpts(n): return [(n*(.5+.21*np.cos(t)*(1+.18*np.sin(t))),n*(.52+.28*np.sin(t))) for t in np.linspace(0,2*np.pi,400)]
    zz=[(.24,.47),(.32,.53),(.38,.45),(.45,.54),(.51,.45),(.58,.54),(.64,.45),(.70,.53),(.78,.47)]
    out=[norm(egg(N))]
    im,d,n=cv(N); d.polygon(eggpts(n),fill=255); d.line([(n*x,n*y) for x,y in zz],fill=0,width=int(n*.022)); out.append(norm(fin(im,N)))
    im,d,n=cv(N); p=lambda *q:[(n*x,n*y) for x,y in q]          # chick looking out of the lower shell
    d.polygon(eggpts(n),fill=255); d.rectangle(p((0,0),(1,.50)),fill=0); d.polygon(p((0,.3),*[(x,y+.04) for x,y in zz],(1,.3)),fill=0)
    d.ellipse(p((.36,.25),(.62,.50)),fill=255); d.polygon(p((.60,.33),(.72,.375),(.60,.42)),fill=255); d.ellipse(p((.525,.325),(.56,.36)),fill=0); out.append(norm(fin(im,N)))
    out.append(norm(bird(N)))
    im,d,n=cv(N); d.polygon(p((.30,.50),(.50,.43),(.70,.46),(.90,.42),(.76,.53),(.58,.60),(.40,.58),(.10,.64)),fill=255)   # away
    d.polygon(p((.44,.50),(.26,.16),(.62,.47)),fill=255); d.polygon(p((.52,.48),(.52,.12),(.68,.48)),fill=255); out.append(norm(fin(im,N)))
    return out

if __name__=='__main__':
    quick='quick' in sys.argv; N=128 if quick else 256; m=M(N,2); D=1000*N/160; far=[D,1.5*D,2*D,2.5*D,3*D]
    want=[gaussian_filter(t,1.2,mode='wrap') for t in frames(N)]
    h,_=solve(m,want,far,iters=400 if quick else 1500,sig=(12*N/256,1.3),noise=12,lr=.06,seed=1,log=100)
    seen=[m.image(h,d,1.2) for d in far]
    print('likeness to the picture wanted, 1 is perfect:',[round(float(score(i,t)),3) for i,t in zip(seen,want)])
    save([[(h-h.min())/np.ptp(h)]+[i/2.5 for i in seen]],'hatching.png',1)
