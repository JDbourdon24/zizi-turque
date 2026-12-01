import numpy as np, json
from PIL import Image
from scipy.ndimage import map_coordinates, gaussian_filter1d, gaussian_filter
from scipy.signal import find_peaks
from scipy.optimize import brentq
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
dx=10.0; g=9.81
def fft_tile(path):
    img=np.load(path).astype(float) if path.endswith('.npy') else np.array(Image.open(path).convert('L'),dtype=float)
    data=np.flipud(img)            # row 0 = south so +y = north (matches origin='lower')
    Ny,Nx=data.shape
    data=data-gaussian_filter(data,20)   # remove large-scale brightness gradients (> ~1 km)
    d=(data-data.mean())*np.outer(np.hanning(Ny),np.hanning(Nx))
    S=np.abs(np.fft.fftshift(np.fft.fft2(d)))**2
    kx=np.fft.fftshift(np.fft.fftfreq(Nx,dx))*2*np.pi; ky=np.fft.fftshift(np.fft.fftfreq(Ny,dx))*2*np.pi
    KX,KY=np.meshgrid(kx,ky); K=np.hypot(KX,KY); S[(K<2*np.pi/400)|(K>2*np.pi/50)]=0   # swell band 50-400 m (T<=16 s)
    i=np.unravel_index(S.argmax(),S.shape); kp=K[i]
    th_math=np.degrees(np.arctan2(KY[i],KX[i]))%360
    th1=(270-th_math)%360
    # energy-weighted refinement over the 3x3 neighbourhood of the peak (sub-bin estimate)
    sl=(slice(i[0]-1,i[0]+2),slice(i[1]-1,i[1]+2)); w=S[sl]
    kref=np.sum(K[sl]*w)/w.sum()
    return dict(img=img,data=data,S=S,KX=KX,KY=KY,kp=kp,lam=2*np.pi/kp,lam_ref=2*np.pi/kref,th=[th1,(th1+180)%360],peak=(KX[i],KY[i]),dk=2*np.pi/(Nx*dx))
def transect(data,prop_from_deg,L=1800,ns=1801):
    # unit vector of propagation (towards), x=east, y=north, in pixel coordinates of data (row0=south)
    to=np.radians((prop_from_deg+180)%360); ux,uy=np.sin(to),np.cos(to)
    s=np.linspace(-L/2,L/2,ns); cx,cy=data.shape[1]/2,data.shape[0]/2
    xs=cx+s*ux/dx; ys=cy+s*uy/dx
    # average 5 parallel lines (+-40 m) to beat speckle
    profs=[]
    for o in np.linspace(-40,40,5):
        px,py=-uy,ux
        profs.append(map_coordinates(gaussian_filter(data,1.0),[ys+o*py/dx,xs+o*px/dx],order=1))
    prof=gaussian_filter1d(np.mean(profs,axis=0),3)
    return s,prof,(xs,ys)
def lam_theory(T,h):
    w=2*np.pi/T; k=brentq(lambda k:w**2-g*k*np.tanh(k*h),1e-5,10); return 2*np.pi/k, 2*np.pi/(w**2/g)
# run from the folder holding meta.json and tileA_B08.npy / tileB_B08.npy
meta=json.load(open("meta.json"))
res={}
fig,ax=plt.subplots(2,3,figsize=(16,10.4))
for r,key in enumerate(["A","B"]):
    m=meta[key]; f=fft_tile(f"tile{key}_B08.npy")
    # pick the 180-ambiguous direction arriving from the open sea (westerly / southerly sector)
    th=min(f["th"],key=lambda t:abs(((t-m["dir_hint"]+180)%360)-180))
    s,prof,(xs,ys)=transect(f["data"],th)
    pk,_=find_peaks(prof,distance=int(0.6*f["lam"]/(1800/1800)),prominence=np.std(prof)*0.3)
    lam_man=(s[pk[-1]]-s[pk[0]])/(len(pk)-1)
    lt,l0=lam_theory(m["Tp"],m["h"])
    res[key]=dict(h=m["h"],Tp=m["Tp"],Hs=m["Hs"],dir_model=m["dir"],lam_theory=lt,lam_deep=l0,lam_manual=lam_man,n_crests=int(len(pk)),
                  lam_fft=f["lam"],lam_fft_ref=f["lam_ref"],dk_lam=(f["lam"]**2)*f["dk"]/(2*np.pi),dir_fft=th)
    Lkm=f["img"].shape[1]*dx/1000
    a0=ax[r,0]; v=np.percentile(f["img"],(1,99)); a0.imshow(f["img"],cmap="bone",vmin=v[0],vmax=v[1],extent=[0,Lkm,0,Lkm])
    # transect drawn on true-colour image (data row0=south, imshow default row0 top -> with extent, y = row*dx from bottom for flipped data)
    a0.plot(xs*dx/1000,ys*dx/1000,'-',color='orange',lw=1.2)
    a0.plot(xs[pk]*dx/1000,ys[pk]*dx/1000,'o',ms=4,mfc='none',mec='red')
    a0.set_title(f"({'ab'[r]}1) Tile {key} – Sentinel-2 B08 (NIR, contrast-stretched)\n{m['label']}",loc='left',fontsize=10,fontweight='bold')
    a0.set_xlabel("x (east) [km]"); a0.set_ylabel("y (north) [km]")
    a1=ax[r,1]; a1.plot(s,prof,'k',lw=1); a1.plot(s[pk],prof[pk],'rv')
    a1.set_title(f"({'ab'[r]}2) Transect along {th:.0f}° → {len(pk)} crests, λ≈{lam_man:.0f} m",loc='left',fontsize=10,fontweight='bold')
    a1.set_xlabel("distance along propagation [m]"); a1.set_ylabel("B08 reflectance DN (smoothed)")
    a2=ax[r,2]; ls=np.log10(f["S"]+1e-6); vmax=ls.max(); 
    pc=a2.pcolormesh(f["KX"],f["KY"],ls,cmap='viridis',shading='auto',vmin=vmax-4,vmax=vmax)
    pk_=np.array(f["peak"]); pk_ = pk_ if abs(((270-np.degrees(np.arctan2(pk_[1],pk_[0])))%360-th+180)%360-180)<90 else -pk_
    a2.plot(*pk_,'r*',ms=13,mec='w',label=f"peak: λ_FFT={f['lam']:.0f} m, θ={th:.0f}° (coming from)")
    a2.plot(-pk_[0],-pk_[1],'o',color='orange',ms=6,mec='w',label="180° ambiguous peak")
    for lam_c in [100,200,300]:
        c=plt.Circle((0,0),2*np.pi/lam_c,fill=False,color='w',ls=':',lw=.7); a2.add_patch(c); a2.text(0,2*np.pi/lam_c,f"{lam_c} m",color='w',fontsize=7)
    a2.set_xlim(-.08,.08); a2.set_ylim(-.08,.08); a2.set_aspect('equal')
    a2.set_title(f"({'ab'[r]}3) 2D spectrum E(kx,ky), Tile {key}",loc='left',fontsize=10,fontweight='bold')
    a2.set_xlabel("kx [rad/m]"); a2.set_ylabel("ky [rad/m]"); a2.legend(fontsize=8,loc='lower left')
    fig.colorbar(pc,ax=a2,fraction=.046,pad=.03,label="log10 power")
plt.tight_layout(); plt.savefig("fig_tiles_spectra.png",dpi=200,bbox_inches='tight')
json.dump(res,open("results.json","w"),indent=1,default=float)
for k,v in res.items(): print(k,{a:(round(b,1) if isinstance(b,float) else b) for a,b in v.items()})
