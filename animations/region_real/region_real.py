import os, numpy as np, matplotlib, io
matplotlib.use("Agg")
os.makedirs("figures",exist_ok=True)

from matplotlib import gridspec
import matplotlib.pyplot as plt
plt.rcParams["font.family"]="DejaVu Sans"; plt.rcParams["axes.unicode_minus"]=True
from PIL import Image

z=np.load("data/H_all.npz",allow_pickle=True); H=z["H"]; POS=z["POS"]; supcol=z["supcol"].astype(str)
POPS=["AFR","EUR","SAS","EAS"]
M={p:H[:,supcol==p].astype(np.float32) for p in POPS}
V=np.array([[0,0,1.0],[0,0.95,-0.34],[-0.82,-0.47,-0.34],[0.82,-0.47,-0.34]],float); LAB=["AB","Ab","aB","ab"]
def to3d(p): return np.asarray(p)@V
def tab(ha,hb):
    pA=ha.mean(); pB=hb.mean(); x11=float((ha*hb).mean())
    return np.array([x11,pA-x11,pB-x11,1-pA-pB+x11]),pA,pB
def stats(x):
    pA=x[0]+x[1]; pB=x[0]+x[2]; D=x[0]-pA*pB
    r2=min(D*D/max(pA*(1-pA)*pB*(1-pB),1e-12),1.0)
    Dmax=min(pA*(1-pB),(1-pA)*pB) if D>0 else min(pA*pB,(1-pA)*(1-pB))
    return r2,(abs(D)/Dmax if Dmax>1e-12 else 0.0)
def ok(a,j):
    for P in POPS:
        ha,hb=M[P][a],M[P][j]
        if not(0.12<ha.mean()<0.88 and 0.12<hb.mean()<0.88): return False
        t,_,_=tab(ha,hb); 
        if t.min()<1e-6: return False
    return True

nsnp=H.shape[0]; rng=np.random.default_rng(11); best=None
for a in rng.choice(nsnp,500,replace=False):
    nb=[j for j in range(max(0,a-300),min(nsnp,a+300)) if j!=a and abs(POS[j]-POS[a])<150_000]
    for j in rng.permutation(nb)[:40]:
        if not ok(a,j): continue
        dps=[stats(tab(M[P][a],M[P][j])[0])[0:2] for P in POPS]  # (r2,Dp) per pop
        Dp=[d for _,d in dps]; rng_=max(Dp)-min(Dp)
        if max(Dp)>0.6 and (best is None or rng_>best[2]): best=(a,j,rng_)
a,j,_=best
print("headline anchor %.3fMb  neighbour %.3fMb"%(POS[a]/1e6,POS[j]/1e6))
tabs=[tab(M[P][a],M[P][j])[0] for P in POPS]
RD=[stats(t) for t in tabs]; print("per-pop (r2,|D'|):",{POPS[k]:(round(RD[k][0],2),round(RD[k][1],2)) for k in range(4)})
# context neighbours
ctx=[k for k in [jj for jj in range(max(0,a-300),min(nsnp,a+300)) if jj!=a and abs(POS[jj]-POS[a])<150_000] if ok(a,k)]
ctx=list(rng.permutation(ctx))[:6]
ctabs=[[tab(M[P][a],M[P][c])[0] for P in POPS] for c in ctx]

K=18
def seg(ts):  # interpolate list of tables across pops
    out=[]
    for s in range(3):
        for f in range(K):
            w=f/K; out.append(ts[s]*(1-w)+ts[s+1]*w)
    out.append(ts[3]); return out
HL=seg(tabs); CT=[seg(ct) for ct in ctabs]
r2hl=[stats(x)[0] for x in HL]; dphl=[stats(x)[1] for x in HL]
P3=to3d(HL); CTP=[to3d(c) for c in CT]
realr2=[RD[k][0] for k in range(4)]; reald=[RD[k][1] for k in range(4)]
cmap=plt.cm.viridis

def frame(i):
    frac=i/K
    fig=plt.figure(figsize=(11,5.8)); fig.patch.set_facecolor("white")
    gs=gridspec.GridSpec(3,2,width_ratios=[1.45,1],height_ratios=[0.16,1,1],hspace=0.45,wspace=0.3)
    axr=fig.add_subplot(gs[0,:]); axr.set_xlim(0,3); axr.set_ylim(0,1); axr.axis("off")
    axr.plot([0,3],[0.5,0.5],color="0.8",lw=3,zorder=0)
    for k,p in enumerate(POPS): axr.text(k,0.85,p,ha="center",fontsize=10,fontweight="bold")
    axr.scatter([frac],[0.5],s=160,color=cmap(frac/3),ec="white",zorder=3)
    axr.set_title("Region axis (1000G): carrier-set point of one locus pair moves  AFR → EUR → SAS → EAS",fontsize=11)
    ax=fig.add_subplot(gs[1:,0],projection="3d")
    for u in range(4):
        for v in range(u+1,4): ax.plot(*zip(V[u],V[v]),color="0.75",lw=1,alpha=0.5,zorder=0)
        ax.text(*(V[u]*1.13),LAB[u],fontsize=12,fontweight="bold",ha="center",va="center")
    for cp in CTP: ax.scatter(*cp[i],color="0.6",s=18,alpha=0.5,zorder=2)
    lo=max(0,i-14); ax.scatter(P3[lo:i+1,0],P3[lo:i+1,1],P3[lo:i+1,2],color=cmap(frac/3),s=8,alpha=0.2)
    ax.scatter(*P3[i],color=cmap(frac/3),s=120,ec="white",lw=1.3,zorder=5)
    ax.set_box_aspect((1,1,1)); ax.view_init(elev=17,azim=-66); ax.set_axis_off()
    for pn in (ax.xaxis,ax.yaxis,ax.zaxis): pn.pane.set_alpha(0)
    a1=fig.add_subplot(gs[1,1])
    a1.plot(range(4),realr2,"o-",color="0.5",ms=8); 
    for k,p in enumerate(POPS): a1.annotate(p,(k,realr2[k]),fontsize=7,xytext=(0,7),textcoords="offset points",ha="center")
    a1.axvline(frac,color=cmap(frac/3),lw=2); a1.scatter([frac],[r2hl[i]],s=70,color=cmap(frac/3),zorder=5,ec="white")
    a1.set_xlim(-0.2,3.2); a1.set_ylim(0,1.02); a1.set_ylabel("r²"); a1.set_xticks([])
    a2=fig.add_subplot(gs[2,1])
    a2.plot(range(4),reald,"o-",color="0.5",ms=8)
    a2.axvline(frac,color=cmap(frac/3),lw=2); a2.scatter([frac],[dphl[i]],s=70,color=cmap(frac/3),zorder=5,ec="white")
    a2.set_xlim(-0.2,3.2); a2.set_ylim(0,1.02); a2.set_ylabel("|D'|"); a2.set_xticks(range(4)); a2.set_xticklabels(POPS,fontsize=8)
    buf=io.BytesIO(); fig.savefig(buf,format="png",dpi=100,facecolor="white",bbox_inches="tight"); plt.close(fig)
    buf.seek(0); return Image.open(buf).convert("RGB")

N=len(HL); frames=[frame(i) for i in range(N)]+[frame(N-1)]*8
frames[0].save("figures/region_real.gif",save_all=True,append_images=frames[1:],duration=95,loop=0,disposal=2)
print("saved region_real.gif frames",len(frames))
