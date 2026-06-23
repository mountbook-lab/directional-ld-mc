import os, numpy as np, matplotlib, io
matplotlib.use("Agg")
os.makedirs("figures",exist_ok=True)

from matplotlib import gridspec
import matplotlib.pyplot as plt
plt.rcParams["font.family"]="DejaVu Sans"; plt.rcParams["axes.unicode_minus"]=True
from PIL import Image
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "empirical_1000g"))
from mc_common import V,LAB,to3d,quants,g2_step  # shared LD/simplex core (single source)

z=np.load("data/H_all.npz",allow_pickle=True); H=z["H"]; POS=z["POS"]; supcol=z["supcol"].astype(str)
POPS=["AFR","EUR","SAS","EAS"]; M={p:H[:,supcol==p].astype(np.float32) for p in POPS}
def tab(P,a,j):
    ha,hb=M[P][a],M[P][j]; pA=ha.mean(); pB=hb.mean(); x11=float((ha*hb).mean())
    return np.array([x11,pA-x11,pB-x11,1-pA-pB+x11]),pA,pB
def okpair(a,j):
    for P in POPS:
        t,pA,pB=tab(P,a,j)
        if t.min()<1e-6 or not(0.12<pA<0.88 and 0.12<pB<0.88): return False
    return True
nsnp=H.shape[0]; rng=np.random.default_rng(11); best=None
for a in rng.choice(nsnp,500,replace=False):
    nb=[j for j in range(max(0,a-300),min(nsnp,a+300)) if j!=a and abs(POS[j]-POS[a])<150_000]
    for j in rng.permutation(nb)[:40]:
        if not okpair(a,j): continue
        dp=[quants(tab(P,a,j)[0])["Dp"] for P in POPS]; r=max(dp)-min(dp)
        if max(dp)>0.6 and (best is None or r>best[2]): best=(a,j,r)
a,j,_=best
tabs=[tab(P,a,j)[0] for P in POPS]; Q=[quants(t) for t in tabs]
Creal=[q["C"] for q in Q]; g2,bnd=g2_step(Creal)
print("pair %.3f/%.3fMb"%(POS[a]/1e6,POS[j]/1e6))
for k,P in enumerate(POPS): print(P,{kk:round(Q[k][kk],2) for kk in ["r2","Dp","M","C","PBA","PAB"]})
print("gashon G2(C over regions)=%.2f boundary~%s|%s"%(g2,POPS[bnd-1],POPS[bnd]))

K=16
def seg(ts):
    out=[]
    for s in range(3):
        for f in range(K): w=f/K; out.append(ts[s]*(1-w)+ts[s+1]*w)
    out.append(ts[3]); return out
HL=seg(tabs); QH=[quants(x) for x in HL]; P3=to3d(HL)
def col(k): return np.array([q[k] for q in QH])
r2_,Dp_,BA_,AB_,Mv_,C_,De_=col("r2"),col("Dp"),col("PBA"),col("PAB"),col("M"),col("C"),col("Delta")
rr2=[q["r2"] for q in Q]; rDp=[q["Dp"] for q in Q]; rBA=[q["PBA"] for q in Q]; rAB=[q["PAB"] for q in Q]
rM=[q["M"] for q in Q]; rC=[q["C"] for q in Q]; rDe=[q["Delta"] for q in Q]
RX=[0,1,2,3]; CL="#6a51a3"; RED="#d1495b"; BLU="#4f86c6"
def frame(i):
    frac=i/K
    fig=plt.figure(figsize=(13.2,7)); fig.patch.set_facecolor("white")
    gs=gridspec.GridSpec(4,3,width_ratios=[1.5,1,1],hspace=0.6,wspace=0.34)
    ax=fig.add_subplot(gs[:,0],projection="3d")
    for u in range(4):
        for v in range(u+1,4): ax.plot(*zip(V[u],V[v]),color="0.75",lw=1,alpha=0.5)
        ax.text(*(V[u]*1.13),LAB[u],fontsize=11,fontweight="bold",ha="center",va="center")
    lo=max(0,i-12); ax.scatter(P3[lo:i+1,0],P3[lo:i+1,1],P3[lo:i+1,2],color=CL,s=6,alpha=0.2)
    pc=RED if C_[i]>=0 else BLU
    ax.scatter(*P3[i],color=pc,s=110,ec="white",lw=1.3,zorder=6)
    ax.set_box_aspect((1,1,1)); ax.view_init(elev=17,azim=-66); ax.set_axis_off()
    for pn in (ax.xaxis,ax.yaxis,ax.zaxis): pn.pane.set_alpha(0)
    reg=POPS[min(3,int(round(frac)))]
    ax.set_title(f"real data, region axis   {reg}   (point colour = sign of C)",fontsize=10)
    def base(g,ttl):
        a_=fig.add_subplot(g); a_.axvline(frac,color=CL,lw=2,alpha=0.6); a_.set_xlim(-0.15,3.15)
        a_.set_title(ttl,fontsize=9); return a_
    a=base(gs[0:2,1],"r² (●) · |D'| (▲)")
    a.plot(RX,rr2,"o-",color="0.55",ms=6); a.plot(RX,rDp,"^--",color="0.55",ms=6)
    a.scatter([frac],[r2_[i]],s=55,color=CL,zorder=5,ec="white"); a.scatter([frac],[Dp_[i]],s=55,color=CL,marker="^",zorder=5,ec="white")
    a.set_ylim(0,1.03); a.set_xticks(RX); a.set_xticklabels(POPS,fontsize=7)
    b=base(gs[0:2,2],"P(B|A) (solid) / P(A|B) (dashed)")
    b.plot(RX,rBA,"o-",color="#1b7837",ms=6); b.plot(RX,rAB,"s--",color="#1b7837",ms=5)
    b.fill_between(RX,rBA,rAB,color="#1b7837",alpha=0.12)
    b.scatter([frac],[BA_[i]],s=55,color=CL,zorder=5,ec="white")
    b.set_ylim(0,1.03); b.set_xticks(RX); b.set_xticklabels(POPS,fontsize=7)
    c=base(gs[2:4,1],"Δ = M (grey) + C (band)")
    c.plot(RX,rM,"o-",color="0.45",ms=6,label="M"); c.plot(RX,rDe,"o-",color="k",ms=5,label="Δ")
    c.fill_between(RX,rM,rDe,where=np.array(rC)>=0,color=RED,alpha=0.4)
    c.fill_between(RX,rM,rDe,where=np.array(rC)<0,color=BLU,alpha=0.4)
    c.axhline(0,color="0.8",lw=0.8); c.set_ylim(-1.05,1.05); c.set_xticks(RX); c.set_xticklabels(POPS,fontsize=7); c.legend(fontsize=6)
    d=base(gs[2:4,2],f"C and gashon   G2={g2:.2f} (boundary {POPS[bnd-1]}|{POPS[bnd]})")
    d.plot(RX,rC,"o-",color=CL,ms=6); d.axhline(0,color="0.8",lw=0.8)
    d.axvline(bnd-0.5,color=RED,ls=":",lw=1.5)
    d.scatter([frac],[C_[i]],s=55,color=CL,zorder=5,ec="white")
    d.set_ylim(-1.05,1.05); d.set_xticks(RX); d.set_xticklabels(POPS,fontsize=7)
    buf=io.BytesIO(); fig.savefig(buf,format="png",dpi=96,facecolor="white",bbox_inches="tight"); plt.close(fig)
    buf.seek(0); return Image.open(buf).convert("RGB")
N=len(HL); frames=[frame(i) for i in range(N)]+[frame(N-1)]*8
frames[0].save("figures/real_mc.gif",save_all=True,append_images=frames[1:],duration=100,loop=0,disposal=2)
print("saved real_mc.gif frames",len(frames))
