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

def wf(gens,N,par,seed):
    rng=np.random.default_rng(seed); x=np.array([0.15,0.0,0.35,0.50]); T=[x.copy()]  # A rare, nested in B
    for g in range(gens):
        beta,tA,tB,alAb,c=par(g)
        D=x[0]*x[3]-x[1]*x[2]; x=x+np.array([-1.,1,1,-1])*c*D                 # recombination
        pA=x[0]+x[1]; pB=x[0]+x[2]; sA=beta*(tA-pA); sB=beta*(tB-pB)          # hold margins (M fixed)
        w=np.array([np.exp(sA+sB),np.exp(sA-sB),np.exp(-sA+sB),np.exp(-sA-sB)])
        w[1]*=(1-alAb)                                                        # penalise Ab = breaks A-in-B nesting
        x=np.clip(x*w,0,None); x/=x.sum(); x=rng.multinomial(N,x)/N; x=np.clip(x,1e-9,None); x/=x.sum()
        T.append(x.copy())
    return np.array(T)
GENS=240; SNAP=140
neu=wf(GENS,2000,lambda g:(2.0,0.15,0.5,0.00,0.05),5)                          # neutral: nesting decays smoothly
mhc=wf(GENS,2000,lambda g:(2.0,0.15,0.5,0.35,0.003) if g<SNAP else (2.0,0.15,0.5,0.0,0.22),5)  # held->burst
QN=[quants(x) for x in neu]; QM=[quants(x) for x in mhc]
def col(k): return np.array([q[k] for q in QM]), np.array([q[k] for q in QN])
r2M,r2N=col("r2"); DpM,DpN=col("Dp"); BAM,BAN=col("PBA"); ABM,ABN=col("PAB")
MM,MN=col("M"); CM,CN=col("C"); DeM,DeN=col("Delta"); DM,DN=col("D")
P3M=to3d(mhc); P3N=to3d(neu)
g2m,bm=g2_step(CM); g2n,_=g2_step(CN)
print("G2  MHC %.2f (boundary gen %d)  neutral %.2f"%(g2m,bm*1,g2n))
OR="#e8703a"; BL="#2f6fb3"; RED="#d1495b"; BLU="#4f86c6"

def frame(g):
    fig=plt.figure(figsize=(13.2,7)); fig.patch.set_facecolor("white")
    gs=gridspec.GridSpec(4,3,width_ratios=[1.5,1,1],hspace=0.55,wspace=0.32)
    ax=fig.add_subplot(gs[:,0],projection="3d")
    for u in range(4):
        for v in range(u+1,4): ax.plot(*zip(V[u],V[v]),color="0.75",lw=1,alpha=0.5)
        ax.text(*(V[u]*1.13),LAB[u],fontsize=11,fontweight="bold",ha="center",va="center")
    ax.plot(*zip(V[0],V[3]),color="#2ca02c",lw=2,alpha=0.5)
    lo=max(0,g-20)
    ax.scatter(P3N[lo:g+1,0],P3N[lo:g+1,1],P3N[lo:g+1,2],color=BL,s=6,alpha=0.15)
    ax.scatter(P3M[lo:g+1,0],P3M[lo:g+1,1],P3M[lo:g+1,2],color=OR,s=6,alpha=0.15)
    ax.scatter(*P3N[g],color=BL,s=70,ec="white",lw=1,zorder=5)
    ax.scatter(*P3M[g],color=OR,s=90,ec="white",lw=1.2,zorder=6)
    ax.set_box_aspect((1,1,1)); ax.view_init(elev=17,azim=-66); ax.set_axis_off()
    for pn in (ax.xaxis,ax.yaxis,ax.zaxis): pn.pane.set_alpha(0)
    ph="held" if g<SNAP else "post-snap"
    ax.set_title(f"sim time-axis   gen {g} (MHC: {ph})    ● MHC   ● neutral",fontsize=10)
    t=np.arange(g+1)
    # r2 / D'
    a=fig.add_subplot(gs[0:2,1])
    a.plot(t,r2M[:g+1],OR,lw=1.8); a.plot(t,r2N[:g+1],BL,lw=1.5)
    a.plot(t,DpM[:g+1],OR,lw=1.8,ls=":"); a.plot(t,DpN[:g+1],BL,lw=1.5,ls=":")
    a.axvline(SNAP,color="0.8",ls=":",lw=1); a.set_xlim(0,GENS); a.set_ylim(0,1.03)
    a.set_title("r² (solid) · |D'| (dotted)",fontsize=9); a.set_xticklabels([])
    # conditionals
    b=fig.add_subplot(gs[0:2,2])
    b.plot(t,BAM[:g+1],OR,lw=1.8,label="P(B|A)"); b.plot(t,ABM[:g+1],OR,lw=1.5,ls="--",label="P(A|B)")
    b.fill_between(t,BAM[:g+1],ABM[:g+1],color=OR,alpha=0.15)
    b.set_xlim(0,GENS); b.set_ylim(0,1.03); b.set_title("directed  P(B|A) / P(A|B)  (MHC)",fontsize=9); b.set_xticklabels([])
    b.legend(fontsize=6,loc="lower left")
    # M + C decomposition (MHC)
    c=fig.add_subplot(gs[2:4,1])
    c.plot(t,MM[:g+1],color="0.45",lw=1.4,label="M")
    c.plot(t,DeM[:g+1],color="k",lw=1.6,label="Δ=M+C")
    cc=CM[:g+1]
    c.fill_between(t,MM[:g+1],DeM[:g+1],where=cc>=0,color=RED,alpha=0.45)
    c.fill_between(t,MM[:g+1],DeM[:g+1],where=cc<0,color=BLU,alpha=0.45)
    c.axhline(0,color="0.8",lw=0.8); c.axvline(SNAP,color="0.8",ls=":",lw=1)
    c.set_xlim(0,GENS); c.set_ylim(-1.05,1.05); c.set_title("Δ = M (grey) + C (band)   (MHC)",fontsize=9)
    c.legend(fontsize=6,loc="upper right"); c.set_xticklabels([])
    # gashon: C trajectories + jumps
    d=fig.add_subplot(gs[2:4,2])
    d.plot(t,CM[:g+1],OR,lw=1.9,label="C MHC"); d.plot(t,CN[:g+1],BL,lw=1.4,label="C neutral")
    d.axhline(0,color="0.8",lw=0.8); d.axvline(SNAP,color="0.8",ls=":",lw=1)
    d.set_xlim(0,GENS); d.set_ylim(-1.05,1.05); d.set_xlabel("generation")
    d.set_title(f"C and gashon   G2: MHC={g2m:.2f} / neutral={g2n:.2f}",fontsize=9)
    d.legend(fontsize=6,loc="lower left")
    buf=io.BytesIO(); fig.savefig(buf,format="png",dpi=96,facecolor="white",bbox_inches="tight"); plt.close(fig)
    buf.seek(0); return Image.open(buf).convert("RGB")

frames=[frame(g) for g in range(0,GENS+1,3)]+[frame(GENS)]*8
frames[0].save("figures/sim_mc.gif",save_all=True,append_images=frames[1:],duration=95,loop=0,disposal=2)
print("saved sim_mc.gif frames",len(frames))
