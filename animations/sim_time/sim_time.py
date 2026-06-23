import os, numpy as np, matplotlib, io
matplotlib.use("Agg")
os.makedirs("figures",exist_ok=True)

from matplotlib import gridspec
import matplotlib.pyplot as plt
plt.rcParams["font.family"]="DejaVu Sans"; plt.rcParams["axes.unicode_minus"]=True
from PIL import Image

V=np.array([[0,0,1.0],[0,0.95,-0.34],[-0.82,-0.47,-0.34],[0.82,-0.47,-0.34]],float)
LAB=["AB","Ab","aB","ab"]
def to3d(p): return p@V
def stats(x):
    pA=x[0]+x[1]; pB=x[0]+x[2]; D=x[0]-pA*pB
    r2=D*D/max(pA*(1-pA)*pB*(1-pB),1e-12)
    Dmax=min(pA*(1-pB),(1-pA)*pB) if D>0 else min(pA*pB,(1-pA)*(1-pB))
    return min(r2,1.0), (abs(D)/Dmax if Dmax>1e-12 else 0.0)

def wf(gens,N,par,seed):
    rng=np.random.default_rng(seed); x=np.array([0.5,0,0,0.5]); T=[x.copy()]
    for g in range(gens):
        beta,alpha,c=par(g)
        D=x[0]*x[3]-x[1]*x[2]; x=x+np.array([-1.,1,1,-1])*c*D                  # recombination
        pA=x[0]+x[1]; pB=x[0]+x[2]
        wA=np.exp(beta*(0.5-pA)); wB=np.exp(beta*(0.5-pB))                     # balancing -> margins 0.5
        co=np.array([1+alpha,1-alpha,1-alpha,1+alpha])                        # coadaptation: AB,ab favored
        w=np.array([wA*wB, wA/wB, wB/wA, 1/(wA*wB)])*co
        x=np.clip(x*w,0,None); x/=x.sum()
        x=rng.multinomial(N,x)/N; x=np.clip(x,1e-9,None); x/=x.sum()           # drift
        T.append(x.copy())
    return np.array(T)

GENS=240; SNAP=140
neu=wf(GENS,1500,lambda g:(0.0,0.0,0.05), seed=5)                             # neutral: gradual decay
mhc=wf(GENS,1500,lambda g:(2.5,0.2,0.002) if g<SNAP else (2.5,0.0,0.25), seed=5)  # held -> hotspot burst
R=[ [stats(neu[g]) for g in range(GENS+1)], [stats(mhc[g]) for g in range(GENS+1)] ]
r2n=[a for a,_ in R[0]]; dpn=[b for _,b in R[0]]; r2m=[a for a,_ in R[1]]; dpm=[b for _,b in R[1]]
P3n=to3d(neu); P3m=to3d(mhc)
BL="#2f6fb3"; OR="#e8703a"

def frame(g):
    fig=plt.figure(figsize=(11,5.6)); fig.patch.set_facecolor("white")
    gs=gridspec.GridSpec(2,2,width_ratios=[1.45,1],hspace=0.45,wspace=0.28)
    ax=fig.add_subplot(gs[:,0],projection="3d")
    for i in range(4):
        for j in range(i+1,4): ax.plot(*zip(V[i],V[j]),color="0.7",lw=1,alpha=0.5,zorder=0)
        ax.text(*(V[i]*1.13),LAB[i],fontsize=12,fontweight="bold",ha="center",va="center")
    ax.plot(*zip(V[0],V[3]),color="#2ca02c",lw=2.5,alpha=0.6,zorder=0)  # AB-ab = perfect-LD edge
    lo=max(0,g-22)
    ax.scatter(P3n[lo:g+1,0],P3n[lo:g+1,1],P3n[lo:g+1,2],color=BL,s=8,alpha=0.18)
    ax.scatter(P3m[lo:g+1,0],P3m[lo:g+1,1],P3m[lo:g+1,2],color=OR,s=8,alpha=0.18)
    ax.scatter(*P3n[g],color=BL,s=90,ec="white",lw=1.2,zorder=5)
    ax.scatter(*P3m[g],color=OR,s=90,ec="white",lw=1.2,zorder=5)
    ax.set_box_aspect((1,1,1)); ax.view_init(elev=17,azim=-66); ax.set_axis_off()
    for pn in (ax.xaxis,ax.yaxis,ax.zaxis): pn.pane.set_alpha(0)
    phase = "held (low recomb + balancing sel.)" if g<SNAP else "recombination hotspot burst → gashon"
    ax.set_title(f"Time-axis simulation (2-locus Wright–Fisher)\ngen {g}   MHC: {phase}",fontsize=11)
    gg=np.arange(g+1)
    a1=fig.add_subplot(gs[0,1])
    a1.plot(gg,r2n[:g+1],color=BL,lw=2,label="neutral"); a1.plot(gg,r2m[:g+1],color=OR,lw=2,label="MHC-like")
    a1.axvline(SNAP,color="0.7",ls=":",lw=1); a1.set_xlim(0,GENS); a1.set_ylim(0,1.02)
    a1.set_ylabel("r²"); a1.legend(fontsize=8,loc="upper right"); a1.set_xticklabels([])
    a2=fig.add_subplot(gs[1,1])
    a2.plot(gg,dpn[:g+1],color=BL,lw=2); a2.plot(gg,dpm[:g+1],color=OR,lw=2)
    a2.axvline(SNAP,color="0.7",ls=":",lw=1); a2.set_xlim(0,GENS); a2.set_ylim(0,1.02)
    a2.set_ylabel("|D'|"); a2.set_xlabel("generation")
    buf=io.BytesIO(); fig.savefig(buf,format="png",dpi=100,facecolor="white",bbox_inches="tight"); plt.close(fig)
    buf.seek(0); return Image.open(buf).convert("RGB")

frames=[frame(g) for g in range(0,GENS+1,3)]+[frame(GENS)]*8
frames[0].save("figures/sim_time.gif",save_all=True,append_images=frames[1:],duration=90,loop=0,disposal=2)
print("saved sim_time.gif frames",len(frames),"| end r²: neu %.2f mhc %.2f | end |D'|: neu %.2f mhc %.2f"%(r2n[-1],r2m[-1],dpn[-1],dpm[-1]))
