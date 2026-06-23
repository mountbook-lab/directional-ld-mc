import os, numpy as np, matplotlib
matplotlib.use("Agg")
os.makedirs("figures",exist_ok=True)

import matplotlib.pyplot as plt
plt.rcParams.update({"font.family":"DejaVu Sans","axes.unicode_minus":True,"font.size":11})
from itertools import combinations

def curl_frac_random(n, trials=500, seed=1):
    rng=np.random.default_rng(seed); E=list(combinations(range(n),2)); B=np.zeros((len(E),n))
    for e,(i,j) in enumerate(E): B[e,i]=-1; B[e,j]=1
    v=[]
    for _ in range(trials):
        f=rng.standard_normal(len(E)); s,*_=np.linalg.lstsq(B,f,rcond=None); fg=B@s
        v.append(1-(fg@fg)/(f@f))
    return np.mean(v)

fig=plt.figure(figsize=(13.2,4.4)); fig.patch.set_facecolor("white")
RED="#c0392b"; BLU="#2f6fb3"

# --- Panel A: independence (pure M) -> zero circulation ---
axA=fig.add_subplot(1,3,1); axA.set_xlim(-1.3,1.3); axA.set_ylim(-1.0,1.45); axA.axis("off")
V=np.array([[0,1.15],[-1.0,-0.55],[1.0,-0.55]]); freq=[0.6,0.4,0.2]; name=["i","j","k"]
for p,(x,y),nm in zip(freq,V,name):
    axA.add_patch(plt.Circle((x,y),0.17,color="#dfe7f3",ec="k",zorder=3))
    axA.text(x,y,nm,ha="center",va="center",fontsize=12,fontweight="bold",zorder=4)
    axA.text(x,y+0.27,f"p={p}",ha="center",fontsize=8,color="0.4")
def arrow(a,b,lab):
    pa,pb=V[a],V[b]; d=(pb-pa); L=np.hypot(*d); u=d/L; s=pa+u*0.2; e=pb-u*0.2
    axA.annotate("",xy=e,xytext=s,arrowprops=dict(arrowstyle="-|>",color=BLU,lw=2))
    m=(pa+pb)/2; axA.text(m[0],m[1]+0.07,lab,ha="center",fontsize=8.5,color=BLU)
arrow(0,1,"Δ = p$_i$−p$_j$"); arrow(1,2,"Δ = p$_j$−p$_k$"); arrow(2,0,"Δ = p$_k$−p$_i$")
axA.text(0,-0.02,"Γ = Σ Δ = 0",ha="center",fontsize=12,fontweight="bold",color=RED)
axA.set_title("A  Independence (pure M) → zero circulation\n(exact, telescoping)",fontsize=10.5)

# --- Panel B: noise -> curl by dimension ---
axB=fig.add_subplot(1,3,2)
ns=np.array([3,4,5,6,8,10,12,15,20,25,30,40]); sim=[curl_frac_random(int(n)) for n in ns]
xx=np.linspace(3,40,200)
axB.plot(xx,1-2/xx,color=RED,lw=2,label="theory:  1 − 2/n",zorder=2)
axB.scatter(ns,sim,s=34,color=BLU,ec="white",zorder=3,label="random antisymmetric flow (simulated)")
axB.axhline(1,color="0.85",ls=":",lw=1)
axB.set_xlabel("number of nodes  n"); axB.set_ylabel("curl energy fraction")
axB.set_ylim(0,1.04); axB.set_xlim(2,41); axB.legend(fontsize=8,loc="lower right")
axB.text(20,0.28,"grad dim ~ n\ncurl dim ~ n$^2$/2",fontsize=9,color="0.35")
axB.set_title("B  Noise falls into curl, by dimension",fontsize=10.5)

# --- Panel C: raw curl = baseline + small signed excess (illustrative) ---
axC=fig.add_subplot(1,3,3)
labels=["MHC / ELA\n(immune · selection)","neutral control\n(chr1 centromere)"]
baseline=22.0; raw=[29.0,20.0]; exc=[r-baseline for r in raw]; x=np.arange(2)
axC.bar(x,[baseline,baseline],width=0.55,color="0.8",label="independence / noise baseline (~22%)")
for i,(r,e) in enumerate(zip(raw,exc)):
    c=RED if e>=0 else BLU
    axC.bar(x[i],e,bottom=baseline,width=0.55,color=c,alpha=0.8)
    top=max(r,baseline); axC.text(x[i],top+0.8,f"raw {r:.0f}%",ha="center",fontsize=9)
    if e>=0: axC.text(x[i],baseline+e/2,f"+{e:.0f}%",ha="center",va="center",fontsize=9,fontweight="bold",color="white")
    else: axC.text(x[i]+0.33,baseline+e/2,f"−{abs(e):.0f}%",ha="left",va="center",fontsize=9,fontweight="bold",color=BLU)
axC.axhline(baseline,color="k",ls="--",lw=1)
axC.set_xticks(x); axC.set_xticklabels(labels,fontsize=8.5); axC.set_ylim(0,34)
axC.set_ylabel("curl energy fraction (%)")
axC.text(0.5,3.0,"signal = raw − baseline\n(sign matches M·C alignment)",ha="center",fontsize=8.5,color="0.3")
axC.legend(fontsize=7.5,loc="upper right")
axC.set_title("C  Raw curl ≈ baseline + small signed excess",fontsize=10.5)

fig.suptitle("Without separating independence from correlation, curl is geometrically overestimated (baseline separation required)",
             fontsize=12,fontweight="bold",y=1.02)
fig.tight_layout()
fig.savefig("figures/curl_overestimate.png",dpi=150,facecolor="white",bbox_inches="tight")
print("saved")
