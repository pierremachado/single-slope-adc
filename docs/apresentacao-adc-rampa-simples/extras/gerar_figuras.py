import sys; import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))  # gera as figuras em ./figuras
import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle
from core import analyse, evaluate
INK='#141414'; MUT='#5E5E5A'; RULE='#CFCFC9'; AZ='#2150C8'; LA='#C8551F'; PRI='#2D3142'; DES='#9E2A2B'
plt.rcParams.update({'font.family':'DejaVu Sans','mathtext.fontset':'dejavusans','font.size':8,
  'axes.edgecolor':MUT,'axes.labelcolor':INK,'xtick.color':MUT,'ytick.color':MUT,'axes.spines.top':False,
  'axes.spines.right':False,'axes.grid':True,'grid.color':'#E6E6E2','grid.linewidth':0.6,'legend.frameon':False,
  'savefig.bbox':'tight','savefig.pad_inches':0.03})
SIG=[("Seno",1,50,0),("Cosseno",0.5,120,0)]
def spec(ax,r,xmax=None,leg=True):
    f=r['f']
    ml,sl,bl=ax.stem(f,r['m'],basefmt=' ',label='DFT manual')
    plt.setp(sl,color=AZ,lw=0.9); plt.setp(ml,color=AZ,ms=2.6)
    ax.plot(f,r['mf'],'--',color=LA,lw=1.1,label='FFT pronta')
    ax.plot(f,r['tfc'],':',color=INK,lw=1.4,label='TFC numérica')
    ax.set_xlabel('Frequência (Hz)'); ax.set_ylabel('Amplitude normalizada')
    if xmax: ax.set_xlim(0,xmax)
    ax.set_ylim(0,max(1.1,r['m'].max()*1.15))
    if leg: ax.legend(loc='upper right',fontsize=7)
def save(fig,name): fig.savefig(f'figuras/{name}.pdf'); fig.savefig(f'figuras/{name}.png',dpi=110); plt.close(fig)

# 1) amostragem x(t) -> x[n]
fs=1000; tt=np.linspace(0,0.04,2000); n=np.arange(0,41); tn=n/fs
fig,ax=plt.subplots(figsize=(5.6,1.9))
ax.plot(tt*1e3,evaluate(tt,SIG),color=INK,lw=1.1,label='$x(t)$')
ml,sl,bl=ax.stem(tn*1e3,evaluate(tn,SIG),basefmt=' ',label='$x[n]=x(nT_s)$'); plt.setp(sl,color=AZ,lw=0.9); plt.setp(ml,color=AZ,ms=2.6)
ax.set_xlabel('Tempo (ms)'); ax.set_ylabel('Amplitude'); ax.set_xlim(0,40)
ax.annotate('',xy=(6,-1.55),xytext=(5,-1.55),arrowprops=dict(arrowstyle='<->',color=LA,lw=1))
ax.text(5.5,-1.75,'$T_s=1$ ms',color=LA,ha='center',va='top',fontsize=7); ax.set_ylim(-2.0,1.8)
ax.legend(loc='upper right',ncol=2,fontsize=7); save(fig,'fig_amostragem')

# 2) casos
rA=analyse(SIG,1000,256); rB=analyse(SIG,1000,200)
SIGC=[("Seno",1,50,0),("Cosseno",0.5,700,0)]; rC=analyse(SIGC,1000,200)
for r,name in [(rA,'fig_casoA'),(rB,'fig_casoB')]:
    fig,ax=plt.subplots(figsize=(5.6,2.3)); spec(ax,r,250)
    for i in np.argsort(r['m'])[::-1][:2]:
        ax.annotate(f"{r['m'][i]:.3f}\n({r['f'][i]:.2f} Hz)",xy=(r['f'][i],r['m'][i]),xytext=(r['f'][i]+12,r['m'][i]+0.02),fontsize=6.5,color=AZ)
    save(fig,name)
fig,(a1,a2)=plt.subplots(1,2,figsize=(5.8,2.2),gridspec_kw=dict(width_ratios=[1,1.35]))
tt=np.linspace(0,0.01,3000); tn=np.arange(0,11)/1000
a1.plot(tt*1e3,0.5*np.cos(2*np.pi*700*tt),color=INK,lw=0.8,label='700 Hz')
a1.plot(tt*1e3,0.5*np.cos(2*np.pi*300*tt),'--',color=LA,lw=1.1,label='300 Hz')
ml,sl,bl=a1.stem(tn*1e3,0.5*np.cos(2*np.pi*700*tn),basefmt=' '); plt.setp(sl,color=AZ,lw=0.9); plt.setp(ml,color=AZ,ms=3)
a1.set_xlabel('Tempo (ms)'); a1.set_title('mesmas amostras, $f_s=1000$ Hz',fontsize=7.5,color=MUT); a1.legend(fontsize=6.5,loc='upper center',ncol=2,bbox_to_anchor=(0.5,1.0)); a1.set_ylim(-0.75,1.0)
spec(a2,rC,500); a2.set_ylabel(''); a2.legend(fontsize=6.5,loc='upper right')
a2.annotate('DFT/FFT: raia em 300 Hz\nTFC: nada em 300 Hz',xy=(300,0.5),xytext=(95,0.62),fontsize=6.5,color=AZ,arrowprops=dict(arrowstyle='->',color=AZ,lw=0.8))
save(fig,'fig_casoC')

# 3) vazamento: DFT amostra a TFC janelada
fig,axs=plt.subplots(1,2,figsize=(5.8,2.0),sharey=True)
for ax,N in zip(axs,[200,256]):
    T=N/1000; ff=np.linspace(20,80,1500)
    cur=np.abs(T*np.exp(-1j*np.pi*(ff-50)*T)*np.sinc((ff-50)*T))/T  # 2|X_T|/T de sen(2pi50t), termo +f0
    ax.plot(ff,cur,color=INK,lw=1.1,label='$2|X_T(f)|/T$')
    r=analyse([("Seno",1,50,0)],1000,N); sel=(r['f']>=20)&(r['f']<=80)
    ml,sl,bl=ax.stem(r['f'][sel],r['m'][sel],basefmt=' ',label='$2|X[k]|/N$'); plt.setp(sl,color=AZ,lw=0.9); plt.setp(ml,color=AZ,ms=3)
    ax.set_title(f'N = {N}:  $\\Delta f$ = {1000/N:.3f} Hz',fontsize=7.5,color=MUT); ax.set_xlabel('Frequência (Hz)'); ax.set_xlim(20,80)
axs[0].set_ylabel('Amplitude'); axs[0].legend(fontsize=6.5,loc='upper left'); save(fig,'fig_vazamento')

# 4) erros
fig,ax=plt.subplots(figsize=(5.6,2.0))
eF=np.abs(rA['m']-rA['mf']); eT=np.abs(rA['m']-rA['tfc'])
ax.semilogy(rA['f'],np.maximum(eF,1e-18),color=LA,lw=1,label='|DFT manual − FFT|')
ax.semilogy(rA['f'],np.maximum(eT,1e-18),color=INK,lw=1,label='|DFT − TFC numérica|')
ax.set_xlabel('Frequência (Hz)'); ax.set_ylabel('Diferença'); ax.set_xlim(0,500); ax.set_ylim(1e-17,1); ax.legend(fontsize=7,loc='center right')
save(fig,'fig_erros')

# 5) reprodução esquemática da interface
fig=plt.figure(figsize=(6.0,3.5)); fig.patch.set_facecolor('#F2F2F0')
def box(x,y,w,h,t=None,fc='white'):
    a=fig.add_axes([x,y,w,h]); a.set_xticks([]); a.set_yticks([]); a.set_facecolor(fc)
    for s in a.spines.values(): s.set_visible(True); s.set_color(RULE)
    a.grid(False)
    if t: a.set_title(t,fontsize=6.5,loc='left',color=INK,pad=2)
    return a
p=box(0.01,0.13,0.30,0.80,'Componentes do sinal x(t)')
rows=[('Tipo','Amplitude','Freq. (Hz)','Fase (°)'),('Seno','1','50','0'),('Cosseno','0.5','120','0')]
for i,rw in enumerate(rows):
    for j,c in enumerate(rw):
        p.text(0.03+j*0.245,0.92-i*0.07,c,fontsize=4.8,fontweight='bold' if i==0 else 'normal',transform=p.transAxes)
for txt,x in [('Adicionar componente',0.03),('Remover último',0.52)]:
    p.add_patch(FancyBboxPatch((x,0.27),0.45,0.07,boxstyle='round,pad=0.005',fc='#E9E9E6',ec=RULE,transform=p.transAxes)); p.text(x+0.225,0.305,txt,fontsize=5.2,ha='center',va='center',transform=p.transAxes)
p.add_patch(Rectangle((0.02,0.03),0.96,0.19,fc='none',ec=RULE,transform=p.transAxes)); p.text(0.04,0.18,'Amostragem',fontsize=5.6,transform=p.transAxes)
p.text(0.05,0.07,'fs (Hz)  [ 1000 ]      N  [ 256 ]',fontsize=5.6,transform=p.transAxes)
b=box(0.01,0.02,0.30,0.08,fc='#E9E9E6'); b.text(0.5,0.5,'Calcular espectros',fontsize=6.5,fontweight='bold',ha='center',va='center',transform=b.transAxes)
s=box(0.33,0.02,0.66,0.08,fc='#F2F2F0'); [sp.set_visible(False) for sp in s.spines.values()]
s.text(0.0,0.5,f"Comparação DFT × FFT: erro máximo = {rA['err']:.3g} | Resolução Δf = 3.906 Hz | Janela T = 0.2560 s",fontsize=5.4,va='center',transform=s.transAxes)
box(0.33,0.13,0.66,0.80,'Visualização dos resultados')
tP=np.linspace(0,0.256,2000)
a=fig.add_axes([0.40,0.74,0.57,0.14]); a.plot(tP,evaluate(tP,SIG),color=AZ,lw=0.5); a.set_title('Sinal contínuo x(t)',fontsize=5.5,pad=1)
a=fig.add_axes([0.40,0.52,0.57,0.14]); ml,sl,bl=a.stem(rA['t'],rA['x'],basefmt=' '); plt.setp(sl,lw=0.3,color=AZ); plt.setp(ml,ms=0.8,color=AZ); a.set_title('Sinal amostrado x[n]',fontsize=5.5,pad=1)
a=fig.add_axes([0.40,0.20,0.57,0.24]); spec(a,rA); a.set_title('Espectros de amplitude (unilateral)',fontsize=5.5,pad=1)
for ax in fig.axes[-3:]:
    ax.tick_params(labelsize=4.5); ax.xaxis.label.set_size(5); ax.yaxis.label.set_size(5)
fig.axes[-1].legend(fontsize=4.5,loc='upper right')
save(fig,'fig_interface')
print('ok')
