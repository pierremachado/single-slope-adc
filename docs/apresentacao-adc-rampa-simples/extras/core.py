# Porta em Python do nucleo do DFT_AnaliseEspectral_MATLAB.m, usada para conferir os numeros dos slides
# Porta fiel do núcleo de DFT_AnaliseEspectral_MATLAB.m para conferir os números
import numpy as np
def evaluate(t,comps):
    y=np.zeros_like(t,dtype=float)
    for kind,A,f0,ph in comps:
        ph=np.deg2rad(ph)
        y+= A*(np.sin if kind=="Seno" else np.cos)(2*np.pi*f0*t+ph)
    return y
def analyse(comps,fs,N,loop=True):
    T=N/fs; t=np.arange(N)/fs; x=evaluate(t,comps)
    if loop:
        X=np.zeros(N,complex)
        n=np.arange(N)
        for k in range(N): X[k]=np.sum(x*np.exp(-1j*2*np.pi*k*n/N))  # mesma definição do laço duplo
    Xf=np.fft.fft(x); err=np.max(np.abs(X-Xf))
    K=N//2+1; f=np.arange(K)*fs/N
    m=np.abs(X[:K])/N; mf=np.abs(Xf[:K])/N
    if N>2:
        sl=slice(1,K-1) if N%2==0 else slice(1,K)
        m[sl]*=2; mf[sl]*=2
    dc=max(10000,min(200000,20*N)); td=np.linspace(0,T,dc+1); xd=evaluate(td,comps)
    tfc=np.array([abs(np.trapezoid(xd*np.exp(-1j*2*np.pi*fq*td),td))/T for fq in f])
    if len(tfc)>1:
        tfc[1:]*=2   # TFC: +f e -f distintos inclusive em fs/2 (versao corrigida)
    return dict(t=t,x=x,f=f,m=m,mf=mf,tfc=tfc,err=err,T=T,df=fs/N,X=X,Xf=Xf)
