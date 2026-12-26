"""Differentiated Fourier shapes and a direct numerical test of the change of variables."""
import numpy as np
from pathlib import Path
from verify import need
import json

def samples():
    t=np.arange(1024)*2*np.pi/1024
    for i,rows in enumerate(json.loads(Path('curves.json').read_text())):
        V=np.zeros((len(t),3))
        for j,*c in rows:
            V+=j*(-np.sin(j*t)[:,None]*c[:3]+np.cos(j*t)[:,None]*c[3:])
        x=np.cos((3-i)*t)
        ref=17+8*x+9*x**2 if i==0 else 4*(64*x**4-59*x*x+36*x+56)
        need(max(abs(np.sum(V**2,1)-ref))<1e-10)
    d=.1
    w=np.exp(2j*t)*(.5+2*d/5*np.exp(3j*t)+d*d/8*np.exp(6j*t)+d*d/4*np.exp(-6j*t))
    z=2*d/3*np.sin(3*t)+d*d/3*np.sin(6*t)
    C=np.c_[w.real,w.imag,z]
    def deriv(C):
        k=np.fft.fftfreq(len(t),1/len(t))
        return np.fft.ifft((1j*k)[:,None]*np.fft.fft(C,axis=0),axis=0).real
    v=deriv(C)
    need(max(abs(np.linalg.norm(v,axis=1)-(1+2*d*np.cos(3*t)+2*d*d)))<1e-11)
    def orders(V):
        f=np.abs(np.fft.rfft(V,axis=0))/len(t)
        return [int(np.flatnonzero(a>1e-10)[-1]) for a in f.T]
    need(orders(v)==[8,8,6])
    need(orders(np.cross(v,C))==[14,14,12])
    print('all speed samples and leading harmonics passed')

def transform():
    rng=np.random.default_rng(2026)
    for i in range(120):
        T,P,_=np.linalg.qr(rng.normal(size=(3,3)))[0].T
        P*=rng.uniform(0,3)
        pi=np.eye(3)-np.outer(T,T)
        nu=rng.uniform(1.1,4.)
        mu=1/nu
        c=np.sqrt(1-mu)
        om=rng.uniform(.4,10)
        h=mu/(2*c)
        sig=om/(2*c)
        ka=2+2*c/h
        A=rng.normal(size=3)+1j*rng.normal(size=3)
        b=rng.normal()+1j*rng.normal()
        dA=-1j*sig*b*T
        db=1j*sig*(T@A+ka*b)
        w=A+b*T
        dw=dA+db*T+b*P-1j*sig*w
        V=w/(1j*om)
        dV=dw/(1j*om)
        p=T@dV
        dp=(db-1j*sig*b)/h
        need(abs(p-b/h)<1e-11)
        need(np.linalg.norm(-om*om*V+2j*c*om*dV-mu*(dp*T+p*P))<1e-10)
        need(np.linalg.norm(pi@np.real(np.conj(b)*A+2*c*h*np.conj(p)*dV))<1e-10)
    print('120 independent local mode tests passed')

if __name__=='__main__':
    samples()
    transform()
