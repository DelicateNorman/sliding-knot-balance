"""Orthographic views of the three excluded shape parametrizations."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.colors import to_rgb

t=np.linspace(0,2*np.pi,1601)
d=.1
w=np.exp(2j*t)*(.5+2*d/5*np.exp(3j*t)+d*d/8*np.exp(6j*t)+d*d/4*np.exp(-6j*t))
shapes=[
    np.array([np.sin(t)+2*np.sin(2*t),np.cos(t)-2*np.cos(2*t),-np.sin(3*t)]),
    np.array([(2+np.cos(2*t))*np.cos(3*t),(2+np.cos(2*t))*np.sin(3*t),np.sin(4*t)]),
    np.array([w.real,w.imag,2*d/3*np.sin(3*t)+d*d/3*np.sin(6*t)])]
fig,axes=plt.subplots(1,3,figsize=(9.4,3.43))
fig.subplots_adjust(left=.01,right=.99,top=.86,bottom=.095,wspace=.03)
for i,(a,p,title) in enumerate(zip(axes,shapes,['Trefoil','Figure eight','Polynomial-speed trefoil'])):
    x,y,z=p
    if i==2:
        theta=.28
        y,z=np.cos(theta)*y-np.sin(theta)*z,np.sin(theta)*y+np.cos(theta)*z
    xy=np.column_stack([x,y])
    xy-=.5*(xy.max(0)+xy.min(0))
    xy*=1.89/np.ptp(xy,axis=0).max()
    segments=np.stack([xy[:-1],xy[1:]],axis=1)
    z=(z[:-1]+z[1:])/2
    z=(z-z.min())/np.ptp(z)
    order=np.argsort(z)
    col=np.array(to_rgb('#18546f' if i<2 else '#a54b21'))
    top=np.array(to_rgb('#18a599' if i<2 else '#ed8541'))
    colors=col[None,:]*(1-z[:,None])+top[None,:]*z[:,None]
    a.add_collection(LineCollection(segments[order],linewidths=6.5 if i<2 else 4.85,
                                    colors=colors[order],capstyle='round'))
    a.set_aspect('equal')
    a.set(xlim=(-1.03,1.03),ylim=(-1.03,1.03))
    a.axis('off')
    a.set_title(title,fontsize=13,weight='bold',color='#16304a')
    a.text(.5,-.04,'Speed obstruction' if i<2 else 'Harmonic obstruction',transform=a.transAxes,
           ha='center',color='#455467',fontsize=11)
fig.savefig('knots.png',dpi=230)
