"""Intensity from the holomorphic theta series with its Gaussian weight."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from math import pi, sqrt


def theta(x,y,v):
    x,y = np.asarray(x)%1, np.asarray(y)%1
    z = sum((-1)**j*np.exp(-pi*v*(j+.5+y)**2+2j*pi*(j+.5)*x) for j in range(-8,8))
    return sqrt(2*v)*abs(z)**2


if __name__ == '__main__':
    fig, axes = plt.subplots(1,2,figsize=(8,3.35))
    fig.subplots_adjust(left=.025,right=.91,top=.81,bottom=.05,wspace=.06)
    x = np.linspace(-4.45,4.45,700)[None,:]
    y = np.linspace(-3.2,3.2,510)[:,None]
    for ax,v,name in zip(axes,[1.,sqrt(3)],['Square    3.653061','Triangular    3.770920']):
        a = sqrt(pi) if v==1 else sqrt(2*pi/v)
        img = theta(x/a,y/a/v,v)
        if v>1:
            img *= theta(x/a+.5,y/a/v+.5,v)
            img /= (theta(x[:,:1]*0+np.arange(96)[None,:]/96,np.arange(96)[:,None]/96,v)
                    *theta(.5+np.arange(96)[None,:]/96,.5+np.arange(96)[:,None]/96,v)).mean()
        im = ax.imshow(img,extent=(-4.45,4.45,-3.2,3.2),cmap='viridis',vmin=0,vmax=1.7,origin='lower')
        ax.axis('off')
        ax.set_title(name,loc='left',color='#16304a',fontweight='bold',fontsize=13)
    bar = fig.colorbar(im,cax=fig.add_axes([.93,.081,.015,.696]),ticks=[0,.5,1,1.5])
    bar.outline.set_visible(False)
    fig.savefig('zeros.png',dpi=200)
