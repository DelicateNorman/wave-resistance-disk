"""Plot the certified design's continuous envelopes. For illustration."""
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
navy,teal,red,gold = '#16304a','#00746c','#aa4538','#e6aa45'
s = np.linspace(1,3,8001)
v = s*np.sqrt(s*s-1)
theta = np.linspace(0,np.pi/2,401)
x,y,g = 0,0,0
for i,n in json.load(open('widths.json')):
    L = n*1.0001e-7
    if i<=32:
        h = np.pi/(2+i/32)
        d = 1/np.cos(h)
        w = np.arccosh(d)
        x += L/h*np.where(s<=2+i/32,
             w-np.arccosh(np.maximum(1,d*np.abs(np.cos(s*h)))),0)
        g += L/h*(np.arccosh(d*np.cosh(17*h*np.cos(theta)))-w)
    else:
        B = i/32*np.sqrt((i/32)**2-1)
        y += L*(B-np.sqrt(np.maximum(0,B*B-v*v)))
        g += L*(np.hypot(B,17*np.sin(theta))-B)
fig,(ax,bx) = plt.subplots(2,1,figsize=(7.1,6.35),layout='constrained')
for axis in (ax,bx):
    axis.spines[['top','right','left']].set_visible(False)
    axis.spines['bottom'].set_color('#adbac6')
    axis.grid(axis='y',alpha=.18)
    axis.tick_params(length=0,pad=6,labelsize=9,colors=navy)
    axis.set_axisbelow(True)
ax.set_title('A    Attenuation along the wake curve',loc='left',color=navy,
             weight='bold',pad=9)
ax.plot(s,x,color=teal,label='longitudinal',lw=1.7)
ax.plot(s,y,color=red,label='transverse',lw=1.7)
ax.plot(s,x+y,color=navy,label='combined',lw=1.35)
ax.axhline(1,color=gold,ls='--',lw=1)
ax.set(xlim=(1,3),ylim=(-.03,1.24),ylabel='Decay per unit T',xlabel=r'Longitudinal wavenumber  $s$')
ax.legend(loc='lower right',frameon=False,ncol=1,bbox_to_anchor=(1,.13),fontsize=9)
bx.set_title('B    Radius needed to remove rare displacements',loc='left',color=navy,
             weight='bold',pad=9)
bx.axhline(.746*np.cos(np.pi/128),color=red,ls='--',lw=1.25,
           label=r'$0.746\,\cos(\pi/128)$')
bx.plot(theta*180/np.pi,(1+g)/17,lw=2,color=teal,label=r'$(1+G)/17$')
bx.plot(np.arange(33)*90/32,np.interp(
    np.arange(33)/32,theta/(np.pi/2),(1+g)/17),'o',ms=3.2,color=navy,label='33 checks')
bx.set(xlim=(0,90),ylim=(.33,.79),xticks=np.arange(0,91,15),
       ylabel='Radius per unit T',xlabel='Projection angle in degrees')
bx.legend(loc='lower left',frameon=False,fontsize=9)
fig.savefig('bands.png',dpi=220,facecolor='white')
