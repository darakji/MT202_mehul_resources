from pathlib import Path
import re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
# Produce identical physical model using an independent plotter, eliminating old PGF nullfont warnings.
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.labelsize':10,'pdf.fonttype':42,'savefig.bbox':'tight'})
fig,ax=plt.subplots(figsize=(6.2,3.0)); gamma=1.4; vf=3**(1/gamma);x=np.linspace(1,3,200);xa=np.linspace(1,vf,200)
ax.plot(x,1/x,color='#204c60',lw=2,label='Isotherm');ax.plot(xa,xa**(-gamma),'--',color='#21313c',lw=1.6,label=r'Adiabat ($\gamma=1.4$)')
ax.hlines(1/3,1,3,linestyle=':',color='#52636b',lw=1);ax.scatter([1,vf,3],[1,1/3,1/3],c=['#21313c','#21313c','#204c60'],s=16,zorder=5)
ax.annotate('Initial',(1,1),xytext=(9,4),textcoords='offset points');ax.annotate('$f_s$',(vf,1/3),xytext=(0,-14),ha='center',textcoords='offset points');ax.annotate('$f_T$',(3,1/3),xytext=(0,-14),ha='center',textcoords='offset points')
ax.set(xlim=(.9,3.3),ylim=(0,1.12),xlabel=r'$V/V_i$',ylabel=r'$p/p_i$');ax.legend(loc='upper right',frameon=False);fig.savefig('figures/hw04_paths.pdf');plt.close(fig)
assert np.isclose(vf**(-gamma),1/3)
