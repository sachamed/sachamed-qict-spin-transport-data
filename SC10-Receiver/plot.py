from pathlib import Path
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
R=Path(__file__).resolve().parent
a=list(csv.DictReader(open(R/'aggregate-trajectories.csv'))); b=list(csv.DictReader(open(R/'cycle2-results.csv')))
fig,ax=plt.subplots(1,2,figsize=(9,3.2),layout='constrained')
ax[0].plot([int(r['cycle']) for r in a],[float(r['mean_TV']) for r in a],'o-',ms=3,label='Published conditional data')
ax[0].plot([0,1,2],[0,0,np.mean([float(r['ideal']) for r in b])],'s--',ms=5,label='Ideal circuit (cycles 0–2)')
ax[0].axhline(.01,ls=':',color='0.35',label='Threshold 0.01');ax[0].set(xlabel='Cycle',ylabel='Site-labelled receiver TV',ylim=(0,.026));ax[0].legend(fontsize=7)
ax[1].plot([int(r['site']) for r in b],[float(r['ideal']) for r in b],'s--',ms=3,label='Ideal circuit');ax[1].plot([int(r['site']) for r in b],[float(r['observed']) for r in b],'o-',ms=3,label='Published conditional data');ax[1].set(xlabel='Receiver site (zero-based)',ylabel='Signed contrast, cycle 2',ylim=(0,.032));ax[1].legend(fontsize=7)
fig.savefig(R/'balanced-receivers.pdf');plt.close(fig)
