import os
import numpy as np
import matplotlib.pyplot as plt

#os.system('cp ../../nlte_tvibs.txt .')
model_file = 'nlte_tvibs.txt'
lopez_file = 'venus_lopez2011.csv'
gilli_file = 'venus_gilli2011.csv'

lookup = {}
with open(model_file) as f:
    for line in f:
        if line.startswith('# SID='):
            d = dict(w.split('=',1) for w in line[2:].split())
            lookup[d['NAME'], int(d['PSGVID'])] = int(d['SID'])
        if line.startswith('# z_km'):
            columns = line[2:].split()
            break

data = np.loadtxt(model_file)
p, tkin = data[:,columns.index('P_Pa')], data[:,columns.index('Tkin_K')]
lopez = np.genfromtxt(lopez_file, delimiter=',', names=True)
gilli = np.genfromtxt(gilli_file, delimiter=',', names=True)

panels = [('CO2_626', [3], 'CO2 626  0001', 'Tvib_0001_K', lopez, 'Lopez 2011'),
          ('CO2_626', [1], 'CO2 626  0111', 'Tvib_0111_K', lopez, 'Lopez 2011'),
          ('CO2_626', [9,7], 'CO2 626  0201', 'Tvib_0201_K', lopez, 'Lopez 2011'),
          ('CO', [4], 'CO 26  v=1', 'Tvib_CO26_v1_K', gilli, 'Gilli 2011'),
          ('CO', [3], 'CO 26  v=2', 'Tvib_CO26_v2_K', gilli, 'Gilli 2011'),
          ('CO_36', [4], 'CO 36  v=1', 'Tvib_CO36_v1_K', gilli, 'Gilli 2011')]

fig, axes = plt.subplots(2,3,figsize=(11,8), sharey=True)
for ax, (mol, levels, title, col, ref, source) in zip(axes.flat, panels):
    ax.plot(tkin, p, 'k:', label='Tkin PSG')
    for j, psg in enumerate(levels):
        sid = lookup[mol,psg]
        ax.plot(data[:,columns.index(f'Tvib_SID{sid}_K')], p,
                color='C0', ls=['-','-.'][j], label=f'PSG {psg}')
    keep = np.isfinite(ref[col]) & (ref['pressure_Pa']>0)
    ax.plot(ref[col][keep], ref['pressure_Pa'][keep], '--', color='tab:orange',
            marker='.', markevery=5, label=source)
    if source == 'Gilli 2011':
        keep = np.isfinite(ref['Tkin_K']) & (ref['pressure_Pa']>0)
        ax.plot(ref['Tkin_K'][keep], ref['pressure_Pa'][keep], ':',
                color='tab:orange', label='Tkin Gilli')
    ax.set(title=title, yscale='log', ylim=(1e4,1e-6))
    ax.grid(alpha=.25)
    ax.legend(fontsize=7)
fig.supxlabel('Temperature (K)')
fig.supylabel('Pressure (Pa)')
fig.tight_layout(pad=.8, w_pad=.2, h_pad=1.)
fig.subplots_adjust(wspace=.06)
fig.savefig('Venus_compare.png',dpi=180)
plt.show()
