import os
import numpy as np
import matplotlib.pyplot as plt

#os.system('cp ../../nlte_tvibs.txt .')
model_file = 'nlte_tvibs.txt'
goussev_file = 'Mars_tvibs_Goussev.csv'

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
z, tkin = data[:,columns.index('z_km')], data[:,columns.index('Tkin_K')]
goussev = np.genfromtxt(goussev_file, delimiter=',', names=True)

panels = [[(47,'01101'), (31,'03301')],
          [(43,'02201'), (11,'02211')],
          [(3,'00011')],
          [(7,'10012'), (9,'10011')]]

fig, axes = plt.subplots(2,2,figsize=(9,8), sharex=True, sharey=True)
for ax, levels in zip(axes.flat, panels):
    ax.plot(tkin, z, 'k:', label='Tkin PSG')
    ax.plot(goussev['Tkin_day_K'], goussev['altitude_km'], 'k--', label='Tkin Goussev')
    for j, (psg, level) in enumerate(levels):
        sid = lookup['CO2_626',psg]
        ax.plot(data[:,columns.index(f'Tvib_SID{sid}_K')], z,
                color=f'C{j}', label=f'{level} PSG')
        ax.plot(goussev[f'Tvib_day_{level}_K'], goussev['altitude_km'], '--',
                color=f'C{j}', label=f'{level} Goussev')
    ax.set(title=' / '.join(level for psg, level in levels), ylim=(0,200))
    ax.grid(alpha=.25)
    ax.legend(fontsize=7)
fig.supxlabel('Temperature (K)')
fig.supylabel('Altitude (km)')
fig.tight_layout(pad=.8)
fig.savefig('Mars_compare.png',dpi=180)
plt.show()
