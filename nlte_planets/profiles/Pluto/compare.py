import os
import numpy as np
import matplotlib.pyplot as plt

#os.system('cp ../../nlte_tvibs.txt .')
file = 'nlte_tvibs.txt'

columns = {}
with open(file) as f:
    for line in f:
        if line.startswith('# SID='):
            m = dict(s.split('=', 1) for s in line[2:].split())
            columns[m['NAME'], int(m['PSGVID'])] = f"Tvib_SID{m['SID']}_K"
        if line.startswith('# z_km'):
            header = line.lstrip('# ').split()
            break

data = np.loadtxt(file, comments='#')
z = data[:, header.index('z_km')]
tkin = data[:, header.index('Tkin_K')]
keep = z <= 600
zr = z[(z >= 25) & keep]

fig, axes = plt.subplots(2, 2, figsize=(10, 8), sharey=True)
for ax, species, name, ids, tref in zip(axes.flat,
        ['CH4_211', 'CH4_211', 'C2H2_1221', 'CH4_211'],
        ['CH4 v4', 'CH4 2v4', 'C2H2 v5', 'CH4 3v4'],
        [[2], [5, 3, 4], [6], [13, 14]], [None, 175, None, 239]):
    for vid in ids:
        ax.plot(data[keep, header.index(columns[species, vid])], z[keep], label=f'Solver PSGVID {vid}')
    if name == 'CH4 v4':
        ax.plot(np.interp(zr, [25, 200, 400], [129.5, 129.5, 116]), zr, 'k--', label='JWST (approx.)')
    elif name == 'C2H2 v5':
        ax.plot(tkin[keep] + np.interp(z[keep], [0, 200, 400], [5, 5, 10]), z[keep], 'k--', label='JWST (approx.)')
    else:
        ax.plot(np.full_like(zr, tref), zr, 'k--', label='JWST')
    ax.plot(tkin[keep], z[keep], 'k:', label='Tkin')
    ax.set(title=name, xlabel='Temperature (K)', ylabel='Altitude (km)', ylim=(0, 600))
    ax.legend()
    ax.grid(True)

fig.tight_layout()
fig.savefig('Pluto_compare.png', dpi=160)
plt.show()
