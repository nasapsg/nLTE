import os
import numpy as np
import matplotlib.pyplot as plt

os.system('cp ../../nlte_tvibs.txt .')
model_file = 'nlte_tvibs.txt'
reference_file = 'nlte_tvibs_earth.csv'

match = {'CO2_626': (2,1), 'CO2_636': (2,2), 'CO2_628': (2,3),
         'N2': (22,1), 'O2': (7,1), 'CO': (5,1), 'NO_46': (8,1),
         'O3_666': (3,1), 'H2O_161': (1,1)}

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
refs = np.genfromtxt(reference_file, delimiter=',', names=True, dtype=None, encoding='utf-8')

co2 = [('CO2_626',47,2,r'$\nu_2$'), ('CO2_626',43,4,r'$2\nu_2$ ($l=2$)'),
       ('CO2_626',3,9,r'$\nu_3$'), ('CO2_626',1,16,r'$\nu_2+\nu_3$'),
       ('CO2_636',25,2,r'$\nu_2$'), ('CO2_628',2,2,r'$\nu_2$'),
       ('N2',1,2,'v=1'), ('O2',2,2,'v=1')]
other = [('CO',4,2,'v=1'), ('CO',3,3,'v=2'),
         ('NO_46',4,12,r'$\Omega=1/2$, v=1'), ('NO_46',5,13,r'$\Omega=1/2$, v=2'),
         ('O3_666',4,5,r'$\nu_3$'), ('O3_666',6,8,r'$\nu_2+\nu_3$'),
         ('H2O_161',1,2,r'$\nu_2$'), ('H2O_161',5,5,r'$\nu_3$')]

for filename, panels in [('Earth_CO2_N2_O2.png', co2), ('Earth_CO_NO_O3_H2O.png', other)]:
    fig, axes = plt.subplots(2,4,figsize=(12,8), sharey=True)
    for ax, (mol, psg, vid, lev) in zip(axes.flat, panels):
        zlo, zhi = 0, 200
        keep = (z >= zlo) & (z <= zhi)
        ax.plot(tkin[keep], z[keep], 'k:', label='Tkin')
        sid = lookup[mol,psg]
        ax.plot(data[keep,columns.index(f'Tvib_SID{sid}_K')], z[keep],
                color='C0', label=f'PSG {psg}')
        m, iso = match[mol]
        r = refs[(refs['MOL']==m) & (refs['ISO']==iso) & (refs['GRANADA_VID']==vid)]
        zz, tt = r['z_km'], r['Tvib_K']
        mask = (zz>=zlo)&(zz<=zhi)
        k = np.argsort(zz[mask])
        ax.plot(tt[mask][k], zz[mask][k], '--', color='tab:orange', marker='.',
                markevery=10, label=f'GRANADA {vid}')
        name = mol.replace('_',' ') if mol.startswith('CO2_') else mol.split('_')[0]
        ax.set(title=name+'  '+lev, ylim=(zlo,zhi))
        ax.grid(alpha=.25)
        ax.legend(fontsize=7)
    fig.supxlabel('Temperature (K)')
    fig.supylabel('Altitude (km)')
    fig.tight_layout(pad=0.8, w_pad=0.2, h_pad=1.0)
    fig.subplots_adjust(wspace=0.06)
    fig.savefig(filename,dpi=180)
plt.show()
