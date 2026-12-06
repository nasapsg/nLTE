import os
import numpy as np
import matplotlib.pyplot as plt

#os.system('cp ../../nlte_tvibs.txt .')
model_file = 'nlte_tvibs.txt'
reference_file = 'titan_reference_tvibs.csv'

match = {
    'CH4_211': {'0001':[2], '0002':[5,3,4], '0003':[13,14], '0004':[35],
                '0010':[9], '0011':[23,24,25,30], '0110':[27,28], '0020':[40],
                '0012':[37], '0111':[54], '0100':[6], '0101':[7,8], '0102':[19], '0200':[11,12], '1000':[10], '1001':[20]},
    'HCN_124': {'0110':[2], '0200':[8], '0220':[1], '1000':[10], '0310':[3],
                '1110':[4], '0001':[9], '1200':[11], '0111':[15], '1001':[32], '0002':[72]},
    'C2H2_1221': {'v3':[65]}}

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

ch4 = [('0001','0100'), ('0002','0101'), ('0003','0004'), ('0102','0200'),
       ('0010','0011'), ('0110','0020'), ('0012','0111'), ('1000','1001')]
hcn = [('0110',), ('0200','0220'), ('1000','0310'), ('1110',),
       ('0001','1200'), ('0111','1001'), ('0002',)]

for filename, panels in [
    ('Titan_CH4.png', [('CH4_211',p) for p in ch4]),
    ('Titan_HCN_C2H2.png', [('HCN_124',p) for p in hcn]+[('C2H2_1221',('v3',))])]:
    fig, axes = plt.subplots(2,4,figsize=(12,8), sharey=True)
    for ax, (mol, levels) in zip(axes.flat, panels):
        zlo, zhi = (200,1400) if mol == 'CH4_211' else (100,1200)
        keep = (z >= zlo) & (z <= zhi)
        ax.plot(tkin[keep], z[keep], 'k:', label='Tkin')
        levels = [lev for lev in levels if any((mol, psg) in lookup for psg in match[mol].get(lev, []))]
        for i, lev in enumerate(levels):
            for j, psg in enumerate(match[mol][lev]):
                if (mol, psg) not in lookup: continue
                sid = lookup[mol,psg]
                ax.plot(data[keep,columns.index(f'Tvib_SID{sid}_K')], z[keep],
                        color=f'C{i}', ls=['-','-.',':','--'][j%4], label=f'{lev} PSG {psg}')
            r = refs[(refs['molecule']==mol) & (refs['level']==lev)]
            for source in np.unique(r['source']):
                if source == 'Dinelli2019' and mol != 'C2H2_1221': continue
                for sza in np.unique(r['SZA_deg'][r['source']==source]):
                    if mol == 'C2H2_1221' and sza != 60: continue
                    for fnum in np.unique(r['figure'][(r['source']==source)&(r['SZA_deg']==sza)]):
                        p = r[(r['source']==source)&(r['SZA_deg']==sza)&(r['figure']==fnum)]
                        zz, tt = p['altitude_km'].astype(float), p['Tvib_K'].astype(float)
                        k = np.argsort(zz[(zz>=zlo)&(zz<=zhi)])
                        mask = (zz>=zlo)&(zz<=zhi)
                        ax.plot(tt[mask][k], zz[mask][k], '--', color=f'C{i}', marker='.',
                                markevery=10, label=f'{lev} {source} ({sza}°)')
        ax.set(title=mol.split('_')[0]+'  '+' / '.join(levels), ylim=(zlo,zhi))
        ax.grid(alpha=.25)
        ax.legend(fontsize=7)
    fig.supxlabel('Temperature (K)')
    fig.supylabel('Altitude (km)')
    fig.tight_layout(pad=0.8, w_pad=0.2, h_pad=1.0)
    fig.subplots_adjust(wspace=0.06)
    fig.savefig(filename,dpi=180)
plt.show()
