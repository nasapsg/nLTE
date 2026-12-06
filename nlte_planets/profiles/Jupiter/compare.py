import os
import numpy as np
import matplotlib.pyplot as plt

#os.system('cp ../../nlte_tvibs.txt .')
file = 'nlte_tvibs.txt'
ref_file = 'Jupiter_Sanchez_Fig2.csv'

sid_nu2nu4 = None
sid_nu1 = None
sid_nu3 = None
sid_2nu2 = None
sid_nu3nu4 = None
sid_nu2nu3 = None
sid_13nu3 = None
sid_c2h2_nu5 = None

for line in open(file):
    if line.startswith('# SID='):
        words = line[2:].split()
        vals = {}
        for w in words:
            if '=' in w:
                k, v = w.split('=', 1)
                vals[k] = v
        sid = int(vals['SID'])
        spid = int(vals['SPID'])
        psgvid = int(vals['PSGVID'])
        if spid == 3 and psgvid == 7: sid_nu2nu4 = sid
        if spid == 3 and psgvid == 10: sid_nu1 = sid
        if spid == 3 and psgvid == 9: sid_nu3 = sid
        if spid == 3 and psgvid == 11: sid_2nu2 = sid
        if spid == 3 and psgvid == 23: sid_nu3nu4 = sid
        if spid == 3 and psgvid == 27: sid_nu2nu3 = sid
        if spid == 4 and psgvid == 11: sid_13nu3 = sid
        if spid == 7 and psgvid == 6: sid_c2h2_nu5 = sid
    if line.startswith('# z_km'):
        header = line[2:].split()

levels = [
    (r'$^{12}$CH$_4$ $\nu_2+\nu_4$', sid_nu2nu4, 'CH4_12_nu2_nu4_K'),
    (r'$^{12}$CH$_4$ $\nu_1$', sid_nu1, 'CH4_12_nu1_K'),
    (r'$^{12}$CH$_4$ $\nu_3$', sid_nu3, 'CH4_12_nu3_K'),
    (r'$^{12}$CH$_4$ $2\nu_2$', sid_2nu2, 'CH4_12_2nu2_K'),
    (r'$^{12}$CH$_4$ $\nu_3+\nu_4$', sid_nu3nu4, 'CH4_12_nu3_nu4_K'),
    (r'$^{12}$CH$_4$ $\nu_2+\nu_3$', sid_nu2nu3, 'CH4_12_nu2_nu3_K'),
    (r'$^{13}$CH$_4$ $\nu_3$', sid_13nu3, 'CH4_13_nu3_K'),
    (r'C$_2$H$_2$ $\nu_5$', sid_c2h2_nu5, None),
]

data = np.loadtxt(file, comments='#')
ref = np.genfromtxt(ref_file, delimiter=',', names=True)
p = data[:, header.index('P_Pa')] / 100.0
tkin = data[:, header.index('Tkin_K')]

c2h2_p = 1.0e-4
k = np.argmin(np.abs(np.log10(p) - np.log10(c2h2_p)))
c2h2_x = tkin[k] - 100.0

fig, axes = plt.subplots(2, 4, figsize=(13.6, 7.2), dpi=120, sharey=True)
for ax, (title, sid, ref_col) in zip(axes.flat, levels):
    ax.plot(data[:, header.index(f'Tvib_SID{sid}_K')], p, lw=1.8, color='C0')
    ax.plot(tkin, p, 'k:', lw=1.3)
    if ref_col is not None:
        ax.plot(ref[ref_col], ref['Pressure_mbar'], '--', lw=1.6, color='C1')
    else:
        ax.scatter(c2h2_x, c2h2_p, color='crimson')
    ax.set_title(title, fontsize=11)
    ax.set_yscale('log')
    ax.invert_yaxis()
    ax.set_ylim(1.0e3, 5.0e-7)
    ax.set_xlim(110, 400)
    ax.grid(True, which='both', alpha=0.25)

for ax in axes[:, 0]: ax.set_ylabel('Pressure (mbar)')
for ax in axes[1, :]: ax.set_xlabel('Temperature (K)')

handles = [
    plt.Line2D([0], [0], color='C0', lw=1.8),
    plt.Line2D([0], [0], color='C1', lw=1.6, ls='--'),
    plt.Line2D([0], [0], color='k', lw=1.3, ls=':'),
    plt.Line2D([0], [0], color='crimson', marker='x', lw=1.2, linestyle='None', markersize=7),
]
fig.tight_layout()
fig.savefig('Jupiter_compare.png')
plt.show()
