import os
import numpy as np

mols  = [ 'oh',  'nh',  'cn',  'ch', 'c2',      'co', 'co_1217', 'co_1218', 'co_1316',   'co_uv',  'co_uvc',  'sio']  # Molecules to process
wrh   = [    1,     1,     1,     1,    1,         0,         2,         2,        2 ,         2,         2,      2]  # Heliocentric dependence or RH dependence (0:T+dRH, 1:RH+dRH, 2:T)
gmins = [1e-12, 1e-12,  1e-9, 1e-12, 1e-7,     1e-12,     1e-13,     1e-13,     1e-13,     1e-13,     1e-13,  1e-10]  # g-factor to save (0 means compute rotational tables only)
xisos = [ 1.00,  1.00,  1.00,  1.00, 1.00,9.86544e-1,3.67867e-4,1.97822e-3,1.10836e-2,9.86544e-1,9.86544e-1,   1.00]  # Isotopic abundance

# Parameters
Tmin=1.0               # Minimum rotational temperature to compute [K]
Tmax=300.0             # Maximum temperature
Tstp=1                 # Temperature spacing [K]
fmin=400               # Minimum frequency to print [cm-1]
fmax=100000            # Maximum frequency to print [cm-1]
hmin=-60.0             # Minimum comet-Sun relative velocity [km/s]
hmax= 60.0             # Maximum comet-Sun relative velocity [km/s]
h0  = -10              # Base comet-Sun relative velocity [km/s]
update = 0             # Update flag
rhs = ['0.25','0.35','0.50','0.71','1.00','1.41','2.00','2.83','4.00','5.66']

# Iterate through molecules
fb = open('list.txt','w')
for imol in range(len(mols)):
    # Compute rotational tables
    print(mols[imol])
    cmd = 'model %s %.1f %.1f %.1f %.1f %.1f %.1f %.3e %.1f' % (mols[imol], 100.0, 100.0, -10, -10, 0, 0, 0, 0)
    if update: os.system(cmd)

    if wrh[imol]==1:
        fb.write('%-8s %s %s 0  %.1f %.1f 1.0  %.1f %.1f %.2e  %s\n' % (mols[imol],rhs[0],rhs[-1], hmin,hmax, fmin,fmax,gmins[imol],'none'))
    elif wrh[imol]==0:
        fb.write('%-8s %.1f %.1f %.1f  %.1f %.1f 1.0  %.1f %.1f %.2e  %s\n' % (mols[imol],Tmin,Tmax,Tstp, hmin,hmax, fmin,fmax,gmins[imol],'none'))
    elif wrh[imol]==2:
        fb.write('%-8s %.1f %.1f %.1f  %.1f %.1f 1.0  %.1f %.1f %.2e  %s\n' % (mols[imol],Tmin,Tmax,Tstp, h0,h0, fmin,fmax,gmins[imol],'none'))
    else:
        exit()        

    # Compute fluorescence models
    if update: os.system('rm -Rf ../../data/%s' % mols[imol])
    if os.path.isdir('../../data/%s' % mols[imol]): continue
    if mols[imol][0:2]!='co': continue
    os.system('mkdir ../../data/%s' % mols[imol])
    if wrh[imol]==1:
        for rh in rhs:
            cmd = 'model %s %.1f %.1f %.1f %.1f %.1f %.1f %.3e %s %.5e' % (mols[imol], Tmin, Tmax, hmin, hmax, fmin, fmax, gmins[imol], rh, xisos[imol])
            os.system(cmd)
        #Endfor
    elif wrh[imol]==0:
        cmd = 'model %s %.1f %.1f %.1f %.1f %.1f %.1f %.3e 1.0 %.5e' % (mols[imol], Tmin, Tmax, hmin, hmax, fmin, fmax, gmins[imol], xisos[imol])
        os.system(cmd)
    elif wrh[imol]==2:
        cmd = 'model %s %.1f %.1f %.1f %.1f %.1f %.1f %.3e 1.0 %.5e' % (mols[imol], Tmin, Tmax, h0, h0, fmin, fmax, gmins[imol], xisos[imol])
        os.system(cmd)
    else:
        exit()
    #Endelse
#Endfor
fb.close()
