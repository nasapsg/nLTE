from pathlib import Path
import math
import re
import csv

# ---- Edit these values ----
REF_ATM_DIR = Path('ref_atm')
VTS_DIR = Path('vts')
MONTH = 'april'                   # january, april, july, october
LATITUDE = 45                    # -75, -45, -10, 10, 45, 75
DAY_NIGHT = 'day'                # day or night
Z_MIN_KM, Z_MAX_KM, STEP_KM = 0, 200, 5
NLTE_DATABASE = ''               # optional: nlte_config.txt (use exactly its species)
OUTPUT = '../../nlte_atmosphere_earth.txt'
SZA_DEG = None                   # None: read matching GRANADA Tvib file
SOLAR_DISTANCE_AU = 1.0
SURFACE_TEMPERATURE_K = None     # None: archived surface temperature
SURFACE_EMISSIVITY = 1.0
SPACE_TEMPERATURE_K = 2.725
ARGON_N2_RATIO = 0.00934 / 0.78084
# ---------------------------

assert MONTH in ('january', 'april', 'july', 'october')
assert LATITUDE in (-75, -45, -10, 10, 45, 75)
assert DAY_NIGHT in ('day', 'night')
assert 0 <= Z_MIN_KM <= Z_MAX_KM <= 200 and STEP_KM > 0
case = f'{MONTH}{LATITUDE:+d}_{"day" if DAY_NIGHT == "day" else "ngt"}'
pt = (REF_ATM_DIR / f'{case}_pt.dat').read_text().splitlines()
vm = (REF_ATM_DIR / f'{case}.dat').read_text().splitlines()

# Read one labeled 201-value record.
def record(lines, label):
    i = next(i for i, line in enumerate(lines) if line.strip().lower() == label.lower())
    i = next(i for i in range(i + 1, len(lines)) if lines[i].lstrip().startswith('$')) + 1
    values = []
    for line in lines[i:]:
        if len(values) >= 201: break
        values += [float(x.replace('D', 'E')) for x in line.split()]
    if len(values) != 201: raise ValueError(f'Incomplete {label} profile')
    return values

z = record(pt, 'altitude [km]')
p = [100 * v for v in record(pt, 'pressure [hPa]')]
t = record(pt, 'temperature [K]')
if z != record(vm, 'altitude [km]'): raise ValueError('Atmosphere grids differ')

# GRANADA gas profiles are in ppmv.
gas = {}
for i, line in enumerate(vm):
    match = re.fullmatch(r'\s*\d+\s+([A-Za-z][\w:]*)\s*', line)
    if not match: continue
    values = []
    for row in vm[i + 1:]:
        if len(values) >= 201: break
        values += [float(x.replace('D', 'E')) * 1e-6 for x in row.split()]
    if len(values) != 201: raise ValueError(f'Incomplete gas: {match[1]}')
    gas[match[1]] = values
# Ar is not supplied in the original archive.
gas['Ar'] = [v * ARGON_N2_RATIO for v in gas['N2']]
gas['O2M'] = [gas['O2'][i] * (p[i] / (1.380649e-23 * T) * 1e-6) *
                 (5.5e-34 * (T / 300)**-2.6 * gas['N2'][i] +
                  6.9e-34 * (T / 300)**-1.25 * gas['O2'][i] +
                  2.15e-34 * math.exp(345 / T) * gas['O'][i]) / 1e-12
                 for i, T in enumerate(t)]

# Species -> (GRANADA parent gas, terrestrial isotopic fraction).
species = {
    'N2': ('N2', 1), 'O2': ('O2', 1), 'O': ('O', 1), 'Ar': ('Ar', 1),
    'CO2_626': ('CO2', .984204), 'CO2_636': ('CO2', .0110574),
    'CO2_628': ('CO2', .00394707), 'CO2_627': ('CO2', .000733989),
    'CO2_638': ('CO2', .0000443446),
    'H2O_161': ('H2O', .997317), 'H2O_181': ('H2O', .00199983),
    'H2O_171': ('H2O', .000371884), 'HDO': ('H2O', .000310693),
    'O3_666': ('O3', .992901), 'O2M': ('O2M', 1), 'N2O_446': ('N2O', .990333),
    'CO': ('CO', .986544), 'CO_36': ('CO', .0110836),
    'CH4_211': ('CH4', .988274), 'CH4_311': ('CH4', .0111031),
    'NO_46': ('NO', .993974), 'HCN_124': ('HCN', .985114),
    'NO2': ('NO2', 1), 'OH': ('OH', 1), 'HO2': ('HO2', 1),
    'H': ('H:A', 1), 'N': ('N:A', 1), 'O1D': ('O1D:A', 1), 'N2D': ('N2D:A', 1),
}
if NLTE_DATABASE:
    lines = Path(NLTE_DATABASE).read_text().splitlines()
    count = int(next(s for s in lines if s.strip() and not s.lstrip().startswith('#')).split()[0])
    pos = next(i for i, s in enumerate(lines) if s.strip() == '# SPECIES')
    rows = [s.split('#')[0].split() for s in lines[pos + 1:] if s.strip() and not s.lstrip().startswith('#')][:count]
    if len(rows) != count: raise ValueError('Incomplete NLTE species table')
    species = {r[3]: (species[r[3]][0], float(r[4])) for r in rows}
for name, (parent, abundance) in species.items():
    if parent not in gas or not 0 < abundance <= 1: raise ValueError(f'Unmapped species: {name}')

if SZA_DEG is None:
    reference = (VTS_DIR / case / 'kop_vt_0021').read_text().splitlines()
    SZA_DEG = float(next(s.split(':', 1)[1] for s in reference if s.startswith('Solar zenit angle')))
if DAY_NIGHT == 'day' and not 0 <= SZA_DEG < 90: raise ValueError('Daytime solar zenith angle must be < 90 degrees')
airmass = 1 / math.cos(math.radians(SZA_DEG)) if DAY_NIGHT == 'day' else 0.0
surface_t = t[0] if SURFACE_TEMPERATURE_K is None else SURFACE_TEMPERATURE_K
indices = [i for i, height in enumerate(z) if Z_MIN_KM <= height <= Z_MAX_KM and (height - Z_MIN_KM) % STEP_KM == 0]

with open(OUTPUT, 'w') as output:
    output.write(f'''# ----------------------------------------------------------------------
# Earth reference atmosphere for non-LTE calculations.
# Thermal structure and atmospheric composition based on the IG2 reference
# atmospheres adopted by the GRANADA non-LTE climatology (Funke et al., 2012).
# Selected case: {MONTH.capitalize()}, latitude {LATITUDE:+d} degrees, {DAY_NIGHT}time.
# The atmosphere comprises {len(indices)} levels sampled from the original
# 201-level reference profile, from {z[indices[0]]:g} to {z[indices[-1]]:g} km,
# with a vertical sampling interval of {STEP_KM:g} km.
# Pressure is converted from hPa to Pa and gas abundances from ppmv to
# dimensionless volume mixing ratios. Retained profile values are not interpolated.
# Isotopologue abundances are derived from parent gas profiles using
# terrestrial isotopic fractions, assumed constant with altitude.
# Argon abundance is estimated from N2 using an assumed terrestrial Ar/N2 ratio.
# O2M is an effective reservoir for three-body ozone formation, calculated
# from local temperature, number density and N2, O2 and O abundances;
# it is not an independently measured molecular mixing ratio.
# The solar zenith angle is {SZA_DEG:g} degrees, with a star-planet distance
# of {SOLAR_DISTANCE_AU:g} AU. The lower-boundary radiating temperature is {surface_t:g} K.
# References: Funke et al. (2012), J. Quant. Spectrosc. Radiat. Transfer, 113, 1771-1817, doi:10.1016/j.jqsrt.2012.05.001.
# ----------------------------------------------------------------------
# Atmospheric parameters:
# NLEV     : Number of atmospheric levels
# NSPEC    : Number of atmospheric species
# AIRMASS  : Solar airmass (1 = normal incidence; 0 = no direct illumination)
# R_AU     : Star-planet distance [AU]
# TSURF_K  : Lower-boundary radiating temperature [K]
# EMISS    : Lower-boundary thermal emissivity [0-1]
# TSPACE_K : Upper-boundary background radiation temperature [K]
# NAME_i   : Species names in the order of the VMR columns
#
# Atmospheric profile columns:
# Altitude : Geometric altitude [km]
# Pressure : Atmospheric pressure [Pa]
# Tkin     : Kinetic temperature [K]
# VMR_i    : Species volume mixing ratios [dimensionless]
# ----------------------------------------------------------------------
''')
    output.write(f'{len(indices)} {len(species)} {airmass:.10g} {SOLAR_DISTANCE_AU} {surface_t} {SURFACE_EMISSIVITY} {SPACE_TEMPERATURE_K} ' + ' '.join(species) + '\n')
    for i in indices:
        row = [z[i], p[i], t[i]] + [gas[parent][i] * fraction for parent, fraction in species.values()]
        if any(not math.isfinite(v) or v < 0 for v in row) or p[i] <= 0 or t[i] <= 0: raise ValueError(f'Invalid profile at {z[i]} km')
        output.write(f'{z[i]:.1f} {p[i]:.10e} {t[i]:.5f} ' + ' '.join(f'{v:.10e}' for v in row[3:]) + '\n')
print(f'{OUTPUT} | {case} | SZA {SZA_DEG:g}° | {len(indices)} levels | {len(species)} species')

# GRANADA vibrational temperatures for the same case and altitude grid.
profiles = []
for path in sorted((VTS_DIR / case).glob('kop_vt_[0-9][0-9][0-9][0-9]')):
    lines = path.read_text().splitlines()
    if record(lines, 'Level altitudes [km]') != z: raise ValueError(f'Tvib grid differs: {path}')
    lines = [s.strip() for s in lines if s.strip()]
    flag = lines.index('vibrational temperatures (F) or population ratios r (T)')
    if lines[flag + 2] != 'F': raise ValueError(f'Not a Tvib file: {path}')
    start = lines.index('total number of following profiles') + 3
    count = int(lines[start - 1])
    blocks = [i for i in range(start, len(lines)) if lines[i].startswith('$')]
    if len(blocks) != count: raise ValueError(f'Incomplete Tvib records: {path}')
    mol, iso = int(path.name[-4:-1]), int(path.name[-1])
    for j, end in zip(blocks, blocks[1:] + [len(lines)]):
        label, energy = lines[j][1:].strip().rsplit(None, 1)
        if int(lines[j + 1]) != 10 * mol + iso: raise ValueError(f'Molecule/isotope mismatch: {path}')
        level = int(lines[j + 2])
        values = [float(x.replace('D', 'E')) for row in lines[j + 3:end] for x in row.split()]
        if len(values) != len(z) or any(not math.isfinite(v) for v in values): raise ValueError(f'Invalid Tvib profile: {path}, level {level}')
        profiles.append((mol, iso, level, ' '.join(label.split()), float(energy), values))
if not profiles: raise ValueError(f'No Tvib profiles for {case}')

TVIB_OUTPUT = Path(f'nlte_tvibs_earth.csv')
with TVIB_OUTPUT.open('w', newline='') as output:
    writer = csv.writer(output)
    writer.writerow(['z_km', 'P_Pa', 'Tkin_K', 'MOL', 'ISO', 'GRANADA_VID', 'quantum_label', 'E_cm-1', 'Tvib_K'])
    for mol, iso, level, label, energy, values in profiles:
        for i in indices:
            writer.writerow([z[i], p[i], t[i], mol, iso, level, label, energy, values[i]])
print(f'{TVIB_OUTPUT} | {case} | {len(indices)} levels | {len(profiles)} Tvib profiles')
