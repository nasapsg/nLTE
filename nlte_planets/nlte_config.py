# -----------------------------------------------------------------------------
# Non-LTE: spectroscopy and state-resolved collisional rate generator
# Geronimo Villanueva, NASA-GSFC
# Latest updated on 29 November 2026
# -----------------------------------------------------------------------------
import math
from pathlib import Path

# Parameters
planet = 'Jupiter'
opacity_type = '_H2' # '' '_H2' '_He' '_CO2' 
opacity_mode = 'corrk'
opacity_temp = 'trans'
opacity_dir = 'spec'
vibrational_dir = 'spec'
star_temperature = 5772.0 # [K]
star_radius = 1.0 # Solar radii [Rsun]

# Species: five CO2 isotopologues plus N2, O2, O, Ar and CO.
# Each entry gives (PSG molecule ID, isotope ID, HITRAN abundance), then
# the explicitly retained PSG vibrational-level IDs in model order.
species_catalog = {
    'CO2_626':   ((2, 1, 0.984204), [69, 47, 48, 43, 29, 3, 1, 7, 11, 9, 30, 31, 18, 4, 26, 5, 39, 16, 13, 35, 36, 63, 61, 87]),
    'CO2_636':   ((2, 2, 0.0110574), [39, 25, 1, 26, 21, 13, 14, 17, 5, 34, 35, 53]),
    'CO2_628':   ((2, 3, 0.00394707), [1, 2, 8, 3, 5, 4, 6, 22, 7, 34, 35, 30]),
    'CO2_627':   ((2, 4, 0.000733989), [1, 2, 5, 3, 18, 4]),
    'CO2_638':   ((2, 5, 0.0000443446), [1, 2, 16, 13, 6, 23]),

    'H2O_161':   ((1, 1, 0.997317), [2, 1, 3, 4, 5, 6, 8, 7, 9, 10, 11, 14, 13, 15, 12, 19, 17, 20, 16, 18, 27]),
    'H2O_181':   ((1, 2, 0.00199983), [2, 1]),
    'H2O_171':   ((1, 3, 0.000371884), [1, 3]),
    'HDO':       ((1, 4, 0.000310693), [1, 2, 3, 4, 5, 10]),

    'O3_666':    ((3, 1, 0.992901), [1, 2, 4, 3, 5, 6, 12, 11, 15, 7, 8, 9, 16, 13, 22, 23, 38]),
    'N2O_446':   ((4, 1, 0.990333), [2, 4, 3, 1, 9, 12, 16, 31]),

    'CO':        ((5, 1, 0.986544), [5, 4, 3, 2]),
    'CO_36':     ((5, 2, 0.0110836), [5, 4, 3, 2]),

    'CH4_211':   ((6, 1, 0.988274), [1, 2, 6, 5, 3, 4, 7, 8, 10, 9, 11, 12, 13, 14, 19, 20, 23, 24, 25, 27, 28, 30, 35, 37, 54, 40, 15]),
    'CH4_311':   ((6, 2, 0.0111031), [1, 2, 5, 11, 3, 10, 8, 7, 4, 6, 12, 9]),
    'CH3D':      ((6, 3, 0.000615751), [1, 2, 3, 4, 5, 7, 8, 13, 14]),

    'NO_46':     ((8, 1, 0.993974), [6, 1, 4, 3, 5, 2]),
    'HCN_124':   ((23, 1, 0.985114), [12, 2, 8, 1, 10, 3, 4, 9, 11, 15, 32, 72]),
    'C2H2_1221': ((26, 1, 0.977599), [43, 5, 6, 2, 26, 8, 19, 16, 82, 65, 140, 146, 93, 145]),
    'C2H6_1221': ((27, 1, 0.976990), [4, 3, 1, 5, 6, 8, 7, 10, 13, 11, 9, 14, 15, 18, 16]),

    'N2':        ((22, 1, 1.0), [2, 1]),
    'O2':        ((7, 1, 1.0), [1, 2]),

    'O':         ((0, 1, 1.0), []),   # Ground-state atomic oxygen; O(3P) collider and chemical reactant
    'O1D':       ((0, 1, 1.0), []),   # Excited atomic oxygen O(1D); electronic-to-vibrational energy transfer
    'NO2':       ((0, 1, 1.0), []),   # Nitrogen dioxide reservoir; chemical excitation of NO
    'N':         ((0, 1, 1.0), []),   # Ground-state atomic nitrogen N(4S); chemical excitation of NO
    'N2D':       ((0, 1, 1.0), []),   # Excited atomic nitrogen N(2D); chemical excitation of NO
    'O2M':       ((0, 1, 1.0), []),   # Effective O2-M reservoir for three-body ozone formation and vibrational excitation
    'Ar':        ((0, 1, 1.0), []),   # Argon collider reservoir
    'H2':        ((0, 1, 1.0), []),   # H2 collider reservoir; vibration not solved
    'He':        ((0, 1, 1.0), []),   # Helium collider reservoir
    'H':         ((0, 1, 1.0), []),   # Atomic hydrogen collider reservoir
}

planet_species = {
    'Venus':  ('CO2_626', 'CO2_636', 'CO2_628', 'CO2_627', 'CO2_638', 'CO', 'CO_36', 'N2', 'O2', 'O', 'Ar', 'H2O_161'),
    'Earth':  ('N2', 'O2', 'O', 'Ar', 'CO2_626', 'CO2_636', 'CO2_628', 'H2O_161', 'O3_666', 'CO', 'NO_46', 'NO2', 'N', 'N2D', 'O1D', 'O2M'),
    'Mars':   ('CO2_626', 'CO2_636', 'CO2_628', 'CO2_627', 'CO2_638', 'CO', 'N2', 'O2', 'O', 'Ar'),
    'Jupiter':('H2', 'He', 'CH4_211', 'CH4_311', 'CO', 'H', 'C2H2_1221', 'C2H6_1221'),
    'Titan':  ('N2', 'CH4_211', 'CH4_311', 'HCN_124', 'C2H2_1221', 'C2H6_1221', 'CO'),
    'Pluto':  ('N2', 'CH4_211', 'CH4_311', 'CO', 'HCN_124', 'C2H2_1221', 'C2H6_1221')
}

selected_species = planet_species[planet]
if set(selected_species) - species_catalog.keys(): raise ValueError('Missing from spectroscopy catalog: ' + ', '.join(sorted(set(selected_species) - species_catalog.keys())))
if len(selected_species) != len(set(selected_species)): raise ValueError('Duplicate species in selection')
species_catalog = {name: species_catalog[name] for name in selected_species}

# Spectroscopic inputs: original PSG .vib and .band files, or the existing
output = Path('nlte_config.txt')
tgrid = [50, 75, 100, 125, 150, 175, 200, 225, 250, 275, 300, 350, 400, 500, 750, 1000]
tref = 296.0
c2 = 1.4387768775039338
light = 2.99792458e10
species = [(spid, metadata[0], metadata[1], name, metadata[2]) for spid, (name, (metadata, ids)) in enumerate(species_catalog.items(), 1)]
states = []
bands = []
qgrid = [40, 70, 100, 130, 150, 180, 210, 250, 290, 340, 400, 470, 550, 640, 750, 880, 1000, 1200, 1500, 2000]
qvib_table = {}

# -----------------------------------------------
# Spectroscopic tables: selected vibrational levels and radiative bands.
# Aul is converted from 296 K band strengths using vibrational Q(T),
# source isotope abundance, upper degeneracy and the stimulated-emission term.
# Use consistent PSG files: Aul/nu^3 also serves as a squared-moment proxy.
# -----------------------------------------------
psgdir = Path(vibrational_dir)
raw_available = psgdir.is_dir() and all(list(psgdir.glob(f'hitran{metadata[0]:02d}-{metadata[1]:02d}*.vib')) and list(psgdir.glob(f'hitran{metadata[0]:02d}-{metadata[1]:02d}*.band')) for metadata, ids in species_catalog.values() if ids)
if raw_available:
    for spid, (name, (metadata, ids)) in enumerate(species_catalog.items(), 1):
        if not ids:
            qvib_table[spid] = [1.0] * len(qgrid)
            continue
        mol, iso, abundance = metadata
        vib_file = sorted(psgdir.glob(f'hitran{mol:02d}-{iso:02d}*.vib'))[-1]
        band_file = sorted(psgdir.glob(f'hitran{mol:02d}-{iso:02d}*.band'))[-1]
        vib = {}
        for line in vib_file.read_text().splitlines():
            if not line.strip() or line.lstrip().startswith('#'): continue
            p = line.split()
            psg_id = int(p[0])
            energy = float(p[1])
            g = int(p[2])
            label = ' '.join(p[3:])
            if g <= 0 or not label: raise ValueError(f'{name}: invalid gvib or label for PSG level {psg_id}')
            vib[psg_id] = (energy, g, label)
        if len(ids) != len(set(ids)) or any(psg_id not in vib for psg_id in ids): raise ValueError(f'{name}: missing or duplicate PSG level ID')
        qvib = sum(g * math.exp(-c2 * energy / tref) for energy, g, label in vib.values())
        qvib_table[spid] = [sum(g * math.exp(-c2 * energy / T) for energy, g, label in vib.values()) for T in qgrid]
        if name == 'C2H6_1221':
            qvib = 1.3942802205125
            qvib_table[spid] = [1.00003066371398, 1.00265039222902, 1.01609373310291, 1.04376742625009, 1.06952397582416, 1.11772683544268, 1.17619148080814, 1.26867085343863, 1.37676368995163, 1.53280875279824, 1.82568354175967, 2.32379811519933, 3.18017581675721, 4.70279598179469, 7.89416413415801, 15.1034254601606, 28.0506427343662, 80.0193771917348, 380.947044756756, 4499.38382373235]
        sid_by_psg = {}
        for vid, psg_id in enumerate(ids, 1):
            energy, g, label = vib[psg_id]
            sid = len(states) + 1
            sid_by_psg[psg_id] = sid
            states.append((sid, spid, vid, psg_id, energy, g, label))
        # HITRAN strengths; ExoMol optionally overrides by quantum label.
        strengths = {}
        for line in band_file.read_text().splitlines():
            if not line.strip() or line.lstrip().startswith('#'): continue
            p = line.split()
            low, up = int(p[1]), int(p[2])
            if low in sid_by_psg and up in sid_by_psg and vib[up][0] > vib[low][0]: strengths[low, up] = float(p[0])

        strengths_original = strengths.copy()
        exofile = psgdir / f'exomol{mol:02d}-{iso:02d}.band'
        if exofile.is_file():
            by_label = {vib[k][2]: k for k in ids}
            if len(by_label) != len(ids): raise ValueError(f'{name}: duplicate selected quantum labels')
            with exofile.open() as source:
                for p in (line.split() for line in source):
                    if len(p) < 7 or p[0].startswith('#'): continue
                    low, up = (by_label.get(s.replace(',T1', ',F1').replace(',T2', ',F2')) for s in p[5:7])
                    if low is None or up is None or vib[up][0] <= vib[low][0]: continue
                    dl, du = float(p[3]) - vib[low][0], float(p[4]) - vib[up][0]
                    new = float(p[0])
                    ok = max(abs(dl), abs(du)) <= 40.0
                    if ok: strengths[low, up] = new

        for (low, up), s296 in strengths.items():
            e_low = vib[low][0]
            e_up, g_up, label = vib[up]
            nu = e_up - e_low
            aul = 8 * math.pi * light * nu**2 * s296 * qvib * math.exp(c2 * e_low / tref) / (abundance * g_up * -math.expm1(-c2 * nu / tref))
            aul_original = 8 * math.pi * light * nu**2 * strengths_original.get((low, up), 0.0) * qvib * math.exp(c2 * e_low / tref) / (abundance * g_up * -math.expm1(-c2 * nu / tref))
            bands.append((len(bands) + 1, sid_by_psg[up], sid_by_psg[low], aul, aul_original))

else:
    if not output.exists(): raise FileNotFoundError(f'Neither PSG raw inputs in {psgdir} nor {output.name} are available')
    species = []
    tgrid = []
    section = ''
    for line in output.read_text().splitlines():
        if line.startswith('# SPECIES'): section = 'species'; continue
        if line.startswith('# VIBRATIONAL STATES'): section = 'states'; continue
        if line.startswith('# RADIATIVE BANDS'): section = 'bands'; continue
        if line.startswith('# KINETIC TEMPERATURE GRID'): section = 'grid'; continue
        if line.startswith('# VIBRATIONAL PARTITION FUNCTIONS'): section = 'qvib'; continue
        if line.startswith('# REACTIONS'): break
        if not line.strip() or line.lstrip().startswith('#'): continue
        p = line.split('#', 1)[0].split()
        if section == 'species': species.append((int(p[0]), int(p[1]), int(p[2]), p[3], float(p[4])))
        if section == 'states': states.append((int(p[0]), int(p[1]), int(p[2]), int(p[3]), float(p[4]), float(p[5]), line.split('#', 1)[1].strip().split()[0]))
        if section == 'bands': bands.append((int(p[0]), int(p[1]), int(p[2]), float(p[3]), float(p[4]) if len(p) > 4 else 0.0))
        if section == 'grid': tgrid = [float(x) for x in p]
        if section == 'qvib':
            if p[0] == 'QVIB':
                if int(p[1]) != len(qgrid) or [float(x) for x in p[2:]] != qgrid: raise ValueError('Invalid fallback QVIB grid')
            else:
                spid = int(p[0])
                if spid in qvib_table: raise ValueError('Duplicate fallback QVIB row')
                qvib_table[spid] = [float(x) for x in p[1:]]

if {name for spid, mol, iso, name, abundance in species} != set(species_catalog): raise ValueError('Fallback input species do not match the selected composition; use the PSG .vib and .band files')
if len({x[0] for x in states}) != len(states): raise ValueError('Duplicate vibrational state ID')
if set(qvib_table) != {spid for spid, mol, iso, name, abundance in species}: raise ValueError('Missing full QVIB tables; regenerate from matching PSG .vib and .band files')
for spid, mol, iso, name, abundance in species:
    selected = sorted((vid, psg_id, energy, g) for sid, state_spid, vid, psg_id, energy, g, label in states if state_spid == spid)
    if [psg_id for vid, psg_id, energy, g in selected] != species_catalog[name][1]: raise ValueError(f'{name}: fallback level selection differs; regenerate from PSG files')
    if len(qvib_table[spid]) != len(qgrid) or any(not math.isfinite(q) or q <= 0 for q in qvib_table[spid]): raise ValueError(f'{name}: invalid full QVIB table')
    if any(q < (1.0 - 1e-10) * sum(g * math.exp(-c2 * energy / T) for vid, psg_id, energy, g in selected) for T, q in zip(qgrid, qvib_table[spid])): raise ValueError(f'{name}: full QVIB smaller than modeled partition function')

co2_spids = [spid for spid, mol, iso, name, abundance in sorted(species, key=lambda x: x[2]) if mol == 2]
if co2_spids and 'CO2_626' not in species_catalog: raise ValueError('CO2 rate normalization requires CO2_626')
co2_states = [state for state in states if state[1] in co2_spids]
spid_by_name = {name: spid for spid, mol, iso, name, abundance in species}
state_by_order = {(spid, vid): sid for sid, spid, vid, psg_id, energy, g, label in states}
state_by_label = {(spid, label): sid for sid, spid, vid, psg_id, energy, g, label in states}
energy_by_sid = {sid: energy for sid, spid, vid, psg_id, energy, g, label in states}
g_by_sid = {sid: g for sid, spid, vid, psg_id, energy, g, label in states}
band_a = {(up, low): aul for bid, up, low, aul, aul_original in bands}
reactions = []
family_counts = []

# -----------------------------------------------
# Collisional reactions: A(i)+M(j) -> A(k)+M(l), reverse flag REV=1.
# SID=0 denotes an unresolved collider reservoir; otherwise both state IDs
# are explicitly tracked. Each family appends the 16 forward k(T) values.
# -----------------------------------------------

# -----------------------------------------------------------------------------
# V-T RELAXATION AND MIXED RELAXATION PROCESSES
# -----------------------------------------------------------------------------

# CO2 bending-mode V-T quenching
# Goussev (2002), C.9; bending quenching.
# CO2(n,l,v3)+M -> CO2(n-1,l',v3)+M; |delta l|=1.
# Goussev (2002) Eq. C.9 / Table C.5: molecular 4*K_M*Rul^2/R02201,01101^2;
# atomic O K_O*Rul^2/R01101,00001^2. Here Rul^2 is proxied by Aul/nu^3.
# This model instead normalizes each collider's fundamental k1(T) to data,
# then sets k_ul=k1(T)*gamma_n*(Rul^2/Rfund^2)/mean_n(200 K).
# gamma_n = (1,3,4.5,6) for molecular colliders; (1,1,1,1) for O.
# gamma(n>=3) and isotope/state extensions are model assumptions, not data.
# CO2: Lunt, Wickham-Jones & Simpson (1985), Chem. Phys. Lett. 115, 60-64.
# CO: Taine, Lepoutre & Louis (1978), Chem. Phys. Lett. 58, 611-615,
# Fig. 2 (digitized pressure-decay rates, converted using ideal-gas density).
# N2/O2: Goussev Table C.5 / Shved et al. (1998); atomic O: Funke et al.
# (2012) atmospheric prescription. Low-T log-slope continuation is an extrapolation;
# molecular/CO2 high-T tails use the normalized Goussev analytic shape.
start = len(reactions)
ref_fund_up = state_by_label[(co2_spids[0], '0.1.1.0.1')] if co2_spids else None
ref_fund_low = state_by_order[(co2_spids[0], 1)] if co2_spids else None
ref_fund_moment = band_a[(ref_fund_up, ref_fund_low)] / (energy_by_sid[ref_fund_up] - energy_by_sid[ref_fund_low])**3 if co2_spids else 1.0
c9_transitions = []
for upper_sid, spid, vid, psg_id, upper_energy, upper_g, upper_label in co2_states:
    upper_v = upper_label.split('.')
    if len(upper_v) != 5 or not all(v.isdigit() for v in upper_v): continue
    n = 2 * int(upper_v[0]) + int(upper_v[1])
    for lower_sid, lower_spid, lower_vid, lower_psg, lower_energy, lower_g, lower_label in co2_states:
        lower_v = lower_label.split('.')
        if lower_spid != spid or lower_energy >= upper_energy or len(lower_v) != 5 or not all(v.isdigit() for v in lower_v): continue
        if 2 * int(lower_v[0]) + int(lower_v[1]) != n - 1 or int(lower_v[3]) != int(upper_v[3]) or abs(int(upper_v[2]) - int(lower_v[2])) != 1: continue
        if band_a.get((upper_sid, lower_sid), 0.0) <= 0.0: continue
        moment_ratio = (band_a[(upper_sid, lower_sid)] / (upper_energy - lower_energy)**3) / ref_fund_moment
        c9_transitions.append((upper_sid, spid, upper_g, upper_energy, upper_label, lower_sid, n, moment_ratio))

c9_group = {}
for upper_sid, spid, upper_g, upper_energy, upper_label, lower_sid, n, moment_ratio in c9_transitions:
    if co2_spids and spid == co2_spids[0] and int(upper_label.split('.')[3]) == 0: c9_group[(n, upper_sid)] = (upper_energy, upper_g, c9_group.get((n, upper_sid), (0.0, 0.0, 0.0))[2] + moment_ratio)

c9_mean = {}
for n in (1, 2, 3, 4):
    group = [(energy, g, strength) for (polyad, sid), (energy, g, strength) in c9_group.items() if polyad == n]
    if not group:
        if not co2_spids: continue
        raise ValueError(f'Missing reference Fermi polyad n={n}')
    emin = min(energy for energy, g, strength in group)
    partition = sum(g * math.exp(-c2 * (energy - emin) / 200.0) for energy, g, strength in group)
    c9_mean[n] = sum(g * math.exp(-c2 * (energy - emin) / 200.0) * strength for energy, g, strength in group) / partition
    if not math.isfinite(c9_mean[n]) or c9_mean[n] <= 0.0: raise ValueError(f'Invalid Fermi normalization at n={n}')

lunt_points = [(175.0, 3.3e-15), (200.0, 2.8e-15), (225.0, 2.9e-15), (250.0, 3.5e-15), (275.0, 4.5e-15), (295.0, 5.6e-15)]
co_points = [(T, q * 1.380649e-23 * T * 1.0e6 / 133.322) for T, q in ((163.0, 62.0), (203.0, 70.0), (222.0, 75.0), (244.0, 78.0), (272.0, 80.0), (293.0, 100.0), (311.0, 120.0), (341.0, 135.0), (356.0, 150.0))]
c9_fundamental = {}
for T in tgrid:
    for collider_name in ('CO2', 'N2', 'O2', 'CO', 'O'):
        if collider_name == 'N2': k1 = 5.5e-17 * math.sqrt(T) + 6.7e-10 * math.exp(-83.8 / T**(1.0 / 3.0))
        elif collider_name == 'O2' and T >= 175.0: k1 = 1.0e-15 * math.exp(23.37 - 230.9 / T**(1.0 / 3.0) + 564.0 / T**(2.0 / 3.0))
        elif collider_name == 'O':
            k1 = (3.5e-13 * math.sqrt(T) + 2.32e-9 * math.exp(-76.75 / T**(1.0/3.0))) # Funke et al. 2012 reaction
        elif collider_name == 'O2' and T < 175.0:
            k1 = 1.0e-15 * math.exp(23.37 - 230.9 / 175.0**(1.0 / 3.0) + 564.0 / 175.0**(2.0 / 3.0) + (230.9 / (3.0 * 175.0**(4.0 / 3.0)) - 1128.0 / (3.0 * 175.0**(5.0 / 3.0))) * (T - 175.0))
        else:
            points = lunt_points if collider_name == 'CO2' else co_points
            if T < points[0][0]:
                Ta, ka = points[0]
                slope = 850.3 / 175.0**2 - 2.0 * 86523.0 / 175.0**3 if collider_name == 'CO2' else 2659.0 / 175.0**2 - 2.0 * 223052.0 / 175.0**3
                k1 = ka * math.exp(slope * (T - Ta))
            elif T >= points[-1][0]:
                Tb, kb = points[-1]
                if collider_name == 'CO2': k1 = kb * math.exp(-850.3 / T + 86523.0 / T**2 + 850.3 / Tb - 86523.0 / Tb**2)
                else: k1 = kb * math.exp(-2659.0 / T + 223052.0 / T**2 + 2659.0 / Tb - 223052.0 / Tb**2)
            else:
                for (Ta, ka), (Tb, kb) in zip(points[:-1], points[1:]):
                    if Ta <= T <= Tb: k1 = math.exp(math.log(ka) + (T - Ta) / (Tb - Ta) * math.log(kb / ka)); break
        if not math.isfinite(k1) or k1 <= 0.0: raise ValueError(f'Invalid C.9 anchor: {collider_name} at {T} K')
        c9_fundamental[(collider_name, T)] = k1

for upper_sid, spid, upper_g, upper_energy, upper_label, lower_sid, n, moment_ratio in c9_transitions:
    for collider_spid, collider_mol, collider_iso, collider_name, abundance in species:
        if collider_mol != 2 and collider_name not in ('N2', 'O2', 'CO', 'O'): continue
        group_name = 'CO2' if collider_mol == 2 else collider_name
        gamma = 1.0 if group_name == 'O' else {1: 1.0, 2: 3.0, 3: 4.5, 4: 6.0}[n]
        rates = [c9_fundamental[(group_name, T)] * gamma * moment_ratio / c9_mean[n] for T in tgrid]
        reactions.append((len(reactions) + 1, spid, upper_sid, collider_spid, 0, spid, lower_sid, collider_spid, 0, 1, rates))
family_counts.append(('CO2 bending-mode V-T quenching', len(reactions) - start))

# CO2 asymmetric-stretch V-T quenching by O
# Goussev (2002), C.10; quenching by atomic O.
# CO2(n,l,v3)+O -> CO2(n,l,v3-1)+O; k=epsilon_nl*v3*1.15e-14*sqrt(T).
# Source: Goussev (2002) Eq. C.10, citing Nebel et al.; epsilon follows
# the same branch-count prescription as C.8.
start = len(reactions)
for upper_sid, spid, vid, psg_id, upper_energy, upper_g, upper_label in co2_states:
    upper_v = upper_label.split('.')
    if len(upper_v) != 5 or not all(v.isdigit() for v in upper_v) or int(upper_v[3]) == 0: continue
    lower_label = '.'.join(upper_v[:3] + [str(int(upper_v[3]) - 1)] + upper_v[4:])
    if 'O' not in spid_by_name or (spid, lower_label) not in state_by_label: continue
    lower_sid = state_by_label[(spid, lower_label)]
    n = 2 * int(upper_v[0]) + int(upper_v[1])
    k = n // 2
    epsilon = (1.0 if int(upper_v[2]) == 0 else 2.0) / (k + 1)**2 if n % 2 == 0 else 2.0 / ((k + 1) * (k + 2))
    rates = [epsilon * int(upper_v[3]) * 1.15e-14 * math.sqrt(T) for T in tgrid]
    reactions.append((len(reactions) + 1, spid, upper_sid, spid_by_name['O'], 0, spid, lower_sid, spid_by_name['O'], 0, 1, rates))
family_counts.append(('CO2 asymmetric-stretch V-T quenching by O', len(reactions) - start))

# N2 fundamental V-T quenching by atomic O
# Goussev (2002), C.25; N2 quenching by O.
# N2(1)+O -> N2(0)+O; k=2.45e-22*T^2.87.
# Source: Goussev (2002) Eq. C.25 (single represented fundamental).
start = len(reactions)
if 'N2' in spid_by_name and 'O' in spid_by_name: reactions.append((len(reactions) + 1, spid_by_name['N2'], state_by_order[(spid_by_name['N2'], 2)], spid_by_name['O'], 0, spid_by_name['N2'], state_by_order[(spid_by_name['N2'], 1)], spid_by_name['O'], 0, 1, [2.45e-22 * T**2.87 for T in tgrid]))
family_counts.append(('N2 fundamental V-T quenching by atomic O', len(reactions) - start))

# O2 fundamental V-T quenching by N2, O2 and O
# Goussev (2002), C.26; O2 quenching.
# O2(1)+M -> O2(0)+M; molecular k=1.364e-12*T*exp(-137.93/T^(1/3));
# atomic-O k=1.3e-12*T/300. Source: Goussev (2002) Eq. C.26.
# O-collider normalization differs greatly from an alternate Shved model.
start = len(reactions)
for collider_name in ('N2', 'O2', 'O'):
    if 'O2' not in spid_by_name or collider_name not in spid_by_name: continue
    collider_spid = spid_by_name[collider_name]
    rates = [1.3e-12 * T / 300.0 if collider_name == 'O' else 1.364e-12 * T * math.exp(-137.93 / T**(1.0 / 3.0)) for T in tgrid]
    reactions.append((len(reactions) + 1, spid_by_name['O2'], state_by_order[(spid_by_name['O2'], 2)], collider_spid, 0, spid_by_name['O2'], state_by_order[(spid_by_name['O2'], 1)], collider_spid, 0, 1, rates))
family_counts.append(('O2 fundamental V-T quenching by N2, O2 and O', len(reactions) - start))

# CO V-T deactivation by O and V-V transfer to O2
# Goussev (2002), C.24/C.50; O and O2 colliders.
# CO-N2 uses the Allen-Simpson/Fabiano V-V fit below, for all atmospheres.
# CO-N2 exchange is generated once below using the Allen-Simpson/Fabiano fit.
start = len(reactions)
for co_spid, co_mol, co_iso, co_name, abundance in species:
    if co_mol != 5: continue
    for co_vid in range(2, len(species_catalog[co_name][1]) + 1):
        if (co_spid, co_vid) not in state_by_order or (co_spid, co_vid - 1) not in state_by_order: continue
        if 'O' in spid_by_name:
            reactions.append((len(reactions) + 1, co_spid, state_by_order[(co_spid, co_vid)], spid_by_name['O'], 0, co_spid, state_by_order[(co_spid, co_vid - 1)], spid_by_name['O'], 0, 1, [1.12e-13 * T * math.exp(-44.3 / T**(1.0 / 3.0)) for T in tgrid]))
        if 'O2' in spid_by_name:
            reactions.append((len(reactions) + 1, co_spid, state_by_order[(co_spid, co_vid)], spid_by_name['O2'], state_by_order[(spid_by_name['O2'], 1)], co_spid, state_by_order[(co_spid, co_vid - 1)], spid_by_name['O2'], state_by_order[(spid_by_name['O2'], 2)], 1, [9.79e-17 * math.exp(0.00802 * (T - 300.0) - 2.05e-5 * (T - 300.0)**2) for T in tgrid]))
family_counts.append(('CO V-T deactivation by O and V-V transfer to O2', len(reactions) - start))

# CO V-T quenching by CH4
# Gregory et al. (1983); Fabiano (2018), Table 4.3.
# Main isotope v=1,2; minor-isotope v=1 (Fabiano Table 4.3).
start = len(reactions)
if 'CH4_211' in spid_by_name:
    ch4 = spid_by_name['CH4_211']
    for co, mol, iso, name, abundance in species:
        if mol != 5: continue
        for v in ((1, 2) if iso == 1 else (1,)):
            if (co, v + 1) not in state_by_order: continue
            reactions.append((len(reactions) + 1, co, state_by_order[(co, v + 1)], ch4, 0, co, state_by_order[(co, v)], ch4, 0, 1, [4.0e-15] * len(tgrid)))
family_counts.append(('CO V-T quenching by CH4', len(reactions) - start))

# N2 fundamental V-T quenching by N2
# Richards et al. (2022), same coefficient for all environments.
# Richards et al. (2022), Plasma Sources Sci. Technol. 31, 034001,
# Appendix, N2-N2 V-T model (Ref. 38): k10=3.0e-4 *
# exp(-400/T^(1/3) + 886/T^(2/3)) cm3/s.
# Low-temperature use is an extrapolation of a high-temperature N2
# relaxation model, not a measurement.
# Shin (1981) is an earlier alternative, not combined with Richards.
start = len(reactions)
if 'N2' in spid_by_name:
    n2 = spid_by_name['N2']
    reactions.append((len(reactions) + 1, n2, state_by_order[(n2, 2)], n2, state_by_order[(n2, 1)], n2, state_by_order[(n2, 1)], n2, state_by_order[(n2, 1)], 1, [3.0e-4 * math.exp(-400.0 / T**(1.0 / 3.0) + 886.0 / T**(2.0 / 3.0)) for T in tgrid]))
family_counts.append(('N2 fundamental V-T quenching by N2', len(reactions) - start))

# N2 fundamental V-T quenching by CH4
# Gregory et al. (1983); Fabiano (2018), Table 4.3.
# Fabiano (2018), Table 4.3, process 4; constant nominal model rate.
start = len(reactions)
if 'N2' in spid_by_name and 'CH4_211' in spid_by_name:
    n2, ch4 = spid_by_name['N2'], spid_by_name['CH4_211']
    reactions.append((len(reactions) + 1, n2, state_by_order[(n2, 2)], ch4, 0, n2, state_by_order[(n2, 1)], ch4, 0, 1, [1.6e-15] * len(tgrid)))
family_counts.append(('N2 fundamental V-T quenching by CH4', len(reactions) - start))

# CO2 V-T quenching by H2O
# Sandia SAND2009-5904, Table 1; Bauer (1986), Bass (1980).
# Room-temperature source benchmarks, from Sandia SAND2009-5904 Table 1
# (https://www.osti.gov/servlets/purl/993892), reactions 33 and 35:
#   CO2(001)+H2O(000) -> CO2(000)+H2O(000), Bauer (1986): 1.01586e-12
#   CO2(010)+H2O(000) -> CO2(000)+H2O(000), Bass (1980):  2.03e-11
# Rates in cm^3/s. Published table specifies no temperature dependence:
# constant k over this generator's T grid is an EXTRAPOLATION, especially
# below room temperature, not a measured Venus-specific k(T).
# Restrict to the measured principal CO2 and H2O isotopologues. REV=1 lets
# the NLTE solver obtain the reverse coefficient from detailed balance.
# The H2O vibrational state does not change in these reactions. Neither
# Goussev (2002) nor verified GRANADA/Lopez-Puertas H2O networks supply a
# direct H2O(010)+CO2 -> H2O(000)+CO2 quenching rate: do not invent one.
start = len(reactions)
if 'CO2_626' in spid_by_name and 'H2O_161' in spid_by_name:
    co2_spid = spid_by_name['CO2_626']
    water_spid = spid_by_name['H2O_161']
    co2_ground = state_by_label.get((co2_spid, '0.0.0.0.1'))
    water_ground = state_by_label.get((water_spid, '0.0.0'))
    for upper_label, k0 in (('0.0.0.1.1', 1.01586e-12),
                            ('0.1.1.0.1', 2.03e-11)):
        upper_sid = state_by_label.get((co2_spid, upper_label))
        if upper_sid is None or co2_ground is None or water_ground is None:
            continue
        reactions.append((len(reactions) + 1,
                          co2_spid, upper_sid, water_spid, water_ground,
                          co2_spid, co2_ground, water_spid, water_ground,
                          1, [k0] * len(tgrid)))
family_counts.append(('CO2 V-T quenching by H2O', len(reactions) - start))

# H2O bending-mode V-T relaxation
# Goussev (2002), C.5; bending-mode quenching.
# Oxygen isotopologues reuse main-isotope N2/O2 coefficients as approximations.
start = len(reactions)
for spid, mol, iso, name, abundance in species:
    if name not in ('H2O_161', 'H2O_181', 'H2O_171'): continue
    for upper_sid, upper_spid, vid, psg_id, upper_energy, upper_g, upper_label in states:
        if upper_spid != spid: continue
        v = upper_label.split('.')
        if len(v) != 3 or not all(x.isdigit() for x in v) or int(v[1]) == 0: continue
        lower_label = '.'.join((v[0], str(int(v[1]) - 1), v[2]))
        if (spid, lower_label) not in state_by_label: continue
        lower_sid = state_by_label[(spid, lower_label)]
        for collider_name in ('N2', 'O2', 'O'):
            if iso != 1 and collider_name == 'O': continue
            if collider_name not in spid_by_name: continue
            collider_spid = spid_by_name[collider_name]
            rates = [(1.0e-12 if collider_name == 'O' else int(v[1]) * 4.1e-14) * math.sqrt(T / 300.0) for T in tgrid]
            reactions.append((len(reactions) + 1, spid, upper_sid, collider_spid, 0, spid, lower_sid, collider_spid, 0, 1, rates))
family_counts.append(('H2O bending-mode V-T relaxation', len(reactions) - start))

# HDO bending V-T relaxation and stretch-bend redistribution
# Measured Ar relaxation; H2O surrogate rates for other colliders.
# CO2 uses the H2O-N2 rate as an explicit, unmeasured collider proxy.
start = len(reactions)
if 'HDO' in spid_by_name:
    hdo = spid_by_name['HDO']
    if (hdo, '0.0.0') not in state_by_label:
        raise ValueError('HDO ground state 0.0.0 is missing')

    def hdo_transition(upper, lower, collider_spid, rates):
        u = state_by_label.get((hdo, upper))
        l = state_by_label.get((hdo, lower))
        if u is None or l is None: return
        if energy_by_sid[u] < energy_by_sid[l]: u, l = l, u
        if energy_by_sid[u] == energy_by_sid[l]: return
        reactions.append((len(reactions) + 1, hdo, u, collider_spid, 0,
                          hdo, l, collider_spid, 0, 1, rates))

    for collider_spid, mol, iso, name, abundance in species:
        gas = 'CO2' if mol == 2 else name
        if gas not in ('CO2', 'N2', 'O2', 'O', 'Ar', 'H2'): continue
        if gas == 'Ar':
            bend = [1.5e-13] * len(tgrid)  # HDO measured at 298 K
            overtone = [2.0 * k for k in bend]  # estimated
        elif gas == 'H2':
            bend = [1.30e-12] * len(tgrid)  # H2O-H2 at 295 K
            overtone = [2.30e-12] * len(tgrid)
        else:
            scale = 1.0e-12 if gas == 'O' else 4.1e-14
            bend = [scale * math.sqrt(T / 300.0) for T in tgrid]
            overtone = [2.0 * k for k in bend]
        hdo_transition('0.1.0', '0.0.0', collider_spid, bend)
        hdo_transition('0.2.0', '0.1.0', collider_spid, overtone)
        if gas == 'H2':
            hdo_transition('0.2.0', '0.0.0', collider_spid,
                           [0.60e-12] * len(tgrid))
        # HDO OD stretch ~2727 cm-1 is near 2*bend ~2800 cm-1.
        if gas in ('CO2', 'N2', 'O2', 'O', 'H2'):
            k = {'CO2': 4.6e-13, 'N2': 4.6e-13, 'O2': 3.3e-13,
                 'O': 3.0e-12, 'H2': 0.64e-12}[gas]
            rates = ([k] * len(tgrid) if gas == 'H2' else
                     [k * math.sqrt(T / 300.0) for T in tgrid])
            hdo_transition('0.2.0', '1.0.0', collider_spid, rates)
family_counts.append(('HDO bending V-T relaxation and stretch-bend redistribution', len(reactions) - start))

# NO fundamental V-T quenching by O
# Hwang et al. (2003); NO-O relaxation.
start = len(reactions)
if 'NO_46' in spid_by_name and 'O' in spid_by_name:
    spid = spid_by_name['NO_46']
    for spin in ('X2Pi0.5', 'X2Pi1.5'):
        if (spid, spin + ',1') not in state_by_label or (spid, spin + ',0') not in state_by_label: continue
        reactions.append((len(reactions) + 1, spid, state_by_label[(spid, spin + ',1')], spid_by_name['O'], 0, spid, state_by_label[(spid, spin + ',0')], spid_by_name['O'], 0, 1, [4.2e-11] * len(tgrid)))
family_counts.append(('NO fundamental V-T quenching by O', len(reactions) - start))

# NO overtone V-T quenching by O
# Lopez-Puertas et al. (2002), AMIL2DA Table 5.
start = len(reactions)
if 'NO_46' in spid_by_name and 'O' in spid_by_name:
    spid = spid_by_name['NO_46']
    for spin in ('X2Pi0.5', 'X2Pi1.5'):
        for lower_v, k0 in ((1, 1.3e-11), (0, 1.8e-11)):
            if (spid, spin + ',2') not in state_by_label or (spid, spin + ',' + str(lower_v)) not in state_by_label: continue
            reactions.append((len(reactions) + 1, spid, state_by_label[(spid, spin + ',2')], spid_by_name['O'], 0, spid, state_by_label[(spid, spin + ',' + str(lower_v))], spid_by_name['O'], 0, 1, [k0] * len(tgrid)))
family_counts.append(('NO overtone V-T quenching by O', len(reactions) - start))

# NO vibrational V-T quenching by O2
# Lopez-Puertas et al. (2002), AMIL2DA.
start = len(reactions)
if 'NO_46' in spid_by_name and 'O2' in spid_by_name:
    spid = spid_by_name['NO_46']
    for spin in ('X2Pi0.5', 'X2Pi1.5'):
        for upper_v, k0 in ((1, 2.4e-14), (2, 7.4e-14)):
            if (spid, spin + ',' + str(upper_v)) not in state_by_label or (spid, spin + ',' + str(upper_v - 1)) not in state_by_label: continue
            reactions.append((len(reactions) + 1, spid, state_by_label[(spid, spin + ',' + str(upper_v))], spid_by_name['O2'], 0, spid, state_by_label[(spid, spin + ',' + str(upper_v - 1))], spid_by_name['O2'], 0, 1, [k0] * len(tgrid)))
family_counts.append(('NO vibrational V-T quenching by O2', len(reactions) - start))

# Fixed-abundance chemical excitation (REV=-1): AMIL2DA (2002), Table 5; Goussev (2002), C.4.1.
# None denotes thermal branching within a retained group; O3(004) is a reduced cascade source.
for name1, name2, target, product, rates, branches in (
    ('NO2', 'O', 'NO_46', 'O2', [9.7e-12] * len(tgrid), [(f'{spin},{v}', f / 2) for v, f in ((1, 0.222), (2, 0.070)) for spin in ('X2Pi0.5', 'X2Pi1.5')]),
    ('N2D', 'O2', 'NO_46', 'O', [5.7e-12] * len(tgrid), [(f'{spin},{v}', f / 2) for v, f in ((1, 0.05), (2, 0.92)) for spin in ('X2Pi0.5', 'X2Pi1.5')]),
    ('N', 'O2', 'NO_46', 'O', [1.15e-11 * math.exp(-3503.0 / T) for T in tgrid], [(f'{spin},{v}', f / 2) for v, f in ((1, 0.07), (2, 0.89)) for spin in ('X2Pi0.5', 'X2Pi1.5')]),
    ('O', 'O2M', 'O3_666', 'O2M', [1e-12] * len(tgrid), [('0.0.4', 1.0)]),
):
    if not all(name in spid_by_name for name in (name1, name2, target, product)): continue
    start = len(reactions)
    spid = spid_by_name[target]
    abundance = species_catalog[target][0][2]
    branches = [(state_by_label[(spid, label)], fraction) for label, fraction in branches if (spid, label) in state_by_label]
    thermal = [sid for sid, fraction in branches if fraction is None]
    if thermal:
        emin = min(energy_by_sid[sid] for sid in thermal)
        weights = {sid: [g_by_sid[sid] * math.exp(-c2 * (energy_by_sid[sid] - emin) / T) for T in tgrid] for sid in thermal}
        norm = [sum(weights[sid][i] for sid in thermal) for i in range(len(tgrid))]
    for sid, fraction in branches:
        fractions = [fraction] * len(tgrid) if fraction is not None else [w / n for w, n in zip(weights[sid], norm)]
        reactions.append((len(reactions) + 1, spid_by_name[name1], 0, spid_by_name[name2], 0, spid, sid, spid_by_name[product], 0, -1, [rate * abundance * f for rate, f in zip(rates, fractions)]))
    family_counts.append((f'{target} chemical excitation by {name1}+{name2}', len(reactions) - start))

# O3 single-quantum V-T relaxation (Goussev C.16; Fernandez et al. 2010, Table 1).
start = len(reactions)
if 'O3_666' in spid_by_name:
    spid = spid_by_name['O3_666']
    for upper_sid, upper_spid, vid, psg_id, upper_energy, upper_g, upper_label in states:
        if upper_spid != spid: continue
        v = upper_label.split('.')
        if len(v) != 3 or not all(x.isdigit() for x in v): continue
        v = [int(x) for x in v]
        for mode in (0, 1, 2):
            if not v[mode]: continue
            low = v.copy()
            low[mode] -= 1
            lower_label = '.'.join(str(x) for x in low)
            if (spid, lower_label) not in state_by_label: continue
            lower_sid = state_by_label[(spid, lower_label)]
            for collider_name in ('N2', 'O2', 'O') if mode == 1 else ('N2', 'O2'):
                if collider_name not in spid_by_name: continue
                collider_spid = spid_by_name[collider_name]
                if mode != 1: rates = [v[mode] * 3.1e-15 * math.sqrt(T / 300.0) for T in tgrid]
                elif collider_name == 'O': rates = [v[mode] * 3.0e-12] * len(tgrid)
                else: rates = [v[mode] * (59e-13 * math.sqrt(T) * math.exp(-53.8 / T**(1.0 / 3.0)) if collider_name == 'N2' else 7e-13 * math.sqrt(T) * math.exp(-40.0 / T**(1.0 / 3.0))) for T in tgrid]
                reactions.append((len(reactions) + 1, spid, upper_sid, collider_spid, 0, spid, lower_sid, collider_spid, 0, 1, rates))
family_counts.append(('O3 single-quantum V-T relaxation', len(reactions) - start))

# O3 chemical loss by atomic O, fixed-abundance ground-state recycling (Fernandez et al. 2010, Eq. 7).
start = len(reactions)
if 'O3_666' in spid_by_name and 'O' in spid_by_name:
    spid = spid_by_name['O3_666']
    if (spid, '0.0.0') in state_by_label:
        lower_sid = state_by_label[(spid, '0.0.0')]
        collider_spid = spid_by_name['O']
        for upper_sid, upper_spid, vid, psg_id, upper_energy, upper_g, upper_label in states:
            if upper_spid != spid: continue
            v = upper_label.split('.')
            if len(v) != 3 or not all(x.isdigit() for x in v): continue
            v1, v2, v3 = map(int, v)
            if v1 + v3 == 0: continue
            rate = 8.0e-12 if v1 + v3 == 1 else (5.0 / 7.0) * v3 * 1042.0 * 1.0e-14 * (8.0e-12 / 1.5e-11)
            if rate <= 0.0: continue
            reactions.append((len(reactions) + 1, spid, upper_sid, collider_spid, 0, spid, lower_sid, collider_spid, 0, 0, [rate] * len(tgrid)))
family_counts.append(('O3 chemical loss by atomic O', len(reactions) - start))

# N2O bending-mode V-T relaxation
# Goussev (2002), C.20; N2O bending quenching.
# Generic-M 0.87e-14 cm3/s carried to N2 and O2 as a model assumption.
start = len(reactions)
if 'N2O_446' in spid_by_name:
    spid = spid_by_name['N2O_446']
    for upper_label, lower_label in (('0.1.1.0', '0.0.0.0'), ('0.2.0.0', '0.1.1.0'), ('0.1.1.1', '0.0.0.1')):
        if (spid, upper_label) not in state_by_label or (spid, lower_label) not in state_by_label: continue
        for collider_name in ('N2', 'O2'):
            if collider_name not in spid_by_name: continue
            reactions.append((len(reactions) + 1, spid, state_by_label[(spid, upper_label)], spid_by_name[collider_name], 0, spid, state_by_label[(spid, lower_label)], spid_by_name[collider_name], 0, 1, [0.87e-14] * len(tgrid)))
family_counts.append(('N2O bending-mode V-T relaxation', len(reactions) - start))

# CH4 bending-mode V-T quenching by N2
# Garcia-Comas et al. (2011), Table 4, 1a-2b; N2 collider only.
# Retained independently of H2/He; CH4 self-collisions use Sanchez below.
# Siddles et al. (1994): CH4 data 140-295 K; original fit extrapolation outside this range retained.
start = len(reactions)
for spid, mol, iso, name, abundance in species:
    if name not in ('CH4_211', 'CH4_311'): continue
    for upper_sid, upper_spid, vid, psg_id, upper_energy, upper_g, upper_label in states:
        if upper_spid != spid: continue
        v = upper_label.split(',')[0].split('.')
        if len(v) != 4 or not all(x.isdigit() for x in v): continue
        for mode in (1, 3):
            if int(v[mode]) == 0: continue
            low = [int(x) for x in v]
            low[mode] -= 1
            matches = [sid for sid, lower_spid, lvid, lpsg, energy, g, label in states if lower_spid == spid and label.split(',')[0] == '.'.join(str(x) for x in low) and energy < upper_energy]
            if not matches: continue
            for collider_spid, collider_mol, collider_iso, collider_name, collider_abundance in species:
                if collider_name != 'N2': continue
                rates = [math.exp(-36.82 + 3.27e-3*T + 2.52e-5*T**2) for T in tgrid]
                for lower_sid in matches:
                    reactions.append((len(reactions) + 1, spid, upper_sid, collider_spid, 0, spid, lower_sid, collider_spid, 0, 1, [k / len(matches) for k in rates]))
family_counts.append(('CH4 bending-mode V-T quenching by N2', len(reactions) - start))

# C2H2 nu5 V-T quenching by N2
# Lellouch et al. (1990); Hager et al. (1981).
# Lellouch et al. (1990), Icarus 83, 308-324, Sec. 2.2:
# k=1.9e-12*T**0.5*exp(-35/T**(1/3)) cm3/s.
# This is an uncertain Titan-model extrapolation of Hager et al. (1981),
# NOT a measured temperature dependence or a complete C2H2 level model.
# Only the nu5 fundamental and ground-state endpoints are unambiguous.
start = len(reactions)
if 'C2H2_1221' in spid_by_name and 'N2' in spid_by_name:
    spid = spid_by_name['C2H2_1221']
    upper = [sid for sid, sid_spid, vid, psg_id, energy, g, label in states if sid_spid == spid and label.split(',')[0] == '0.0.0.0.0.1.1']
    lower = [sid for sid, sid_spid, vid, psg_id, energy, g, label in states if sid_spid == spid and label.split(',')[0] == '0.0.0.0.0.0.0']
    if len(upper) == 1 and len(lower) == 1:
        reactions.append((len(reactions) + 1, spid, upper[0], spid_by_name['N2'], 0, spid, lower[0], spid_by_name['N2'], 0, 1, [1.9e-12 * T**0.5 * math.exp(-35.0 / T**(1.0 / 3.0)) for T in tgrid]))
family_counts.append(('C2H2 nu5 V-T quenching by N2', len(reactions) - start))

# C2H2 higher-mode V-T approximation with N2
# Lellouch et al. (1990) gap-law extrapolation (model assumption).
# Landau-Teller energy-gap extrapolation anchored to the EXISTING Lellouch
# C2H2(nu5)+N2 law (Icarus 83, 1990): k=1.9e-12 sqrt(T) exp(-35/T^(1/3)).
# We ASSUME the Landau-Teller exponent scales as (Delta E / 729.1538)^(2/3)
# for other modes. This is a generic kinetic approximation, NOT a set of
# state-specific experimental rates. Split equivalent final-state branches.
# Angular-momentum/symmetry branches are treated as effectively mixed.
# The existing measured/estimated nu5->ground reaction is NOT duplicated.
start = len(reactions)
if 'C2H2_1221' in spid_by_name and 'N2' in spid_by_name:
    spid = spid_by_name['C2H2_1221']
    for upper_sid, upper_spid, upper_vid, upper_psg, upper_energy, upper_g, upper_label in states:
        if upper_spid != spid: continue
        upper = upper_label.split(',')[0].split('.')
        if len(upper) != 7 or not all(x.lstrip('-').isdigit() for x in upper): continue
        upper = [int(x) for x in upper]
        if not any(upper[i] for i in (0, 1, 2, 3, 5)): continue
        for mode in (0, 1, 2, 3, 5):
            if upper[mode] == 0: continue
            lower = [(sid, E) for sid, lower_spid, lower_vid, lower_psg, E, g, label in states
                     if lower_spid == spid and E < upper_energy
                     and len(label.split(',')[0].split('.')) == 7
                     and all(x.lstrip('-').isdigit() for x in label.split(',')[0].split('.'))
                     and all(int(label.split(',')[0].split('.')[i]) == upper[i] - (1 if i == mode else 0) for i in (0, 1, 2, 3, 5))]
            for lower_sid, lower_energy in lower:
                if lower_energy == 0 and tuple(upper[i] for i in (0, 1, 2, 3, 5)) in ((0, 0, 1, 0, 0), (0, 1, 0, 0, 0)): continue
                if mode == 5 and upper == [0, 0, 0, 0, 0, 1, 1] and lower_energy == 0: continue
                rates = [1.9e-12 * T**0.5 * math.exp(-35.0 * ((upper_energy - lower_energy) / 729.1538)**(2.0 / 3.0) / T**(1.0 / 3.0)) / len(lower) for T in tgrid]
                reactions.append((len(reactions) + 1, spid, upper_sid, spid_by_name['N2'], 0, spid, lower_sid, spid_by_name['N2'], 0, 1, rates))
family_counts.append(('C2H2 higher-mode V-T approximation with N2', len(reactions) - start))

# C2H2 effective V-T quenching by N2
# Dinelli et al. (2019); Hager et al. (1981).
# Effective nu3 and nu2+nu4+nu5 quenching, 4.e-14; nu2: Hager et al. (1981), 3.09e-14.
# Room-temperature effective rates held constant; no duplicate generic cascade.
start = len(reactions)
if 'C2H2_1221' in spid_by_name and 'N2' in spid_by_name:
    spid = spid_by_name['C2H2_1221']
    for upper_sid, upper_spid, vid, psg_id, upper_energy, upper_g, upper_label in states:
        if upper_spid != spid: continue
        v = upper_label.split(',')[0].split('.')
        if len(v) != 7 or not all(x.lstrip('-').isdigit() for x in v): continue
        mode = tuple(int(v[i]) for i in (0, 1, 2, 3, 5))
        if mode not in ((0, 0, 1, 0, 0), (0, 1, 0, 1, 1), (0, 1, 0, 0, 0)): continue
        k0 = 3.09e-14 if mode == (0, 1, 0, 0, 0) else 4.0e-14
        reactions.append((len(reactions) + 1, spid, upper_sid, spid_by_name['N2'], 0, spid, state_by_order[(spid, 1)], spid_by_name['N2'], 0, 1, [k0] * len(tgrid)))
family_counts.append(('C2H2 effective V-T quenching by N2', len(reactions) - start))

# C2H6 V-T relaxation and effective polyad redistribution
# Lellouch (1990) acetylene-based proxy (model assumption).
# As an explicitly approximate proxy, use the SAME acetylene-based
# Landau-Teller prefactor and gap scaling; no C2H6-N2 mode-resolved
# rate is claimed. The source for the reference law is Lellouch (1990).
# One high C2H6 combination (v3+2v4+v8) has no retained one-quantum
# daughter; it is connected to the nearest lower polyad member as
# an effective collision-induced intrapolyad redistribution (model only).
start = len(reactions)
if 'C2H6_1221' in spid_by_name and 'N2' in spid_by_name:
    spid = spid_by_name['C2H6_1221']
    for upper_sid, upper_spid, upper_vid, upper_psg, upper_energy, upper_g, upper_label in states:
        if upper_spid != spid or upper_energy == 0: continue
        upper = {}
        if upper_label != '0.0.0.0':
            for part in upper_label.split('+'):
                number, sep, mode = part.partition('v')
                if not sep or not mode.isdigit(): continue
                upper[int(mode)] = upper.get(int(mode), 0) + int(number or 1)
        lower = []
        for lower_sid, lower_spid, lower_vid, lower_psg, lower_energy, lower_g, lower_label in states:
            if lower_spid != spid or lower_energy >= upper_energy: continue
            low = {}
            if lower_label != '0.0.0.0':
                for part in lower_label.split('+'):
                    number, sep, mode = part.partition('v')
                    if not sep or not mode.isdigit(): continue
                    low[int(mode)] = low.get(int(mode), 0) + int(number or 1)
            if all(upper.get(i, 0) >= low.get(i, 0) for i in set(upper) | set(low)) and sum(upper.get(i, 0) - low.get(i, 0) for i in set(upper) | set(low)) == 1:
                lower.append((lower_sid, lower_energy))
        if not lower:
            lower = [(sid, E) for sid, lower_spid, lower_vid, lower_psg, E, g, label in states
                     if lower_spid == spid and E < upper_energy]
            if lower: lower = [max(lower, key=lambda item: item[1])]
        for lower_sid, lower_energy in lower:
            rates = [1.9e-12 * T**0.5 * math.exp(-35.0 * ((upper_energy - lower_energy) / 729.1538)**(2.0 / 3.0) / T**(1.0 / 3.0)) / len(lower) for T in tgrid]
            reactions.append((len(reactions) + 1, spid, upper_sid, spid_by_name['N2'], 0, spid, lower_sid, spid_by_name['N2'], 0, 1, rates))
family_counts.append(('C2H6 V-T relaxation and effective polyad redistribution', len(reactions) - start))

# C2H6 collisional completion; analog rates, NOT measured C2H6 kinetics.
# Garcia-Comas et al. (2011): N2 redistribution within near-degenerate CH4 polyads ~1e-11.
# Dinelli et al. (2019): effective C2H2 3-um quenching ~4e-14; use 1e-14 as
# an uncertain C2H6 stretch-to-lower-mode proxy, not as a laboratory measurement.
# Adriani et al. (2011): HCN-CH4 V-V ~6.1e-13; C2H6-CH4 uses 1e-13 by analogy.
# REV=1 enforces detailed balance. Existing C2H6 transitions are not duplicated.
start = len(reactions)
if 'C2H6_1221' in spid_by_name:
    et = spid_by_name['C2H6_1221']
    if 'N2' in spid_by_name:
        n2 = spid_by_name['N2']
        for upper, lower, k in (
            ('2v4+v9', 'v6', 1e-11), ('v4+v12', 'v8', 1e-11),
            ('v4+v8', 'v4+v6', 1e-11), ('v7', 'v5', 1e-11),
            ('v8+v11', 'v3+2v4+v8', 1e-11),
            ('v8', '2v4+v9', 5e-12), ('v8', 'v6', 5e-12),
            ('v5', 'v8', 1e-14), ('v7', 'v8', 1e-14),
            ('v3+2v4+v8', 'v8', 1e-14),
            ('v5', 'v4+v6', 1e-14), ('v7', 'v4+v8', 1e-14),
            ('v3+2v4+v8', 'v4+v8', 1e-14),
            ('v8+v11', 'v4+v8', 1e-14)):
            u, l = state_by_label[(et, upper)], state_by_label[(et, lower)]
            if energy_by_sid[u] <= energy_by_sid[l]: raise ValueError('Invalid C2H6 collision order')
            reactions.append((len(reactions) + 1, et, u, n2, 0, et, l, n2, 0, 1, [k] * len(tgrid)))
        for upper, lower in (('v6', 'v4+v9'), ('v8', 'v4+v9')):
            u, l = state_by_label[(et, upper)], state_by_label[(et, lower)]
            delta = energy_by_sid[u] - energy_by_sid[l]
            rates = [1.9e-12 * T**0.5 * math.exp(-35.0 * (delta / 729.1538)**(2.0 / 3.0) / T**(1.0 / 3.0)) for T in tgrid]
            reactions.append((len(reactions) + 1, et, u, n2, 0, et, l, n2, 0, 1, rates))
    if 'CH4_211' in spid_by_name:
        ch4 = spid_by_name['CH4_211']
        et0, ch40 = state_by_label[(et, '0.0.0.0')], state_by_label[(ch4, '0.0.0.0,A1')]
        for et_label, ch4_label in (
            ('v5', '1.0.0.0,A1'), ('v7', '0.0.1.0,F2'),
            ('v3+2v4+v8', '0.0.1.0,F2'), ('v8+v11', '0.0.1.0,F2')):
            e, m = state_by_label[(et, et_label)], state_by_label[(ch4, ch4_label)]
            if energy_by_sid[e] > energy_by_sid[m]:
                reactions.append((len(reactions) + 1, et, e, ch4, ch40, et, et0, ch4, m, 1, [1e-13] * len(tgrid)))
            else:
                reactions.append((len(reactions) + 1, ch4, m, et, et0, ch4, ch40, et, e, 1, [1e-13] * len(tgrid)))
family_counts.append(('C2H6 redistribution, effective V-T and CH4 V-V', len(reactions) - start))

# -----------------------------------------------------------------------------
# C2H6: FAMILIES OF COLLISIONAL QUENCHING / ENERGY TRANSFER
# -----------------------------------------------------------------------------
# Evidence and limits (read nlte_C2H6_quenching_families_sources.txt):
# (1) Measured near-resonant CH4-O2 V-V: 1.50e-12 cm3/s at 193 K
#     (Boursier, Menard & Menard-Bourcin (2007); DOI 10.1021/jp072377y).
# (2) HCN(v3)-CH4(v3) V-V: 6.1e-13 (Adriani et al. 2011, Table 4).
# (3) Pure C2H6 acoustic vibrational relaxation: 11.2 ns at 1 atm,
#     303 K (J. Chem. Phys. 41, 2512, 1964). This is NOT a C2H6-CH4 rate.
# (4) Near-polyad CH4 redistribution and V-V rates: Garcia-Comas et al.
#     (2011), Table 4. These are methane, NOT ethane, measurements.
# Nothing here is a measured state-specific C2H6-N2 or C2H6-CH4 rate.
# Branch normalizations keep the per-donor total finite when new lines are added.
# REV=1 for microscopic detailed balance. No artificial LTE forcing.

# C2H6 -> lower C2H6 + CH4(ν2/ν4), quasi-resonant V-V.
# Transfers stretch excitation to CH4 bending modes (close to LTE at low z).
# Every physically available existing-state branch with <=100 cm-1 mismatch
# is included; 1.5e-12 at 193 K is an analog *total per donor*, not per line.
# The thermal-speed scale sqrt(T/193) is a model assumption. Endothermic
# forward reactions get exp[-hc*(Efinal-Einitial)/kBT] activation.
start = len(reactions)
if 'C2H6_1221' in spid_by_name and 'CH4_211' in spid_by_name:
    et = spid_by_name['C2H6_1221']
    ch4 = spid_by_name['CH4_211']
    ch40 = state_by_label[(ch4, '0.0.0.0,A1')]
    ch4_bends = [(state_by_label[(ch4, '0.0.0.1,F2')], 1310.7614),
                 (state_by_label[(ch4, '0.1.0.0,E')], 1533.3325)]
    ethane_levels = [(sid, energy) for sid, spid, vid, psg, energy, g, label in states if spid == et]
    for upper_sid, upper_energy in ethane_levels:
        if upper_energy <= 0: continue
        channels = []
        for lower_sid, lower_energy in ethane_levels:
            if lower_energy >= upper_energy: continue
            for bend_sid, bend_energy in ch4_bends:
                mismatch = upper_energy - lower_energy - bend_energy
                if abs(mismatch) > 100.0: continue
                # Specific partner/state quadruple; 463 baseline has only
                # stretch-stretch C2H6-CH4 processes, never these bend channels.
                weight = math.exp(-abs(mismatch) / 50.0)
                channels.append((lower_sid, bend_sid, mismatch, weight))
        if not channels: continue
        norm = sum(channel[3] for channel in channels)
        for lower_sid, bend_sid, mismatch, weight in channels:
            kbranch = 1.5e-12 * weight / norm
            rates = [kbranch * math.sqrt(T / 193.0) *
                     math.exp(-c2 * max(0.0, -mismatch) / T) for T in tgrid]
            reactions.append((len(reactions) + 1, et, upper_sid, ch4, ch40,
                              et, lower_sid, ch4, bend_sid, 1, rates))
family_counts.append(('C2H6-CH4 near-resonant stretch/bend V-V quenching', len(reactions) - start))

# HCN V-T quenching, intermode conversion and V-V exchange
# Adriani et al. (2011), Table 4, processes 1-5.
# 214, Table 4 (GRANADA-based model; Garcia-Comas et al. coauthor).
# Source notation: nu1=CN stretch (~2097 cm-1), nu3=CH stretch (~3311 cm-1).
# PSG labels here use the OPPOSITE stretch ordering: (CH, bend, l, CN).
# These are reference-model constants, not universal laboratory T laws;
# the N2 rates include the published experiment-based/model estimates.
# A split bending product is assigned equal branches of the published
# total coefficient, since no l-resolved branching data are provided.
# Missing intermediate states are NOT manufactured or bypassed.
start = len(reactions)
if 'HCN_124' in spid_by_name:
    hcn = spid_by_name['HCN_124']
    for upper_sid, spid, vid, psg_id, upper_energy, upper_g, upper_label in states:
        if spid != hcn: continue
        upper = upper_label.split('.')
        if len(upper) != 4 or not all(x.isdigit() for x in upper): continue
        ch, bend, ell, cn = (int(x) for x in upper)
        # 1: HCN(v2) + N2 -> HCN(v2-1) + N2; 1.0e-12 cm3/s.
        if bend and 'N2' in spid_by_name:
            lower = [sid for sid, lower_spid, lower_vid, lower_psg, lower_energy, lower_g, lower_label in states
                     if lower_spid == hcn and len(lower_label.split('.')) == 4
                     and all(x.isdigit() for x in lower_label.split('.'))
                     and int(lower_label.split('.')[0]) == ch
                     and int(lower_label.split('.')[1]) == bend - 1
                     and int(lower_label.split('.')[3]) == cn]
            for lower_sid in lower:
                reactions.append((len(reactions) + 1, hcn, upper_sid, spid_by_name['N2'], 0, hcn, lower_sid, spid_by_name['N2'], 0, 1, [1.0e-12 / len(lower)] * len(tgrid)))
        # 2: CN stretch -> 3 bend quanta in N2; 2.7e-14 cm3/s.
        if cn and 'N2' in spid_by_name:
            lower = [sid for sid, lower_spid, lower_vid, lower_psg, lower_energy, lower_g, lower_label in states
                     if lower_spid == hcn and len(lower_label.split('.')) == 4
                     and all(x.isdigit() for x in lower_label.split('.'))
                     and int(lower_label.split('.')[0]) == ch
                     and int(lower_label.split('.')[1]) == bend + 3
                     and int(lower_label.split('.')[3]) == cn - 1]
            for lower_sid in lower:
                reactions.append((len(reactions) + 1, hcn, upper_sid, spid_by_name['N2'], 0, hcn, lower_sid, spid_by_name['N2'], 0, 1, [2.7e-14 / len(lower)] * len(tgrid)))
        # 3: CH stretch -> CN stretch + 2 bend quanta in N2; 2.0e-15.
        if ch and 'N2' in spid_by_name:
            lower = [sid for sid, lower_spid, lower_vid, lower_psg, lower_energy, lower_g, lower_label in states
                     if lower_spid == hcn and len(lower_label.split('.')) == 4
                     and all(x.isdigit() for x in lower_label.split('.'))
                     and int(lower_label.split('.')[0]) == ch - 1
                     and int(lower_label.split('.')[1]) == bend + 2
                     and int(lower_label.split('.')[3]) == cn + 1]
            for lower_sid in lower:
                reactions.append((len(reactions) + 1, hcn, upper_sid, spid_by_name['N2'], 0, hcn, lower_sid, spid_by_name['N2'], 0, 1, [2.0e-15 / len(lower)] * len(tgrid)))
        # 4: HCN CH stretch -> CH4(nu3) resonant V-V; 6.1e-13.
        if ch and 'CH4_211' in spid_by_name:
            lower_label = f'{ch-1}.{bend}.{ell}.{cn}'
            partner = spid_by_name['CH4_211']
            if (hcn, lower_label) in state_by_label:
                partner_ground = [sid for sid, sp, v, psg, E, g, label in states if sp == partner and label.split(',')[0] == '0.0.0.0']
                partner_excited = [sid for sid, sp, v, psg, E, g, label in states if sp == partner and label.split(',')[0] == '0.0.1.0']
                if len(partner_ground) == 1 and len(partner_excited) == 1:
                    reactions.append((len(reactions) + 1, hcn, upper_sid, partner, partner_ground[0], hcn, state_by_label[(hcn, lower_label)], partner, partner_excited[0], 1, [6.1e-13] * len(tgrid)))
        # 5: HCN CH stretch -> CN stretch + 1 bend, exciting HCN(v2).
        # Self-collision V-V, 2.4e-12; no intermediate levels inferred.
        if ch and (hcn, '0.0.0.0') in state_by_label and (hcn, '0.1.1.0') in state_by_label:
            lower = [sid for sid, lower_spid, lower_vid, lower_psg, lower_energy, lower_g, lower_label in states
                     if lower_spid == hcn and len(lower_label.split('.')) == 4
                     and all(x.isdigit() for x in lower_label.split('.'))
                     and int(lower_label.split('.')[0]) == ch - 1
                     and int(lower_label.split('.')[1]) == bend + 1
                     and int(lower_label.split('.')[3]) == cn + 1]
            for lower_sid in lower:
                reactions.append((len(reactions) + 1, hcn, upper_sid, hcn, state_by_label[(hcn, '0.0.0.0')], hcn, lower_sid, hcn, state_by_label[(hcn, '0.1.1.0')], 1, [2.4e-12 / len(lower)] * len(tgrid)))
family_counts.append(('HCN V-T quenching, intermode conversion and V-V exchange', len(reactions) - start))

# CH4 bending V-T quenching by H2, He and CH4
# Sanchez-Lopez et al. (2022), Table 1, process 2.
start = len(reactions)
if 'CH4_211' in spid_by_name or 'CH4_311' in spid_by_name:
    for upper_sid, spid, vid, psg_id, upper_energy, upper_g, upper_label in states:
        if spid not in (spid_by_name.get('CH4_211'), spid_by_name.get('CH4_311')): continue
        v = upper_label.split(',')[0].split('.')
        if len(v) != 4 or not all(x.isdigit() for x in v): continue
        v = [int(x) for x in v]
        for mode in (1, 3):
            if not v[mode]: continue
            low = v.copy();low[mode] -= 1
            matches = [sid for sid, lowsp, lvid, lpsg, E, g, label in states
                       if lowsp == spid and E < upper_energy and label.split(',')[0] == '.'.join(map(str, low))]
            if not matches: continue
            for collider_spid, mol, iso, name, ab in species:
                if name not in ('H2','He','CH4_211','CH4_311'): continue
                rates=[]
                for T in tgrid:
                    Tfit=min(350.0,max(50.0,T))
                    if name=='H2': k=v[mode]*2.48e-14*math.exp(9.11e-3*Tfit)
                    elif name=='He': k=v[mode]*6.37e-16*math.exp(0.01111*Tfit)
                    else: k=v[mode]*1.0e-16*math.exp(0.0347*Tfit - 5.14e-5*Tfit**2)
                    rates.append(k)
                for lower_sid in matches:
                    reactions.append((len(reactions)+1,spid,upper_sid,collider_spid,0,
                                      spid,lower_sid,collider_spid,0,1,[k*g_by_sid[lower_sid]/sum(g_by_sid[d] for d in matches) for k in rates]))
family_counts.append(('CH4 bending V-T quenching by H2, He and CH4',len(reactions)-start))

# H2O vibrational relaxation and stretch-bend redistribution by H2
# Faure & Josselin (2008); Zittel & Masturzo (1991).
# fundamental/bending-overtone rates from Zittel & Masturzo (1991) at 295 K.
# Higher-quantum applications assume harmonic scaling. No H2O-He value
# has been transferred from H2 (unjustified collider extrapolation).
start=len(reactions)
if 'H2' in spid_by_name and 'H2O_161' in spid_by_name:
    water=spid_by_name['H2O_161']
    for upper_sid,spid,vid,psgid,Eu,gu,lab in states:
        if spid!=water:continue
        v=lab.split('.')
        if len(v)!=3 or not all(x.isdigit() for x in v):continue
        v=[int(x) for x in v]
        transfers=[]
        # 010->000: 1.30e-12; 020->010: 2.30e-12 (295K).
        if v[1]:
            lo=v.copy();lo[1]-=1
            k=2.30e-12 if v==[0,2,0] else v[1]*1.30e-12
            transfers.append((lo,k))
            # 020->000: 0.60e-12 measured, no higher direct jumps.
            if v==[0,2,0]:transfers.append(([0,0,0],0.60e-12))
        # 100/001->020: 0.64e-12 and pure stretch->000: 0.08e-12.
        # Extend stretch->2bend with spectator quanta for high levels.
        for mode in (0,2):
            if not v[mode]:continue
            lo=v.copy();lo[mode]-=1;lo[1]+=2
            transfers.append((lo,v[mode]*0.64e-12))
            if v==([1,0,0] if mode==0 else [0,0,1]):
                transfers.append(([0,1,0],0.08e-12))
                transfers.append(([0,0,0],0.08e-12))
        for low,k in transfers:
            for lower_sid,lowsp,lvid,lpsg,El,gl,labl in states:
                if lowsp==spid and El<Eu and labl=='.'.join(map(str,low)):
                    reactions.append((len(reactions)+1,spid,upper_sid,spid_by_name['H2'],0,
                                      spid,lower_sid,spid_by_name['H2'],0,1,[k]*len(tgrid)))
family_counts.append(('H2O vibrational relaxation and stretch-bend redistribution by H2',len(reactions)-start))

# CO V-T quenching by H2 and He
# Matsui et al. (1975); Krems et al. (2002).
# Measured k=14.3 s^-1 torr^-1; conversion uses ideal-gas n at 296 K.
# CO(v)+He: Krems et al. (2002), JCP 116, Table V, v=1 rate 1.04e-17.
# v>1 coefficients scaled by v (harmonic-oscillator proxy); constant over
# the T grid because neither source establishes a 50-1000 K empirical law.
start=len(reactions)
if 'CO' in spid_by_name:
    spid=spid_by_name['CO']
    for sid,s,vid,psgid,E,g,lab in states:
        if s!=spid or not lab.isdigit() or int(lab)<1:continue
        other=state_by_label.get((spid,str(int(lab)-1)))
        if not other:continue
        for collider,k0 in (('H2',14.3/(133.322368/(1.380649e-23*296.0)/1e6)),
                            ('He',1.04e-17)):
            if collider not in spid_by_name:continue
            reactions.append((len(reactions)+1,spid,sid,spid_by_name[collider],0,
                              spid,other,spid_by_name[collider],0,1,[int(lab)*k0]*len(tgrid)))
family_counts.append(('CO V-T quenching by H2 and He',len(reactions)-start))

# CO vibrational quenching by atomic H, including Delta-v = 1, 2, 3.
# Balakrishnan, Yan & Dalgarno (2002), ApJ 568, 443, Table 5:
# https://doi.org/10.1086/321434 (k in cm3/s; quantum IOS calculation).
# Published 100-3000 K values; log-linear interpolation in T, clamped
# below 100 K. These are actual H-CO data, NOT scaled H2/He rates.
# Newer H-CO calculations: Song et al. (2015), ApJ 813, 96.
start = len(reactions)
if 'H' in spid_by_name and 'CO' in spid_by_name:
    co, h = spid_by_name['CO'], spid_by_name['H']
    co_states = {int(label): sid for sid, spid, vid, psg, E, g, label in states
                 if spid == co and label.isdigit()}
    table_T = [100., 200., 300., 500., 700., 1000., 1500., 2000., 2500., 3000.]
    table_k = {
        (1, 0): [2.20e-15, 6.66e-14, 3.79e-13, 2.13e-12, 5.16e-12, 1.10e-11, 2.23e-11, 3.40e-11, 4.55e-11, 5.61e-11],
        (2, 1): [2.69e-15, 6.67e-14, 3.92e-13, 2.38e-12, 5.96e-12, 1.29e-11, 2.57e-11, 3.79e-11, 4.87e-11, 5.75e-11],
        (2, 0): [4.70e-16, 1.60e-14, 1.05e-13, 6.89e-13, 1.81e-12, 4.20e-12, 9.20e-12, 1.47e-11, 1.99e-11, 2.46e-11],
        (3, 2): [3.47e-15, 7.07e-14, 4.04e-13, 2.33e-12, 5.65e-12, 1.20e-11, 2.36e-11, 3.44e-11, 4.33e-11, 4.98e-11],
        (3, 1): [1.39e-15, 3.87e-14, 2.33e-13, 1.39e-12, 3.47e-12, 7.55e-12, 1.51e-11, 2.20e-11, 2.76e-11, 3.17e-11],
        (3, 0): [3.02e-16, 8.71e-15, 5.15e-14, 3.15e-13, 8.24e-13, 1.94e-12, 4.39e-12, 7.09e-12, 9.53e-12, 1.15e-11],
    }
    for (vu, vl), coefficients in table_k.items():
        if vu not in co_states or vl not in co_states: continue
        rates = []
        for T in tgrid:
            Tc = max(table_T[0], min(table_T[-1], T))
            if Tc == table_T[-1]: k = coefficients[-1]
            else:
                i = next(i for i in range(len(table_T)-1) if table_T[i] <= Tc <= table_T[i+1])
                k = math.exp(math.log(coefficients[i]) +
                    (Tc-table_T[i])/(table_T[i+1]-table_T[i]) *
                    math.log(coefficients[i+1]/coefficients[i]))
            rates.append(k)
        reactions.append((len(reactions)+1, co, co_states[vu], h, 0,
                          co, co_states[vl], h, 0, 1, rates))
family_counts.append(('CO V-T quenching by atomic H (Balakrishnan 2002)', len(reactions)-start))

# C2H2 V-T quenching by H2
# Zhang (2013), Table 3.1; higher-v proxy.
# k_ref(296K) = C10(1 microbar,296K)/n_H2 at 1 microbar =
# 62.93 s^-1 / (0.1 Pa / (k_B*296 K)) = ~2.57e-12 cm3/s.
# C2H6 rate was ASSUMED equal to C2H2 in that reference, not measured.
# Beyond the two measured/assumed fundamentals, adopt the existing Titan
# Landau-Teller gap law only as a harmonic higher-level approximation,
# with temperature scaling sqrt(T/296) as Zhang's constant-probability case.
# We do NOT pretend that this constitutes state-resolved Jovian kinetics.
start=len(reactions)
if 'H2' in spid_by_name and 'C2H2_1221' in spid_by_name:
    spid=spid_by_name['C2H2_1221']
    for upper_sid,upper_sp,vid,psg,Eu,g,lab in states:
        if upper_sp!=spid:continue
        upper=lab.split(',')[0].split('.')
        if len(upper)!=7 or not all(x.lstrip('-').isdigit() for x in upper):continue
        upper=[int(x) for x in upper]
        if not any(upper[i] for i in (0,1,2,3,5)):continue
        for mode in (0,1,2,3,5):
            if upper[mode]<=0:continue
            daughters=[(sid,E) for sid,s,v,psg,E,g,lab2 in states
                       if s==spid and E<Eu
                       and len(lab2.split(',')[0].split('.'))==7
                       and all(x.lstrip('-').isdigit() for x in lab2.split(',')[0].split('.'))
                       and all(int(lab2.split(',')[0].split('.')[i])==upper[i]-(1 if i==mode else 0)
                               for i in (0,1,2,3,5))]
            for lower_sid,El in daughters:
                rates=[]
                for T in tgrid:
                    k0=62.93/(0.1/(1.380649e-23*296.0)/1e6)
                    rates.append(k0*math.sqrt(T/296.0)*math.exp(-35.0*((((Eu-El)/729.1538)**(2.0/3.0))-1.0)/T**(1.0/3.0))/len(daughters))
                reactions.append((len(reactions)+1,spid,upper_sid,spid_by_name['H2'],0,
                                  spid,lower_sid,spid_by_name['H2'],0,1,rates))
family_counts.append(('C2H2 V-T quenching by H2',len(reactions)-start))

# C2H6 V-T quenching by H2
# Zhang (2013), Table 3.1; ethane rate assumed.
# If no retained one-quantum daughter exists use nearest lower polyad
# (explicit model-only redistribution as in existing Titan generic C2H6).
start=len(reactions)
if 'H2' in spid_by_name and 'C2H6_1221' in spid_by_name:
    spid=spid_by_name['C2H6_1221']
    for upper_sid,upper_sp,vid,psg,Eu,g,lab in states:
        if upper_sp!=spid or Eu==0:continue
        upper={}
        if lab!='0.0.0.0':
            for part in lab.split('+'):
                number,sep,mode=part.partition('v')
                if sep and mode.isdigit():upper[int(mode)]=upper.get(int(mode),0)+int(number or 1)
        daughters=[]
        for sid,s,v,psg,E,g,lab2 in states:
            if s!=spid or E>=Eu:continue
            low={}
            if lab2!='0.0.0.0':
                for part in lab2.split('+'):
                    number,sep,mode=part.partition('v')
                    if sep and mode.isdigit():low[int(mode)]=low.get(int(mode),0)+int(number or 1)
            if all(upper.get(i,0)>=low.get(i,0) for i in set(upper)|set(low)) and sum(upper.get(i,0)-low.get(i,0) for i in set(upper)|set(low))==1:
                daughters.append((sid,E))
        if not daughters:
            daughters=[(sid,E) for sid,s,v,psg,E,g,lab2 in states if s==spid and E<Eu]
            if daughters:daughters=[max(daughters,key=lambda x:x[1])]
        for lower_sid,El in daughters:
            rates=[]
            for T in tgrid:
                k0=62.93/(0.1/(1.380649e-23*296.0)/1e6)
                rates.append(k0*math.sqrt(T/296.0)*math.exp(-35.0*((((Eu-El)/821.7361)**(2.0/3.0))-1.0)/T**(1.0/3.0))/len(daughters))
            reactions.append((len(reactions)+1,spid,upper_sid,spid_by_name['H2'],0,
                              spid,lower_sid,spid_by_name['H2'],0,1,rates))
family_counts.append(('C2H6 V-T quenching by H2',len(reactions)-start))

# -----------------------------------------------------------------------------
# INTRAMOLECULAR V-V REDISTRIBUTION
# -----------------------------------------------------------------------------

# CO2 asymmetric-stretch to bending-mode redistribution
# Goussev (2002), C.8; asymmetric-stretch to bending transfer.
# CO2(n,l,v3)+M -> CO2(n+dn,l',v3-1)+M; k=v3*epsilon*p(dn,M,T)*K_M(T).
# Source: Goussev (2002) Eq. C.8, Tables C.4 and C.7; epsilon follows
# the parity-dependent Fermi-branch factors of Eqs. C.12-C.13.
start = len(reactions)
for upper_sid, spid, vid, psg_id, upper_energy, upper_g, upper_label in co2_states:
    upper_v = upper_label.split('.')
    if len(upper_v) != 5 or not all(v.isdigit() for v in upper_v): continue
    upper_n = 2 * int(upper_v[0]) + int(upper_v[1])
    upper_v3 = int(upper_v[3])
    if upper_v3 == 0: continue
    for lower_sid, lower_spid, lower_vid, lower_psg, lower_energy, lower_g, lower_label in co2_states:
        lower_v = lower_label.split('.')
        if lower_spid != spid or lower_energy >= upper_energy or len(lower_v) != 5 or not all(v.isdigit() for v in lower_v): continue
        if int(lower_v[3]) != upper_v3 - 1: continue
        lower_n = 2 * int(lower_v[0]) + int(lower_v[1])
        dn = lower_n - upper_n
        if dn not in (1, 2, 3): continue
        k = lower_n // 2
        epsilon = (1.0 if int(lower_v[2]) == 0 else 2.0) / (k + 1)**2 if lower_n % 2 == 0 else 2.0 / ((k + 1) * (k + 2))
        for collider_spid, collider_mol, collider_iso, collider_name, abundance in species:
            if collider_mol == 2 and dn not in (2, 3): continue
            if collider_name == 'N2' and dn not in (1, 2, 3): continue
            if collider_name == 'O2' and dn not in (2, 3): continue
            if collider_name == 'CO' and dn != 3: continue
            if collider_name == 'O' and dn not in (2, 3): continue
            if collider_mol != 2 and collider_name not in ('N2', 'O2', 'CO', 'O'): continue
            rates = []
            for T in tgrid:
                if collider_mol == 2:
                    K = 7.3e-14 * math.exp(-850.3 / T + 86523.0 / T**2)
                    p = {2: 0.18, 3: 0.82}[dn]
                elif collider_name == 'N2':
                    K = 4.3e-16 * math.exp(0.007 * T)
                    if T <= 190: p = 1.0 if dn == 3 else 0.0
                    elif T <= 250: p = {1: 0.0, 2: (T - 190.0) / 60.0, 3: (250.0 - T) / 60.0}[dn]
                    elif T <= 350: p = {1: (T - 250.0) / 100.0, 2: (350.0 - T) / 100.0, 3: 0.0}[dn]
                    else: p = 1.0 if dn == 1 else 0.0
                elif collider_name == 'O2':
                    K = 1.2e-15 * math.exp(0.0022 * T + 7.0e-6 * T**2)
                    p = 0.5
                elif collider_name == 'CO':
                    K = 1.7e-14 * math.exp(-448.3 / T + 53636.0 / T**2)
                    p = 1.0
                else:
                    K = 2.0e-13 * math.sqrt(T / 300.0)
                    if T <= 190: p2 = 0.1
                    elif T <= 250: p2 = 0.1 + (T - 190.0) / 75.0
                    else: p2 = 0.9
                    p = p2 if dn == 2 else 1.0 - p2
                rates.append(upper_v3 * epsilon * p * K)
            reactions.append((len(reactions) + 1, spid, upper_sid, collider_spid, 0, spid, lower_sid, collider_spid, 0, 1, rates))
family_counts.append(('CO2 asymmetric-stretch to bending-mode redistribution', len(reactions) - start))

# CO2 Fermi-polyad intramolecular redistribution
# Goussev (2002), C.11; Fermi-state redistribution.
# CO2(n,l,v3,m)+M -> CO2(n,l',v3,m')+M (same n and v3).
# Source: Goussev (2002) Eq. C.11 and Table C.6: destination degeneracy,
# exp(-0.01312*energy_gap); 10x larger coefficient for CO2 colliders.
start = len(reactions)
for upper_sid, spid, vid, psg_id, upper_energy, upper_g, upper_label in co2_states:
    upper_v = upper_label.split('.')
    if len(upper_v) != 5 or not all(v.isdigit() for v in upper_v): continue
    upper_n = 2 * int(upper_v[0]) + int(upper_v[1])
    upper_v3 = int(upper_v[3])
    for lower_sid, lower_spid, lower_vid, lower_psg, lower_energy, lower_g, lower_label in co2_states:
        lower_v = lower_label.split('.')
        if lower_spid != spid or lower_energy >= upper_energy or len(lower_v) != 5 or not all(v.isdigit() for v in lower_v): continue
        if 2 * int(lower_v[0]) + int(lower_v[1]) != upper_n or int(lower_v[3]) != upper_v3: continue
        gap = upper_energy - lower_energy
        for collider_spid, collider_mol, collider_iso, collider_name, abundance in species:
            if collider_mol != 2 and collider_name not in ('N2', 'O2', 'CO', 'O'): continue
            k0 = (5.76e-12 if collider_mol == 2 else 5.76e-13) * lower_g * math.exp(-0.01312 * gap)
            reactions.append((len(reactions) + 1, spid, upper_sid, collider_spid, 0, spid, lower_sid, collider_spid, 0, 1, [k0] * len(tgrid)))
family_counts.append(('CO2 Fermi-polyad intramolecular redistribution', len(reactions) - start))

# H2O stretch-stretch intramolecular redistribution
# Goussev (2002), C.6; stretch-mode exchange.
start = len(reactions)
for spid, mol, iso, name, abundance in species:
    if name not in ('H2O_161', 'H2O_181', 'H2O_171'): continue
    for upper_sid, upper_spid, vid, psg_id, upper_energy, upper_g, upper_label in states:
        if upper_spid != spid: continue
        v = upper_label.split('.')
        if len(v) != 3 or not all(x.isdigit() for x in v) or int(v[2]) == 0: continue
        lower_label = '.'.join((str(int(v[0]) + 1), v[1], str(int(v[2]) - 1)))
        if (spid, lower_label) not in state_by_label: continue
        lower_sid = state_by_label[(spid, lower_label)]
        if upper_energy <= energy_by_sid[lower_sid]: continue
        for collider_name in ('N2', 'O2'):
            if collider_name not in spid_by_name: continue
            collider_spid = spid_by_name[collider_name]
            rates = [(1.2e-11 if collider_name == 'N2' else 1.1e-11) * math.sqrt(T) for T in tgrid]
            reactions.append((len(reactions) + 1, spid, upper_sid, collider_spid, 0, spid, lower_sid, collider_spid, 0, 1, rates))
family_counts.append(('H2O stretch-stretch intramolecular redistribution', len(reactions) - start))

# H2O stretch-to-bend intramolecular redistribution
# Goussev (2002), C.7; stretch-to-bend transfer.
start = len(reactions)
for spid, mol, iso, name, abundance in species:
    if name not in ('H2O_161', 'H2O_181', 'H2O_171'): continue
    for upper_sid, upper_spid, vid, psg_id, upper_energy, upper_g, upper_label in states:
        if upper_spid != spid: continue
        v = upper_label.split('.')
        if len(v) != 3 or not all(x.isdigit() for x in v): continue
        for mode in (0, 2):
            if int(v[mode]) == 0: continue
            low = [int(x) for x in v]
            low[mode] -= 1
            low[1] += 2
            lower_label = '.'.join(str(x) for x in low)
            if (spid, lower_label) not in state_by_label: continue
            lower_sid = state_by_label[(spid, lower_label)]
            if upper_energy <= energy_by_sid[lower_sid]: continue
            for collider_name in ('N2', 'O2', 'O'):
                if collider_name not in spid_by_name: continue
                collider_spid = spid_by_name[collider_name]
                rates = [(4.6e-13 if collider_name == 'N2' else 3.3e-13 if collider_name == 'O2' else 3.0e-12) * math.sqrt(T / 300.0) for T in tgrid]
                reactions.append((len(reactions) + 1, spid, upper_sid, collider_spid, 0, spid, lower_sid, collider_spid, 0, 1, rates))
family_counts.append(('H2O stretch-to-bend intramolecular redistribution', len(reactions) - start))

# O3 symmetric-to-asymmetric stretch redistribution
# Goussev (2002), C.14; O3 intermode transfer.
start = len(reactions)
if 'O3_666' in spid_by_name:
    spid = spid_by_name['O3_666']
    for upper_sid, upper_spid, vid, psg_id, upper_energy, upper_g, upper_label in states:
        if upper_spid != spid: continue
        v = upper_label.split('.')
        if len(v) != 3 or not all(x.isdigit() for x in v) or int(v[0]) == 0: continue
        lower_label = '.'.join((str(int(v[0]) - 1), v[1], str(int(v[2]) + 1)))
        if (spid, lower_label) not in state_by_label: continue
        lower_sid = state_by_label[(spid, lower_label)]
        if upper_energy <= energy_by_sid[lower_sid]: continue
        for collider_name in ('N2', 'O2'):
            if collider_name not in spid_by_name: continue
            collider_spid = spid_by_name[collider_name]
            rates = [(int(v[0]) + int(v[2])) * (1.18e-11 * (300.0 / T)**0.8 if collider_name == 'N2' else 0.97e-11 * (300.0 / T)**0.7) for T in tgrid]
            reactions.append((len(reactions) + 1, spid, upper_sid, collider_spid, 0, spid, lower_sid, collider_spid, 0, 1, rates))
family_counts.append(('O3 symmetric-to-asymmetric stretch redistribution', len(reactions) - start))

# O3 stretch-to-bend intramolecular redistribution
# Goussev (2002), C.15; atomic O from Fernandez et al. (2010), Table 1.
start = len(reactions)
if 'O3_666' in spid_by_name:
    spid = spid_by_name['O3_666']
    for upper_sid, upper_spid, vid, psg_id, upper_energy, upper_g, upper_label in states:
        if upper_spid != spid: continue
        v = upper_label.split('.')
        if len(v) != 3 or not all(x.isdigit() for x in v): continue
        for mode in (0, 2):
            if int(v[mode]) == 0: continue
            low = [int(x) for x in v]
            low[mode] -= 1
            low[1] += 1
            lower_label = '.'.join(str(x) for x in low)
            if (spid, lower_label) not in state_by_label: continue
            lower_sid = state_by_label[(spid, lower_label)]
            if upper_energy <= energy_by_sid[lower_sid]: continue
            for collider_name in ('N2', 'O2', 'O'):
                if collider_name not in spid_by_name: continue
                collider_spid = spid_by_name[collider_name]
                if collider_name == 'O': rates = [(int(v[1]) + 1) * int(v[mode]) * 9.3e-12] * len(tgrid)
                else: rates = [(int(v[1]) + 1) * (int(v[0]) + int(v[2])) * (0.5e-13 * math.sqrt(T) * math.exp(-22.8 / T**(1.0 / 3.0)) if collider_name == 'N2' else 1.2e-13 * math.sqrt(T) * math.exp(-26.8 / T**(1.0 / 3.0))) for T in tgrid]
                reactions.append((len(reactions) + 1, spid, upper_sid, collider_spid, 0, spid, lower_sid, collider_spid, 0, 1, rates))
family_counts.append(('O3 stretch-to-bend intramolecular redistribution', len(reactions) - start))

# N2O stretch-to-bend intramolecular redistribution
# Goussev (2002), C.22; N2O intermode transfer.
start = len(reactions)
if 'N2O_446' in spid_by_name and 'N2' in spid_by_name:
    spid = spid_by_name['N2O_446']
    if (spid, '1.0.0.0') in state_by_label and (spid, '0.2.0.0') in state_by_label:
        reactions.append((len(reactions) + 1, spid, state_by_label[(spid, '1.0.0.0')], spid_by_name['N2'], 0, spid, state_by_label[(spid, '0.2.0.0')], spid_by_name['N2'], 0, 1, [0.5e-13] * len(tgrid)))
family_counts.append(('N2O stretch-to-bend intramolecular redistribution', len(reactions) - start))

# CH4 Fermi-polyad redistribution by N2
# Garcia-Comas et al. (2011), Table 4, process 3a.
# IMPORTANT: the published k = polyad*1e-11 cm3/s belongs to a
# TRANSITION BETWEEN VIBRATIONAL MANIFOLDS, not to each distinct
# symmetry-resolved PSG pair. A manifold is identified by its four
# vibrational quantum numbers (ignoring the PSG symmetry suffix).
#
# Every upper component has a total downward rate k to the LOWER
# MANIFOLD. When the latter is resolved into multiple PSG components,
# distribute that total using g_lower/sum(g_lower).  This is explicitly
# a statistical BRANCHING ASSUMPTION, not measured state-to-state rates.
# Reverse rates are computed by the solver via detailed balance.
# Do not generate N2 Fermi transitions INSIDE the same manifold: the
# cited 3a law does not independently specify those rates.
#
# The branch sum is validated at every temperature, and manifold
# overlaps (which would require a different effective coarse-graining)
# are rejected instead of silently assigning incorrect directions.
start = len(reactions)
if 'N2' in spid_by_name:
    fermi_levels = {}
    methane_spids = {spid for spid, mol, iso, name, ab in species
                     if name in ('CH4_211', 'CH4_311')}
    for sid, spid, vid, psg, energy, g, label in states:
        if spid not in methane_spids:
            continue
        vib = label.split(',', 1)[0]
        q = vib.split('.')
        if len(q) != 4 or not all(x.isdigit() for x in q):
            continue
        v1, v2, v3, v4 = map(int, q)
        polyad = 2*(v1 + v3) + v2 + v4
        if polyad not in (1, 2, 3, 4):
            continue
        fermi_levels.setdefault((spid, polyad, vib), []).append((sid, energy, g))

    # A coarse pair is formed ONLY between different vibrational labels.
    # Sort manifolds by energy, checking the entire span of their components.
    for spid in sorted(methane_spids):
        for polyad in (1, 2, 3, 4):
            groups = [(key[2], members) for key, members in fermi_levels.items()
                      if key[0] == spid and key[1] == polyad]
            groups.sort(key=lambda item: min(s[1] for s in item[1]))
            for lower_index, (lower_vib, lower_components) in enumerate(groups):
                lower_max = max(s[1] for s in lower_components)
                lower_gsum = sum(s[2] for s in lower_components)
                if lower_gsum <= 0:
                    raise ValueError(f'Fermi manifold {lower_vib}: nonpositive total g')
                for upper_vib, upper_components in groups[lower_index + 1:]:
                    upper_min = min(s[1] for s in upper_components)
                    if upper_min <= lower_max:
                        raise ValueError(
                            f'CH4 Fermi manifold overlap: species={spid}, '
                            f'polyad={polyad}, {upper_vib} and {lower_vib}; '
                            'cannot expand a single downhill coarse rate')
                    k_total = polyad * 1.0e-11
                    for upper_sid, upper_energy, upper_g in upper_components:
                        assigned = 0.0
                        for lower_sid, lower_energy, lower_g in lower_components:
                            k_branch = k_total * lower_g / lower_gsum
                            reactions.append((len(reactions) + 1, spid, upper_sid,
                                spid_by_name['N2'], 0, spid, lower_sid,
                                spid_by_name['N2'], 0, 1,
                                [k_branch] * len(tgrid)))
                            assigned += k_branch
                        if not math.isclose(assigned, k_total, rel_tol=1e-12, abs_tol=0):
                            raise ValueError(f'Fermi branch rate not conserved: '
                                f'species={spid}, donor={upper_sid}, '
                                f'target={lower_vib}, sum={assigned}, expected={k_total}')

family_counts.append(('CH4 Fermi-polyad redistribution by N2', len(reactions) - start))

# CH4 intermode redistribution by H2, He and CH4
# Sanchez-Lopez et al. (2022), Table 1, 1a-1c.
# their vibrational/electronic populations and CIA continua are NOT solved here.
# CH4: Sanchez-Lopez et al. (2022), A&A 662 A91, Table 1, nominal scheme.
# Processes 1a/1b/1c, 2, 3a/3b/3c, and 4a/4b; process 1d is excluded
# (the paper explicitly excludes it from the nominal Jupiter model).
# 160 <= T <= 350 K cap is explicitly specified in the same table.
# Rate transfer to 13CH4 and branching between symmetry-resolved PSG
# sublevels are approximations rather than independently measured rates.
start = len(reactions)
if 'CH4_211' in spid_by_name or 'CH4_311' in spid_by_name:
    for upper_sid, spid, vid, psg_id, upper_energy, upper_g, upper_label in states:
        if spid not in (spid_by_name.get('CH4_211'), spid_by_name.get('CH4_311')): continue
        v = upper_label.split(',')[0].split('.')
        if len(v) != 4 or not all(x.isdigit() for x in v): continue
        v = [int(x) for x in v]
        # Intermode 1a: nu3 -> nu1; 1b: nu2 -> nu4;
        # 1c: nu3 -> nu2 + nu4. Use the nominal 1c, NOT 1d.
        for dv, kind in (((1, 0, -1, 0), '1a'), ((0, -1, 0, 1), '1b'), ((0, 1, -1, 1), '1c')):
            low = [v[k] + dv[k] for k in range(4)]
            if any(x < 0 for x in low): continue
            matches = [sid for sid, lowsp, lvid, lpsg, E, g, label in states
                       if lowsp == spid and E < upper_energy and label.split(',')[0] == '.'.join(map(str, low))]
            if not matches: continue
            for collider_spid, mol, iso, name, ab in species:
                if name not in ('H2', 'He', 'CH4_211', 'CH4_311'): continue
                # The published CH4 self-collision rates are extended to 13CH4.
                rates = []
                for T in tgrid:
                    Tfit = min(350.0, max(160.0, T))
                    if name in ('H2', 'He'):
                        k = {'1a':2.45e-11*(0.237 + 2.58e-3*Tfit),
                             '1b':3.68e-11*(0.313 + 2.32e-3*Tfit),
                             '1c':3.53e-11*(-0.57 + 5.31e-3*Tfit)}[kind]
                    else:
                        k = {'1a':1.0e-11*(1.157 + 7.48e-3*Tfit),
                             '1b':1.0e-11*(1.146 + 18.9e-3*Tfit),
                             '1c':1.0e-11*(1.726 + 9.71e-3*Tfit)}[kind]
                    rates.append(k)
                for lower_sid in matches:
                    reactions.append((len(reactions)+1, spid, upper_sid, collider_spid, 0,
                                      spid, lower_sid, collider_spid, 0, 1, [k*g_by_sid[lower_sid]/sum(g_by_sid[d] for d in matches) for k in rates]))
family_counts.append(('CH4 intermode redistribution by H2, He and CH4', len(reactions)-start))

# -----------------------------------------------------------------------------
# INTERMOLECULAR V-V ENERGY TRANSFER
# -----------------------------------------------------------------------------

# CO2 bending V-V transfer between isotopologues
# Goussev (2002), C.39; CO2-CO2 V-V.
# CO2a(u)+CO2b(0.0.0.0.1) -> CO2a(l)+CO2b(0.1.1.0.1), delta n(a)=-1.
# Source: Goussev (2002) Eqs. C.38-C.39; 9.4e-11*exp(-alpha*|dE|)
# times the moment ratio, alpha=0.024 or 0.029 according to dE sign.
# This script divides by upper_g (its existing degeneracy convention),
# and uses PSG Aul/nu^3 as R^2; retain the original selected-band cutoff.
start = len(reactions)
ref_up = state_by_label[(co2_spids[0], '0.2.2.0.1')] if co2_spids else None
ref_low = state_by_label[(co2_spids[0], '0.1.1.0.1')] if co2_spids else None
ref_moment = band_a[(ref_up, ref_low)] / (energy_by_sid[ref_up] - energy_by_sid[ref_low])**3 if co2_spids else 1.0
for upper_sid, spid, vid, psg_id, upper_energy, upper_g, upper_label in co2_states:
    upper_v = upper_label.split('.')
    if len(upper_v) != 5 or not all(v.isdigit() for v in upper_v): continue
    upper_n = 2 * int(upper_v[0]) + int(upper_v[1])
    upper_v3 = int(upper_v[3])
    for lower_sid, lower_spid, lower_vid, lower_psg, lower_energy, lower_g, lower_label in co2_states:
        lower_v = lower_label.split('.')
        if lower_spid != spid or lower_energy >= upper_energy or len(lower_v) != 5 or not all(v.isdigit() for v in lower_v): continue
        if 2 * int(lower_v[0]) + int(lower_v[1]) != upper_n - 1 or int(lower_v[3]) != upper_v3: continue
        aul = band_a.get((upper_sid, lower_sid), 0.0)
        if aul < 1.0e-4: continue
        nu = upper_energy - lower_energy
        moment_ratio = (aul / nu**3) / ref_moment
        for partner_spid in co2_spids:
            if upper_label == '0.1.1.0.1' and co2_spids.index(partner_spid) <= co2_spids.index(spid): continue
            partner_ground = state_by_order[(partner_spid, 1)]
            partner_bend = state_by_label[(partner_spid, '0.1.1.0.1')]
            delta_e = nu - (energy_by_sid[partner_bend] - energy_by_sid[partner_ground])
            alpha = 0.024 if delta_e > 0 else 0.029
            k0 = (9.4e-11 / upper_g) * math.exp(-alpha * abs(delta_e)) * moment_ratio
            reactions.append((len(reactions) + 1, spid, upper_sid, partner_spid, partner_ground, spid, lower_sid, partner_spid, partner_bend, 1, [k0] * len(tgrid)))
family_counts.append(('CO2 bending V-V transfer between isotopologues', len(reactions) - start))

# CO2 to N2 asymmetric-stretch V-V transfer
# Goussev (2002), C.31; CO2-N2 V-V.
# CO2(v3)+N2(0) -> CO2(v3-1)+N2(1); k=v3*8.91e-12/sqrt(T).
# Source: Goussev (2002) Eqs. C.30-C.31; see Jurado-Navarro et al.
# (2015), JGR Atmospheres, Sec. 8, for the Shved 1/sqrt(T) typo.
start = len(reactions)
for upper_sid, spid, vid, psg_id, upper_energy, upper_g, upper_label in co2_states:
    upper_v = upper_label.split('.')
    if len(upper_v) != 5 or not all(v.isdigit() for v in upper_v) or int(upper_v[3]) == 0: continue
    lower_label = '.'.join(upper_v[:3] + [str(int(upper_v[3]) - 1)] + upper_v[4:])
    if (spid, lower_label) not in state_by_label: continue
    lower_sid = state_by_label[(spid, lower_label)]
    if 'N2' not in spid_by_name: continue
    rates = [int(upper_v[3]) * 8.91e-12 / math.sqrt(T) for T in tgrid]
    reactions.append((len(reactions) + 1, spid, upper_sid, spid_by_name['N2'], state_by_order[(spid_by_name['N2'], 1)], spid, lower_sid, spid_by_name['N2'], state_by_order[(spid_by_name['N2'], 2)], 1, rates))
family_counts.append(('CO2 to N2 asymmetric-stretch V-V transfer', len(reactions) - start))

# O2 to CO2 vibrational V-V exchange
# Goussev (2002), C.33; O2-CO2 V-V.
# Stored direction: O2(1)+CO2(0.0.0.0.1) -> O2(0)+CO2(1.0.0.0.1).
# Source: Goussev (2002) Eqs. C.32-C.33; direction matters because the
# reference-law orientation and detailed-balance convention need checking.
start = len(reactions)
for spid in co2_spids:
    if 'O2' not in spid_by_name: continue
    rates = [5.7e-15 * math.sqrt(T) * (2.2 - 1.3 * math.exp(-315.0 / T)) * math.exp(-56.7 / math.sqrt(T)) for T in tgrid]
    reactions.append((len(reactions) + 1, spid_by_name['O2'], state_by_order[(spid_by_name['O2'], 2)], spid, state_by_order[(spid, 1)], spid_by_name['O2'], state_by_order[(spid_by_name['O2'], 1)], spid, state_by_label[(spid, '1.0.0.0.1')], 1, rates))
family_counts.append(('O2 to CO2 vibrational V-V exchange', len(reactions) - start))

# CO2 asymmetric-stretch V-V between isotopologues
# Goussev (2002), C.35; CO2 isotope V-V.
# CO2a(v3)+CO2b(0.0.0.0.1) -> CO2a(v3-1)+CO2b(0.0.0.1.1).
# Source: Goussev (2002) Eqs. C.34-C.35: sqrt(T) scaling and a 42 cm^-1
# threshold; above the threshold apply exp(-energy_gap/26.3).
start = len(reactions)
for upper_sid, spid, vid, psg_id, upper_energy, upper_g, upper_label in co2_states:
    upper_v = upper_label.split('.')
    if len(upper_v) != 5 or not all(v.isdigit() for v in upper_v) or int(upper_v[3]) == 0: continue
    lower_label = '.'.join(upper_v[:3] + [str(int(upper_v[3]) - 1)] + upper_v[4:])
    if (spid, lower_label) not in state_by_label: continue
    lower_sid = state_by_label[(spid, lower_label)]
    nu = upper_energy - energy_by_sid[lower_sid]
    for partner_spid in co2_spids:
        if partner_spid == spid and upper_label == '0.0.0.1.1': continue
        partner_ground = state_by_order[(partner_spid, 1)]
        partner_up = state_by_label[(partner_spid, '0.0.0.1.1')]
        partner_nu = energy_by_sid[partner_up] - energy_by_sid[partner_ground]
        if upper_label == '0.0.0.1.1' and nu < partner_nu: continue
        gap = nu - partner_nu
        rates = [int(upper_v[3]) * (6.8e-12 * math.sqrt(T) if gap <= 42.0 else 3.6e-11 * math.sqrt(T) * math.exp(-gap / 26.3)) for T in tgrid]
        reactions.append((len(reactions) + 1, spid, upper_sid, partner_spid, partner_ground, spid, lower_sid, partner_spid, partner_up, 1, rates))
family_counts.append(('CO2 asymmetric-stretch V-V between isotopologues', len(reactions) - start))

# CO2 asymmetric-stretch energy splitting through CO2 V-V
# Goussev (2002), C.37; CO2-CO2 V-V splitting.
# CO2a(n,v3)+CO2b(0.0.0.0.1) -> CO2a(n+2,v3-1)+CO2b(0.1.1.0.1).
# Source: Goussev (2002) Eqs. C.36-C.37, branching epsilon_nl, v3 scaling;
# fixed low-T coefficient at T<=175 K, exponential at higher T.
# This selected-state network generates 210 rows (not every historical row).
start = len(reactions)
for upper_sid, spid, vid, psg_id, upper_energy, upper_g, upper_label in co2_states:
    upper_v = upper_label.split('.')
    if len(upper_v) != 5 or not all(v.isdigit() for v in upper_v) or int(upper_v[3]) == 0: continue
    upper_n = 2 * int(upper_v[0]) + int(upper_v[1])
    upper_v3 = int(upper_v[3])
    for lower_sid, lower_spid, lower_vid, lower_psg, lower_energy, lower_g, lower_label in co2_states:
        lower_v = lower_label.split('.')
        if lower_spid != spid or lower_energy >= upper_energy or len(lower_v) != 5 or not all(v.isdigit() for v in lower_v): continue
        if int(lower_v[3]) != upper_v3 - 1: continue
        lower_n = 2 * int(lower_v[0]) + int(lower_v[1])
        if lower_n != upper_n + 2: continue
        k = lower_n // 2
        epsilon = (1.0 if int(lower_v[2]) == 0 else 2.0) / (k + 1)**2 if lower_n % 2 == 0 else 2.0 / ((k + 1) * (k + 2))
        rates = [epsilon * upper_v3 * (8.8e-15 if T <= 175.0 else 3.6e-13 * math.exp(-1660.0 / T + 176948.0 / T**2)) for T in tgrid]
        for partner_spid in co2_spids:
            reactions.append((len(reactions) + 1, spid, upper_sid, partner_spid, state_by_order[(partner_spid, 1)], spid, lower_sid, partner_spid, state_by_label[(partner_spid, '0.1.1.0.1')], 1, rates))
family_counts.append(('CO2 asymmetric-stretch energy splitting through CO2 V-V', len(reactions) - start))

# CO2 to CO asymmetric-stretch V-V exchange
# Goussev (2002), C.41; CO2-CO V-V.
# CO2(v3)+CO(v) -> CO2(v3-1)+CO(v+1), all retained CO levels.
# Source: Goussev (2002) Eqs. C.40-C.41; higher CO levels harmonic scaling.
start = len(reactions)
for upper_sid, spid, vid, psg_id, upper_energy, upper_g, upper_label in co2_states:
    upper_v = upper_label.split('.')
    if len(upper_v) != 5 or not all(v.isdigit() for v in upper_v) or int(upper_v[3]) == 0: continue
    lower_label = '.'.join(upper_v[:3] + [str(int(upper_v[3]) - 1)] + upper_v[4:])
    if (spid, lower_label) not in state_by_label: continue
    lower_sid = state_by_label[(spid, lower_label)]
    for co_spid, co_mol, co_iso, co_name, abundance in species:
        if co_mol != 5: continue
        for co_vid in range(1, len(species_catalog[co_name][1])):
            if (co_spid, co_vid) not in state_by_order or (co_spid, co_vid + 1) not in state_by_order: continue
            rates = [int(upper_v[3]) * co_vid * 1.6e-12 * math.exp(-1169.0 / T + 77601.0 / T**2) for T in tgrid]
            reactions.append((len(reactions) + 1, spid, upper_sid, co_spid, state_by_order[(co_spid, co_vid)], spid, lower_sid, co_spid, state_by_order[(co_spid, co_vid + 1)], 1, rates))
family_counts.append(('CO2 to CO asymmetric-stretch V-V exchange', len(reactions) - start))

# CO to N2 near-resonant V-V transfer
# Fabiano (2018), Table 4.3; Allen & Simpson (1980).
# CO(1)+N2(0) -> CO(0)+N2(1); main isotope v=2 uses half the rate.
# Minor-isotope fundamental uses one quarter (Fabiano Table 4.3, process 1c).
start = len(reactions)
if 'N2' in spid_by_name:
    n2 = spid_by_name['N2']
    for co, mol, iso, name, abundance in species:
        if mol != 5: continue
        for v, factor in (((1, 1.0), (2, 0.5)) if iso == 1 else ((1, 0.25),)):
            if (co, v + 1) not in state_by_order: continue
            rates = [factor * 5.47e-15 * math.exp(3.82e-3 * (T - 300.0) - 5.47e-5 * (T - 300.0)**2) for T in tgrid]
            reactions.append((len(reactions) + 1, co, state_by_order[(co, v + 1)], n2, state_by_order[(n2, 1)], co, state_by_order[(co, v)], n2, state_by_order[(n2, 2)], 1, rates))
family_counts.append(('CO to N2 near-resonant V-V transfer', len(reactions) - start))

# N2-O2 fundamental V-V exchange
# Goussev (2002), C.52; N2-O2 V-V.
# N2(1)+O2(0) -> N2(0)+O2(1); k=4.43e-17*T*exp(-49.32/T^(1/3)).
# Source: Goussev (2002) Eqs. C.51-C.52; Maricq et al. experiments.
start = len(reactions)
if 'N2' in spid_by_name and 'O2' in spid_by_name: reactions.append((len(reactions) + 1, spid_by_name['N2'], state_by_order[(spid_by_name['N2'], 2)], spid_by_name['O2'], state_by_order[(spid_by_name['O2'], 1)], spid_by_name['N2'], state_by_order[(spid_by_name['N2'], 1)], spid_by_name['O2'], state_by_order[(spid_by_name['O2'], 2)], 1, [4.43e-17 * T * math.exp(-49.32 / T**(1.0 / 3.0)) for T in tgrid]))
family_counts.append(('N2-O2 fundamental V-V exchange', len(reactions) - start))

# H2O bending to O2 V-V transfer
# Goussev (2002), C.27; Feofilov et al. (2009).
# Goussev C.27; Feofilov et al. (2009) 1.2e-12 cm3/s.
start = len(reactions)
if 'O2' in spid_by_name:
    for spid, mol, iso, name, abundance in species:
        if name not in ('H2O_161', 'H2O_181', 'H2O_171'): continue
        for upper_sid, upper_spid, vid, psg_id, upper_energy, upper_g, upper_label in states:
            if upper_spid != spid: continue
            v = upper_label.split('.')
            if len(v) != 3 or not all(x.isdigit() for x in v) or int(v[1]) == 0: continue
            lower_label = '.'.join((v[0], str(int(v[1]) - 1), v[2]))
            if (spid, lower_label) not in state_by_label: continue
            reactions.append((len(reactions) + 1, spid, upper_sid, spid_by_name['O2'], state_by_order[(spid_by_name['O2'], 1)], spid, state_by_label[(spid, lower_label)], spid_by_name['O2'], state_by_order[(spid_by_name['O2'], 2)], 1, [int(v[1]) * 1.2e-12] * len(tgrid)))
family_counts.append(('H2O bending to O2 V-V transfer', len(reactions) - start))

# N2 to H2O bending V-V transfer
# Whitson and McNeal (1977); Feofilov et al. (2009), Table 1; rate assigned to N2 quenching.
start = len(reactions)
if 'N2' in spid_by_name:
    for spid, mol, iso, name, abundance in species:
        if name not in ('H2O_161', 'H2O_181', 'H2O_171'): continue
        if (spid, '0.1.0') not in state_by_label or (spid, '0.0.0') not in state_by_label: continue
        reactions.append((len(reactions) + 1, spid, state_by_label[(spid, '0.0.0')], spid_by_name['N2'], state_by_order[(spid_by_name['N2'], 2)], spid, state_by_label[(spid, '0.1.0')], spid_by_name['N2'], state_by_order[(spid_by_name['N2'], 1)], 1, [3.39e-15 * T * math.exp(-27.0 / T**(1.0 / 3.0)) for T in tgrid]))
family_counts.append(('N2 to H2O bending V-V transfer', len(reactions) - start))

# O3 to O2 V-V exchange
# Goussev (2002), C.42; O3-O2 V-V.
start = len(reactions)
if 'O3_666' in spid_by_name and 'O2' in spid_by_name:
    spid = spid_by_name['O3_666']
    for upper_label in ('0.0.1', '1.0.0'):
        if (spid, upper_label) not in state_by_label or (spid, '0.0.0') not in state_by_label: continue
        reactions.append((len(reactions) + 1, spid, state_by_label[(spid, upper_label)], spid_by_name['O2'], state_by_order[(spid_by_name['O2'], 1)], spid, state_by_label[(spid, '0.0.0')], spid_by_name['O2'], state_by_order[(spid_by_name['O2'], 2)], 1, [1.0e-16] * len(tgrid)))
family_counts.append(('O3 to O2 V-V exchange', len(reactions) - start))

# N2 to N2O asymmetric-stretch V-V transfer
# NBS kinetic survey; N2-N2O near-resonant exchange.
# NBS kinetic survey: 5.4e-14 exp(10.2/T^(1/3)), 200-2000 K.
start = len(reactions)
if 'N2O_446' in spid_by_name and 'N2' in spid_by_name:
    spid = spid_by_name['N2O_446']
    if (spid, '0.0.0.0') in state_by_label and (spid, '0.0.0.1') in state_by_label:
        reactions.append((len(reactions) + 1, spid_by_name['N2'], state_by_order[(spid_by_name['N2'], 2)], spid, state_by_label[(spid, '0.0.0.0')], spid_by_name['N2'], state_by_order[(spid_by_name['N2'], 1)], spid, state_by_label[(spid, '0.0.0.1')], 1, [5.4e-14 * math.exp(10.2 / T**(1.0 / 3.0)) for T in tgrid]))
family_counts.append(('N2 to N2O asymmetric-stretch V-V transfer', len(reactions) - start))

# N2O to O2 V-V exchange with intermode conversion
# Goussev (2002), C.46; N2O-O2 V-V.
start = len(reactions)
if 'N2O_446' in spid_by_name and 'O2' in spid_by_name:
    spid = spid_by_name['N2O_446']
    if (spid, '0.0.0.1') in state_by_label and (spid, '0.1.1.0') in state_by_label:
        o2 = spid_by_name['O2']
        reactions.append((len(reactions) + 1, spid, state_by_label[(spid, '0.0.0.1')], o2, state_by_order[(o2, 1)], spid, state_by_label[(spid, '0.1.1.0')], o2, state_by_order[(o2, 2)], 1, [7.0e-15] * len(tgrid)))
family_counts.append(('N2O to O2 V-V exchange with intermode conversion', len(reactions) - start))

# N2O to O2 vibrational V-V exchange
# Goussev (2002), C.47; N2O-O2 V-V.
start = len(reactions)
if 'N2O_446' in spid_by_name and 'O2' in spid_by_name:
    spid = spid_by_name['N2O_446']
    o2 = spid_by_name['O2']
    for upper_label, lower_label in (('1.0.0.0', '0.0.0.0'), ('2.0.0.0', '1.0.0.0'), ('1.0.0.1', '0.0.0.1')):
        if (spid, upper_label) in state_by_label and (spid, lower_label) in state_by_label:
            reactions.append((len(reactions) + 1, spid, state_by_label[(spid, upper_label)], o2, state_by_order[(o2, 1)], spid, state_by_label[(spid, lower_label)], o2, state_by_order[(o2, 2)], 1, [1.3e-15] * len(tgrid)))
family_counts.append(('N2O to O2 vibrational V-V exchange', len(reactions) - start))

# N2O to N2 asymmetric-stretch V-V exchange
# Goussev (2002), C.48; N2O-N2 V-V.
# Fundamental 0001/0000 exchange already in N2O-N2; do not duplicate.
start = len(reactions)
if 'N2O_446' in spid_by_name and 'N2' in spid_by_name:
    spid = spid_by_name['N2O_446']
    n2 = spid_by_name['N2']
    if (spid, '1.0.0.1') in state_by_label and (spid, '1.0.0.0') in state_by_label:
        reactions.append((len(reactions) + 1, spid, state_by_label[(spid, '1.0.0.1')], n2, state_by_order[(n2, 1)], spid, state_by_label[(spid, '1.0.0.0')], n2, state_by_order[(n2, 2)], 1, [1.1e-13] * len(tgrid)))
family_counts.append(('N2O to N2 asymmetric-stretch V-V exchange', len(reactions) - start))

# CH4 self- and cross-isotope V-V exchange (Sanchez-Lopez et al. 2022)
# Sanchez-Lopez et al. (2022), Table 1, 3a-4b.
# Cross-isotope exchange includes both bending modes (nu2, nu4; 4a)
# and both stretching modes (nu1, nu3; 4b). Extension to nu1/nu2
# follows the mode-generic notation in Table 1; symmetry branching is approximate.
# Same-isotope exchanges retain 3a/3b/3c only (nu4, nu2, nu3).
# No double counting of reverse channels (REV=1).
start=len(reactions)
v_v_channels = {}  # One published mode-specific coefficient per unordered final-state channel.
if 'CH4_211' in spid_by_name or 'CH4_311' in spid_by_name:
    for upper_sid,spid,vid,psgid,upper_energy,g,upper_label in states:
        if spid not in (spid_by_name.get('CH4_211'),spid_by_name.get('CH4_311')):continue
        v=upper_label.split(',')[0].split('.')
        if len(v)!=4 or not all(x.isdigit() for x in v):continue
        v=[int(x) for x in v]
        for mode,k0 in ((3,1.1e-11),(1,1.1e-11),(2,2.6e-12),(0,2.6e-12)):
            if not v[mode]:continue
            low=v.copy();low[mode]-=1
            daughters=[sid for sid,s,vi,p,E,g0,label in states
                       if s==spid and E<upper_energy and label.split(',')[0]=='.'.join(map(str,low))]
            if not daughters:continue
            for partner_spid,mol,iso,name,ab in species:
                if name not in ('CH4_211','CH4_311'):continue
                ground=[sid for sid,s,vi,p,E,g0,label in states if s==partner_spid and label.split(',')[0]=='0.0.0.0']
                excited=['0','0','0','0'];excited[mode]='1'
                excited=[sid for sid,s,vi,p,E,g0,label in states if s==partner_spid and label.split(',')[0]=='.'.join(excited)]
                if len(ground)!=1 or len(excited)!=1:continue
                # 3a/b/c are same-isotope exchanges; 4a/b are cross-isotope.
                if partner_spid==spid and mode==0:continue  # no same-isotope nu1 process in Table 1
                for daughter in daughters:
                    # Pure-state self-exchange is zero; no reaction record.
                    if partner_spid==spid and upper_sid==excited[0] and daughter==ground[0]:continue
                    # Fundamental isotope exchange: one direction suffices, reverse via REV=1.
                    if partner_spid!=spid and daughter==state_by_order[(spid,1)] and spid==spid_by_name.get('CH4_311'):continue
                    kbranch = k0*v[mode] if partner_spid==spid else k0
                    key = (spid, upper_sid, partner_spid, ground[0],
                           tuple(sorted(((spid, daughter), (partner_spid, excited[0])))))
                    rates = [kbranch*g_by_sid[daughter]/sum(g_by_sid[d] for d in daughters)]*len(tgrid)
                    # Sum distinct mode rates leading to the same final-state channel.
                    if key in v_v_channels:
                        for i in range(len(rates)):
                            reactions[v_v_channels[key]][-1][i] += rates[i]
                        continue
                    v_v_channels[key] = len(reactions)
                    reactions.append((len(reactions)+1,spid,upper_sid,partner_spid,ground[0],
                                      spid,daughter,partner_spid,excited[0],1,rates))
family_counts.append(('CH4 V-V exchange',len(reactions)-start))

# CH3D vibrational relaxation and exchange: CH4 rate analogues, not measured CH3D rates.
# Sanchez-Lopez et al. (2022), Table 1; Garcia-Comas et al. (2011), Table 4.
# Retain six fundamentals and the low-lying bending combinations; split symmetry branches by gvib.
start = len(reactions)
if 'CH3D' in spid_by_name:
    ch3d = spid_by_name['CH3D']
    ch3d_levels = {}
    for sid, spid, vid, psg, E, g, label in states:
        if spid != ch3d: continue
        q = [0]*6
        if E > 0:
            for term in label.split(',')[0].split('+'):
                n, mode = term.split('v')
                q[int(mode)-1] = int(n or '1')
        ch3d_levels.setdefault(tuple(q), []).append(sid)
    for q, upper in ch3d_levels.items():
        for mode in (2, 4, 5):
            if not q[mode]: continue
            low = list(q); low[mode] -= 1
            for u in upper:
                lower = [l for l in ch3d_levels.get(tuple(low), []) if energy_by_sid[l] < energy_by_sid[u]]
                for collider, mol, iso, name, ab in species:
                    if not lower or name not in ('N2', 'H2', 'He', 'CH4_211', 'CH4_311'): continue
                    rates = []
                    for T in tgrid:
                        Tfit = min(350.0, max(50.0, T))
                        if name == 'N2':
                            Tfit = min(295.0, max(140.0, T))
                            k = math.exp(-36.82 + 3.27e-3*Tfit + 2.52e-5*Tfit**2)
                        elif name == 'H2': k = 2.48e-14*math.exp(9.11e-3*Tfit)
                        elif name == 'He': k = 6.37e-16*math.exp(0.01111*Tfit)
                        else: k = 1.0e-16*math.exp(0.0347*Tfit - 5.14e-5*Tfit**2)
                        rates.append(q[mode]*k)
                    for l in lower:
                        reactions.append((len(reactions)+1,ch3d,u,collider,0,ch3d,l,collider,0,1,[k*g_by_sid[l]/sum(g_by_sid[d] for d in lower) for k in rates]))
family_counts.append(('CH3D bending V-T quenching (CH4 proxy)', len(reactions)-start))

# Near-resonant intermode transfer. The 2v6 -> v2 channel is downhill;
# the reverse C-D stretch -> two bends is obtained through detailed balance.
start = len(reactions)
if 'CH3D' in spid_by_name:
    for uq, lq, kind in (((0,0,0,1,0,0),(1,0,0,0,0,0),'1a'),
                         ((0,0,0,0,1,0),(0,0,1,0,0,0),'1b'),
                         ((0,0,1,0,0,0),(0,0,0,0,0,1),'1b'),
                         ((1,0,0,0,0,0),(0,0,0,0,2,0),'1c'),
                         ((0,0,0,1,0,0),(0,0,0,0,2,0),'1c'),
                         ((0,0,0,0,0,2),(0,1,0,0,0,0),'1c')):
        for u in ch3d_levels.get(uq, []):
            lower = [l for l in ch3d_levels.get(lq, []) if energy_by_sid[l] < energy_by_sid[u]]
            for collider, mol, iso, name, ab in species:
                if not lower or name not in ('N2', 'H2', 'He', 'CH4_211', 'CH4_311'): continue
                rates = []
                for T in tgrid:
                    Tfit = min(350.0, max(160.0, T))
                    if name == 'N2': k = 1.0e-11 if kind == '1b' else 2.0e-11
                    elif name in ('H2','He'):
                        k = {'1a':2.45e-11*(0.237 + 2.58e-3*Tfit), '1b':3.68e-11*(0.313 + 2.32e-3*Tfit), '1c':3.53e-11*(-0.57 + 5.31e-3*Tfit)}[kind]
                    else:
                        k = {'1a':1.0e-11*(1.157 + 7.48e-3*Tfit), '1b':1.0e-11*(1.146 + 18.9e-3*Tfit), '1c':1.0e-11*(1.726 + 9.71e-3*Tfit)}[kind]
                    rates.append(k)
                for l in lower:
                    reactions.append((len(reactions)+1,ch3d,u,collider,0,ch3d,l,collider,0,1,[k*g_by_sid[l]/sum(g_by_sid[d] for d in lower) for k in rates]))
family_counts.append(('CH3D intermode redistribution (CH4 proxy)', len(reactions)-start))

# Fundamental CH3D-CH4 V-V: near-resonant bending and C-H stretching pairs.
# No direct CH4 analogue of the C-D stretch; omit its cross-isotope V-V.
start = len(reactions)
if 'CH3D' in spid_by_name and 'CH4_211' in spid_by_name:
    ch4 = spid_by_name['CH4_211']
    ground = state_by_order[(ch3d,1)]
    ground4 = state_by_order[(ch4,1)]
    for mode, label4, k in ((6,'0.0.0.1,F2',1.1e-11), (3,'0.0.0.1,F2',1.1e-11), (5,'0.1.0.0,E',1.1e-11), (1,'1.0.0.0,A1',2.6e-12), (4,'0.0.1.0,F2',2.6e-12)):
        q = tuple(int(i == mode-1) for i in range(6))
        u4 = state_by_label.get((ch4,label4))
        if u4 is None: continue
        for u in ch3d_levels.get(q, []):
            if energy_by_sid[u]-energy_by_sid[ground] >= energy_by_sid[u4]-energy_by_sid[ground4]:
                reactions.append((len(reactions)+1,ch3d,u,ch4,ground4,ch3d,ground,ch4,u4,1,[k]*len(tgrid)))
            else:
                reactions.append((len(reactions)+1,ch4,u4,ch3d,ground,ch4,ground4,ch3d,u,1,[k]*len(tgrid)))
family_counts.append(('CH3D-CH4 fundamental V-V (CH4 proxy)', len(reactions)-start))

# -----------------------------------------------------------------------------
# ELECTRONIC-TO-VIBRATIONAL (E-V) TRANSFER
# -----------------------------------------------------------------------------

# N2 vibrational excitation by O(1D) electronic deactivation
# Funke et al. (2012), Table 5, process 9 (previously also labeled C.25).
# Reference: Funke et al. (2012), Table 5, process 9.
start = len(reactions)
if all(x in spid_by_name for x in ('N2', 'O1D', 'O')):
    n2 = spid_by_name['N2']
    o1d = spid_by_name['O1D']
    opf = spid_by_name['O']
    k1 = [0.2 * 1.36 * 2.1e-11 * math.exp(115.0 / T) for T in tgrid] # Includes an empirical correction of 0.2
    reactions.append(( len(reactions) + 1,  n2, state_by_order[(n2, 1)],  o1d, 0,  n2, state_by_order[(n2, 2)], opf, 0, 0, k1 ))
family_counts.append(('N2 vibrational excitation by O(1D) electronic deactivation', len(reactions) - start))

# -----------------------------------------------------------------------------
# SPIN-ORBIT / FINE-STRUCTURE REDISTRIBUTION
# -----------------------------------------------------------------------------

# NO spin-orbit fine-structure redistribution
# Funke (2000); rotationally averaged model.
# This is a rotationally averaged approximation, NOT a measured spin-changing rate.
start = len(reactions)
if 'NO_46' in spid_by_name:
    spid = spid_by_name['NO_46']
    for collider_name, a1, beta in (('N2', 1.86e-10, 0.93), ('O2', 1.69e-10, 0.87), ('Ar', 0.41e-10, 0.92), ('O', 0.47e-10, 0.90)):
        if collider_name not in spid_by_name: continue
        for v in (0, 1, 2):
            if (spid, f'X2Pi1.5,{v}') not in state_by_label or (spid, f'X2Pi0.5,{v}') not in state_by_label: continue
            rates = [a1 * (296.0 / T)**0.1 * (1.0 - beta) / (2.0 - beta) for T in tgrid]
            reactions.append((len(reactions) + 1, spid, state_by_label[(spid, f'X2Pi1.5,{v}')], spid_by_name[collider_name], 0, spid, state_by_label[(spid, f'X2Pi0.5,{v}')], spid_by_name[collider_name], 0, 1, rates))
family_counts.append(('NO spin-orbit fine-structure redistribution', len(reactions) - start))



# ---------------------------------------------------
# Finalize, save the file and ouput the results
# ---------------------------------------------------
state_species = {sid: spid for sid, spid, vid, psg_id, energy, g, label in states}
chemical_species = {spid: ('O' if name == 'O1D' else name)  for spid, mol, iso, name, abundance in species}
# Detect duplicate entries within each family, retaining parallel processes.
reaction_families = [family for family, count in family_counts for _ in range(count)]
reaction_keys = {}
for family, (rid, a, b, c, d, e, h, i, j, rev, rates) in zip(reaction_families, reactions):
    reactants = tuple(sorted(((a, b), (c, d))))
    products = tuple(sorted(((e, h), (i, j))))
    key = (family, tuple(sorted((reactants, products))) if rev == 1 else (reactants, products))
    if key in reaction_keys: raise ValueError(f'Duplicate reaction within {family}: RID {reaction_keys[key]} and {rid}')
    reaction_keys[key] = rid
for rid, a, b, c, d, e, h, i, j, rev, rates in reactions:
    if any(spid not in chemical_species for spid in (a, c, e, i)): raise ValueError(f'Invalid species reference in reaction {rid}')
    if len(rates) != len(tgrid) or any(not math.isfinite(k) or k < 0 for k in rates): raise ValueError(f'Invalid coefficients for reaction {rid}')
    if rev == -1:
        if b or d or not h or j or energy_by_sid.get(h, 0) <= 0 or not any(spid == e and energy == 0 for sid, spid, vid, psg_id, energy, g, label in states): raise ValueError(f'Invalid chemical excitation in reaction {rid}')
    elif rev not in (0, 1) or sorted((chemical_species[a], chemical_species[c])) != sorted((chemical_species[e], chemical_species[i])): raise ValueError(f'Species not conserved in reaction {rid}')
    if (b and state_species.get(b) != a) or (d and state_species.get(d) != c) or (h and state_species.get(h) != e) or (j and state_species.get(j) != i): raise ValueError(f'Invalid state reference in reaction {rid}')

if not math.isfinite(star_temperature) or star_temperature <= 0 or not math.isfinite(star_radius) or star_radius <= 0: raise ValueError('Invalid stellar temperature or radius')
with output.open('w') as f:
    f.write(f'{len(species)} {len(states)} {len(reactions)} {len(tgrid)} {len(bands)}\n')
    f.write('nlte_atmosphere_%s.txt\n' % planet.lower())
    f.write('%s\n' % opacity_mode)
    f.write('%s\n' % opacity_temp)
    f.write('%s %s\n' % (opacity_dir, opacity_type))
    f.write(f'{star_temperature:.12g} {star_radius:.12g}\n\n')
    f.write('# SPECIES\n# SPID PSG_MOL ISO NAME ABUND\n')
    for spid, mol, iso, name, abundance in species: f.write(f'{spid:3d} {mol:3d} {iso:2d} {name} {abundance:.9g}\n')
    f.write('\n# VIBRATIONAL STATES\n# SID SPID VID PSG_VID ENERGY GVIB\n')
    for sid, spid, vid, psg_id, energy, g, label in states: f.write(f'{sid:4d} {spid:3d} {vid:3d} {psg_id:5d} {energy:12.6f} {g:.1f}  # {label}\n')
    f.write('\n# VIBRATIONAL PARTITION FUNCTIONS\n')
    f.write('QVIB ' + str(len(qgrid)) + ' ' + ' '.join(f'{T:g}' for T in qgrid) + '\n')
    for spid, mol, iso, name, abundance in species: f.write(f'{spid:3d} ' + ' '.join(f'{q:.16e}' for q in qvib_table[spid]) + '\n')
    f.write('\n# RADIATIVE BANDS\n# BID SID_UP SID_LOW AUL AUL0\n')
    for bid, up, low, aul, aul_original in bands: f.write(f'{bid:4d} {up:4d} {low:4d} {aul:.12e} {aul_original:.12e}\n')
    f.write('\n# KINETIC TEMPERATURE GRID (K)\n')
    f.write(' '.join(f'{T:g}' for T in tgrid) + '\n')
    f.write('\n# REACTIONS\n# RID R1SP R1SID R2SP R2SID P1SP P1SID P2SP P2SID REV K(T1)..K(T16)\n')
    idx = 0
    for family, count in family_counts:
        f.write(f'# {family}: {count} reactions\n')
        if family == 'CO2 bending-mode V-T quenching': f.write('# C.9: laboratory-anchored Goussev law; low-T analytic-slope continuation; Fermi normalization at 200 K; n>=3 extrapolated\n')
        for rid, a, b, c, d, e, h, i, j, rev, rates in reactions[idx:idx + count]: f.write(f'{rid:4d} {a:d} {b:d} {c:d} {d:d} {e:d} {h:d} {i:d} {j:d} {rev:d} ' + ' '.join(f'{rate:.12e}' for rate in rates) + '\n')
        idx += count

print(f'{output.name}: {len(species)} species, {len(states)} states, {len(bands)} Aul bands, {len(reactions)} reactions')
print('\n'.join(f'{family}: {count}' for family, count in family_counts if count))
