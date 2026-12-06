===============================================================================
 NON-LTE GENERALIZED PLANETARY SOLVER
 User guide
 Geronimo Villanueva, NASA-GSFC
 Latest updated on 29 November 2026
===============================================================================

PURPOSE
-------------------------------------------------------------------------------

The non-local thermodynamic equilibrium (non-LTE or nLTE) solver calculates
molecular vibrational populations and vibrational temperatures (Tvib) in
planetary atmospheres, accounting for radiative and collisional processes.
In LTE, the vibrational temperatures equal the local kinetic temperature
(Tkin). In non-LTE, they can differ, particularly at low atmospheric densities.

The resulting atmosphere can be loaded into the Planetary Spectrum Generator
(PSG) to simulate spectra using the computed vibrational temperatures.

===============================================================================
 BEFORE YOU START
===============================================================================

Download the spectroscopy tables and correlated-k tables needed for the solver.
All the needed spectroscopy is available for download at:
http://psg.gsfc.nasa.gov/data/linelists/gsfc/nlte_spec.zip
The 'spec' directory should be available to the solver and configuration genrator

Use a terminal in the solver directory. Keep the supplied files and directory
structure together. On Windows, a Linux environment such as WSL is recommended.
You will need:

  - Python 3 (the configuration generator uses the standard library).
  - A C compiler and make, with POSIX threads support.
  - NumPy and Matplotlib for the comparison plots. If not installed, run:

        python -m pip install numpy matplotlib

  - The atmospheric profiles, spectroscopic data and opacity tables supplied
    for the selected planet.
  - Access to PSG at https://psg.gsfc.nasa.gov/ for spectral simulations.

Main files and directories:

  nlte_config.py          Run settings and molecular reaction network.
  nlte_solver.c           C source code of the non-LTE solver.
  Makefile                Instructions for compiling the solver.
  nlte_atmosphere_*.txt   Input atmospheric profiles for each planet.
  spec/                   Input spectroscopy and opacity data (default path).
  trans/                  Interpolated opacity data (default output path).
  profiles/               Published reference profiles and comparison tools.

The two directories spec/ and trans/ must be different. The solver can create
trans/ as needed. Do not rename or renumber the supplied spectroscopic levels.

===============================================================================
 HOW TO RUN A SIMULATION
===============================================================================

[1] EDIT THE RUN PARAMETERS
-------------------------------------------------------------------------------

Edit the parameters at the beginning of nlte_config.py using a text editor.
For a first run, use one of the supplied planetary cases and leave the molecular
level selections and reaction coefficients unchanged.

  planet           Select 'Venus', 'Earth', 'Mars', 'Jupiter', 'Titan' or
                   'Pluto'. This selects the molecular network and the input
                   file nlte_atmosphere_<planet>.txt (lowercase planet name).

  opacity_type     Select the pressure-broadening suffix: '', '_H2', '_He'
                   or '_CO2', according to the atmosphere and available data.

  opacity_mode     'corrk' selects correlated-k opacities. Use the supplied
                   setting unless the corresponding alternative opacity data
                   are available.

  opacity_dir      Directory containing the original opacity tables.
                   Default: 'spec'.

  opacity_temp     Directory for interpolated opacity tables.
                   Default: 'trans'.

  vibrational_dir  Directory containing the .vib and .band spectroscopy files.
                   Default: 'spec'.

  star_temperature Stellar temperature in K. Default: 5772.0 (Sun).
  star_radius      Stellar radius in solar radii. Default: 1.0 (Sun).

The atmospheric input file specifies the illumination (airmass), distance from
the star in AU, surface and space temperatures, surface emissivity, and the
altitude, pressure, kinetic temperature and composition of each layer.
For other stars, use consistent stellar parameters, distance and illumination.

[2] GENERATE THE NON-LTE CONFIGURATION
-------------------------------------------------------------------------------

From the solver directory, type:

        python nlte_config.py

This generates nlte_config.txt, containing the selected species, vibrational
levels, radiative bands, temperature grid and collisional reaction coefficients.
The vibrational degeneracies (gvib) are read directly from the .vib files.

The script prints the numbers of species, states, bands and reactions.
Check that it completes without errors before continuing. Regenerate this file
whenever you change the run parameters. Do not edit the generated file by hand.
If raw spectroscopy is missing, the script may reuse an existing configuration;
use the matching raw files to ensure that the spectroscopy is up to date.

[3] COMPILE THE SOLVER
-------------------------------------------------------------------------------

        make

This builds the executable nlte_solver from the C source code. If compilation
fails, check that make and a C compiler are installed and that you are in the
correct directory. Recompile whenever you change the C source code.

[4] RUN THE SOLVER
-------------------------------------------------------------------------------

        ./nlte_solver

The solver reads nlte_config.txt and the selected atmosphere, prepares the
opacity data and iteratively solves the molecular population equations.
The first run may take longer because opacity interpolation is required.

Monitor the iteration messages in the terminal. Check that the solver reports
CONVERGED and exits successfully. A file containing the last iterate may exist
even if the solver fails to converge; do not treat it as a final solution.

[5] LOAD THE NON-LTE ATMOSPHERE INTO PSG
-------------------------------------------------------------------------------

After a successful run, locate the generated atmosphere configuration file:

        nlte_atmosphere_cfg.txt

Open PSG (https://psg.gsfc.nasa.gov/) and follow these steps:

  a. Open 'Change Composition'.
  b. In the atmosphere drop-down, select 'Atmospheric file template'.
  c. Click 'Load' and select nlte_atmosphere_cfg.txt.
  d. Check the loaded atmosphere, composition and observing geometry.
  e. Select the desired instrument, spectral range and resolution, then
     generate the spectrum using the normal PSG workflow.

Upload the generated configuration, not the original solver atmosphere input
or the molecular database nlte_config.txt. The generated atmosphere contains
the level-specific Tvib profiles needed for the non-LTE spectral calculation.

[6] COMPARE THE RESULTS WITH PUBLISHED PROFILES
-------------------------------------------------------------------------------

The profiles/ directory contains comparison plots and published reference
profiles for several planets. Use the comparison script for the planet you
simulated and make sure it reads the newly generated nlte_tvibs.txt.

        python compare.py

Run this command from the directory containing the appropriate compare.py,
with the model output and reference files at the paths specified in the script.
If the script expects a local copy of nlte_tvibs.txt, copy the latest solver
output there before running it. The plots compare computed Tvib profiles to
published results and should also show Tkin for reference.

A comparison is meaningful only if the planetary atmosphere, illumination,
isotopologue and vibrational level match the published case.

===============================================================================
 OUTPUT FILES AND QUALITY CHECKS
===============================================================================

  nlte_config.txt          Generated molecular database and run configuration.
  nlte_tvibs.txt           Computed vibrational temperatures and atmospheric
                           layer information, with identifiers for each state.
  nlte_atmosphere_cfg.txt  Atmosphere configuration for uploading to PSG.
  nlte_convergence.txt     Iteration history and convergence diagnostics.
  nlte_physics.txt         Population and physical consistency diagnostics.
  nlte_rates.txt           Radiative and collisional rate diagnostics.
  nlte_opacity.txt         Opacity diagnostics.

Before interpreting spectra, confirm convergence and inspect the Tvib profiles
and the physics diagnostics. Tkin and Tvib are in K; the solver atmosphere
uses pressure in Pa and altitude in km. The generated PSG file uses PSG's
own atmosphere format.

The model solves only the selected vibrational states. Collisional data and
extrapolations have limitations; the reaction comments in nlte_config.py and
references in the profiles directory provide scientific context. Convergence
alone does not establish the physical accuracy of a simulation.

Keep a copy of the input settings, generated configuration, atmospheric input,
final output files and comparison plots for each completed simulation. A new
run can overwrite the output files of a previous run.

===============================================================================
 QUICK COMMAND REFERENCE
===============================================================================

  In the solver directory, after editing nlte_config.py:

        python nlte_config.py
        make
        ./nlte_solver

  Upload nlte_atmosphere_cfg.txt into PSG.

  In the appropriate comparison script directory:

        python compare.py

===============================================================================
