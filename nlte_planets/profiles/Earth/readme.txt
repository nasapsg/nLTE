===============================================================================
 EARTH NON-LTE REFERENCE DATA - GRANADA
===============================================================================

The GRANADA reference atmospheres and vibrational temperatures are provided
by the Instituto de Astrofisica de Andalucia (IAA-CSIC). The original data
archives are not redistributed with this solver package. Obtain them directly
from the authors' website.

[1] DOWNLOAD THE DATA
-------------------------------------------------------------------------------

Official data page (24 April 2012):
https://home.iaa.csic.es/~puertas/granada.html

Reference atmospheres (pressure, kinetic temperature and gas abundances):
https://home.iaa.csic.es/~puertas/granada/ig2_v25/ref_atm.zip

Vibrational temperatures (published non-LTE reference profiles):
https://home.iaa.csic.es/~puertas/granada/ig2_v25/vts.zip

Use the original 2012 IG2 v25 archives, not the later MIPAS updates. Both
archives cover 48 cases: four months (January, April, July and October),
six latitudes (-75, -45, -10, +10, +45, +75 degrees) and day/night conditions.
The reference atmospheric profiles extend from the surface to 200 km.

[2] INSTALL THE DATA
-------------------------------------------------------------------------------

Save both ZIP files in the Earth profiles directory, alongside atmosphere.py
(e.g., profiles/Earth/). Extract both archives there. On Linux or macOS:

  unzip ref_atm.zip
  unzip vts.zip

On Windows, use Extract All or an equivalent archive extraction tool.
Check that the resulting directory structure is as follows:

  <Earth profiles directory>/
      README_GRANADA.txt
      atmosphere.py
      ref_atm/
          april+45_day_pt.dat
          april+45_day.dat
          ...
      vts/
          april+45_day/
              kop_vt_0021
              ...
          ...

Do not add an extra nested ref_atm/ or vts/ directory during extraction.
Keep the original filenames unchanged.

[3] USE THE REFERENCE DATA
-------------------------------------------------------------------------------

From the directory containing atmosphere.py, edit MONTH, LATITUDE and
DAY_NIGHT in that script to select the desired Earth case. The default
case is April, 45 degrees north, daytime.

  python atmosphere.py

The supplied Earth atmosphere script reads the corresponding pressure,
kinetic temperature, gas abundance and vibrational temperature files. It
writes nlte_atmosphere_earth.txt to the solver directory (two levels above
by default), and nlte_tvibs_earth.csv to the current directory for reference
comparisons. Adjust OUTPUT if your directory layout is different.

Follow the main solver README to configure and run the Earth simulation.
Use matching reference and simulation cases for meaningful comparisons.

[4] SCIENTIFIC REFERENCE
-------------------------------------------------------------------------------

Funke, B., Lopez-Puertas, M., Garcia-Comas, M., Kaufmann, M., Hoepfner, M.,
and Stiller, G. P. (2012).
GRANADA: A Generic RAdiative traNsfer AnD non-LTE population algorithm.
Journal of Quantitative Spectroscopy and Radiative Transfer, 113(14),
1771-1817.
https://doi.org/10.1016/j.jqsrt.2012.05.001

Please cite the original publication when using the GRANADA data. Consult
IAA-CSIC or the authors regarding data usage and redistribution permissions.
If the direct archive links change, consult the official data page above.

===============================================================================
