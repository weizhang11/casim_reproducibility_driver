#!/usr/bin/env python3
"""Write the case files (&case_nml) read by the CASIM driver with l_cases.

Each case is the initial profile of a published single-column case.  The
driver reads potential temperature theta (K) and the water vapour mixing
ratio qv (kg/kg) against height.  Where a case gives liquid-water potential
temperature and total water, the driver starts from theta = thetal and
qv = total water, i.e. with all water as vapour; any supersaturation is then
condensed by CASIM in the first time step.  Total water given as a specific
humidity q is converted to a mixing ratio, q / (1 - q).

The updraft settings (w_max, w_t1, w_ztop, w_dz_taper) are this study's
choices, not part of the published cases.  The updraft has the half-sine form
of the 1-D cases of the Kinematic Driver (Shipway and Hill 2012), with one
long pulse (W_T1 = 3600 s, the first hour of the two-hour runs of
input_cases.lst), so that the condensate is not all released at once: a
short, strong pulse followed by w = 0 dropped up to 26 g/kg of rain at once
in LBA.
Each case sets the lift instead of the peak updraft: the height that air below
w_ztop rises during the pulse, w_lift = w_max * w_t1 * 2 / pi, chosen to carry
the boundary-layer air well through condensation.

Usage:  python3 make_cases.py          (writes *.nml next to this script)
"""
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))

W_T1 = 3600.0    # length of the updraft pulse (s): the first hour of the run


def peak_updraft(w_lift, w_t1=W_T1):
    """Peak updraft (m/s) of a half-sine pulse that lifts air by w_lift (m)."""
    return w_lift * np.pi / (2.0 * w_t1)


def mixing_ratio(q):
    """Specific humidity (kg/kg) to mixing ratio (kg/kg)."""
    q = np.asarray(q, dtype=float)
    return q / (1.0 - q)


def write_case(name, source, p_sfc, z, theta, qv, w_lift, w_ztop,
               w_dz_taper, notes, dthetadz_above=None, w_t1=W_T1):
    w_max = peak_updraft(w_lift, w_t1)
    z, theta, qv = (np.asarray(a, dtype=float) for a in (z, theta, qv))
    assert len(z) == len(theta) == len(qv) and np.all(np.diff(z) > 0)
    path = os.path.join(HERE, name + '.nml')
    with open(path, 'w') as f:
        f.write('! %s: written by make_cases.py; edit that script, not this file.\n' % name)
        for line in notes:
            f.write('! %s\n' % line)
        f.write('&case_nml\n')
        f.write("  name   = '%s'\n" % name)
        f.write("  source = '%s'\n" % source)
        f.write('  p_sfc  = %.1f\n' % p_sfc)
        if dthetadz_above is not None:
            f.write('  dthetadz_above = %.4e\n' % dthetadz_above)
        f.write('  ! updraft: lifts the air below w_ztop by %.0f m over the pulse\n' % w_lift)
        f.write('  w_max = %.4f,  w_t1 = %.1f,  w_ztop = %.1f,  w_dz_taper = %.1f\n'
                % (w_max, w_t1, w_ztop, w_dz_taper))
        for label, values, fmt in (('z_in', z, '%.3f'), ('theta_in', theta, '%.4f'),
                                   ('qv_in', qv, '%.6e')):
            f.write('  %s =\n' % label)
            for i in range(0, len(values), 6):
                f.write('    ' + ', '.join(fmt % v for v in values[i:i + 6]) + ',\n')
        f.write('/\n')
    print('wrote %s (%d levels)' % (path, len(z)))


# -----------------------------------------------------------------------------
# BOMEX: trade-wind cumulus, little or no rain.  A 400 m lift keeps it so
# (cloud from about 25 min, drizzle only); 750 m made it rain at the ground.
# Siebesma et al. (2003), J. Atmos. Sci. 60, 1201-1219; piecewise-linear
# thetal and total water (specific humidity), surface pressure 1015 hPa.
# -----------------------------------------------------------------------------
write_case(
    'bomex',
    'Siebesma et al. 2003, JAS 60, 1201 (BOMEX)',
    p_sfc=101500.0,
    z=[0.0, 520.0, 1480.0, 2000.0, 3000.0],
    theta=[298.7, 298.7, 302.4, 308.2, 311.85],
    qv=mixing_ratio(np.array([17.0, 16.3, 10.7, 4.2, 3.0]) * 1e-3),
    w_lift=400.0, w_ztop=2000.0, w_dz_taper=1000.0,
    notes=['theta = thetal and qv = total water (converted to a mixing ratio).',
           'Above 3000 m: dry, theta rising at dthetadz_above.'])

# -----------------------------------------------------------------------------
# RICO: precipitating trade-wind cumulus.
# vanZanten et al. (2011), J. Adv. Model. Earth Syst. 3, M06001; surface
# pressure 1015.4 hPa.  Total water given as specific humidity.
# -----------------------------------------------------------------------------
write_case(
    'rico',
    'vanZanten et al. 2011, JAMES 3, M06001 (RICO)',
    p_sfc=101540.0,
    z=[0.0, 740.0, 3260.0, 4000.0],
    theta=[297.9, 297.9, 297.9 + (317.0 - 297.9) / (4000.0 - 740.0) * (3260.0 - 740.0), 317.0],
    qv=mixing_ratio(np.array([16.0, 13.8, 2.4, 1.8]) * 1e-3),
    w_lift=1500.0, w_ztop=3000.0, w_dz_taper=1000.0,
    notes=['theta = thetal and qv = total water (converted to a mixing ratio).',
           'Above 4000 m: dry, theta rising at dthetadz_above.'])

# -----------------------------------------------------------------------------
# ISDAC: Arctic mixed-phase stratocumulus (flight 31, 26 April 2008).
# Ovchinnikov et al. (2014), J. Adv. Model. Earth Syst. 6, 223-248; analytic
# thetal and total water (g/kg), surface pressure 1020 hPa.  The initial cloud
# layer (about 400-825 m) is supersaturated when all water is vapour; CASIM
# condenses it in the first step.  Sampled every 25 m, with an extra point
# just below each jump (825 m and 2045 m).  A 200 m lift keeps the cloud near
# its observed depth; 300 m or more also saturates the dry layer above the
# inversion and spreads the cloud up to 2-2.4 km.
# -----------------------------------------------------------------------------
def isdac_thetal(z):
    if z < 400.0:
        return 265.0 + 0.004 * (z - 400.0)
    if z < 825.0:
        return 265.0
    if z < 2045.0:
        return 266.0 + (z - 825.0) ** 0.3
    return 271.0 + (z - 2000.0) ** 0.33


def isdac_qt(z):
    if z < 400.0:
        return 1.5 - 0.00075 * (z - 400.0)
    if z < 825.0:
        return 1.5
    if z < 2045.0:
        return 1.2
    return 0.5 - 0.000075 * (z - 2045.0)


z_isdac = sorted(set(np.arange(0.0, 5000.0 + 1.0, 25.0).tolist() + [824.999, 2044.999]))
write_case(
    'isdac',
    'Ovchinnikov et al. 2014, JAMES 6, 223 (ISDAC)',
    p_sfc=102000.0,
    z=z_isdac,
    theta=[isdac_thetal(z) for z in z_isdac],
    qv=mixing_ratio(np.array([isdac_qt(z) for z in z_isdac]) * 1e-3),
    w_lift=200.0, w_ztop=3000.0, w_dz_taper=1500.0,
    notes=['theta = thetal and qv = total water (converted to a mixing ratio).',
           'The cloud layer starts supersaturated; CASIM condenses it in step 1.',
           'Above 5000 m: dry, theta rising at dthetadz_above.'])

# -----------------------------------------------------------------------------
# LBA: deep convection over Amazonia (TRMM-LBA, 23 February 1999).
# Initial sounding of Grabowski et al. (2006), Q. J. R. Meteorol. Soc. 132,
# 317-344: height (m), theta (K), water vapour mixing ratio (kg/kg); surface
# pressure 991.3 hPa.  Digital copy: DEPHY-SCM case library, LBA/REF/init.txt.
# -----------------------------------------------------------------------------
lba = np.array([
    [0.0, 297.60, 0.01856], [464.0, 300.46, 0.01648], [573.0, 300.83, 0.01644],
    [1100.0, 303.29, 0.01460], [1653.0, 305.78, 0.01275], [2216.0, 308.52, 0.01094],
    [2760.0, 311.08, 0.00912], [3297.0, 313.73, 0.00855], [3824.0, 316.21, 0.00700],
    [4327.0, 318.28, 0.00600], [4787.0, 319.99, 0.00500], [5242.0, 322.42, 0.00450],
    [5686.0, 324.91, 0.00400], [6131.0, 327.71, 0.00328], [6578.0, 329.39, 0.00278],
    [6996.0, 331.64, 0.00196], [7431.0, 333.21, 0.00172], [7881.0, 334.25, 0.00132],
    [8300.0, 336.32, 0.00078], [8718.0, 337.93, 0.00065], [9149.0, 339.54, 0.00047],
    [9611.0, 341.37, 0.00031], [10084.0, 342.63, 0.00021], [10573.0, 343.62, 0.00015],
    [11008.0, 344.69, 0.00014], [11460.0, 345.64, 0.00008], [11966.0, 347.10, 0.00005],
    [12472.0, 347.65, 0.00003], [12971.0, 348.14, 0.00002], [13478.0, 349.03, 0.00001],
    [13971.0, 350.21, 0.000005], [14443.0, 352.92, 0.000003], [14956.0, 355.29, 0.000002],
    [15458.0, 358.96, 0.000001], [16019.0, 362.90, 0.0000005], [16491.0, 371.65, 0.0000005],
    [16961.0, 381.97, 0.0000006], [17442.0, 388.57, 0.00000046], [17934.0, 398.86, 0.00000047],
    [18397.0, 414.38, 0.00000082], [18851.0, 431.71, 0.00000146], [19331.0, 442.54, 0.00000129],
    [19809.0, 457.42, 0.00000153], [20321.0, 472.88, 0.00000164], [20813.0, 488.29, 0.00000168],
    [21329.0, 506.10, 0.00000178], [30000.0, 763.02, 0.00000747]])
write_case(
    'lba',
    'Grabowski et al. 2006, QJRMS 132, 317 (TRMM-LBA)',
    p_sfc=99130.0,
    z=lba[:, 0], theta=lba[:, 1], qv=lba[:, 2],
    w_lift=5750.0, w_ztop=14000.0, w_dz_taper=2000.0,
    notes=['theta and qv as given (no initial cloud).'])
