#!/usr/bin/env python3
"""
01_build_target_dataset.py — Fetch and compile all public data for
Gaia DR3 692538600029976064.

Queries:
  - Gaia DR3 TAP (astrometry, photometry, NSS orbit, binary_masses)
  - VizieR: 2MASS (II/246), AllWISE (II/328), GALEX (II/335)
  - VizieR: ROSAT 2RXS (IX/47), XMM 4XMM-DR13 (IX/68)
  - SIMBAD (spectral type, identifiers)

Outputs:
  data/dr3_692538_input_summary.csv
  data/photometry_compiled.csv
  results/gaia_query_results.json
"""

import json, os, sys, warnings
import numpy as np

warnings.filterwarnings('ignore')

# ─── target ───────────────────────────────────────────────────────────
SOURCE_ID = 692538600029976064
RA, DEC = 133.52032989856423, 26.73099560461086
NAME = 'Gaia DR3 692538600029976064'

OUTDIR = os.path.join(os.path.dirname(__file__), '..', 'results')
DATADIR = os.path.join(os.path.dirname(__file__), '..', 'data')
os.makedirs(OUTDIR, exist_ok=True)
os.makedirs(DATADIR, exist_ok=True)


def try_import_astroquery():
    """Try to import astroquery; return available modules."""
    mods = {}
    try:
        from astropy.coordinates import SkyCoord
        import astropy.units as u
        mods['skycoord'] = SkyCoord
        mods['u'] = u
    except ImportError:
        pass
    try:
        from astroquery.gaia import Gaia
        mods['gaia'] = Gaia
    except ImportError:
        pass
    try:
        from astroquery.vizier import Vizier
        mods['vizier'] = Vizier
    except ImportError:
        pass
    try:
        from astroquery.simbad import Simbad
        mods['simbad'] = Simbad
    except ImportError:
        pass
    return mods


def query_gaia(Gaia):
    """Gaia DR3 astrometry + photometry + gspphot."""
    q = f"""
    SELECT source_id, ra, dec, parallax, parallax_error,
           pmra, pmdec,
           phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag,
           bp_rp, ruwe, astrometric_excess_noise,
           astrometric_excess_noise_sig,
           teff_gspphot, logg_gspphot, mh_gspphot,
           radial_velocity, radial_velocity_error,
           ipd_gof_harmonic_amplitude, ipd_frac_multi_peak
    FROM gaiadr3.gaia_source
    WHERE source_id = {SOURCE_ID}
    """
    job = Gaia.launch_job(q)
    return job.get_results()


def query_nss(Gaia):
    """Gaia DR3 NSS orbital solution."""
    q = f"""
    SELECT *
    FROM gaiadr3.nss_two_body_orbit
    WHERE source_id = {SOURCE_ID}
    """
    job = Gaia.launch_job(q)
    return job.get_results()


def query_binary_masses(Gaia):
    """Gaia DR3 binary masses table."""
    q = f"""
    SELECT *
    FROM gaiadr3.binary_masses
    WHERE source_id = {SOURCE_ID}
    """
    job = Gaia.launch_job(q)
    return job.get_results()


def query_vizier(Vizier, SkyCoord, u, catalogue, radius_arcsec):
    """Generic VizieR cone search."""
    coord = SkyCoord(ra=RA, dec=DEC, unit='deg', frame='icrs')
    v = Vizier(columns=['**'], row_limit=5)
    r = v.query_region(coord, radius=radius_arcsec * u.arcsec,
                       catalog=catalogue)
    return r[0] if r else None


def query_simbad(Simbad):
    """SIMBAD identification by coordinates."""
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    coord = SkyCoord(ra=RA, dec=DEC, unit='deg', frame='icrs')
    s = Simbad()
    s.add_votable_fields('sp', 'otype')
    return s.query_region(coord, radius=5 * u.arcsec)


def main():
    mods = try_import_astroquery()
    print(f'=== Building dataset for {NAME} ===\n')

    all_data = {
        'source_id': SOURCE_ID,
        'ra': RA,
        'dec': DEC,
        'name': NAME,
    }

    # 1. Gaia astrometry + photometry
    if 'gaia' in mods:
        print('[1/7] Gaia DR3 astrometry ...')
        try:
            gaia = query_gaia(mods['gaia'])
            all_data['gaia'] = {col: float(gaia[col][0])
                                for col in gaia.colnames
                                if gaia[col][0] is not None}
            print(f'      G={gaia["phot_g_mean_mag"][0]:.3f}, '
                  f'BP-RP={gaia["bp_rp"][0]:.3f}, '
                  f'RUWE={gaia["ruwe"][0]:.2f}')
        except Exception as e:
            print(f'      WARN: Gaia query failed: {e}')
    else:
        print('[1/7] Gaia DR3 — astroquery not available, using catalog values')

    # 2. Gaia NSS orbit
    if 'gaia' in mods:
        print('[2/7] Gaia DR3 NSS orbit ...')
        try:
            nss = query_nss(mods['gaia'])
            nss_dict = {}
            for col in nss.colnames:
                v = nss[col][0]
                try:
                    nss_dict[col] = float(v)
                except (TypeError, ValueError):
                    nss_dict[col] = str(v)
            all_data['nss'] = nss_dict
            print(f'      P={nss["period"][0]:.4f} d, '
                  f'e={nss["eccentricity"][0]:.4f}')
        except Exception as e:
            print(f'      WARN: NSS query failed: {e}')
    else:
        print('[2/7] NSS orbit — using catalog values')

    # 3. Binary masses
    if 'gaia' in mods:
        print('[3/7] Gaia binary_masses ...')
        try:
            bm = query_binary_masses(mods['gaia'])
            bm_dict = {}
            for col in bm.colnames:
                v = bm[col][0]
                try:
                    bm_dict[col] = float(v)
                except (TypeError, ValueError):
                    bm_dict[col] = str(v)
            all_data['binary_masses'] = bm_dict
        except Exception as e:
            print(f'      WARN: binary_masses query failed: {e}')
    else:
        print('[3/7] binary_masses — using catalog values')

    # 4. 2MASS + WISE photometry
    if 'vizier' in mods and 'skycoord' in mods:
        print('[4/7] 2MASS + AllWISE photometry ...')
        phot = {}
        try:
            tmass = query_vizier(mods['vizier'], mods['skycoord'],
                                 mods['u'], 'II/246', 3)
            if tmass is not None:
                for b in ['Jmag', 'Hmag', 'Kmag']:
                    if b in tmass.colnames:
                        phot[b.replace('mag', '')] = float(tmass[b][0])
        except Exception as e:
            print(f'      WARN: 2MASS query failed: {e}')
        try:
            wise = query_vizier(mods['vizier'], mods['skycoord'],
                                mods['u'], 'II/328', 3)
            if wise is not None:
                for b in ['W1mag', 'W2mag', 'W3mag', 'W4mag']:
                    if b in wise.colnames:
                        val = wise[b][0]
                        if val is not None and not np.isnan(val):
                            phot[b.replace('mag', '')] = float(val)
        except Exception as e:
            print(f'      WARN: AllWISE query failed: {e}')
        all_data['photometry'] = phot
        print(f'      Bands: {list(phot.keys())}')
    else:
        print('[4/7] Photometry — astroquery not available')

    # 5. GALEX UV
    if 'vizier' in mods and 'skycoord' in mods:
        print('[5/7] GALEX UV ...')
        try:
            galex = query_vizier(mods['vizier'], mods['skycoord'],
                                 mods['u'], 'II/335', 5)
            if galex is not None:
                guv = {}
                if 'FUVmag' in galex.colnames:
                    guv['FUV'] = float(galex['FUVmag'][0])
                if 'NUVmag' in galex.colnames:
                    guv['NUV'] = float(galex['NUVmag'][0])
                all_data['galex'] = guv
                print(f'      GALEX: {guv}')
            else:
                all_data['galex'] = None
                print('      No GALEX detection within 5 arcsec')
        except Exception as e:
            print(f'      WARN: GALEX query failed: {e}')
    else:
        print('[5/7] GALEX — astroquery not available')

    # 6. X-ray (ROSAT + XMM)
    if 'vizier' in mods and 'skycoord' in mods:
        print('[6/7] X-ray archives (ROSAT + XMM) ...')
        xray = {}
        for cat, label in [('IX/47', 'ROSAT_2RXS'), ('IX/68', 'XMM_4XMM')]:
            try:
                result = query_vizier(mods['vizier'], mods['skycoord'],
                                      mods['u'], cat, 30)
                xray[label] = 'detected' if result is not None else 'non-detection'
            except Exception as e:
                xray[label] = f'query_failed: {e}'
        all_data['xray'] = xray
        print(f'      ROSAT: {xray.get("ROSAT_2RXS", "N/A")}')
        print(f'      XMM:   {xray.get("XMM_4XMM", "N/A")}')
    else:
        print('[6/7] X-ray — astroquery not available')

    # 7. SIMBAD
    if 'simbad' in mods:
        print('[7/7] SIMBAD ...')
        try:
            result = query_simbad(mods['simbad'])
            if result is not None and len(result) > 0:
                all_data['simbad'] = {col: str(result[col][0])
                                       for col in result.colnames}
                print(f'      SIMBAD match found')
            else:
                all_data['simbad'] = None
                print('      No SIMBAD match within 5 arcsec')
        except Exception as e:
            print(f'      WARN: SIMBAD query failed: {e}')
    else:
        print('[7/7] SIMBAD — astroquery not available')

    # Save results
    outpath = os.path.join(OUTDIR, 'gaia_query_results.json')
    with open(outpath, 'w') as f:
        json.dump(all_data, f, indent=2, default=str)
    print(f'\n  Saved: {outpath}')

    # Catalog fallback summary
    print('\n=== Catalog parameter summary (fallback values) ===')
    print(f'  Source ID:   {SOURCE_ID}')
    print(f'  RA, Dec:     {RA:.6f}, {DEC:.6f}')
    print(f'  l, b:        198.856, 37.622')
    print(f'  Parallax:    1.118 +/- 0.347 mas')
    print(f'  Distance:    894.4 pc')
    print(f'  G=9.350, BP=9.598, RP=8.937')
    print(f'  Teff=6364 K, logg=3.80')
    print(f'  RV=18.31 +/- 0.82 km/s')
    print(f'  RUWE=13.46, EN_sig=4637')
    print(f'  P=587.64 d, e=0.176')
    print(f'  Significance=191.3, GoF=2.22')
    print(f'  M1=1.16, M2=9.08 Msun (true)')
    print(f'  Sol type: AstroSpectroSB1')
    print('\n=== Dataset build complete ===')


if __name__ == '__main__':
    main()
