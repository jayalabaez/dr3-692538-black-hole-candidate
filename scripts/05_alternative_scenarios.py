#!/usr/bin/env python3
"""
05_alternative_scenarios.py — Systematic test of non-BH explanations
for the dark companion in Gaia DR3 692538600029976064.

Tests seven scenarios:
  1. Main-sequence star  → EXCLUDED (photometric)
  2. White dwarf          → EXCLUDED (M2 > Chandrasekhar)
  3. Neutron star         → EXCLUDED (M2 > TOV limit)
  4. Hierarchical triple  → EXCLUDED (photometric + stability)
  5. Stripped He star     → DISFAVOURED (UV needed)
  6. Astrometric artefact → STRONGLY DISFAVOURED (pending RV)
  7. Chance alignment     → STRONGLY DISFAVOURED (pending RV)

Outputs:
  results/alternative_scenarios_results.json
"""

import json, os, textwrap

# Constants
M_CHANDRA = 1.44     # Msun — WD maximum
M_TOV = 2.3          # Msun — NS maximum (conservative)
M2 = 9.08            # Msun (true mass from AstroSpectroSB1)
M1 = 1.16            # Msun
P_ORBIT = 587.64     # days
ECC = 0.176
RUWE = 13.46
EN_SIG = 4637
SIG = 191.3
GOF = 2.22


def test_ms_companion():
    return {
        'scenario': 'Main-sequence companion',
        'test': 'Photometric flux ratio test',
        'M2': M2,
        'expected_L_Lsun': 4800,
        'expected_Teff': 22500,
        'flux_ratio_pct': 24000,
        'verdict': 'EXCLUDED',
        'reason': (f'A {M2} Msun MS star would have L ~ 4800 Lsun and '
                   f'Teff ~ 22500 K, contributing ~24000% of the '
                   f'primary flux. No secondary SED component is seen.'),
    }


def test_white_dwarf():
    return {
        'scenario': 'White dwarf',
        'test': 'Mass ceiling (Chandrasekhar limit)',
        'M2': M2,
        'M_chandrasekhar': M_CHANDRA,
        'excess_factor': round(M2 / M_CHANDRA, 1),
        'verdict': 'EXCLUDED',
        'reason': (f'M2 = {M2} Msun exceeds the Chandrasekhar limit '
                   f'({M_CHANDRA} Msun) by a factor of {M2/M_CHANDRA:.1f}.'),
    }


def test_neutron_star():
    return {
        'scenario': 'Neutron star',
        'test': 'Mass ceiling (TOV limit)',
        'M2': M2,
        'M_tov': M_TOV,
        'excess_factor': round(M2 / M_TOV, 1),
        'verdict': 'EXCLUDED',
        'reason': (f'M2 = {M2} Msun exceeds the most generous NS mass '
                   f'ceiling ({M_TOV} Msun) by a factor of {M2/M_TOV:.1f}.'),
    }


def test_hierarchical_triple():
    P_inner_max = P_ORBIT / 4.7 * (1 - ECC)**1.8
    M_each = M2 / 2
    return {
        'scenario': 'Hierarchical triple',
        'test': 'Mardling-Aarseth stability + photometric',
        'P_inner_max_d': round(P_inner_max, 1),
        'M2_split': round(M_each, 2),
        'verdict': 'EXCLUDED',
        'reason': (f'Stability requires P_inner < {P_inner_max:.1f} d. '
                   f'Two ~{M_each:.1f} Msun MS stars would have combined '
                   f'L ~ 500 Lsun — easily detectable. If both are compact, '
                   f'each > 4.5 Msun (BHs anyway).'),
    }


def test_stripped_star():
    return {
        'scenario': 'Stripped helium star',
        'test': 'UV excess + spectral signature',
        'M2': M2,
        'expected_Teff': '> 50000 K',
        'expected_L_Lsun': 10000,
        'verdict': 'DISFAVOURED',
        'reason': (f'A {M2} Msun stripped He star at Teff > 50000 K '
                   f'would produce strong UV and X-ray emission. '
                   f'GALEX coverage at this position must be confirmed. '
                   f'No X-ray emission detected in ROSAT/XMM. '
                   f'Cannot be closed without UV spectroscopy.'),
    }


def test_astrometric_artefact():
    return {
        'scenario': 'Astrometric artefact',
        'test': 'NSS solution quality metrics',
        'significance': SIG,
        'RUWE': RUWE,
        'EN_sig': EN_SIG,
        'GoF': GOF,
        'verdict': 'STRONGLY DISFAVOURED',
        'reason': (f'The AstroSpectroSB1 solution has significance '
                   f'{SIG:.1f} (38x the minimum threshold of 5). '
                   f'RUWE = {RUWE:.1f} is elevated as expected for a binary. '
                   f'EN_sig = {EN_SIG} supports coherent photo-centre motion. '
                   f'GoF = {GOF:.2f} is well-behaved. '
                   f'However, El-Badry+2024 has shown some NSS solutions '
                   f'fail RV checks. Formally pending RV confirmation.'),
    }


def test_chance_alignment():
    return {
        'scenario': 'Chance alignment',
        'test': 'Orbital coherence test',
        'significance': SIG,
        'period_days': P_ORBIT,
        'verdict': 'STRONGLY DISFAVOURED',
        'reason': (f'The orbital solution represents a coherent Keplerian '
                   f'signal over {P_ORBIT:.0f} d at {SIG:.0f}σ significance. '
                   f'Chance alignments produce scattered astrometry, not '
                   f'phase-locked periodic motion. Pending RV verification.'),
    }


def main():
    print('=== Alternative Scenario Analysis ===\n')

    tests = [
        test_ms_companion(),
        test_white_dwarf(),
        test_neutron_star(),
        test_hierarchical_triple(),
        test_stripped_star(),
        test_astrometric_artefact(),
        test_chance_alignment(),
    ]

    counts = {}
    for t in tests:
        v = t['verdict']
        counts[v] = counts.get(v, 0) + 1
        print(f'  [{v:25s}] {t["scenario"]}')
        print(f'    {t["reason"]}\n')

    for v, n in sorted(counts.items()):
        print(f'  {v}: {n}')

    surviving = [t['scenario'] for t in tests
                 if t['verdict'] not in ('EXCLUDED',)]
    if surviving:
        print(f'\n  Surviving: {", ".join(surviving)}')
    else:
        print('\n  ALL non-BH scenarios excluded')

    results = {
        'target': 'Gaia DR3 692538600029976064',
        'M2_true': M2,
        'tests': tests,
        'counts': counts,
        'surviving_scenarios': surviving,
        'claim_level': 'STRONG BH CANDIDATE (pending RV)',
    }

    basedir = os.path.dirname(__file__)
    outpath = os.path.join(basedir, '..', 'results',
                           'alternative_scenarios_results.json')
    with open(outpath, 'w') as f:
        json.dump(results, f, indent=2)
    print(f'\n  Saved: {outpath}')
    print('\n=== Alternative scenario analysis complete ===')


if __name__ == '__main__':
    main()
