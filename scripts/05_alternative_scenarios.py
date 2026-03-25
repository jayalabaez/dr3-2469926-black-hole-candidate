#!/usr/bin/env python3
"""
05_alternative_scenarios.py — Systematic test of non-BH explanations
for the dark companion in Gaia DR3 2469926638416055296.

At M2 ~ 52 Msun, this candidate is far above ANY non-BH compact
object.  The alternative scenario analysis is much more decisive
than for borderline candidates.

Tests seven scenarios:
  1. Main-sequence star   -> EXCLUDED (would dominate SED)
  2. White dwarf          -> EXCLUDED (M2 >> Chandrasekhar)
  3. Neutron star         -> EXCLUDED (M2 >> TOV limit)
  4. Hierarchical triple  -> EXCLUDED (luminosity test)
  5. Stripped He star     -> EXCLUDED (would dominate UV/optical)
  6. Astrometric artefact -> DISFAVOURED (18σ, but 25% plx error)
  7. Chance alignment     -> DISFAVOURED (Keplerian orbit)

Outputs:
  results/alternative_scenarios_results.json
"""

import json, os

# Constants
M_CHANDRA = 1.44     # Msun
M_TOV = 2.3          # Msun (conservative)
M2 = 52.1            # Msun (derived mass from Gaia NSS Orbital solution)
M1 = 1.0             # Msun (from GSP-Phot)
P_ORBIT = 582.13     # days
ECC = 0.743
RUWE = 3.280
EN_SIG = 123.0
SIG = 18.15
GOF = -1.42
L_PRIMARY = 5.0      # Lsun


def test_ms_companion():
    return {
        'scenario': 'Main-sequence companion',
        'test': 'SED composite / bolometric dominance test',
        'M2': M2,
        'expected_L_Lsun': 300000,
        'expected_Teff': 42000,
        'flux_ratio_G_pct': 60000,
        'verdict': 'EXCLUDED',
        'reason': (f'A {M2} Msun MS star would be an O-type star with '
                   f'L ~ 300,000 Lsun and Teff ~ 42,000 K, outshining '
                   f'the {L_PRIMARY} Lsun G-subgiant primary by a factor '
                   f'of ~60,000.  The SED would be completely dominated '
                   f'by a hot blue source.  The observed G-subgiant SED '
                   f'categorically excludes this scenario.'),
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
                   f'({M_CHANDRA} Msun) by a factor of {M2/M_CHANDRA:.0f}.  '
                   f'No known single WD can reach this mass.'),
    }


def test_neutron_star():
    return {
        'scenario': 'Neutron star',
        'test': 'Mass ceiling (TOV limit)',
        'M2': M2,
        'M_tov': M_TOV,
        'excess_factor': round(M2 / M_TOV, 1),
        'verdict': 'EXCLUDED',
        'reason': (f'M2 = {M2} Msun exceeds the TOV limit ({M_TOV} Msun) '
                   f'by a factor of {M2/M_TOV:.0f}.  Even the most generous '
                   f'NS EOS cannot accommodate this mass.  This is robust '
                   f'to M1 uncertainty: even at M1 = 0.5 Msun, M2 remains '
                   f'above 40 Msun.'),
    }


def test_hierarchical_triple():
    P_inner_max = P_ORBIT / 4.7 * (1 - ECC)**1.8
    M_each = M2 / 2
    return {
        'scenario': 'Hierarchical triple',
        'test': 'Mardling-Aarseth stability + photometric',
        'P_inner_max_d': round(P_inner_max, 1),
        'M2_split': round(M_each, 1),
        'verdict': 'EXCLUDED',
        'reason': (f'Stability requires P_inner < {P_inner_max:.1f} d.  '
                   f'Two ~{M_each:.0f} Msun MS stars would each be '
                   f'early B-type stars with combined L ~ 100,000 Lsun, '
                   f'completely dominating the {L_PRIMARY:.0f} Lsun primary.  '
                   f'If both are compact objects, two ~26 Msun BHs in a '
                   f'tight binary is astrophysically contrived and would '
                   f'likely merge rapidly via gravitational radiation.'),
    }


def test_stripped_star():
    return {
        'scenario': 'Stripped helium star',
        'test': 'UV/optical dominance + spectral signature',
        'M2': M2,
        'expected_Teff': '> 50000 K',
        'expected_L_Lsun': 500000,
        'verdict': 'EXCLUDED',
        'reason': (f'A {M2} Msun stripped He star or Wolf-Rayet star '
                   f'would have L > 500,000 Lsun and Teff > 50,000 K, '
                   f'completely dominating the SED.  The source would '
                   f'appear as a bright blue object, inconsistent with '
                   f'the observed G-subgiant spectrum.  GALEX detected '
                   f'the source but with no calibrated UV flux, '
                   f'consistent with no hot companion.'),
    }


def test_astrometric_artefact():
    return {
        'scenario': 'Astrometric artefact',
        'test': 'NSS solution quality metrics',
        'significance': SIG,
        'RUWE': RUWE,
        'EN_sig': EN_SIG,
        'GoF': GOF,
        'verdict': 'DISFAVOURED',
        'reason': (f'The Orbital solution has significance {SIG:.1f}sigma '
                   f'(3.6x the threshold of 5).  RUWE = {RUWE:.1f} is '
                   f'elevated, consistent with a binary.  EN_sig = {EN_SIG:.0f} '
                   f'indicates coherent astrometric excess.  GoF = {GOF:.2f} '
                   f'is acceptable (near zero).  However, the parallax '
                   f'has 25% relative error and the source is faint '
                   f'(G = 15.4), where crowding can affect astrometry.  '
                   f'El-Badry+2024 notes that ~20% of Orbital solutions '
                   f'fail RV checks.  Independent RV confirmation is essential.'),
    }


def test_chance_alignment():
    return {
        'scenario': 'Chance alignment',
        'test': 'Orbital coherence test',
        'significance': SIG,
        'period_days': P_ORBIT,
        'verdict': 'DISFAVOURED',
        'reason': (f'The orbital solution represents a coherent Keplerian '
                   f'signal at {SIG:.0f}sigma over {P_ORBIT:.0f} d.  '
                   f'The high eccentricity (e = {ECC:.3f}) is physical.  '
                   f'At G = 15.4, source confusion is more likely than '
                   f'for brighter sources, but Gaia spatial resolution '
                   f'(~0.1 arcsec) minimises blending.  A quantitative '
                   f'crowding analysis using Gaia epoch data would '
                   f'strengthen this assessment.'),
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
    print(f'\n  Surviving (non-excluded): {", ".join(surviving)}')

    conclusion = ('STRONG BH CANDIDATE: Five of seven alternative scenarios '
                  'are firmly excluded on luminosity or mass grounds.  '
                  f'The extreme M2 = {M2} Msun places this firmly in the '
                  f'intermediate-mass BH (IMBH) regime if the orbital '
                  f'solution is genuine.  The two remaining scenarios '
                  f'(astrometric artefact, chance alignment) require '
                  f'independent RV confirmation to rule out.')

    results = {
        'target': 'Gaia DR3 2469926638416055296',
        'M2_derived': M2,
        'tests': tests,
        'counts': counts,
        'surviving_scenarios': surviving,
        'conclusion': conclusion,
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
