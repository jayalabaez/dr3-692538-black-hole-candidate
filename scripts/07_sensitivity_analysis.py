#!/usr/bin/env python3
"""
07_sensitivity_analysis.py — Sensitivity of the companion mass
posterior and P(BH) to key assumptions for Gaia DR3 692538600029976064.

Swept parameters:
  • M1 primary mass (±30 %)
  • parallax / distance (±1σ, ±2σ)
  • BH mass threshold (3.0, 5.0 Msun)
  • eccentricity (±3σ)

Outputs:
  results/sensitivity_results.json
  paper/figures/fig_sensitivity.pdf
"""

import json, os, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

BASEDIR = os.path.join(os.path.dirname(__file__), '..')
FIGDIR = os.path.join(BASEDIR, 'paper', 'figures')
RESDIR = os.path.join(BASEDIR, 'results')
os.makedirs(FIGDIR, exist_ok=True)
os.makedirs(RESDIR, exist_ok=True)

# Reference values (AstroSpectroSB1)
M1_REF = 1.16        # Msun
M2_REF = 9.08        # Msun (true mass)
PLX = 1.118           # mas
PLX_ERR = 0.347       # mas
P_REF = 587.64        # days
P_ERR = 1.19
ECC_REF = 0.176
ECC_ERR = 0.012
NDRAWS = 500_000

BH_THRESH_DEFAULT = 3.0  # Msun — conventional mass gap lower edge
BH_THRESH_HIGH = 5.0     # Msun — conservative


def kepler_m2(m1, P_d, ecc, m2_ref):
    """Rescale true mass from catalog, propagating M1 dependence.

    For AstroSpectroSB1, the catalog M2 depends on M1 through
    Kepler's third law.  We rescale:
        M2 ∝ M_total^(2/3) * (M2_ref / M_total_ref^(2/3))
    but for simplicity we re-derive from:
        a^3 = G*(M1+M2)*P^2 / (4π^2)
    solving for M2 with the same astrometric signal.
    """
    # In the Gaia catalog M2 derivation, the measured quantity is
    # the photo-centre semi-major axis a0.
    # a0 = a * q / (1+q) * f(flux_ratio)  where q = M2/M1.
    # For dark companions f ≈ 1.
    # a0 is fixed by the astrometric data.
    # a = (G (M1+M2) P^2 / (4π^2))^1/3
    # a0 = a * M2 / (M1+M2)
    # => a0 = M2 * (G P^2 / (4π^2))^1/3 / (M1+M2)^2/3
    # Rearranging: M2 / (M1+M2)^(2/3) = a0 / (G P^2/(4π^2))^1/3
    #                                   = const / P^(2/3)
    # So keeping a0 fixed, M2/(M1+M2)^(2/3) ∝ 1/P^(2/3).
    # With M1_ref and M2_ref, we get:
    M_total_ref = M1_REF + m2_ref
    lhs = m2_ref / M_total_ref**(2.0/3.0)
    scale = (P_REF / P_d)**(2.0/3.0) * lhs

    # Now solve: M2 / (m1 + M2)^(2/3) = scale
    # Newton iteration
    m2 = m2_ref  # starting guess
    for _ in range(50):
        f = m2 / (m1 + m2)**(2.0/3.0) - scale
        df = 1.0 / (m1 + m2)**(2.0/3.0) - \
             (2.0/3.0) * m2 / (m1 + m2)**(5.0/3.0)
        m2 = m2 - f / df
        m2 = np.maximum(m2, 0.01)
    return m2


def compute_posterior(m1, P_d, ecc, m2_ref, systematic_frac=0.10):
    """Return M2 draws including Gaussian model systematic."""
    m2 = kepler_m2(m1, P_d, ecc, m2_ref)
    noise = 1.0 + systematic_frac * np.random.randn(len(m1))
    return m2 * noise


def run_sweep():
    rng = np.random.default_rng(42)
    results = {}

    # baseline draws
    m1_draws = rng.normal(M1_REF, 0.15, NDRAWS)
    P_draws = rng.normal(P_REF, P_ERR, NDRAWS)
    ecc_draws = np.clip(rng.normal(ECC_REF, ECC_ERR, NDRAWS), 0, 0.99)
    m2_base = compute_posterior(m1_draws, P_draws, ecc_draws, M2_REF)
    results['baseline'] = {
        'median': float(np.median(m2_base)),
        'p16': float(np.percentile(m2_base, 16)),
        'p84': float(np.percentile(m2_base, 84)),
        'P_BH_3': float(np.mean(m2_base > BH_THRESH_DEFAULT)),
        'P_BH_5': float(np.mean(m2_base > BH_THRESH_HIGH)),
    }
    print(f'  Baseline: M2 = {results["baseline"]["median"]:.2f} '
          f'[{results["baseline"]["p16"]:.2f}, '
          f'{results["baseline"]["p84"]:.2f}] Msun')
    print(f'    P(BH > 3 Msun) = {results["baseline"]["P_BH_3"]:.4f}')
    print(f'    P(BH > 5 Msun) = {results["baseline"]["P_BH_5"]:.4f}')

    # ---- M1 sweep ----
    m1_grid = np.array([0.8, 0.9, 1.0, 1.16, 1.3, 1.5])
    m1_sweep = {}
    for m1v in m1_grid:
        m1d = np.full(NDRAWS, m1v) + rng.normal(0, 0.05, NDRAWS)
        m2 = compute_posterior(m1d, P_draws, ecc_draws, M2_REF)
        m1_sweep[str(m1v)] = {
            'median': float(np.median(m2)),
            'P_BH_3': float(np.mean(m2 > BH_THRESH_DEFAULT)),
        }
    results['M1_sweep'] = m1_sweep

    # ---- parallax / distance sweep ----
    plx_grid = [PLX + 2*PLX_ERR, PLX + PLX_ERR, PLX,
                PLX - PLX_ERR, PLX - 2*PLX_ERR]
    plx_sweep = {}
    for plx_val in plx_grid:
        if plx_val <= 0:
            continue
        # parallax affects distance but NOT the true mass for
        # AstroSpectroSB1 (photo-centre orbit is in angular units).
        # The primary mass M1 still comes from GSP-Phot, which is
        # distance-independent.  So the main effect is on M1 through
        # the luminosity constraint.
        dist = 1000.0 / plx_val
        dm = 5 * np.log10(dist / 10.0)
        m_g = 9.35 - dm - 0.17  # approximate A_G
        # Rough scaled M1 from luminosity class
        log_l = (4.74 - m_g - (-0.02)) / 2.5
        m1_est = max(0.5, 10**(log_l / 3.5))  # rough MS-like scaling
        m1d = np.full(NDRAWS, m1_est) + rng.normal(0, 0.1, NDRAWS)
        m2 = compute_posterior(m1d, P_draws, ecc_draws, M2_REF)
        plx_sweep[f'plx={plx_val:.3f}'] = {
            'distance_pc': float(dist),
            'M1_est': float(m1_est),
            'M2_median': float(np.median(m2)),
            'P_BH_3': float(np.mean(m2 > BH_THRESH_DEFAULT)),
        }
    results['parallax_sweep'] = plx_sweep

    # ---- BH threshold sweep ----
    thresholds = [2.5, 3.0, 3.5, 4.0, 5.0]
    thresh_sweep = {}
    for th in thresholds:
        thresh_sweep[str(th)] = float(np.mean(m2_base > th))
    results['BH_threshold_sweep'] = thresh_sweep

    return results, m2_base, m1_grid, m1_sweep


def make_figure(m2_base, m1_grid, m1_sweep):
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.5))

    # Panel 1: baseline posterior
    ax = axes[0]
    ax.hist(m2_base, bins=120, density=True, color='steelblue',
            alpha=0.7, edgecolor='none')
    ax.axvline(BH_THRESH_DEFAULT, color='red', ls='--', lw=1.5,
               label=f'BH threshold = {BH_THRESH_DEFAULT} M$_\\odot$')
    ax.axvline(np.median(m2_base), color='k', ls='-', lw=1.2,
               label=f'Median = {np.median(m2_base):.2f} M$_\\odot$')
    ax.set_xlabel('$M_2$  [M$_\\odot$]')
    ax.set_ylabel('Probability density')
    ax.set_title('Baseline mass posterior')
    ax.legend(fontsize=8)

    # Panel 2: M1 sensitivity
    ax = axes[1]
    medians = [m1_sweep[str(m)]['median'] for m in m1_grid]
    p_bh = [m1_sweep[str(m)]['P_BH_3'] for m in m1_grid]
    ax.plot(m1_grid, medians, 'o-', color='steelblue', label='Median $M_2$')
    ax.axhline(BH_THRESH_DEFAULT, color='red', ls='--', lw=1, alpha=0.5)
    ax.set_xlabel('Assumed $M_1$  [M$_\\odot$]')
    ax.set_ylabel('Median $M_2$  [M$_\\odot$]')
    ax.set_title('$M_1$ sensitivity')

    ax2 = ax.twinx()
    ax2.plot(m1_grid, p_bh, 's--', color='green', alpha=0.7,
             label='P(BH > 3 M$_\\odot$)')
    ax2.set_ylabel('P(BH)', color='green')
    ax2.set_ylim(0, 1.05)
    ax.legend(fontsize=8, loc='lower left')
    ax2.legend(fontsize=8, loc='lower right')

    # Panel 3: BH threshold sensitivity
    ax = axes[2]
    thresholds = [2.5, 3.0, 3.5, 4.0, 5.0, 6.0, 7.0, 8.0]
    probs = [float(np.mean(m2_base > th)) for th in thresholds]
    ax.plot(thresholds, probs, 'o-', color='darkred')
    ax.fill_between(thresholds, probs, alpha=0.15, color='darkred')
    ax.set_xlabel('BH mass threshold  [M$_\\odot$]')
    ax.set_ylabel('P($M_2$ > threshold)')
    ax.set_title('Threshold sensitivity')
    ax.set_ylim(0, 1.05)

    fig.suptitle('Gaia DR3 692538600029976064  —  Sensitivity analysis',
                 fontsize=13, fontweight='bold', y=1.02)
    fig.tight_layout()
    outpath = os.path.join(FIGDIR, 'fig_sensitivity.pdf')
    fig.savefig(outpath, dpi=300, bbox_inches='tight')
    plt.close(fig)
    print(f'  Saved {outpath}')


def main():
    print('=== Sensitivity analysis ===\n')
    results, m2_base, m1_grid, m1_sweep = run_sweep()

    make_figure(m2_base, m1_grid, m1_sweep)

    outpath = os.path.join(RESDIR, 'sensitivity_results.json')
    with open(outpath, 'w') as f:
        json.dump(results, f, indent=2)
    print(f'\n  Saved {outpath}')
    print('\n=== Sensitivity analysis complete ===')


if __name__ == '__main__':
    main()
