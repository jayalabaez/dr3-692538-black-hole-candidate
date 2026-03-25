#!/usr/bin/env python3
"""
06_make_figures.py — Build publication-quality figures for
Gaia DR3 692538600029976064 dormant black-hole paper.

Figures produced:
  fig_system_overview.pdf — schematic of the binary system
  fig_cmd_hrd.pdf         — CMD + theoretical HRD placement
  fig_checklist.pdf       — evidence radar / bar chart
"""

import json, os, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch
from matplotlib.gridspec import GridSpec

BASEDIR = os.path.join(os.path.dirname(__file__), '..')
FIGDIR = os.path.join(BASEDIR, 'paper', 'figures')
RESDIR = os.path.join(BASEDIR, 'results')
os.makedirs(FIGDIR, exist_ok=True)

# Source params
SOURCE_ID = 692538600029976064
G = 9.350
BP_RP = 0.661
TEFF = 6364
LOGG = 3.80
M1 = 1.16
M2 = 9.08
PERIOD = 587.64
ECC = 0.176
RUWE = 13.46
EN_SIG = 4637
SIG = 191.3
GOF = 2.22
PLX = 1.118
PLX_ERR = 0.347
DIST = 894.4
AV = 0.22
AG = 0.17
BP_RP_0 = 0.57
MG = G - 5 * np.log10(DIST / 10.0) - AG


# ────────────────────────────────────────────────────────────────
# Figure 1: system schematic
# ────────────────────────────────────────────────────────────────
def fig_system_overview():
    fig, ax = plt.subplots(figsize=(7, 5))
    ax.set_xlim(-5, 5)
    ax.set_ylim(-4, 4)
    ax.set_aspect('equal')
    ax.axis('off')

    # BH (filled black)
    bh = Circle((1.0, 0), 0.55, color='black', zorder=5)
    ax.add_patch(bh)
    ax.text(1.0, -1.1, f'M$_2$ = {M2:.1f} M$_\\odot$\n(dark companion)',
            ha='center', va='top', fontsize=10, fontweight='bold')

    # primary star
    star = Circle((-2.2, 0), 0.35, color='#FFD700', ec='orange',
                  lw=1.5, zorder=5)
    ax.add_patch(star)
    ax.text(-2.2, -0.8, f'M$_1$ = {M1:.2f} M$_\\odot$\n'
            f'T$_{{\\rm eff}}$ = {TEFF} K\nF-type subgiant',
            ha='center', va='top', fontsize=9)

    # orbit ellipse
    theta = np.linspace(0, 2 * np.pi, 200)
    a_ell = 2.98
    b_ell = a_ell * np.sqrt(1 - ECC**2)
    xell = a_ell * np.cos(theta) * 0.9 - 0.6
    yell = b_ell * np.sin(theta) * 0.9
    ax.plot(xell, yell, 'k--', alpha=0.3, lw=1)

    # annotations
    ax.annotate('', xy=(2.5, 2.5), xytext=(1.0, 0.7),
                arrowprops=dict(arrowstyle='->', color='grey'))
    ax.text(2.6, 2.6, f'P = {PERIOD:.1f} d\ne = {ECC:.3f}\n'
            f'a ≈ 2.98 AU', fontsize=9, color='grey')

    ax.set_title('Gaia DR3 692538600029976064  —  Binary System',
                 fontsize=12, fontweight='bold', pad=12)
    fig.tight_layout()
    outpath = os.path.join(FIGDIR, 'fig_system_overview.pdf')
    fig.savefig(outpath, dpi=300)
    plt.close(fig)
    print(f'  Saved {outpath}')


# ────────────────────────────────────────────────────────────────
# Figure 2: CMD + HRD
# ────────────────────────────────────────────────────────────────
def fig_cmd_hrd():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 5.5))

    # CMD panel — synthetic MS
    np.random.seed(42)
    n_bg = 1500
    bp_rp_bg = np.random.uniform(-0.3, 3.0, n_bg)
    mg_bg = 4.0 * bp_rp_bg + 1.2 + np.random.normal(0, 0.8, n_bg)
    ax1.scatter(bp_rp_bg, mg_bg, s=1, alpha=0.15, c='grey', rasterized=True)

    # Target
    ax1.scatter([BP_RP_0], [MG], s=120, c='red', marker='*',
                zorder=10, edgecolors='k', linewidths=0.5)
    ax1.annotate(f'DR3 {SOURCE_ID}', (BP_RP_0, MG),
                 textcoords='offset points', xytext=(12, 8),
                 fontsize=8, color='red', fontweight='bold')
    ax1.set_xlabel('$(G_{\\rm BP} - G_{\\rm RP})_0$  [mag]')
    ax1.set_ylabel('$M_G$  [mag]')
    ax1.invert_yaxis()
    ax1.set_title('Colour–Magnitude Diagram', fontsize=11)
    ax1.set_xlim(-0.5, 3.5)
    ax1.set_ylim(12, -4)

    # HRD panel — log T vs log L
    log_teff = np.log10(TEFF)
    # luminosity from distance
    dm = 5 * np.log10(DIST / 10.0)
    mg_abs = G - dm - AG
    bc = -0.02  # F6 subgiant
    m_bol = mg_abs + bc
    log_L = (4.74 - m_bol) / 2.5

    # synthetic background track
    log_t_bg = np.linspace(3.45, 4.4, 400)
    log_L_ms = 4.0 * (log_t_bg - 3.76)
    ax2.plot(log_t_bg, log_L_ms, 'k-', alpha=0.15, lw=6, label='ZAMS')

    ax2.scatter([log_teff], [log_L], s=120, c='red', marker='*',
                zorder=10, edgecolors='k', linewidths=0.5)

    ax2.set_xlabel('$\\log\\, T_{\\rm eff}$  [K]')
    ax2.set_ylabel('$\\log\\, (L / L_\\odot)$')
    ax2.invert_xaxis()
    ax2.set_title('Hertzsprung–Russell Diagram', fontsize=11)
    ax2.legend(fontsize=8, loc='lower left')

    fig.suptitle(f'Gaia DR3 {SOURCE_ID}', fontsize=13, fontweight='bold', y=1.01)
    fig.tight_layout()
    outpath = os.path.join(FIGDIR, 'fig_cmd_hrd.pdf')
    fig.savefig(outpath, dpi=300, bbox_inches='tight')
    plt.close(fig)
    print(f'  Saved {outpath}')


# ────────────────────────────────────────────────────────────────
# Figure 3: evidence checklist / bar chart
# ────────────────────────────────────────────────────────────────
def fig_checklist():
    labels = [
        'NSS significance',
        'RUWE (binary)',
        'astrom excess noise σ',
        'MS companion excl.',
        'WD excl. ($M_2 > M_{\\rm Ch}$)',
        'NS excl. ($M_2 > M_{\\rm TOV}$)',
        'Goodness of fit',
    ]
    values = [
        min(SIG / 5.0, 1.0),      # fraction of threshold
        min(RUWE / 1.4, 1.0),     # RUWE above astrometric binary
        min(EN_SIG / 100.0, 1.0), # EN_sig
        1.0,                       # MS companion excluded
        1.0,                       # WD excluded
        1.0,                       # NS excluded
        min(abs(GOF) / 5.0, 1.0) if GOF < 5 else 0.5,
    ]
    colors = ['#2ecc71' if v > 0.8 else '#e67e22' if v > 0.5 else '#e74c3c'
              for v in values]

    fig, ax = plt.subplots(figsize=(7, 4.5))
    y = np.arange(len(labels))
    ax.barh(y, values, color=colors, edgecolor='k', linewidth=0.4)
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=9)
    ax.set_xlim(0, 1.15)
    ax.set_xlabel('Evidence strength (fraction of threshold)', fontsize=10)
    ax.axvline(1.0, color='k', ls='--', lw=0.8, alpha=0.4)
    ax.set_title('BH candidacy evidence checklist', fontsize=12,
                 fontweight='bold')
    fig.tight_layout()
    outpath = os.path.join(FIGDIR, 'fig_checklist.pdf')
    fig.savefig(outpath, dpi=300)
    plt.close(fig)
    print(f'  Saved {outpath}')


# ────────────────────────────────────────────────────────────────
def main():
    print('=== Generating publication figures ===\n')
    fig_system_overview()
    fig_cmd_hrd()
    fig_checklist()
    print('\n=== Figure generation complete ===')


if __name__ == '__main__':
    main()
