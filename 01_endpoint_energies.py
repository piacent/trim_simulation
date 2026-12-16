"""Neutron energy at the detector and largest (endpoint) recoil energies of H, He, C and O.

usage: python3 01_endpoint_energies.py

Setup, from Yi et al., Nature 649, 580 (2026) and its Peer Review File: a compact D-D neutron generator
(deuterons up to 150 keV on a thick target), with the detector 40 cm away at 90 degrees from the deuteron beam.
At 90 degrees the neutron energy is 2.45 to 2.50 MeV depending on the deuteron energy; 2.5 MeV is used in
the simulation as the upper value.

Elastic scattering, two-body kinematics: a neutron of energy E_n gives a nucleus of mass M at most
    E_max = 4 m_n M / (m_n + M)^2  E_n
(head-on collision). The values for E_n = 2.5 MeV are the energies at which all TRIM ions are started.
"""
import numpy as np

m_n, m_d, m_he3 = 1.008665, 2.013553, 3.014932      # masses of neutron, deuteron, 3He (u)
Q = 3.2689                                           # Q-value of D(d,n)3He (MeV)
M = {'H': 1.007276, 'He': 4.001506, 'C': 11.996709, 'O': 15.990526}   # nuclear masses (u)


def neutron_energy(theta_deg, Ed):
    """Neutron energy (MeV) at angle theta from the deuteron direction, for a deuteron of energy Ed (MeV)."""
    c = np.cos(np.radians(theta_deg))
    a = np.sqrt(m_d * m_n * Ed) * c
    b = (m_he3 + m_n) * (m_he3 * Q + (m_he3 - m_d) * Ed)
    return ((a + np.sqrt(a * a + b)) / (m_n + m_he3)) ** 2


def kfac(A):
    """largest fraction of the neutron energy given to a nucleus of mass A"""
    return 4 * m_n * A / (m_n + A) ** 2


if __name__ == '__main__':
    print('D-D neutron energy at the detector (MeV)')
    half_gas = np.degrees(np.arctan(13.75 / 400))        # the gas volume seen from the source
    for Ed in (0.0, 0.050, 0.100, 0.150):
        print(f'  deuteron energy {Ed * 1e3:4.0f} keV: E_n(90 deg) = {neutron_energy(90, Ed):.4f}, '
              f'E_n({90 - half_gas:.1f} deg) = {neutron_energy(90 - half_gas, Ed):.4f}')
    print('\nEndpoint recoil energies (keV)')
    print('  species  4 m M / (m + M)^2   E_n = 2.45 MeV   E_n = 2.50 MeV')
    for s, A in M.items():
        print(f'  {s:3s}        {kfac(A):.5f}          {kfac(A) * 2450:7.1f}         {kfac(A) * 2500:7.1f}')
