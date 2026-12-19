# Henke atomic scattering factors

Files `<element>.nff` from the Center for X-Ray Optics, Lawrence Berkeley National
Laboratory, https://henke.lbl.gov/optical_constants/sf/<element>.nff, fetched
2026-09-24 for He, Ne, Ar, Kr, Xe, H, C, N, O, F and S, 2026-09-28 for the metals
Al, Ag, Au and Cu, and 2026-12-19 for Be, Si, Cl, Ti, Ni, Zr, Mo, In, Sn and Pt (OEP 10,
Q10: the maintainer decided on 2026-12-19 that these ten are redistributed on the same
basis as the fifteen above; TC-1210).

Each file tabulates the photon energy E (eV) and the atomic scattering factors f1 and f2
(electrons per atom) from 10 eV to 30 keV; f1 = -9999 marks energies where no f1 is
given. The tables are those of B. L. Henke, E. M. Gullikson and J. C. Davis, "X-ray
interactions: photoabsorption, scattering, transmission, and reflection at
E = 50-30000 eV, Z = 1-92", At. Data Nucl. Data Tables 54, 181 (1993), as updated by
CXRO. They treat atoms as independent (no chemical or molecular effects) and are not
reliable near absorption edges or below about 30 eV; they are kept for the extreme
ultraviolet (a later phase), where n = 1 - delta - i beta = 1 - r_0 lambda^2 N (f1 + i f2) /
(2 pi) (Henke et al. 1993, Eq. 3, p. 184; source henke_1993).

The files of 2026-12-19 were checked before they were copied, unchanged, into this
directory: each is plain text with CRLF line endings and three numeric columns, the
last row at 30 000 eV. Nine have the held files' header line, `E(eV) f1 f2`, and
eight their first row at 10 eV (`zr.nff` begins at 1 eV). Four give f1 from a lower
energy than the held files' 29.3 eV: Be from 19.3 eV, Ti from 19.27 eV, Zr from
19.10 eV and Mo from 19.2 eV. `pt.nff` is not the plain table: its first line is the
comment `# Pt from R. Soufli et al, J. Appl. Phys. 125, 085106 (2019).` (with an LF
ending, the rest CRLF), it starts at 0.1 eV with f1 given from there, its energies are
irregular up to about 37 eV, where the regular grid of the other files begins, and it
repeats the energy 6.199 eV with two different rows (f1 -0.32828 and -0.20202): a
composite of a measurement and the tables, whose low-energy part optmat does not use
(TC-1210).

## Terms

The CXRO pages carry a copyright notice (Center for X-Ray Optics, Lawrence Berkeley
National Laboratory) but state no licence or terms for reusing the tables (checked
2026-10-16; the check was not repeated on 2026-12-19, when the only download made was
the ten files). The `.nff` files are redistributed unchanged, with the citation above, so
that the values optmat derives from them can be traced (`REUSE.toml`:
`LicenseRef-optmat-third-party`).
