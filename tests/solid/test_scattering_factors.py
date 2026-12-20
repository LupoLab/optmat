# SPDX-FileCopyrightText: 2026 John C. Travers and contributors
#
# SPDX-License-Identifier: MIT

"""The scattering-factor models henke/<material> and their layers (OEP 10, phase 4)."""

import math
import tomllib
import warnings

import numpy as np
import pytest

from optmat import _catalogue
from optmat.constants import CLASSICAL_ELECTRON_RADIUS, E_CHARGE, HBAR, N_A, C
from optmat.datasets import DATA_DIRECTORY
from optmat.exceptions import ArgumentError, DataError, ModelRangeWarning
from optmat.solid.films import (
    QUALIFYING_SPAN,
    Layer,
    Stack,
    scattering_factor_qualification,
)
from optmat.solid.models import scattering
from optmat.solid.models.registry import model
from optmat.solid.models.scattering import (
    SCATTERING_FACTORS_FILE,
    ScatteringFactorModel,
    scattering_factor_models,
)

HENKE = DATA_DIRECTORY / "external" / "henke"
HC = 2 * math.pi * HBAR * C / E_CHARGE  # eV m
CONFIG = tomllib.loads(SCATTERING_FACTORS_FILE.read_text(encoding="utf-8"))["models"]


def _file(element: str) -> np.ndarray:
    table = np.loadtxt(HENKE / f"{element.lower()}.nff", skiprows=1)
    return table[table[:, 1] > -9000]


def _henke(name: str) -> ScatteringFactorModel:
    found = model(f"henke/{name}")
    assert isinstance(found, ScatteringFactorModel)
    return found


def _quiet(m, wavelength):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", ModelRangeWarning)
        return m.refractive_index(wavelength)


def test_every_configured_material_is_a_model_with_a_reason():
    models = scattering_factor_models()
    assert set(models) == {f"henke/{name}" for name in CONFIG}
    for name, m in models.items():
        assert m.kind == "scattering_factors"
        assert m.status in {"untested", "comparison"}, name
        assert m.status_reason, name
        assert (m.status == "comparison") == bool(m.qualified), name
        assert model(name) is m


def test_the_filter_metals_without_a_density_refuse_to_be_evaluated():
    # OEP 10, Q9: no citable bulk density of these is held, so none is assumed.
    for name in ("Zr", "Sn", "In", "Ti", "Si3N4"):
        m = _henke(name)
        assert math.isnan(m.mass_density)
        with pytest.raises(ArgumentError, match="no curated density"):
            m.refractive_index(13.5e-9, warn=False)


def test_tin_and_indium_are_qualified_nowhere():
    # Their pass bands lie below about 30 eV, where the factors cannot be used.
    for name in ("Sn", "In"):
        m = _henke(name).with_parameters(mass_density=7000.0)
        assert m.qualified == ()
        assert m.outside(np.array([40e-9, 13.5e-9, 1e-9])).all()
        with pytest.warns(ModelRangeWarning, match="has none"):
            m.refractive_index(1e-9)


@pytest.mark.parametrize(("name", "element"), [("Be", "Be"), ("C", "C"), ("Al", "Al")])
def test_the_index_at_a_file_energy_follows_henke_eq_3(name, element):
    # At an energy the file tabulates no interpolation enters: n + ik = 1 - r_e
    # lambda^2 N (f1 - i f2) / (2 pi), N from the printed density and atom mass.
    m = _henke(name)
    density = _catalogue.dataset(f"henke_1993/mass_density_{element}")
    mass = _catalogue.dataset(f"henke_1993/atom_mass_{element}")
    atoms = density.scaled_values()[0] * 1e3 / (mass.scaled_values()[0] * 1e-3)
    table = _file(element)
    rows = table[(table[:, 0] > 100) & (table[:, 0] < 20000)][::25]
    wavelength = HC / rows[:, 0]
    expected = 1 - CLASSICAL_ELECTRON_RADIUS * wavelength**2 * atoms / (2 * math.pi) * (
        rows[:, 1] - 1j * rows[:, 2]
    )
    # Exact up to the round-off of the conversions (a few ulp of 1 - n ~ 1e-4 to 1e-9).
    np.testing.assert_allclose(
        _quiet(m, wavelength) - 1, expected - 1, rtol=1e-12, atol=0
    )


def test_silicon_takes_the_density_of_franta_2013():
    # franta_2013 prints the atom density 4.994e28 m^-3 (from 2329 kg/m^3); with
    # henke_1993's atom mass that is 2329.2 kg/m^3, the handbook's value to 0.01 %.
    m = _henke("Si")
    assert m.density_source == "franta_2013/atom_density_Si"
    assert m.mass_density == pytest.approx(2329.0, rel=1e-4, abs=0.0)


def test_a_compound_is_the_sum_of_its_atoms():
    # Si3N4: three silicon and four nitrogen atoms per formula unit. At the energies
    # both files tabulate the summed factors are exact sums.
    m = _henke("Si3N4")
    si, n = _file("Si"), _file("N")
    common = np.intersect1d(si[:, 0], n[:, 0])
    common = common[(common >= m.energy[0]) & (common <= m.energy[-1])]
    at = np.searchsorted(m.energy, common)
    f1 = 3 * si[np.searchsorted(si[:, 0], common), 1]
    f1 += 4 * n[np.searchsorted(n[:, 0], common), 1]
    np.testing.assert_allclose(m.f1[at], f1, rtol=1e-12, atol=1e-12)
    mass_si = _catalogue.dataset("henke_1993/atom_mass_Si").scaled_values()[0]
    mass_n = _catalogue.dataset("henke_1993/atom_mass_N").scaled_values()[0]
    assert m.formula_mass == pytest.approx(
        (3 * mass_si + 4 * mass_n) * 1e-3, rel=1e-15, abs=0.0
    )


def test_the_atom_masses_are_those_of_the_printed_atomic_weights():
    # X of 'mu_a(barns/atom) = mu x X' is the atom's mass in 1e-24 g; times N_A it is
    # the atomic weight. Measured against the pages that print one: within 0.0045
    # g/mol (tin, 118.7145 against 118.710; hydrogen's 1.67 gives 1.0057 against
    # 1.008). X is printed to three to five figures and the paper's N_A is not
    # stated; asserted 0.005 g/mol, which fails any other element's page.
    printed = {"H": 1.008, "C": 12.011, "O": 15.999, "Al": 26.982, "Ni": 58.693}
    printed |= {"Sn": 118.710, "Be": 9.012}
    for element, weight in printed.items():
        mass = _catalogue.dataset(f"henke_1993/atom_mass_{element}").scaled_values()[0]
        assert mass * N_A == pytest.approx(weight, abs=0.005, rel=0.0), element


def test_the_derivative_is_that_of_the_index():
    # Away from a grid energy, a central difference of the permittivity, whose
    # truncation (f1 linear, f2 a power law between knots) is ~1e-9 relative at
    # a step of 1e-6 of omega; asserted 1e-6.
    m = _henke("Be")
    wavelength = np.array([1.123e-9, 3.33e-9, 7.77e-9])
    omega = 2 * math.pi * C / wavelength
    h = omega * 1e-6
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", ModelRangeWarning)
        slope = m.dpermittivity_domega(wavelength)
        up = m.permittivity(2 * math.pi * C / (omega + h))
        down = m.permittivity(2 * math.pi * C / (omega - h))
    np.testing.assert_allclose(slope, (up - down) / (2 * h), rtol=1e-6, atol=0)


def test_outside_the_tabulated_energies_there_is_no_value():
    m = _henke("C")
    low, high = m.wavelength_range
    values = m.permittivity(np.array([low / 2, 2 * high]), warn=False)
    assert np.isnan(values).all()


def test_the_aluminium_qualification_is_the_rule_of_q11():
    # The intervals in the configuration are what the rule gives today against the
    # spread of table/Al (films.toml); a change of either data set moves them.
    m = _henke("Al")
    found = scattering_factor_qualification(m, model(m.comparison))
    assert [list(pair) for pair in found] == CONFIG["Al"]["qualified_ev"]
    for low, high in found:
        assert high / low >= QUALIFYING_SPAN
    # The independent-atom index fails about the L edge (OEP 10, section 4.7).
    assert m.outside(np.array([HC / 60, HC / 100, HC / 300])).tolist() == [
        True,
        True,
        False,
    ]
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        m.refractive_index(HC / 300)
    with pytest.warns(ModelRangeWarning, match=r"\(table/Al\) qualifies it"):
        m.refractive_index(HC / 60)


def test_silicon_is_compared_with_nothing_above_its_measured_range():
    # fit/Si reaches 31 nm (40 eV), into the file's lowest energies, but no index
    # uncertainty of it is curated, so by the rule of Q11 nothing agrees.
    si = _henke("Si")
    assert model("fit/Si").wavelength_range[0] < si.wavelength_range[1]
    assert scattering_factor_qualification(si, model("fit/Si")) == ()
    assert si.qualified == ()


def test_with_parameters_sets_a_density_and_forgets_its_source():
    m = _henke("Be").with_parameters(mass_density=1700.0)
    assert m.status == "user"
    assert m.density_source == ""
    assert m.identity.sources == ("henke_1993",)
    assert _henke("Si").identity.sources == ("henke_1993", "franta_2013")
    reference = _quiet(_henke("Be"), 5e-9)
    # The index decrement is linear in the density.
    assert (_quiet(m, 5e-9) - 1) == pytest.approx(
        (reference - 1) * 1700 / 1850, rel=1e-12, abs=0.0
    )
    for bad in (0.0, -1.0, math.inf):
        with pytest.raises(ArgumentError, match="finite and > 0"):
            _henke("Be").with_parameters(mass_density=bad)


class TestLayers:
    def test_a_scattering_factor_layer_needs_its_density(self):
        with pytest.raises(ArgumentError, match="needs its mass_density"):
            Layer("henke/Zr", 200e-9)
        with pytest.raises(ArgumentError, match="no curated bulk density"):
            Layer("henke/Zr", 200e-9, mass_density="bulk")
        with pytest.raises(ArgumentError, match="does not take a density"):
            Layer("table/Al", 200e-9, mass_density=2700.0)

    def test_the_density_enters_the_model_and_the_stack(self):
        bulk = Layer("henke/Be", 1e-6, mass_density="bulk")
        assert bulk.model is _henke("Be")
        assert bulk.mass_density == 1850.0
        same = Layer("henke/Be", 1e-6, mass_density=1850.0)
        assert same.model is _henke("Be")
        film = Layer("henke/Zr", 200e-9, mass_density=6500.0)
        assert isinstance(film.model, ScatteringFactorModel)
        assert film.model.mass_density == 6500.0
        assert film.label == "henke/Zr 200 nm at 6500 kg/m^3"
        other = Layer("henke/Zr", 200e-9, mass_density=6000.0)
        assert Stack([film]).identity.digest != Stack([other]).identity.digest

    def test_an_untested_layer_is_outside_everywhere(self):
        film = Layer("henke/Zr", 200e-9, mass_density=6500.0)
        with pytest.warns(ModelRangeWarning, match="henke/Zr"):
            result = Stack([film]).amplitudes(np.array([13.5e-9, 1e-9]))
        assert result.outside[0].all()
        assert np.all((result.transmittance > 0) & (result.transmittance < 1))

    def test_the_transmittance_of_a_thick_film_is_beer_lambert(self):
        # 1 um of beryllium at 1 nm: k ~ 1e-6, so reflection (~1e-9) and
        # interference are negligible and T = exp(-4 pi k d / lambda) to 1e-6.
        film = Layer("henke/Be", 1e-6, mass_density="bulk")
        wavelength = 1e-9
        k = float(np.imag(_quiet(_henke("Be"), wavelength)))
        expected = math.exp(-4 * math.pi * k * 1e-6 / wavelength)
        result = Stack([film]).amplitudes(wavelength, warn=False)
        assert float(result.transmittance) == pytest.approx(expected, rel=1e-6, abs=0.0)


class TestConfiguration:
    def _build(self, entry, material="Zr"):
        return scattering._build(material, entry)

    def test_a_qualified_model_must_be_comparison(self):
        entry = {"composition": {"Zr": 1}, "status": "untested", "status_reason": "x"}
        with pytest.raises(DataError, match="comparison, else untested"):
            self._build({**entry, "qualified_ev": [[100.0, 200.0]]})

    def test_a_density_must_be_one_value_of_the_material(self):
        entry = {"composition": {"Zr": 1}, "status": "untested", "status_reason": "x"}
        with pytest.raises(DataError, match="no dataset"):
            self._build({**entry, "bulk_density": "henke_1993/mass_density_Zr"})
        with pytest.raises(DataError, match="is not one mass_density of Zr"):
            self._build({**entry, "bulk_density": "henke_1993/mass_density_Be"})

    def test_every_element_needs_its_atom_mass(self):
        # CXRO's chlorine file is held, but no atom mass of chlorine is curated.
        entry = {"composition": {"Cl": 1}, "status": "untested", "status_reason": "x"}
        with pytest.raises(DataError, match="no dataset 'henke_1993/atom_mass_Cl'"):
            self._build(entry, material="Cl")

    def test_an_atom_density_counts_atoms_of_one_element(self):
        entry = {
            "composition": {"Si": 3, "N": 4},
            "status": "untested",
            "status_reason": "x",
            "bulk_density": "franta_2013/atom_density_Si",
        }
        with pytest.raises(DataError, match="one-element material"):
            self._build(entry, material="Si")

    def test_a_file_must_increase(self, tmp_path, monkeypatch):
        (tmp_path / "zr.nff").write_text("E f1 f2\n30 1 1\n20 1 1\n", encoding="utf-8")
        monkeypatch.setattr(scattering, "HENKE_DIRECTORY", tmp_path)
        scattering._factors.cache_clear()
        try:
            with pytest.raises(DataError, match="must increase"):
                scattering._factors("Zr")
        finally:
            scattering._factors.cache_clear()


def test_the_model_is_a_scattering_factor_model():
    assert isinstance(_henke("Zr"), ScatteringFactorModel)
    assert _henke("C").formula_mass > 0
