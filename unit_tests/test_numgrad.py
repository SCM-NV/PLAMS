from types import SimpleNamespace

import pytest

from scm.plams import Atom, Molecule, NumGradJob
from scm.plams.core.enums import JobStatus


class _PolynomialEnergyJob:
    def __init__(self, name, molecule, settings):
        self.name = name
        self.molecule = molecule
        self.settings = settings
        x, y, z = molecule[1].coords
        self.results = SimpleNamespace(energy=x**5 + 2.0 * y**3 + 3.0 * z)


@pytest.mark.parametrize("npoints", [2, 4, 6, 8])
def test_numgrad_linear_energy(npoints):
    mol = Molecule()
    mol.add_atom(Atom(symbol="H", coords=(1.0, 2.0, 3.0)))

    class _LinearEnergyJob:
        def __init__(self, name, molecule, settings):
            x, y, z = molecule[1].coords
            self.results = SimpleNamespace(energy=x + 2.0 * y + 3.0 * z)

    job = NumGradJob(molecule=mol, npoints=npoints, step=0.1, jobtype=_LinearEnergyJob)
    job.prerun()
    job.status = JobStatus.SUCCESSFUL

    grad = job.results.get_gradient(lambda r: r.energy)
    assert grad == pytest.approx([1.0, 2.0, 3.0])


@pytest.mark.parametrize("npoints", [6, 8])
def test_numgrad_high_order_polynomial_exact(npoints):
    mol = Molecule()
    mol.add_atom(Atom(symbol="H", coords=(1.0, 2.0, 3.0)))

    job = NumGradJob(molecule=mol, npoints=npoints, step=0.1, jobtype=_PolynomialEnergyJob)
    job.prerun()
    job.status = JobStatus.SUCCESSFUL

    grad = job.results.get_gradient(lambda r: r.energy)
    assert grad == pytest.approx([5.0, 24.0, 3.0])
