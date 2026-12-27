import unittest

import numpy as np

import openmdao.api as om
from openmdao.utils.assert_utils import assert_near_equal

from openaerostruct.structures.spatial_beam_setup import SpatialBeamSetup
from openaerostruct.structures.spatial_beam_states import SpatialBeamStates
from openaerostruct.utils.constants import grav_constant
from openaerostruct.utils.testing import get_default_surfaces


class Test(unittest.TestCase):
    """
    Compare the tip deflection of a uniform cantilever under a distributed weight with the analytic solution.
    With consistent nodal loads, the beam elements are exact at the nodes for any number of elements and any sweep.
    """

    def run_cantilever(self, sweep, load_type):
        ny = 3
        length = 10.0
        area = 0.02
        inertia = 1e-4

        sweep = np.deg2rad(sweep)
        span_dist = np.linspace(length, 0.0, ny)
        nodes = np.outer(span_dist, [np.sin(sweep), -np.cos(sweep), 0.0])
        mesh = np.array([nodes, nodes + [1.0, 0.0, 0.0]])

        surface = get_default_surfaces()[0]
        surface["mesh"] = mesh
        surface["fem_origin"] = 0.0
        surface["wing_weight_ratio"] = 1.0
        surface["struct_weight_relief"] = load_type == "structure"
        surface["distributed_fuel_weight"] = load_type == "fuel"
        surface["Wf_reserve"] = 0.0

        mass = surface["mrho"] * area * length

        ivc = om.IndepVarComp()
        ivc.add_output("mesh", val=mesh, units="m")
        ivc.add_output("A", val=area * np.ones(ny - 1), units="m**2")
        ivc.add_output("Iy", val=inertia * np.ones(ny - 1), units="m**4")
        ivc.add_output("Iz", val=inertia * np.ones(ny - 1), units="m**4")
        ivc.add_output("J", val=2 * inertia * np.ones(ny - 1), units="m**4")
        ivc.add_output("loads", val=np.zeros((ny, 6)), units="N")
        if load_type == "fuel":
            ivc.add_output("fuel_vols", val=np.ones(ny - 1), units="m**3")
            # the surface is symmetric, so each side carries half of the fuel
            ivc.add_output("fuel_mass", val=2 * mass, units="kg")

        prob = om.Problem()
        prob.model.add_subsystem("ivc", ivc, promotes=["*"])
        prob.model.add_subsystem("beam_setup", SpatialBeamSetup(surface=surface), promotes=["*"])
        prob.model.add_subsystem("beam_states", SpatialBeamStates(surface=surface), promotes=["*"])
        prob.setup()
        prob.run_model()

        # w * L^4 / (8 * E * I)
        exact = -mass * grav_constant * length**3 / (8 * surface["E"] * inertia)
        assert_near_equal(prob.get_val("disp", units="m")[0, 2], exact, 1e-6)

    def test_structural_weight(self):
        for sweep in [0.0, 35.0, -35.0]:
            with self.subTest(sweep=sweep):
                self.run_cantilever(sweep, "structure")

    def test_fuel_weight(self):
        for sweep in [0.0, 35.0, -35.0]:
            with self.subTest(sweep=sweep):
                self.run_cantilever(sweep, "fuel")


if __name__ == "__main__":
    unittest.main()
