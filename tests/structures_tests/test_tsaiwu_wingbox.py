import unittest
import numpy as np

import openmdao.api as om
from openmdao.utils.assert_utils import assert_near_equal
from openaerostruct.structures.tsaiwu_wingbox import TsaiWuWingbox
from openaerostruct.structures.utils import compute_composite_stiffness


class Test(unittest.TestCase):
    def test_vertical_shear(self):
        # Cantilever with a vertical force at its tip, where the shear stress in the spars is F * Q / (2 * Iz * t).
        ny = 4
        span = 6.0
        F = 1e4
        Iz = 3e-4
        Q = 2e-3
        t = 5e-3

        mesh = np.zeros((2, ny, 3))
        mesh[:, :, 1] = np.linspace(0.0, span, ny)
        mesh[1, :, 0] = 1.0
        nodes = mesh[0]

        surface = {
            "mesh": mesh,
            "E1": 117.7e9,
            "E2": 9.7e9,
            "G12": 4.8e9,
            "nu12": 0.35,
            "ply_angles": [0.0, 45.0, -45.0, 90.0],
            "ply_fractions": [0.4375, 0.25, 0.25, 0.0625],
            "sigma_t1": 1.648e9,
            "sigma_c1": 1.034e9,
            "sigma_t2": 64e6,
            "sigma_c2": 228e6,
            "sigma_12max": 71e6,
        }
        compute_composite_stiffness(surface)
        E = surface["E"]
        G = surface["G"]

        y = nodes[:, 1]
        disp = np.zeros((ny, 6))
        disp[:, 2] = F * y**2 * (3 * span - y) / (6 * E * Iz)
        disp[:, 3] = F * y * (2 * span - y) / (2 * E * Iz)

        prob = om.Problem()
        prob.model.add_subsystem("tsaiwu", TsaiWuWingbox(surface=surface), promotes=["*"])
        prob.setup()
        prob.set_val("nodes", nodes)
        prob.set_val("disp", disp)
        prob.set_val("Qz", Q)
        prob.set_val("J", 5e-4)
        prob.set_val("A_enc", 0.1)
        prob.set_val("spar_thickness", t)
        for name in ["htop", "hbottom", "hfront", "hrear"]:
            prob.set_val(name, 0.1)
        prob.run_model()

        # The spars (last two critical points) only have shear, so the strength ratio of the 0 and 90 deg plies
        # is their shear stress divided by the shear strength.
        tau = F * Q / (2 * Iz * t)
        expected = surface["G12"] * (tau / G) / surface["sigma_12max"]
        strength_ratio = prob.get_val("tsaiwu_sr").reshape((ny - 1, 4, 4))
        for ply in [0, 3]:
            assert_near_equal(strength_ratio[:, 2:, ply], expected * np.ones((ny - 1, 2)), 1e-6)


if __name__ == "__main__":
    unittest.main()
