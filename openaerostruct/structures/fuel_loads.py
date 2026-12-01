import numpy as np

import openmdao.api as om
from openaerostruct.structures.beam_element import UNIFORM_LOAD_NODAL_FORCE_FRACTION, UNIFORM_LOAD_NODAL_MOMENT_FRACTION
from openaerostruct.utils.constants import grav_constant


def norm(vec):
    return np.sqrt(np.sum(vec**2))


class FuelLoads(om.ExplicitComponent):
    """
    Compute the nodal loads from the distributed fuel within the wing
    to be applied to the wing structure.



    """

    def initialize(self):
        self.options.declare("surface", types=dict)

    def setup(self):
        self.surface = surface = self.options["surface"]
        self.ny = surface["mesh"].shape[1]

        self.add_input("fuel_vols", val=np.ones((self.ny - 1)), units="m**3")
        self.add_input("nodes", val=np.zeros((self.ny, 3)), units="m")
        self.add_input("fuel_mass", val=1.0, units="kg")
        self.add_input("load_factor", val=1.0)
        self.add_output("fuel_weight_loads", val=np.zeros((self.ny, 6)), units="N")

        self.declare_partials("*", "*", method="cs")

    def compute(self, inputs, outputs):
        nodes = inputs["nodes"]

        element_lengths = np.ones(self.ny - 1, dtype=complex)
        for i in range(self.ny - 1):
            element_lengths[i] = norm(nodes[i + 1] - nodes[i])

        # And we also need the deltas between consecutive nodes
        deltas = nodes[1:, :] - nodes[:-1, :]

        # Fuel weight
        fuel_weight = (inputs["fuel_mass"] + self.surface["Wf_reserve"]) * grav_constant * inputs["load_factor"]

        if self.surface["symmetry"]:
            fuel_weight /= 2.0

        vols = inputs["fuel_vols"]
        sum_vols = np.sum(vols)

        # Now we need the fuel weight per segment
        # Assume it's divided evenly based on vols
        z_weights = vols * fuel_weight / sum_vols

        # Assume weight coincides with the elastic axis, and replace each element's fuel weight, which is uniformly
        # distributed along it, with the equivalent nodal loads of the beam element (see beam_element). The moments use
        # the element's length projected onto the global xy plane.
        z_forces_for_each = z_weights * UNIFORM_LOAD_NODAL_FORCE_FRACTION
        z_moments_for_each = (
            z_weights * UNIFORM_LOAD_NODAL_MOMENT_FRACTION * (deltas[:, 0] ** 2 + deltas[:, 1] ** 2) ** 0.5
        )

        loads = np.zeros((self.ny, 6), dtype=complex)

        # Loads in z-direction
        loads[:-1, 2] = loads[:-1, 2] - z_forces_for_each
        loads[1:, 2] = loads[1:, 2] - z_forces_for_each

        # Convert the nodal moments to moments about global x and y
        loads[:-1, 3] = loads[:-1, 3] - z_moments_for_each * deltas[:, 1] / element_lengths
        loads[1:, 3] = loads[1:, 3] + z_moments_for_each * deltas[:, 1] / element_lengths

        loads[:-1, 4] = loads[:-1, 4] - z_moments_for_each * deltas[:, 0] / element_lengths
        loads[1:, 4] = loads[1:, 4] + z_moments_for_each * deltas[:, 0] / element_lengths

        outputs["fuel_weight_loads"] = loads
