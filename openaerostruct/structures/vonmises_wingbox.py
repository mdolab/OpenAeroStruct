import numpy as np

import openmdao.api as om

from openaerostruct.structures.beam_element import compute_element_displacement_derivatives


class VonMisesWingbox(om.ExplicitComponent):
    """Compute the von Mises stresses for each element.
    See Chauhan et al. (https://doi.org/10.1007/978-3-319-97773-7_38) for more.

    Parameters
    ----------
    nodes[ny, 3] : numpy array
        Flattened array with coordinates for each FEM node.
    disp[ny, 6] : numpy array
        Displacements of each FEM node.
    Qz[ny-1] : numpy array
        First moment of area above the neutral axis parallel to the local
        z-axis (for each wingbox segment).
    J[ny-1] : numpy array
        Torsion constants for each wingbox segment.
    A_enc[ny-1] : numpy array
        Cross-sectional enclosed area (measured using the material midlines) of
        each wingbox segment.
    spar_thickness[ny-1] : numpy array
        Material thicknesses of the front and rear spars for each wingbox segment.
    htop[ny-1] : numpy array
        Distance to the point on the top skin that is the farthest away from
        the local-z neutral axis (for each wingbox segment).
    hbottom[ny-1] : numpy array
        Distance to the point on the bottom skin that is the farthest away from
        the local-z neutral axis (for each wingbox segment).
    hfront[ny-1] : numpy array
        Distance to the point on the front spar that is the farthest away from
        the local-y neutral axis (for each wingbox segment).
    hrear[ny-1] : numpy array
        Distance to the point on the rear spar that is the farthest away
        from the local-y neutral axis (for each wingbox segment).

    Returns
    -------
    vonmises[ny-1, 4] : numpy array
        von Mises stresses for 4 stress combinations for each FEM element.

    """

    def initialize(self):
        self.options.declare("surface", types=dict)

    def setup(self):
        self.surface = surface = self.options["surface"]

        self.ny = surface["mesh"].shape[1]

        self.add_input("nodes", val=np.zeros((self.ny, 3)), units="m")
        self.add_input("disp", val=np.zeros((self.ny, 6)), units="m")
        self.add_input("Qz", val=np.zeros((self.ny - 1)), units="m**3")
        self.add_input("J", val=np.zeros((self.ny - 1)), units="m**4")
        self.add_input("A_enc", val=np.zeros((self.ny - 1)), units="m**2")
        self.add_input("spar_thickness", val=np.zeros((self.ny - 1)), units="m")
        self.add_input("htop", val=np.zeros((self.ny - 1)), units="m")
        self.add_input("hbottom", val=np.zeros((self.ny - 1)), units="m")
        self.add_input("hfront", val=np.zeros((self.ny - 1)), units="m")
        self.add_input("hrear", val=np.zeros((self.ny - 1)), units="m")

        self.add_output("vonmises", val=np.zeros((self.ny - 1, 4)), units="N/m**2")

        self.E = surface["E"]
        self.G = surface["G"]

        self.tssf = surface["strength_factor_for_upper_skin"]

        self.declare_partials("*", "*", method="cs")

    def compute(self, inputs, outputs):
        disp = inputs["disp"]
        nodes = inputs["nodes"]
        A_enc = inputs["A_enc"]
        Qz = inputs["Qz"]
        J = inputs["J"]
        htop = inputs["htop"]
        hbottom = inputs["hbottom"]
        hfront = inputs["hfront"]
        hrear = inputs["hrear"]
        spar_thickness = inputs["spar_thickness"]
        vonmises = outputs["vonmises"]

        E = self.E
        G = self.G

        num_elems = self.ny - 1
        for ielem in range(num_elems):
            # Derivatives of the element's displacement field in the element local frame, see beam_element for the
            # frame and shape function definitions. Local y points down and local z points forward. The curvatures
            # are evaluated at node 1 (xi = 1), which is where the bending stresses are computed.
            derivs = compute_element_displacement_derivatives(
                nodes[ielem], nodes[ielem + 1], disp[ielem], disp[ielem + 1], xi=1
            )

            # ==========================================================================================================
            # Stresses, positive is tensile
            # ==========================================================================================================
            axial_stress = E * derivs.du_dx

            # Shear stress due to torsion, from Bredt's formula for a thin-walled closed section, tau = T / (2 t A_enc),
            # with torque T = G * J * dthetax/dx and t the spar thickness.
            # A positive value is a shear flow circulating in the +theta_x direction, which points along -y in the
            # front spar and +y in the rear spar.
            torsion_stress = G * J[ielem] * derivs.dthetax_dx / (2 * spar_thickness[ielem] * A_enc[ielem])

            # Bending stresses due to vertical bending: sigma = -E * y * d2v/dx2. The top skin is at y = -htop and
            # the bottom skin at y = +hbottom, because local y points down.
            top_bending_stress = E * derivs.d2v_dx2 * htop[ielem]
            bottom_bending_stress = -E * derivs.d2v_dx2 * hbottom[ielem]

            # Bending stresses due to in-plane (fore-aft) bending, sigma = +/- E * d2w/dx2 * h
            front_bending_stress = E * derivs.d2w_dx2 * hfront[ielem]
            rear_bending_stress = -E * derivs.d2w_dx2 * hrear[ielem]

            # Shear stress in the spars due to the vertical shear force.
            # The vertical shear force on the section is V_y = -E * Iz * d3v/dx3 (Euler-Bernoulli beam), and the
            # shear stress at the neutral axis is V_y * Qz / (Iz * b), where the cut through the neutral axis passes
            # through both spars so the width is b = 2 * spar_thickness. Iz cancels out, leaving the expression below.
            # This is the y component of the shear stress, so positive points along +y in both spars.
            vertical_shear_stress = -E * derivs.d3v_dx3 * Qz[ielem] / (2 * spar_thickness[ielem])

            # The 4 stress combinations:
            vonmises[ielem, 0] = (
                np.sqrt((top_bending_stress + rear_bending_stress + axial_stress) ** 2 + 3 * torsion_stress**2)
                / self.tssf
            )
            vonmises[ielem, 1] = np.sqrt(
                (bottom_bending_stress + front_bending_stress + axial_stress) ** 2 + 3 * torsion_stress**2
            )
            vonmises[ielem, 2] = np.sqrt(
                (front_bending_stress + axial_stress) ** 2 + 3 * (torsion_stress - vertical_shear_stress) ** 2
            )
            vonmises[ielem, 3] = (
                np.sqrt((rear_bending_stress + axial_stress) ** 2 + 3 * (torsion_stress + vertical_shear_stress) ** 2)
                / self.tssf
            )
