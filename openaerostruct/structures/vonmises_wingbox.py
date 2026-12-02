import numpy as np

import openmdao.api as om

from openaerostruct.structures.utils import norm, unit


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

        # Only use complex type for these arrays if we're using cs to check derivs
        dtype = type(disp[0, 0])
        T = np.zeros((3, 3), dtype=dtype)
        x_gl = np.array([1, 0, 0], dtype=dtype)

        E = self.E
        G = self.G

        num_elems = self.ny - 1
        for ielem in range(num_elems):
            P0 = nodes[ielem, :]
            P1 = nodes[ielem + 1, :]
            L = norm(P1 - P0)

            # Element local frame: x runs along the element from node 0 to node 1. OAS meshes are ordered by
            # increasing global y, so for a wing without much dihedral, local y points down and local z points
            # forward (global x points aft).
            x_loc = unit(P1 - P0)
            y_loc = unit(np.cross(x_loc, x_gl))
            z_loc = unit(np.cross(x_loc, y_loc))

            T[0, :] = x_loc
            T[1, :] = y_loc
            T[2, :] = z_loc

            u0x, u0y, u0z = T.dot(disp[ielem, :3])
            r0x, r0y, r0z = T.dot(disp[ielem, 3:])
            u1x, u1y, u1z = T.dot(disp[ielem + 1, :3])
            r1x, r1y, r1z = T.dot(disp[ielem + 1, 3:])

            # ==========================================================================================================
            # Derivatives of the element's displacement field
            # ==========================================================================================================
            # Axial displacement and twist vary linearly along the element, so their derivatives are constant.
            du_dx = (u1x - u0x) / L
            dthetax_dx = (r1x - r0x) / L

            # The transverse displacements v (local y) and w (local z) are cubic Hermite polynomials along the
            # element. They are interpolated from the nodal displacements and slopes, where the slopes come from the
            # nodal rotations as dv/dx = theta_z and dw/dx = -theta_y (right-handed rotations). These are the same
            # shape functions that the element stiffness matrix in LocalStiff is built from.
            # The curvatures are evaluated at node 1 (x = L), which is where the bending stresses are computed.
            d2v_dx2 = (6 * u0y + 2 * r0z * L - 6 * u1y + 4 * r1z * L) / L**2
            d2w_dx2 = (6 * u0z - 2 * r0y * L - 6 * u1z - 4 * r1y * L) / L**2
            # The third derivative of a cubic is constant along the element.
            d3v_dx3 = (12 * u0y + 6 * r0z * L - 12 * u1y + 6 * r1z * L) / L**3

            # ==========================================================================================================
            # Stresses, positive is tensile
            # ==========================================================================================================
            axial_stress = E * du_dx

            # Shear stress due to torsion, from Bredt's formula for a thin-walled closed section, tau = T / (2 t A_enc),
            # with torque T = G * J * dthetax/dx and t the spar thickness.
            # A positive value is a shear flow circulating in the +theta_x direction, which points along -y in the
            # front spar and +y in the rear spar.
            torsion_stress = G * J[ielem] * dthetax_dx / (2 * spar_thickness[ielem] * A_enc[ielem])

            # Bending stresses due to vertical bending: sigma = -E * y * d2v/dx2. The top skin is at y = -htop and
            # the bottom skin at y = +hbottom, because local y points down.
            top_bending_stress = E * d2v_dx2 * htop[ielem]
            bottom_bending_stress = -E * d2v_dx2 * hbottom[ielem]

            # Bending stresses due to in-plane (fore-aft) bending, sigma = +/- E * d2w/dx2 * h
            front_bending_stress = E * d2w_dx2 * hfront[ielem]
            rear_bending_stress = -E * d2w_dx2 * hrear[ielem]

            # Shear stress in the spars due to the vertical shear force.
            # The vertical shear force on the section is V_y = -E * Iz * d3v/dx3 (Euler-Bernoulli beam), and the
            # shear stress at the neutral axis is V_y * Qz / (Iz * b), where the cut through the neutral axis passes
            # through both spars so the width is b = 2 * spar_thickness. Iz cancels out, leaving the expression below.
            # This is the y component of the shear stress, so positive points along +y in both spars.
            vertical_shear_stress = -E * d3v_dx3 * Qz[ielem] / (2 * spar_thickness[ielem])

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
