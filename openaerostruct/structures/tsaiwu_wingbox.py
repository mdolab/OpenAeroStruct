import numpy as np

import openmdao.api as om

from openaerostruct.structures.beam_element import compute_element_displacement_derivatives
from openaerostruct.structures.utils import compute_lamina_transformation_matrix


class TsaiWuWingbox(om.ExplicitComponent):
    """Compute the Tsai-Wu failure criteria for each element, and return an array of the Strength Ratios (SR) for each ply at each element (4).
    The Tsai-Wu failure criterion is a quadratic expression that is used to predict the failure of composite materials.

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
    tsaiwu_sr[ny-1, 16] : numpy array
        Tsai-Wu Strength Ratios for each FEM element (4 critical elements * number of plies).

    """

    def initialize(self):
        self.options.declare("surface", types=dict)

    def setup(self):
        self.surface = surface = self.options["surface"]
        self.ply_angles = surface["ply_angles"]
        self.num_plies = len(self.ply_angles)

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
        self.add_output("tsaiwu_sr", val=np.zeros((self.ny - 1, self.num_plies * 4)))

        self.E = surface["E"]
        self.G = surface["G"]

        self.E1 = surface["E1"]
        self.E2 = surface["E2"]
        self.G12 = surface["G12"]
        self.nu12 = surface["nu12"]
        self.nu21 = self.nu12 * self.E2 / self.E1

        self.sigma_c1 = surface["sigma_c1"]
        self.sigma_t1 = surface["sigma_t1"]
        self.sigma_c2 = surface["sigma_c2"]
        self.sigma_t2 = surface["sigma_t2"]
        self.sigma_12max = surface["sigma_12max"]

        # sanity check: all strength values should be positive
        if self.sigma_c1 <= 0:
            raise ValueError("Composite material strength: sigma_c1 must be positive")
        if self.sigma_c2 <= 0:
            raise ValueError("Composite material strength: sigma_c2 must be positive")
        if self.sigma_12max <= 0:
            raise ValueError("Composite material strength: sigma_12max must be positive")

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
        tsaiwu_sr = outputs["tsaiwu_sr"]

        # Only use complex type for these arrays if we're using cs to check derivs
        dtype = type(disp[0, 0])

        # Define ply stiffness matrix, will use this later to compute ply stress from strain
        Q = np.zeros((3, 3))
        Q[0, 0] = self.E1 / (1 - self.nu12 * self.nu21)
        Q[0, 1] = self.nu12 * self.E2 / (1 - self.nu12 * self.nu21)
        Q[1, 0] = Q[0, 1]
        Q[1, 1] = self.E2 / (1 - self.nu12 * self.nu21)
        Q[2, 2] = self.G12

        num_elems = self.ny - 1
        for ielem in range(num_elems):
            # Derivatives of the element's displacement field in the element local frame, see beam_element for the
            # frame and shape function definitions. Local y points down and local z points forward. The curvatures
            # are evaluated at node 1 (xi = 1), which is where the bending strains are computed.
            derivs = compute_element_displacement_derivatives(
                nodes[ielem], nodes[ielem + 1], disp[ielem], disp[ielem + 1], xi=1
            )

            # ==========================================================================================================
            # Laminate strains, positive is tensile
            # ==========================================================================================================
            axial_strain = derivs.du_dx

            # Engineering shear strain (gamma_xy = 2 * epsilon_xy) due to torsion. This is the Bredt shear stress
            # tau = T / (2 t A_enc), with torque T = G * J * dthetax/dx and t the spar thickness, divided by G.
            # A positive value is a shear flow circulating in the +theta_x direction, which points along -y in the
            # front spar and +y in the rear spar.
            torsion_shear_strain = J[ielem] * derivs.dthetax_dx / (2 * spar_thickness[ielem] * A_enc[ielem])

            # Bending strains due to vertical bending: epsilon = -y * d2v/dx2. The top skin is at y = -htop and the
            # bottom skin at y = +hbottom, because local y points down.
            top_bending_strain = derivs.d2v_dx2 * htop[ielem]
            bottom_bending_strain = -derivs.d2v_dx2 * hbottom[ielem]

            # Bending strains due to in-plane (fore-aft) bending, epsilon = +/- d2w/dx2 * h
            front_bending_strain = derivs.d2w_dx2 * hfront[ielem]
            rear_bending_strain = -derivs.d2w_dx2 * hrear[ielem]

            # Shear term due to the vertical shear force. This is VonMisesWingbox's vertical shear stress,
            # -E * d3v/dx3 * Qz / (2 * spar_thickness), divided by E (not by G, as the torsion term above is).
            # It is the y component, so positive points along +y in both spars.
            vertical_shear_strain = -derivs.d3v_dx3 * Qz[ielem] / (2 * spar_thickness[ielem])

            # The strain combinations for the 4 critical points (see Fig. 4 of Chauhan 2019 OAS wingbox paper)
            # Define the epsilon_elem array for [epsion_x, epsion_y, gamma_tau] for each critical point
            epsilon_elem = np.zeros((4, 3), dtype=dtype)

            # Critical point 0: top skin & rear spar
            epsilon_elem[0, 0] = top_bending_strain + rear_bending_strain + axial_strain
            epsilon_elem[0, 1] = 0
            epsilon_elem[0, 2] = torsion_shear_strain

            # Critical point 1: bottom skin & front spar
            epsilon_elem[1, 0] = bottom_bending_strain + front_bending_strain + axial_strain
            epsilon_elem[1, 1] = 0
            epsilon_elem[1, 2] = torsion_shear_strain

            # Critical point 2: front spar
            epsilon_elem[2, 0] = front_bending_strain + axial_strain
            epsilon_elem[2, 1] = 0
            epsilon_elem[2, 2] = torsion_shear_strain - vertical_shear_strain

            # Critical point 3: rear spar
            epsilon_elem[3, 0] = rear_bending_strain + axial_strain
            epsilon_elem[3, 1] = 0
            epsilon_elem[3, 2] = torsion_shear_strain + vertical_shear_strain

            # Define the array for ply-orientation angles:
            ply_angles = self.ply_angles
            num_plies = len(ply_angles)

            # Convert strain from the laminate frame to ply local frame for each ply
            epsilon_elem_ply = np.zeros((4, num_plies, 3), dtype=dtype)
            sigma_elem_ply = np.zeros((4, num_plies, 3), dtype=dtype)
            for point_num in range(4):
                for ply_num in range(num_plies):
                    lam_transorm_mat = compute_lamina_transformation_matrix(-ply_angles[ply_num])
                    # We need to use the inverse transpose of the transformation matrix to convert strains because we
                    # are using the engineering shear strain (gamma_xy = 2*epsilon_xy)
                    epsilon_elem_ply[point_num, ply_num, :] = (
                        np.linalg.inv(lam_transorm_mat).T @ epsilon_elem[point_num, :]
                    )

            # ==============================================================================
            #  Stress and strength ratio
            # ==============================================================================
            # Compute stresses of each ply using strain-stress relations
            for point_num in range(4):
                for ply_num in range(num_plies):
                    sigma_elem_ply[point_num, ply_num, :] = Q @ epsilon_elem_ply[point_num, ply_num, :]

            # Define the constants for the Tsai-Wu Strength Ratios
            F1 = 1 / self.sigma_t1 - 1 / self.sigma_c1
            F11 = 1 / (self.sigma_t1 * self.sigma_c1)
            F2 = 1 / self.sigma_t2 - 1 / self.sigma_c2
            F22 = 1 / (self.sigma_t2 * self.sigma_c2)
            F66 = 1 / (self.sigma_12max**2)

            # Find the Tsai-Wu Strength Ratios for each ply in each element and storing them in the tsaiwu_sr array
            for point_num in range(4):
                for ply_num in range(num_plies):
                    a = F1 * sigma_elem_ply[point_num, ply_num, 0] + F2 * sigma_elem_ply[point_num, ply_num, 1]
                    b = (
                        F11 * sigma_elem_ply[point_num, ply_num, 0] ** 2
                        + F22 * sigma_elem_ply[point_num, ply_num, 1] ** 2
                        + F66 * sigma_elem_ply[point_num, ply_num, 2] ** 2
                    )
                    tsaiwu_sr[ielem, point_num * num_plies + ply_num] = 0.5 * (a + np.sqrt(a**2 + 4 * b))
