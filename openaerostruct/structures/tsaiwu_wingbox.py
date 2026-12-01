import numpy as np

import openmdao.api as om

from openaerostruct.structures.utils import norm, unit, compute_lamina_transformation_matrix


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
        T = np.zeros((3, 3), dtype=dtype)
        x_gl = np.array([1, 0, 0], dtype=dtype)

        E = self.E
        G = self.G

        # Define ply stiffness matrix, will use this later to compute ply stress from strain
        Q = np.zeros((3, 3))
        Q[0, 0] = self.E1 / (1 - self.nu12 * self.nu21)
        Q[0, 1] = self.nu12 * self.E2 / (1 - self.nu12 * self.nu21)
        Q[1, 0] = Q[0, 1]
        Q[1, 1] = self.E2 / (1 - self.nu12 * self.nu21)
        Q[2, 2] = self.G12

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
            # The curvatures are evaluated at node 1 (x = L), which is where the bending strains are computed.
            d2v_dx2 = (6 * u0y + 2 * r0z * L - 6 * u1y + 4 * r1z * L) / L**2
            d2w_dx2 = (6 * u0z - 2 * r0y * L - 6 * u1z - 4 * r1y * L) / L**2
            # The third derivative of a cubic is constant along the element.
            d3v_dx3 = (12 * u0y + 6 * r0z * L - 12 * u1y + 6 * r1z * L) / L**3

            # ==========================================================================================================
            # Laminate strains, positive is tensile
            # ==========================================================================================================
            axial_strain = du_dx

            # Engineering shear strain (gamma_xy = 2 * epsilon_xy) due to torsion. This is the Bredt shear stress
            # tau = T / (2 t A_enc), with torque T = G * J * dthetax/dx and t the spar thickness, divided by G.
            # A positive value is a shear flow circulating in the +theta_x direction, which points along -y in the
            # front spar and +y in the rear spar.
            torsion_shear_strain = J[ielem] * dthetax_dx / (2 * spar_thickness[ielem] * A_enc[ielem])

            # Bending strains due to vertical bending: epsilon = -y * d2v/dx2. The top skin is at y = -htop and the
            # bottom skin at y = +hbottom, because local y points down.
            top_bending_strain = d2v_dx2 * htop[ielem]
            bottom_bending_strain = -d2v_dx2 * hbottom[ielem]

            # Bending strains due to in-plane (fore-aft) bending, epsilon = +/- d2w/dx2 * h
            front_bending_strain = d2w_dx2 * hfront[ielem]
            rear_bending_strain = -d2w_dx2 * hrear[ielem]

            # Engineering shear strain in the spars due to the vertical shear force, gamma = tau / G.
            # The vertical shear force on the section is V_y = -E * Iz * d3v/dx3 (Euler-Bernoulli beam), and the
            # shear stress at the neutral axis is tau = V_y * Qz / (Iz * b), where the cut through the neutral axis
            # passes through both spars so the width is b = 2 * spar_thickness. Iz cancels out, leaving the
            # expression below. This is the y component, so positive points along +y in both spars.
            vertical_shear_strain = -E / G * d3v_dx3 * Qz[ielem] / (2 * spar_thickness[ielem])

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
