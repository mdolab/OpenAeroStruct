import unittest

import numpy as np
from hypothesis import given, settings
from hypothesis import strategies as st

from openaerostruct.structures.beam_element import (
    BENDING_STIFFNESS_COEFFS_Y,
    BENDING_STIFFNESS_COEFFS_Z,
    HERMITE_SHAPE_FUNCTION_COEFFS,
    LINEAR_STIFFNESS_COEFFS,
    UNIFORM_LOAD_COEFFS,
    UNIFORM_LOAD_NODAL_FORCE_FRACTION,
    UNIFORM_LOAD_NODAL_MOMENT_FRACTION,
    compute_element_displacement_derivatives,
    compute_element_local_frame,
    compute_shape_function_derivatives,
)

MAX_COEFF = 10.0
MAX_LENGTH = 10.0
COEFF = st.floats(-MAX_COEFF, MAX_COEFF)
CUBIC = st.tuples(COEFF, COEFF, COEFF, COEFF)
LENGTH = st.floats(0.1, MAX_LENGTH)
# Polynomial values and derivatives on an element are at most about MAX_COEFF * MAX_LENGTH**3, so roundoff is
# measured relative to that
ABS_TOL = 1e-12 * MAX_COEFF * MAX_LENGTH**3
XI = st.floats(0.0, 1.0)
DIRECTION = (
    st.tuples(COEFF, COEFF, COEFF)
    .map(np.array)
    .filter(lambda vec: np.linalg.norm(vec) > 1e-2)
    .map(lambda vec: vec / np.linalg.norm(vec))
    .filter(lambda vec: abs(vec[0]) < 0.9)  # the local frame is undefined for elements along global x
)


def evaluate_polynomial(coeffs, x, order=0):
    """Evaluate the order-th derivative of the polynomial with ascending coefficients `coeffs` at x."""
    return np.polynomial.polynomial.polyval(x, np.polynomial.polynomial.polyder(coeffs, order))


def compute_hermite_dofs(coeffs, L):
    """Hermite DOFs [p(0), L * p'(0), p(L), L * p'(L)] of the polynomial p."""
    return np.array(
        [
            evaluate_polynomial(coeffs, 0.0),
            L * evaluate_polynomial(coeffs, 0.0, 1),
            evaluate_polynomial(coeffs, L),
            L * evaluate_polynomial(coeffs, L, 1),
        ]
    )


class TestShapeFunctions(unittest.TestCase):
    def test_hermite_shape_functions_interpolate_nodal_values_and_slopes(self):
        """
        Assert that each Hermite shape function is 1 for its own DOF and 0 for the other three, where the DOFs are the
        values and xi-slopes at both nodes.
        """
        values_at_nodes = [compute_shape_function_derivatives(HERMITE_SHAPE_FUNCTION_COEFFS, xi, 0) for xi in (0, 1)]
        slopes_at_nodes = [compute_shape_function_derivatives(HERMITE_SHAPE_FUNCTION_COEFFS, xi, 1) for xi in (0, 1)]
        nodal_dofs = np.array([values_at_nodes[0], slopes_at_nodes[0], values_at_nodes[1], slopes_at_nodes[1]])
        np.testing.assert_array_equal(nodal_dofs, np.eye(4))

    @given(CUBIC, LENGTH, XI, st.integers(0, 3))
    def test_hermite_interpolation_reproduces_cubics(self, coeffs, L, xi, order):
        """
        Given any cubic polynomial on an element of length L,
        when it is interpolated from its nodal values and slopes with the Hermite shape functions,
        then the interpolant and its derivatives match the polynomial's at every point in the element.
        """
        shape_function_derivatives = compute_shape_function_derivatives(HERMITE_SHAPE_FUNCTION_COEFFS, xi, order)
        interpolated = shape_function_derivatives @ compute_hermite_dofs(coeffs, L) / L**order
        expected = evaluate_polynomial(coeffs, xi * L, order)
        np.testing.assert_allclose(interpolated, expected, rtol=1e-9, atol=ABS_TOL)


class TestStiffnessCoeffs(unittest.TestCase):
    def test_match_standard_euler_bernoulli_element(self):
        """
        Assert that the stiffness matrices derived from the shape functions are the standard Euler-Bernoulli beam
        element matrices that LocalStiff previously hard-coded.
        """
        np.testing.assert_array_equal(LINEAR_STIFFNESS_COEFFS, [[1, -1], [-1, 1]])
        np.testing.assert_array_equal(
            BENDING_STIFFNESS_COEFFS_Z, [[12, 6, -12, 6], [6, 4, -6, 2], [-12, -6, 12, -6], [6, 2, -6, 4]]
        )
        np.testing.assert_array_equal(
            BENDING_STIFFNESS_COEFFS_Y, [[12, -6, -12, -6], [-6, 4, 6, 2], [-12, 6, 12, 6], [-6, 2, 6, 4]]
        )

    def test_rigid_body_motions_need_no_force(self):
        """
        Given rigid translations and rigid rotations of an element in each bending plane, using the sign convention
        that dv/dx = theta_z and dw/dx = -theta_y,
        when they are multiplied by the bending stiffness matrices,
        then the nodal forces and moments are zero.
        """
        np.testing.assert_array_equal(BENDING_STIFFNESS_COEFFS_Z @ [1, 0, 1, 0], np.zeros(4))
        np.testing.assert_array_equal(BENDING_STIFFNESS_COEFFS_Y @ [1, 0, 1, 0], np.zeros(4))
        # v = x, so v1 = L and theta_z = 1, in DOFs [v0, L * theta_z0, v1, L * theta_z1] divided by L
        np.testing.assert_array_equal(BENDING_STIFFNESS_COEFFS_Z @ [0, 1, 1, 1], np.zeros(4))
        # w = x, so w1 = L and theta_y = -1
        np.testing.assert_array_equal(BENDING_STIFFNESS_COEFFS_Y @ [0, -1, 1, -1], np.zeros(4))


class TestUniformLoadCoeffs(unittest.TestCase):
    @given(CUBIC)
    def test_do_same_virtual_work_as_uniform_load(self, coeffs):
        """
        Given any cubic displacement field on an element,
        when the uniform load coefficients are applied to its nodal DOFs,
        then they do the same work as a unit uniform load applied along the element.
        """
        L = 1.0
        nodal_work = UNIFORM_LOAD_COEFFS @ compute_hermite_dofs(coeffs, L)
        distributed_work = np.polynomial.polynomial.polyval(L, np.polynomial.polynomial.polyint(coeffs))
        self.assertAlmostEqual(nodal_work, distributed_work, delta=ABS_TOL)

    def test_nodal_fractions_are_symmetric(self):
        """
        Assert that the nodal forces of a uniform load are equal at both nodes and the nodal moments are equal and
        opposite, which the load components rely on when they use a single force fraction and moment fraction.
        """
        self.assertEqual(UNIFORM_LOAD_COEFFS[0], UNIFORM_LOAD_NODAL_FORCE_FRACTION)
        self.assertEqual(UNIFORM_LOAD_COEFFS[2], UNIFORM_LOAD_NODAL_FORCE_FRACTION)
        self.assertEqual(UNIFORM_LOAD_COEFFS[1], UNIFORM_LOAD_NODAL_MOMENT_FRACTION)
        self.assertEqual(UNIFORM_LOAD_COEFFS[3], -UNIFORM_LOAD_NODAL_MOMENT_FRACTION)


class TestElementDisplacementDerivatives(unittest.TestCase):
    def test_local_frame_of_spanwise_element(self):
        """
        Assert that for an element along global +y, local y points down (global -z) and local z points forward
        (global -x), as the stress components assume.
        """
        T = compute_element_local_frame(np.array([0.0, 0.0, 0.0]), np.array([0.0, 2.0, 0.0]))
        np.testing.assert_allclose(T, [[0, 1, 0], [0, 0, -1], [-1, 0, 0]], atol=1e-15)

    @settings(deadline=None)
    @given(
        DIRECTION,
        LENGTH,
        st.tuples(COEFF, COEFF),
        st.tuples(COEFF, COEFF),
        CUBIC,
        CUBIC,
        XI,
    )
    def test_recover_derivatives_of_local_displacement_fields(
        self, direction, L, axial_coeffs, twist_coeffs, v_coeffs, w_coeffs, xi
    ):
        """
        Given an arbitrarily oriented element with linear axial displacement and twist and cubic transverse
        displacements in its local frame,
        when its nodal displacements and rotations are expressed in the global frame and passed to
        compute_element_displacement_derivatives,
        then it recovers the axial strain, twist rate, both curvatures at xi and the third derivative of v.
        """
        node0 = np.array([0.3, -1.2, 0.5])
        node1 = node0 + L * direction
        T = compute_element_local_frame(node0, node1)

        nodal_disps = []
        for x in (0.0, L):
            local_disp = [evaluate_polynomial(coeffs, x) for coeffs in (axial_coeffs, v_coeffs, w_coeffs)]
            local_rot = [
                evaluate_polynomial(twist_coeffs, x),
                -evaluate_polynomial(w_coeffs, x, 1),
                evaluate_polynomial(v_coeffs, x, 1),
            ]
            nodal_disps.append(np.concatenate([T.T @ local_disp, T.T @ local_rot]))

        derivs = compute_element_displacement_derivatives(node0, node1, nodal_disps[0], nodal_disps[1], xi)

        np.testing.assert_allclose(derivs.du_dx, axial_coeffs[1], rtol=1e-8, atol=ABS_TOL)
        np.testing.assert_allclose(derivs.dthetax_dx, twist_coeffs[1], rtol=1e-8, atol=ABS_TOL)
        np.testing.assert_allclose(derivs.d2v_dx2, evaluate_polynomial(v_coeffs, xi * L, 2), rtol=1e-8, atol=ABS_TOL)
        np.testing.assert_allclose(derivs.d2w_dx2, evaluate_polynomial(w_coeffs, xi * L, 2), rtol=1e-8, atol=ABS_TOL)
        np.testing.assert_allclose(derivs.d3v_dx3, evaluate_polynomial(v_coeffs, xi * L, 3), rtol=1e-8, atol=ABS_TOL)


if __name__ == "__main__":
    unittest.main()
