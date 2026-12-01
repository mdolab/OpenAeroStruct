"""
Shape functions of OpenAeroStruct's 3D Euler-Bernoulli beam element, and the element quantities derived from them.

Everything in OAS that depends on how the displacements vary within a beam element is derived here:

- the element stiffness matrix coefficients used by `LocalStiff`
- the nodal loads equivalent to a uniformly distributed load, used by `StructureWeightLoads` and `FuelLoads`
- the displacement derivatives that strains and stresses are computed from, used by `VonMisesWingbox` and
  `TsaiWuWingbox`

Element local frame
-------------------
x runs along the element from node 0 to node 1, y = x cross (global x) and z = x cross y. OAS meshes are ordered by
increasing global y, so for a wing without much dihedral, local y points down and local z points forward (global x
points aft).

Shape functions
---------------
Positions along an element of length L are written as xi = x / L, which runs from 0 at node 0 to 1 at node 1.

The axial displacement u and the twist theta_x are interpolated linearly between the nodes, with the shape functions
[1 - xi, xi] for the DOFs [q0, q1].

The transverse displacements v (local y) and w (local z) are interpolated with cubic Hermite polynomials, which match
the displacement and slope at both nodes:

    N1 = 1 - 3 xi^2 + 2 xi^3
    N2 = xi - 2 xi^2 + xi^3
    N3 = 3 xi^2 - 2 xi^3
    N4 = -xi^2 + xi^3

for the DOFs [v0, L * dv/dx(0), v1, L * dv/dx(L)]. Scaling the slopes by L makes the polynomials independent of L, so
the n-th derivative with respect to x is 1 / L^n times the n-th derivative with respect to xi.

The nodal rotations are components of a right-handed rotation vector, so the slopes are dv/dx = theta_z and
dw/dx = -theta_y.
"""

from fractions import Fraction
from functools import lru_cache
from typing import NamedTuple

import numpy as np

from openaerostruct.structures.utils import norm, unit

# Polynomial coefficients of each shape function in ascending powers of xi, one row per shape function
LINEAR_SHAPE_FUNCTION_COEFFS = ((1, -1), (0, 1))
HERMITE_SHAPE_FUNCTION_COEFFS = ((1, 0, -3, 2), (0, 1, -2, 1), (0, 0, 3, -2), (0, 0, -1, 1))

# Multiplying the Hermite DOFs [w0, L * theta_y0, w1, L * theta_y1] by these signs gives the DOFs
# [w0, L * dw/dx(0), w1, L * dw/dx(L)] that the shape functions interpolate, because dw/dx = -theta_y.
W_SLOPE_SIGNS = np.array([1.0, -1.0, 1.0, -1.0])


def _differentiate_polynomial(coeffs, order):
    for _ in range(order):
        coeffs = tuple(power * coeffs[power] for power in range(1, len(coeffs)))
    return coeffs


def _multiply_polynomials(coeffs_a, coeffs_b):
    product = [0] * (len(coeffs_a) + len(coeffs_b) - 1)
    for power_a, coeff_a in enumerate(coeffs_a):
        for power_b, coeff_b in enumerate(coeffs_b):
            product[power_a + power_b] += coeff_a * coeff_b
    return tuple(product)


def _integrate_polynomial_over_element(coeffs):
    """Integrate a polynomial in xi from 0 to 1, exactly."""
    return sum(Fraction(coeff, power + 1) for power, coeff in enumerate(coeffs))


@lru_cache
def compute_shape_function_derivatives(shape_function_coeffs, xi, order):
    """
    Evaluate the derivatives of a set of shape functions with respect to xi.

    Parameters
    ----------
    shape_function_coeffs : tuple of tuple of int
        Polynomial coefficients of each shape function, e.g. `HERMITE_SHAPE_FUNCTION_COEFFS`.
    xi : int, float or Fraction
        Normalized position along the element, 0 at node 0 and 1 at node 1.
    order : int
        Order of the derivative, 0 evaluates the shape functions themselves.

    Returns
    -------
    numpy array
        The derivative of each shape function at xi.
    """
    xi = Fraction(xi)
    values = []
    for coeffs in shape_function_coeffs:
        derivative_coeffs = _differentiate_polynomial(coeffs, order)
        values.append(sum(coeff * xi**power for power, coeff in enumerate(derivative_coeffs)))
    return np.array([float(value) for value in values])


def compute_stiffness_coeffs(shape_function_coeffs, order):
    """
    Compute the integral over the element of the outer product of the shape functions' derivatives, which is the
    dimensionless element stiffness matrix.

    For the linear shape functions with order 1, the axial stiffness matrix is E * A / L times this. For the Hermite
    shape functions with order 2, the bending stiffness matrix for the DOFs [v0, L * theta_z0, v1, L * theta_z1] is
    E * Iz / L^3 times this.

    Parameters
    ----------
    shape_function_coeffs : tuple of tuple of int
        Polynomial coefficients of each shape function.
    order : int
        Order of the derivative that the strain energy depends on.

    Returns
    -------
    numpy array
        Dimensionless stiffness matrix.
    """
    derivative_coeffs = [_differentiate_polynomial(coeffs, order) for coeffs in shape_function_coeffs]
    num_shape_functions = len(shape_function_coeffs)
    stiffness_coeffs = np.zeros((num_shape_functions, num_shape_functions))
    for ii in range(num_shape_functions):
        for jj in range(num_shape_functions):
            product = _multiply_polynomials(derivative_coeffs[ii], derivative_coeffs[jj])
            stiffness_coeffs[ii, jj] = float(_integrate_polynomial_over_element(product))
    return stiffness_coeffs


def compute_uniform_load_coeffs(shape_function_coeffs):
    """
    Compute the integral of each shape function over the element.

    These are the dimensionless nodal loads that do the same virtual work as a uniformly distributed load. For a
    uniform load of total magnitude W on an element of length L, the Hermite nodal forces are W times the first and
    third values, and the nodal moments are W * L times the second and fourth values.

    Parameters
    ----------
    shape_function_coeffs : tuple of tuple of int
        Polynomial coefficients of each shape function.

    Returns
    -------
    numpy array
        Integral of each shape function.
    """
    return np.array([float(_integrate_polynomial_over_element(coeffs)) for coeffs in shape_function_coeffs])


# Axial and torsional stiffness matrices are E * A / L and G * J / L times this
LINEAR_STIFFNESS_COEFFS = compute_stiffness_coeffs(LINEAR_SHAPE_FUNCTION_COEFFS, 1)

# Bending stiffness matrices, with the rotation rows and columns scaled by L:
# for the DOFs [v0, L * theta_z0, v1, L * theta_z1] the matrix is E * Iz / L^3 times BENDING_STIFFNESS_COEFFS_Z,
# for the DOFs [w0, L * theta_y0, w1, L * theta_y1] it is E * Iy / L^3 times BENDING_STIFFNESS_COEFFS_Y.
BENDING_STIFFNESS_COEFFS_Z = compute_stiffness_coeffs(HERMITE_SHAPE_FUNCTION_COEFFS, 2)
BENDING_STIFFNESS_COEFFS_Y = np.outer(W_SLOPE_SIGNS, W_SLOPE_SIGNS) * BENDING_STIFFNESS_COEFFS_Z

# For a uniform load of total magnitude W on an element of length L, the equivalent nodal loads are a force of
# W * UNIFORM_LOAD_NODAL_FORCE_FRACTION at each node, and moments conjugate to the slope in the load's direction of
# W * L * UNIFORM_LOAD_NODAL_MOMENT_FRACTION at node 0 and -W * L * UNIFORM_LOAD_NODAL_MOMENT_FRACTION at node 1.
UNIFORM_LOAD_COEFFS = compute_uniform_load_coeffs(HERMITE_SHAPE_FUNCTION_COEFFS)
UNIFORM_LOAD_NODAL_FORCE_FRACTION = UNIFORM_LOAD_COEFFS[0]
UNIFORM_LOAD_NODAL_MOMENT_FRACTION = UNIFORM_LOAD_COEFFS[1]


class ElementDisplacementDerivatives(NamedTuple):
    """Derivatives of an element's displacement field with respect to x, in the element local frame."""

    du_dx: object
    """Axial strain, constant along the element."""
    dthetax_dx: object
    """Twist rate, constant along the element."""
    d2v_dx2: object
    """Curvature of the local-y displacement, at the requested xi."""
    d2w_dx2: object
    """Curvature of the local-z displacement, at the requested xi."""
    d3v_dx3: object
    """Third derivative of the local-y displacement, constant along the element."""


def compute_element_local_frame(node0, node1):
    """
    Compute the rotation matrix from the global frame to an element's local frame.

    Parameters
    ----------
    node0, node1 : numpy array
        Global coordinates of the element's nodes.

    Returns
    -------
    numpy array
        3x3 matrix whose rows are the local x, y and z axes in global coordinates.
    """
    global_x = np.array([1.0, 0.0, 0.0])
    x_loc = unit(node1 - node0)
    y_loc = unit(np.cross(x_loc, global_x))
    z_loc = unit(np.cross(x_loc, y_loc))
    return np.array([x_loc, y_loc, z_loc])


def compute_element_displacement_derivatives(node0, node1, disp0, disp1, xi):
    """
    Compute the derivatives of an element's displacement field from its nodal displacements.

    Parameters
    ----------
    node0, node1 : numpy array
        Global coordinates of the element's nodes.
    disp0, disp1 : numpy array
        Global displacements (first 3 entries) and rotations (last 3 entries) of the element's nodes.
    xi : int, float or Fraction
        Normalized position along the element at which to evaluate the curvatures, 0 at node 0 and 1 at node 1.

    Returns
    -------
    ElementDisplacementDerivatives
        Derivatives of the displacement field in the element local frame.
    """
    L = norm(node1 - node0)
    T = compute_element_local_frame(node0, node1)
    u0 = T @ disp0[:3]
    r0 = T @ disp0[3:]
    u1 = T @ disp1[:3]
    r1 = T @ disp1[3:]

    v_dofs = np.array([u0[1], L * r0[2], u1[1], L * r1[2]])
    w_dofs = W_SLOPE_SIGNS * np.array([u0[2], L * r0[1], u1[2], L * r1[1]])

    hermite_d2 = compute_shape_function_derivatives(HERMITE_SHAPE_FUNCTION_COEFFS, xi, 2)
    hermite_d3 = compute_shape_function_derivatives(HERMITE_SHAPE_FUNCTION_COEFFS, xi, 3)

    return ElementDisplacementDerivatives(
        du_dx=(u1[0] - u0[0]) / L,
        dthetax_dx=(r1[0] - r0[0]) / L,
        d2v_dx2=hermite_d2 @ v_dofs / L**2,
        d2w_dx2=hermite_d2 @ w_dofs / L**2,
        d3v_dx3=hermite_d3 @ v_dofs / L**3,
    )
