import numpy as np

import MulensModel as mm


def test_get_ps_with_shear_magnification_1():
    """test PLPS+KG"""
    t_0 = 1000.
    t_E = 20.
    u_0 = 0.1
    t_vec = np.array([0., 100.]) * t_E + t_0
    convergence_K = 0.1
    shear_G = complex(-0.1, 0.2)
    parameters = mm.ModelParameters({
        't_0': t_0, 'u_0': u_0, 't_E': t_E,
        'convergence_K': convergence_K, 'shear_G': shear_G,
        'alpha': 0.})
    trajectory = mm.Trajectory(t_vec, parameters)
    point_lens = mm.PointSourcePointLensWithShearMagnification(
        trajectory=trajectory)
    test_pspl_shear = point_lens.get_magnification()
    np.testing.assert_almost_equal(test_pspl_shear[0], 5.556327, decimal=5)


def configure():
    """
    Prepare PointLensWithShear and Trajectory instances for tests
    """
    t_0 = 1000.
    t_E = 20.
    u_0 = 0.1
    t_vec = np.array([0., 100.]) * t_E + t_0
    convergence_K = 0.1

    parameters = mm.ModelParameters({
        't_0': t_0, 'u_0': u_0, 't_E': t_E, 'convergence_K': convergence_K})
    # point_lens = mm.PointLensWithShear(parameters=parameters)
    trajectory = mm.Trajectory(t_vec, parameters)
    point_lens = mm.PointSourcePointLensWithShearMagnification(
        trajectory=trajectory)

    return (point_lens, trajectory)


def test_get_ps_with_shear_magnification_2():
    """
    Test magnification calculation for point lens with convergence.
    """
    (point_lens, trajectory) = configure()
    test_pspl_shear = point_lens.get_magnification()
    np.testing.assert_almost_equal(test_pspl_shear[0], 11.7608836, decimal=5)


def test_magnification_outside_caustic():
    """
    There are only 2 images outside caustic, hence, only 2 out of 4 roots of the polynomial should be used.
    Expected values come from solving the lens equation numerically (independent of the polynomial).
    """
    parameters = mm.ModelParameters({
        't_0': 0., 'u_0': 0.1, 't_E': 1., 'convergence_K': 0., 'shear_G': complex(0.1, 0.), 'alpha': 0.})
    trajectory = mm.Trajectory(x=np.array([0.05, 0.5, 1.5]), y=np.array([0.03, 0.3, -0.4]), parameters=parameters)
    magnification = mm.PointSourcePointLensWithShearMagnification(trajectory=trajectory).get_magnification()
    np.testing.assert_almost_equal(magnification, [11.248626211524, 1.760982849076, 1.083322722853])
