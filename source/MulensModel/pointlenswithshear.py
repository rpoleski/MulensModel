import numpy as np

from MulensModel.pointlens import _PointLensMagnification


class PointSourcePointLensWithShearMagnification(_PointLensMagnification):
    """
    Lens of point mass plus shear and convergence, i.e., Chang-Refsdal lens.

    This lens was first considered by
    `Chang and Refsdal (1979; Nature, 282, 561)
    <https://ui.adsabs.harvard.edu/abs/1979Natur.282..561C/abstract>`_.

    Arguments :
        trajectory: :py:class:`~MulensModel.trajectory.Trajectory`
            Including trajectory.parameters =
            :py:class:`~MulensModel.modelparameters.ModelParameters`

    """

    def get_magnification(self):
        """
        Calculate point source magnification for the lens composed of
        a single mass plus a mass sheet.


        Returns :
            pspl_magnification: *np.ndarray*
                The point-source--point-lens magnification for each point
                specified by `trajectory`.
        """
        try:
            shear_G = self.trajectory.parameters.shear_G
        except AttributeError:
            shear_G = 0.
        convergence_K = self.trajectory.parameters.convergence_K

        shear_G_conj = shear_G.conjugate()
        zeta = self.trajectory.x + self.trajectory.y * 1j
        zeta_conj = zeta.conjugate()

        temp = [shear_G * shear_G_conj**2 - convergence_K**2 * shear_G_conj +
                2 * convergence_K * shear_G_conj - shear_G_conj]
        coeffs_array = np.stack(
            [[shear_G] * len(zeta),
             2 * shear_G * zeta_conj - zeta * convergence_K + zeta,
             2 * shear_G * shear_G_conj + shear_G * zeta_conj**2 -
             zeta * zeta_conj * convergence_K + zeta * zeta_conj,
             2 * shear_G * shear_G_conj * zeta_conj -
             zeta * convergence_K * shear_G_conj + zeta * shear_G_conj -
             convergence_K**2 * zeta_conj + 2 * convergence_K * zeta_conj -
             zeta_conj,
             temp * len(zeta)], axis=1)

        magnification = []
        const = (1. - convergence_K)**2
        for (coeffs, zeta_) in zip(coeffs_array, zeta):
            mag = 0.
            roots = np.polynomial.polynomial.polyroots(coeffs)
            for root in self._select_images(roots[roots != 0], zeta_, convergence_K, shear_G):
                root_conj = np.conjugate(root)
                mag += 1. / abs(
                    const -
                    (root_conj**-2 - shear_G) * (root**-2 - shear_G_conj))
            magnification.append(mag)

        magnification = np.array(magnification)
        self._test_magnification_values(magnification)

        return magnification

    def _select_images(self, roots, zeta, convergence_K, shear_G):
        """
        Select polynomial roots that are solutions of the lens equation. The polynomial always has up to 4 roots,
        but there are only 2 images outside caustics. The same method is used for binary lenses.
        """
        roots_conj = np.conjugate(roots)
        solutions = (zeta + shear_G * roots_conj + 1. / roots_conj) / (1. - convergence_K)

        return [root for (i, root) in enumerate(roots) if np.argmin(np.abs(solutions - root)) == i]

    def _test_magnification_values(self, magnification):
        """
        Test if all magnifications are > 1 and raise ValueError if not.
        """
        if np.all(magnification >= 1.):
            return

        error = ('PointLensWithShear.get_point_source_magnification() '
                 'failed for input:\nconvergence_K : {:}\nshear_G : {:}\n\n'
                 'x y mag\n')
        error = error.format(
            self.trajectory.parameters.convergence_K,
            self.trajectory.parameters.shear_G)
        for (mag, x, y) in zip(magnification, self.trajectory.x, self.trajectory.y):
            if mag < 1.:
                error += "{:} {:} {:}\n".format(x, y, mag)

        raise ValueError(error)
