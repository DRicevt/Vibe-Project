import unittest

import numpy as np

from scripts.theory.assembly_model import assemble, natural_modes
from scripts.theory.check_loaded_modes import case_b_exact_frequencies
from scripts.theory.sweep_mode_shapes import ORDER, TEST_POINTS, solve


class AssemblyModeTests(unittest.TestCase):
    def test_loaded_case_b_pair_agrees_with_exact_boundary_equations(self):
        assembly, _, frequencies, _, drive = solve(*TEST_POINTS["B"], ORDER)

        exact = case_b_exact_frequencies(assembly)
        np.testing.assert_allclose(frequencies, exact, rtol=0, atol=2e-5)
        self.assertLess(drive[3], 1e-10)
        self.assertTrue(.005 < drive[4] < .007)

        mass, stiffness, _, _ = assemble(assembly)
        omega, _ = natural_modes(mass, stiffness)
        np.testing.assert_allclose(frequencies, omega[:5] / (2 * np.pi), rtol=0, atol=1e-6)


if __name__ == "__main__":
    unittest.main()
