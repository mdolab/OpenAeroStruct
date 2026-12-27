import unittest
import numpy as np
from openaerostruct.aerodynamics.wave_drag import WaveDrag
from openaerostruct.utils.testing import run_test, get_default_surfaces
import openmdao.api as om
from openmdao.utils.assert_utils import assert_near_equal


class Test(unittest.TestCase):
    def test(self):
        surface = get_default_surfaces()[0]
        surface["with_wave"] = True
        surface["t_over_c_cp"] = np.array([0.15, 0.21, 0.03, 0.05])

        ny = surface["mesh"].shape[1]
        n_cp = len(surface["t_over_c_cp"])

        group = om.Group()

        indep_var_comp = om.IndepVarComp()
        indep_var_comp.add_output("t_over_c_cp", val=surface["t_over_c_cp"])
        indep_var_comp.add_output("Mach_number", val=0.95)
        indep_var_comp.add_output("CL", val=0.7)
        indep_var_comp.add_output("lengths_spanwise", val=np.array([12.14757848, 11.91832712, 11.43730892]), units="m")
        indep_var_comp.add_output("widths", val=np.array([10.01555924, 9.80832351, 9.79003729]), units="m")
        indep_var_comp.add_output("chords", val=np.array([2.72835132, 5.12528179, 7.88916016, 13.6189974]), units="m")
        group.add_subsystem("indep_var_comp", indep_var_comp, promotes=["*"])

        x_interp = np.linspace(0.0, 1.0, int(ny - 1))
        comp = group.add_subsystem(
            "t_over_c_bsp",
            om.SplineComp(
                method="bsplines",
                x_interp_val=x_interp,
                num_cp=n_cp,
                interp_options={"order": min(n_cp, 4)},
            ),
            promotes_inputs=["t_over_c_cp"],
            promotes_outputs=["t_over_c"],
        )
        comp.add_spline(y_cp_name="t_over_c_cp", y_interp_name="t_over_c")

        comp = WaveDrag(surface=surface)
        group.add_subsystem("wavedrag", comp, promotes=["*"])

        run_test(self, group, complex_flag=True)

    def test_symmetry(self):
        """
        A symmetric half model must have the same wave drag coefficient as the full wing.
        """
        widths = np.array([10.0, 9.8, 9.7])
        lengths_spanwise = np.array([12.1, 11.9, 11.4])
        chords = np.array([2.7, 5.1, 7.8, 13.6])
        t_over_c = np.array([0.1, 0.11, 0.12])

        CDw = {}
        for symmetry in [True, False]:
            surface = get_default_surfaces()[0]
            surface["with_wave"] = True
            surface["symmetry"] = symmetry
            surface["mesh"] = np.zeros((2, 4 if symmetry else 7, 3))

            prob = om.Problem()
            prob.model.add_subsystem("wavedrag", WaveDrag(surface=surface), promotes=["*"])
            prob.setup()
            prob["Mach_number"] = 0.85
            prob["CL"] = 0.5
            for name, half in [("widths", widths), ("lengths_spanwise", lengths_spanwise), ("t_over_c", t_over_c)]:
                prob[name] = half if symmetry else np.hstack([half, half[::-1]])
            prob["chords"] = chords if symmetry else np.hstack([chords, chords[-2::-1]])
            prob.run_model()
            CDw[symmetry] = prob["CDw"][0]

        self.assertGreater(CDw[False], 0.0)
        assert_near_equal(CDw[True], CDw[False], 1e-10)


if __name__ == "__main__":
    unittest.main()
