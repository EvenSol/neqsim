"""Independent checks for the column diagnostics, without an OpenFOAM install."""

import contextlib
import io
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from balances import (
    check_end_rows,
    check_wall_flux,
    column_faces,
    continuity_energy,
    face_power,
    gravity_power,
    local_continuity,
    patch_heat,
    shifted_step,
    shifted_sum,
    work_step,
)
from check_fields import column_history, step_count


class ColumnTest(unittest.TestCase):
    def test_small_energy_on_large_datum(self):
        # 10 kg at 2.5 MJ/kg below the datum. A kinetic increment
        # of 1e-10 J/kg is smaller than one ulp of the specific enthalpy.
        h = -2.5e6
        self.assertEqual(10 * (h + 1e-10) - 10 * h, 0)
        self.assertEqual(shifted_sum([10], [h], [1e-10], h), 1e-9)

    def test_signed_face_energy(self):
        # Two incoming kg/s at 8 J/kg and one outgoing at 10 J/kg.
        for datum in (0, -2.5e6, 1e7):
            self.assertEqual(
                shifted_sum([-2, 1], [datum + 5, datum + 9], [3, 1], datum), -6
            )
        with self.assertRaises(ValueError):
            shifted_sum([1], [0], [], 0)

    def test_face_transport(self):
        with TemporaryDirectory() as directory:
            mesh = Path(directory)
            (mesh / "owner").write_text("5\n(\n0 0 3 2 0\n)")
            (mesh / "neighbour").write_text("4\n(\n1 2 1 3\n)")
            faces, weights = column_faces(mesh, 2, 2)
            self.assertEqual(faces, [(0, 1), (0, 2), (3, 1), (2, 3)])
            self.assertEqual(weights, [0, 1, -1, 0])
            # Two parallel 1 kg/s streams traverse both half cells and
            # the internal face. Reversing the flow reverses the power.
            for sign in (1, -1):
                rates = [4, sign, -sign, 6]
                power = face_power(weights, rates, -2 * sign, 2 * sign, 2)
                self.assertAlmostEqual(power, 19.62 * sign)
            (mesh / "neighbour").write_text("4\n(\n3 2 1 3\n)")
            with self.assertRaises(ValueError):
                column_faces(mesh, 2, 2)

    def test_sealed_wall_roundoff(self):
        # Water, 0.65 ms in the 1e-11 pressure control from run 53303476889.
        check_wall_flux([0.0, 1.2695494473838868e-33], 12.5e-6, 10.19)
        # At 1 kg one binary64 increment is 2**-52 kg. Two equal
        # and opposite faces each leak one increment in half a second.
        check_wall_flux([2**-51], 0.5, 1.0)
        with self.assertRaises(ValueError):
            check_wall_flux([2**-51, -(2**-51)], 0.5, 1.0)
        with self.assertRaises(ValueError):
            check_wall_flux([1e-10], 12.5e-6, 0.005)

    def test_local_mass_and_energy(self):
        # 2 x 2, 0.5 s. An upward stream passes through the left column
        # and a downward stream through the right. Internal faces have
        # opposite orientations. A transverse flux creates cancelling
        # errors in the bottom row that the global balance cannot see.
        faces = [(0, 2), (3, 1), (0, 1)]
        mass = [1.0] * 4
        for sign in (1, -1):
            residual = local_continuity(
                mass, mass, faces, [2, 3, sign], [-2, 3], [2, -3], 0.5
            )
            self.assertEqual(residual, [0.5 * sign, -0.5 * sign, 0, 0])
            self.assertEqual(sum(residual), 0)
            self.assertEqual(continuity_energy(residual, [17, 11, 5, 4], 4), 3 * sign)

    def test_local_datum_and_storage(self):
        residual = local_continuity([1, 1], [2, 1], [(0, 1)], [-2], [0], [-1], 0.5)
        self.assertEqual(residual, [0, 0.5])
        for shift in (0, 1e6):
            self.assertEqual(
                continuity_energy(residual, [shift, shift + 12], shift + 2), 5
            )
        with self.assertRaises(ValueError):
            local_continuity([1, 1], [1, 1], [(0, 1)], [], [0], [0], 1)
        with self.assertRaises(ValueError):
            continuity_energy(residual, [1], 0)

    def test_gravity_power(self):
        # Equal counterflow speeds with unequal masses. Horizontal velocities
        # and a cell without this phase contribute no gravitational power.
        self.assertAlmostEqual(
            gravity_power([2, 3, 0], [5, 2, 6, 1, -2, 0, 0, 10, 0]), 19.62
        )
        with self.assertRaises(ValueError):
            gravity_power([1, 2], [1, 2, 3])

    def test_gravity_replacement(self):
        # A 2 kg parcel rises 0.25 m in half a second at 0.5 m/s.
        # Its mechanical energy loss equals the increase in potential.
        power = gravity_power([2], [0, 0.5, 0])
        self.assertAlmostEqual(work_step(0, 4.905, 0, power, 0.5), 0)
        # For steady throughflow of 1 kg/s up a 1 m column, account
        # for exported potential instead. Never add the two estimates.
        self.assertAlmostEqual(work_step(0, 0, 9.81, power, 0.5), 0)
        self.assertAlmostEqual(work_step(2, -1, 3, 4, 0.5), -0.5)

    def test_linear_temperature_profile(self):
        # dT/dy = 4 K/m with half a cell to each end and uniform k=2 W/(m K).
        # A phase covering 25% of 0.015 m² transports 0.03 W towards -y.
        for rows in (75, 150):
            for sign in (-1, 1):
                face = [300 + sign * 2 / rows] * 2
                power = patch_heat([300, 300], face, [0.1, 0.4], [2, 2], rows)
                self.assertAlmostEqual(power, sign * 0.03, places=12)
        self.assertEqual(patch_heat([301], [301], [1], [3], 75), 0)
        self.assertEqual(patch_heat([301], [300], [0], [3], 75), 0)

    def test_bad_patch(self):
        for alpha, kappa in ((1.1, 2), (0.1, -1), (0.1, float("nan"))):
            with self.assertRaises(ValueError):
                patch_heat([301], [300], [alpha], [kappa], 75)
        with self.assertRaises(ValueError):
            patch_heat([300, 301], [300], [1], [1], 75)

    def test_face_order(self):
        with TemporaryDirectory() as directory:
            case = Path(directory) / "column"
            mesh = case / "constant/polyMesh"
            mesh.mkdir(parents=True)
            (mesh / "boundary").write_text(
                "inlet { nFaces 25; startFace 0; } outlet { nFaces 25; startFace 25; }"
            )
            owners = [*range(25), *range(1850, 1875)]
            labels = "50\n(\n" + "\n".join(map(str, owners)) + "\n)"
            (mesh / "owner").write_text(labels)
            check_end_rows(case)
            (mesh / "owner").write_text(labels.replace("1850\n1851", "1851\n1850"))
            with self.assertRaises(ValueError):
                check_end_rows(case)

    def test_refined_step_count(self):
        self.assertEqual(step_count(Path("three-tight-15-fine-eighth")), 80)

    def test_signed_storage_and_export(self):
        # 0.5 s, 2 kg/s inflow, 1.25 kg gain, datum 40 J/kg.
        # Internal + kinetic change 18 J, gravity change 3 J, net export
        # -11 J. The remaining 10 J is exactly the datum times 0.25 kg.
        self.assertEqual(
            shifted_step((2, 50, 4), (3.25, 68, 7), (-2, -24, 2), 0.5, 40), 0
        )

    def test_invariant_under_enthalpy_shift(self):
        # Shift by +10 J/kg in storage, transported energy and datum alike.
        original = shifted_step((2, 40, 2), (1, 20, 1), (3, 45, 4), 0.5, 15)
        shifted = shifted_step((2, 60, 2), (1, 30, 1), (3, 75, 4), 0.5, 25)
        self.assertEqual(original, -4)
        self.assertEqual(shifted, original)

    def setUp(self):
        self.case = Path("three-tight-15-fine-quarter")
        self.phases = (".air", ".water", ".oil")
        self.log = "".join(
            f"Time = {step}\n"
            + "".join(
                f"PIMPLE: Iteration {i}\n"
                + "".join(
                    f"Solving for {name}, Initial residual = {1 / i}, "
                    "Final residual = 1e-10, No Iterations 2\n"
                    for name in ("p_rgh", "h.air", "h.water", "h.oil")
                )
                for i in range(1, 16)
            )
            for step in range(1, 41)
        )

    def test_last_pass_only(self):
        with contextlib.redirect_stdout(io.StringIO()):
            result = column_history(self.log, self.case, self.phases)
        self.assertEqual(result["h.oil"], [(1 / 15, 1e-10)] * 40)

    def test_pressure_tolerance_and_skipped_iterations(self):
        case = Path("three-tight-15-digits-pressure-fine-quarter")
        log = self.log.replace("1e-10", "1e-12")
        log = log.replace(
            "p_rgh, Initial residual = 1.0, Final residual = 1e-12, No Iterations 2",
            "p_rgh, Initial residual = 1e-12, Final residual = 1e-12, No Iterations 0",
        )
        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            column_history(log, case, self.phases)
        self.assertIn("iterations=1120 zero iterations=40/600", output.getvalue())
        self.assertIn("last pass zero iterations=0/40", output.getvalue())
        for bad in (
            log.replace("1e-12", "nan", 1),
            log.replace("Final residual = 1e-12", "Final residual = 1e-10", 1),
            log.replace("p_rgh", "p", 1),
        ):
            with self.assertRaises(ValueError):
                column_history(bad, case, self.phases)

    def test_incomplete_or_corrupt_history(self):
        for old, new in (
            ("Iteration 15", "Iteration 14"),
            ("Time = 2\n", ""),
            ("h.oil, Initial residual = 0.066", "h.air, Initial residual = 0.066"),
            ("0.06666666666666667", "nan"),
        ):
            with self.subTest(old=old), self.assertRaises(ValueError):
                column_history(self.log.replace(old, new, 1), self.case, self.phases)


if __name__ == "__main__":
    unittest.main()
