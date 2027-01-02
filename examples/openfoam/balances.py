"""Control-volume diagnostics for the fixed Foundation 13 example meshes."""

import math
import re
import sys
from pathlib import Path
from typing import NamedTuple

from check_fields import check, column_mesh, field, step_count
from lid import cell_volumes, wall_inputs


def table(path, key):
    """Independently interpolate the example's 46 x 46 p-major SI grid."""
    block = path.read_text().split(f"\n        {key}\n")[1].split(";", 3)
    if "low (50000.0 280.0)" not in block[0] or "high (500000.0 325.0)" not in block[1]:
        raise ValueError("Unexpected grid")
    data = list(map(float, re.findall(r"[^()\s]+", block[2].split("values 46 46")[1])))
    if len(data) != 46**2 or not all(map(math.isfinite, data)):
        raise ValueError(f"Invalid {key} matrix")

    def interpolate(p, t):
        x, y = (p - 50000) / 10000, t - 280
        if not (0 <= x < 45 and 0 <= y < 45):
            raise ValueError("Outside material table")
        i, j = int(x), int(y)
        a, b = x - i, y - j
        k = i * 46 + j
        return (1 - a) * ((1 - b) * data[k] + b * data[k + 1]) + a * (
            (1 - b) * data[k + 46] + b * data[k + 47]
        )

    return interpolate


def gravity_power(mass, velocity):
    """Power supplied by gravity [W] at a saved column state, y positive up."""
    # Local derivation: sum F dot U with F = m (0, -9.81, 0) in newtons.
    return -9.81 * math.fsum(
        m * uy for m, uy in zip(mass, velocity[1::3], strict=True)
    )


def work_step(residual, storage, export, power, dt):
    """Replace gravitational storage [J] and export [W] by body work [W]."""
    # Positive work supplies energy, so subtract it from the balance.
    return residual - storage - dt * (export + power)


def check_wall_flux(rates, dt, mass):
    """Reject leakage above one representable increment of phase inventory."""
    # A solver can write tiny nonzero wall fluxes even for fixed zero U.
    # Integrate absolute rates [kg/s] so opposite leaks cannot cancel.
    leaked = dt * math.fsum(map(abs, rates))
    if not leaked <= math.ulp(mass):
        raise ValueError(f"Sealed wall leakage {leaked} kg exceeds phase mass precision")


def local_continuity(before, after, faces, rates, inlet, outlet, dt):
    """Euler phase mass residual [kg] in each cell of this sealed-side column."""
    residual = [b - a for a, b in zip(before, after, strict=True)]
    for (owner, neighbour), rate in zip(faces, rates, strict=True):
        # Internal alphaRhoPhi is positive out of the owner. Both end
        # patches use outward normals and the row order checked below.
        residual[owner] += dt * rate
        residual[neighbour] -= dt * rate
    offset = len(residual) - len(outlet)
    for i, (bottom, top) in enumerate(zip(inlet, outlet, strict=True)):
        residual[i] += dt * bottom
        residual[offset + i] += dt * top
    return residual


def continuity_energy(residual, specific, h0):
    """Estimate the term subtracted in Foundation 13 heEqn, in joules."""
    # ThermalPhaseModel.C lines 130-143, build 18870c24d21c:
    # -Sp(contErr,h) - contErr*K. Use the same datum as shifted_step.
    # Saved h + K and mass fluxes can differ from matrix assembly states.
    return math.fsum(
        dm * (hk - h0) for dm, hk in zip(residual, specific, strict=True)
    )


def shifted_sum(weights, enthalpy, kinetic, h0):
    """Sum advected energy [J or W] with masses [kg] or outward rates [kg/s]."""
    # Shift before adding kinetic energy. Rounding h + K at the original
    # water datum can lose all of K even before summing over the mesh.
    return math.fsum(
        w * ((h - h0) + k)
        for w, h, k in zip(weights, enthalpy, kinetic, strict=True)
    )


class Inventory(NamedTuple):
    """Integrated state plus the local values used in the phase energy equation."""

    mass: float
    energy: float
    potential: float
    power: float
    cell_mass: list[float]
    enthalpy_plus_kinetic: list[float]
    shifted_energy: float


def inventory(folder, phase, count, density, enthalpy, h0):
    """Integrate mass and sensible internal plus kinetic energy, u = hs - p/rho."""
    p = field(folder, "p", count, verbose=False)
    t = field(folder, "T" + phase, count, verbose=False)
    u = field(folder, "U" + phase, count, 3, verbose=False)
    alpha = (
        field(folder, "alpha" + phase, count, verbose=False) if phase else [1.0] * count
    )
    # blockMeshDict dimensions in metres, one layer through the depth.
    if folder.parent.name.startswith("lid"):
        volumes = cell_volumes(folder.parent)
    else:
        volumes = [(0.015 if phase else 0.0001) / count] * count
    rho = list(map(density, p, t))
    if not phase and folder.name != "0":
        actual = field(folder, "rho", count, verbose=False)
        mismatch = max(abs(a / b - 1) for a, b in zip(actual, rho, strict=True))
        print(f"Maximum relative solver density mismatch {mismatch:.6g}")
        if mismatch > 1e-5:
            raise ValueError("Solver and independent density lookup disagree")
    mass = [v * a * r for v, a, r in zip(volumes, alpha, rho, strict=True)]
    sensible = list(map(enthalpy, p, t))
    kinetic = [
        0.5 * sum(v * v for v in u[3 * i : 3 * i + 3]) for i in range(count)
    ]
    # Keep the original summation order for the raw inventory audit.
    energy = math.fsum(
        m * (sensible[i] - p[i] / rho[i] + kinetic[i]) for i, m in enumerate(mass)
    )
    specific = [h + k for h, k in zip(sensible, kinetic, strict=True)]
    potential = 0.0
    if phase:
        # constant/g points down. In blockMesh order x varies fastest.
        # The inlet is the zero of height and the outlet is at 1 m.
        nx, ny = column_mesh(folder.parent)
        potential = 9.81 * math.fsum(
            m * ((i // nx + 0.5) / ny) for i, m in enumerate(mass)
        )
    power = gravity_power(mass, u) if phase else 0.0
    # m * p/rho = alpha * V * p. Keep this term independent of the
    # enthalpy datum and avoid dividing by a phase mass at low holdup.
    pressure_volume = math.fsum(
        a * v * pressure for a, v, pressure in zip(alpha, volumes, p, strict=True)
    )
    shifted = shifted_sum(mass, sensible, kinetic, h0) - pressure_volume
    return Inventory(math.fsum(mass), energy, potential, power, mass, specific, shifted)


def inlet_error(phase, rates, pressure, temperature, velocity, density):
    """Check the signed mass rate of each inlet face against the tutorial inputs."""
    if phase != ".air":
        # The liquids have finite inlet fractions but zero normal speed.
        if any(rates) or any(velocity[1::3]):
            raise ValueError(f"Flow through stationary {phase} inlet")
        return 0.0, 0.0

    # Outward normal is -y. Prescribed alpha=0.5 and Uy=0.1 m/s over
    # 0.15 x 0.1 m². Use the prescribed values, independent of alphaRhoPhi.
    volume_rate = -0.5 * 0.1 * 0.15 * 0.1 / len(rates)
    # Low-pressure check: rho = p M / (R T). M in kg/mol from the 79:21
    # nitrogen/oxygen fixture. R = N_A k_B (BIPM SI Brochure, section 2.2).
    molar_mass = 0.028850455
    gas_constant = 6.02214076e23 * 1.380649e-23
    lookup = ideal = 0.0
    for i, rate in enumerate(rates):
        if velocity[3 * i + 1] != 0.1 or temperature[i] != 300:
            raise ValueError("Unexpected air inlet state")
        p = pressure[i]
        expected = volume_rate * density(p, 300)
        dilute = volume_rate * p * molar_mass / (gas_constant * 300)
        lookup = max(lookup, abs(rate / expected - 1))
        ideal = max(ideal, abs(rate / dilute - 1))
    # Regression limits for this near-atmospheric fixture only. The saved
    # flux can precede the final pressure correction, and SRK is nonideal.
    if lookup > 0.001 or ideal > 0.005:
        raise ValueError(f"Air inlet mismatch: table={lookup}, ideal={ideal}")
    return lookup, ideal


def flux(folder, phase, enthalpy, density, h0):
    """Sum signed mass and advective energy rates through the end patches."""
    faces, _ = column_mesh(folder.parent)
    mass = energy = potential = shifted = 0.0
    ends = []
    for patch in ("inlet", "outlet"):
        rates = field(folder, "alphaRhoPhi" + phase, faces, 1, patch, False)
        p = field(folder, "p", faces, 1, patch, False)
        t = field(folder, "T" + phase, faces, 1, patch, False)
        u = field(folder, "U" + phase, faces, 3, patch, False)
        ends.append(rates)
        mass += math.fsum(rates)
        if patch == "inlet":
            lookup, ideal = inlet_error(phase, rates, p, t, u, density)
        if patch == "outlet":
            potential = 9.81 * math.fsum(rates)
        sensible = list(map(enthalpy, p, t))
        kinetic = [0.5 * sum(v * v for v in u[3 * i : 3 * i + 3]) for i in range(faces)]
        energy += shifted_sum(rates, sensible, kinetic, 0.0)
        shifted += shifted_sum(rates, sensible, kinetic, h0)
    return mass, energy, potential, lookup, ideal, ends, shifted


def shifted_step(before, after, rates, dt, h0):
    """Apply the same phase datum to storage and outward flux in one Euler step."""
    m0, e0, g0 = before[:3]
    m1, e1, g1 = after[:3]
    mass, energy, potential = rates[:3]
    return (
        (e1 - e0) + (g1 - g0) + dt * (energy + potential) - h0 * (m1 - m0 + dt * mass)
    )


def patch_heat(cell, face, alpha, conductivity, rows):
    """Inward Fourier power [W] for one end of this orthogonal 1 m column."""
    # Fourier's law with the outward derivative (Tface - Towner)/(dy/2).
    # Both ends have area 0.15 x 0.1 m². Positive power heats the fluid.
    area = 0.15 * 0.1 / len(face)
    terms = []
    for tc, tf, a, k in zip(cell, face, alpha, conductivity, strict=True):
        if not (0 <= a <= 1 and math.isfinite(k) and k > 0):
            raise ValueError("Invalid boundary fraction or conductivity")
        terms.append(a * k * (tf - tc))
    return math.fsum(terms) * area * 2 * rows


def column_faces(mesh, nx, ny):
    """Read face orientation and cell-centre rise in row units."""
    def labels(name):
        data = (mesh / name).read_text().split("\n(\n", 1)[1].split(")", 1)[0]
        return list(map(int, data.split()))

    owner, neighbour = labels("owner"), labels("neighbour")
    if len(neighbour) != nx * (ny - 1) + ny * (nx - 1):
        raise ValueError("Unexpected internal face count")
    weights = []
    for a, b in zip(owner[:len(neighbour)], neighbour, strict=True):
        dx, dy = b % nx - a % nx, b // nx - a // nx
        if min(a, b) < 0 or max(a, b) >= nx * ny or abs(dx) + abs(dy) != 1:
            raise ValueError("Unexpected column connectivity")
        weights.append(dy)
    return list(zip(owner[:len(neighbour)], neighbour, strict=True)), weights


def face_power(weights, rates, inlet, outlet, rows):
    """Potential gain rate [W] from transport between adjacent cell centres."""
    # Weight cell continuity by g*y. Internal flux F from a to b then
    # contributes g*(yb-ya)*F to the gain. For outward patch rates the
    # centre-to-face rise is -dy/2 at the inlet and +dy/2 at the outlet.
    internal = math.fsum(w * r for w, r in zip(weights, rates, strict=True))
    return 9.81 * (internal + 0.5 * (outlet - inlet)) / rows


def check_end_rows(case):
    """Require the saved face order used by the two half-cell gradients."""
    mesh = case / "constant/polyMesh"
    boundary = (mesh / "boundary").read_text()
    labels = (mesh / "owner").read_text().split("\n(\n", 1)[1].split(")", 1)[0]
    owner = list(map(int, labels.split()))
    nx, ny = column_mesh(case)
    for name, row in (("inlet", 0), ("outlet", ny - 1)):
        block = re.search(rf"\b{name}\s*\{{([^}}]+)\}}", boundary)[1]
        start = int(re.search(r"startFace\s+(\d+);", block)[1])
        count = int(re.search(r"nFaces\s+(\d+);", block)[1])
        if owner[start : start + count] != list(range(row * nx, (row + 1) * nx)):
            raise ValueError(f"Unexpected {name} face order")


def end_heat(folder, phase, kappa):
    """Estimate inlet and outlet heat from saved fields, including reverse flow."""
    nx, ny = column_mesh(folder.parent)
    temp = field(folder, "T" + phase, nx * ny, verbose=False)
    # In these single-block meshes polyMesh/owner lists the bottom and
    # top rows in increasing x. Side walls have zero normal T gradient.
    power = []
    for patch, owners in (("inlet", temp[:nx]), ("outlet", temp[-nx:])):
        pressure = field(folder, "p", nx, 1, patch, False)
        face = field(folder, "T" + phase, nx, 1, patch, False)
        alpha = field(folder, "alpha" + phase, nx, 1, patch, False)
        power.append(patch_heat(owners, face, alpha, map(kappa, pressure, face), ny))
    return power


def audit(case):
    """Use every Euler step for open boundaries. Never extrapolate one final rate."""
    phases, count, history = check(case)
    energy_change = gravity = datum = startup = 0.0
    steps = step_count(case)
    dt = 0.001 / steps
    if phases[0]:
        check_end_rows(case)
    end_energy = [0.0] * steps
    # Reserve the more expensive full inventory history for the tight
    # coupling study. All column runs retain the endpoint comparison.
    trace = "tight" in case.name.split("-") and bool(phases[0])
    residuals = [0.0] * steps
    work_residuals = [0.0] * steps
    continuity = [0.0] * steps
    local_energy = [0.0] * steps
    direct_work = [0.0] * steps
    if trace:
        nx, ny = column_mesh(case)
        faces, weights = column_faces(case / "constant/polyMesh", nx, ny)
    for phase in phases:
        path = case / "constant" / ("physicalProperties" + phase)
        rho, hs = table(path, "rho"), table(path, "hs")
        h0 = 0.0
        if phase:
            initial_t = field(case / "0", "T" + phase, count, verbose=False)
            h0 = hs(100000, initial_t[0])
        previous = inventory(case / "0", phase, count, rho, hs, h0)
        m0, e0, g0 = previous[:3]
        m1, e1, g1 = inventory(case / "0.001", phase, count, rho, hs, h0)[:3]
        dm, de = m1 - m0, e1 - e0
        print(
            f"{case.name}{phase} initial kg={m0:.12g} delta kg={dm:.9g} delta J={de:.9g}"
        )
        if phase:
            times = [case / f"{i * dt:g}" for i in range(1, steps + 1)]
            rates = [flux(folder, phase, hs, rho, h0) for folder in times]
            if phase == ".air":
                print(
                    f"Peak inlet relative errors: table={max(r[3] for r in rates):.8g} "
                    f"ideal={max(r[4] for r in rates):.8g}"
                )
            first_state = inventory(times[0], phase, count, rho, hs, h0)
            first = first_state[0] - m0 + dt * rates[0][0]
            print(f"First step mass residual / initial mass = {first / m0:.8g}")
            dm += dt * math.fsum(r[0] for r in rates)
            de += dt * math.fsum(r[1] for r in rates)
            gravity += g1 - g0 + dt * math.fsum(r[2] for r in rates)
            # Subtracting a constant h0 from stored and transported energy
            # changes the residual by -h0 times the signed mass error.
            datum += h0 * dm
            startup += shifted_step(previous, first_state, rates[0], dt, h0)
            kappa = table(path, "kappa")
            powers = [end_heat(folder, phase, kappa) for folder in times]
            inlet, outlet = zip(*powers, strict=True)
            print(
                f"{phase} Fourier input [J] inlet={dt * math.fsum(inlet):.9g} "
                f"outlet={dt * math.fsum(outlet):.9g}"
            )
            for i, pair in enumerate(powers):
                end_energy[i] += dt * math.fsum(pair)
                if trace:
                    state = (
                        first_state
                        if i == 0
                        else inventory(times[i], phase, count, rho, hs, h0)
                    )
                    step = shifted_step(previous, state, rates[i], dt, h0)
                    residuals[i] += step
                    work_residuals[i] += work_step(
                        step, state[2] - previous[2], rates[i][2], state[3], dt
                    )
                    # Same work balance with the phase datum removed before
                    # integration. Keep the original calculation as a control.
                    direct_work[i] += (
                        state.shifted_energy - previous.shifted_energy
                        + dt * (rates[i][6] - state.power)
                    )
                    # Isolate the height-weighted continuity residual from
                    # the difference between face and cell transport.
                    internal = field(
                        times[i], "alphaRhoPhi" + phase, len(weights), verbose=False
                    )
                    outlet_rate = rates[i][2] / 9.81
                    gain = face_power(
                        weights, internal, rates[i][0] - outlet_rate, outlet_rate, ny
                    )
                    expected = state.potential - previous.potential + dt * (rates[i][2] - gain)
                    continuity[i] += expected
                    walls = field(times[i], "alphaRhoPhi" + phase, 2 * ny, 1, "walls", False)
                    check_wall_flux(walls, dt, state.mass)
                    cells = local_continuity(
                        previous.cell_mass, state.cell_mass, faces, internal, *rates[i][5], dt
                    )
                    # Check both the global sum and the independent height
                    # moment. Allow roundoff on inventories of order 10 kg.
                    total = state.mass - previous.mass + dt * rates[i][0]
                    moment = 9.81 * math.fsum(
                        dm * ((j // nx + 0.5) / ny) for j, dm in enumerate(cells)
                    )
                    if abs(math.fsum(cells) - total) > 1e-12 or abs(moment - expected) > 1e-11:
                        raise ValueError("Local and integrated continuity disagree")
                    local_energy[i] += continuity_energy(cells, state.enthalpy_plus_kinetic, h0)
                    previous = state
        print(f"Signed mass residual / initial mass = {dm / m0:.8g}")
        if not phase and abs(dm / m0) > 1e-6:
            raise ValueError("Closed cavity mass drift exceeds 1 ppm")
        energy_change += de
    print(f"Energy change plus net advective export [J] = {energy_change:.9g}")

    if case.name.startswith("lid"):
        heat, work, model_heat, model_work = wall_inputs(case, table)
        if model_heat is not None:
            # Foundation 13 fluid/thermophysicalPredictor.C includes divq
            # but no explicit viscous stress power in the energy predictor.
            residual = energy_change - model_heat
            print(f"Storage minus native heat [J] = {residual:.10g}")
            print(
                f"Storage minus native heat and work [J] = {residual - model_work:.10g}"
            )
        print(f"Storage minus heating [J] = {energy_change - heat:.9g}")
        print(
            f"Storage minus heating and lid work [J] = {energy_change - heat - work:.9g}"
        )
    if phases[0]:
        # Subtract only after summing phases. Interphase heat and work
        # need not cancel in any one phase taken separately.
        shifted = energy_change + gravity - datum
        later = shifted - startup
        print(f"Total Fourier input [J] = {math.fsum(end_energy):.10g}")
        print(
            f"Shifted minus Fourier input [J] = {shifted - math.fsum(end_energy):.10g}"
        )
        if trace:
            # Check telescoping independently of the size of the imbalance.
            # Allow 0.1 microjoule for summation of MJ-scale inventories.
            if abs(math.fsum(residuals) - shifted) > 1e-7:
                raise ValueError("Step and endpoint balances disagree")
            errors = [r - q for r, q in zip(residuals, end_energy, strict=True)]
            # Use identical phase sums, datum and end heat for both forms.
            work_errors = [
                r - q for r, q in zip(work_residuals, end_energy, strict=True)
            ]
            differences = [
                a - b for a, b in zip(errors, work_errors, strict=True)
            ]
            print(
                f"Gravity storage plus export minus work-form term [J] = "
                f"{math.fsum(differences):.9g} absolute sum [J] = "
                f"{math.fsum(map(abs, differences)):.9g}"
            )
            print(
                f"Body work form after Fourier correction: signed [J] = "
                f"{math.fsum(work_errors):.9g} absolute sum [J] = "
                f"{math.fsum(map(abs, work_errors)):.9g}"
            )
            transport = [
                d - c for d, c in zip(differences, continuity, strict=True)
            ]
            for label, terms in (
                ("Height-weighted continuity", continuity),
                ("Face minus cell transport", transport),
            ):
                print(
                    f"{label} [J] = {math.fsum(terms):.9g} "
                    f"absolute sum [J] = {math.fsum(map(abs, terms)):.9g}"
                )
            adjusted = [
                r - c for r, c in zip(work_errors, local_energy, strict=True)
            ]
            direct = [
                w - q - c for w, q, c in zip(direct_work, end_energy, local_energy, strict=True)
            ]
            # Reuse the endpoint tolerance for two algebraically equivalent
            # paths. Compare every step so that opposite errors cannot hide.
            rounding = max(abs(a - b) for a, b in zip(adjusted, direct, strict=True))
            if not rounding <= 1e-7:
                raise ValueError("Early and late datum shifts disagree")
            peak_direct = max(range(steps), key=lambda i: abs(direct[i]))
            print(
                f"Early shift work less local term [J] = {math.fsum(direct):.9g} "
                f"absolute sum [J] = {math.fsum(map(abs, direct)):.9g} "
                f"peak [J] = {direct[peak_direct]:.9g} at t [s] = {(peak_direct + 1) * dt:g} "
                f"max shift difference [J] = {rounding:.9g}"
            )
            worst = max(range(steps), key=lambda i: abs(adjusted[i]))
            incoming, outgoing = history["h.air"][worst]
            print(
                f"Local continuity energy [J] = {math.fsum(local_energy):.9g} "
                f"absolute sum [J] = {math.fsum(map(abs, local_energy)):.9g}"
            )
            print(
                f"Work less local term [J] = {math.fsum(adjusted):.9g} "
                f"absolute sum [J] = {math.fsum(map(abs, adjusted)):.9g} "
                f"peak [J] = {adjusted[worst]:.9g} at t [s] = {(worst + 1) * dt:g} "
                f"h.air incoming={incoming:.8g} outgoing={outgoing:.8g}"
            )
            peak = max(range(steps), key=lambda i: abs(errors[i]))
            print(
                f"After Fourier correction: absolute sum [J] = {math.fsum(map(abs, errors)):.9g} "
                f"peak [J] = {errors[peak]:.9g} at t [s] = {(peak + 1) * dt:g}"
            )
        print(f"Shifted first step [J] = {startup:.10g}")
        print(f"Shifted remaining steps [J] = {later:.10g}")
        print(f"Potential energy change plus export [J] = {gravity:.9g}")
        print(f"Mass residual times initial enthalpy [J] = {datum:.9g}")
        print(
            f"Re-referenced balance including gravity [J] = {energy_change + gravity - datum:.9g}"
        )


if __name__ == "__main__":
    audit(Path(sys.argv[1]))
