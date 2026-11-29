"""Fit NeqSim component-database parameters for refrigerants to CoolProp reference equations.

Usage: python3 devtools/fit_refrigerant_parameters.py [--write]

Without --write the script prints the fitted parameters and their accuracy. With --write it adds or
replaces the refrigerant rows in src/main/resources/data/COMP.csv, updates the Mathias-Copeman
parameters of propene and ethylene, and writes the reference points used by RefrigerantDatabaseTest.

CoolProp is not part of the locked devtools environment. Install it in a scratch environment
(pip install CoolProp); this script was run with CoolProp 8.1.0.

Fitted per component:
  critical constants, acentric factor, molar mass, normal boiling point, critical volume
  ideal-gas heat capacity, fourth-order polynomial in J/(mol K)
  Mathias-Copeman parameters for SRK (MC1..3) and Peng-Robinson (MCPR1..3), to saturation pressure
  heat of vaporisation (DIPPR 106), saturated-liquid viscosity and thermal conductivity, parachor
The blends R410A, R404A and R507A are CoolProp pseudo-pure fluids; their saturation pressure is the
mean of the bubble and dew pressure.
"""

import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np

R = 8.314462618
ROOT = Path(__file__).resolve().parents[1]
COMP = ROOT / "src/main/resources/data/COMP.csv"
NAMES = ROOT / "src/main/resources/neqsim_component_names.txt"
REFERENCE = ROOT / "src/test/resources/neqsim/process/equipment/refrigeration/refrigerant_reference_points.csv"

# name, CoolProp name, formula, dipole moment in debye (REFPROP values), CAS for pseudo-pure blends
NEW_COMPONENTS = [
    ("R22", "R22", "CHClF2", 1.458, None),
    ("R32", "R32", "CH2F2", 1.978, None),
    ("R125", "R125", "C2HF5", 1.563, None),
    ("R143a", "R143a", "C2H3F3", 2.340, None),
    ("R152a", "R152A", "C2H4F2", 2.262, None),
    ("R23", "R23", "CHF3", 1.649, None),
    ("R1234yf", "R1234yf", "C3H2F4", 2.48, None),
    ("R1234ze(E)", "R1234ze(E)", "C3H2F4", 1.27, None),
    ("R245fa", "R245fa", "C3H3F5", 1.549, None),
    ("R1233zd(E)", "R1233zd(E)", "C3H2ClF3", 1.44, None),
    ("R410A", "R410A", "R32/R125", 0.0, ""),
    ("R404A", "R404A", "R125/R143a/R134a", 0.0, ""),
    ("R507A", "R507A", "R125/R143a", 0.0, ""),
]
EXISTING_COMPONENTS = [
    ("R134a", "R134a", "C2H2F4", 2.058, None),
    ("R12", "R12", "CCl2F2", 0.510, None),
]
MATHIAS_COPEMAN_ONLY = [("propene", "Propylene"), ("ethylene", "Ethylene")]


def cubic_roots(a_red, b_red, eos):
    """Return the real compressibility roots above the co-volume."""
    if eos == "PR":
        coefficients = [1, -(1 - b_red), a_red - 3 * b_red * b_red - 2 * b_red,
                        -(a_red * b_red - b_red * b_red - b_red ** 3)]
    else:
        coefficients = [1, -1, a_red - b_red - b_red * b_red, -a_red * b_red]
    return sorted(x.real for x in np.roots(coefficients) if abs(x.imag) < 1e-9 and x.real > b_red)


def ln_phi(z, a_red, b_red, eos):
    """Return the logarithm of the fugacity coefficient of a pure cubic fluid."""
    if eos == "PR":
        s2 = math.sqrt(2)
        return (z - 1 - math.log(z - b_red)
                - a_red / (2 * s2 * b_red) * math.log((z + (1 + s2) * b_red) / (z + (1 - s2) * b_red)))
    return z - 1 - math.log(z - b_red) - a_red / b_red * math.log(1 + b_red / z)


def cubic_psat(temperature, alpha, tc, pc, eos, guess):
    """Return the saturation pressure in Pa of a pure cubic fluid."""
    omega_a, omega_b = (0.45724, 0.07780) if eos == "PR" else (0.42748, 0.08664)
    a = omega_a * R * R * tc * tc / pc * alpha
    b = omega_b * R * tc / pc
    p = guess
    for _ in range(2000):
        a_red = a * p / (R * temperature) ** 2
        b_red = b * p / (R * temperature)
        roots = cubic_roots(a_red, b_red, eos)
        if len(roots) < 2:
            p *= 0.9 if roots[0] < 3 * b_red + 0.05 else 1.1
            continue
        new = p * math.exp(ln_phi(roots[0], a_red, b_red, eos) - ln_phi(roots[-1], a_red, b_red, eos))
        if abs(new / p - 1) < 1e-12:
            return new
        p = new
    raise RuntimeError("saturation pressure did not converge")


def alpha_for(temperature, pref, tc, pc, eos):
    """Return the alpha value that reproduces a reference saturation pressure."""
    low, high = temperature / tc * 1.0005, 3.5
    for _ in range(60):
        mid = 0.5 * (low + high)
        if cubic_psat(temperature, mid, tc, pc, eos, pref) > pref:
            low = mid
        else:
            high = mid
    return 0.5 * (low + high)


def fit_mathias_copeman(data, tc, pc, eos):
    """Fit three Mathias-Copeman parameters; return them and the largest pressure error in percent."""
    x_rows, y = [], []
    for temperature, pressure in data:
        x = 1 - math.sqrt(temperature / tc)
        x_rows.append([x, x * x, x ** 3])
        y.append(math.sqrt(alpha_for(temperature, pressure, tc, pc, eos)) - 1)
    c = np.linalg.lstsq(np.array(x_rows), np.array(y), rcond=None)[0]
    worst = 0.0
    for temperature, pressure in data:
        x = 1 - math.sqrt(temperature / tc)
        alpha = (1 + c[0] * x + c[1] * x * x + c[2] * x ** 3) ** 2
        worst = max(worst, abs(100 * (cubic_psat(temperature, alpha, tc, pc, eos, pressure) / pressure - 1)))
    return [float(v) for v in c], worst


def saturation_pressure(cp, fluid, temperature):
    """Return the saturation pressure in Pa; the bubble and dew mean for a pseudo-pure blend."""
    return 0.5 * (cp.PropsSI("P", "T", temperature, "Q", 0, fluid) + cp.PropsSI("P", "T", temperature, "Q", 1, fluid))


def fit_component(cp, fluid):
    """Return a dictionary of constants and fitted parameters for one CoolProp fluid."""
    tc = cp.PropsSI("Tcrit", fluid)
    pc = cp.PropsSI("pcrit", fluid)
    molar_mass = cp.PropsSI("M", fluid) * 1000.0
    t_min = max(cp.PropsSI("Tmin", fluid), cp.PropsSI("Ttriple", fluid)) + 0.5
    boil = 0.5 * (cp.PropsSI("T", "P", 101325, "Q", 0, fluid) + cp.PropsSI("T", "P", 101325, "Q", 1, fluid))
    result = {"tc": tc, "pc": pc, "acentric": cp.PropsSI("acentric", fluid), "molarMass": molar_mass,
              "boil": boil, "critVol": molar_mass / cp.PropsSI("rhocrit", fluid) * 1000.0, "tMin": t_min}

    # The ideal-gas part of the reference equations evaluates above the stated upper limit of the full equation;
    # fitting to 700 K keeps the polynomial well behaved at compressor discharge temperatures.
    temps = np.arange(max(t_min, 150.0), 700.1, 10.0)
    cp0 = np.array([cp.PropsSI("CP0MOLAR", "T", t, "P", 101325, fluid) for t in temps])
    basis = np.vstack([temps ** n for n in range(5)]).T
    coefficients = np.linalg.lstsq(basis, cp0, rcond=None)[0]
    result["cp"] = [float(v) for v in coefficients]
    result["cpError"] = float(np.max(np.abs(basis @ coefficients / cp0 - 1)) * 100)
    result["cpRange"] = (float(temps[0]), float(temps[-1]))

    sat_temps = np.linspace(max(t_min, 0.5 * tc), 0.97 * tc, 36)
    data = [(float(t), saturation_pressure(cp, fluid, t)) for t in sat_temps]
    result["mcRange"] = (data[0][0], data[-1][0])
    for eos in ("SRK", "PR"):
        result["mc" + eos], result["mcError" + eos] = fit_mathias_copeman(data, tc, pc, eos)

    liquid_temps = np.linspace(max(t_min, 0.45 * tc), 0.93 * tc, 30)
    latent = np.array([(cp.PropsSI("HMOLAR", "T", t, "Q", 1, fluid) - cp.PropsSI("HMOLAR", "T", t, "Q", 0, fluid))
                       * 1000.0 for t in liquid_temps])
    tr = liquid_temps / tc
    basis = np.vstack([np.ones_like(tr), np.log(1 - tr), tr * np.log(1 - tr), tr * tr * np.log(1 - tr)]).T
    c = np.linalg.lstsq(basis, np.log(latent), rcond=None)[0]
    result["hvap"] = [math.exp(c[0]), float(c[1]), float(c[2]), float(c[3]), 0.0]

    viscosity = np.array([cp.PropsSI("V", "T", t, "Q", 0, fluid) * 1000.0 for t in liquid_temps])
    basis = np.vstack([np.ones_like(liquid_temps), 1 / liquid_temps, liquid_temps, liquid_temps ** 2]).T
    result["liqVisc"] = [float(v) for v in np.linalg.lstsq(basis, np.log(viscosity), rcond=None)[0]]
    conductivity = np.array([cp.PropsSI("L", "T", t, "Q", 0, fluid) for t in liquid_temps])
    basis = np.vstack([liquid_temps ** n for n in range(3)]).T
    result["liqCond"] = [float(v) for v in np.linalg.lstsq(basis, conductivity, rcond=None)[0]]

    rho_liquid = cp.PropsSI("D", "T", boil, "Q", 0, fluid) / 1000.0
    rho_vapor = cp.PropsSI("D", "T", boil, "Q", 1, fluid) / 1000.0
    try:
        tension = cp.PropsSI("I", "T", boil, "Q", 0, fluid) * 1000.0
    except ValueError:
        # Brock and Bird corresponding-states estimate, in mN/m with pressure in bar
        tbr = boil / tc
        q = 0.1196 * (1 + tbr * math.log(pc / 101325.0) / (1 - tbr)) - 0.279
        tension = (pc / 1e5) ** (2 / 3) * tc ** (1 / 3) * q * (1 - tbr) ** (11 / 9)
    result["liqDens"] = rho_liquid
    result["parachor"] = tension ** 0.25 * molar_mass / (rho_liquid - rho_vapor)
    result["tripleT"] = t_min - 0.5
    result["tripleP"] = saturation_pressure(cp, fluid, t_min) / 1e5
    result["tripleDensity"] = cp.PropsSI("D", "T", t_min, "Q", 0, fluid)
    return result


def reference_points(cp, name, fluid, fitted):
    """Return saturation pressure, latent heat and vapour density at three temperatures."""
    rows = []
    for reduced in (0.62, 0.75, 0.88):
        t = max(reduced * fitted["tc"], fitted["tMin"] + 5.0)
        latent = cp.PropsSI("H", "T", t, "Q", 1, fluid) - cp.PropsSI("H", "T", t, "Q", 0, fluid)
        rows.append([name, f"{t:.3f}", f"{saturation_pressure(cp, fluid, t) / 1e5:.6g}", f"{latent / 1000.0:.6g}",
                     f"{cp.PropsSI('D', 'T', t, 'Q', 1, fluid):.6g}",
                     f"{cp.PropsSI('CP0MOLAR', 'T', 300.0, 'P', 101325, fluid):.6g}"])
    return rows


def number(value):
    """Format a fitted number for the database."""
    return f"{value:.8g}"


def build_row(header, template, name, formula, dipole, cas, inchi, fitted, keep):
    """Return a database row for a refrigerant, starting from a template row."""
    row = dict(zip(header, template))
    zero = ["Href", "ANTOINEA", "ANTOINEB", "ANTOINEC", "ANTOINED", "ANTOINEE", "VISCFACT", "RACKETZ",
            "volcorrSRK_T", "SphericalCoreRadius", "GIBBSENERGYOFFORMATION", "DIELECTRICPARAMETER2",
            "DIELECTRICPARAMETER3", "DIELECTRICPARAMETER4", "DIELECTRICPARAMETER5", "HenryCoef1", "HenryCoef2",
            "HenryCoef3", "HenryCoef4", "SCHWARTZENTRUBER1", "SCHWARTZENTRUBER2", "SCHWARTZENTRUBER3",
            "ENTHALPYOFFORMATION", "ABSOLUTEENTROPY", "TwuCoon1", "TwuCoon2", "TwuCoon3", "racketZCPA",
            "volcorrCPA_T", "associationboundingvolume_SRK", "associationenergy", "aCPA_SRK", "bCPA_SRK",
            "mCPA_SRK", "aCPA_PR", "bCPA_PR", "mCPA_PR", "associationboundingvolume_PR", "ANTOINESolidA",
            "ANTOINESolidB", "ANTOINESolidC", "Hsub", "criticalViscosity", "HydrateA1Small", "HydrateB1Small",
            "HydrateA1Large", "HydrateB1Large", "HydrateA2Small", "HydrateB2Small", "HydrateA2Large",
            "HydrateB2Large", "mSAFT", "sigmaSAFT", "epsikSAFT", "LJDIAMETERHYDRATE", "LJEPSHYDRATE",
            "SphericalCoreRadiusHYDRATE", "B2_largeGF", "A1_smallGF", "B1_smallGF", "A1_largeGF", "B1_largeGF",
            "A2_smallGF", "B2_smallGF", "A2_largeGF"]
    for column in zero:
        row[column] = "0.0"
    row.update({
        "NAME": name, "CASnumber": cas, "COMPTYPE": "inert", "FORMULA": formula,
        "MOLARMASS": number(fitted["molarMass"]), "LIQDENS": number(fitted["liqDens"]),
        "TC": number(fitted["tc"] - 273.15), "PC": number(fitted["pc"] / 1e5),
        "ACSFACT": number(fitted["acentric"]), "NORMBOIL": number(fitted["boil"] - 273.15),
        "MWAVG": number(fitted["molarMass"]), "CRITVOL": number(fitted["critVol"]), "PVMODEL": "Classic",
        "AntoineVapPresLiqType": "none", "DIPOLEMOMENT": number(dipole),
        "LJDIAMETER": number(0.809 * fitted["critVol"] ** (1 / 3)), "LJEPS": number(fitted["tc"] / 1.2593),
        "LIQVISCMODEL": "3", "DIELECTRICPARAMETER1": "2.0", "IONICCHARGE": "0",
        "REFERENCESTATETYPE": "solute", "PARACHOR": number(fitted["parachor"]),
        "PARACHOR_CPA": number(fitted["parachor"]), "HEATOFFUSION": "6000.0",
        "TRIPLEPOINTDENSITY": number(fitted["tripleDensity"]), "TRIPLEPOINTPRESSURE": number(fitted["tripleP"]),
        "TRIPLEPOINTTEMPERATURE": number(fitted["tripleT"]), "MELTINGPOINTTEMPERATURE": number(fitted["tripleT"]),
        "STDDENS": "0.1", "associationsites": "0", "associationscheme": "0", "calcActivity": "1",
        "HydrateFormer": "no", "InChIKey": inchi, "FORMATIONENTHALPYSOURCE": "",
    })
    for i in range(5):
        row["CP" + "ABCDE"[i]] = number(fitted["cp"][i])
        row[f"HEATOFVAPORIZATIONCOEFS{i + 1}"] = number(fitted["hvap"][i])
    for i in range(4):
        row[f"LIQVISC{i + 1}"] = number(fitted["liqVisc"][i])
    for i in range(3):
        row[f"LIQUIDCONDUCTIVITY{i + 1}"] = number(fitted["liqCond"][i])
        row[f"MC{i + 1}"] = number(fitted["mcSRK"][i])
        row[f"MCPR{i + 1}"] = number(fitted["mcPR"][i])
    row.update(keep)
    return [row[column] for column in header]


def main():
    """Fit all refrigerants and optionally write the database."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--write", action="store_true", help="update COMP.csv and the test reference points")
    args = parser.parse_args()
    import CoolProp.CoolProp as cp

    text = COMP.read_text(encoding="utf-8")
    lines = text.rstrip("\n").split("\n")
    header = lines[0].split(",")
    rows = [line.split(",") for line in lines[1:]]
    by_name = {row[1]: row for row in rows if len(row) > 1}
    template = by_name["R134a"]
    assert len(template) == len(header)
    used_ids = {int(row[0]) for row in rows if row and row[0].isdigit()}
    used_index = {int(row[4]) for row in rows if len(row) > 4 and row[4].lstrip("-").isdigit()}
    reference = [["name", "temperature_K", "saturationPressure_bara", "latentHeat_kJ_per_kg",
                  "vapourDensity_kg_per_m3", "idealGasCp300K_J_per_molK"]]

    for name, fluid, formula, dipole, blend_cas in EXISTING_COMPONENTS + NEW_COMPONENTS:
        fitted = fit_component(cp, fluid)
        print(f"{name:11s} Tc={fitted['tc'] - 273.15:8.3f} C Pc={fitted['pc'] / 1e5:7.4f} bara cp0 fit "
              f"{fitted['cpError']:.2f} % over {fitted['cpRange'][0]:.0f}-{fitted['cpRange'][1]:.0f} K; "
              f"Psat fit SRK {fitted['mcErrorSRK']:.2f} % PR {fitted['mcErrorPR']:.2f} % over "
              f"{fitted['mcRange'][0]:.0f}-{fitted['mcRange'][1]:.0f} K")
        reference.extend(reference_points(cp, name, fluid, fitted))
        if blend_cas is None:
            cas = cp.get_fluid_param_string(fluid, "CAS")
            inchi = cp.get_fluid_param_string(fluid, "InChIKey")
        else:
            cas, inchi = blend_cas, ""
        if name in by_name:
            old = dict(zip(header, by_name[name]))
            keep = {key: old[key] for key in ("ID", "COMPINDEX", "CASnumber", "HenryCoef1", "HenryCoef2",
                                               "HenryCoef3", "HenryCoef4", "InChIKey")}
            by_name[name][:] = build_row(header, template, name, formula, dipole, cas, inchi, fitted, keep)
        else:
            new_id = max(used_ids) + 1
            used_ids.add(new_id)
            new_index = new_id
            while new_index in used_index:
                new_index += 1
            used_index.add(new_index)
            keep = {"ID": str(new_id), "COMPINDEX": str(new_index)}
            new_row = build_row(header, template, name, formula, dipole, cas, inchi, fitted, keep)
            rows.append(new_row)
            by_name[name] = new_row

    for name, fluid in MATHIAS_COPEMAN_ONLY:
        row = dict(zip(header, by_name[name]))
        tc = float(row["TC"]) + 273.15
        pc = float(row["PC"]) * 1e5
        t_min = cp.PropsSI("Ttriple", fluid) + 0.5
        data = [(float(t), cp.PropsSI("P", "T", t, "Q", 0, fluid))
                for t in np.linspace(max(t_min, 0.5 * tc), 0.97 * tc, 36)]
        for eos, prefix in (("SRK", "MC"), ("PR", "MCPR")):
            parameters, worst = fit_mathias_copeman(data, tc, pc, eos)
            print(f"{name:11s} {eos} Mathias-Copeman fit {worst:.2f} % over {data[0][0]:.0f}-{data[-1][0]:.0f} K")
            for i in range(3):
                by_name[name][header.index(f"{prefix}{i + 1}")] = number(parameters[i])
        fitted = {"tc": tc, "tMin": t_min}
        reference.extend(reference_points(cp, name, fluid, fitted))

    if args.write:
        COMP.write_text("\n".join([lines[0]] + [",".join(row) for row in rows]) + ("\n" if text.endswith("\n") else ""),
                        encoding="utf-8")
        known = NAMES.read_text(encoding="utf-8").split("\n")
        ending = "\n" if NAMES.read_text(encoding="utf-8").endswith("\n") else ""
        names = [line for line in known if line]
        for name, *_ in NEW_COMPONENTS:
            if name not in names:
                names.append(name)
        NAMES.write_text("\n".join(names) + ending, encoding="utf-8")
        REFERENCE.parent.mkdir(parents=True, exist_ok=True)
        with REFERENCE.open("w", encoding="utf-8", newline="") as handle:
            csv.writer(handle, lineterminator="\n").writerows(reference)
        print(json.dumps({"written": [str(COMP), str(NAMES), str(REFERENCE)]}))


if __name__ == "__main__":
    main()
