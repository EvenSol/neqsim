package neqsim.process.equipment.pipeline;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.EnumSource;
import neqsim.process.equipment.pipeline.PipeBeggsAndBrills.CalculationMode;
import neqsim.process.equipment.pipeline.PipeBeggsAndBrills.HeatTransferMode;
import neqsim.process.equipment.stream.Stream;
import neqsim.thermo.system.SystemInterface;
import neqsim.thermo.system.SystemSrkEos;

/**
 * Checks that friction heat is counted once in the pipe energy balance, and that the reported heat is right.
 *
 * <p>
 * Without heat exchange and height difference, the enthalpy at the outlet equals the enthalpy at the inlet. The
 * friction heat then shows up as entropy: dh = T ds + v dp = 0, so the heat per kg is the integral of T ds. That gives
 * a check of the reported heat from the equation of state alone, without the pressure drop correlation.
 * </p>
 *
 * @author Even Solbraa
 * @version 1.0
 */
class PipeBeggsAndBrillsFrictionHeatTest {
  /** Pipes that cover gas, liquid and two-phase flow. All are horizontal. */
  enum Case {
    /** Long gas pipeline: methane, 150 bara. */
    GAS(50.0, 150.0, 400.0e3, 100.0e3, 0.5, "methane", 1.0),
    /** Water pipeline, 60 bara. */
    WATER(20.0, 60.0, 250.0e3, 20.0e3, 0.3, "water", 1.0),
    /** Oil pipeline: octane and decane, 120 bara. */
    OIL(40.0, 120.0, 400.0e3, 60.0e3, 0.3, "n-octane", 0.5, "nC10", 0.5),
    /** Gas and liquid together. */
    TWO_PHASE(40.0, 80.0, 150.0e3, 10.0e3, 0.3, "methane", 0.7, "nC10", 0.3);

    /** Inlet temperature in degrees Celsius. */
    private final double temperatureC;
    /** Inlet pressure in bara. */
    private final double pressureBara;
    /** Mass flow in kg/h. */
    private final double flowKgPerHour;
    /** Pipe length in m. */
    private final double lengthM;
    /** Inside diameter in m. */
    private final double diameterM;
    /** Component names and mole fractions, in pairs. */
    private final Object[] composition;

    /**
     * Creates a pipe case.
     *
     * @param temperatureC inlet temperature in degrees Celsius
     * @param pressureBara inlet pressure in bara
     * @param flowKgPerHour mass flow in kg/h
     * @param lengthM pipe length in m
     * @param diameterM inside diameter in m
     * @param composition component names and mole fractions, in pairs
     */
    Case(double temperatureC, double pressureBara, double flowKgPerHour, double lengthM, double diameterM,
        Object... composition) {
      this.temperatureC = temperatureC;
      this.pressureBara = pressureBara;
      this.flowKgPerHour = flowKgPerHour;
      this.lengthM = lengthM;
      this.diameterM = diameterM;
      this.composition = composition;
    }

    /**
     * Builds an adiabatic pipe with a calculated feed stream. The pipe is not run.
     *
     * @return the pipe
     */
    PipeBeggsAndBrills pipe() {
      SystemInterface fluid = new SystemSrkEos(273.15 + temperatureC, pressureBara);
      for (int i = 0; i < composition.length; i += 2) {
        fluid.addComponent((String) composition[i], (Double) composition[i + 1]);
      }
      fluid.setMixingRule("classic");
      Stream feed = new Stream("feed", fluid);
      feed.setFlowRate(flowKgPerHour, "kg/hr");
      feed.run();
      PipeBeggsAndBrills pipe = new PipeBeggsAndBrills("pipe", feed);
      pipe.setLength(lengthM);
      pipe.setDiameter(diameterM);
      pipe.setElevation(0.0);
      pipe.setPipeWallRoughness(4.6e-5);
      pipe.setNumberOfIncrements(40);
      pipe.setHeatTransferMode(HeatTransferMode.ADIABATIC);
      return pipe;
    }
  }

  /**
   * Gets the enthalpy change from inlet to outlet.
   *
   * @param pipe a calculated pipe
   * @return enthalpy change in kJ/kg
   */
  private static double enthalpyChange(PipeBeggsAndBrills pipe) {
    return pipe.getOutletStream().getFluid().getEnthalpy("kJ/kg")
        - pipe.getInletStream().getFluid().getEnthalpy("kJ/kg");
  }

  /**
   * An adiabatic, horizontal pipe keeps its enthalpy, and the legacy option does not change anything.
   *
   * @param pipeCase pipe to calculate
   */
  @ParameterizedTest
  @EnumSource(Case.class)
  void adiabaticPipeKeepsEnthalpyWithTheOptionOnAndOff(Case pipeCase) {
    PipeBeggsAndBrills off = pipeCase.pipe();
    off.run();
    PipeBeggsAndBrills on = pipeCase.pipe();
    on.setIncludeFrictionHeating(true);
    on.run();

    assertTrue(on.isIncludeFrictionHeating(), "the option is still stored");
    assertEquals(0.0, enthalpyChange(off), 0.01);
    assertEquals(0.0, enthalpyChange(on), 0.01);
    assertEquals(off.getOutletStream().getTemperature("K"), on.getOutletStream().getTemperature("K"), 1.0e-9);
    assertEquals(off.getOutletStream().getPressure("bara"), on.getOutletStream().getPressure("bara"), 1.0e-9);
  }

  /** The gas pipeline of the bug report left the pipe at 57.8 instead of 39.5 degrees Celsius. */
  @Test
  void gasPipelineOutletTemperatureAgreesWithReference() {
    PipeBeggsAndBrills pipe = Case.GAS.pipe();
    pipe.setIncludeFrictionHeating(true);
    pipe.run();
    // 39.20 degrees Celsius: constant enthalpy with the reference equation for methane (CoolProp).
    assertEquals(39.2, pipe.getOutletStream().getTemperature("C"), 1.0);
  }

  /** Checks the table and the code example in docs/process/PipeBeggsAndBrills.md. Liquids warm up by friction. */
  @Test
  void documentedResultsAreReproduced() {
    double[][] expected = {{106.5, 39.6, 5583.0}, {55.0, 20.1, 34.6}, {71.2, 42.9, 740.0}};
    Case[] cases = {Case.GAS, Case.WATER, Case.OIL};
    for (int i = 0; i < cases.length; i++) {
      PipeBeggsAndBrills pipe = cases[i].pipe();
      pipe.run();
      double frictionHeat = pipe.getFrictionHeat("kW");
      assertEquals(expected[i][0], pipe.getOutletStream().getPressure("bara"), 0.1);
      assertEquals(expected[i][1], pipe.getOutletStream().getTemperature("C"), 0.1);
      assertEquals(expected[i][2], frictionHeat, 0.005 * expected[i][2]);
    }
  }

  /** With heat loss through the wall the option has no effect either. */
  @Test
  void optionHasNoEffectWithHeatLoss() {
    double[] outletTemperature = new double[2];
    for (int i = 0; i < 2; i++) {
      PipeBeggsAndBrills pipe = Case.GAS.pipe();
      pipe.setConstantSurfaceTemperature(5.0, "C");
      pipe.setHeatTransferMode(HeatTransferMode.SPECIFIED_U);
      pipe.setHeatTransferCoefficient(2.0);
      pipe.setIncludeFrictionHeating(i == 1);
      pipe.run();
      outletTemperature[i] = pipe.getOutletStream().getTemperature("C");
    }
    assertTrue(outletTemperature[0] < 39.0, "the gas is cooled through the wall");
    assertEquals(outletTemperature[0], outletTemperature[1], 1.0e-9);
  }

  /**
   * The reported heat equals the integral of T ds, which does not use the pressure drop correlation.
   *
   * <p>
   * The entropy follows the volume of the equation of state. SRK gives water a 33 % too large volume, and the pipe uses
   * the corrected density. The entropy heat is therefore converted with the ratio of the two densities.
   * </p>
   *
   * @param pipeCase pipe to calculate
   */
  @ParameterizedTest
  @EnumSource(Case.class)
  void reportedHeatAgreesWithEntropyIncrease(Case pipeCase) {
    PipeBeggsAndBrills pipe = pipeCase.pipe();
    pipe.run();
    SystemInterface in = pipe.getInletStream().getFluid();
    SystemInterface out = pipe.getOutletStream().getFluid();
    double meanTemperature = 0.5 * (in.getTemperature("K") + out.getTemperature("K"));
    double entropyIncrease = out.getEntropy("J/kgK") - in.getEntropy("J/kgK");
    double densityRatio = 0.5 * (in.getDensity() / in.getDensity("kg/m3") + out.getDensity() / out.getDensity("kg/m3"));
    double heatKw = in.getFlowRate("kg/sec") * meanTemperature * entropyIncrease * densityRatio / 1000.0;

    assertTrue(heatKw > 10.0, "the case must have a clear friction heat");
    assertEquals(heatKw, pipe.getFrictionHeat("kW"), 0.02 * heatKw);
    assertEquals(pipe.getFrictionHeat("W"), 1.0e3 * pipe.getFrictionHeat("kW"), 1.0e-6);
    assertEquals(pipe.getFrictionHeat("W"), 1.0e6 * pipe.getFrictionHeat("MW"), 1.0e-6);
  }

  /** The static pressure of a water column is not friction. */
  @Test
  void heightDifferenceIsNotReportedAsFrictionHeat() {
    PipeBeggsAndBrills flat = Case.WATER.pipe();
    flat.run();
    PipeBeggsAndBrills uphill = Case.WATER.pipe();
    uphill.setElevation(300.0);
    uphill.run();
    assertTrue(uphill.getPressureDrop() > flat.getPressureDrop() + 25.0);
    assertEquals(flat.getFrictionHeat("kW"), uphill.getFrictionHeat("kW"), 0.01 * flat.getFrictionHeat("kW"));
  }

  /** A bypassed pipe has no friction heat, and a missing or failed run gives no number. */
  @Test
  void heatIsNotANumberWithoutACompletedRun() {
    PipeBeggsAndBrills pipe = Case.GAS.pipe();
    assertTrue(Double.isNaN(pipe.getFrictionHeat("kW")), "not run yet");

    pipe.run();
    assertTrue(pipe.getFrictionHeat("kW") > 0.0);

    pipe.setLength(2000.0e3);
    assertThrows(RuntimeException.class, pipe::run, "the line can not carry the flow");
    assertTrue(Double.isNaN(pipe.getFrictionHeat("kW")), "the heat of the earlier run must not be returned");

    pipe.setMinimumFlow(1.0e6);
    pipe.run();
    assertEquals(0.0, pipe.getFrictionHeat("kW"), 0.0);
  }

  /** When the flow is solved for, the heat belongs to the solution, and a failed solve keeps the earlier result. */
  @Test
  void heatFollowsTheSolvedFlow() {
    PipeBeggsAndBrills pipe = Case.WATER.pipe();
    pipe.run();
    double heat = pipe.getFrictionHeat("kW");
    double outletPressure = pipe.getOutletStream().getPressure("bara");

    PipeBeggsAndBrills solved = Case.WATER.pipe();
    solved.setCalculationMode(CalculationMode.CALCULATE_FLOW_RATE);
    solved.setOutletPressure(outletPressure, "bara");
    solved.run();
    assertEquals(heat, solved.getFrictionHeat("kW"), 0.01 * heat);

    double solvedHeat = solved.getFrictionHeat("kW");
    solved.setOutletPressure(500.0, "bara");
    assertThrows(IllegalStateException.class, solved::run);
    assertEquals(solvedHeat, solved.getFrictionHeat("kW"), 0.0);
  }

  /** Only power units are accepted. */
  @Test
  void unknownUnitIsRefused() {
    PipeBeggsAndBrills pipe = Case.WATER.pipe();
    pipe.run();
    assertThrows(IllegalArgumentException.class, () -> pipe.getFrictionHeat("kJ"));
    assertThrows(IllegalArgumentException.class, () -> pipe.getFrictionHeat(null));
  }
}
