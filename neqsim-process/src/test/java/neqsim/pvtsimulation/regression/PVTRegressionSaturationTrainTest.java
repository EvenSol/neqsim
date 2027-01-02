package neqsim.pvtsimulation.regression;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;
import java.util.Collections;
import java.util.EnumMap;
import org.junit.jupiter.api.Test;
import neqsim.pvtsimulation.simulation.SaturationPointType;
import neqsim.thermo.phase.PhaseType;
import neqsim.thermo.system.SystemInterface;
import neqsim.thermo.system.SystemPrEos;
import neqsim.thermodynamicoperations.ThermodynamicOperations;

/**
 * Synthetic saturation and connected separator regression protocols, independent of measured-data qualification.
 *
 * @author Even Solbraa
 * @version 1.0
 */
class PVTRegressionSaturationTrainTest {
  /**
   * Two independently constructed synthetic oil formulations differ only in a known methane-heavy interaction.
   *
   * @throws Exception if the direct saturation calculation fails
   */
  @Test
  void fitsKnownMethaneHeavyInteractionFromBubblePressure() throws Exception {
    SystemInterface truth = oil(0.06);
    new ThermodynamicOperations(truth).bubblePointPressureFlash();
    double measured = truth.getPressure();
    SystemInterface base = oil(0.02);
    new ThermodynamicOperations(base).bubblePointPressureFlash();
    assertTrue(Math.abs(base.getPressure() - measured) > 0.1);
    PVTRegression fit = new PVTRegression(base);
    fit.setVerbose(false);
    fit.addSaturationPressureData(measured, 353.15, SaturationPointType.BUBBLE_POINT);
    fit.addRegressionParameter(RegressionParameter.BIP_METHANE_C7PLUS, 0.0, 0.1, 0.02);
    RegressionResult result = fit.runRegression();
    assertEquals(0.06, result.getOptimizedValue(RegressionParameter.BIP_METHANE_C7PLUS), 1e-4);
    assertTrue(result.getObjectiveValues().containsKey(ExperimentType.SATURATION_PRESSURE));
    assertTrue(result.getObjectiveValue(ExperimentType.SATURATION_PRESSURE) < 1e-8);
    SystemInterface tuned = result.getTunedFluid();
    tuned.setTemperature(353.15);
    new ThermodynamicOperations(tuned).bubblePointPressureFlash();
    assertEquals(measured, tuned.getPressure(), 0.01);
  }

  /**
   * Evaluate the explicit dew point, not the bubble branch.
   *
   * @throws Exception if the direct dew flash fails
   */
  @Test
  void evaluatesExplicitDewPressure() throws Exception {
    SystemInterface gas = new SystemPrEos(250.0, 30.0);
    gas.addComponent("methane", 0.8);
    gas.addComponent("propane", 0.2);
    gas.setMixingRule("classic");
    SystemInterface reference = gas.clone();
    new ThermodynamicOperations(reference).dewPointPressureFlash();
    double pressure = reference.getPressure();
    PVTRegressionFunction f = function(gas);
    assertEquals(pressure, f.calcValue(new double[] {30.0, 250.0, ExperimentType.SATURATION_PRESSURE.ordinal(), 1}),
        1e-7);
  }

  /**
   * Compare every train observation with direct sequential flashes, then run the public optimizer on the same data.
   */
  @Test
  void evaluatesConnectedTrainAndFitsOnTheCommonStockTankBasis() {
    double[] ps = {30.0, 5.0};
    double[] ts = {323.15, 303.15};
    double[] observed = directTrain(oil(0.06), ps, ts);
    assertTrue(observed[0] > 0.0 && observed[1] > 0.0 && observed[2] > 1.0 && observed[3] > 500);
    PVTRegressionFunction f = function(oil(0.06));
    int identity = f.registerSeparatorTrain(ps, ts, 300.0, 353.15);
    // The registered experiment must own the arrays, not read later caller edits.
    ps[0] = 123.0;
    ts[0] = 150.0;
    for (int i = 0; i < observed.length; i++) {
      double[] dependent = {300.0, 353.15, ExperimentType.SEPARATOR_TRAIN.ordinal(), i, identity};
      assertEquals(observed[i], f.clone().calcValue(dependent), Math.max(1e-8, observed[i] * 1e-8));
    }
    PVTRegression fit = new PVTRegression(oil(0.03));
    fit.setVerbose(false);
    fit.addSeparatorTrainData(new double[] {30.0, 5.0}, new double[] {323.15, 303.15},
        new double[] {observed[0], observed[1]}, observed[2], observed[3], 300.0, 353.15);
    fit.addRegressionParameter(RegressionParameter.BIP_METHANE_C7PLUS, 0.0, 0.1, 0.03);
    RegressionResult result = fit.runRegression();
    assertTrue(result.getObjectiveValues().containsKey(ExperimentType.SEPARATOR_TRAIN));
    assertTrue(result.getObjectiveValue(ExperimentType.SEPARATOR_TRAIN) < 1e-7);
    assertEquals(0.06, result.getOptimizedValue(RegressionParameter.BIP_METHANE_C7PLUS), 5e-4);
    fit.clearData();
    assertThrows(IllegalStateException.class, fit::runRegression);
  }

  /**
   * Run both new target families in one fit, with no gas released in the first stage.
   *
   * @throws Exception if the reference bubble flash fails
   */
  @Test
  void fitsMixedTargetsAndRetainsZeroGasStage() throws Exception {
    SystemInterface truth = oil(0.06);
    double[] pressures = {250.0, 5.0};
    double[] temperatures = {323.15, 303.15};
    double[] observed = directTrain(truth, pressures, temperatures);
    assertEquals(0.0, observed[0], 0.0);
    SystemInterface reference = oil(0.06);
    new ThermodynamicOperations(reference).bubblePointPressureFlash();
    PVTRegression fit = new PVTRegression(oil(0.03));
    fit.setVerbose(false);
    fit.addSaturationPressureData(reference.getPressure(), 353.15, SaturationPointType.BUBBLE_POINT);
    fit.addSeparatorTrainData(pressures, temperatures, new double[] {observed[0], observed[1]}, observed[2],
        observed[3], 300.0, 353.15);
    fit.addRegressionParameter(RegressionParameter.BIP_METHANE_C7PLUS, 0.0, 0.1, 0.03);
    RegressionResult result = fit.runRegression();
    assertEquals(0.06, result.getOptimizedValue(RegressionParameter.BIP_METHANE_C7PLUS), 1e-4);
    assertTrue(result.getObjectiveValue(ExperimentType.SATURATION_PRESSURE) < 1e-8);
    assertTrue(result.getObjectiveValue(ExperimentType.SEPARATOR_TRAIN) < 1e-8);
  }

  /**
   * Saturated-oil Bo must use each trial's bubble pressure, not a fixed measured pressure that can become two-phase.
   *
   * @throws Exception if the direct reference bubble flash fails
   */
  @Test
  void fitsSaturatedOilTrainWithTrialBubbleBasis() throws Exception {
    SystemInterface truth = oil(0.06);
    new ThermodynamicOperations(truth).bubblePointPressureFlash();
    double bubble = truth.getPressure();
    double[] pressures = {30, 5};
    double[] temperatures = {323.15, 303.15};
    double[] reference = directTrain(truth, pressures, temperatures);
    PVTRegression fit = new PVTRegression(oil(0.03));
    fit.setVerbose(false);
    fit.addSaturationPressureData(bubble, 353.15, SaturationPointType.BUBBLE_POINT);
    fit.addSeparatorTrainData(pressures, temperatures, new double[] {reference[0], reference[1]}, reference[2],
        reference[3], bubble, 353.15, true);
    fit.addRegressionParameter(RegressionParameter.BIP_METHANE_C7PLUS, 0.0, 0.1, 0.03);
    RegressionResult result = fit.runRegression();
    assertEquals(0.06, result.getOptimizedValue(RegressionParameter.BIP_METHANE_C7PLUS), 1e-4);
    assertTrue(result.getObjectiveValue(ExperimentType.SEPARATOR_TRAIN) < 1e-8);
  }

  /** Rejects invalid observations and does not let absent saturation become a successful fit. */
  @Test
  void refusesMalformedOrUnavailableTargets() {
    PVTRegression fit = new PVTRegression(oil(0.03));
    assertThrows(IllegalArgumentException.class,
        () -> fit.addSaturationPressureData(100.0, 353.15, SaturationPointType.NOT_FOUND));
    assertThrows(IllegalArgumentException.class,
        () -> fit.addSaturationPressureData(Double.NaN, 353.15, SaturationPointType.BUBBLE_POINT));
    assertThrows(IllegalArgumentException.class, () -> fit.addSeparatorTrainData(new double[] {5, 30},
        new double[] {303.15, 323.15}, new double[] {10, 20}, 1.2, 700, 300, 353.15));
    assertThrows(IllegalArgumentException.class, () -> fit.addSeparatorTrainData(new double[] {30, 5},
        new double[] {323.15, 303.15}, new double[] {10, Double.NaN}, 1.2, 700, 300, 353.15));
    SystemInterface methane = new SystemPrEos(400.0, 100.0);
    methane.addComponent("methane", 1.0);
    methane.setMixingRule("classic");
    PVTRegressionFunction f = function(methane);
    assertThrows(IllegalStateException.class,
        () -> f.calcValue(new double[] {100.0, 400.0, ExperimentType.SATURATION_PRESSURE.ordinal(), 0}));
    assertThrows(IllegalArgumentException.class,
        () -> f.calcValue(new double[] {100.0, 400.0, ExperimentType.SATURATION_PRESSURE.ordinal(), 0.5}));
    PVTRegression invalidFit = new PVTRegression(methane);
    invalidFit.setVerbose(false);
    invalidFit.addSaturationPressureData(100, 400, SaturationPointType.BUBBLE_POINT);
    invalidFit.addRegressionParameter(RegressionParameter.BIP_METHANE_C7PLUS);
    assertThrows(IllegalStateException.class, invalidFit::runRegression);
    int train = f.registerSeparatorTrain(new double[] {30, 5}, new double[] {323.15, 303.15}, 300, 400);
    assertThrows(IllegalStateException.class,
        () -> f.calcValue(new double[] {300.0, 400.0, ExperimentType.SEPARATOR_TRAIN.ordinal(), 0, train}));
  }

  /**
   * Construct a synthetic oil at a known parameter.
   *
   * @param kij methane-heavy binary interaction parameter
   * @return fresh dry oil
   */
  private static SystemInterface oil(double kij) {
    SystemInterface fluid = new SystemPrEos(353.15, 300.0);
    fluid.addComponent("methane", 0.35);
    fluid.addComponent("propane", 0.15);
    fluid.addTBPfraction("C10", 0.50, 0.142, 0.78);
    fluid.setMixingRule("classic");
    fluid.setBinaryInteractionParameter("methane", fluid.getPhase(0).getComponent(2).getComponentName(), kij);
    return fluid;
  }

  /**
   * Create an evaluator without additional fitted parameters.
   *
   * @param fluid input model
   * @return evaluator
   */
  private static PVTRegressionFunction function(SystemInterface fluid) {
    return new PVTRegressionFunction(fluid, Collections.emptyList(), new EnumMap<>(ExperimentType.class));
  }

  /**
   * Direct physical reference with the same standard gas convention, but without the separator-test class.
   *
   * @param fluid starting reservoir oil
   * @param pressures stage pressures in bara
   * @param temperatures stage temperatures in K
   * @return stage GORs, total Bo and stock-tank density
   */
  private static double[] directTrain(SystemInterface fluid, double[] pressures, double[] temperatures) {
    new ThermodynamicOperations(fluid).TPflashForModel();
    fluid.initPhysicalProperties();
    double reservoirVolume = fluid.getPhase(PhaseType.OIL).getCorrectedVolume();
    double[] result = new double[pressures.length + 2];
    for (int i = 0; i < pressures.length; i++) {
      fluid.setPressure(pressures[i]);
      fluid.setTemperature(temperatures[i]);
      new ThermodynamicOperations(fluid).TPflashForModel();
      if (fluid.hasPhaseType(PhaseType.GAS)) {
        result[i] = fluid.getPhase(PhaseType.GAS).getFlowRate("Sm3/sec");
        fluid = fluid.phaseToSystem("oil");
      }
    }
    fluid.setPressure(1.01325);
    fluid.setTemperature(288.15);
    new ThermodynamicOperations(fluid).TPflashForModel();
    fluid.initPhysicalProperties();
    double tankVolume = fluid.getPhase(PhaseType.OIL).getCorrectedVolume();
    for (int i = 0; i < pressures.length; i++) {
      result[i] /= tankVolume;
    }
    result[pressures.length] = reservoirVolume / tankVolume;
    result[pressures.length + 1] = fluid.getPhase(PhaseType.OIL).getDensity("kg/m3");
    return result;
  }
}
