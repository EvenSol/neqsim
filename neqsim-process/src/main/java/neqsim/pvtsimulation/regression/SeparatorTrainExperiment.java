package neqsim.pvtsimulation.regression;

import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import org.apache.commons.lang3.SerializationUtils;
import neqsim.pvtsimulation.simulation.SeparatorTest;
import neqsim.thermo.phase.PhaseType;
import neqsim.thermo.system.SystemInterface;
import neqsim.thermodynamicoperations.ThermodynamicOperations;

/**
 * Connected dry-oil separator protocol with one final stock-tank reference for all observations.
 *
 * @author Even Solbraa
 * @version 1.0
 */
final class SeparatorTrainExperiment {
  private final double[] pressures;
  private final double[] temperatures;
  private final double reservoirPressure;
  private final double reservoirTemperature;
  private final boolean atBubblePoint;
  private final byte[] model;
  private final RegressionParameter[] parameters;
  private final Map<List<Double>, double[]> cache = new LinkedHashMap<>();

  /**
   * Freeze a connected experiment for one parameter-fitting function.
   *
   * @param pressures stage pressures in bara, in descending or equal order
   * @param temperatures stage temperatures in K
   * @param reservoirPressure initial oil pressure in bara
   * @param reservoirTemperature initial oil temperature in K
   * @param atBubblePoint use the trial bubble pressure instead of a fixed reservoir pressure
   * @param fluid untuned fluid
   * @param configs fitted parameter definitions
   */
  SeparatorTrainExperiment(double[] pressures, double[] temperatures, double reservoirPressure,
      double reservoirTemperature, boolean atBubblePoint, SystemInterface fluid,
      List<RegressionParameterConfig> configs) {
    validateConditions(pressures, temperatures, reservoirPressure, reservoirTemperature);
    this.pressures = pressures.clone();
    this.temperatures = temperatures.clone();
    this.reservoirPressure = reservoirPressure;
    this.reservoirTemperature = reservoirTemperature;
    this.atBubblePoint = atBubblePoint;
    model = SerializationUtils.serialize(fluid);
    parameters = configs.stream().map(RegressionParameterConfig::getParameter).toArray(RegressionParameter[]::new);
  }

  /**
   * Validate an ordered oil separator schedule.
   *
   * @param pressures stage pressures in bara
   * @param temperatures stage temperatures in K
   * @param reservoirPressure initial oil pressure in bara
   * @param reservoirTemperature initial oil temperature in K
   */
  static void validateConditions(double[] pressures, double[] temperatures, double reservoirPressure,
      double reservoirTemperature) {
    requirePositive(reservoirPressure, "reservoir pressure");
    requirePositive(reservoirTemperature, "reservoir temperature");
    if (pressures == null || temperatures == null || pressures.length == 0 || pressures.length != temperatures.length) {
      throw new IllegalArgumentException("Separator train requires equal nonempty pressure and temperature arrays");
    }
    double previous = reservoirPressure;
    for (int i = 0; i < pressures.length; i++) {
      requirePositive(pressures[i], "stage pressure");
      requirePositive(temperatures[i], "stage temperature");
      if (pressures[i] > previous) {
        throw new IllegalArgumentException("Separator train pressures must be nonincreasing");
      }
      previous = pressures[i];
    }
  }

  /**
   * Check a thermodynamic input or strictly positive prediction.
   *
   * @param value value to validate
   * @param name diagnostic label
   */
  static void requirePositive(double value, String name) {
    if (!Double.isFinite(value) || value <= 0.0) {
      throw new IllegalArgumentException("Expected finite positive " + name);
    }
  }

  /**
   * Evaluate the registered train at a complete trial vector. Sample clones share up to eight successful trial results.
   *
   * @param pressure reservoir pressure in bara identifying the observation
   * @param temperature reservoir temperature in K identifying the observation
   * @param property stage GOR index, followed by reservoir Bo and stock-tank oil density
   * @param trial fitting parameters
   * @return requested prediction
   */
  synchronized double value(double pressure, double temperature, int property, double[] trial) {
    if (pressure != reservoirPressure || temperature != reservoirTemperature || property < 0
        || property >= pressures.length + 2 || trial.length != parameters.length) {
      throw new IllegalArgumentException("Separator train observation does not match its registered protocol");
    }
    if (Arrays.stream(trial).anyMatch(v -> !Double.isFinite(v))) {
      throw new IllegalArgumentException("Separator train trial parameters must be finite");
    }
    List<Double> key = Arrays.stream(trial).boxed().toList();
    double[] values = cache.get(key);
    if (values == null) {
      SystemInterface fluid = SerializationUtils.deserialize(model);
      for (int i = 0; i < parameters.length; i++) {
        parameters[i].applyToFluid(fluid, trial[i]);
      }
      fluid.init(0);
      fluid.init(1);
      values = predict(fluid, pressures, temperatures, reservoirPressure, reservoirTemperature, atBubblePoint);
      if (cache.size() >= 8) {
        cache.remove(cache.keySet().iterator().next());
      }
      cache.put(key, values);
    }
    return values[property];
  }

  /**
   * Reuse the native sequential separator test for the stage flashes and standard-volume convention.
   *
   * @param fluid isolated trial oil fluid (mutated by the experiment)
   * @param pressures stage pressures in bara
   * @param temperatures stage temperatures in K
   * @param reservoirPressure initial oil pressure in bara
   * @param reservoirTemperature initial oil temperature in K
   * @param atBubblePoint use each trial fluid's bubble pressure at the specified temperature
   * @return all stage GORs, total Bo and stock-tank oil density in that order
   */
  static double[] predict(SystemInterface fluid, double[] pressures, double[] temperatures, double reservoirPressure,
      double reservoirTemperature, boolean atBubblePoint) {
    if (fluid.getPhase(0).hasComponent("water") && fluid.getPhase(0).getComponent("water").getNumberOfmoles() > 0.0) {
      throw new IllegalArgumentException("Separator train regression currently supports dry oil without water");
    }
    if (atBubblePoint) {
      double actualPressure = PVTRegressionFunction.calculateSaturationPressure(fluid, reservoirPressure,
          reservoirTemperature, 0);
      if (pressures[0] > actualPressure) {
        throw new IllegalStateException("First separator pressure exceeds the trial bubble pressure");
      }
    } else {
      fluid.setPressure(reservoirPressure);
      fluid.setTemperature(reservoirTemperature);
      new ThermodynamicOperations(fluid).TPflashForModel();
    }
    if (!fluid.hasPhaseType(PhaseType.OIL) || fluid.getNumberOfPhases() > 2
        || (fluid.hasPhaseType(PhaseType.GAS) && fluid.getPhase(PhaseType.GAS).getBeta() > 1e-6)
        || fluid.hasPhaseType(PhaseType.AQUEOUS)) {
      throw new IllegalStateException("Separator train requires reservoir oil without free gas or aqueous phase");
    }
    fluid.initPhysicalProperties();
    double reservoirVolume = fluid.getPhase(PhaseType.OIL).getCorrectedVolume();
    SystemInterface oil = fluid.hasPhaseType(PhaseType.GAS) ? fluid.phaseToSystem("oil") : fluid;
    SeparatorTest test = new SeparatorTest(oil);
    test.setSeparatorConditions(temperatures.clone(), pressures.clone());
    test.runCalc();
    double stockVolume = test.getStockTankOilVolume();
    double density = test.getStockTankOilDensity();
    if (!Double.isFinite(reservoirVolume) || reservoirVolume <= 0 || !Double.isFinite(stockVolume) || stockVolume <= 0
        || !Double.isFinite(density) || density <= 0) {
      throw new IllegalStateException(
          "Separator train has no finite positive reservoir or stock-tank oil volume/density");
    }
    double[] result = Arrays.copyOf(test.getGOR(), pressures.length + 2);
    for (int i = 0; i < pressures.length; i++) {
      if (!Double.isFinite(result[i]) || result[i] < 0.0 || !Double.isFinite(test.getBofactor()[i])
          || test.getBofactor()[i] <= 0.0) {
        throw new IllegalStateException("Separator train has no valid oil result at stage " + (i + 1));
      }
    }
    result[pressures.length] = reservoirVolume / stockVolume;
    result[pressures.length + 1] = density;
    return result;
  }
}
