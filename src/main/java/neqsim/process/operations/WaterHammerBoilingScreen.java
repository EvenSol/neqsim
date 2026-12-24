package neqsim.process.operations;

import java.util.List;
import com.google.gson.JsonObject;
import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.Logger;
import neqsim.process.equipment.pipeline.WaterHammerPipe;
import neqsim.process.equipment.stream.Stream;
import neqsim.thermo.system.SystemInterface;
import neqsim.thermodynamicoperations.ThermodynamicOperations;

/**
 * Compares the lowest pressure in a water-hammer study with the pressure where the liquid starts to boil.
 *
 * <p>
 * The acoustic model keeps the liquid whole at any positive pressure. In a real pipe the liquid boils below its bubble
 * point, the column separates, and the pressure can peak again when the vapor collapses. The model does not calculate
 * that, so a crossing means that the result is not valid after that time. The limit is the bubble point at the inlet
 * temperature. Pure water uses the reference vapor pressure of {@link WaterHammerPipe} instead of the equation of
 * state.
 * </p>
 *
 * @author Even Solbraa
 * @version 1.0
 */
final class WaterHammerBoilingScreen {
  private static final Logger logger = LogManager.getLogger(WaterHammerBoilingScreen.class);
  private static final double PASCAL_PER_BAR = 1.0e5;
  /** Lets a liquid straight from a separator, which is at its bubble point, count as a liquid. */
  private static final double INLET_PRESSURE_TOLERANCE = 1.0e-3;

  private final WaterHammerPipe pipe;
  /** Boiling pressure in Pa, or NaN when the liquid could not be checked. */
  private final double boilingPressure;
  private double firstTime = Double.NaN;
  private double firstPosition = Double.NaN;

  /**
   * Calculates the boiling pressure once, before the transient.
   *
   * @param pipe initialized pipe
   * @param feed inlet stream that has been run
   */
  WaterHammerBoilingScreen(WaterHammerPipe pipe, Stream feed) {
    this.pipe = pipe;
    double waterVaporPressure = pipe.getWaterVaporPressurePa();
    boilingPressure = Double.isNaN(waterVaporPressure) ? calculateBubblePoint(feed) : waterVaporPressure;
  }

  /**
   * Calculates the bubble point at the inlet temperature. A bubble point above the inlet pressure means that the inlet
   * is a gas, and a failed calculation usually means a gas above its critical temperature. Neither can boil.
   *
   * @param feed inlet stream that has been run
   * @return bubble point pressure in Pa, or NaN when the inlet is not a liquid that can boil
   */
  private static double calculateBubblePoint(Stream feed) {
    SystemInterface fluid = feed.getThermoSystem().clone();
    double inletPressure = fluid.getPressure();
    try {
      new ThermodynamicOperations(fluid).bubblePointPressureFlash(false);
    } catch (Exception exception) {
      logger.debug("No bubble point for the water-hammer inlet: {}", exception.getMessage());
      return Double.NaN;
    }
    double bubblePoint = fluid.getPressure();
    boolean liquidInlet = bubblePoint > 0.0 && bubblePoint <= inletPressure * (1.0 + INLET_PRESSURE_TOLERANCE);
    return liquidInlet ? bubblePoint * PASCAL_PER_BAR : Double.NaN;
  }

  /**
   * Records the first time the lowest pressure is below the boiling pressure. The pressure envelope holds the lowest
   * pressure so far at every node, so this also finds a dip inside the last step.
   *
   * @param time time in seconds at the end of the step
   */
  void update(double time) {
    if (Double.isNaN(boilingPressure) || hasBoiled() || pipe.getMinPressure() >= boilingPressure) {
      return;
    }
    double[] lowestPressures = pipe.getMinPressureEnvelope();
    int lowestNode = 0;
    for (int node = 1; node < lowestPressures.length; node++) {
      if (lowestPressures[node] < lowestPressures[lowestNode]) {
        lowestNode = node;
      }
    }
    firstTime = time;
    firstPosition = pipe.getLength() * lowestNode / (lowestPressures.length - 1);
  }

  /**
   * Tells whether the pressure has been below the boiling pressure.
   *
   * @return true if the liquid would have boiled
   */
  boolean hasBoiled() {
    return !Double.isNaN(firstTime);
  }

  /**
   * Describes the first crossing.
   *
   * @return text with pressure, time and position; only meaningful when {@link #hasBoiled()} is true
   */
  String describeCrossing() {
    return "The pressure falls below the boiling pressure of the liquid (" + boilingPressure / PASCAL_PER_BAR
        + " bara at the inlet temperature), first at t=" + firstTime + " s, x=" + firstPosition
        + " m. Column separation and the pressure peak when the vapor collapses are not calculated.";
  }

  /**
   * Adds the outcome to the reply.
   *
   * @param validation validation block to extend
   * @param warnings list that receives a warning unless the check passed
   */
  void report(JsonObject validation, List<String> warnings) {
    if (Double.isNaN(boilingPressure)) {
      validation.addProperty("boilingCheck", "NOT_EVALUATED");
      warnings.add("No bubble point below the inlet pressure was found at the inlet temperature, so boiling was not "
          + "checked. Check that the inlet is a liquid.");
      return;
    }
    validation.addProperty("boilingCheck", hasBoiled() ? "FAIL" : "PASS");
    validation.addProperty("boilingPressure_bara", boilingPressure / PASCAL_PER_BAR);
    if (hasBoiled()) {
      validation.addProperty("firstBoilingTime_s", firstTime);
      validation.addProperty("firstBoilingPosition_m", firstPosition);
      warnings.add(describeCrossing());
    }
  }
}
