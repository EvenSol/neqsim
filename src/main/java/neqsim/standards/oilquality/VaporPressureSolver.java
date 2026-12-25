package neqsim.standards.oilquality;

import neqsim.thermo.ThermodynamicConstantsInterface;
import neqsim.thermo.component.ComponentInterface;
import neqsim.thermo.phase.PhaseInterface;
import neqsim.thermo.phase.PhaseType;
import neqsim.thermo.system.SystemInterface;
import neqsim.thermodynamicoperations.ThermodynamicOperations;
import neqsim.util.exception.IsNaNException;

/**
 * Finds the true vapor pressure and the pressure at a given gas volume fraction of a liquid at a fixed temperature.
 *
 * <p>
 * Both searches use the same fact: at constant temperature and composition the gas share of the volume falls when the
 * pressure rises. The true vapor pressure is where the last gas disappears, and VPCR4 is where the gas takes 80 % of
 * the volume. The solver therefore keeps a pressure interval with too much gas at the low end and too little at the
 * high end, and makes it smaller until the answer is found. An interval cannot diverge, so the result is either checked
 * or an {@link IllegalStateException} is thrown. A start value is never returned as the answer.
 * </p>
 *
 * <p>
 * Water, glycol and methanol can form a separate liquid beside the oil, and that needs a flash with several liquids.
 * When the fluid contains one of them, the solver turns on the multiphase check during the search and restores the
 * setting afterwards. The state of the supplied fluid is changed.
 * </p>
 *
 * @author ESOL
 * @version 1.0
 */
final class VaporPressureSolver {
  /** Deviation of the gas volume fraction from the target where the search stops [-]. */
  private static final double VOLUME_FRACTION_TOLERANCE = 1.0e-9;

  /** Deviation that is accepted when the pressure cannot be found more exactly [-]. */
  private static final double ACCEPTED_VOLUME_FRACTION_ERROR = 1.0e-4;

  /** Relative width of the pressure interval at which both ends are the same pressure in practice [-]. */
  private static final double PRESSURE_TOLERANCE = 1.0e-8;

  /** Largest relative distance from the true vapor pressure where the gas share can jump past the target [-]. */
  private static final double MAXIMUM_JUMP_DISTANCE = 1.0e-2;

  /** Relative width of the pressure interval at which the disappearance of gas is located well enough [-]. */
  private static final double GAS_ONSET_TOLERANCE = 1.0e-6;

  /** Relative distance below a calculated bubble point where gas must be present [-]. */
  private static final double BUBBLE_POINT_CHECK_STEP = 1.0e-4;

  /** Second distance for fluids with one liquid, because a flash can miss a very small amount of gas [-]. */
  private static final double SECOND_BUBBLE_POINT_CHECK_STEP = 1.0e-2;

  /** Maximum number of flashes in one search. Halving alone needs about 30. */
  private static final int MAX_ITERATIONS = 100;

  /** Lowest pressure tried when looking for enough gas [bara]. */
  private static final double MINIMUM_PRESSURE = 1.0e-12;

  /** Components that can form a separate liquid beside the oil. */
  private static final String[] AQUEOUS_COMPONENTS = {"water", "MEG", "DEG", "TEG", "methanol"};

  /** Aqueous components below this mole fraction dissolve in any oil, so no separate liquid is looked for [-]. */
  private static final double MINIMUM_AQUEOUS_FRACTION = 1.0e-8;

  /** Components below this mole fraction are ignored when deciding if the fluid is a pure component [-]. */
  private static final double PURE_COMPONENT_TOLERANCE = 1.0e-12;

  /** Fluid that is flashed; its state follows the search. */
  private final SystemInterface fluid;

  /** Flash operations on the fluid. */
  private final ThermodynamicOperations operations;

  /** Whether the fluid has enough water, glycol or methanol to form a separate liquid. */
  private final boolean canSplitLiquid;

  /** True vapor pressure found by {@link #solveTrueVaporPressure()} [bara]. */
  private double trueVaporPressure = Double.NaN;

  /**
   * Creates a solver for one fluid at one temperature.
   *
   * @param fluid fluid to flash; temperature, pressure and phases are changed
   * @param temperatureKelvin temperature of the vapor pressure in kelvin
   */
  VaporPressureSolver(SystemInterface fluid, double temperatureKelvin) {
    this.fluid = fluid;
    this.operations = new ThermodynamicOperations(fluid);
    this.canSplitLiquid = calculateAqueousFraction(fluid) > MINIMUM_AQUEOUS_FRACTION;
    fluid.setTemperature(temperatureKelvin);
  }

  /**
   * Finds the highest pressure where the fluid has gas.
   *
   * <p>
   * The bubble point flash gives this pressure when there is one liquid. It treats free water as dissolved in the oil,
   * which gives a far too high pressure, or no solution. It can also fail for an oil with much dissolved gas. A flash
   * just below the bubble point shows if the answer is right. If not, the pressure is searched for with flashes.
   * </p>
   *
   * @return true vapor pressure in bara
   * @throws IllegalStateException if the fluid has no vapor pressure at this temperature, or it cannot be found
   */
  double solveTrueVaporPressure() {
    boolean multiPhaseCheck = fluid.doMultiPhaseCheck();
    try {
      fluid.setMultiPhaseCheck(multiPhaseCheck || canSplitLiquid);
      double bubblePointPressure = calculateBubblePointPressure();
      if (isPureComponent()) {
        trueVaporPressure = requirePressure(bubblePointPressure);
      } else if (isValidPressure(bubblePointPressure) && isGasOnset(bubblePointPressure)) {
        trueVaporPressure = bubblePointPressure;
      } else {
        trueVaporPressure = searchGasOnset(estimateVaporPressure());
      }
      return trueVaporPressure;
    } finally {
      fluid.setMultiPhaseCheck(multiPhaseCheck);
    }
  }

  /**
   * Finds the pressure where gas takes the given share of the total volume. The fluid is left at this pressure.
   *
   * @param gasVolumeFraction wanted gas volume divided by total volume, between 0 and 1; 0.8 gives VPCR4
   * @return pressure in bara
   * @throws IllegalStateException if the fluid has no vapor pressure, or the pressure cannot be found
   */
  double solvePressureAtGasVolumeFraction(double gasVolumeFraction) {
    if (!isValidPressure(trueVaporPressure)) {
      solveTrueVaporPressure();
    }
    if (isPureComponent()) {
      // Gas and liquid of a pure component exist together at one pressure only, whatever their volumes are.
      fluid.setPressure(trueVaporPressure);
      return trueVaporPressure;
    }
    boolean multiPhaseCheck = fluid.doMultiPhaseCheck();
    try {
      fluid.setMultiPhaseCheck(multiPhaseCheck || canSplitLiquid);
      return searchGasVolumeFraction(gasVolumeFraction);
    } finally {
      fluid.setMultiPhaseCheck(multiPhaseCheck);
    }
  }

  /**
   * Steps down from the true vapor pressure until there is enough gas, and then closes the interval.
   *
   * <p>
   * The next pressure comes from a straight line through the two ends (regula falsi). When one end stays in place, its
   * weight is halved (the Illinois rule), and when the interval still shrinks slowly, it is halved. This is fast for
   * wide mixtures and safe for narrow ones, where the gas share goes from 0 to 1 over a very small pressure range.
   * </p>
   *
   * @param target wanted gas volume fraction
   * @return pressure in bara
   */
  private double searchGasVolumeFraction(double target) {
    double high = trueVaporPressure;
    double highError = -target;
    double low = high;
    double lowError = highError;
    double step = 0.95;
    while (lowError < 0.0) {
      high = low;
      highError = lowError;
      low *= step;
      step = Math.max(0.5, step * step);
      if (low < MINIMUM_PRESSURE) {
        throw new IllegalStateException("No pressure gives a gas volume fraction of " + target);
      }
      lowError = calculateGasVolumeFraction(low) - target;
    }

    double pressure = low;
    double error = lowError;
    double lowWeight = lowError;
    double highWeight = highError;
    int previousMovedEnd = 0;
    for (int iteration = 1; iteration <= MAX_ITERATIONS; iteration++) {
      if (Math.abs(error) <= VOLUME_FRACTION_TOLERANCE) {
        return pressure;
      }
      if (high - low <= PRESSURE_TOLERANCE * high) {
        // Here the gas share jumps past the target, or the flashes are not more exact than this. A jump is only
        // possible
        // where the gas appears, for example for pentane with water. At a lower pressure a flash has missed the gas.
        if (Math.abs(error) > ACCEPTED_VOLUME_FRACTION_ERROR
            && low < (1.0 - MAXIMUM_JUMP_DISTANCE) * trueVaporPressure) {
          throw new IllegalStateException("The flashes near " + low + " bara do not agree");
        }
        return low;
      }
      double width = high - low;
      boolean halve = iteration % 3 == 0;
      pressure = halve ? low + 0.5 * width : low + width * lowWeight / (lowWeight - highWeight);
      if (!(pressure > low && pressure < high)) {
        pressure = low + 0.5 * width;
      }
      error = calculateGasVolumeFraction(pressure) - target;
      if (error >= 0.0) {
        low = pressure;
        lowWeight = error;
        highWeight = previousMovedEnd == -1 ? 0.5 * highWeight : highWeight;
        previousMovedEnd = -1;
      } else {
        high = pressure;
        highWeight = error;
        lowWeight = previousMovedEnd == 1 ? 0.5 * lowWeight : lowWeight;
        previousMovedEnd = 1;
      }
    }
    throw new IllegalStateException("The search for a gas volume fraction of " + target + " did not converge");
  }

  /**
   * Finds the pressure where gas disappears, from an estimate. Growing steps find an interval with gas at the low end
   * only, and halving makes it small.
   *
   * @param estimate estimated pressure in bara
   * @return pressure in bara, the middle of the final interval
   * @throws IllegalStateException if the gas does not disappear as the last bubble in a liquid. A dense gas can change
   * name to liquid without any phase change, and a wet gas can leave the two-phase area as gas.
   */
  private double searchGasOnset(double estimate) {
    double low = estimate;
    double high = estimate;
    double step = 1.01;
    if (hasGas(estimate)) {
      do {
        low = high;
        high *= step;
        step *= step;
      } while (hasGas(requirePressure(high)));
    } else {
      do {
        high = low;
        low /= step;
        step *= step;
      } while (!hasGas(requirePressure(low)));
    }
    while (high - low > GAS_ONSET_TOLERANCE * high) {
      double middle = 0.5 * (low + high);
      if (hasGas(middle)) {
        low = middle;
      } else {
        high = middle;
      }
    }
    if (!hasGas(low) || fluid.getNumberOfPhases() < 2 || fluid.getBeta(findGasPhase()) > 0.5) {
      throw new IllegalStateException("The fluid is not a liquid at " + fluid.getTemperature() + " K");
    }
    return 0.5 * (low + high);
  }

  /**
   * Estimates the vapor pressure from the vapor pressures of the components.
   *
   * <p>
   * The components of the oil contribute in proportion to their amount (Raoult's law). Oil and aqueous components
   * hardly dissolve in each other, so each aqueous component contributes as if it was alone in the other liquid. The
   * Wilson equation gives the vapor pressure of a component from its critical point and acentric factor.
   * </p>
   *
   * @return estimated vapor pressure in bara
   */
  private double estimateVaporPressure() {
    double temperature = fluid.getTemperature();
    double aqueousFraction = calculateAqueousFraction(fluid);
    double oilPressure = 0.0;
    double aqueousPressure = 0.0;
    for (int i = 0; i < fluid.getNumberOfComponents(); i++) {
      ComponentInterface component = fluid.getComponent(i);
      double moleFraction = component.getNumberOfmoles() / fluid.getTotalNumberOfMoles();
      double componentPressure = component.getPC()
          * Math.exp(5.373 * (1.0 + component.getAcentricFactor()) * (1.0 - component.getTC() / temperature));
      if (isAqueousComponent(component)) {
        aqueousPressure += moleFraction / aqueousFraction * componentPressure;
      } else {
        oilPressure += moleFraction / (1.0 - aqueousFraction) * componentPressure;
      }
    }
    return oilPressure + aqueousPressure;
  }

  /**
   * Calculates the share of water, glycol and methanol. The amounts are used, because the mole fractions of a fluid are
   * not set before its first flash.
   *
   * @param fluid fluid to look at
   * @return mole fraction of the aqueous components
   */
  private static double calculateAqueousFraction(SystemInterface fluid) {
    double moles = 0.0;
    for (int i = 0; i < fluid.getNumberOfComponents(); i++) {
      if (isAqueousComponent(fluid.getComponent(i))) {
        moles += fluid.getComponent(i).getNumberOfmoles();
      }
    }
    return moles / fluid.getTotalNumberOfMoles();
  }

  /**
   * Checks if a component can form a separate liquid beside the oil.
   *
   * @param component component to look at
   * @return true for water, glycol and methanol
   */
  private static boolean isAqueousComponent(ComponentInterface component) {
    for (String name : AQUEOUS_COMPONENTS) {
      if (name.equals(component.getComponentName())) {
        return true;
      }
    }
    return false;
  }

  /**
   * Runs the bubble point flash for a single liquid.
   *
   * @return bubble point pressure in bara, or NaN if there is none
   */
  private double calculateBubblePointPressure() {
    fluid.setPressure(ThermodynamicConstantsInterface.referencePressure);
    try {
      operations.bubblePointPressureFlash(false);
      return fluid.getPressure();
    } catch (IsNaNException ex) {
      return Double.NaN;
    }
  }

  /**
   * Checks that a calculated bubble point is the pressure where the last gas disappears.
   *
   * <p>
   * Just below it there must be gas. When the liquid can split in two, there must also be only one liquid and little
   * gas. Two liquids mean free water, where the single-liquid bubble point is not valid. Much gas means that the oil
   * has evaporated and only water is liquid.
   * </p>
   *
   * @param bubblePointPressure calculated bubble point pressure in bara
   * @return true if the bubble point is valid
   */
  private boolean isGasOnset(double bubblePointPressure) {
    boolean gasBelow = hasGas(bubblePointPressure * (1.0 - BUBBLE_POINT_CHECK_STEP));
    if (canSplitLiquid) {
      return gasBelow && fluid.getNumberOfPhases() == 2 && fluid.getBeta(findGasPhase()) < 0.5;
    }
    return gasBelow || hasGas(bubblePointPressure * (1.0 - SECOND_BUBBLE_POINT_CHECK_STEP));
  }

  /**
   * Flashes the fluid and checks if there is gas.
   *
   * @param pressure pressure in bara
   * @return true if there is a gas phase
   */
  private boolean hasGas(double pressure) {
    flash(pressure);
    return findGasPhase() >= 0;
  }

  /**
   * Flashes the fluid and calculates the gas share of the volume. The volumes include the volume correction of the
   * equation of state, because the ratio is defined for real volumes.
   *
   * @param pressure pressure in bara
   * @return gas volume divided by total volume, from 0 to 1
   */
  private double calculateGasVolumeFraction(double pressure) {
    flash(pressure);
    int gasPhase = findGasPhase();
    if (gasPhase < 0) {
      return 0.0;
    }
    if (fluid.getNumberOfPhases() == 1) {
      return 1.0;
    }
    fluid.initPhysicalProperties("density");
    double fraction = fluid.getCorrectedVolumeFraction(gasPhase);
    if (!(fraction >= 0.0 && fraction <= 1.0)) {
      throw new IllegalStateException("The flash at " + pressure + " bara gave no valid phase volumes");
    }
    return fraction;
  }

  /**
   * Finds the gas phase of the flashed fluid.
   *
   * @return phase number, or -1 if there is no gas
   */
  private int findGasPhase() {
    for (int phaseNumber = 0; phaseNumber < fluid.getNumberOfPhases(); phaseNumber++) {
      PhaseInterface phase = fluid.getPhase(phaseNumber);
      if (phase.getType() == PhaseType.GAS) {
        return phaseNumber;
      }
    }
    return -1;
  }

  /**
   * Runs a flash at the given pressure and the temperature of the solver.
   *
   * @param pressure pressure in bara
   */
  private void flash(double pressure) {
    fluid.setPressure(pressure);
    operations.TPflash();
  }

  /**
   * Checks if one component is the whole fluid.
   *
   * @return true for a pure component
   */
  private boolean isPureComponent() {
    int components = 0;
    for (double moleFraction : fluid.getMolarComposition()) {
      if (moleFraction > PURE_COMPONENT_TOLERANCE) {
        components++;
      }
    }
    return components == 1;
  }

  /**
   * Checks that a number can be a pressure.
   *
   * @param pressure pressure in bara
   * @return true if the pressure is finite and positive
   */
  private static boolean isValidPressure(double pressure) {
    return Double.isFinite(pressure) && pressure > 0.0;
  }

  /**
   * Returns the pressure, or stops the search if the number cannot be a pressure.
   *
   * @param pressure pressure in bara
   * @return the same pressure
   * @throws IllegalStateException if the pressure is not finite and positive, or below the lowest pressure tried
   */
  private static double requirePressure(double pressure) {
    if (!isValidPressure(pressure) || pressure < MINIMUM_PRESSURE) {
      throw new IllegalStateException("No vapor pressure was found");
    }
    return pressure;
  }
}
