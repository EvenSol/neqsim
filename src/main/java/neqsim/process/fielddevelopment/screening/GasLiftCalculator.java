package neqsim.process.fielddevelopment.screening;

import java.io.Serializable;
import java.util.ArrayList;
import java.util.List;
import neqsim.process.equipment.pipeline.VoidFractionCorrelations;
import neqsim.pvtsimulation.util.ZFactorCorrelations;
import neqsim.thermo.ThermodynamicConstantsInterface;
import neqsim.util.unit.LengthUnit;
import neqsim.util.unit.PressureUnit;
import neqsim.util.unit.TemperatureUnit;

/**
 * Gas lift design and optimization calculator.
 *
 * <p>
 * This class implements comprehensive gas lift calculations for artificial lift screening and design, including:
 * <ul>
 * <li><b>GLR optimization:</b> Optimal gas-liquid ratio for maximum production</li>
 * <li><b>Valve spacing:</b> Unloading and operating valve depths</li>
 * <li><b>Performance curves:</b> Production rate vs. injection rate</li>
 * <li><b>Gas lift power:</b> Energy requirements for gas compression</li>
 * <li><b>Economic screening:</b> Cost vs. benefit analysis</li>
 * </ul>
 *
 * <h2>Gas Lift Theory</h2>
 * <p>
 * Gas lift reduces the hydrostatic head in the production tubing by injecting gas to lighten the fluid column. The
 * pressure balance is:
 * </p>
 * <p>
 * <code>P_reservoir - q / PI = P_wellhead + ΔP_friction + ΔP_hydrostatic</code>
 * </p>
 * <p>
 * More gas lowers the mixture density, but it also raises the velocity and therefore the friction. The tubing is
 * integrated from the wellhead down. Each segment uses the Hall-Yarborough compressibility factor, the
 * Woldesemayat-Ghajar (2007) drift-flux holdup and the Haaland friction factor at local pressure and temperature.
 * </p>
 *
 * <h2>Basis and Limits</h2>
 * <ul>
 * <li>All rates are <b>liquid</b> rates, oil plus water. Multiply by (1 - water cut) to get the oil rate.</li>
 * <li>All gas-liquid ratios, including the formation GOR, are Sm3 gas per Sm3 <b>liquid</b>. For a wet well, set the
 * formation GOR to the produced gas-oil ratio times (1 - water cut).</li>
 * <li>All gas is treated as free gas. Gas dissolved in the oil and oil shrinkage are not modelled.</li>
 * <li>Lift gas is assumed to enter at the bottom of the tubing.</li>
 * </ul>
 *
 * <h2>Optimal GLR</h2>
 * <p>
 * Production increases with gas injection until friction losses dominate. The optimal GLR is the point on the
 * performance curve with the highest liquid rate. Compression cost is not part of that choice.
 * </p>
 *
 * <h2>Usage Example</h2>
 *
 * <pre>{@code
 * GasLiftCalculator calc = new GasLiftCalculator();
 * calc.setReservoirPressure(250.0, "bara");
 * calc.setReservoirTemperature(85.0, "C");
 * calc.setWellheadPressure(20.0, "bara");
 * calc.setWellDepth(3000.0, "m");
 * calc.setTubingID(0.1, "m");
 * calc.setProductivityIndex(5.0); // Sm3/day/bar
 * calc.setOilGravity(35.0, "API");
 * calc.setWaterCut(0.3);
 * calc.setFormationGOR(100.0); // Sm3/Sm3
 *
 * GasLiftResult result = calc.calculate();
 * System.out.println("Optimal GLR: " + result.getOptimalGLR() + " Sm3/Sm3");
 * System.out.println("Liquid rate: " + result.getOilRate() + " Sm3/day");
 * System.out.println("Injection rate: " + result.getInjectionRate() + " MSm3/day");
 * System.out.println("Compression power: " + result.getCompressionPower() + " kW");
 * }</pre>
 *
 * @author ESOL
 * @version 1.0
 * @see ArtificialLiftScreener
 */
public class GasLiftCalculator implements Serializable {
  private static final long serialVersionUID = 1000L;

  // Physical constants
  private static final double GRAVITY = 9.81; // m/s²
  private static final double GAS_CONSTANT = 8.314; // J/(mol·K)
  private static final double STANDARD_PRESSURE = 1.01325; // bara
  private static final double STANDARD_TEMPERATURE = 288.15; // K (15°C)
  private static final double SECONDS_PER_DAY = 86400.0;

  // Constant fluid properties of the screening model
  private static final double PSEUDO_CRITICAL_PRESSURE = 46.0; // bara, typical lean natural gas
  private static final double PSEUDO_CRITICAL_TEMPERATURE = 190.0; // K, typical lean natural gas
  private static final double LIQUID_VISCOSITY = 0.001; // Pa·s (1 cP)
  private static final double GAS_VISCOSITY = 0.00002; // Pa·s (0.02 cP)
  /** Typical gas-oil interfacial tension in N/m. The drift velocity depends only on its fourth root. */
  private static final double INTERFACIAL_TENSION = 0.02;
  private static final double VERTICAL_INCLINATION_DEG = 90.0;

  // Numerical settings
  private static final int TUBING_SEGMENTS = 20;
  /** Number of equal rate steps used to bracket the operating point. */
  private static final int BRACKET_STEPS = 40;
  /** Ratio between two trial rates near zero, where equal steps are too coarse. */
  private static final double LOW_RATE_STEP_RATIO = 0.8;
  /** A well that cannot carry this fraction of its open-flow rate is reported as dead. */
  private static final double LOWEST_RATE_FRACTION = 1.0e-3;
  /** Allowed difference between inflow and tubing pressure at the operating point, in bar. */
  private static final double PRESSURE_TOLERANCE_BAR = 1.0e-3;
  private static final int MAX_SOLVER_ITERATIONS = 100;

  // Well parameters
  private double reservoirPressure = 250.0; // bara
  private double reservoirTemperature = 358.15; // K
  private double wellheadPressure = 20.0; // bara
  private double wellheadTemperature = 313.15; // K
  private double wellDepth = 3000.0; // m (TVD)
  private double tubingID = 0.1; // m
  private double tubingRoughness = 4.5e-5; // m (relative roughness)

  // Reservoir/fluid parameters
  private double productivityIndex = 5.0; // Sm3/day/bar
  private double bubblePointPressure = 180.0; // bara
  private double oilDensityStd = 850.0; // kg/m³ at standard conditions
  private double waterDensity = 1020.0; // kg/m³
  private double gasMolecularWeight = 20.0; // kg/kmol
  private double formationGOR = 100.0; // Sm3/Sm3
  private double waterCut = 0.3; // fraction

  // Gas lift system parameters
  private double injectionPressure = 100.0; // bara (available at surface)
  private double injectionTemperature = 313.15; // K
  private double valveSpacing = 300.0; // m default
  private double valvePressureDrop = 3.0; // bar per valve
  private int maxValves = 8;
  private double compressorEfficiency = 0.75;
  /** Null preserves the 5 bara supply assumption for existing and previously serialized screens. */
  private Double compressorSuctionBara;

  // Calculated results
  private double optimalGLR = 0.0;
  private double maxProductionRate = 0.0;
  private double injectionRateAtOptimal = 0.0;
  private double compressionPower = 0.0;
  private List<ValvePosition> valvePositions = new ArrayList<>();
  private List<PerformancePoint> performanceCurve = new ArrayList<>();

  /**
   * Creates a new gas lift calculator with default parameters.
   */
  public GasLiftCalculator() {
    // Default constructor
  }

  /**
   * Performs complete gas lift calculation.
   *
   * @return gas lift result with all calculated values
   * @throws IllegalArgumentException if a well parameter is not finite or has no physical meaning
   */
  public GasLiftResult calculate() {
    validateWellInput();

    // 1. Generate performance curve (production vs. GLR)
    generatePerformanceCurve();

    // 2. Natural flow is the first curve point, which has no lift gas. Using the same tubing model for both rates
    // makes the reported increase the effect of the lift gas alone.
    double naturalFlowRate = performanceCurve.get(0).productionRate;

    // 3. Find optimal GLR
    findOptimalGLR();

    // 4. Calculate valve positions for unloading
    calculateValvePositions();

    // 5. Calculate compression power
    calculateCompressionPower();

    // Build result
    GasLiftResult result = new GasLiftResult();
    result.naturalFlowRate = naturalFlowRate;
    result.optimalGLR = this.optimalGLR;
    result.oilRateAtOptimal = this.maxProductionRate;
    result.injectionRateAtOptimal = this.injectionRateAtOptimal;
    result.compressionPower = this.compressionPower;
    result.valvePositions = new ArrayList<>(this.valvePositions);
    result.performanceCurve = new ArrayList<>(this.performanceCurve);
    result.liftIncrease = naturalFlowRate > 0 ? (maxProductionRate / naturalFlowRate - 1.0) * 100.0 : Double.MAX_VALUE;
    result.feasible = maxProductionRate > naturalFlowRate && injectionRateAtOptimal > 0;

    return result;
  }

  /**
   * Refuse input that would otherwise give a meaningless rate without any warning.
   *
   * @throws IllegalArgumentException if a well parameter is not finite or has no physical meaning
   */
  private void validateWellInput() {
    requirePositive(reservoirPressure, "Reservoir pressure (bara)");
    requirePositive(reservoirTemperature, "Reservoir temperature (K)");
    requirePositive(wellheadPressure, "Wellhead pressure (bara)");
    requirePositive(wellDepth, "Well depth (m)");
    requirePositive(tubingID, "Tubing inner diameter (m)");
    requirePositive(productivityIndex, "Productivity index (Sm3/day/bar)");
    requirePositive(oilDensityStd, "Oil density (kg/m3)");
    if (!Double.isFinite(waterCut)) {
      throw new IllegalArgumentException("Water cut must be finite, but is " + waterCut);
    }
    if (!Double.isFinite(formationGOR) || formationGOR < 0.0) {
      throw new IllegalArgumentException("Formation GOR must be finite and not negative, but is " + formationGOR);
    }
  }

  /**
   * Check that one input value is finite and above zero.
   *
   * @param value value to check
   * @param description name and unit used in the error message
   * @throws IllegalArgumentException if the value is not finite and positive
   */
  private static void requirePositive(double value, String description) {
    if (!Double.isFinite(value) || value <= 0.0) {
      throw new IllegalArgumentException(description + " must be finite and positive, but is " + value);
    }
  }

  /**
   * Generates performance curve: production rate vs. total GLR.
   */
  private void generatePerformanceCurve() {
    performanceCurve.clear();

    // Test GLR range from formation GOR to 10x formation GOR
    double minGLR = formationGOR;
    double maxGLR = Math.max(formationGOR * 10, 2000.0);
    int points = 50;

    for (int i = 0; i <= points; i++) {
      double testGLR = minGLR + (maxGLR - minGLR) * i / points;
      double productionRate = calculateProductionAtGLR(testGLR);

      PerformancePoint point = new PerformancePoint();
      point.totalGLR = testGLR;
      point.productionRate = productionRate;
      point.injectionGLR = testGLR - formationGOR;
      point.injectionRate = productionRate * (testGLR - formationGOR) / 1e6; // MSm3/day

      performanceCurve.add(point);
    }
  }

  /**
   * Calculates the stable production rate at a given total GLR.
   *
   * <p>
   * The well produces where the inflow pressure equals the pressure needed at the bottom of the tubing. At low rates
   * gas slips past the liquid and the column gets heavy, so the two pressures can be equal at two rates. Only the
   * higher rate is stable. The search therefore steps down from the open-flow rate until the inflow can carry the
   * tubing, and then solves for the rate inside that step. A plain bisection over the full range can miss the higher
   * rate and report a dead well.
   * </p>
   *
   * @param totalGLR total gas-liquid ratio (Sm3/Sm3)
   * @return production rate (Sm3/day liquid), or zero if the well cannot flow
   */
  private double calculateProductionAtGLR(double totalGLR) {
    double tooHighRate = productivityIndex * reservoirPressure; // open-flow rate
    double rateStep = tooHighRate / BRACKET_STEPS;
    double lowestRate = tooHighRate * LOWEST_RATE_FRACTION;
    while (tooHighRate > lowestRate) {
      // Equal steps, then shorter and shorter ones, because a weak well can flow in a narrow range of low rates only.
      double rate = Math.max(tooHighRate - rateStep, tooHighRate * LOW_RATE_STEP_RATIO);
      double inflowPressure = calculateInflowPressure(rate);
      if (calculateBHPfromVLP(rate, totalGLR, inflowPressure) <= inflowPressure) {
        return solveOperatingRate(rate, tooHighRate, totalGLR);
      }
      tooHighRate = rate;
    }
    return 0.0;
  }

  /**
   * Finds the operating rate between a rate the well can carry and a rate it cannot carry.
   *
   * <p>
   * Uses the Illinois method: a straight line between the two ends gives the next rate, which then replaces the end
   * with the same sign. When one end stays in place twice, its pressure difference is halved, so that both ends move.
   * The solution always stays between the two ends, and it needs far fewer tubing calculations than bisection.
   * </p>
   *
   * @param carriedRate rate with a pressure surplus (Sm3/day)
   * @param tooHighRate rate with a pressure deficit (Sm3/day)
   * @param totalGLR total gas-liquid ratio (Sm3/Sm3)
   * @return operating rate (Sm3/day liquid)
   * @throws IllegalStateException if the operating point is not found
   */
  private double solveOperatingRate(double carriedRate, double tooHighRate, double totalGLR) {
    double low = carriedRate;
    double high = tooHighRate;
    double lowSurplus = calculatePressureSurplus(low, totalGLR);
    double highSurplus = calculatePressureSurplus(high, totalGLR);
    int unchangedEnd = 0; // 1 when the low end was kept in the last step, -1 when the high end was kept
    for (int iteration = 0; iteration < MAX_SOLVER_ITERATIONS; iteration++) {
      double rate = (low * highSurplus - high * lowSurplus) / (highSurplus - lowSurplus);
      double surplus = calculatePressureSurplus(rate, totalGLR);
      if (Math.abs(surplus) < PRESSURE_TOLERANCE_BAR) {
        return rate;
      }
      if (surplus > 0.0) {
        low = rate;
        lowSurplus = surplus;
        highSurplus = unchangedEnd == -1 ? 0.5 * highSurplus : highSurplus;
        unchangedEnd = -1;
      } else {
        high = rate;
        highSurplus = surplus;
        lowSurplus = unchangedEnd == 1 ? 0.5 * lowSurplus : lowSurplus;
        unchangedEnd = 1;
      }
    }
    throw new IllegalStateException("No operating point found for a gas-liquid ratio of " + totalGLR + " Sm3/Sm3");
  }

  /**
   * Calculates the bottom-hole pressure that the reservoir delivers at a given rate.
   *
   * @param liquidRate liquid rate (Sm3/day)
   * @return inflow pressure (bara)
   */
  private double calculateInflowPressure(double liquidRate) {
    return reservoirPressure - liquidRate / productivityIndex;
  }

  /**
   * Calculates how much the inflow pressure exceeds the pressure the tubing needs.
   *
   * @param liquidRate liquid rate (Sm3/day)
   * @param totalGLR total gas-liquid ratio (Sm3/Sm3)
   * @return inflow pressure minus tubing pressure at the bottom of the well (bar)
   */
  private double calculatePressureSurplus(double liquidRate, double totalGLR) {
    return calculateInflowPressure(liquidRate) - calculateBHPfromVLP(liquidRate, totalGLR, Double.POSITIVE_INFINITY);
  }

  /**
   * Calculates bottom-hole pressure from VLP (vertical lift performance).
   *
   * <p>
   * The pressure only increases on the way down. When only the sign of the pressure difference matters, the integration
   * can stop at the inflow pressure, because the rate is then already known to be too high. This skips most of the work
   * for the high trial rates.
   * </p>
   *
   * @param liquidRate liquid rate (Sm3/day)
   * @param totalGLR total GLR (Sm3/Sm3)
   * @param pressureLimit pressure at which the integration can stop (bara)
   * @return bottom-hole pressure (bara), or the first pressure above the limit
   */
  private double calculateBHPfromVLP(double liquidRate, double totalGLR, double pressureLimit) {
    double segmentLength = wellDepth / TUBING_SEGMENTS;
    double pressure = wellheadPressure;
    double temperatureGradient = (reservoirTemperature - wellheadTemperature) / wellDepth;

    for (int i = 0; i < TUBING_SEGMENTS && pressure <= pressureLimit; i++) {
      double temperature = wellheadTemperature + temperatureGradient * (i + 0.5) * segmentLength;
      // Midpoint method: estimate the pressure in the middle of the segment and use the gradient there. The gas
      // density changes a lot along the tubing, so the gradient at the top does not represent the whole segment.
      double topGradient = calculatePressureGradient(liquidRate, totalGLR, pressure, temperature);
      double middlePressure = pressure + 0.5 * topGradient * segmentLength;
      pressure += calculatePressureGradient(liquidRate, totalGLR, middlePressure, temperature) * segmentLength;
    }
    return pressure;
  }

  /**
   * Calculates the total pressure gradient, hydrostatic plus friction, at local conditions.
   *
   * @param liquidRate liquid rate (Sm3/day)
   * @param totalGLR total GLR (Sm3/Sm3)
   * @param pressure pressure (bara)
   * @param temperature temperature (K)
   * @return pressure gradient (bar/m), positive downwards
   */
  private double calculatePressureGradient(double liquidRate, double totalGLR, double pressure, double temperature) {
    double zFactor = calculateZfactor(pressure, temperature);
    double gasDensity = calculateGasDensity(pressure, temperature, zFactor);
    double liquidDensity = calculateLiquidDensity(temperature);

    double area = Math.PI * tubingID * tubingID / 4.0;
    double liquidVelocity = liquidRate / SECONDS_PER_DAY / area;
    double gasVelocity = liquidVelocity * totalGLR * calculateGasVolumeFactor(pressure, temperature, zFactor);

    double holdup = calculateLiquidHoldup(gasVelocity, liquidVelocity, liquidDensity, gasDensity, pressure);
    double mixtureDensity = holdup * liquidDensity + (1.0 - holdup) * gasDensity;
    double mixtureViscosity = holdup * LIQUID_VISCOSITY + (1.0 - holdup) * GAS_VISCOSITY;
    double friction = calculateFrictionGradient(liquidVelocity + gasVelocity, mixtureDensity, mixtureViscosity);
    return (mixtureDensity * GRAVITY + friction) / 1.0e5;
  }

  /**
   * Calculates liquid density with a simple thermal expansion of the oil.
   *
   * @param temperature temperature (K)
   * @return density of the oil and water mixture (kg/m³)
   */
  private double calculateLiquidDensity(double temperature) {
    double oilDensity = oilDensityStd * (1 - 0.0005 * (temperature - STANDARD_TEMPERATURE));
    return (1 - waterCut) * oilDensity + waterCut * waterDensity;
  }

  /**
   * Calculates gas density from the real gas law.
   *
   * @param pressure pressure (bara)
   * @param temperature temperature (K)
   * @param zFactor gas compressibility factor
   * @return gas density (kg/m³)
   */
  private double calculateGasDensity(double pressure, double temperature, double zFactor) {
    return pressure * 1e5 * gasMolecularWeight / (zFactor * GAS_CONSTANT * temperature * 1000.0);
  }

  /**
   * Calculates the volume that one standard cubic metre of gas takes at local conditions.
   *
   * @param pressure pressure (bara)
   * @param temperature temperature (K)
   * @param zFactor gas compressibility factor
   * @return gas volume factor (m³/Sm³)
   */
  private static double calculateGasVolumeFactor(double pressure, double temperature, double zFactor) {
    return STANDARD_PRESSURE / pressure * temperature / STANDARD_TEMPERATURE * zFactor;
  }

  /**
   * Calculates the gas compressibility factor with the Hall-Yarborough correlation.
   *
   * @param pressure pressure (bara)
   * @param temperature temperature (K)
   * @return Z-factor
   */
  static double calculateZfactor(double pressure, double temperature) {
    return ZFactorCorrelations.hallYarborough(temperature / PSEUDO_CRITICAL_TEMPERATURE,
        pressure / PSEUDO_CRITICAL_PRESSURE);
  }

  /**
   * Calculates liquid holdup with the Woldesemayat-Ghajar drift-flux correlation.
   *
   * <p>
   * The holdup goes to one without gas. It approaches the volume fraction of the flowing liquid when the gas velocity
   * is much higher than the drift velocity.
   * </p>
   *
   * @param gasVelocity superficial gas velocity (m/s)
   * @param liquidVelocity superficial liquid velocity (m/s)
   * @param liquidDensity liquid density (kg/m³)
   * @param gasDensity gas density (kg/m³)
   * @param pressure pressure (bara)
   * @return liquid holdup (fraction)
   */
  double calculateLiquidHoldup(double gasVelocity, double liquidVelocity, double liquidDensity, double gasDensity,
      double pressure) {
    return 1.0 - VoidFractionCorrelations.woldesemayatGhajar(gasVelocity, liquidVelocity, liquidDensity, gasDensity,
        INTERFACIAL_TENSION, tubingID, VERTICAL_INCLINATION_DEG, pressure);
  }

  /**
   * Calculates friction pressure gradient for the gas and liquid mixture.
   *
   * @param mixtureVelocity sum of the superficial gas and liquid velocities (m/s)
   * @param mixtureDensity mixture density (kg/m³)
   * @param mixtureViscosity mixture viscosity (Pa·s)
   * @return friction gradient (Pa/m)
   */
  private double calculateFrictionGradient(double mixtureVelocity, double mixtureDensity, double mixtureViscosity) {
    if (mixtureVelocity <= 0.0) {
      return 0.0;
    }
    double reynolds = mixtureDensity * mixtureVelocity * tubingID / mixtureViscosity;
    return calculateFrictionFactor(reynolds) * mixtureDensity * mixtureVelocity * mixtureVelocity / (2.0 * tubingID);
  }

  /**
   * Calculates Darcy friction factor using Colebrook-White equation.
   *
   * @param reynolds Reynolds number
   * @return friction factor
   */
  private double calculateFrictionFactor(double reynolds) {
    if (reynolds < 2300) {
      // Laminar flow
      return 64.0 / reynolds;
    }

    // Turbulent flow - Colebrook-White (Haaland approximation)
    double relRoughness = tubingRoughness / tubingID;
    double term1 = Math.pow(relRoughness / 3.7, 1.11);
    double term2 = 6.9 / reynolds;

    double f = Math.pow(-1.8 * Math.log10(term1 + term2), -2);

    return Math.max(0.008, Math.min(f, 0.1));
  }

  /**
   * Finds optimal GLR that maximizes production.
   */
  private void findOptimalGLR() {
    double maxRate = 0.0;
    double optGLR = formationGOR;

    for (PerformancePoint point : performanceCurve) {
      if (point.productionRate > maxRate) {
        maxRate = point.productionRate;
        optGLR = point.totalGLR;
      }
    }

    this.optimalGLR = optGLR;
    this.maxProductionRate = maxRate;
    this.injectionRateAtOptimal = maxRate * (optGLR - formationGOR) / 1e6; // MSm3/day
  }

  /**
   * Calculates valve positions for gas lift unloading.
   *
   * <p>
   * Uses the Timmerman method for unloading valve design:
   * <ul>
   * <li>First valve: Positioned to unload kill fluid</li>
   * <li>Subsequent valves: Spaced for progressive unloading</li>
   * <li>Operating valve: Deepest valve, typically near perforations</li>
   * </ul>
   */
  private void calculateValvePositions() {
    valvePositions.clear();

    // Kill fluid gradient (heavier than production fluid)
    double killFluidDensity = 1200.0; // kg/m³
    double killFluidGradient = killFluidDensity * GRAVITY / 1e5; // bar/m

    // Available injection pressure at surface
    double surfaceInjPressure = injectionPressure;

    // Safety factor for valve setting
    double safetyFactor = 0.9;

    double productionGradient = calculateAverageProductionGradient();

    double currentDepth = 0.0;
    int valveNumber = 0;

    while (currentDepth < wellDepth && valveNumber < maxValves) {
      valveNumber++;

      // Calculate valve depth based on available injection pressure
      if (valveNumber == 1) {
        // First valve: unload from static conditions
        double availablePressure = surfaceInjPressure * safetyFactor;

        // Find depth where injection can overcome kill fluid
        double valveDepth = (availablePressure - wellheadPressure) / killFluidGradient;
        valveDepth = Math.min(valveDepth, wellDepth);

        currentDepth = valveDepth;
      } else {
        // Subsequent valves: spaced based on production gradient
        double availablePressure = surfaceInjPressure * safetyFactor - valvePressureDrop * (valveNumber - 1);

        double nextValveDepth = currentDepth
            + (availablePressure - wellheadPressure - productionGradient * currentDepth) / productionGradient;

        nextValveDepth = Math.min(nextValveDepth, wellDepth);
        nextValveDepth = Math.max(nextValveDepth, currentDepth + 50); // Min 50m spacing

        currentDepth = nextValveDepth;
      }

      ValvePosition valve = new ValvePosition();
      valve.valveNumber = valveNumber;
      valve.depth = currentDepth;
      valve.openingPressure = surfaceInjPressure * safetyFactor - (valveNumber - 1) * 1.5; // Decrease
      // for
      // each
      // valve
      valve.closingPressure = valve.openingPressure - 0.5;
      valve.isOperatingValve = (currentDepth >= wellDepth * 0.95);

      valvePositions.add(valve);

      if (valve.isOperatingValve) {
        break;
      }
    }
  }

  /**
   * Calculates the flowing pressure gradient of the well without lift gas, at average pressure and temperature.
   *
   * <p>
   * The holdup depends on the rate. The natural rate is used when the well flows by itself, otherwise the best rate
   * with gas lift.
   * </p>
   *
   * @return flowing gradient (bar/m)
   */
  private double calculateAverageProductionGradient() {
    double naturalRate = performanceCurve.get(0).productionRate;
    double rate = naturalRate > 0.0 ? naturalRate : maxProductionRate;
    double averagePressure = (wellheadPressure + reservoirPressure) / 2.0;
    double averageTemperature = (wellheadTemperature + reservoirTemperature) / 2.0;
    return calculatePressureGradient(rate, formationGOR, averagePressure, averageTemperature);
  }

  /**
   * Estimate single-stage ideal gas compressor power in kW at standard suction temperature. See NASA Glenn,
   * <a href="https://www.grc.nasa.gov/www/k-12/airplane/compth.html">Compressor Thermodynamics</a>, specific work
   * equation. With constant heat capacity ratio k, cp = kR/(k-1). For this screening assumption the inlet pressure
   * times actual volume flow equals the standard pressure times standard volume flow. Suction pressure therefore enters
   * only the pressure ratio.
   */
  private void calculateCompressionPower() {
    double suctionBara = compressorSuctionBara == null ? 5.0 : compressorSuctionBara;
    if (injectionRateAtOptimal <= 0.0 || injectionPressure <= suctionBara) {
      compressionPower = 0.0;
      return;
    }

    double standardFlow = injectionRateAtOptimal * 1e6 / 86400.0; // MSm3/day to Sm3/s
    double standardPressurePa = ThermodynamicConstantsInterface.referencePressure * 1e5;
    double k = 1.3;
    double exponent = (k - 1.0) / k;
    // expm1 retains precision when only a small pressure boost is needed.
    double temperatureRiseRatio = Math.expm1(exponent * Math.log(injectionPressure / suctionBara));
    double isentropicWatts = standardPressurePa * standardFlow * temperatureRiseRatio / exponent;
    compressionPower = isentropicWatts / (compressorEfficiency * 1000.0);
  }

  /**
   * Convert and validate the gas supply pressure for both lift screens.
   *
   * @param pressure suction pressure
   * @param unit pressure unit
   * @return absolute pressure in bar
   * @throws IllegalArgumentException if the absolute pressure is nonpositive or nonfinite
   */
  static double suctionPressureBara(double pressure, String unit) {
    double bara = PressureUnit.convert(pressure, unit, "bara");
    if (!Double.isFinite(bara) || bara <= 0.0) {
      throw new IllegalArgumentException("Compressor suction pressure must be finite and positive in bara");
    }
    return bara;
  }

  /**
   * Set the lift-gas compressor inlet pressure independently of the producing wellhead. Default is 5 bara.
   *
   * @param pressure gas supply pressure
   * @param unit pressure unit
   * @return this for chaining
   * @throws IllegalArgumentException if the absolute pressure is nonpositive or nonfinite
   */
  public GasLiftCalculator setCompressorSuctionPressure(double pressure, String unit) {
    compressorSuctionBara = suctionPressureBara(pressure, unit);
    return this;
  }

  // ===================== Setters =====================

  /**
   * Sets reservoir pressure.
   *
   * @param pressure pressure value
   * @param unit pressure unit ("bara", "psia", etc.)
   * @return this for chaining
   */
  public GasLiftCalculator setReservoirPressure(double pressure, String unit) {
    this.reservoirPressure = PressureUnit.convert(pressure, unit, "bara");
    return this;
  }

  /**
   * Sets reservoir temperature.
   *
   * @param temperature temperature value
   * @param unit temperature unit ("K", "C", "F")
   * @return this for chaining
   */
  public GasLiftCalculator setReservoirTemperature(double temperature, String unit) {
    this.reservoirTemperature = TemperatureUnit.convert(temperature, unit, "K");
    return this;
  }

  /**
   * Sets wellhead pressure.
   *
   * @param pressure pressure value
   * @param unit pressure unit
   * @return this for chaining
   */
  public GasLiftCalculator setWellheadPressure(double pressure, String unit) {
    this.wellheadPressure = PressureUnit.convert(pressure, unit, "bara");
    return this;
  }

  /**
   * Sets well depth (true vertical depth).
   *
   * @param depth depth value
   * @param unit depth unit ("m", "ft")
   * @return this for chaining
   */
  public GasLiftCalculator setWellDepth(double depth, String unit) {
    this.wellDepth = LengthUnit.convert(depth, unit, "m");
    return this;
  }

  /**
   * Sets tubing inner diameter.
   *
   * @param diameter diameter value
   * @param unit diameter unit ("m", "in", "mm")
   * @return this for chaining
   */
  public GasLiftCalculator setTubingID(double diameter, String unit) {
    this.tubingID = LengthUnit.convert(diameter, unit, "m");
    return this;
  }

  /**
   * Sets productivity index.
   *
   * @param pi productivity index (Sm3/day/bar)
   * @return this for chaining
   */
  public GasLiftCalculator setProductivityIndex(double pi) {
    this.productivityIndex = pi;
    return this;
  }

  /**
   * Sets oil gravity.
   *
   * @param gravity gravity value
   * @param unit gravity unit ("API", "SG")
   * @return this for chaining
   */
  public GasLiftCalculator setOilGravity(double gravity, String unit) {
    if ("API".equalsIgnoreCase(unit)) {
      this.oilDensityStd = 141.5 / (gravity + 131.5) * 1000.0; // kg/m³
    } else {
      this.oilDensityStd = gravity * 1000.0; // SG to kg/m³
    }
    return this;
  }

  /**
   * Sets water cut.
   *
   * @param waterCut water cut fraction (0-1)
   * @return this for chaining
   */
  public GasLiftCalculator setWaterCut(double waterCut) {
    this.waterCut = Math.max(0, Math.min(waterCut, 1.0));
    return this;
  }

  /**
   * Sets formation gas per volume of produced liquid.
   *
   * @param gor formation gas (Sm3 gas per Sm3 liquid, oil plus water); at a water cut above zero, use the gas-oil ratio
   * times (1 - water cut)
   * @return this for chaining
   */
  public GasLiftCalculator setFormationGOR(double gor) {
    this.formationGOR = gor;
    return this;
  }

  /**
   * Sets gas lift injection pressure.
   *
   * @param pressure injection pressure value
   * @param unit pressure unit
   * @return this for chaining
   */
  public GasLiftCalculator setInjectionPressure(double pressure, String unit) {
    this.injectionPressure = PressureUnit.convert(pressure, unit, "bara");
    return this;
  }

  /**
   * Sets bubble point pressure.
   *
   * @param pressure bubble point pressure value
   * @param unit pressure unit
   * @return this for chaining
   */
  public GasLiftCalculator setBubblePointPressure(double pressure, String unit) {
    this.bubblePointPressure = PressureUnit.convert(pressure, unit, "bara");
    return this;
  }

  /**
   * Sets compressor efficiency.
   *
   * @param efficiency efficiency (0-1)
   * @return this for chaining
   */
  public GasLiftCalculator setCompressorEfficiency(double efficiency) {
    this.compressorEfficiency = Math.max(0.1, Math.min(efficiency, 1.0));
    return this;
  }

  // ===================== Result Classes =====================

  /**
   * Gas lift calculation result.
   */
  public static class GasLiftResult implements Serializable {
    private static final long serialVersionUID = 1L;

    /** Natural liquid rate without gas lift, equal to the first point of the performance curve (Sm3/day). */
    public double naturalFlowRate;

    /** Optimal total GLR (Sm3/Sm3). */
    public double optimalGLR;

    /** Liquid rate (oil plus water) at optimal GLR, in Sm3/day. Multiply by (1 - water cut) to get the oil rate. */
    public double oilRateAtOptimal;

    /** Gas injection rate at optimal (MSm3/day). */
    public double injectionRateAtOptimal;

    /** Compression power required (kW). */
    public double compressionPower;

    /** Production increase percentage. */
    public double liftIncrease;

    /** Whether gas lift is feasible. */
    public boolean feasible;

    /** Valve positions. */
    public List<ValvePosition> valvePositions = new ArrayList<>();

    /** Performance curve data. */
    public List<PerformancePoint> performanceCurve = new ArrayList<>();

    /**
     * Gets optimal GLR.
     *
     * @return optimal GLR (Sm3/Sm3)
     */
    public double getOptimalGLR() {
      return optimalGLR;
    }

    /**
     * Gets the liquid rate (oil plus water) at optimal GLR. Multiply by (1 - water cut) to get the oil rate.
     *
     * @return liquid rate (Sm3/day)
     */
    public double getOilRate() {
      return oilRateAtOptimal;
    }

    /**
     * Gets injection rate at optimal GLR.
     *
     * @return injection rate (MSm3/day)
     */
    public double getInjectionRate() {
      return injectionRateAtOptimal;
    }

    /**
     * Gets compression power.
     *
     * @return power (kW)
     */
    public double getCompressionPower() {
      return compressionPower;
    }

    /**
     * Gets number of gas lift valves.
     *
     * @return valve count
     */
    public int getValveCount() {
      return valvePositions.size();
    }

    @Override
    public String toString() {
      StringBuilder sb = new StringBuilder();
      sb.append("Gas Lift Design Result\n");
      sb.append("======================\n");
      sb.append(String.format("Natural flow rate: %.1f Sm3/day%n", naturalFlowRate));
      sb.append(String.format("Optimal GLR: %.1f Sm3/Sm3%n", optimalGLR));
      sb.append(String.format("Liquid rate at optimal: %.1f Sm3/day%n", oilRateAtOptimal));
      sb.append(String.format("Injection rate: %.3f MSm3/day%n", injectionRateAtOptimal));
      sb.append(String.format("Compression power: %.1f kW%n", compressionPower));
      sb.append(String.format("Lift increase: %.1f%%%n", liftIncrease));
      sb.append(String.format("Valve count: %d%n", valvePositions.size()));
      sb.append(String.format("Feasible: %s%n", feasible));
      return sb.toString();
    }
  }

  /**
   * Gas lift valve position.
   */
  public static class ValvePosition implements Serializable {
    private static final long serialVersionUID = 1L;

    /** Valve number (1 = top). */
    public int valveNumber;

    /** Valve depth (m TVD). */
    public double depth;

    /** Opening pressure (bara). */
    public double openingPressure;

    /** Closing pressure (bara). */
    public double closingPressure;

    /** Whether this is the operating valve. */
    public boolean isOperatingValve;

    @Override
    public String toString() {
      return String.format("Valve %d: %.1f m, Open: %.1f bara, Close: %.1f bara%s", valveNumber, depth, openingPressure,
          closingPressure, isOperatingValve ? " [OPERATING]" : "");
    }
  }

  /**
   * Performance curve point.
   */
  public static class PerformancePoint implements Serializable {
    private static final long serialVersionUID = 1L;

    /** Total GLR (Sm3/Sm3). */
    public double totalGLR;

    /** Injection GLR (Sm3/Sm3). */
    public double injectionGLR;

    /** Liquid production rate, oil plus water (Sm3/day). */
    public double productionRate;

    /** Injection rate (MSm3/day). */
    public double injectionRate;
  }
}
