package neqsim.process.equipment.pipeline;

import java.util.UUID;
import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.Logger;
import neqsim.process.equipment.stream.StreamInterface;
import neqsim.thermo.ThermodynamicConstantsInterface;
import neqsim.thermo.system.SystemInterface;
import neqsim.thermodynamicoperations.ThermodynamicOperations;

/**
 * Tubing Performance model for vertical lift performance (VLP) calculations.
 *
 * <p>
 * This class provides GAP-level VLP modeling capabilities with multiple multiphase flow correlations and temperature
 * models for wellbore flow. It calculates pressure drop in production tubing accounting for gravity, friction, and
 * acceleration.
 * </p>
 *
 * <h2>VLP Correlations</h2>
 * <ul>
 * <li><b>BEGGS_BRILL</b> - All inclinations, most widely used</li>
 * <li><b>HAGEDORN_BROWN</b> - Vertical oil wells, slug/bubble flow</li>
 * <li><b>GRAY</b> - Gas wells, mist/annular flow</li>
 * <li><b>HASAN_KABIR</b> - Mechanistic, all patterns</li>
 * <li><b>DUNS_ROS</b> - Gas-liquid, all patterns</li>
 * </ul>
 *
 * <h2>Temperature Models</h2>
 * <ul>
 * <li><b>ISOTHERMAL</b> - Constant temperature throughout</li>
 * <li><b>LINEAR_GRADIENT</b> - Linear from BH to surface</li>
 * <li><b>RAMEY</b> - Ramey (1962) steady-state geothermal</li>
 * <li><b>HASAN_KABIR</b> - Full energy balance</li>
 * </ul>
 *
 * <h2>Deviated wells and VFP tables</h2>
 *
 * <p>
 * {@link #setSurvey(double[], double[], double[])} integrates a deviated well section by section; the inlet-pressure
 * solver {@link #calculateInletPressureForOutlet(SystemInterface, double, double)} gives the bottomhole pressure for a
 * wellhead pressure and underlies {@code neqsim.process.fielddevelopment.reservoir.TubingVlpProvider} and
 * {@code VfpTableBuilder}. For gas wells use {@link CorrelationType#GRAY}; Beggs-Brill over-predicts lean-gas tubing
 * pressure drop. {@link CorrelationType#BEGGS_BRILL} is a simplified form without a flow-regime map; use
 * {@link CorrelationType#BEGGS_BRILL_FLOW_MAP} for oil wells. All correlations read gas and liquid by phase type and
 * combine oil and water to one liquid. Without gas or without liquid they all give the same single-phase result.
 * </p>
 *
 * <h2>Example Usage</h2>
 *
 * <pre>{@code
 * // Create tubing model
 * TubingPerformance tubing = new TubingPerformance("tubing");
 * tubing.setInletStream(feedStream);
 * tubing.setDiameter(0.1); // 100 mm ID
 * tubing.setLength(3000.0); // 3000 m TVD
 * tubing.setInclination(90.0); // Vertical
 * tubing.setRoughness(0.00005); // 50 microns
 * tubing.setCorrelationType(TubingPerformance.CorrelationType.BEGGS_BRILL);
 * tubing.run();
 *
 * double outletPressure = tubing.getOutletStream().getPressure("bara");
 * double pressureDrop = tubing.getPressureDrop();
 * }</pre>
 *
 * @author NeqSim development team
 * @see neqsim.process.equipment.pipeline.PipeBeggsAndBrills
 */
public class TubingPerformance extends Pipeline {
  private static final long serialVersionUID = 1L;
  static Logger logger = LogManager.getLogger(TubingPerformance.class);

  /** VLP correlation types. */
  public enum CorrelationType {
    /**
     * Simplified Beggs and Brill: the segregated-flow holdup constants are used for every flow regime, the liquid
     * velocity number is fixed at one and the two-phase friction multiplier is left out. Kept unchanged for existing
     * studies; it over-predicts the pressure drop of oil wells in intermittent and distributed flow.
     */
    BEGGS_BRILL,
    /**
     * Beggs and Brill (1973) with the published flow-regime map, regime-specific holdup and inclination correction, and
     * two-phase friction multiplier, as in {@link PipeBeggsAndBrills}.
     */
    BEGGS_BRILL_FLOW_MAP,
    /** Hagedorn and Brown (1965) - vertical oil wells. */
    HAGEDORN_BROWN,
    /** Gray (1974) - gas wells. */
    GRAY,
    /** Hasan and Kabir - mechanistic. */
    HASAN_KABIR,
    /** Duns and Ros (1963) - gas-liquid. */
    DUNS_ROS
  }

  /** Temperature profile models. */
  public enum TemperatureModel {
    /** Constant temperature throughout tubing. */
    ISOTHERMAL,
    /** Linear gradient from BH to surface. */
    LINEAR_GRADIENT,
    /** Ramey (1962) steady-state geothermal model. */
    RAMEY,
    /** Hasan-Kabir energy balance model. */
    HASAN_KABIR
  }

  /** Beggs and Brill (1973) horizontal holdup coefficients for segregated flow. */
  private static final double[] SEGREGATED_HOLDUP = {0.98, 0.4846, 0.0868};
  /** Beggs and Brill (1973) horizontal holdup coefficients for intermittent flow. */
  private static final double[] INTERMITTENT_HOLDUP = {0.845, 0.5351, 0.0173};
  /** Beggs and Brill (1973) horizontal holdup coefficients for distributed flow. */
  private static final double[] DISTRIBUTED_HOLDUP = {1.065, 0.5824, 0.0609};
  /** Uphill correction exponents (factor, liquid fraction, velocity number, Froude number), segregated flow. */
  private static final double[] SEGREGATED_UPHILL = {0.011, -3.768, 3.539, -1.614};
  /** Uphill correction exponents (factor, liquid fraction, velocity number, Froude number), intermittent flow. */
  private static final double[] INTERMITTENT_UPHILL = {2.96, 0.305, -0.4473, 0.0978};
  /** Downhill correction exponents (factor, liquid fraction, liquid velocity number, Froude number), all regimes. */
  private static final double[] DOWNHILL = {4.70, -0.3692, 0.1244, -0.5056};
  /** Lower bound of the gas-liquid surface tension, N/m. */
  private static final double MINIMUM_SURFACE_TENSION = 1.0e-3;
  /** Gas-liquid surface tension used when the property model gives none, N/m. */
  private static final double DEFAULT_SURFACE_TENSION = 0.02;

  /** Upper limit of the inlet pressure search in {@link #calculateInletPressureForOutlet}. */
  private static final double MAX_INLET_PRESSURE_BARA = 1500.0;

  // Tubing geometry
  private double diameter = 0.1; // m
  private double length = 3000.0; // m
  private double inclination = 90.0; // degrees from horizontal (90 = vertical)
  private double roughness = 0.00005; // m

  // Operating conditions
  private double wellheadPressure = 50.0; // bara
  private double pressureDrop = 0.0; // bar

  // Model selection
  private CorrelationType correlationType = CorrelationType.BEGGS_BRILL;
  private TemperatureModel temperatureModel = TemperatureModel.ISOTHERMAL;

  // Temperature parameters
  private double surfaceTemperature = 20.0; // °C
  private double bottomholeTemperature = 85.0; // °C
  private double geothermalGradient = 0.03; // °C/m
  private double formationThermalConductivity = 2.5; // W/m·K
  private double overallHeatTransferCoefficient = 25.0; // W/m²·K
  private double productionTime = 365.0; // days

  // Number of segments for numerical integration
  private int numberOfSegments = 50;

  // Optional deviated well survey, stations ordered from wellhead to bottom
  private double[] surveyMd;
  private double[] surveyTvd;
  private double[] surveyId;

  /** Ensures the lean-gas Beggs-Brill warning is logged once per instance. */
  private transient boolean leanGasWarningLogged = false;

  /**
   * Constructor for TubingPerformance.
   *
   * @param name equipment name
   */
  public TubingPerformance(String name) {
    super(name);
  }

  /**
   * Constructor with inlet stream.
   *
   * @param name equipment name
   * @param inletStream inlet stream
   */
  public TubingPerformance(String name, StreamInterface inletStream) {
    super(name, inletStream);
  }

  /** {@inheritDoc} */
  @Override
  public void run(UUID id) {
    SystemInterface system = getInletStream().getThermoSystem().clone();
    ThermodynamicOperations ops = new ThermodynamicOperations(system);

    double[] outlet = evaluateOutlet(system);

    system.setPressure(outlet[0], "bara");
    system.setTemperature(outlet[1], "C");
    ops.TPflash();

    getOutletStream().setThermoSystem(system);
    getOutletStream().run();
  }

  /**
   * Calculates outlet pressure and temperature of the tubing for a working fluid, using either the single-section
   * geometry or the survey set with {@link #setSurvey(double[], double[], double[])}.
   *
   * @param system working fluid at inlet (bottomhole) conditions with flow rate set
   * @return array {outlet pressure in bara, outlet temperature in C}
   */
  private double[] evaluateOutlet(SystemInterface system) {
    double inletPressure = system.getPressure("bara");
    double inletTemp = system.getTemperature("C");

    double dP = hasSurvey() ? calculateSurveyPressureDrop(system) : calculatePressureDrop(system);
    pressureDrop = dP;

    double outletTemp = calculateOutletTemperature(inletTemp);

    double outletPressure = inletPressure - dP;
    if (outletPressure < 1.0) {
      outletPressure = 1.0;
      logger.warn("Outlet pressure limited to 1 bara (calculated: {})", inletPressure - dP);
    }
    return new double[] {outletPressure, outletTemp};
  }

  /**
   * Calculates the outlet (wellhead) pressure for a fluid entering at the bottom of the tubing without touching the
   * inlet or outlet streams.
   *
   * @param inletSystem fluid at bottomhole pressure and temperature with its flow rate set; it is cloned, not modified
   * @return outlet pressure in bara (limited to 1 bara from below)
   */
  public double calculateOutletPressure(SystemInterface inletSystem) {
    SystemInterface system = inletSystem.clone();
    return evaluateOutlet(system)[0];
  }

  /**
   * Solves the inlet (bottomhole) pressure that gives a requested outlet (wellhead) pressure for a fluid and flow rate.
   *
   * <p>
   * The outlet pressure is monotonic in the inlet pressure, so the iteration uses the nearly unit slope as first step
   * and a clamped secant update afterwards. The inlet and outlet streams are not modified.
   * </p>
   *
   * @param inletSystem fluid with composition, flow rate and bottomhole temperature set; it is cloned, not modified
   * @param targetOutletBara required outlet pressure in bara (above 1 bara)
   * @param toleranceBar absolute pressure tolerance in bar
   * @return inlet pressure in bara, or NaN when the solution is not bracketed or does not converge
   */
  public double calculateInletPressureForOutlet(SystemInterface inletSystem, double targetOutletBara,
      double toleranceBar) {
    double p0 = Math.max(targetOutletBara + 20.0, targetOutletBara * 1.2);
    SystemInterface work = inletSystem.clone();
    double f0 = Double.NaN;
    double pPrev = Double.NaN;
    double fPrev = Double.NaN;
    double p = p0;
    for (int iter = 0; iter < 40; iter++) {
      if (p > MAX_INLET_PRESSURE_BARA) {
        logger.warn(
            "No inlet pressure below {} bara delivers {} bara at the tubing outlet (choked or too small tubing)",
            MAX_INLET_PRESSURE_BARA, targetOutletBara);
        return Double.NaN;
      }
      work.setPressure(p, "bara");
      double outlet;
      try {
        outlet = calculateOutletPressure(work);
      } catch (RuntimeException ex) {
        logger.warn("Tubing flash failed at inlet pressure {} bara: {}", p, ex.toString());
        return Double.NaN;
      }
      if (Double.isNaN(outlet)) {
        return Double.NaN;
      }
      double f = outlet - targetOutletBara;
      if (Math.abs(f) < toleranceBar) {
        return p;
      }
      double pNext;
      if (outlet <= 1.0 + 1.0e-9) {
        pNext = p * 1.5;
      } else {
        double slope = 1.0;
        if (!Double.isNaN(pPrev) && Math.abs(p - pPrev) > 1.0e-9) {
          slope = Math.min(5.0, Math.max(0.2, (f - fPrev) / (p - pPrev)));
        }
        pNext = Math.max(1.0, p - f / slope);
      }
      pPrev = p;
      fPrev = f;
      f0 = f;
      p = pNext;
    }
    logger.warn("Inlet pressure solve did not converge for outlet {} bara (last residual {} bar)", targetOutletBara,
        f0);
    return Double.NaN;
  }

  /**
   * Sets a deviated well survey so that the tubing is integrated section by section with its own inclination and
   * diameter.
   *
   * <p>
   * Stations are ordered from the wellhead (first) to the bottom of the tubing (last). Interval {@code i} lies between
   * station {@code i} and {@code i + 1} and has inner diameter {@code innerDiameter[i]}. The inclination of an interval
   * follows from its true vertical depth change over its measured length. Pressure is integrated from the inlet stream
   * (bottomhole) up to the wellhead. In survey mode the {@code LINEAR_GRADIENT} temperature model interpolates linearly
   * over true vertical depth between {@link #setBottomholeTemperature(double)} and
   * {@link #setSurfaceTemperature(double)}; {@code ISOTHERMAL} is also supported. {@link #setLength(double)},
   * {@link #setDiameter(double)} and {@link #setInclination(double)} are ignored while a survey is set.
   * </p>
   *
   * @param md measured depths of the stations in m, strictly increasing from the wellhead
   * @param tvd true vertical depths of the stations in m (same length as {@code md})
   * @param innerDiameter inner diameter in m of each interval ({@code md.length - 1} values)
   * @throws IllegalArgumentException if the arrays are inconsistent, not increasing or contain non-positive diameters
   */
  public void setSurvey(double[] md, double[] tvd, double[] innerDiameter) {
    if (md == null || tvd == null || innerDiameter == null || md.length < 2 || tvd.length != md.length
        || innerDiameter.length != md.length - 1) {
      throw new IllegalArgumentException(
          "Survey needs md and tvd of equal length (>= 2) and one diameter per interval");
    }
    for (int i = 0; i < md.length; i++) {
      if (Double.isNaN(md[i]) || Double.isNaN(tvd[i]) || (i > 0 && md[i] <= md[i - 1])) {
        throw new IllegalArgumentException("Measured depths must be finite and strictly increasing");
      }
      if (i > 0 && (Double.isNaN(innerDiameter[i - 1]) || innerDiameter[i - 1] <= 0.0)) {
        throw new IllegalArgumentException("Inner diameters must be positive");
      }
    }
    this.surveyMd = md.clone();
    this.surveyTvd = tvd.clone();
    this.surveyId = innerDiameter.clone();
    this.length = md[md.length - 1] - md[0];
  }

  /**
   * Sets a deviated well survey with one inner diameter for the whole tubing.
   *
   * @param md measured depths of the stations in m, strictly increasing from the wellhead
   * @param tvd true vertical depths of the stations in m
   * @param innerDiameter constant inner diameter in m
   * @throws IllegalArgumentException if the survey is inconsistent
   * @see #setSurvey(double[], double[], double[])
   */
  public void setSurvey(double[] md, double[] tvd, double innerDiameter) {
    double[] ids = new double[Math.max(md == null ? 0 : md.length - 1, 0)];
    java.util.Arrays.fill(ids, innerDiameter);
    setSurvey(md, tvd, ids);
  }

  /** Removes a survey so that the single-section geometry is used again. */
  public void clearSurvey() {
    surveyMd = null;
    surveyTvd = null;
    surveyId = null;
  }

  /**
   * Checks whether a deviated well survey is set.
   *
   * @return true if the tubing is integrated through a survey
   */
  public boolean hasSurvey() {
    return surveyMd != null;
  }

  /**
   * Integrates the pressure drop from the bottom station to the wellhead through the survey sections.
   *
   * @param system working fluid at bottomhole conditions; its pressure and temperature are updated along the way
   * @return total pressure drop in bar
   */
  private double calculateSurveyPressureDrop(SystemInterface system) {
    double savedDiameter = diameter;
    double savedLength = length;
    double savedInclination = inclination;
    int savedSegments = numberOfSegments;
    double savedBottomhole = bottomholeTemperature;
    double savedSurface = surfaceTemperature;
    int n = surveyMd.length;
    double totalMd = surveyMd[n - 1] - surveyMd[0];
    double totalTvd = surveyTvd[n - 1] - surveyTvd[0];
    double startPressure = system.getPressure("bara");
    double pressure = startPressure;
    try {
      for (int i = n - 2; i >= 0; i--) {
        double dMd = surveyMd[i + 1] - surveyMd[i];
        double dTvd = surveyTvd[i + 1] - surveyTvd[i];
        diameter = surveyId[i];
        length = dMd;
        inclination = Math.toDegrees(Math.asin(Math.max(-1.0, Math.min(1.0, dTvd / dMd))));
        numberOfSegments = Math.max(1, (int) Math.round(savedSegments * dMd / totalMd));
        double fracBottom = totalTvd == 0.0 ? 1.0 : (surveyTvd[i + 1] - surveyTvd[0]) / totalTvd;
        double fracTop = totalTvd == 0.0 ? 0.0 : (surveyTvd[i] - surveyTvd[0]) / totalTvd;
        double tBottom = savedSurface + (savedBottomhole - savedSurface) * fracBottom;
        double tTop = savedSurface + (savedBottomhole - savedSurface) * fracTop;
        bottomholeTemperature = tBottom;
        surfaceTemperature = tTop;
        system.setPressure(pressure, "bara");
        if (temperatureModel == TemperatureModel.LINEAR_GRADIENT) {
          system.setTemperature(tBottom, "C");
        }
        double dP = calculatePressureDrop(system);
        pressure = Math.max(1.0, pressure - dP);
        if (temperatureModel == TemperatureModel.LINEAR_GRADIENT) {
          system.setTemperature(tTop, "C");
        }
      }
    } finally {
      diameter = savedDiameter;
      length = savedLength;
      inclination = savedInclination;
      numberOfSegments = savedSegments;
      bottomholeTemperature = savedBottomhole;
      surfaceTemperature = savedSurface;
    }
    system.setPressure(startPressure, "bara");
    return startPressure - pressure;
  }

  /**
   * Integrates the pressure drop over the tubing with the selected correlation.
   *
   * <p>
   * The tubing is followed from the inlet to the outlet. Each segment is flashed at its own inlet pressure and
   * temperature, and the correlation gives the pressure gradient from the phases that are present there.
   * </p>
   *
   * @param system fluid at tubing inlet conditions; it is cloned, not modified
   * @return pressure drop in bar
   */
  private double calculatePressureDrop(SystemInterface system) {
    double segmentLength = length / numberOfSegments;
    double totalDp = 0.0;

    SystemInterface workingSystem = system.clone();
    ThermodynamicOperations ops = new ThermodynamicOperations(workingSystem);
    double currentPressure = workingSystem.getPressure("bara");

    for (int i = 0; i < numberOfSegments; i++) {
      ops.TPflash();
      workingSystem.initProperties();

      double dpSegment = calculatePressureGradient(workingSystem) * segmentLength / 1e5;
      totalDp += dpSegment;

      currentPressure = Math.max(1.0, currentPressure - dpSegment);
      workingSystem.setPressure(currentPressure, "bara");

      if (hasTemperatureProfile()) {
        double depth = length - (i + 1) * segmentLength;
        workingSystem.setTemperature(calculateTemperatureAtDepth(depth), "C");
      }
    }
    return totalDp;
  }

  /**
   * Checks whether the temperature model gives a temperature for each depth. The Hasan-Kabir energy balance only gives
   * an outlet temperature, so the fluid then keeps its inlet temperature during the integration.
   *
   * @return true if the segments follow a temperature profile
   */
  private boolean hasTemperatureProfile() {
    return temperatureModel == TemperatureModel.LINEAR_GRADIENT || temperatureModel == TemperatureModel.RAMEY;
  }

  /**
   * Calculates the pressure gradient at one point of the tubing.
   *
   * <p>
   * Without gas or without liquid there is no slip, and every correlation reduces to the weight and the Darcy friction
   * of the phases that are present. With both, the correlation gives the liquid holdup for the weight of the column.
   * </p>
   *
   * @param flashed fluid after TPflash and initProperties
   * @return pressure gradient in Pa/m, positive for a falling pressure
   */
  private double calculatePressureGradient(SystemInterface flashed) {
    GasLiquidState state = GasLiquidState.read(flashed);
    double area = Math.PI * diameter * diameter / 4.0;
    double velocity = (state.getGasVolumeFlow() + state.getLiquidVolumeFlow()) / area;

    double columnDensity = state.getNoSlipDensity();
    double viscosity = state.getNoSlipViscosity();
    double frictionMultiplier = 1.0;
    if (state.hasGasAndLiquid()) {
      double liquidFraction = state.getLiquidVolumeFlow() / (state.getGasVolumeFlow() + state.getLiquidVolumeFlow());
      double holdup = Math.max(liquidFraction, calculateHoldup(state, readSurfaceTension(flashed)));
      columnDensity = holdup * state.getLiquidDensity() + (1.0 - holdup) * state.getGasDensity();
      viscosity = frictionViscosity(state);
      if (correlationType == CorrelationType.BEGGS_BRILL_FLOW_MAP) {
        frictionMultiplier = Math.exp(PipeBeggsAndBrills.frictionSlipExponent(liquidFraction, holdup));
      }
    }

    double reynolds = state.getNoSlipDensity() * velocity * diameter / viscosity;
    double friction = frictionMultiplier * calculateFrictionFactor(reynolds, roughness, diameter)
        * state.getNoSlipDensity() * velocity * velocity / (2.0 * diameter);
    double gravity = columnDensity * ThermodynamicConstantsInterface.gravity * Math.sin(Math.toRadians(inclination));
    return gravity + friction;
  }

  /**
   * Calculates the liquid holdup of gas and liquid flowing together with the selected correlation.
   *
   * @param state gas and combined liquid properties
   * @param sigma gas-liquid surface tension in N/m
   * @return liquid holdup, not yet limited by the input liquid fraction
   */
  private double calculateHoldup(GasLiquidState state, double sigma) {
    double area = Math.PI * diameter * diameter / 4.0;
    double vsL = state.getLiquidVolumeFlow() / area;
    double vsG = state.getGasVolumeFlow() / area;
    double vm = vsL + vsG;
    double lambdaL = vsL / vm;
    double rhoL = state.getLiquidDensity();
    switch (correlationType) {
    case HAGEDORN_BROWN:
      return calculateHBHoldup(vsL, vsG, rhoL, state.getGasDensity(), state.getLiquidViscosity() * 1000, diameter);
    case GRAY:
      // Simplified Gray holdup: mist flow with 20 % more liquid in place than without slip.
      return Math.min(1.0, lambdaL * 1.2);
    case HASAN_KABIR:
      return calculateDriftFluxHoldup(vsG, vm, rhoL, state.getGasDensity(), sigma);
    case DUNS_ROS:
      return calculateDunsRosHoldup(vsL, vsG, rhoL, sigma);
    case BEGGS_BRILL_FLOW_MAP:
      double nLv = vsL * Math.pow(rhoL / (ThermodynamicConstantsInterface.gravity * sigma), 0.25);
      return calculateFlowMapHoldup(lambdaL, froudeNumber(vm), nLv, inclination);
    case BEGGS_BRILL:
    default:
      warnForLeanGas(vsG / vm);
      return calculateBeggsBrillHoldup(lambdaL, froudeNumber(vm), inclination);
    }
  }

  /**
   * Selects the viscosity in the friction Reynolds number of gas and liquid flowing together: gas for Gray, liquid for
   * the oil-well correlations and the volume-weighted mean for Beggs and Brill.
   *
   * @param state gas and combined liquid properties
   * @return dynamic viscosity in Pa s
   */
  private double frictionViscosity(GasLiquidState state) {
    switch (correlationType) {
    case GRAY:
      return state.getGasViscosity();
    case HAGEDORN_BROWN:
    case HASAN_KABIR:
    case DUNS_ROS:
      return state.getLiquidViscosity();
    default:
      return state.getNoSlipViscosity();
    }
  }

  /**
   * Calculates the mixture Froude number.
   *
   * @param velocity mixture velocity in m/s
   * @return Froude number
   */
  private double froudeNumber(double velocity) {
    return velocity * velocity / (ThermodynamicConstantsInterface.gravity * diameter);
  }

  /**
   * Logs once that Beggs-Brill is a poor choice for lean gas in a steep tubing.
   *
   * @param gasFraction gas volume fraction without slip
   */
  private void warnForLeanGas(double gasFraction) {
    if (!leanGasWarningLogged && inclination > 30.0 && gasFraction > 0.97) {
      leanGasWarningLogged = true;
      logger.warn("Beggs-Brill with gas volume fraction {} in tubing inclined {} deg tends to over-predict the "
          + "pressure drop of lean gas wells; consider CorrelationType.GRAY", gasFraction, inclination);
    }
  }

  /**
   * Reads the surface tension between the first two phases.
   *
   * @param flashed fluid after TPflash and initProperties, with at least two phases
   * @return surface tension in N/m, limited from below
   */
  private static double readSurfaceTension(SystemInterface flashed) {
    double sigma = flashed.getInterphaseProperties().getSurfaceTension(0, 1);
    return Double.isFinite(sigma) ? Math.max(MINIMUM_SURFACE_TENSION, sigma) : DEFAULT_SURFACE_TENSION;
  }

  /**
   * Calculates the liquid holdup with the Beggs and Brill (1973) flow-regime map.
   *
   * <p>
   * In the transition region the inclination-corrected holdups of segregated and intermittent flow are interpolated in
   * the Froude number, so the holdup is continuous at both transition boundaries.
   * </p>
   *
   * @param lambdaL input liquid fraction
   * @param nFr mixture Froude number
   * @param nLv liquid velocity number
   * @param angle inclination angle (degrees from horizontal)
   * @return liquid holdup between the input liquid fraction and one
   */
  private static double calculateFlowMapHoldup(double lambdaL, double nFr, double nLv, double angle) {
    if (lambdaL <= 0.0 || nFr <= 0.0) {
      return 0.0;
    }
    if (lambdaL >= 1.0) {
      return 1.0;
    }
    double l1 = 316.0 * Math.pow(lambdaL, 0.302);
    double l2 = 0.0009252 * Math.pow(lambdaL, -2.4684);
    double l3 = 0.10 * Math.pow(lambdaL, -1.4516);
    double l4 = 0.5 * Math.pow(lambdaL, -6.738);
    double holdup;
    if (lambdaL < 0.01 && nFr < l1 || lambdaL >= 0.01 && nFr < l2) {
      holdup = regimeHoldup(SEGREGATED_HOLDUP, SEGREGATED_UPHILL, lambdaL, nFr, nLv, angle);
    } else if (lambdaL >= 0.01 && nFr <= l3) {
      double segregatedShare = (l3 - nFr) / (l3 - l2);
      holdup = segregatedShare * regimeHoldup(SEGREGATED_HOLDUP, SEGREGATED_UPHILL, lambdaL, nFr, nLv, angle)
          + (1.0 - segregatedShare) * regimeHoldup(INTERMITTENT_HOLDUP, INTERMITTENT_UPHILL, lambdaL, nFr, nLv, angle);
    } else if (lambdaL >= 0.01 && nFr <= (lambdaL < 0.4 ? l1 : l4)) {
      holdup = regimeHoldup(INTERMITTENT_HOLDUP, INTERMITTENT_UPHILL, lambdaL, nFr, nLv, angle);
    } else {
      holdup = regimeHoldup(DISTRIBUTED_HOLDUP, null, lambdaL, nFr, nLv, angle);
    }
    return Math.max(lambdaL, Math.min(1.0, holdup));
  }

  /**
   * Calculates the inclination-corrected holdup of one Beggs and Brill flow regime.
   *
   * @param horizontal coefficients a, b and c of the horizontal holdup a lambda^b / Fr^c
   * @param uphill coefficients d, e, f and g of the uphill correction, or null when the regime has none
   * @param lambdaL input liquid fraction
   * @param nFr mixture Froude number
   * @param nLv liquid velocity number
   * @param angle inclination angle (degrees from horizontal)
   * @return liquid holdup before the final bounds are applied
   */
  private static double regimeHoldup(double[] horizontal, double[] uphill, double lambdaL, double nFr, double nLv,
      double angle) {
    double horizontalHoldup = Math.max(lambdaL,
        horizontal[0] * Math.pow(lambdaL, horizontal[1]) / Math.pow(nFr, horizontal[2]));
    double[] inclined = angle >= 0.0 ? uphill : DOWNHILL;
    if (inclined == null) {
      return horizontalHoldup;
    }
    double argument = inclined[0] * Math.pow(lambdaL, inclined[1]) * Math.pow(nLv, inclined[2])
        * Math.pow(nFr, inclined[3]);
    double c = argument > 0.0 ? Math.max(0.0, (1.0 - lambdaL) * Math.log(argument)) : 0.0;
    double sine = Math.sin(1.8 * Math.toRadians(angle));
    return horizontalHoldup * (1.0 + c * (sine - sine * sine * sine / 3.0));
  }

  /**
   * Calculate Beggs-Brill liquid holdup.
   *
   * @param lambdaL input liquid fraction
   * @param nFr Froude number
   * @param angle inclination angle (degrees from horizontal)
   * @return liquid holdup
   */
  private double calculateBeggsBrillHoldup(double lambdaL, double nFr, double angle) {
    if (lambdaL < 1e-6) {
      return 0.0;
    }
    if (lambdaL > 0.9999) {
      return 1.0;
    }

    // Horizontal holdup (base case)
    double a = 0.98;
    double b = 0.4846;
    double c = 0.0868;
    double hl0 = a * Math.pow(lambdaL, b) / Math.pow(nFr + 0.001, c);

    if (hl0 > 1.0) {
      hl0 = 1.0;
    }
    if (hl0 < lambdaL) {
      hl0 = lambdaL;
    }

    // Inclination correction
    double beta = Math.toRadians(angle);
    double sinBeta = Math.sin(beta);

    // Payne correction for uphill flow
    double psi;
    if (sinBeta >= 0) {
      // Uphill flow
      double nLv = 1.0; // simplified
      double C = (1.0 - lambdaL)
          * Math.log(2.96 * Math.pow(lambdaL, 0.305) * Math.pow(nFr, 0.0978) * Math.pow(nLv, 0.0609));
      if (C < 0) {
        C = 0;
      }
      psi = 1.0 + C * (sinBeta - 0.333 * Math.pow(sinBeta, 3));
    } else {
      // Downhill flow
      psi = 1.0 + 0.3 * sinBeta;
    }

    double holdup = hl0 * psi;
    if (holdup > 1.0) {
      holdup = 1.0;
    }
    if (holdup < lambdaL) {
      holdup = lambdaL;
    }

    return holdup;
  }

  /**
   * Calculate Hagedorn-Brown holdup.
   *
   * @param vsL superficial liquid velocity (m/s)
   * @param vsG superficial gas velocity (m/s)
   * @param rhoL liquid density (kg/m³)
   * @param rhoG gas density (kg/m³)
   * @param muL liquid viscosity (Pa·s)
   * @param d pipe diameter (m)
   * @return liquid holdup fraction (dimensionless)
   */
  private double calculateHBHoldup(double vsL, double vsG, double rhoL, double rhoG, double muL, double d) {
    double vm = vsL + vsG;
    double lambdaL = vsL / (vm + 1e-10);

    // Simplified HB correlation
    double nD = 120.872 * d * Math.sqrt(rhoL / 72.0);
    double nL = 0.15726 * muL * Math.pow(1.0 / (rhoL * 72.0 * 72.0 * 72.0), 0.25);
    double nLv = 1.938 * vsL * Math.pow(rhoL / 72.0, 0.25);

    // Dimensionless holdup
    double a = -0.10306 + 0.61777 * Math.log10(nLv + 1) + 0.63295 * Math.log10(nD) - 0.29598 * Math.log10(nL * nLv + 1);
    double holdup = Math.pow(10, a);

    if (holdup > 1.0) {
      holdup = 1.0;
    }
    if (holdup < lambdaL) {
      holdup = lambdaL;
    }

    return holdup;
  }

  /**
   * Calculates the liquid holdup with the drift-flux form of Hasan and Kabir: the gas moves with 1.2 times the mixture
   * velocity plus the rise velocity of bubbles in the liquid.
   *
   * @param vsG superficial gas velocity (m/s)
   * @param vm mixture velocity (m/s)
   * @param rhoL liquid density (kg/m³)
   * @param rhoG gas density (kg/m³)
   * @param sigma gas-liquid surface tension (N/m)
   * @return liquid holdup fraction (dimensionless)
   */
  private static double calculateDriftFluxHoldup(double vsG, double vm, double rhoL, double rhoG, double sigma) {
    if (vsG < 0.001) {
      return 1.0;
    }
    double distributionCoefficient = 1.2;
    double densityDifference = Math.max(0.0, rhoL - rhoG);
    double riseVelocity = 1.53
        * Math.pow(ThermodynamicConstantsInterface.gravity * sigma * densityDifference / (rhoL * rhoL), 0.25);
    return 1.0 - vsG / (distributionCoefficient * vm + riseVelocity);
  }

  /**
   * Calculates the liquid holdup with a simplified form of Duns and Ros.
   *
   * @param vsL superficial liquid velocity (m/s)
   * @param vsG superficial gas velocity (m/s)
   * @param rhoL liquid density (kg/m³)
   * @param sigma gas-liquid surface tension (N/m)
   * @return liquid holdup fraction (dimensionless)
   */
  private static double calculateDunsRosHoldup(double vsL, double vsG, double rhoL, double sigma) {
    double velocityScale = 1.938 * Math.pow(rhoL / (sigma * 1000 + 1e-10), 0.25);
    double lambdaL = vsL / (vsL + vsG);
    return Math.min(1.0, lambdaL * (1 + 0.3 * vsG * velocityScale / (vsL * velocityScale + 1)));
  }

  /**
   * Calculate Darcy friction factor using Colebrook-White equation.
   *
   * @param Re Reynolds number
   * @param eps absolute roughness (m)
   * @param d diameter (m)
   * @return Darcy friction factor
   */
  private double calculateFrictionFactor(double Re, double eps, double d) {
    if (Re < 2300) {
      // Laminar flow
      return 64.0 / Re;
    }

    // Turbulent - use Haaland approximation
    double relRoughness = eps / d;
    double f = Math.pow(-1.8 * Math.log10(Math.pow(relRoughness / 3.7, 1.11) + 6.9 / Re), -2);

    return f;
  }

  /**
   * Calculate outlet temperature based on selected model.
   *
   * @param inletTemp inlet temperature (°C)
   * @return outlet temperature (°C)
   */
  private double calculateOutletTemperature(double inletTemp) {
    switch (temperatureModel) {
    case LINEAR_GRADIENT:
      return surfaceTemperature;
    case RAMEY:
      return calculateRameyTemperature(inletTemp);
    case HASAN_KABIR:
      return calculateHKTemperature(inletTemp);
    case ISOTHERMAL:
    default:
      return inletTemp;
    }
  }

  /**
   * Calculate temperature at a given depth using selected model.
   *
   * @param depth depth from surface (m)
   * @return temperature at depth (°C)
   */
  private double calculateTemperatureAtDepth(double depth) {
    switch (temperatureModel) {
    case LINEAR_GRADIENT:
      return surfaceTemperature + (bottomholeTemperature - surfaceTemperature) * depth / length;
    case RAMEY:
      return surfaceTemperature + geothermalGradient * depth;
    case ISOTHERMAL:
    default:
      return bottomholeTemperature;
    }
  }

  /**
   * Calculate Ramey (1962) steady-state temperature.
   *
   * @param inletTemp inlet temperature (°C)
   * @return outlet temperature (°C)
   */
  private double calculateRameyTemperature(double inletTemp) {
    // Ramey's relaxation distance
    double massFlowRate = getInletStream().getFlowRate("kg/sec");
    double cp = 2000.0; // Approximate specific heat J/kg·K

    double A = massFlowRate * cp / (2 * Math.PI * formationThermalConductivity);

    // Geothermal temperature at bottom
    double Tgeo = surfaceTemperature + geothermalGradient * length;

    // Time function f(t)

    // Outlet temperature
    double Tout = Tgeo - (Tgeo - inletTemp) * Math.exp(-length / A);

    if (Tout < surfaceTemperature) {
      Tout = surfaceTemperature;
    }

    return Tout;
  }

  /**
   * Calculate Hasan-Kabir energy balance temperature.
   *
   * @param inletTemp inlet temperature (°C)
   * @return outlet temperature (°C)
   */
  private double calculateHKTemperature(double inletTemp) {
    // Simplified H-K: accounts for Joule-Thomson
    getInletStream().getFlowRate("kg/sec");
    double muJT = 0.5; // °C/bar (typical gas)

    double dP = pressureDrop;
    double Tgeo = surfaceTemperature + geothermalGradient * length;

    // Temperature change from JT effect
    double dTjt = muJT * dP;

    // Combined heat loss and JT
    double Tout = inletTemp - dTjt * 0.5 - (inletTemp - Tgeo) * 0.3;

    if (Tout < surfaceTemperature) {
      Tout = surfaceTemperature;
    }

    return Tout;
  }

  /**
   * Generate VLP curve (required BHP vs flow rate) for the wellhead pressure set with
   * {@link #setWellheadPressure(double)}, using the single-section geometry or the survey.
   *
   * @param flowRates array of flow rates to calculate (MSm³/day for gas)
   * @return 2D array: [0] = flow rates, [1] = required BHP in bara; NaN where no bottomhole pressure below 1500 bara
   * delivers the wellhead pressure (choked or too small tubing)
   */
  public double[][] generateVLPCurve(double[] flowRates) {
    double[][] result = new double[2][flowRates.length];
    SystemInterface baseSystem = getInletStream().getThermoSystem().clone();

    for (int i = 0; i < flowRates.length; i++) {
      result[0][i] = flowRates[i];

      SystemInterface system = baseSystem.clone();
      system.setPressure(wellheadPressure + 50.0, "bara");
      neqsim.process.equipment.stream.Stream tempStream = new neqsim.process.equipment.stream.Stream("temp", system);
      tempStream.setFlowRate(flowRates[i], "MSm3/day");
      tempStream.run();

      result[1][i] = calculateInletPressureForOutlet(tempStream.getThermoSystem(), wellheadPressure, 0.1);
    }

    return result;
  }

  // Getters and setters

  /**
   * Get tubing inner diameter.
   *
   * @return diameter in meters
   */
  @Override
  public double getDiameter() {
    return diameter;
  }

  /**
   * Set tubing inner diameter.
   *
   * @param diameter diameter in meters
   */
  @Override
  public void setDiameter(double diameter) {
    this.diameter = diameter;
  }

  /**
   * Get tubing length.
   *
   * @return length in meters
   */
  @Override
  public double getLength() {
    return length;
  }

  /**
   * Set tubing length (measured depth or TVD depending on use).
   *
   * @param length length in meters
   */
  @Override
  public void setLength(double length) {
    this.length = length;
  }

  /**
   * Get inclination angle.
   *
   * @return inclination in degrees from horizontal (90 = vertical)
   */
  public double getInclination() {
    return inclination;
  }

  /**
   * Set inclination angle.
   *
   * @param inclination degrees from horizontal (90 = vertical)
   */
  public void setInclination(double inclination) {
    this.inclination = inclination;
  }

  /**
   * Get pipe roughness.
   *
   * @return roughness in meters
   */
  public double getRoughness() {
    return roughness;
  }

  /**
   * Set pipe roughness.
   *
   * @param roughness roughness in meters
   */
  public void setRoughness(double roughness) {
    this.roughness = roughness;
  }

  /**
   * Get wellhead pressure.
   *
   * @return wellhead pressure in bara
   */
  public double getWellheadPressure() {
    return wellheadPressure;
  }

  /**
   * Set wellhead pressure for VLP calculations.
   *
   * @param pressure wellhead pressure in bara
   */
  public void setWellheadPressure(double pressure) {
    this.wellheadPressure = pressure;
  }

  /**
   * Get calculated pressure drop.
   *
   * @return pressure drop in bar
   */
  @Override
  public double getPressureDrop() {
    return pressureDrop;
  }

  /**
   * Get VLP correlation type.
   *
   * @return correlation type
   */
  public CorrelationType getCorrelationType() {
    return correlationType;
  }

  /**
   * Set VLP correlation type.
   *
   * @param correlationType correlation to use
   */
  public void setCorrelationType(CorrelationType correlationType) {
    this.correlationType = correlationType;
  }

  /**
   * Get temperature model.
   *
   * @return temperature model
   */
  public TemperatureModel getTemperatureModel() {
    return temperatureModel;
  }

  /**
   * Set temperature model.
   *
   * @param temperatureModel model to use
   */
  public void setTemperatureModel(TemperatureModel temperatureModel) {
    this.temperatureModel = temperatureModel;
  }

  /**
   * Set surface temperature.
   *
   * @param temp temperature in °C
   */
  public void setSurfaceTemperature(double temp) {
    this.surfaceTemperature = temp;
  }

  /**
   * Set bottomhole temperature.
   *
   * @param temp temperature in °C
   */
  public void setBottomholeTemperature(double temp) {
    this.bottomholeTemperature = temp;
  }

  /**
   * Set geothermal gradient.
   *
   * @param gradient gradient in °C/m
   */
  public void setGeothermalGradient(double gradient) {
    this.geothermalGradient = gradient;
  }

  /**
   * Set formation thermal conductivity.
   *
   * @param k conductivity in W/m·K
   */
  public void setFormationThermalConductivity(double k) {
    this.formationThermalConductivity = k;
  }

  /**
   * Set overall heat transfer coefficient.
   *
   * @param u coefficient in W/m²·K
   */
  public void setOverallHeatTransferCoefficient(double u) {
    this.overallHeatTransferCoefficient = u;
  }

  /**
   * Set production time for Ramey model.
   *
   * @param days production time in days
   */
  public void setProductionTime(double days) {
    this.productionTime = days;
  }

  /**
   * Set number of segments for numerical integration.
   *
   * @param n number of segments
   */
  public void setNumberOfSegments(int n) {
    this.numberOfSegments = n;
  }
}
