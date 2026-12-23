package neqsim.process.equipment.pipeline;

import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.Logger;
import neqsim.process.equipment.stream.Stream;
import neqsim.process.equipment.stream.StreamInterface;
import neqsim.thermo.ThermodynamicConstantsInterface;
import neqsim.thermo.system.SystemInterface;
import neqsim.thermodynamicoperations.ThermodynamicOperations;

/**
 * High-level safety analysis module for CO2 injection wells. Combines steady-state wellbore flow simulation, phase
 * boundary analysis, impurity enrichment mapping, shutdown assessment, choke JT analysis, and depressurization timeline
 * into a single analysis tool.
 *
 * <p>
 * This analyzer integrates multiple NeqSim capabilities:
 * <ul>
 * <li>{@link PipeBeggsAndBrills} for steady-state wellbore pressure and temperature profiles</li>
 * <li>{@link CO2FlowCorrections} for CO2-specific flow corrections</li>
 * <li>TP flash calculations for phase boundary and impurity enrichment mapping</li>
 * <li>{@link neqsim.process.equipment.valve.ThrottlingValve} for choke JT analysis</li>
 * <li>{@link TransientWellbore} for shutdown cooling simulation</li>
 * </ul>
 *
 * <p>
 * Usage example:
 *
 * <pre>
 * CO2InjectionWellAnalyzer analyzer = new CO2InjectionWellAnalyzer("SmeaheiaWell");
 * analyzer.setFluid(co2Fluid);
 * analyzer.setWellGeometry(1300.0, 0.1571, 4.5e-5);
 * analyzer.setOperatingConditions(90.0, 25.0, 150000.0);
 * analyzer.setFormationTemperature(4.0, 43.0);
 * analyzer.runFullAnalysis();
 * Map&lt;String, Object&gt; results = analyzer.getResults();
 * boolean safe = analyzer.isSafeToOperate();
 * </pre>
 *
 * @author neqsim
 * @version 1.0
 */
public class CO2InjectionWellAnalyzer {

  /** Logger object for class. */
  private static final Logger logger = LogManager.getLogger(CO2InjectionWellAnalyzer.class);

  /** Number of equally long depth intervals used in the design and shut-in well columns. */
  private static final int DEPTH_INTERVALS = 20;

  /** Highest pressure in the search for the change from dense phase to gas, in bara. */
  private static final double PHASE_SEARCH_MAX_PRESSURE = 300.0;

  /** Lowest pressure in the search for the change from dense phase to gas, in bara. */
  private static final double PHASE_SEARCH_MIN_PRESSURE = 5.0;

  /** Pressure step in the search for the change from dense phase to gas, in bar. */
  private static final double PHASE_SEARCH_STEP = 1.0;

  /** Pressure accuracy of a located phase change, in bar. */
  private static final double PHASE_CHANGE_TOLERANCE = 0.01;

  /**
   * Density ratio across {@link #PHASE_CHANGE_TOLERANCE} that identifies a phase change. A continuous density curve
   * changes far less than this over 0.01 bar, also close to the critical point.
   */
  private static final double PHASE_CHANGE_DENSITY_RATIO = 1.1;

  /** Shut-in status: one phase in the whole well, and no change from dense phase to gas. */
  private static final String STATUS_SINGLE_PHASE = "single_phase";

  /** Shut-in status: gas is present and every registered impurity is within its limit. */
  private static final String STATUS_WITHIN_LIMITS = "gas_within_impurity_limits";

  /** Shut-in status: gas is present and at least one impurity is above its limit. */
  private static final String STATUS_LIMIT_EXCEEDED = "impurity_limit_exceeded";

  /** Shut-in status: gas is present, but no impurity limit has been registered to accept it. */
  private static final String STATUS_NO_LIMIT = "gas_without_registered_limit";

  /** Shut-in status: the calculation gives no basis for a verdict. */
  private static final String STATUS_NOT_EVALUATED = "not_evaluated";

  /** Well name/tag. */
  private final String name;

  /** The injection fluid (will be cloned for each analysis). */
  private SystemInterface fluid;

  /** Well depth in meters. */
  private double wellDepth = 1300.0;

  /** Tubing inner diameter in meters. */
  private double tubingID = 0.1571;

  /** Pipe roughness in meters. */
  private double roughness = 4.5e-5;

  /** Wellhead pressure in bara. */
  private double wellheadPressure = 90.0;

  /** Wellhead temperature in Celsius. */
  private double wellheadTemperatureC = 25.0;

  /** Design mass flow rate in kg/hr. */
  private double designFlowRate = 150000.0;

  /** Formation temperature at wellhead in Celsius. */
  private double formationTempTopC = 4.0;

  /** Formation temperature at bottom-hole in Celsius. */
  private double formationTempBottomC = 43.0;

  /** Components to track for impurity enrichment. */
  private final List<String> trackedComponents = new ArrayList<>();

  /** Alarm thresholds for tracked components (mole fraction in gas phase). */
  private final Map<String, Double> alarmThresholds = new LinkedHashMap<>();

  /** Results from the full analysis. */
  private final Map<String, Object> results = new LinkedHashMap<>();

  /** Whether the analysis has been run. */
  private boolean analysisComplete = false;

  /**
   * Constructor for CO2InjectionWellAnalyzer.
   *
   * @param name the analyzer name/tag
   */
  public CO2InjectionWellAnalyzer(String name) {
    this.name = name;
  }

  /**
   * Sets the injection fluid.
   *
   * @param fluid the thermodynamic system representing the injection fluid
   */
  public void setFluid(SystemInterface fluid) {
    this.fluid = fluid;
    analysisComplete = false;
  }

  /**
   * Sets the well geometry parameters.
   *
   * @param depthMeters the well measured depth in meters
   * @param tubingIDMeters the tubing inner diameter in meters
   * @param roughnessMeters the pipe roughness in meters
   */
  public void setWellGeometry(double depthMeters, double tubingIDMeters, double roughnessMeters) {
    this.wellDepth = depthMeters;
    this.tubingID = tubingIDMeters;
    this.roughness = roughnessMeters;
    analysisComplete = false;
  }

  /**
   * Sets the operating conditions at the wellhead.
   *
   * @param pressureBara wellhead pressure in bara
   * @param temperatureC wellhead temperature in Celsius
   * @param flowRateKgPerHr design mass flow rate in kg/hr
   */
  public void setOperatingConditions(double pressureBara, double temperatureC, double flowRateKgPerHr) {
    this.wellheadPressure = pressureBara;
    this.wellheadTemperatureC = temperatureC;
    this.designFlowRate = flowRateKgPerHr;
    analysisComplete = false;
  }

  /**
   * Sets the formation (geothermal) temperature at the wellhead and bottom-hole.
   *
   * @param topTempC formation temperature at wellhead in Celsius
   * @param bottomTempC formation temperature at bottom-hole in Celsius
   */
  public void setFormationTemperature(double topTempC, double bottomTempC) {
    this.formationTempTopC = topTempC;
    this.formationTempBottomC = bottomTempC;
    analysisComplete = false;
  }

  /**
   * Adds a component to track for impurity enrichment analysis.
   *
   * @param componentName the component name (e.g., "hydrogen")
   * @param alarmMolFrac the gas phase mole fraction alarm threshold (e.g., 0.04 for 4%)
   */
  public void addTrackedComponent(String componentName, double alarmMolFrac) {
    trackedComponents.add(componentName);
    alarmThresholds.put(componentName, alarmMolFrac);
    analysisComplete = false;
  }

  /**
   * Runs the full analysis: steady-state, phase boundary scan, enrichment map, and shutdown assessment.
   */
  public void runFullAnalysis() {
    analysisComplete = false;
    results.clear();
    results.put("name", name);

    // 1. Steady-state design case
    Map<String, Object> designCase = runDesignCase();
    results.put("design_case", designCase);

    // 2. Phase boundary scan
    Map<String, Object> phaseScan = runPhaseBoundaryScan();
    results.put("phase_boundary_scan", phaseScan);

    // 3. Impurity enrichment map
    Map<String, Object> enrichmentMap = runEnrichmentMap();
    results.put("enrichment_map", enrichmentMap);

    // 4. Shutdown assessment, with the phase change at the coldest point of the shut-in well
    PhaseChange coldPhaseChange = findPhaseChange(formationTemperatureAt(0.0));
    Map<String, Object> shutdownAssessment = runShutdownAssessment(coldPhaseChange);
    results.put("shutdown_assessment", shutdownAssessment);

    // 5. Safe operating envelope summary
    Map<String, Object> safeEnvelope = determineSafeEnvelope(coldPhaseChange);
    results.put("safe_operating_envelope", safeEnvelope);

    analysisComplete = true;
  }

  /**
   * Runs the steady-state design case using PipeBeggsAndBrills. Returns BHP, BHT, flow regime.
   *
   * @return map of design case results
   */
  private Map<String, Object> runDesignCase() {
    Map<String, Object> result = new LinkedHashMap<>();

    SystemInterface wellFluid = fluid.clone();
    wellFluid.setTemperature(273.15 + wellheadTemperatureC);
    wellFluid.setPressure(wellheadPressure);

    Stream feed = new Stream("design-feed", wellFluid);
    feed.setFlowRate(designFlowRate, "kg/hr");
    feed.run();

    PipeBeggsAndBrills pipe = new PipeBeggsAndBrills("design-well", feed);
    pipe.setPipeWallRoughness(roughness);
    pipe.setLength(wellDepth);
    pipe.setElevation(-wellDepth); // downward injection
    pipe.setDiameter(tubingID);
    pipe.setNumberOfIncrements(DEPTH_INTERVALS);

    // Set formation temperature gradient
    double geothermalGrad = (formationTempBottomC - formationTempTopC) / wellDepth;
    pipe.setFormationTemperatureGradient(formationTempTopC, -geothermalGrad, "C");
    pipe.setHeatTransferMode(PipeBeggsAndBrills.HeatTransferMode.ESTIMATED_INNER_H);

    pipe.run();

    StreamInterface outlet = pipe.getOutletStream();
    result.put("BHP_bara", outlet.getPressure());
    result.put("BHT_C", outlet.getTemperature() - 273.15);
    result.put("n_phases", outlet.getThermoSystem().getNumberOfPhases());
    result.put("flow_regime", pipe.getFlowRegime().toString());

    List<FluidState> profile = calculateDesignProfile(pipe);
    addPhaseSummary(result, profile, pipe);
    addDesignAlarms(result, profile);
    return result;
  }

  /**
   * Calculates the fluid state at every calculated point of the flowing well, from the wellhead to the bottom.
   *
   * @param pipe the solved wellbore
   * @return the states in flow order; a point that could not be calculated is marked as not evaluated
   */
  private List<FluidState> calculateDesignProfile(PipeBeggsAndBrills pipe) {
    double[] pressures = pipe.getPressureProfile();
    double[] temperatures = pipe.getTemperatureProfile();
    int points = Math.min(pressures.length, temperatures.length);
    List<FluidState> profile = new ArrayList<>();
    for (int i = 0; i < points; i++) {
      double depth = points > 1 ? wellDepth * i / (points - 1) : 0.0;
      profile.add(flashAt(pressures[i], temperatures[i], depth));
    }
    return profile;
  }

  /**
   * Adds the phase results for the whole flowing well. Points with one phase can still have a phase change between
   * them: a pure fluid goes directly from gas to liquid. Such a change is found from the density, see
   * {@link #changesPhaseBetween(FluidState, FluidState)}.
   *
   * @param result the design case results to extend
   * @param profile the fluid states from the wellhead to the bottom
   * @param pipe the solved wellbore, whose flow regimes show two-phase flow of a pure fluid at its boiling point
   */
  private void addPhaseSummary(Map<String, Object> result, List<FluidState> profile, PipeBeggsAndBrills pipe) {
    int maxPhases = 0;
    double maxGasFraction = 0.0;
    boolean evaluable = !profile.isEmpty();
    boolean phaseChange = false;
    List<Double> twoPhaseDepths = new ArrayList<>();
    for (int i = 0; i < profile.size(); i++) {
      FluidState state = profile.get(i);
      if (!state.evaluated) {
        evaluable = false;
        continue;
      }
      maxPhases = Math.max(maxPhases, state.numberOfPhases);
      if (state.numberOfPhases > 1) {
        twoPhaseDepths.add(state.depth);
        if (state.hasGasPhase()) {
          maxGasFraction = Math.max(maxGasFraction, state.fluid.getPhase("gas").getBeta());
        }
      }
      phaseChange |= i > 0 && changesPhaseBetween(profile.get(i - 1), state);
    }
    boolean multiphaseFlow = false;
    for (PipeBeggsAndBrills.FlowRegime regime : pipe.getFlowRegimeProfileList()) {
      multiphaseFlow |= regime != PipeBeggsAndBrills.FlowRegime.SINGLE_PHASE;
    }
    result.put("wellhead_n_phases", profile.isEmpty() ? 0 : profile.get(0).numberOfPhases);
    result.put("max_n_phases", maxPhases);
    result.put("max_two_phase_gas_mol_frac", maxGasFraction);
    result.put("two_phase_min_depth_m", twoPhaseDepths.isEmpty() ? null : twoPhaseDepths.get(0));
    result.put("two_phase_max_depth_m",
        twoPhaseDepths.isEmpty() ? null : twoPhaseDepths.get(twoPhaseDepths.size() - 1));
    result.put("phase_change_in_well", phaseChange || multiphaseFlow || maxPhases > 1);
    result.put("profile_evaluable", evaluable);
  }

  /**
   * Compares each registered component with its limit, using the highest gas phase fraction anywhere in the flowing
   * well. A missing component or a failed point makes the verdict unknown.
   *
   * @param result the design case results to extend
   * @param profile the fluid states from the wellhead to the bottom
   */
  private void addDesignAlarms(Map<String, Object> result, List<FluidState> profile) {
    Map<String, Object> alarms = new LinkedHashMap<>();
    boolean anyAlarmExceeded = false;
    boolean alarmsEvaluable = true;
    for (Map.Entry<String, Double> entry : alarmThresholds.entrySet()) {
      GasReading reading = highestGasReading(entry.getKey(), profile);
      double threshold = entry.getValue();
      String status;
      if (!fluid.hasComponent(entry.getKey())) {
        status = "component_missing";
        alarmsEvaluable = false;
      } else if (threshold <= 0.0) {
        status = "disabled";
      } else if (!reading.evaluated || !Double.isFinite(threshold)) {
        status = "unavailable";
        alarmsEvaluable = false;
      } else if (reading.moleFraction == null) {
        status = "no_gas_phase";
      } else {
        status = reading.moleFraction > threshold ? "exceeded" : "within_limit";
      }
      boolean compared = "exceeded".equals(status) || "within_limit".equals(status);
      Map<String, Object> alarm = new LinkedHashMap<>();
      alarm.put("threshold_mol_frac", threshold);
      alarm.put("gas_mol_frac", compared ? reading.moleFraction : null);
      alarm.put("depth_m", compared ? reading.depth : null);
      alarm.put("alarm_exceeded", "exceeded".equals(status));
      alarm.put("status", status);
      alarms.put(entry.getKey(), alarm);
      anyAlarmExceeded |= "exceeded".equals(status);
    }
    result.put("alarm_results", alarms);
    result.put("any_alarm_exceeded", anyAlarmExceeded);
    result.put("alarms_evaluable", alarmsEvaluable);
  }

  /**
   * Finds the highest gas phase fraction of a component in a column of fluid states.
   *
   * @param component the component name
   * @param states the fluid states to search
   * @return the highest reading; not evaluated if a point failed or a reading is not a number
   */
  private GasReading highestGasReading(String component, List<FluidState> states) {
    GasReading highest = new GasReading();
    for (FluidState state : states) {
      highest.evaluated &= state.evaluated;
      if (!state.hasGasPhase() || !state.fluid.hasComponent(component)) {
        continue;
      }
      double fraction = state.fluid.getPhase("gas").getComponent(component).getx();
      if (!Double.isFinite(fraction)) {
        highest.evaluated = false;
      } else if (highest.moleFraction == null || fraction > highest.moleFraction) {
        highest.moleFraction = fraction;
        highest.depth = state.depth;
      }
    }
    return highest;
  }

  /**
   * Scans the P-T space to identify two-phase conditions.
   *
   * @return map with two-phase boundary information
   */
  private Map<String, Object> runPhaseBoundaryScan() {
    Map<String, Object> result = new LinkedHashMap<>();
    int twoPhaseCount = 0;
    double minTwoPhaseP = Double.MAX_VALUE;
    double maxTwoPhaseP = 0;
    double minTwoPhaseT = Double.MAX_VALUE;
    double maxTwoPhaseT = -Double.MAX_VALUE;

    for (double tempC = -30; tempC <= 30; tempC += 2) {
      for (double pBara = 10; pBara <= 100; pBara += 2) {
        SystemInterface testFluid = fluid.clone();
        testFluid.setTemperature(273.15 + tempC);
        testFluid.setPressure(pBara);
        ThermodynamicOperations ops = new ThermodynamicOperations(testFluid);
        try {
          ops.TPflash();
          if (testFluid.getNumberOfPhases() > 1) {
            twoPhaseCount++;
            minTwoPhaseP = Math.min(minTwoPhaseP, pBara);
            maxTwoPhaseP = Math.max(maxTwoPhaseP, pBara);
            minTwoPhaseT = Math.min(minTwoPhaseT, tempC);
            maxTwoPhaseT = Math.max(maxTwoPhaseT, tempC);
          }
        } catch (Exception e) {
          // skip failed flash
        }
      }
    }

    result.put("two_phase_points_found", twoPhaseCount);
    if (twoPhaseCount > 0) {
      result.put("P_range_bara_min", minTwoPhaseP);
      result.put("P_range_bara_max", maxTwoPhaseP);
      result.put("T_range_C_min", minTwoPhaseT);
      result.put("T_range_C_max", maxTwoPhaseT);
    }
    return result;
  }

  /**
   * Maps impurity enrichment across the two-phase region for all tracked components.
   *
   * @return map of enrichment data
   */
  private Map<String, Object> runEnrichmentMap() {
    Map<String, Object> result = new LinkedHashMap<>();

    double[] tempsScan = {0, 4, 8, 12, 25};
    for (double tempC : tempsScan) {
      Map<String, Object> tempResult = new LinkedHashMap<>();
      double maxH2 = 0;
      double maxEnrich = 0;
      double twoPhaseMinP = Double.MAX_VALUE;
      double twoPhaseMaxP = 0;

      for (double pBara = 10; pBara <= 100; pBara += 1) {
        SystemInterface testFluid = fluid.clone();
        testFluid.setTemperature(273.15 + tempC);
        testFluid.setPressure(pBara);
        ThermodynamicOperations ops = new ThermodynamicOperations(testFluid);
        try {
          ops.TPflash();
          if (testFluid.getNumberOfPhases() > 1 && testFluid.hasPhaseType("gas")) {
            twoPhaseMinP = Math.min(twoPhaseMinP, pBara);
            twoPhaseMaxP = Math.max(twoPhaseMaxP, pBara);

            for (String comp : trackedComponents) {
              try {
                double yi = testFluid.getPhase("gas").getComponent(comp).getx();
                double zi = testFluid.getComponent(comp).getz();
                if (yi > maxH2) {
                  maxH2 = yi;
                }
                double enrichment = zi > 0 ? yi / zi : 0;
                if (enrichment > maxEnrich) {
                  maxEnrich = enrichment;
                }
              } catch (Exception e) {
                // component not found
              }
            }
          }
        } catch (Exception e) {
          // skip failed flash
        }
      }

      if (twoPhaseMinP < Double.MAX_VALUE) {
        tempResult.put("two_phase_bara", twoPhaseMinP + "-" + twoPhaseMaxP);
        tempResult.put("max_impurity_mol_frac", maxH2);
        tempResult.put("max_enrichment_factor", maxEnrich);
      } else {
        tempResult.put("two_phase_bara", "none");
        tempResult.put("max_impurity_mol_frac", 0.0);
        tempResult.put("max_enrichment_factor", 0.0);
      }
      result.put(String.valueOf((int) tempC) + "C", tempResult);
    }
    return result;
  }

  /**
   * Assesses the shut-in well at several trapped wellhead pressures. The well has the formation temperature and the
   * injected composition at every depth.
   *
   * @param coldPhaseChange the change from dense phase to gas at the formation temperature of the wellhead
   * @return map of shutdown assessment results
   */
  private Map<String, Object> runShutdownAssessment(PhaseChange coldPhaseChange) {
    Map<String, Object> result = new LinkedHashMap<>();
    double[] testWHPs = {90, 80, 70, 60, 55, 50, 45};
    for (double whp : testWHPs) {
      List<FluidState> column = calculateShutInColumn(whp);
      result.put("WHP_" + (int) whp + "_bara", assessShutInColumn(column, coldPhaseChange));
    }
    return result;
  }

  /**
   * Calculates the shut-in column from the wellhead down. The weight of the fluid gives the pressure: over each
   * interval the pressure rises by the mean density of its two ends times gravity and height (Heun's method, one
   * predictor and one corrector step). The density comes from the fluid itself, because a column with gas is much
   * lighter than one with liquid CO2.
   *
   * @param wellheadShutInPressure trapped wellhead pressure in bara
   * @return the fluid states from the wellhead to the bottom; ends at the first point that could not be calculated
   */
  private List<FluidState> calculateShutInColumn(double wellheadShutInPressure) {
    List<FluidState> column = new ArrayList<>();
    double interval = wellDepth / DEPTH_INTERVALS;
    double barPerDensity = ThermodynamicConstantsInterface.gravity * interval / 1.0e5;
    FluidState current = flashAt(wellheadShutInPressure, formationTemperatureAt(0.0), 0.0);
    column.add(current);
    for (int i = 1; i <= DEPTH_INTERVALS && current.evaluated; i++) {
      double depth = i * interval;
      double temperature = formationTemperatureAt(depth);
      double upperDensity = current.getMassDensity();
      FluidState predicted = flashAt(current.pressure + upperDensity * barPerDensity, temperature, depth);
      if (predicted.evaluated) {
        double meanDensity = 0.5 * (upperDensity + predicted.getMassDensity());
        current = flashAt(current.pressure + meanDensity * barPerDensity, temperature, depth);
      } else {
        current = predicted;
      }
      column.add(current);
    }
    return column;
  }

  /**
   * Gives the verdict for one shut-in column. Gas is present when a point has a gas phase next to a liquid, when the
   * wellhead pressure is below the change from dense phase to gas, or when the fluid changes phase between two depths.
   * Gas is accepted only when at least one impurity limit is registered and all of them are met. Above the critical
   * temperature there is no phase change, so a thin supercritical fluid counts as one phase and not as gas.
   *
   * @param column the fluid states from the wellhead to the bottom
   * @param coldPhaseChange the change from dense phase to gas at the formation temperature of the wellhead
   * @return map with the phase results, the highest registered impurity fraction in the gas, the verdict and its status
   */
  private Map<String, Object> assessShutInColumn(List<FluidState> column, PhaseChange coldPhaseChange) {
    FluidState wellhead = column.get(0);
    boolean evaluated = !coldPhaseChange.unknown;
    boolean hasTwoPhase = false;
    double twoPhaseDepthMax = 0;
    boolean gasAtWellhead = coldPhaseChange.isFound() && wellhead.pressure < coldPhaseChange.densePressure;
    boolean phaseChange = false;
    List<FluidState> gasStates = new ArrayList<>();
    for (int i = 0; i < column.size(); i++) {
      FluidState state = column.get(i);
      evaluated &= state.evaluated;
      boolean twoPhase = state.numberOfPhases > 1 && state.hasGasPhase();
      if (twoPhase) {
        hasTwoPhase = true;
        twoPhaseDepthMax = state.depth;
      }
      if (i > 0) {
        phaseChange |= changesPhaseBetween(column.get(i - 1), state);
      }
      if (twoPhase || (gasAtWellhead && !phaseChange)) {
        gasStates.add(state);
      }
    }
    boolean hasGas = hasTwoPhase || gasAtWellhead || phaseChange;
    double maxImpurity = 0;
    for (String component : trackedComponents) {
      Double fraction = highestGasReading(component, gasStates).moleFraction;
      maxImpurity = fraction == null ? maxImpurity : Math.max(maxImpurity, fraction);
    }
    String status = shutInStatus(evaluated, hasGas, gasStates);

    Map<String, Object> result = new LinkedHashMap<>();
    result.put("has_two_phase", hasTwoPhase);
    result.put("has_gas", hasGas);
    result.put("max_impurity_mol_frac", maxImpurity);
    result.put("two_phase_max_depth_m", twoPhaseDepthMax);
    FluidState bottom = column.get(column.size() - 1);
    result.put("BHP_bara", bottom.evaluated ? bottom.pressure : null);
    result.put("status", status);
    result.put("safe", STATUS_SINGLE_PHASE.equals(status) || STATUS_WITHIN_LIMITS.equals(status));
    return result;
  }

  /**
   * Compares the gas in a shut-in column with the registered impurity limits. A limit of zero or less is disabled, as
   * in the design case, and does not accept gas.
   *
   * @param evaluated whether every point was calculated and the phase of the wellhead fluid is known
   * @param hasGas whether gas is present in the column
   * @param gasStates the fluid states with gas
   * @return the status text
   */
  private String shutInStatus(boolean evaluated, boolean hasGas, List<FluidState> gasStates) {
    if (!evaluated) {
      return STATUS_NOT_EVALUATED;
    }
    if (!hasGas) {
      return STATUS_SINGLE_PHASE;
    }
    int limitsCompared = 0;
    boolean allReadingsAvailable = true;
    for (Map.Entry<String, Double> entry : alarmThresholds.entrySet()) {
      double threshold = entry.getValue();
      if (threshold <= 0.0) {
        continue;
      }
      GasReading reading = highestGasReading(entry.getKey(), gasStates);
      if (!reading.evaluated || reading.moleFraction == null || !Double.isFinite(threshold)) {
        allReadingsAvailable = false;
      } else if (reading.moleFraction > threshold) {
        return STATUS_LIMIT_EXCEEDED;
      }
      limitsCompared++;
    }
    if (limitsCompared == 0) {
      return STATUS_NO_LIMIT;
    }
    return allReadingsAvailable ? STATUS_WITHIN_LIMITS : STATUS_NOT_EVALUATED;
  }

  /**
   * Determines the lowest wellhead pressure that keeps the cold shut-in fluid in dense phase.
   *
   * @param coldPhaseChange the change from dense phase to gas at the formation temperature of the wellhead
   * @return map with safe envelope parameters; the pressures are null, with a reason, when no limit was found
   */
  private Map<String, Object> determineSafeEnvelope(PhaseChange coldPhaseChange) {
    Map<String, Object> result = new LinkedHashMap<>();
    boolean found = coldPhaseChange.isFound();
    // Rounded up to a whole bar, so the reported limit is never below the calculated phase change.
    result.put("min_safe_WHP_cold_bara", found ? Math.ceil(coldPhaseChange.densePressure) : null);
    result.put("phase_change_pressure_cold_bara", found ? coldPhaseChange.densePressure : null);
    result.put("min_safe_WHP_status", coldPhaseChange.status);
    result.put("seabed_temp_C", formationTempTopC);
    result.put("co2_dominated", CO2FlowCorrections.isCO2DominatedFluid(fluid));

    // The first gas that forms has the highest concentration of light impurities.
    boolean anyAlarmExceeded = false;
    Map<String, Object> alarmResults = new LinkedHashMap<>();
    if (found) {
      for (Map.Entry<String, Double> entry : alarmThresholds.entrySet()) {
        FluidState firstGas = coldPhaseChange.gasSide;
        if (firstGas.hasGasPhase() && firstGas.fluid.hasComponent(entry.getKey())) {
          double gasFraction = firstGas.fluid.getPhase("gas").getComponent(entry.getKey()).getx();
          boolean exceeded = entry.getValue() > 0.0 && gasFraction > entry.getValue();
          alarmResults.put(entry.getKey() + "_max_gas_frac", gasFraction);
          alarmResults.put(entry.getKey() + "_alarm_exceeded", exceeded);
          anyAlarmExceeded |= exceeded;
        }
      }
    }
    result.put("alarm_results", alarmResults);
    result.put("any_alarm_exceeded", anyAlarmExceeded);
    return result;
  }

  /**
   * Finds the pressure where the fluid leaves the dense phase when the pressure falls at constant temperature. The
   * search goes down from a high pressure in steps. A step where a second phase appears, or where the density drops
   * sharply, is halved until the change is located. Looking at the density as well as at the number of phases is
   * necessary because a pure component is never two-phase in a TP flash, and an almost pure one only in a very narrow
   * pressure range. It also needs no bubble point solver, so it works for every equation of state.
   *
   * @param temperature temperature in Kelvin
   * @return the phase change, or the reason why none was found
   */
  private PhaseChange findPhaseChange(double temperature) {
    FluidState upper = flashAt(PHASE_SEARCH_MAX_PRESSURE, temperature, 0.0);
    if (!upper.evaluated) {
      return PhaseChange.unknown("flash_failed");
    }
    if (upper.numberOfPhases > 1) {
      return PhaseChange.unknown("two_phase_at_" + (int) PHASE_SEARCH_MAX_PRESSURE + "_bara");
    }
    int steps = (int) Math.round((PHASE_SEARCH_MAX_PRESSURE - PHASE_SEARCH_MIN_PRESSURE) / PHASE_SEARCH_STEP);
    for (int i = 1; i <= steps; i++) {
      FluidState lower = flashAt(PHASE_SEARCH_MAX_PRESSURE - i * PHASE_SEARCH_STEP, temperature, 0.0);
      if (!lower.evaluated) {
        return PhaseChange.unknown("flash_failed");
      }
      FluidState[] bracket = locatePhaseChange(upper, lower);
      if (bracket != null) {
        return PhaseChange.between(bracket[0], bracket[1]);
      }
      upper = lower;
    }
    return PhaseChange.none();
  }

  /**
   * Checks whether a fluid with one phase at two neighbouring depths changes between dense phase and gas between them.
   *
   * @param first the first state
   * @param second the second state
   * @return true if both states have one phase and there is a phase change between them
   */
  private boolean changesPhaseBetween(FluidState first, FluidState second) {
    return first.evaluated && second.evaluated && first.numberOfPhases == 1 && second.numberOfPhases == 1
        && locatePhaseChange(first, second) != null;
  }

  /**
   * Locates a phase change on the straight line in pressure and temperature between a state with one phase and another
   * state. The interval is halved, and the half with the second phase or with the larger density change is kept. Over a
   * small enough interval a continuous density curve has no change left, while a real phase change still has a jump.
   *
   * @param singlePhase a state with one phase
   * @param other the state at the other end of the line
   * @return the state with one phase and the state on the other side of the phase change, or null if there is none
   */
  private FluidState[] locatePhaseChange(FluidState singlePhase, FluidState other) {
    FluidState near = singlePhase;
    FluidState far = other;
    while (far.numberOfPhases > 1 || densityRatio(near, far) > PHASE_CHANGE_DENSITY_RATIO) {
      if (Math.abs(near.pressure - far.pressure) <= PHASE_CHANGE_TOLERANCE
          && Math.abs(near.temperature - far.temperature) <= PHASE_CHANGE_TOLERANCE) {
        return new FluidState[] {near, far};
      }
      FluidState middle = flashAt(0.5 * (near.pressure + far.pressure), 0.5 * (near.temperature + far.temperature),
          0.5 * (near.depth + far.depth));
      if (!middle.evaluated) {
        // The change is inside this interval. Keeping the wider interval is the cautious answer.
        return new FluidState[] {near, far};
      }
      boolean changeIsInNearHalf = middle.numberOfPhases > 1
          || (far.numberOfPhases == 1 && densityRatio(near, middle) >= densityRatio(middle, far));
      if (changeIsInNearHalf) {
        far = middle;
      } else {
        near = middle;
      }
    }
    return null;
  }

  /**
   * Gives the ratio between the higher and the lower density of two states with one phase.
   *
   * @param first the first state
   * @param second the second state
   * @return the density ratio, 1 or higher
   */
  private static double densityRatio(FluidState first, FluidState second) {
    return Math.max(first.phaseDensity, second.phaseDensity) / Math.min(first.phaseDensity, second.phaseDensity);
  }

  /**
   * Gives the formation temperature at a depth, from a straight line between the wellhead and the bottom.
   *
   * @param depth depth in meters
   * @return temperature in Kelvin
   */
  private double formationTemperatureAt(double depth) {
    return 273.15 + formationTempTopC + (formationTempBottomC - formationTempTopC) * depth / wellDepth;
  }

  /**
   * Flashes a copy of the injection fluid.
   *
   * @param pressure pressure in bara
   * @param temperature temperature in Kelvin
   * @param depth depth in meters, kept with the result
   * @return the fluid state; marked as not evaluated if the flash failed or gave an unusable density
   */
  private FluidState flashAt(double pressure, double temperature, double depth) {
    SystemInterface testFluid = fluid.clone();
    testFluid.setTemperature(temperature);
    testFluid.setPressure(pressure);
    try {
      new ThermodynamicOperations(testFluid).TPflash();
      return new FluidState(testFluid, pressure, temperature, depth);
    } catch (RuntimeException e) {
      logger.warn("CO2 well {}: flash failed at {} bara and {} K", name, pressure, temperature, e);
      return new FluidState(null, pressure, temperature, depth);
    }
  }

  /**
   * Whether the flowing design case is acceptable along the whole well, wellhead included: one phase at every
   * calculated point, no phase change between the points, and all registered gas-phase impurity alarms evaluable and
   * within their thresholds. A missing component or unavailable reading fails the screening verdict closed. The verdict
   * does not cover shutdown, see {@code shutdown_assessment}, and does not qualify casing, cement, or other well
   * integrity.
   *
   * @return true if the flowing well has one phase with no registered alarm exceeded
   */
  @SuppressWarnings("unchecked")
  public boolean isSafeToOperate() {
    if (!analysisComplete) {
      return false;
    }
    Map<String, Object> designCase = (Map<String, Object>) results.get("design_case");
    if (designCase == null) {
      return false;
    }
    int nPhases = (int) designCase.getOrDefault("n_phases", 0);
    return nPhases == 1 && Boolean.TRUE.equals(designCase.get("profile_evaluable"))
        && Boolean.FALSE.equals(designCase.get("phase_change_in_well"))
        && Boolean.TRUE.equals(designCase.get("alarms_evaluable"))
        && !Boolean.TRUE.equals(designCase.get("any_alarm_exceeded"));
  }

  /**
   * Gets all analysis results.
   *
   * @return a map of result category to result data
   */
  public Map<String, Object> getResults() {
    return results;
  }

  /**
   * Gets the analyzer name.
   *
   * @return the analyzer name
   */
  public String getName() {
    return name;
  }

  /**
   * Whether the analysis has been completed.
   *
   * @return true if runFullAnalysis() has been called
   */
  public boolean isAnalysisComplete() {
    return analysisComplete;
  }

  /** Result of one flash of the injection fluid at a point in the well. */
  private static final class FluidState {
    /** The flashed fluid, or null if the flash failed. */
    private final SystemInterface fluid;
    /** Pressure in bara. */
    private final double pressure;
    /** Temperature in Kelvin. */
    private final double temperature;
    /** Depth in meters. */
    private final double depth;
    /** Number of phases, or 0 if the flash failed. */
    private final int numberOfPhases;
    /** Density of the first phase from the equation of state; only used to compare states with each other. */
    private final double phaseDensity;
    /** Whether the state can be used. */
    private final boolean evaluated;

    /**
     * Stores a flashed fluid.
     *
     * @param fluid the flashed fluid, or null if the flash failed
     * @param pressure pressure in bara
     * @param temperature temperature in Kelvin
     * @param depth depth in meters
     */
    private FluidState(SystemInterface fluid, double pressure, double temperature, double depth) {
      this.fluid = fluid;
      this.pressure = pressure;
      this.temperature = temperature;
      this.depth = depth;
      this.phaseDensity = fluid == null ? Double.NaN : fluid.getPhase(0).getDensity();
      this.evaluated = Double.isFinite(phaseDensity) && phaseDensity > 0.0;
      this.numberOfPhases = evaluated ? fluid.getNumberOfPhases() : 0;
    }

    /**
     * Whether the fluid has a phase of type gas. The equation of state also gives this type to some dense fluids.
     *
     * @return true if there is a phase of type gas
     */
    private boolean hasGasPhase() {
      return evaluated && fluid.hasPhaseType("gas");
    }

    /**
     * Calculates the mass density of the total fluid, with volume correction.
     *
     * @return density in kg/m3
     */
    private double getMassDensity() {
      fluid.initPhysicalProperties("density");
      return fluid.getDensity("kg/m3");
    }
  }

  /** Highest gas phase fraction of one component. */
  private static final class GasReading {
    /** Mole fraction in the gas phase, or null if there is no gas phase. */
    private Double moleFraction;
    /** Depth of the reading in meters, or null if there is no gas phase. */
    private Double depth;
    /** Whether all points could be read. */
    private boolean evaluated = true;
  }

  /** Change from dense phase to gas or two phases at constant temperature. */
  private static final class PhaseChange {
    /** Lowest pressure with dense phase only, in bara. NaN if no change was found. */
    private final double densePressure;
    /** Fluid state just below the change, or null if no change was found. */
    private final FluidState gasSide;
    /** Status text for the results. */
    private final String status;
    /** Whether the search failed, so that nothing is known about the phase. */
    private final boolean unknown;

    /**
     * Stores a search result.
     *
     * @param densePressure lowest pressure with dense phase only, in bara
     * @param gasSide fluid state just below the change
     * @param status status text for the results
     * @param unknown whether the search failed
     */
    private PhaseChange(double densePressure, FluidState gasSide, String status, boolean unknown) {
      this.densePressure = densePressure;
      this.gasSide = gasSide;
      this.status = status;
      this.unknown = unknown;
    }

    /**
     * Creates the result for a located change.
     *
     * @param dense the state on the dense side
     * @param gasSide the state on the other side
     * @return the phase change
     */
    private static PhaseChange between(FluidState dense, FluidState gasSide) {
      return new PhaseChange(dense.pressure, gasSide, "found", false);
    }

    /**
     * Creates the result for a fluid without a phase change in the searched range, such as a supercritical fluid.
     *
     * @return the phase change
     */
    private static PhaseChange none() {
      return new PhaseChange(Double.NaN, null, "no_phase_change_between_" + (int) PHASE_SEARCH_MIN_PRESSURE + "_and_"
          + (int) PHASE_SEARCH_MAX_PRESSURE + "_bara", false);
    }

    /**
     * Creates the result for a search that failed.
     *
     * @param reason the reason
     * @return the phase change
     */
    private static PhaseChange unknown(String reason) {
      return new PhaseChange(Double.NaN, null, reason, true);
    }

    /**
     * Whether a phase change was located.
     *
     * @return true if located
     */
    private boolean isFound() {
      return gasSide != null;
    }
  }
}
