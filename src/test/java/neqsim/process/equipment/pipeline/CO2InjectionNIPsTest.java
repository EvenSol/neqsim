package neqsim.process.equipment.pipeline;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertNotNull;
import static org.junit.jupiter.api.Assertions.assertNull;
import static org.junit.jupiter.api.Assertions.assertTrue;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.BeforeAll;
import org.junit.jupiter.api.Test;
import neqsim.process.equipment.stream.Stream;
import neqsim.process.measurementdevice.ImpurityMonitor;
import neqsim.process.processmodel.ProcessSystem;
import neqsim.thermo.system.SystemInterface;
import neqsim.thermo.system.SystemPrEos;
import neqsim.thermo.system.SystemSrkEos;

/**
 * Tests for NeqSim Improvement Proposals (NIPs) 1-6 related to CO2 injection well analysis.
 *
 * <ul>
 * <li>NIP-1: Formation temperature gradient in PipeBeggsAndBrills</li>
 * <li>NIP-2: ImpurityMonitor measurement device</li>
 * <li>NIP-3: TransientWellbore shutdown model</li>
 * <li>NIP-4: CO2FlowCorrections utility</li>
 * <li>NIP-5: GERG-2008 vs SRK pipe flow comparison</li>
 * <li>NIP-6: CO2InjectionWellAnalyzer</li>
 * </ul>
 */
public class CO2InjectionNIPsTest {

  private static SystemInterface co2Fluid;

  /**
   * Creates a CO2-rich fluid with H2 and N2 impurities (Smeaheia-like composition).
   */
  @BeforeAll
  static void setup() {
    co2Fluid = new SystemSrkEos(273.15 + 25.0, 90.0);
    co2Fluid.addComponent("CO2", 0.97);
    co2Fluid.addComponent("hydrogen", 0.01);
    co2Fluid.addComponent("nitrogen", 0.015);
    co2Fluid.addComponent("methane", 0.005);
    co2Fluid.setMixingRule(2);
    co2Fluid.init(0);
  }

  // ===== NIP-1: Formation Temperature Gradient in PipeBeggsAndBrills =====

  @Test
  public void testFormationTemperatureGradient() {
    SystemInterface fluid = co2Fluid.clone();
    fluid.setTemperature(273.15 + 25.0);
    fluid.setPressure(90.0);

    Stream feed = new Stream("feed", fluid);
    feed.setFlowRate(150000.0, "kg/hr");

    PipeBeggsAndBrills pipe = new PipeBeggsAndBrills("well", feed);
    pipe.setPipeWallRoughness(4.5e-5);
    pipe.setLength(1300.0);
    pipe.setElevation(-1300.0);
    pipe.setDiameter(0.1571);
    pipe.setNumberOfIncrements(10);

    // Set formation temperature gradient (4C at top, negative gradient means
    // temperature increases with depth for downward injection)
    double gradient = -(43.0 - 4.0) / 1300.0; // K/m (negative for increasing T with depth)
    pipe.setFormationTemperatureGradient(4.0, gradient, "C");
    pipe.setHeatTransferMode(PipeBeggsAndBrills.HeatTransferMode.ESTIMATED_INNER_H);

    ProcessSystem process = new ProcessSystem();
    process.add(feed);
    process.add(pipe);
    process.run();

    // Verify gradient was stored
    assertEquals(gradient, pipe.getFormationTemperatureGradient(), 1e-10);
    assertEquals(273.15 + 4.0, pipe.getSurfaceTemperatureAtInlet(), 0.1);

    // Verify outlet has reasonable temperature (should warm up during injection)
    double outletT = pipe.getOutletStream().getTemperature() - 273.15;
    assertTrue(outletT > 20, "Outlet temperature should be warm: " + outletT);
    assertTrue(outletT < 50, "Outlet temperature should be reasonable: " + outletT);
  }

  @Test
  public void testFormationTemperatureGradientKelvin() {
    SystemInterface fluid = co2Fluid.clone();
    fluid.setTemperature(273.15 + 25.0);
    fluid.setPressure(90.0);

    Stream feed = new Stream("feed", fluid);
    feed.setFlowRate(50000.0, "kg/hr");

    PipeBeggsAndBrills pipe = new PipeBeggsAndBrills("well-K", feed);
    pipe.setPipeWallRoughness(4.5e-5);
    pipe.setLength(1300.0);
    pipe.setElevation(-1300.0);
    pipe.setDiameter(0.1571);
    pipe.setNumberOfIncrements(5);

    // Set formation temperature gradient in Kelvin
    pipe.setFormationTemperatureGradient(277.15, -0.03, "K");
    assertEquals(277.15, pipe.getSurfaceTemperatureAtInlet(), 0.01);

    pipe.setHeatTransferMode(PipeBeggsAndBrills.HeatTransferMode.ESTIMATED_INNER_H);

    ProcessSystem process = new ProcessSystem();
    process.add(feed);
    process.add(pipe);
    process.run();

    double outletP = pipe.getOutletStream().getPressure();
    assertTrue(outletP > 90, "Pressure should increase with depth");
  }

  // ===== NIP-2: ImpurityMonitor =====

  @Test
  public void testImpurityMonitorSinglePhase() {
    SystemInterface fluid = co2Fluid.clone();
    fluid.setTemperature(273.15 + 25.0);
    fluid.setPressure(90.0);

    Stream stream = new Stream("monitor-test", fluid);
    stream.setFlowRate(100000.0, "kg/hr");
    stream.run();

    ImpurityMonitor monitor = new ImpurityMonitor("H2-Monitor", stream);
    monitor.addTrackedComponent("hydrogen", 0.04);
    monitor.addTrackedComponent("nitrogen", 0.10);

    // At 25C/90bar, CO2-rich fluid should be single-phase (dense/supercritical)
    double bulkH2 = monitor.getBulkMoleFraction("hydrogen");
    assertEquals(0.01, bulkH2, 0.001, "Bulk H2 should be ~1%");

    // Full report should contain entries for both tracked components
    Map<String, Map<String, Double>> report = monitor.getFullReport();
    assertNotNull(report.get("hydrogen"));
    assertNotNull(report.get("nitrogen"));
    assertNotNull(report.get("_phase_info"));
  }

  @Test
  public void testImpurityMonitorTwoPhase() {
    // Create conditions that produce two-phase (low-P CO2)
    SystemInterface fluid = co2Fluid.clone();
    fluid.setTemperature(273.15 + 4.0);
    fluid.setPressure(50.0);

    Stream stream = new Stream("two-phase-test", fluid);
    stream.setFlowRate(50000.0, "kg/hr");
    stream.run();

    ImpurityMonitor monitor = new ImpurityMonitor("H2-Monitor-TP", stream);
    monitor.addTrackedComponent("hydrogen", 0.04);
    monitor.setPrimaryComponent("hydrogen");

    int nPhases = monitor.getNumberOfPhases();
    if (nPhases > 1) {
      // If two-phase, enrichment factor should be > 1 for hydrogen
      double enrichment = monitor.getEnrichmentFactor("hydrogen");
      assertTrue(enrichment > 1.0, "H2 enrichment in gas phase should be > 1 in two-phase: " + enrichment);

      // getMeasuredValue should return gas phase H2 in mol%
      double measuredMol = monitor.getMeasuredValue("mol%");
      assertTrue(measuredMol > 1.0, "Gas phase H2 should be > 1 mol%: " + measuredMol);
    }
  }

  @Test
  public void testImpurityMonitorAlarm() {
    SystemInterface fluid = co2Fluid.clone();
    fluid.setTemperature(273.15 + 25.0);
    fluid.setPressure(90.0);

    Stream stream = new Stream("alarm-test", fluid);
    stream.setFlowRate(10000.0, "kg/hr");
    stream.run();

    ImpurityMonitor monitor = new ImpurityMonitor("alarm-monitor", stream);
    // Set threshold extremely low so it should exceed
    monitor.addTrackedComponent("hydrogen", 0.001); // 0.1% threshold
    monitor.addTrackedComponent("nitrogen", 0.50); // 50% threshold (should NOT exceed)

    // N2 alarm at 50% should not be exceeded since bulk is 1.5%
    assertFalse(monitor.isAlarmExceeded("nitrogen"));
  }

  // ===== NIP-3: TransientWellbore =====

  @Test
  public void testTransientWellboreShutdown() {
    SystemInterface fluid = co2Fluid.clone();
    fluid.setTemperature(273.15 + 25.0);
    fluid.setPressure(90.0);

    Stream feed = new Stream("well-feed", fluid);
    feed.setFlowRate(150000.0, "kg/hr");
    feed.run();

    TransientWellbore well = new TransientWellbore("shutdown-well", feed);
    well.setWellDepth(1300.0);
    well.setTubingDiameter(0.1571);
    well.setFormationTemperature(277.15, 316.15); // 4C at top, 43C at bottom
    well.setShutdownCoolingRate(5.0); // 5-hour time constant
    well.setNumberOfSegments(10);

    well.runShutdownSimulation(12.0, 2.0); // 12 hours, 2-hour steps

    // Should have 7 snapshots (t=0, 2, 4, 6, 8, 10, 12)
    List<TransientWellbore.TransientSnapshot> snapshots = well.getSnapshots();
    assertEquals(7, snapshots.size(), "Should have 7 snapshots");

    // Time points should be 0, 2, 4, 6, 8, 10, 12
    double[] timePoints = well.getTimePoints();
    assertEquals(0.0, timePoints[0], 1e-6);
    assertEquals(12.0, timePoints[timePoints.length - 1], 1e-6);

    // Temperature at wellhead should cool toward formation temperature (4C)
    TransientWellbore.TransientSnapshot lastSnap = snapshots.get(snapshots.size() - 1);
    double finalWellheadT = lastSnap.temperatures[0] - 273.15;
    assertTrue(finalWellheadT < 25.0, "Wellhead T should cool from initial 25C: " + finalWellheadT);
    assertTrue(finalWellheadT > 2.0, "Wellhead T shouldn't be below formation: " + finalWellheadT);

    // Temperature profiles should exist
    List<double[]> profiles = well.getTemperatureProfiles();
    assertEquals(7, profiles.size());
  }

  @Test
  public void testTransientWellboreDepressurization() {
    SystemInterface fluid = co2Fluid.clone();
    fluid.setTemperature(273.15 + 25.0);
    fluid.setPressure(90.0);

    Stream feed = new Stream("depress-feed", fluid);
    feed.setFlowRate(100000.0, "kg/hr");
    feed.run();

    TransientWellbore well = new TransientWellbore("depress-well", feed);
    well.setWellDepth(1300.0);
    well.setTubingDiameter(0.1571);
    well.setFormationTemperature(277.15, 316.15);
    well.setShutdownCoolingRate(4.0);
    well.setDepressurizationRate(5.0); // 5 bar/hr
    well.setNumberOfSegments(10);

    well.runShutdownSimulation(10.0, 2.0);

    // At t=10h with 5 bar/hr depress, WHP should drop from 90 to 40 bara
    List<TransientWellbore.TransientSnapshot> snapshots = well.getSnapshots();
    TransientWellbore.TransientSnapshot lastSnap = snapshots.get(snapshots.size() - 1);
    double finalWHP = lastSnap.pressures[0];
    assertEquals(40.0, finalWHP, 5.0, "WHP should be ~40 bara after 10h depressurization");
  }

  @Test
  public void testTransientWellboreRunMethodDefault() {
    SystemInterface fluid = co2Fluid.clone();
    fluid.setTemperature(273.15 + 25.0);
    fluid.setPressure(90.0);

    Stream feed = new Stream("run-feed", fluid);
    feed.setFlowRate(50000.0, "kg/hr");

    TransientWellbore well = new TransientWellbore("run-well", feed);
    well.setWellDepth(1300.0);
    well.setFormationTemperature(277.15, 316.15);
    well.setNumberOfSegments(5);

    ProcessSystem process = new ProcessSystem();
    process.add(feed);
    process.add(well);
    process.run();

    // Default run should create 25 snapshots (0 to 24 hours, 1-hr steps)
    assertEquals(25, well.getSnapshots().size());
  }

  // ===== NIP-4: CO2FlowCorrections =====

  @Test
  public void testCO2DominatedFluidDetection() {
    // CO2-rich fluid (97%)
    SystemInterface co2Rich = co2Fluid.clone();
    assertTrue(CO2FlowCorrections.isCO2DominatedFluid(co2Rich));

    // Methane-dominated fluid
    SystemInterface methane = new SystemSrkEos(273.15 + 25.0, 50.0);
    methane.addComponent("methane", 0.95);
    methane.addComponent("CO2", 0.05);
    methane.setMixingRule(2);
    methane.init(0);
    assertFalse(CO2FlowCorrections.isCO2DominatedFluid(methane));
  }

  @Test
  public void testCO2HoldupCorrectionFactor() {
    // Subcritical CO2 conditions
    SystemInterface fluid = co2Fluid.clone();
    fluid.setTemperature(273.15 + 10.0); // 10C, Tr ~ 0.93
    fluid.setPressure(50.0);
    neqsim.thermodynamicoperations.ThermodynamicOperations ops = new neqsim.thermodynamicoperations.ThermodynamicOperations(
        fluid);
    ops.TPflash();

    double factor = CO2FlowCorrections.getLiquidHoldupCorrectionFactor(fluid);
    assertTrue(factor >= 0.7 && factor <= 1.0, "Holdup correction should be between 0.7 and 1.0: " + factor);
  }

  @Test
  public void testCO2FrictionCorrectionFactor() {
    SystemInterface fluid = co2Fluid.clone();
    fluid.setTemperature(273.15 + 25.0);
    fluid.setPressure(90.0);

    double factor = CO2FlowCorrections.getFrictionCorrectionFactor(fluid);
    assertTrue(factor > 0 && factor <= 1.0, "Friction correction should be between 0 and 1: " + factor);
  }

  @Test
  public void testCO2SurfaceTension() {
    SystemInterface fluid = co2Fluid.clone();
    fluid.setTemperature(273.15 + 10.0); // Subcritical
    fluid.setPressure(50.0);

    double sigma = CO2FlowCorrections.estimateCO2SurfaceTension(fluid);
    assertTrue(sigma > 0, "Surface tension should be positive below Tc: " + sigma);
    assertTrue(sigma < 0.01, "Surface tension should be small for CO2: " + sigma);

    // Above Tc — surface tension should be 0
    fluid.setTemperature(320.0); // Above Tc=304.13
    double sigmaAbove = CO2FlowCorrections.estimateCO2SurfaceTension(fluid);
    assertEquals(0.0, sigmaAbove, 1e-10, "Surface tension should be 0 above Tc");
  }

  @Test
  public void testDensePhaseDetection() {
    // Dense phase (T > Tc, P > Pc)
    SystemInterface fluid = co2Fluid.clone();
    fluid.setTemperature(310.0); // > 304.13 K
    fluid.setPressure(80.0); // > 73.77 bara
    assertTrue(CO2FlowCorrections.isDensePhase(fluid));

    // Gas phase (T > Tc, P < Pc)
    fluid.setPressure(50.0);
    assertFalse(CO2FlowCorrections.isDensePhase(fluid));
  }

  @Test
  public void testReducedProperties() {
    SystemInterface fluid = co2Fluid.clone();
    fluid.setTemperature(304.13); // Exactly Tc
    fluid.setPressure(73.77); // Exactly Pc

    assertEquals(1.0, CO2FlowCorrections.getReducedTemperature(fluid), 0.01);
    assertEquals(1.0, CO2FlowCorrections.getReducedPressure(fluid), 0.01);
  }

  // ===== NIP-5: GERG-2008 vs SRK Pipe Flow Comparison =====

  @Test
  public void testSRKPipeFlowBaseline() {
    // This tests that SRK-based pipe flow works correctly for CO2 injection
    // as a baseline for future GERG-2008 comparison
    SystemInterface fluid = new SystemSrkEos(273.15 + 25.0, 90.0);
    fluid.addComponent("CO2", 0.97);
    fluid.addComponent("hydrogen", 0.01);
    fluid.addComponent("nitrogen", 0.015);
    fluid.addComponent("methane", 0.005);
    fluid.setMixingRule(2);

    Stream feed = new Stream("srk-feed", fluid);
    feed.setFlowRate(150000.0, "kg/hr");

    PipeBeggsAndBrills pipe = new PipeBeggsAndBrills("srk-well", feed);
    pipe.setPipeWallRoughness(4.5e-5);
    pipe.setLength(1300.0);
    pipe.setElevation(-1300.0);
    pipe.setDiameter(0.1571);
    pipe.setNumberOfIncrements(10);

    ProcessSystem process = new ProcessSystem();
    process.add(feed);
    process.add(pipe);
    process.run();

    double outletP = pipe.getOutletStream().getPressure();
    double outletT = pipe.getOutletStream().getTemperature() - 273.15;

    // BHP should be higher than WHP due to hydrostatic head
    assertTrue(outletP > 90.0, "BHP should exceed WHP: " + outletP);
    assertTrue(outletP < 200.0, "BHP shouldn't be unreasonably high: " + outletP);

    // Temperature should be reasonable
    assertTrue(outletT > 10.0 && outletT < 60.0, "BHT should be reasonable: " + outletT);
  }

  // ===== NIP-6: CO2InjectionWellAnalyzer =====

  @Test
  public void testAnalyzerFullRun() {
    CO2InjectionWellAnalyzer analyzer = new CO2InjectionWellAnalyzer("Smeaheia");
    analyzer.setFluid(co2Fluid.clone());
    analyzer.setWellGeometry(1300.0, 0.1571, 4.5e-5);
    analyzer.setOperatingConditions(90.0, 25.0, 150000.0);
    analyzer.setFormationTemperature(4.0, 43.0);
    analyzer.addTrackedComponent("hydrogen", 0.04);
    analyzer.addTrackedComponent("nitrogen", 0.10);

    assertFalse(analyzer.isAnalysisComplete());

    analyzer.runFullAnalysis();

    assertTrue(analyzer.isAnalysisComplete());
    assertEquals("Smeaheia", analyzer.getName());

    Map<String, Object> results = analyzer.getResults();
    assertNotNull(results.get("design_case"));
    assertNotNull(results.get("phase_boundary_scan"));
    assertNotNull(results.get("enrichment_map"));
    assertNotNull(results.get("shutdown_assessment"));
    assertNotNull(results.get("safe_operating_envelope"));
  }

  @Test
  @SuppressWarnings("unchecked")
  public void testAnalyzerDesignCase() {
    CO2InjectionWellAnalyzer analyzer = new CO2InjectionWellAnalyzer("DesignTest");
    analyzer.setFluid(co2Fluid.clone());
    analyzer.setWellGeometry(1300.0, 0.1571, 4.5e-5);
    analyzer.setOperatingConditions(90.0, 25.0, 150000.0);
    analyzer.setFormationTemperature(4.0, 43.0);

    analyzer.runFullAnalysis();

    Map<String, Object> designCase = (Map<String, Object>) analyzer.getResults().get("design_case");

    double bhp = (double) designCase.get("BHP_bara");
    double bht = (double) designCase.get("BHT_C");

    assertTrue(bhp > 90, "BHP should exceed WHP: " + bhp);
    assertTrue(bht > 20 && bht < 60, "BHT should be reasonable: " + bht);
  }

  @Test
  public void testAnalyzerSafeOperation() {
    CO2InjectionWellAnalyzer analyzer = new CO2InjectionWellAnalyzer("SafetyTest");
    analyzer.setFluid(co2Fluid.clone());
    analyzer.setWellGeometry(1300.0, 0.1571, 4.5e-5);
    // High pressure, warm temperature — should be safe (single-phase)
    analyzer.setOperatingConditions(90.0, 25.0, 150000.0);
    analyzer.setFormationTemperature(4.0, 43.0);

    analyzer.runFullAnalysis();

    // At 90 bar, 25C, 97% CO2 should be single-phase
    boolean safe = analyzer.isSafeToOperate();
    assertTrue(safe, "High-pressure injection should be safe");
  }

  private CO2InjectionWellAnalyzer designAlarmAnalyzer() {
    SystemInterface fluid = new SystemPrEos(298.15, 40.0);
    fluid.addComponent("CO2", 0.99);
    fluid.addComponent("nitrogen", 0.01);
    fluid.setMixingRule("classic");
    CO2InjectionWellAnalyzer analyzer = new CO2InjectionWellAnalyzer("design-alarm");
    analyzer.setFluid(fluid);
    analyzer.setWellGeometry(1.0, 0.1571, 4.5e-5);
    analyzer.setOperatingConditions(40.0, 25.0, 1000.0);
    analyzer.setFormationTemperature(25.0, 25.0);
    return analyzer;
  }

  @Test
  @SuppressWarnings("unchecked")
  public void testAnalyzerDesignGasAlarmExceedsThreshold() {
    CO2InjectionWellAnalyzer analyzer = designAlarmAnalyzer();
    analyzer.addTrackedComponent("nitrogen", 0.005);
    analyzer.runFullAnalysis();

    Map<String, Object> designCase = (Map<String, Object>) analyzer.getResults().get("design_case");
    Map<String, Object> alarms = (Map<String, Object>) designCase.get("alarm_results");
    Map<String, Object> nitrogen = (Map<String, Object>) alarms.get("nitrogen");
    assertEquals(1, designCase.get("n_phases"));
    assertTrue((double) nitrogen.get("gas_mol_frac") > 0.005);
    assertEquals("exceeded", nitrogen.get("status"));
    assertEquals(true, designCase.get("any_alarm_exceeded"));
    assertFalse(analyzer.isSafeToOperate());
  }

  @Test
  @SuppressWarnings("unchecked")
  public void testAnalyzerDesignGasAlarmCompliantAndConfigurationInvalidation() {
    CO2InjectionWellAnalyzer analyzer = designAlarmAnalyzer();
    analyzer.addTrackedComponent("nitrogen", 0.02);
    analyzer.runFullAnalysis();

    Map<String, Object> designCase = (Map<String, Object>) analyzer.getResults().get("design_case");
    Map<String, Object> alarms = (Map<String, Object>) designCase.get("alarm_results");
    Map<String, Object> nitrogen = (Map<String, Object>) alarms.get("nitrogen");
    assertEquals(1, designCase.get("n_phases"));
    assertEquals("within_limit", nitrogen.get("status"));
    assertTrue(analyzer.isSafeToOperate());
    analyzer.addTrackedComponent("nitrogen", 0.005);
    assertFalse(analyzer.isSafeToOperate(), "A new threshold needs a new analysis");
    analyzer.runFullAnalysis();
    assertFalse(analyzer.isSafeToOperate());
  }

  @Test
  @SuppressWarnings("unchecked")
  public void testAnalyzerMissingRegisteredComponentFailsClosed() {
    CO2InjectionWellAnalyzer analyzer = designAlarmAnalyzer();
    analyzer.addTrackedComponent("hydrogen", 0.01);
    analyzer.runFullAnalysis();

    Map<String, Object> designCase = (Map<String, Object>) analyzer.getResults().get("design_case");
    Map<String, Object> alarms = (Map<String, Object>) designCase.get("alarm_results");
    Map<String, Object> hydrogen = (Map<String, Object>) alarms.get("hydrogen");
    assertEquals("component_missing", hydrogen.get("status"));
    assertEquals(false, designCase.get("alarms_evaluable"));
    assertFalse(analyzer.isSafeToOperate());
  }

  @Test
  @SuppressWarnings("unchecked")
  public void testAnalyzerTwoPhaseDesignIsUnsafeEvenWithCompliantAlarm() {
    CO2InjectionWellAnalyzer analyzer = new CO2InjectionWellAnalyzer("two-phase-design");
    SystemInterface fluid = co2Fluid.clone();
    analyzer.setFluid(fluid);
    analyzer.setWellGeometry(1.0, 0.1571, 4.5e-5);
    analyzer.setOperatingConditions(50.0, 4.0, 1000.0);
    analyzer.setFormationTemperature(4.0, 4.0);
    analyzer.addTrackedComponent("nitrogen", 1.0);
    analyzer.runFullAnalysis();

    Map<String, Object> designCase = (Map<String, Object>) analyzer.getResults().get("design_case");
    assertTrue((int) designCase.get("n_phases") > 1, "The regression fluid must have two phases at the design outlet");
    assertFalse(analyzer.isSafeToOperate());
  }

  @Test
  @SuppressWarnings("unchecked")
  public void testAnalyzerPhaseBoundaryScan() {
    CO2InjectionWellAnalyzer analyzer = new CO2InjectionWellAnalyzer("PhaseScan");
    analyzer.setFluid(co2Fluid.clone());
    analyzer.setWellGeometry(1300.0, 0.1571, 4.5e-5);
    analyzer.setOperatingConditions(90.0, 25.0, 150000.0);
    analyzer.setFormationTemperature(4.0, 43.0);

    analyzer.runFullAnalysis();

    Map<String, Object> phaseScan = (Map<String, Object>) analyzer.getResults().get("phase_boundary_scan");

    int twoPhasePoints = (int) phaseScan.get("two_phase_points_found");
    // CO2 with impurities should have a two-phase region
    assertTrue(twoPhasePoints > 0, "Should find two-phase region for impure CO2");
  }

  /**
   * Creates an analyzer for a 1300 m well with 150 t/h.
   *
   * @param whp wellhead pressure in bara
   * @param whtC wellhead temperature in Celsius
   * @param topC formation temperature at the wellhead in Celsius
   * @param composition pairs of component name and mole fraction
   * @return the analyzer, not yet run
   */
  private static CO2InjectionWellAnalyzer wellAnalyzer(double whp, double whtC, double topC, Object... composition) {
    SystemInterface fluid = new SystemSrkEos(298.15, 90.0);
    for (int i = 0; i < composition.length; i += 2) {
      fluid.addComponent((String) composition[i], (double) composition[i + 1]);
    }
    fluid.setMixingRule("classic");
    CO2InjectionWellAnalyzer analyzer = new CO2InjectionWellAnalyzer("well");
    analyzer.setFluid(fluid);
    analyzer.setWellGeometry(1300.0, 0.1571, 4.5e-5);
    analyzer.setOperatingConditions(whp, whtC, 150000.0);
    analyzer.setFormationTemperature(topC, 43.0);
    return analyzer;
  }

  /**
   * Creates an analyzer for CO2 with 2 % hydrogen and 1 % nitrogen and 4 Celsius at the wellhead.
   *
   * @param whp wellhead pressure in bara
   * @param whtC wellhead temperature in Celsius
   * @return the analyzer, not yet run
   */
  private static CO2InjectionWellAnalyzer hydrogenWell(double whp, double whtC) {
    return wellAnalyzer(whp, whtC, 4.0, "CO2", 0.97, "hydrogen", 0.02, "nitrogen", 0.01);
  }

  @SuppressWarnings("unchecked")
  private static Map<String, Object> section(CO2InjectionWellAnalyzer analyzer, String key) {
    return (Map<String, Object>) analyzer.getResults().get(key);
  }

  @SuppressWarnings("unchecked")
  private static Map<String, Object> shutIn(CO2InjectionWellAnalyzer analyzer, int whp) {
    return (Map<String, Object>) section(analyzer, "shutdown_assessment").get("WHP_" + whp + "_bara");
  }

  @Test
  public void testPureCO2MinimumPressureIsTheVapourPressure() {
    // Vapour pressures of CO2 from the Span-Wagner reference equation (CoolProp).
    double[][] vapourPressures = {{4.0, 38.7}, {12.0, 47.3}, {20.0, 57.3}};
    for (double[] point : vapourPressures) {
      CO2InjectionWellAnalyzer analyzer = wellAnalyzer(90.0, 25.0, point[0], "CO2", 1.0);
      analyzer.runFullAnalysis();

      Map<String, Object> envelope = section(analyzer, "safe_operating_envelope");
      double minimum = (double) envelope.get("min_safe_WHP_cold_bara");
      assertEquals(point[1], minimum, 1.0, "at " + point[0] + " C");
      assertEquals(point[1], (double) envelope.get("phase_change_pressure_cold_bara"), 0.5);
      assertEquals("found", envelope.get("min_safe_WHP_status"));
      for (int whp : new int[] {90, 80, 70, 60, 55, 50, 45}) {
        assertEquals(whp >= minimum, shutIn(analyzer, whp).get("safe"), whp + " bara at " + point[0] + " C");
      }
    }
  }

  @Test
  public void testAlmostPureCO2HasMinimumPressureAndEvaluatedAlarm() {
    CO2InjectionWellAnalyzer analyzer = wellAnalyzer(90.0, 25.0, 20.0, "CO2", 0.999, "hydrogen", 0.0005, "nitrogen",
        0.0005);
    analyzer.addTrackedComponent("hydrogen", 0.04);
    analyzer.runFullAnalysis();

    Map<String, Object> envelope = section(analyzer, "safe_operating_envelope");
    assertEquals(58.2, (double) envelope.get("phase_change_pressure_cold_bara"), 0.5);
    @SuppressWarnings("unchecked")
    Map<String, Object> alarms = (Map<String, Object>) envelope.get("alarm_results");
    double firstGasHydrogen = (double) alarms.get("hydrogen_max_gas_frac");
    assertTrue(firstGasHydrogen > 0.0005 && firstGasHydrogen < 0.04, "hydrogen in the first gas: " + firstGasHydrogen);
  }

  @Test
  public void testMinimumPressureIsNullWithReasonWhenNoneExists() {
    CO2InjectionWellAnalyzer supercritical = wellAnalyzer(90.0, 40.0, 35.0, "CO2", 1.0);
    supercritical.runFullAnalysis();
    Map<String, Object> envelope = section(supercritical, "safe_operating_envelope");
    assertTrue(envelope.containsKey("min_safe_WHP_cold_bara"));
    assertNull(envelope.get("min_safe_WHP_cold_bara"));
    assertEquals("no_phase_change_between_5_and_300_bara", envelope.get("min_safe_WHP_status"));
    assertEquals("single_phase", shutIn(supercritical, 60).get("status"));

    CO2InjectionWellAnalyzer wet = wellAnalyzer(90.0, 25.0, 4.0, "CO2", 0.98, "water", 0.02);
    wet.runFullAnalysis();
    assertNull(section(wet, "safe_operating_envelope").get("min_safe_WHP_cold_bara"));
    assertEquals("two_phase_at_300_bara", section(wet, "safe_operating_envelope").get("min_safe_WHP_status"));
    assertEquals("not_evaluated", shutIn(wet, 90).get("status"));
    assertEquals(false, shutIn(wet, 90).get("safe"));
  }

  @Test
  public void testFailedFlashIsNotReportedAsSafe() {
    CO2InjectionWellAnalyzer analyzer = wellAnalyzer(90.0, 25.0, Double.NaN, "CO2", 1.0);
    analyzer.runFullAnalysis();
    assertNull(section(analyzer, "safe_operating_envelope").get("min_safe_WHP_cold_bara"));
    assertEquals("flash_failed", section(analyzer, "safe_operating_envelope").get("min_safe_WHP_status"));
    assertEquals("not_evaluated", shutIn(analyzer, 90).get("status"));
    assertEquals(false, shutIn(analyzer, 90).get("safe"));
  }

  @Test
  public void testBubblePointAboveOneHundredBaraIsFound() {
    CO2InjectionWellAnalyzer analyzer = wellAnalyzer(90.0, 25.0, 4.0, "CO2", 0.8, "hydrogen", 0.2);
    analyzer.addTrackedComponent("hydrogen", 0.04);
    analyzer.runFullAnalysis();

    assertTrue((double) section(analyzer, "safe_operating_envelope").get("min_safe_WHP_cold_bara") > 200.0);
    // At 45 bara the whole well is gas with the feed composition, 20 % hydrogen.
    assertEquals(false, shutIn(analyzer, 45).get("has_two_phase"));
    assertEquals(0.2, (double) shutIn(analyzer, 45).get("max_impurity_mol_frac"), 1.0e-6);
    assertEquals("impurity_limit_exceeded", shutIn(analyzer, 45).get("status"));
  }

  @Test
  public void testShutInVerdictUsesRegisteredLimits() {
    CO2InjectionWellAnalyzer noLimit = hydrogenWell(90.0, 25.0);
    CO2InjectionWellAnalyzer lowLimit = hydrogenWell(90.0, 25.0);
    lowLimit.addTrackedComponent("hydrogen", 0.04);
    CO2InjectionWellAnalyzer highLimit = hydrogenWell(90.0, 25.0);
    highLimit.addTrackedComponent("hydrogen", 0.30);
    CO2InjectionWellAnalyzer disabledLimit = hydrogenWell(90.0, 25.0);
    disabledLimit.addTrackedComponent("hydrogen", 0.0);
    CO2InjectionWellAnalyzer missingComponent = hydrogenWell(90.0, 25.0);
    missingComponent.addTrackedComponent("hydrogen", 0.30);
    missingComponent.addTrackedComponent("argon", 0.30);
    noLimit.runFullAnalysis();
    lowLimit.runFullAnalysis();
    highLimit.runFullAnalysis();
    disabledLimit.runFullAnalysis();
    missingComponent.runFullAnalysis();

    for (int whp : new int[] {60, 55, 50, 45}) {
      assertEquals(true, shutIn(noLimit, whp).get("has_two_phase"));
      assertEquals("gas_without_registered_limit", shutIn(noLimit, whp).get("status"));
      assertEquals(false, shutIn(noLimit, whp).get("safe"));
      assertEquals("impurity_limit_exceeded", shutIn(lowLimit, whp).get("status"));
      assertEquals(false, shutIn(lowLimit, whp).get("safe"));
      assertEquals("gas_within_impurity_limits", shutIn(highLimit, whp).get("status"));
      assertEquals(true, shutIn(highLimit, whp).get("safe"));
      assertEquals(false, shutIn(disabledLimit, whp).get("safe"));
      assertEquals("not_evaluated", shutIn(missingComponent, whp).get("status"));
      assertEquals(false, shutIn(missingComponent, whp).get("safe"));
    }
    assertEquals(true, shutIn(noLimit, 70).get("safe"));
    assertEquals(64.0, (double) section(noLimit, "safe_operating_envelope").get("min_safe_WHP_cold_bara"), 1.0e-9);
  }

  @Test
  public void testShutInPressureComesFromFluidDensity() {
    CO2InjectionWellAnalyzer analyzer = wellAnalyzer(90.0, 25.0, 20.0, "CO2", 1.0);
    analyzer.runFullAnalysis();
    // Liquid CO2 at 700 to 900 kg/m3 gives 89 to 115 bar over 1300 m; CO2 gas gives far less.
    double liquidColumn = (double) shutIn(analyzer, 90).get("BHP_bara") - 90.0;
    double gasColumn = (double) shutIn(analyzer, 45).get("BHP_bara") - 45.0;
    assertTrue(liquidColumn > 89.0 && liquidColumn < 115.0, "liquid column: " + liquidColumn);
    assertTrue(gasColumn > 10.0 && gasColumn < 30.0, "gas column: " + gasColumn);
  }

  @Test
  @SuppressWarnings("unchecked")
  public void testTwoPhasesAtTheWellheadAreNotSafe() {
    CO2InjectionWellAnalyzer analyzer = hydrogenWell(62.0, 5.0);
    analyzer.addTrackedComponent("hydrogen", 0.04);
    analyzer.runFullAnalysis();

    Map<String, Object> designCase = section(analyzer, "design_case");
    assertEquals(1, designCase.get("n_phases"), "one phase at the bottom");
    assertEquals(2, designCase.get("wellhead_n_phases"));
    assertEquals(0.0, (double) designCase.get("two_phase_min_depth_m"), 1.0e-9);
    assertTrue((double) designCase.get("max_two_phase_gas_mol_frac") > 0.0);
    Map<String, Object> hydrogen = (Map<String, Object>) ((Map<String, Object>) designCase.get("alarm_results"))
        .get("hydrogen");
    assertEquals(0.18, (double) hydrogen.get("gas_mol_frac"), 0.01);
    assertEquals(0.0, (double) hydrogen.get("depth_m"), 1.0e-9);
    assertFalse(analyzer.isSafeToOperate());

    CO2InjectionWellAnalyzer withoutLimit = hydrogenWell(62.0, 5.0);
    withoutLimit.runFullAnalysis();
    assertFalse(withoutLimit.isSafeToOperate(), "two phases are not safe without a registered limit either");
  }

  @Test
  public void testPureCO2ThatCondensesInTheFlowingWellIsNotSafe() {
    // Gas at 60 bara and 25 C, dense phase further down. No point has two phases in a TP flash.
    CO2InjectionWellAnalyzer analyzer = wellAnalyzer(60.0, 25.0, 4.0, "CO2", 1.0);
    analyzer.runFullAnalysis();
    assertEquals(true, section(analyzer, "design_case").get("phase_change_in_well"));
    assertFalse(analyzer.isSafeToOperate());
  }

  @Test
  public void testCO2FractionIsKnownBeforeTheFirstFlash() {
    SystemInterface fluid = new SystemSrkEos(298.15, 90.0);
    fluid.addComponent("CO2", 3.0);
    fluid.addComponent("nitrogen", 1.0);
    assertEquals(0.75, CO2FlowCorrections.getCO2MoleFraction(fluid), 1.0e-12);
    assertTrue(CO2FlowCorrections.isCO2DominatedFluid(fluid));

    SystemInterface gas = new SystemSrkEos(298.15, 90.0);
    gas.addComponent("methane", 1.0);
    assertEquals(0.0, CO2FlowCorrections.getCO2MoleFraction(gas), 0.0);
  }

  /** Runs the documented Python example with the same calls and reads the documented keys. */
  @Test
  public void testDocumentedExampleGivesMinimumPressure() {
    CO2InjectionWellAnalyzer analyzer = wellAnalyzer(90.0, 25.0, 4.0, "CO2", 0.96225, "nitrogen", 0.01975, "methane",
        0.008, "hydrogen", 0.0075, "argon", 0.00175, "CO", 0.00075);
    analyzer.addTrackedComponent("hydrogen", 0.04);
    analyzer.runFullAnalysis();
    assertTrue(analyzer.isSafeToOperate());
    Map<String, Object> envelope = section(analyzer, "safe_operating_envelope");
    assertEquals(59.0, (double) envelope.get("min_safe_WHP_cold_bara"), 1.0e-9);
    assertEquals("found", envelope.get("min_safe_WHP_status"));
  }
}
