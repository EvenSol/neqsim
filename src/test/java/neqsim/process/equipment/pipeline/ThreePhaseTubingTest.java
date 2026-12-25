package neqsim.process.equipment.pipeline;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertTrue;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.junit.jupiter.params.provider.EnumSource;
import org.junit.jupiter.params.provider.ValueSource;
import neqsim.process.equipment.network.LoopedPipeNetwork;
import neqsim.process.equipment.network.LoopedPipeNetwork.TubingModel;
import neqsim.process.equipment.pipeline.TubingPerformance.CorrelationType;
import neqsim.process.equipment.pipeline.TubingPerformance.TemperatureModel;
import neqsim.process.equipment.stream.Stream;
import neqsim.thermo.system.SystemInterface;
import neqsim.thermo.system.SystemSrkEos;
import neqsim.thermodynamicoperations.ThermodynamicOperations;

/**
 * Checks that the vertical flow correlations count all phases once: no phase is left out when gas, oil and water flow
 * together, and a single phase is not counted twice.
 *
 * <p>
 * The reference is a column where all phases move at the same velocity, integrated here independently of the pipe
 * classes. It is exact for one phase and the lowest possible pressure drop for upward flow of several phases.
 * </p>
 *
 * @author NeqSim development team
 * @version 1.0
 */
class ThreePhaseTubingTest {
  /** Fluid temperature in K. */
  private static final double TEMPERATURE = 343.15;
  /** Tubing inner diameter in m. */
  private static final double DIAMETER = 0.1;
  /** Wall roughness in m. */
  private static final double ROUGHNESS = 5.0e-5;
  /** Oil well mass flow in kg/hr. */
  private static final double OIL_WELL_FLOW = 40000.0;
  /** Water amounts in mol per mol of oil and gas; they give 0, 19, 41, 58 and 82 percent water by mass. */
  private static final double[] WATER_AMOUNTS = {0.0, 1.0, 3.0, 6.0, 20.0};

  /**
   * Creates a fluid.
   *
   * @param temperature temperature in K
   * @param pressure pressure in bara
   * @param names component names
   * @param moles component amounts; components with zero amount are left out
   * @return fluid with multiphase check
   */
  private static SystemInterface fluid(double temperature, double pressure, String[] names, double... moles) {
    SystemInterface fluid = new SystemSrkEos(temperature, pressure);
    for (int i = 0; i < names.length; i++) {
      if (moles[i] > 0.0) {
        fluid.addComponent(names[i], moles[i]);
      }
    }
    fluid.setMixingRule("classic");
    fluid.setMultiPhaseCheck(true);
    return fluid;
  }

  /**
   * Creates an oil with gas and water.
   *
   * @param pressure pressure in bara
   * @param water water amount in mol per mol of oil and gas
   * @return fluid
   */
  private static SystemInterface oilWellFluid(double pressure, double water) {
    return fluid(TEMPERATURE, pressure, new String[] {"methane", "ethane", "propane", "n-heptane", "nC10", "water"},
        0.35, 0.05, 0.05, 0.20, 0.35, water);
  }

  /**
   * Creates a stream and runs it.
   *
   * @param fluid stream fluid
   * @param massFlow mass flow in kg/hr
   * @return stream
   */
  private static Stream stream(SystemInterface fluid, double massFlow) {
    Stream stream = new Stream("feed", fluid);
    stream.setFlowRate(massFlow, "kg/hr");
    stream.run();
    return stream;
  }

  /**
   * Integrates a vertical column without slip from the bottom to the top.
   *
   * @param feed stream at bottom conditions
   * @param length column height in m
   * @param segments number of steps
   * @param topTemperature temperature at the top in K; the bottom temperature is that of the stream
   * @param withFriction true to add Darcy friction with the Haaland friction factor
   * @return pressure drop in bar
   */
  private static double noSlipPressureDrop(Stream feed, double length, int segments, double topTemperature,
      boolean withFriction) {
    SystemInterface column = feed.getThermoSystem().clone();
    double inletPressure = column.getPressure("bara");
    double bottomTemperature = column.getTemperature();
    double area = Math.PI * DIAMETER * DIAMETER / 4.0;
    double pressure = inletPressure;
    for (int step = 0; step < segments; step++) {
      column.setPressure(pressure);
      column.setTemperature(bottomTemperature + (topTemperature - bottomTemperature) * step / segments);
      new ThermodynamicOperations(column).TPflash();
      column.initProperties();
      double volumeFlow = 0.0;
      double viscosityFlow = 0.0;
      for (int i = 0; i < column.getNumberOfPhases(); i++) {
        double phaseFlow = column.getPhase(i).getFlowRate("m3/sec");
        volumeFlow += phaseFlow;
        viscosityFlow += phaseFlow * column.getPhase(i).getViscosity("kg/msec");
      }
      double density = column.getFlowRate("kg/sec") / volumeFlow;
      double gradient = density * 9.80665;
      if (withFriction) {
        double velocity = volumeFlow / area;
        double reynolds = density * velocity * DIAMETER * volumeFlow / viscosityFlow;
        double root = -1.8 * Math.log10(Math.pow(ROUGHNESS / DIAMETER / 3.7, 1.11) + 6.9 / reynolds);
        gradient += density * velocity * velocity / (2.0 * DIAMETER * root * root);
      }
      pressure -= gradient * length / segments / 1.0e5;
    }
    return inletPressure - pressure;
  }

  /**
   * Creates one of the pipe classes that share the two-phase phase reading.
   *
   * @param type simple class name
   * @param feed inlet stream
   * @return pipe without geometry
   */
  private static Pipeline createPipe(String type, Stream feed) {
    switch (type) {
    case "PipeHagedornBrown":
      return new PipeHagedornBrown("tubing", feed);
    case "PipeGray":
      return new PipeGray("tubing", feed);
    default:
      return new PipeMukherjeeAndBrill("tubing", feed);
    }
  }

  /**
   * Runs a vertical pipe with upward flow.
   *
   * @param type simple class name
   * @param feed inlet stream
   * @param length pipe length in m
   * @param segments number of segments
   * @return pressure drop in bar
   */
  private static double pipePressureDrop(String type, Stream feed, double length, int segments) {
    Pipeline pipe = createPipe(type, feed);
    pipe.setLength(length);
    pipe.setElevation(length);
    pipe.setDiameter(DIAMETER);
    pipe.setPipeWallRoughness(ROUGHNESS);
    pipe.setNumberOfIncrements(segments);
    pipe.run();
    return feed.getPressure("bara") - pipe.getOutletStream().getPressure("bara");
  }

  /**
   * Creates a vertical tubing.
   *
   * @param feed inlet stream
   * @param length tubing length in m
   * @param correlation pressure drop correlation
   * @return tubing with 40 segments
   */
  private static TubingPerformance tubing(Stream feed, double length, CorrelationType correlation) {
    TubingPerformance tubing = new TubingPerformance("tubing", feed);
    tubing.setLength(length);
    tubing.setDiameter(DIAMETER);
    tubing.setRoughness(ROUGHNESS);
    tubing.setInclination(90.0);
    tubing.setNumberOfSegments(40);
    tubing.setCorrelationType(correlation);
    return tubing;
  }

  /**
   * More water at the same mass flow makes the column heavier, and it is never lighter than without slip.
   *
   * @param type pipe class
   */
  @ParameterizedTest
  @ValueSource(strings = {"PipeHagedornBrown", "PipeGray", "PipeMukherjeeAndBrill"})
  void pipePressureDropRisesWithWater(String type) {
    double previous = 0.0;
    for (double water : WATER_AMOUNTS) {
      Stream feed = stream(oilWellFluid(60.0, water), OIL_WELL_FLOW);
      assertEquals(water > 0.0 ? 3 : 2, feed.getThermoSystem().getNumberOfPhases());
      double pressureDrop = pipePressureDrop(type, feed, 50.0, 5);
      double lowestPossible = noSlipPressureDrop(feed, 50.0, 5, TEMPERATURE, false);
      assertTrue(pressureDrop > previous, water + " water: " + pressureDrop + " after " + previous);
      assertTrue(pressureDrop > lowestPossible, water + " water: " + pressureDrop + " below " + lowestPossible);
      previous = pressureDrop;
    }
  }

  /**
   * Fluids without water keep the pressure drop they had before oil and water were combined.
   *
   * @param type pipe class
   * @param expected pressure drop in bar, calculated with the earlier code
   */
  @ParameterizedTest
  @CsvSource({"PipeHagedornBrown, 2.04993", "PipeGray, 2.06861", "PipeMukherjeeAndBrill, 2.12260"})
  void pipeResultWithoutWaterIsUnchanged(String type, double expected) {
    Stream feed = stream(oilWellFluid(60.0, 0.0), OIL_WELL_FLOW);
    assertEquals(expected, pipePressureDrop(type, feed, 50.0, 5), 1.0e-3);
  }

  /** The Hagedorn-Brown and Beggs-Brill tubing models of a network agree for a well with half of the mass as water. */
  @Test
  void networkWellWithWaterAgreesWithBeggsBrill() {
    double hagedornBrown = networkBottomHolePressure(TubingModel.HAGEDORN_BROWN);
    double beggsBrill = networkBottomHolePressure(TubingModel.BEGGS_BRILL);
    assertEquals(beggsBrill, hagedornBrown, 0.05 * beggsBrill);
  }

  /**
   * Solves a reservoir, inflow and tubing network.
   *
   * @param model tubing model
   * @return bottom-hole pressure in bara
   */
  private static double networkBottomHolePressure(TubingModel model) {
    LoopedPipeNetwork network = new LoopedPipeNetwork("wet oil well");
    network.setFluidTemplate(oilWellFluid(150.0, 4.35));
    network.setSolverType(LoopedPipeNetwork.SolverType.NEWTON_RAPHSON);
    network.setMaxIterations(200);
    network.setTolerance(100.0);
    network.addSourceNode("reservoir", 260.0, 0.0);
    network.addJunctionNode("BH");
    network.addFixedPressureSinkNode("WH", 20.0);
    network.addWellIPR("reservoir", "BH", "ipr", 2.0e-6, false);
    network.addTubing("BH", "WH", "tubing", 2500.0, DIAMETER, 90.0, model);
    network.run();
    assertTrue(network.isConverged());
    assertEquals("TUBING_" + model.name(), network.getPipe("tubing").getTubingModelStatus());
    return network.getNodePressure("BH");
  }

  /**
   * One phase has no slip, so every correlation must give the weight and friction of that phase.
   *
   * @param correlation tubing correlation
   */
  @ParameterizedTest
  @EnumSource(CorrelationType.class)
  void tubingWithoutSlipMatchesHandCalculation(CorrelationType correlation) {
    Stream[] feeds = {stream(fluid(TEMPERATURE, 200.0, new String[] {"methane"}, 1.0), 50000.0),
        stream(fluid(TEMPERATURE, 300.0, new String[] {"n-heptane", "nC10"}, 0.4, 0.6), 60000.0),
        stream(fluid(TEMPERATURE, 300.0, new String[] {"water"}, 1.0), 60000.0),
        stream(fluid(TEMPERATURE, 300.0, new String[] {"n-heptane", "nC10", "water"}, 0.4, 0.6, 4.0), 60000.0)};
    int[] phases = {1, 1, 1, 2};
    for (int i = 0; i < feeds.length; i++) {
      assertEquals(phases[i], feeds[i].getThermoSystem().getNumberOfPhases());
      TubingPerformance tubing = tubing(feeds[i], 2000.0, correlation);
      tubing.run();
      double expected = noSlipPressureDrop(feeds[i], 2000.0, 40, TEMPERATURE, true);
      assertEquals(expected, tubing.getPressureDrop(), 0.002 * expected, "fluid " + i);
    }
  }

  /**
   * The bottom-hole pressure of an oil well rises with the water content and stays above the column without slip.
   *
   * @param correlation tubing correlation
   */
  @ParameterizedTest
  @EnumSource(CorrelationType.class)
  void tubingBottomHolePressureRisesWithWater(CorrelationType correlation) {
    double wellheadPressure = 20.0;
    double previous = 0.0;
    for (double water : new double[] {0.0, 3.0, 6.0}) {
      Stream feed = stream(oilWellFluid(150.0, water), OIL_WELL_FLOW);
      double bottomHole = tubing(feed, 2500.0, correlation).calculateInletPressureForOutlet(feed.getThermoSystem(),
          wellheadPressure, 0.01);
      Stream atBottomHole = stream(oilWellFluid(bottomHole, water), OIL_WELL_FLOW);
      double lowestPossible = noSlipPressureDrop(atBottomHole, 2500.0, 40, TEMPERATURE, true);
      assertTrue(bottomHole > previous, water + " water: " + bottomHole + " after " + previous);
      assertTrue(bottomHole - wellheadPressure > lowestPossible, water + " water: " + bottomHole);
      previous = bottomHole;
    }
  }

  /**
   * A straight well follows the temperature profile, and gives the same pressure with one section as with 20.
   *
   * @param correlation tubing correlation
   */
  @ParameterizedTest
  @EnumSource(CorrelationType.class)
  void temperatureProfileDoesNotDependOnSurveyPoints(CorrelationType correlation) {
    Stream feed = stream(fluid(368.15, 142.0, new String[] {"methane"}, 1.0), 700.0);
    TubingPerformance well = tubing(feed, 2800.0, correlation);
    well.setTemperatureModel(TemperatureModel.LINEAR_GRADIENT);
    well.setBottomholeTemperature(95.0);
    well.setSurfaceTemperature(45.0);
    well.run();
    double oneSection = well.getPressureDrop();
    double expected = noSlipPressureDrop(feed, 2800.0, 40, 318.15, true);
    assertEquals(expected, oneSection, 0.002 * expected);

    double[] depth = new double[21];
    for (int i = 0; i < depth.length; i++) {
      depth[i] = 140.0 * i;
    }
    well.setSurvey(depth, depth.clone(), DIAMETER);
    well.run();
    assertEquals(oneSection, well.getPressureDrop(), 0.01);
  }

  /** The energy balance model has no temperature per depth, so the integration keeps the inlet temperature. */
  @Test
  void energyBalanceModelKeepsInletTemperatureInTheIntegration() {
    Stream feed = stream(fluid(400.0, 200.0, new String[] {"methane"}, 1.0), 50000.0);
    TubingPerformance well = tubing(feed, 2000.0, CorrelationType.GRAY);
    well.run();
    double isothermal = well.getPressureDrop();
    well.setTemperatureModel(TemperatureModel.HASAN_KABIR);
    well.run();
    assertEquals(isothermal, well.getPressureDrop(), 1.0e-9);
  }

  /** The combined state keeps mass and volume of all phases, also when the gas is missing. */
  @Test
  void combinedStateKeepsMassAndVolume() {
    SystemInterface threePhase = stream(oilWellFluid(60.0, 3.0), OIL_WELL_FLOW).getThermoSystem().clone();
    threePhase.initProperties();
    GasLiquidState state = GasLiquidState.read(threePhase);
    assertTrue(state.hasGasAndLiquid());
    double oil = threePhase.getPhase("oil").getFlowRate("m3/sec");
    double water = threePhase.getPhase("aqueous").getFlowRate("m3/sec");
    assertEquals(oil + water, state.getLiquidVolumeFlow(), 1.0e-12);
    double massFlow = state.getLiquidVolumeFlow() * state.getLiquidDensity()
        + state.getGasVolumeFlow() * state.getGasDensity();
    assertEquals(OIL_WELL_FLOW / 3600.0, massFlow, 1.0e-3);
    double tension = GasLiquidState.gasLiquidSurfaceTension(threePhase);
    assertTrue(tension > 0.0 && tension < 0.072, "surface tension " + tension);

    SystemInterface noGas = stream(fluid(TEMPERATURE, 300.0, new String[] {"nC10", "water"}, 1.0, 4.0), OIL_WELL_FLOW)
        .getThermoSystem().clone();
    noGas.initProperties();
    GasLiquidState liquids = GasLiquidState.read(noGas);
    assertFalse(liquids.hasGasAndLiquid());
    assertEquals(OIL_WELL_FLOW / 3600.0, liquids.getLiquidVolumeFlow() * liquids.getNoSlipDensity(), 1.0e-3);
  }
}
