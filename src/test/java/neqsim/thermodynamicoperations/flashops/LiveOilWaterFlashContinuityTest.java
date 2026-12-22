package neqsim.thermodynamicoperations.flashops;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;
import org.junit.jupiter.api.BeforeAll;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import neqsim.NeqSimTest;
import neqsim.process.fielddevelopment.reservoir.RecombinationFluidFactory;
import neqsim.thermo.phase.PhaseType;
import neqsim.thermo.system.SystemInterface;
import neqsim.thermo.system.SystemSrkEos;
import neqsim.thermodynamicoperations.ThermodynamicOperations;

/**
 * Regression tests for isolated wrong gas-oil-water splits of a live oil with water (EvenSol/NeqSim-Colab issues 623
 * and 625).
 *
 * @author Even Solbraa
 * @version 1.0
 */
class LiveOilWaterFlashContinuityTest extends NeqSimTest {
  /** Components of the live oil. */
  private static final String[] NAMES = {"CO2", "methane", "ethane", "propane", "n-butane", "n-hexane", "nC10", "nC16"};
  /** Mole fractions of the live oil. */
  private static final double[] OIL = {0.010, 0.470, 0.070, 0.055, 0.040, 0.065, 0.150, 0.140};
  /** Surface recombination of the oil and gas with water. */
  private static RecombinationFluidFactory factory;

  /** Splits the live oil at standard conditions into the stock-tank streams used by the recombination. */
  @BeforeAll
  static void createFactory() {
    SystemInterface tank = createOil(false);
    tank.setTemperature(288.15);
    tank.setPressure(1.01325);
    new ThermodynamicOperations(tank).TPflash();
    tank.initProperties();
    SystemInterface gas = tank.phaseToSystem("gas");
    SystemInterface oil = tank.phaseToSystem("oil");
    gas.init(0);
    oil.init(0);
    SystemInterface template = createOil(true);
    template.init(0);
    // An explicit oil rate keeps the feed independent of the GOR reference rate on the liquid basis.
    factory = new RecombinationFluidFactory(template, gas, oil).setRateBasis("OIL").setWaterRatioType("WCT")
        .setGasRatioType("GOR");
  }

  /**
   * Creates the SRK fluid of the issue.
   *
   * @param water true to include water as a component
   * @return fluid with classic mixing rule and multiphase check
   */
  private static SystemInterface createOil(boolean water) {
    SystemInterface fluid = new SystemSrkEos(369.65, 200.0);
    for (int i = 0; i < NAMES.length; i++) {
      fluid.addComponent(NAMES[i], OIL[i]);
    }
    if (water) {
      fluid.addComponent("water", 0.01);
    }
    fluid.setMixingRule("classic");
    fluid.setMultiPhaseCheck(true);
    return fluid;
  }

  /**
   * Creates the recombined well stream.
   *
   * @param waterCut water cut of the liquid
   * @param gor gas-oil ratio in Sm3/Sm3
   * @param temperature temperature in K
   * @param pressure pressure in bara
   * @return fluid at the requested conditions, not flashed
   */
  private SystemInterface createFeed(double waterCut, double gor, double temperature, double pressure) {
    SystemInterface feed = factory.createWellStream(500.0 * (1.0 - waterCut), waterCut, gor, 0.0);
    feed.setTemperature(temperature);
    feed.setPressure(pressure);
    return feed;
  }

  /**
   * Checks material balance and fugacity equality of a flashed fluid.
   *
   * @param fluid flashed fluid
   * @param label state description for the failure message
   */
  private void assertEquilibrium(SystemInterface fluid, String label) {
    for (int i = 0; i < fluid.getNumberOfComponents(); i++) {
      double recovered = 0.0;
      double reference = 0.0;
      for (int k = 0; k < fluid.getNumberOfPhases(); k++) {
        double x = fluid.getPhase(k).getComponent(i).getx();
        recovered += fluid.getBeta(k) * x;
        double logFugacity = Math.log(x * fluid.getPhase(k).getComponent(i).getFugacityCoefficient());
        if (k == 0) {
          reference = logFugacity;
        } else {
          assertEquals(reference, logFugacity, 1.0e-6, label + " fugacity of component " + i);
        }
      }
      assertEquals(fluid.getPhase(0).getComponent(i).getz(), recovered, 1.0e-8, label + " balance of component " + i);
    }
  }

  /** The split at 170 bara must lie between its neighbours instead of being a clamped Newton iterate. */
  @Test
  void splitIsContinuousAroundTheReportedPressure() {
    // GOR 247.5 per oil volume is 198 per liquid volume at 20 % water cut, the feed of the report.
    double previousGas = 1.0;
    for (int step = 0; step <= 40; step++) {
      double pressure = 169.0 + 0.05 * step;
      SystemInterface fluid = createFeed(0.2, 247.5, 369.65, pressure);
      new ThermodynamicOperations(fluid).TPflash();
      fluid.init(1);
      String label = pressure + " bara";
      assertEquals(3, fluid.getNumberOfPhases(), label);
      assertTrue(fluid.hasPhaseType(PhaseType.GAS) && fluid.hasPhaseType(PhaseType.OIL)
          && fluid.hasPhaseType(PhaseType.AQUEOUS), label);
      assertTrue(fluid.getPhase("aqueous").getComponent("methane").getx() < 1.0e-3, label);
      assertEquilibrium(fluid, label);
      double gas = fluid.getBeta(0);
      assertTrue(gas < previousGas, label + ": gas fraction must fall with pressure");
      assertEquals(0.0627, gas, 0.004, label);
      previousGas = gas;
    }
  }

  /** The gas phase must not disappear at isolated temperatures. */
  @Test
  void gasIsKeptAtEveryTemperature() {
    for (int step = 0; step <= 100; step++) {
      double temperature = 300.0 + 0.01 * step;
      SystemInterface fluid = createFeed(0.45, 360.0, temperature, 35.0);
      new ThermodynamicOperations(fluid).TPflash();
      fluid.init(1);
      String label = temperature + " K";
      assertEquals(3, fluid.getNumberOfPhases(), label);
      assertTrue(fluid.hasPhaseType(PhaseType.GAS), label);
      assertEquilibrium(fluid, label);
    }
  }

  /**
   * An adiabatic pressure drop must close the enthalpy for states where the inner flash used to lose the gas.
   *
   * @param waterCut water cut of the liquid
   * @param temperature inlet temperature in K
   * @param pressure inlet pressure in bara
   */
  @ParameterizedTest
  @CsvSource({"0.2, 368.15, 170.0", "0.2, 373.15, 70.0", "0.4, 318.15, 40.0", "0.45, 313.15, 40.0"})
  void enthalpyFlashConverges(double waterCut, double temperature, double pressure) {
    SystemInterface fluid = createFeed(waterCut, 198.0 / (1.0 - waterCut), temperature, pressure + 0.37);
    new ThermodynamicOperations(fluid).TPflash();
    fluid.init(2);
    double enthalpy = fluid.getEnthalpy();
    fluid.setPressure(pressure - 5.0);
    fluid.setTemperature(temperature - 3.0);
    new ThermodynamicOperations(fluid).PHflash(enthalpy, 0);
    fluid.init(2);
    assertEquals(enthalpy, fluid.getEnthalpy(), 1.0e-6 * Math.abs(enthalpy));
    assertEquals(3, fluid.getNumberOfPhases());
    assertEquals(temperature, fluid.getTemperature(), 5.0);
  }
}
