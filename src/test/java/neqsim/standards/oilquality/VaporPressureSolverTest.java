package neqsim.standards.oilquality;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertTrue;
import com.google.gson.JsonObject;
import com.google.gson.JsonParser;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import neqsim.process.automation.ProcessAutomation;
import neqsim.process.equipment.separator.Separator;
import neqsim.process.equipment.stream.Stream;
import neqsim.process.processmodel.ProcessSystem;
import neqsim.standards.oilquality.Standard_ASTM_D6377.RvpMethod;
import neqsim.thermo.phase.PhaseType;
import neqsim.thermo.system.SystemInterface;
import neqsim.thermo.system.SystemPrEos;
import neqsim.thermo.system.SystemSrkCPAstatoil;
import neqsim.thermo.system.SystemSrkEos;
import neqsim.thermodynamicoperations.ThermodynamicOperations;

/**
 * Tests that TVP and VPCR4 are found and checked for pure components, narrow mixtures, oil with free water and gas.
 *
 * @author ESOL
 * @version 1.0
 */
class VaporPressureSolverTest {
  /** Reference temperature of RVP in degrees Celsius. */
  private static final double TEMPERATURE_C = 37.8;

  /**
   * Adds components to a fluid.
   *
   * @param fluid empty fluid
   * @param mixingRule mixing rule number
   * @param composition component names and amounts in turn
   * @return the same fluid
   */
  private static SystemInterface fill(SystemInterface fluid, int mixingRule, Object... composition) {
    for (int i = 0; i < composition.length; i += 2) {
      fluid.addComponent((String) composition[i], ((Number) composition[i + 1]).doubleValue());
    }
    fluid.setMixingRule(mixingRule);
    return fluid;
  }

  /**
   * Creates an SRK fluid.
   *
   * @param composition component names and amounts in turn
   * @return fluid at 15 C and 5 bara
   */
  private static SystemInterface srk(Object... composition) {
    return fill(new SystemSrkEos(288.15, 5.0), 2, composition);
  }

  /**
   * Creates the condensate of the issue.
   *
   * @param fluid empty fluid
   * @param mixingRule mixing rule number
   * @param water amount of water in mol, added to 0.9 mol condensate
   * @return condensate with water
   */
  private static SystemInterface wetCondensate(SystemInterface fluid, int mixingRule, double water) {
    return fill(fluid, mixingRule, "n-butane", 0.02, "n-pentane", 0.18, "n-hexane", 0.25, "n-heptane", 0.30, "n-octane",
        0.15, "water", water);
  }

  /**
   * Calculates the standard for a fluid.
   *
   * @param fluid fluid to use
   * @return calculated standard
   */
  private static Standard_ASTM_D6377 calculate(SystemInterface fluid) {
    Standard_ASTM_D6377 standard = new Standard_ASTM_D6377(fluid);
    standard.calculate();
    return standard;
  }

  /**
   * Calculates the gas share of the volume with a separate flash.
   *
   * @param source fluid that is not changed
   * @param pressure pressure in bara
   * @return gas volume divided by total volume
   */
  private static double gasVolumeFraction(SystemInterface source, double pressure) {
    SystemInterface fluid = source.clone();
    fluid.setTemperature(TEMPERATURE_C, "C");
    fluid.setPressure(pressure);
    fluid.setMultiPhaseCheck(true);
    new ThermodynamicOperations(fluid).TPflash();
    if (!fluid.hasPhaseType(PhaseType.GAS)) {
      return 0.0;
    }
    fluid.initPhysicalProperties("density");
    return fluid.getPhase(PhaseType.GAS).getCorrectedVolume() / fluid.getCorrectedVolume();
  }

  /** A pure component has one vapor pressure, whatever the volume ratio is. */
  @ParameterizedTest
  @ValueSource(strings = {"n-butane", "n-pentane", "n-hexane"})
  void pureComponentHasEqualRvpAndTvp(String component) {
    Standard_ASTM_D6377 standard = calculate(srk(component, 1.0));
    double tvp = standard.getValue("TVP");
    assertTrue(tvp > 0.3 && tvp < 4.0);
    assertEquals(tvp, standard.getValue("RVP"), 1.0e-3 * tvp);
    assertEquals(tvp, standard.getRvpResult(RvpMethod.VPCR4_NO_WATER).getValue(), 1.0e-3 * tvp);
    assertTrue(standard.getRvpResult(RvpMethod.RVP_ASTM_D6377_ADD_WATER_SATURATED).isValid());
  }

  /** The gas share goes from 0 to 1 over a small pressure range. The reference values are from the issue. */
  @Test
  void narrowMixturesReachTheVolumeRatio() {
    checkVpcr4(srk("ethane", 0.02, "propane", 0.96, "n-butane", 0.02), 13.381);
    checkVpcr4(srk("propane", 0.03, "i-butane", 0.30, "n-butane", 0.65, "n-pentane", 0.02), 4.202);
    checkVpcr4(srk("i-butane", 0.01, "n-butane", 0.99), 3.592);
    checkVpcr4(srk("i-pentane", 0.4, "n-pentane", 0.6), 1.203);
    checkVpcr4(srk("propane", 0.5, "n-butane", 0.5), 7.783);
  }

  /** The old search returned 1636 bara for this oil, which has a bubble point of 0.0016 bara. */
  @Test
  void heavyOilHasVpcr4BelowTvp() {
    SystemInterface oil = srk("nC10", 0.3, "nC12", 0.7);
    checkVpcr4(oil, 0.00156);
    Standard_ASTM_D6377 standard = calculate(oil);
    assertTrue(standard.getValue("RVP") < standard.getValue("TVP"));
  }

  /**
   * Checks VPCR4 against a reference and the volume ratio against a separate flash.
   *
   * @param fluid fluid to use
   * @param expected VPCR4 in bara
   */
  private static void checkVpcr4(SystemInterface fluid, double expected) {
    SystemInterface source = fluid.clone();
    double vpcr4 = calculate(fluid).getValue("RVP");
    assertEquals(expected, vpcr4, 5.0e-3 * expected);
    assertEquals(0.8, gasVolumeFraction(source, vpcr4), 1.0e-3);
  }

  /** Free water adds its own vapor pressure and nothing more, whatever the amount and the multiphase setting are. */
  @Test
  void freeWaterAmountDoesNotChangeTheVaporPressure() {
    for (boolean multiPhaseCheck : new boolean[] {true, false}) {
      for (double water : new double[] {0.01, 0.03, 0.10, 0.30, 0.70}) {
        SystemInterface fluid = wetCondensate(new SystemSrkEos(288.15, 5.0), 2, water);
        fluid.setMultiPhaseCheck(multiPhaseCheck);
        Standard_ASTM_D6377 standard = calculate(fluid);
        assertEquals(0.4703, standard.getValue("TVP"), 1.0e-3);
        assertEquals(0.4633, standard.getValue("RVP"), 1.0e-3);
        assertEquals(multiPhaseCheck, fluid.doMultiPhaseCheck());
      }
    }
  }

  /** Other equations of state find the same transition: gas just below TVP and none just above. */
  @Test
  void freeWaterTvpIsWhereGasDisappears() {
    SystemInterface pr = wetCondensate(new SystemPrEos(288.15, 5.0), 2, 0.1);
    SystemInterface cpa = wetCondensate(new SystemSrkCPAstatoil(288.15, 5.0), 10, 0.1);
    for (SystemInterface fluid : new SystemInterface[] {pr, cpa}) {
      SystemInterface source = fluid.clone();
      Standard_ASTM_D6377 standard = calculate(fluid);
      double tvp = standard.getValue("TVP");
      assertTrue(gasVolumeFraction(source, 0.999 * tvp) > 0.0);
      assertEquals(0.0, gasVolumeFraction(source, 1.001 * tvp), 0.0);
      assertEquals(0.8, gasVolumeFraction(source, standard.getValue("RVP")), 1.0e-3);
    }
  }

  /** The general solution agrees with the search between limits that the user gives. */
  @Test
  void freeWaterTvpAgreesWithBracketedSearch() {
    Standard_ASTM_D6377 standard = calculate(wetCondensate(new SystemSrkEos(288.15, 5.0), 2, 0.1));
    assertEquals(standard.calculateFreeWaterTVP(0.44, 0.50), standard.getValue("TVP"), 1.0e-5);
  }

  /** Dissolved water gives one liquid, and the ordinary bubble point is kept. */
  @Test
  void dissolvedWaterKeepsTheBubblePoint() throws Exception {
    SystemInterface fluid = wetCondensate(new SystemSrkEos(288.15, 5.0), 2, 2.0e-4);
    SystemInterface reference = fluid.clone();
    reference.setTemperature(TEMPERATURE_C, "C");
    reference.setPressure(1.0);
    new ThermodynamicOperations(reference).bubblePointPressureFlash(false);
    assertEquals(reference.getPressure(), calculate(fluid).getValue("TVP"), 1.0e-8);
  }

  /** A gas has no vapor pressure. The answer is NaN and never a start value or zero. */
  @Test
  void gasGivesNaN() {
    Standard_ASTM_D6377 standard = calculate(srk("methane", 0.95, "ethane", 0.05));
    assertTrue(Double.isNaN(standard.getValue("TVP", "bara")));
    for (RvpMethod method : RvpMethod.values()) {
      assertTrue(Double.isNaN(standard.getRvpResult(method).getValue()), method.getLabel());
      assertFalse(standard.getRvpResult(method).isValid());
    }
  }

  /** A second calculation that fails does not keep the values of the first. */
  @Test
  void failedCalculationClearsOldValues() {
    SystemInterface fluid = srk("propane", 0.5, "n-butane", 0.5);
    Standard_ASTM_D6377 standard = calculate(fluid);
    assertTrue(standard.getRvpResult().isValid());
    standard.setReferenceTemperature(300.0, "C");
    standard.calculate();
    assertTrue(Double.isNaN(standard.getValue("RVP")));
    assertTrue(Double.isNaN(standard.getValue("TVP")));
  }

  /** The stream methods and the TVP standard use the same calculation. */
  @Test
  void streamGivesTheSameValues() {
    Stream stream = new Stream("wet condensate", wetCondensate(new SystemSrkEos(288.15, 5.0), 2, 0.1));
    stream.run();
    assertEquals(0.4703, stream.getTVP(TEMPERATURE_C, "C", "bara"), 1.0e-3);
    assertEquals(0.4703, stream.TVP(TEMPERATURE_C, "C"), 1.0e-3);
    assertEquals(47.03, stream.getTVP(TEMPERATURE_C, "C", "kPa"), 0.1);
    assertEquals(0.4633, stream.getRVP(TEMPERATURE_C, "C", "bara"), 1.0e-3);
    assertEquals(5.0, stream.getPressure("bara"), 1.0e-9);
  }

  /** The report must not show zero for a wet gas, and must keep the value of the separated liquid. */
  @Test
  void reportGivesNoteInsteadOfZero() {
    Stream feed = new Stream("feed", srk("nitrogen", 0.01, "CO2", 0.02, "methane", 0.80, "ethane", 0.08, "propane",
        0.05, "n-butane", 0.02, "n-hexane", 0.02));
    feed.setTemperature(30.0, "C");
    feed.setPressure(30.0, "bara");
    feed.setFlowRate(50000.0, "kg/hr");
    Separator scrubber = new Separator("scrubber", feed);
    ProcessSystem process = new ProcessSystem();
    process.add(feed);
    process.add(scrubber);
    process.run();

    JsonObject feedOil = oilProperties(feed);
    for (String name : new String[] {"TVP", "RVP"}) {
      assertFalse(feedOil.has(name));
      assertTrue(feedOil.getAsJsonObject(name + " note").get("value").getAsString().startsWith("not available"));
    }
    JsonObject liquid = oilProperties((Stream) scrubber.getLiquidOutStream());
    assertEquals(31.6, liquid.getAsJsonObject("TVP").get("value").getAsDouble(), 0.1);
    assertEquals(9.9, liquid.getAsJsonObject("RVP").get("value").getAsDouble(), 0.1);

    JsonObject quality = JsonParser.parseString(new ProcessAutomation(process).getProductQualityJson("feed"))
        .getAsJsonObject();
    assertFalse(quality.has("rvp_bara"));
    assertTrue(quality.has("rvpError"));
  }

  /**
   * Reads the oil properties from the JSON report of a stream.
   *
   * @param stream stream to report
   * @return properties of the oil phase
   */
  private static JsonObject oilProperties(Stream stream) {
    return JsonParser.parseString(stream.toJson()).getAsJsonObject().getAsJsonObject("properties")
        .getAsJsonObject("oil");
  }
}
