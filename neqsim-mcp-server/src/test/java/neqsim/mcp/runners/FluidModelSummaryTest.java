package neqsim.mcp.runners;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import com.google.gson.JsonObject;
import com.google.gson.JsonParser;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import neqsim.process.processmodel.ProcessSystem;
import neqsim.thermo.system.SystemInterface;
import neqsim.thermo.system.SystemPrEos;
import neqsim.thermo.system.SystemPrEos1978;
import neqsim.thermo.system.SystemPrLeeKeslerEos;
import neqsim.thermo.system.SystemSrkEos;
import neqsim.thermo.util.readwrite.EclipseFluidReadWrite;
import neqsim.thermodynamicoperations.ThermodynamicOperations;

/** Checks that the provenance of runProcess names the model of the solved fluid. The fluids are invented. */
class FluidModelSummaryTest {
  private static final String FEED = "'process':[{'type':'Stream','name':'feed',"
      + "'properties':{'flowRate':[10000,'kg/hr']}}]";
  private static final String GAS = "'temperature':300,'pressure':50,'components':{'methane':0.9,'propane':0.1}";

  @TempDir
  Path folder;

  @ParameterizedTest
  @CsvSource({"SRK,SRK", "PR,PR", "PR78,PR78-EoS", "PR_LK,PR_LK"})
  void e300FluidNamesTheEquationOfStateOfTheDeck(String deckModel, String expected) throws Exception {
    String fluid = "'fluid':{'e300FilePath':'" + deck(deckModel) + "','temperature':368.15,'pressure':250}";

    assertProvenance(run("{" + fluid + "," + FEED + "}"), expected, "classic");
    String typed = ProcessRunner.runTyped(json("{" + fluid + "," + FEED + "}")).toJson();
    assertProvenance(JsonParser.parseString(typed).getAsJsonObject(), expected, "classic");
  }

  @Test
  void e300FluidConvertedToUmrNamesUmr() throws Exception {
    String fluid = "'fluid':{'model':'UMRPRU','e300FilePath':'" + deck("PR") + "','temperature':300,'pressure':50}";

    JsonObject provenance = run("{" + fluid + "," + FEED + "}").getAsJsonObject("provenance");

    assertEquals("UMRPRU", provenance.get("thermodynamicModel").getAsString());
  }

  @ParameterizedTest
  @CsvSource({"SRK,classic", "PR,classic", "PR_LK,classic", "CPA,classic_tx_cpa", "UMRPRU,hv"})
  void inputModelKeepsItsNameAndDefaultMixingRuleIsNamed(String model, String mixingRule) {
    assertProvenance(run("{'fluid':{'model':'" + model + "'," + GAS + "}," + FEED + "}"), model, mixingRule);
  }

  @Test
  void referenceEquationsKeepTheirNames() {
    for (String model : new String[] {"GERG2008", "PCSAFT"}) {
      JsonObject reply = run("{'fluid':{'model':'" + model + "'," + GAS + "}," + FEED + "}");
      assertEquals(model, reply.getAsJsonObject("provenance").get("thermodynamicModel").getAsString(), reply::toString);
    }
  }

  @Test
  void namedFluidsWithDifferentModelsAreAllListed() {
    String fluids = "'fluids':{'dry':{'model':'PR'," + GAS + "},'wet':{'model':'CPA'," + GAS + "}}";
    String streams = "'process':[{'type':'Stream','name':'a','fluidRef':'dry','properties':{'flowRate':[1000,'kg/hr']}},"
        + "{'type':'Stream','name':'b','fluidRef':'wet','properties':{'flowRate':[1000,'kg/hr']}}]";

    assertProvenance(run("{" + fluids + "," + streams + "}"), "PR, CPA", "classic, classic_tx_cpa");
  }

  @Test
  void areasListTheModelOfEachDeckOnce() throws Exception {
    String oil = "{'fluid':{'e300FilePath':'" + deck("PR") + "','temperature':368.15,'pressure':250}," + FEED + "}";
    String gas = "{'fluid':{'model':'SRK'," + GAS + "}," + FEED + "}";
    String plant = "{'areas':{'north':" + oil + ",'south':" + oil + ",'gas':" + gas + "}}";

    assertProvenance(run(plant), "PR, SRK", "classic");
  }

  @Test
  void processThatWasNotBuiltHasNoModelName() {
    assertEquals(FluidModelSummary.UNKNOWN, FluidModelSummary.models((ProcessSystem) null));
    assertEquals(FluidModelSummary.UNKNOWN, FluidModelSummary.mixingRules(new ProcessSystem()));
  }

  @Test
  void reportHasViscosityAndConductivityOfTheE300Fluid() throws Exception {
    String file = deck("PR");
    JsonObject reply = run(
        "{'fluid':{'e300FilePath':'" + file + "','temperature':368.15,'pressure':250}," + FEED + "}");
    SystemInterface fluid = EclipseFluidReadWrite.read(file);
    fluid.setTemperature(368.15);
    fluid.setPressure(250.0);
    new ThermodynamicOperations(fluid).TPflash();
    fluid.initProperties();

    JsonObject oil = reply.getAsJsonObject("report").getAsJsonObject("feed").getAsJsonObject("properties")
        .getAsJsonObject("oil");

    assertValue(fluid.getPhase("oil").getViscosity("kg/msec"), "kg/msec", oil.getAsJsonObject("viscosity"));
    assertValue(fluid.getPhase("oil").getThermalConductivity("W/mK"), "W/mK",
        oil.getAsJsonObject("thermalConductivity"));
  }

  private static void assertValue(double expected, String unit, JsonObject actual) {
    assertEquals(unit, actual.get("unit").getAsString());
    assertEquals(expected, actual.get("value").getAsDouble(), 1.0e-6 * expected);
  }

  private static void assertProvenance(JsonObject reply, String model, String mixingRule) {
    assertTrue(reply.has("provenance"), reply::toString);
    JsonObject provenance = reply.getAsJsonObject("provenance");
    assertEquals(model, provenance.get("thermodynamicModel").getAsString());
    assertEquals(model, provenance.get("model").getAsString());
    assertEquals(mixingRule, provenance.get("mixingRule").getAsString());
  }

  private static JsonObject run(String request) {
    return JsonParser.parseString(ProcessRunner.run(json(request))).getAsJsonObject();
  }

  private static String json(String text) {
    return text.replace('\'', '"');
  }

  private String deck(String model) throws Exception {
    SystemInterface oil;
    if ("SRK".equals(model)) {
      oil = new SystemSrkEos(368.15, 250.0);
    } else if ("PR78".equals(model)) {
      oil = new SystemPrEos1978(368.15, 250.0);
    } else if ("PR_LK".equals(model)) {
      oil = new SystemPrLeeKeslerEos(368.15, 250.0);
    } else {
      oil = new SystemPrEos(368.15, 250.0);
    }
    oil.addComponent("methane", 0.35);
    oil.addComponent("propane", 0.1);
    oil.addTBPfraction("C7", 0.25, 0.096, 0.74);
    oil.addTBPfraction("C15", 0.3, 0.210, 0.84);
    oil.setMixingRule(2);
    Path file = folder.resolve(model + ".e300");
    Files.write(file, EclipseFluidReadWrite.toE300String(oil, 95.0).getBytes(StandardCharsets.UTF_8));
    return file.toString().replace('\\', '/');
  }
}
