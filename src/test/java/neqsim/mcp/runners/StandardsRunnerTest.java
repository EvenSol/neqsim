package neqsim.mcp.runners;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertNotNull;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertTrue;
import org.junit.jupiter.api.Test;
import com.google.gson.JsonObject;
import com.google.gson.JsonParser;
import neqsim.mcp.catalog.ExampleCatalog;
import neqsim.standards.gasquality.Standard_ISO6976;
import neqsim.standards.gasquality.Standard_ISO6976_2016;
import neqsim.thermo.system.SystemInterface;
import neqsim.thermo.system.SystemSrkEos;
import neqsim.thermodynamicoperations.ThermodynamicOperations;

/**
 * Tests for {@link StandardsRunner}.
 *
 * @author Even Solbraa
 * @version 1.0
 */
class StandardsRunnerTest {

  private static final String COMPONENTS = "\"components\":{\"methane\":0.88,\"ethane\":0.06,"
      + "\"propane\":0.025,\"n-butane\":0.007,\"i-butane\":0.005,\"n-pentane\":0.002,"
      + "\"nitrogen\":0.01,\"CO2\":0.011}";

  @Test
  void testISO6976() {
    String result = StandardsRunner.run(ExampleCatalog.standardISO6976());
    assertNotNull(result);
    JsonObject obj = JsonParser.parseString(result).getAsJsonObject();
    assertEquals("success", obj.get("status").getAsString(), "ISO6976 failed: " + result);
  }

  @Test
  void testNullInput() {
    String result = StandardsRunner.run(null);
    JsonObject obj = JsonParser.parseString(result).getAsJsonObject();
    assertEquals("error", obj.get("status").getAsString());
  }

  /** Compares both MCP editions and every supported basis with the corresponding direct API. */
  @Test
  void isoResultsMatchDirectCalculation() {
    for (boolean edition2016 : new boolean[] {false, true}) {
      for (String basis : new String[] {"volume", "mass", "molar"}) {
        for (double[] temperatures : new double[][] {{15.0, 15.0}, {0.0, 25.0}, {20.0, 0.0}}) {
          String standard = edition2016 ? "ISO6976_2016" : "ISO6976";
          String config = "\"volumeReferenceTemperature_C\":" + temperatures[0] + ",\"energyReferenceTemperature_C\":"
              + temperatures[1] + ",\"calculationType\":\"" + basis + "\"";
          String response = StandardsRunner
              .run("{" + COMPONENTS + ",\"standard\":\"" + standard + "\",\"standardConfig\":{" + config + "}}");
          JsonObject result = JsonParser.parseString(response).getAsJsonObject();
          assertEquals("success", result.get("status").getAsString(), response);
          JsonObject data = result.getAsJsonObject("data");
          SystemInterface gas = new SystemSrkEos(288.15, 1.01325);
          JsonObject components = JsonParser.parseString("{" + COMPONENTS + "}").getAsJsonObject()
              .getAsJsonObject("components");
          for (java.util.Map.Entry<String, com.google.gson.JsonElement> entry : components.entrySet()) {
            gas.addComponent(entry.getKey(), entry.getValue().getAsDouble());
          }
          gas.setMixingRule("classic");
          new ThermodynamicOperations(gas).TPflash();
          gas.initProperties();
          Standard_ISO6976 iso = edition2016 ? new Standard_ISO6976_2016(gas, temperatures[0], temperatures[1], basis)
              : new Standard_ISO6976(gas, temperatures[0], temperatures[1], basis);
          iso.calculate();
          String unit = "volume".equals(basis) ? "m3" : "mass".equals(basis) ? "kg" : "mol";
          assertEquals(iso.getValue("SuperiorCalorificValue"),
              data.get("superiorCalorificValue_kJ_" + unit).getAsDouble(), 1e-8);
          assertEquals(iso.getValue("InferiorCalorificValue"),
              data.get("inferiorCalorificValue_kJ_" + unit).getAsDouble(), 1e-8);
          assertEquals(iso.getValue("SuperiorWobbeIndex"), data.get("superiorWobbeIndex").getAsDouble(), 1e-8);
          assertEquals(iso.getValue("CompressionFactor"), data.get("compressionFactor").getAsDouble(), 1e-10);
          assertEquals(iso.getValue("RelativeDensity"), data.get("relativeDensity").getAsDouble(), 1e-10);
          assertEquals(temperatures[0], data.get("volumeReferenceTemperature_C").getAsDouble());
          assertEquals(temperatures[1], data.get("energyReferenceTemperature_C").getAsDouble());
          assertEquals(basis, data.get("calculationType").getAsString());
          assertEquals(edition2016 ? "ISO 6976:2016" : "ISO 6976:1995", data.get("edition").getAsString());
          assertEquals("volume".equals(basis) && temperatures[0] == 15.0, data.has("superiorCalorificValue_kJ_Sm3"));
        }
      }
    }
  }

  /** Defaults and legacy top-level options select the same conditions as nested options. */
  @Test
  void isoDefaultsAndTopLevelOptions() {
    String prefix = "{" + COMPONENTS + ",\"standard\":\"ISO6976_2016\"";
    JsonObject defaults = JsonParser.parseString(StandardsRunner.run(prefix + "}")).getAsJsonObject();
    JsonObject explicit = JsonParser.parseString(
        StandardsRunner.run(prefix + ",\"volumeReferenceTemperature_C\":15,\"energyReferenceTemperature_C\":15,"
            + "\"calculationType\":\"volume\"}"))
        .getAsJsonObject();
    assertEquals("success", defaults.get("status").getAsString());
    assertEquals(defaults.getAsJsonObject("data"), explicit.getAsJsonObject("data"));
    assertFalse(defaults.getAsJsonObject("data").has("isOnSpec"));
    assertEquals("not performed", defaults.getAsJsonObject("data").get("specificationAssessment").getAsString());
    assertEquals(41361.44, defaults.getAsJsonObject("data").get("superiorCalorificValue_kJ_Sm3").getAsDouble(), 0.1);
    String zeroResponse = StandardsRunner
        .run(prefix + ",\"standardConfig\":{\"volumeReferenceTemperature_C\":0,\"energyReferenceTemperature_C\":25}}");
    JsonObject zero = JsonParser.parseString(zeroResponse).getAsJsonObject().getAsJsonObject("data");
    assertEquals(43612.12, zero.get("superiorCalorificValue_kJ_m3").getAsDouble(), 0.1);
    assertFalse(zero.has("superiorCalorificValue_kJ_Sm3"));
  }

  /** Invalid and ambiguous ISO options must not produce successful calculations. */
  @Test
  void isoRejectsInvalidConfiguration() {
    String prefix = "{" + COMPONENTS + ",\"standard\":\"ISO6976_2016\",";
    for (String option : new String[] {"\"standardConfig\":null", "\"standardConfig\":{\"typo\":1}",
        "\"standardConfig\":{\"calculationType\":\"volume\"},\"calculationType\":\"mass\"",
        "\"calculationType\":\"invalid\"", "\"calculationType\":null", "\"volumeReferenceTemperature_C\":25",
        "\"energyReferenceTemperature_C\":30", "\"energyReferenceTemperature_C\":\"15\""}) {
      String response = StandardsRunner.run(prefix + option + "}");
      JsonObject result = JsonParser.parseString(response).getAsJsonObject();
      assertEquals("error", result.get("status").getAsString(), response);
      assertFalse(result.has("data"));
      assertTrue(result.has("errors"));
    }
    for (String option : new String[] {"\"standardConfig\":{}", "\"calculationType\":\"mass\"",
        "\"volumeReferenceTemperature_C\":15", "\"energyReferenceTemperature_C\":15"}) {
      JsonObject result = JsonParser
          .parseString(StandardsRunner.run("{" + COMPONENTS + ",\"standard\":\"ISO12213\"," + option + "}"))
          .getAsJsonObject();
      assertEquals("error", result.get("status").getAsString());
    }
  }
}
