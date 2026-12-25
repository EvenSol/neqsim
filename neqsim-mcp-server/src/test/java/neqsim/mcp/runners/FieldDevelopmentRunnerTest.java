package neqsim.mcp.runners;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertNotNull;
import static org.junit.jupiter.api.Assertions.assertTrue;
import org.junit.jupiter.api.Test;
import com.google.gson.JsonElement;
import com.google.gson.JsonObject;
import com.google.gson.JsonParser;
import neqsim.mcp.catalog.ExampleCatalog;

/**
 * Tests for {@link FieldDevelopmentRunner}.
 *
 * @author Even Solbraa
 * @version 1.0
 */
class FieldDevelopmentRunnerTest {

  @Test
  void testNorwegianNCS() {
    String result = FieldDevelopmentRunner.run(ExampleCatalog.economicsNorwegianNCS());
    assertNotNull(result);
    JsonObject obj = JsonParser.parseString(result).getAsJsonObject();
    assertEquals("success", obj.get("status").getAsString(), "NCS economics failed: " + result);
  }

  @Test
  void testDeclineCurve() {
    String result = FieldDevelopmentRunner.run(ExampleCatalog.economicsDeclineCurve());
    assertNotNull(result);
    JsonObject obj = JsonParser.parseString(result).getAsJsonObject();
    assertEquals("success", obj.get("status").getAsString(), "Decline curve failed: " + result);
  }

  /**
   * Runs the invented project: 600 MUSD in 2027, then 5 million bbl per year in 2028-2035 at 75 USD/bbl.
   *
   * @param country country code
   * @return reply of the runner
   */
  private static JsonObject runOilProject(String country) {
    JsonObject oil = new JsonObject();
    for (int year = 2028; year <= 2035; year++) {
      oil.addProperty(String.valueOf(year), 5.0e6);
    }
    JsonObject input = JsonParser
        .parseString("{\"mode\": \"cashflow\", \"capex\": {\"totalMusd\": 600, \"year\": 2027},"
            + "\"opex\": {\"percentOfCapex\": 0, \"fixedPerYearMusd\": 40}, \"oilPrice_usdPerBbl\": 75,"
            + "\"oilTariff_usdPerBbl\": 0, \"production\": {}, \"discountRate\": 0.08}")
        .getAsJsonObject();
    input.getAsJsonObject("production").add("oil", oil);
    input.addProperty("country", country);
    JsonObject reply = JsonParser.parseString(FieldDevelopmentRunner.run(input.toString())).getAsJsonObject();
    assertEquals("success", reply.get("status").getAsString(), reply.toString());
    return reply;
  }

  /** The user must be able to add up each row, also when the state takes royalty or profit oil. */
  @Test
  void rowsAddUpWithRoyaltyAndProductionSharing() {
    for (String country : new String[] {"NO", "BR", "US-GOM", "AO", "EG"}) {
      JsonObject data = runOilProject(country).getAsJsonObject("data");
      double stateIncome = 0.0;
      for (JsonElement element : data.getAsJsonArray("annualCashFlows")) {
        JsonObject row = element.getAsJsonObject();
        double royalty = row.get("royalty_Musd").getAsDouble();
        double stateShare = row.get("stateProfitShare_Musd").getAsDouble();
        double expected = row.get("grossRevenue_Musd").getAsDouble() - row.get("capex_Musd").getAsDouble()
            - row.get("opex_Musd").getAsDouble() - royalty - stateShare - row.get("totalTax_Musd").getAsDouble();
        assertEquals(expected, row.get("afterTaxCashFlow_Musd").getAsDouble(), 1.0e-6, country);
        stateIncome += royalty + stateShare;
      }
      assertEquals(stateIncome,
          data.get("totalRoyalty_Musd").getAsDouble() + data.get("totalStateProfitShare_Musd").getAsDouble(), 1.0e-6,
          country);
    }
  }

  /** The Brazilian case from the issue: royalty lowers the NPV from 789 to 590 MUSD. */
  @Test
  void royaltyLowersNpv() {
    JsonObject reply = runOilProject("BR");
    assertEquals(590.0, reply.getAsJsonObject("data").get("npv_Musd").getAsDouble(), 0.5);
    assertTrue(reply.get("provenance").toString().contains("Royalty of 10 %"), reply.toString());
  }

  /** The reply tells which contract terms are used and that state participation is left out. */
  @Test
  void contractTermsAreDescribed() {
    String provenance = runOilProject("BR-PSA").get("provenance").toString();
    assertTrue(provenance.contains("the state takes 60 %"), provenance);
    assertTrue(provenance.contains("State participation of 30 % is not taken out"), provenance);
    assertTrue(runOilProject("US-GOM").get("provenance").toString().contains("18.75 %"));
  }

  @Test
  void testNullInput() {
    String result = FieldDevelopmentRunner.run(null);
    JsonObject obj = JsonParser.parseString(result).getAsJsonObject();
    assertEquals("error", obj.get("status").getAsString());
  }
}
