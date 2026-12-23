package neqsim.process.materials;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertNotNull;
import static org.junit.jupiter.api.Assertions.assertTrue;
import org.junit.jupiter.api.Test;
import com.google.gson.JsonElement;
import com.google.gson.JsonObject;
import com.google.gson.JsonParser;
import neqsim.process.equipment.separator.Separator;
import neqsim.process.equipment.stream.Stream;
import neqsim.process.processmodel.ProcessSystem;
import neqsim.thermo.system.SystemSrkEos;

/**
 * Tests for process-wide materials review functionality.
 *
 * @author NeqSim contributors
 * @version 1.0
 */
class MaterialsReviewEngineTest {

  /**
   * Verifies that a wet sour CO2 line produces corrosion and material recommendations.
   */
  @Test
  void testWetSourLineProducesMaterialRecommendation() {
    MaterialsReviewInput input = new MaterialsReviewInput();
    MaterialServiceEnvelope service = new MaterialServiceEnvelope().set("temperature_C", 85.0)
        .set("pressure_bara", 95.0).set("co2_mole_fraction", 0.04).set("h2s_mole_fraction", 0.0008)
        .set("free_water", Boolean.TRUE).set("chloride_mg_per_l", 55000.0).set("pH", 5.2)
        .set("flow_velocity_m_per_s", 7.5).set("nominal_wall_thickness_mm", 18.0).set("current_wall_thickness_mm", 15.2)
        .set("minimum_required_thickness_mm", 11.0);
    input.addItem(new MaterialReviewItem().setTag("DEMO-LINE-001").setEquipmentType("Pipeline")
        .setExistingMaterial("Carbon Steel API 5L X65").setServiceEnvelope(service)
        .addSourceReference("synthetic STID line-list row 1"));

    MaterialsReviewReport report = new MaterialsReviewEngine().evaluate(input);
    JsonObject json = JsonParser.parseString(report.toJson()).getAsJsonObject();

    assertEquals("success", json.get("status").getAsString());
    assertEquals(1, json.get("itemCount").getAsInt());
    JsonObject firstItem = json.getAsJsonArray("items").get(0).getAsJsonObject();
    assertNotNull(firstItem.getAsJsonObject("recommendation").get("recommendedMaterial"));
    assertTrue(report.toJson().contains("CO2 corrosion"));
    assertTrue(report.toJson().contains("Sour service"));
    assertTrue(report.toJson().contains("NORSOK M-001"));
  }

  /**
   * Verifies that dry CO2 service is treated as a dry-operation check rather than wet corrosion.
   */
  @Test
  void testDryCo2ServiceUsesDryOperationScreening() {
    MaterialsReviewInput input = new MaterialsReviewInput();
    MaterialServiceEnvelope service = new MaterialServiceEnvelope().set("temperature_C", 45.0)
        .set("pressure_bara", 70.0).set("co2_mole_fraction", 0.03).set("free_water", Boolean.FALSE);
    input.addItem(new MaterialReviewItem().setTag("G-100").setEquipmentType("Gas piping")
        .setExistingMaterial("Carbon Steel").setServiceEnvelope(service));

    MaterialsReviewReport report = new MaterialsReviewEngine().evaluate(input);
    JsonObject json = JsonParser.parseString(report.toJson()).getAsJsonObject();

    assertEquals("success", json.get("status").getAsString());
    assertTrue(report.toJson().contains("free water was not indicated"));
    assertTrue(json.get("failedItems").getAsInt() == 0);
  }

  /**
   * Verifies that normalized STID records from different arrays merge into a single reviewed item.
   */
  @Test
  void testStidSourceMergesMaterialAndInspectionRecordsByTag() {
    String stidJson = "{\n" + "  \"projectName\": \"Synthetic STID merge test\",\n" + "  \"materialsRegister\": [{\n"
        + "    \"tag\": \"DEMO-PIPING-010\",\n" + "    \"equipmentType\": \"Piping\",\n"
        + "    \"material\": \"316L\",\n" + "    \"service\": {\"temperature_C\": 95.0, \"pressure_bara\": 20.0, "
        + "\"free_water\": true, \"chloride_mg_per_l\": 120000.0}\n" + "  }],\n" + "  \"inspectionData\": [{\n"
        + "    \"tag\": \"DEMO-PIPING-010\",\n" + "    \"nominalWallThicknessMm\": 10.0,\n"
        + "    \"currentWallThicknessMm\": 7.0,\n" + "    \"minimumRequiredThicknessMm\": 5.5\n" + "  }]\n" + "}";

    MaterialsReviewInput input = new StidMaterialsDataSource(stidJson).read();
    assertEquals(1, input.getItems().size());

    MaterialsReviewReport report = new MaterialsReviewEngine().evaluate(input);
    assertTrue(report.toJson().contains("remainingLife_years"));
    assertTrue(report.toJson().contains("Chloride SCC"));
  }

  /**
   * Verifies that top-level payload fields are retained when stidData is supplied.
   */
  @Test
  void testTopLevelPayloadMergesStidData() {
    String json = "{\n" + "  \"projectName\": \"Synthetic STID payload\",\n" + "  \"stidData\": {\n"
        + "    \"lineList\": [{\n" + "      \"tag\": \"DEMO-LINE-020\",\n" + "      \"equipmentType\": \"Piping\",\n"
        + "      \"material\": \"Carbon Steel\",\n"
        + "      \"service\": {\"temperature_C\": 70.0, \"pressure_bara\": 60.0, "
        + "\"free_water\": true, \"co2_mole_fraction\": 0.03}\n" + "    }]\n" + "  }\n" + "}";

    MaterialsReviewInput input = MaterialsReviewInput.fromJson(json);
    assertEquals("Synthetic STID payload", input.getProjectName());
    assertEquals(1, input.getItems().size());
    assertEquals("DEMO-LINE-020", input.getItems().get(0).getTag());
  }

  /**
   * Verifies process-condition extraction and material-register overlay by tag.
   */
  @Test
  void testProcessSystemReviewWithMaterialRegisterOverlay() {
    SystemSrkEos fluid = new SystemSrkEos(273.15 + 40.0, 80.0);
    fluid.addComponent("methane", 0.90);
    fluid.addComponent("CO2", 0.05);
    fluid.addComponent("water", 0.05);
    fluid.setMixingRule("classic");

    Stream feed = new Stream("feed", fluid);
    feed.setFlowRate(1000.0, "kg/hr");
    Separator separator = new Separator("HP separator", feed);
    ProcessSystem process = new ProcessSystem("materials process");
    process.add(feed);
    process.add(separator);
    process.run();

    MaterialsReviewInput register = new MaterialsReviewInput();
    register.addItem(new MaterialReviewItem().setTag("HP separator").setEquipmentType("Separator")
        .setExistingMaterial("Carbon Steel").setServiceEnvelope(
            new MaterialServiceEnvelope().set("free_water", Boolean.TRUE).set("chloride_mg_per_l", 25000.0)));

    MaterialsReviewReport report = new MaterialsReviewEngine().evaluate(process, register);
    assertEquals("success", JsonParser.parseString(report.toJson()).getAsJsonObject().get("status").getAsString());
    assertTrue(report.toJson().contains("HP separator"));
    assertTrue(report.toJson().contains("Carbon Steel"));
  }

  /**
   * Reviews one item in pure hydrogen at 100 bara and 40 C.
   *
   * @param material material grade
   * @param smysMPa yield strength, or null to leave it out
   * @return the hydrogen service assessment
   */
  private static JsonObject reviewHydrogenService(String material, Double smysMPa) {
    MaterialServiceEnvelope service = new MaterialServiceEnvelope().set("temperature_C", 40.0)
        .set("pressure_bara", 100.0).set("h2MoleFraction", 1.0);
    if (smysMPa != null) {
      service.set("smysMPa", smysMPa);
    }
    MaterialsReviewInput input = new MaterialsReviewInput();
    input.addItem(new MaterialReviewItem().setTag("L1").setEquipmentType("Pipeline").setExistingMaterial(material)
        .setServiceEnvelope(service));
    JsonObject report = JsonParser.parseString(new MaterialsReviewEngine().evaluate(input).toJson()).getAsJsonObject();
    JsonObject item = report.getAsJsonArray("items").get(0).getAsJsonObject();
    for (JsonElement mechanism : item.getAsJsonArray("damageMechanisms")) {
      if ("Hydrogen service".equals(mechanism.getAsJsonObject().get("mechanism").getAsString())) {
        return mechanism.getAsJsonObject();
      }
    }
    throw new AssertionError("No hydrogen service assessment");
  }

  /** Verifies that the strength of the grade is used when the input has no strength. */
  @Test
  void testHydrogenServiceUsesStrengthOfGrade() {
    String[] materials = {"X42", "316L", "X65", "X80"};
    double[] strengths = {290.0, 170.0, 448.0, 552.0};
    double[] factors = {1.0, 1.0, 0.776, 0.694};
    String[] statuses = {"PASS", "PASS", "FAIL", "FAIL"};
    for (int i = 0; i < materials.length; i++) {
      JsonObject fromGrade = reviewHydrogenService(materials[i], null);
      JsonObject details = fromGrade.getAsJsonObject("details");
      assertEquals(statuses[i], fromGrade.get("status").getAsString(), materials[i]);
      assertEquals(strengths[i], details.get("yieldStrength_MPa").getAsDouble(), 1.0e-12);
      assertEquals("grade", details.get("yieldStrengthSource").getAsString());
      assertEquals(factors[i], details.get("hydrogenDeratingFactor").getAsDouble(), 1.0e-9);

      JsonObject fromInput = reviewHydrogenService(materials[i], strengths[i]);
      assertEquals(fromGrade.get("status"), fromInput.get("status"));
      assertEquals("input", fromInput.getAsJsonObject("details").get("yieldStrengthSource").getAsString());
    }
  }

  /** Verifies that an assumed strength is visible in the result. */
  @Test
  void testUnknownGradeReportsAssumedStrength() {
    JsonObject details = reviewHydrogenService("Carbon Steel", null).getAsJsonObject("details");
    assertEquals(450.0, details.get("yieldStrength_MPa").getAsDouble(), 1.0e-12);
    assertTrue(details.get("yieldStrengthSource").getAsString().startsWith("assumed"));
  }
}
