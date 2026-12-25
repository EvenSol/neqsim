package neqsim.mcp.runners;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertNotNull;
import static org.junit.jupiter.api.Assertions.assertTrue;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.io.Reader;
import java.nio.charset.StandardCharsets;
import org.junit.jupiter.api.Test;
import com.google.gson.JsonArray;
import com.google.gson.JsonElement;
import com.google.gson.JsonObject;
import com.google.gson.JsonParser;
import neqsim.mcp.catalog.ExampleCatalog;
import neqsim.process.processmodel.lifecycle.ProcessModelState;

/**
 * Golden contract tests for high-use MCP runner responses.
 *
 * @author Even Solbraa
 * @version 1.0
 */
class McpRunnerContractTest {

  /**
   * Verifies that high-use runner success responses satisfy the standard envelope fixture.
   *
   * @throws Exception if the contract fixture cannot be read
   */
  @Test
  void testHighUseRunnerSuccessResponsesMatchStandardContract() throws Exception {
    JsonObject contract = readContractFixture();
    JsonArray tools = contract.getAsJsonArray("successTools");

    for (JsonElement toolElement : tools) {
      String toolName = toolElement.getAsString();
      String responseJson = runTool(toolName);
      JsonObject response = JsonParser.parseString(responseJson).getAsJsonObject();

      String status = response.get("status").getAsString();
      assertTrue(contains(contract.getAsJsonArray("successStatuses"), status),
          toolName + " returned status '" + status + "', which is outside the declared success vocabulary "
              + contract.getAsJsonArray("successStatuses") + ": " + responseJson);
      assertEquals(contract.get("apiVersion").getAsString(), response.get("apiVersion").getAsString(),
          toolName + " apiVersion mismatch");
      assertEquals(toolName, response.get("tool").getAsString(), toolName + " tool mismatch");
      assertRequiredFields(toolName, response, contract.getAsJsonArray("requiredFields"));
      assertRequiredFields(toolName, response.getAsJsonObject("validation"),
          contract.getAsJsonArray("requiredValidationFields"));
      assertRequiredFields(toolName, response.getAsJsonObject("qualityGate"),
          contract.getAsJsonArray("requiredQualityGateFields"));
    }
  }

  /**
   * Qualifies the bounded canonical ProcessSystem snapshot content.
   */
  @Test
  void testSimulationStateSnapshotPreservesCanonicalContent() {
    JsonObject response = JsonParser
        .parseString(AutomationRunner.saveState(ExampleCatalog.processSimpleSeparation(), "phase0-snapshot", "1.0"))
        .getAsJsonObject();
    JsonObject data = response.getAsJsonObject("data");
    JsonObject state = data.getAsJsonObject("state");

    assertEquals("success", response.get("status").getAsString());
    assertEquals("saveSimulationState", response.get("tool").getAsString());
    assertEquals("phase0-snapshot", data.get("stateName").getAsString());
    assertEquals("1.0", data.get("stateVersion").getAsString());
    assertEquals("1.1", state.get("schemaVersion").getAsString());
    assertEquals("phase0-snapshot", state.get("name").getAsString());
    assertEquals("1.0", state.get("version").getAsString());
    assertTrue(state.getAsJsonArray("equipmentStates").size() > 0);
    assertTrue(state.getAsJsonObject("streamStates").size() > 0);
    assertTrue(response.getAsJsonObject("validation").get("valid").getAsBoolean());
    assertEquals("passed", response.getAsJsonObject("qualityGate").get("verdict").getAsString());
  }

  /**
   * Qualifies deterministic identity and explicit metadata-version comparison for emitted snapshots.
   */
  @Test
  void testSimulationStateComparisonReportsMetadataVersionChange() {
    JsonObject saved = JsonParser
        .parseString(AutomationRunner.saveState(ExampleCatalog.processSimpleSeparation(), "phase0-snapshot", "1.0"))
        .getAsJsonObject();
    JsonObject state = saved.getAsJsonObject("data").getAsJsonObject("state");

    JsonObject identical = JsonParser.parseString(AutomationRunner.compareStates(state.toString(), state.toString()))
        .getAsJsonObject();
    assertFalse(identical.getAsJsonObject("data").get("hasChanges").getAsBoolean());

    JsonObject revised = state.deepCopy();
    revised.addProperty("version", "1.1");
    JsonObject changed = JsonParser.parseString(AutomationRunner.compareStates(state.toString(), revised.toString()))
        .getAsJsonObject();
    JsonObject changedData = changed.getAsJsonObject("data");

    assertEquals("success", changed.get("status").getAsString());
    assertEquals("compareSimulationStates", changed.get("tool").getAsString());
    assertTrue(changedData.get("hasChanges").getAsBoolean());
    assertEquals("1.0 -> 1.1",
        changedData.getAsJsonObject("diff").getAsJsonObject("modifiedParameters").get("version").getAsString());
    assertTrue(changed.getAsJsonObject("validation").get("valid").getAsBoolean());
    assertEquals("passed", changed.getAsJsonObject("qualityGate").get("verdict").getAsString());
  }

  /**
   * Saves the invented compression case used by the comparison tests.
   *
   * @param from text in the process definition to replace
   * @param to replacement text
   * @return saved state as JSON text
   */
  private static String savedCompressionCase(String from, String to) {
    String process = "{'fluid':{'model':'SRK','temperature':300.0,'pressure':5.0,'mixingRule':'classic',"
        + "'components':{'methane':0.85,'ethane':0.10,'propane':0.05}},'process':["
        + "{'type':'Stream','name':'feed','properties':{'flowRate':[100000.0,'kg/hr']}},"
        + "{'type':'Compressor','name':'K1','inlet':'feed',"
        + "'properties':{'outletPressure':20.0,'isentropicEfficiency':0.75}},"
        + "{'type':'Cooler','name':'E1','inlet':'K1.outlet','properties':{'outletTemperature':300.0}}]}";
    assertTrue(process.contains(from), "the case must hold the text to replace");
    JsonObject saved = JsonParser
        .parseString(AutomationRunner.saveState(process.replace(from, to).replace('\'', '"'), "case", "1"))
        .getAsJsonObject();
    assertEquals("success", saved.get("status").getAsString(), saved.toString());
    return saved.getAsJsonObject("state").toString();
  }

  /**
   * Compares two saved states and checks that the call succeeded.
   *
   * @param oldState baseline state as JSON text
   * @param newState updated state as JSON text
   * @return reply of the tool
   */
  private static JsonObject compared(String oldState, String newState) {
    JsonObject reply = JsonParser.parseString(AutomationRunner.compareStates(oldState, newState)).getAsJsonObject();
    assertEquals("success", reply.get("status").getAsString(), reply.toString());
    return reply;
  }

  /**
   * Finds the record of one changed value.
   *
   * @param reply reply of the comparison
   * @param unit unit name
   * @param property property name
   * @return change record
   */
  private static JsonObject change(JsonObject reply, String unit, String property) {
    for (JsonElement element : reply.getAsJsonObject("diff").getAsJsonArray("changes")) {
      JsonObject record = element.getAsJsonObject();
      if (unit.equals(record.get("unit").getAsString()) && property.equals(record.get("property").getAsString())) {
        return record;
      }
    }
    throw new AssertionError("No change of " + unit + "." + property + " in " + reply.get("diff"));
  }

  /**
   * A changed input must be reported with its old value, new value and unit, whatever the input is.
   */
  @Test
  void testSimulationStateComparisonReportsChangedValues() {
    String base = savedCompressionCase("'K1'", "'K1'");
    assertFalse(compared(base, savedCompressionCase("'K1'", "'K1'")).get("hasChanges").getAsBoolean());

    Object[][] cases = {{"'outletPressure':20.0", "'outletPressure':25.0", "K1", "outletPressure", 20.0, 25.0, "bara"},
        {"'isentropicEfficiency':0.75", "'isentropicEfficiency':0.8", "K1", "isentropicEfficiency", 0.75, 0.8, ""},
        {"[100000.0", "[200000.0", "feed", "flowRate", 1.0e5, 2.0e5, "kg/hr"},
        {"'pressure':5.0", "'pressure':8.0", "feed", "pressure", 5.0, 8.0, "bara"},
        {"'temperature':300.0", "'temperature':330.0", "feed", "temperature", 300.0, 330.0, "K"},
        {"'methane':0.85,'ethane':0.10,'propane':0.05", "'methane':0.70,'ethane':0.10,'propane':0.20", "feed",
            "composition.propane", 0.05, 0.20, "mole fraction"},
        {"'outletTemperature':300.0", "'outletTemperature':280.0", "E1", "outletTemperature", 300.0, 280.0, "K"}};
    for (Object[] expected : cases) {
      JsonObject reply = compared(base, savedCompressionCase((String) expected[0], (String) expected[1]));
      assertTrue(reply.get("hasChanges").getAsBoolean());
      JsonObject record = change(reply, (String) expected[2], (String) expected[3]);
      double oldValue = (Double) expected[4];
      double newValue = (Double) expected[5];
      assertEquals(oldValue, record.get("oldValue").getAsDouble(), 1.0e-6 * oldValue);
      assertEquals(newValue, record.get("newValue").getAsDouble(), 1.0e-6 * newValue);
      assertEquals(expected[6], record.get("measurementUnit").getAsString());
      assertTrue(reply.getAsJsonObject("diff").getAsJsonObject("modifiedParameters")
          .has(expected[2] + "." + expected[3]));
    }
  }

  /**
   * Added, removed and renamed units must be reported by name.
   */
  @Test
  void testSimulationStateComparisonReportsUnits() {
    String base = savedCompressionCase("'K1'", "'K1'");
    JsonObject renamed = compared(base, savedCompressionCase("K1", "K2")).getAsJsonObject("diff");
    assertEquals("[\"K1\"]", renamed.get("removedEquipment").toString());
    assertEquals("[\"K2\"]", renamed.get("addedEquipment").toString());

    String withSeparator = savedCompressionCase("'outletTemperature':300.0}}",
        "'outletTemperature':300.0}},{'type':'Separator','name':'V1','inlet':'E1.outlet'}");
    JsonObject added = compared(base, withSeparator).getAsJsonObject("diff");
    assertEquals("[\"V1\"]", added.get("addedEquipment").toString());
    assertEquals("[]", added.get("removedEquipment").toString());
    assertEquals("[]", added.get("changes").toString());
  }

  /**
   * Text that is not a saved state, or states of different kinds, must give an error and never "no changes".
   */
  @Test
  void testSimulationStateComparisonRefusesOtherInput() {
    String state = savedCompressionCase("'K1'", "'K1'");
    String model = new ProcessModelState().toJson();
    String[][] pairs = {{"{}", "{}"}, {state, "{}"}, {"[]", state}, {state, "{\"state\":" + state + "}"},
        {state, model}, {model, state}, {"{\"equipmentStates\":null}", state}};
    for (String[] pair : pairs) {
      JsonObject reply = JsonParser.parseString(AutomationRunner.compareStates(pair[0], pair[1])).getAsJsonObject();
      assertEquals("error", reply.get("status").getAsString());
      assertEquals("INPUT_ERROR", reply.get("code").getAsString());
      assertEquals("failed", reply.getAsJsonObject("qualityGate").get("verdict").getAsString());
      assertFalse(reply.has("hasChanges"));
    }
    JsonObject notJson = JsonParser.parseString(AutomationRunner.compareStates(state, "not json {")).getAsJsonObject();
    assertEquals("error", notJson.get("status").getAsString());
  }

  /**
   * Requires both state-snapshot tools to fail closed on missing primary inputs.
   */
  @Test
  void testSimulationStateSnapshotInputsFailClosed() {
    JsonObject missingProcess = JsonParser.parseString(AutomationRunner.saveState(null, "snapshot", "1.0"))
        .getAsJsonObject();
    JsonObject missingFirst = JsonParser.parseString(AutomationRunner.compareStates(null, "{}")).getAsJsonObject();
    JsonObject missingSecond = JsonParser.parseString(AutomationRunner.compareStates("{}", "")).getAsJsonObject();

    assertEquals("error", missingProcess.get("status").getAsString());
    assertEquals("INPUT_ERROR", missingProcess.get("code").getAsString());
    assertEquals("error", missingFirst.get("status").getAsString());
    assertEquals("INPUT_ERROR", missingFirst.get("code").getAsString());
    assertEquals("error", missingSecond.get("status").getAsString());
    assertEquals("INPUT_ERROR", missingSecond.get("code").getAsString());
  }

  /**
   * Reads the standard MCP response contract fixture.
   *
   * @return parsed contract JSON
   * @throws Exception if the resource is missing or unreadable
   */
  private JsonObject readContractFixture() throws Exception {
    InputStream stream = getClass().getResourceAsStream("/neqsim/mcp/contracts/standard_response_contract.json");
    assertNotNull(stream, "standard_response_contract.json must exist");
    Reader reader = new InputStreamReader(stream, StandardCharsets.UTF_8);
    try {
      return JsonParser.parseReader(reader).getAsJsonObject();
    } finally {
      reader.close();
    }
  }

  /**
   * Runs a high-use MCP runner with a small deterministic input.
   *
   * @param toolName camel-case runner tool name from the contract fixture
   * @return runner response JSON
   */
  private static String runTool(String toolName) {
    if ("runFlash".equals(toolName)) {
      return FlashRunner.run(ExampleCatalog.flashTPSimpleGas());
    }
    if ("runProcess".equals(toolName)) {
      return ProcessRunner.run(ExampleCatalog.processSimpleSeparation());
    }
    if ("runBatch".equals(toolName)) {
      return BatchRunner.run(ExampleCatalog.batchTemperatureSweep());
    }
    if ("getPropertyTable".equals(toolName)) {
      return PropertyTableRunner.run(ExampleCatalog.propertyTableTemperatureSweep());
    }
    if ("getPhaseEnvelope".equals(toolName)) {
      return PhaseEnvelopeRunner.run(ExampleCatalog.phaseEnvelopeNaturalGas());
    }
    if ("runPVT".equals(toolName)) {
      return PVTRunner.run(ExampleCatalog.pvtCME());
    }
    if ("runDynamic".equals(toolName)) {
      JsonObject input = new JsonObject();
      input.addProperty("processJson", ExampleCatalog.processSimpleSeparation());
      input.addProperty("duration_seconds", 1.0);
      input.addProperty("timeStep_seconds", 1.0);
      return DynamicRunner.run(input.toString());
    }
    if ("getCapabilities".equals(toolName)) {
      return CapabilitiesRunner.getCapabilities();
    }
    if ("listSimulationUnits".equals(toolName)) {
      return AutomationRunner.listUnits(ExampleCatalog.processSimpleSeparation());
    }
    if ("listUnitVariables".equals(toolName)) {
      return AutomationRunner.listVariables(ExampleCatalog.processSimpleSeparation(), "HP Sep");
    }
    if ("getSimulationVariable".equals(toolName)) {
      return AutomationRunner.getVariable(ExampleCatalog.processSimpleSeparation(), "HP Sep.gasOutStream.temperature",
          "C");
    }
    if ("setSimulationVariable".equals(toolName)) {
      return AutomationRunner.setVariableAndRun(ExampleCatalog.processSimpleSeparation(), "feed.temperature", 35.0,
          "C");
    }
    if ("saveSimulationState".equals(toolName)) {
      return AutomationRunner.saveState(ExampleCatalog.processSimpleSeparation(), "base", "1.0");
    }
    if ("compareSimulationStates".equals(toolName)) {
      ProcessModelState baseState = new ProcessModelState();
      baseState.setName("base");
      baseState.setVersion("1.0");
      ProcessModelState updatedState = new ProcessModelState();
      updatedState.setName("base");
      updatedState.setVersion("1.1");
      return AutomationRunner.compareStates(baseState.toJson(), updatedState.toJson());
    }
    if ("diagnoseAutomation".equals(toolName)) {
      return AutomationRunner.diagnose(ExampleCatalog.processSimpleSeparation(), "HP separator.gasOut.temp", "get");
    }
    if ("getAutomationLearningReport".equals(toolName)) {
      return AutomationRunner.getLearningReport(ExampleCatalog.processSimpleSeparation());
    }
    throw new IllegalArgumentException("Unsupported contract tool: " + toolName);
  }

  /**
   * Verifies that a JSON object contains all required fields.
   *
   * @param label assertion label
   * @param response JSON object to inspect
   * @param requiredFields required field names
   */
  private static void assertRequiredFields(String label, JsonObject response, JsonArray requiredFields) {
    for (JsonElement fieldElement : requiredFields) {
      String fieldName = fieldElement.getAsString();
      assertTrue(response.has(fieldName), label + " missing required field " + fieldName);
    }
  }

  /**
   * Checks whether a JSON string array contains a value.
   *
   * @param values the array to search
   * @param value the value to look for
   * @return true when the value is present
   */
  private static boolean contains(JsonArray values, String value) {
    for (JsonElement element : values) {
      if (element.getAsString().equals(value)) {
        return true;
      }
    }
    return false;
  }
}
