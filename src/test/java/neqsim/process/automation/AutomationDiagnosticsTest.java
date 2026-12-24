package neqsim.process.automation;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertNotNull;
import static org.junit.jupiter.api.Assertions.assertNull;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;
import java.util.Arrays;
import java.util.Collections;
import java.util.List;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import com.google.gson.JsonObject;
import com.google.gson.JsonParser;
import neqsim.process.equipment.compressor.Compressor;
import neqsim.process.equipment.separator.Separator;
import neqsim.process.equipment.stream.Stream;
import neqsim.process.processmodel.ProcessModel;
import neqsim.process.processmodel.ProcessSystem;
import neqsim.thermo.system.SystemSrkEos;

/**
 * Tests for the self-healing automation diagnostics including fuzzy matching, auto-correction, physical bounds
 * validation, and operation tracking.
 */
class AutomationDiagnosticsTest {

  private AutomationDiagnostics diagnostics;

  @BeforeEach
  void setUp() {
    diagnostics = new AutomationDiagnostics();
  }

  @Test
  void testExactMatchReturnsFirst() {
    List<String> valid = Arrays.asList("HP Sep", "LP Sep", "Compressor");
    List<String> closest = diagnostics.findClosestNames("HP Sep", valid, 3);
    assertFalse(closest.isEmpty());
    assertEquals("HP Sep", closest.get(0));
  }

  @Test
  void testCaseInsensitiveFuzzyMatch() {
    List<String> valid = Arrays.asList("HP Sep", "LP Sep", "Compressor");
    List<String> closest = diagnostics.findClosestNames("hp sep", valid, 3);
    assertFalse(closest.isEmpty());
    assertEquals("HP Sep", closest.get(0));
  }

  @Test
  void testSubstringMatch() {
    List<String> valid = Arrays.asList("HP Separator", "LP Separator", "Gas Compressor");
    List<String> closest = diagnostics.findClosestNames("HP Sep", valid, 3);
    assertFalse(closest.isEmpty());
    assertEquals("HP Separator", closest.get(0));
  }

  @Test
  void testAutoCorrectCaseInsensitive() {
    List<String> valid = Arrays.asList("HP Sep", "LP Sep", "Compressor");
    String corrected = diagnostics.autoCorrectName("hp sep", valid);
    assertEquals("HP Sep", corrected);
  }

  @Test
  void testAutoCorrectWhitespaceNormalization() {
    List<String> valid = Arrays.asList("HP Sep", "LP Sep");
    String corrected = diagnostics.autoCorrectName("HP  Sep", valid);
    assertEquals("HP Sep", corrected);
  }

  @Test
  void testAutoCorrectSubstring() {
    List<String> valid = Arrays.asList("HP Separator", "Gas Compressor");
    // "HP Sep" is contained in "HP Separator" — single match
    String corrected = diagnostics.autoCorrectName("HP Sep", valid);
    assertEquals("HP Separator", corrected);
  }

  @Test
  void testAutoCorrectCloseEditDistance() {
    List<String> valid = Arrays.asList("Export Compressor", "Export Cooler");
    assertEquals("Export Compressor", diagnostics.autoCorrectName("Export Compresor", valid));
  }

  /** A word of three letters is too short to tell a typing error from another tag. It is only suggested. */
  @Test
  void shortWordsAreSuggestedAndNotCorrected() {
    List<String> valid = Arrays.asList("HP Sep", "LP Sep");
    assertNull(diagnostics.autoCorrectName("HP Sap", valid));
    assertEquals("HP Sep", diagnostics.findClosestNames("HP Sap", valid, 3).get(0));
    assertNull(diagnostics.autoCorrectName("MEG pump", Arrays.asList("TEG pump")));
  }

  /** Names of other equipment, from the table in the issue, must never be corrected. */
  @Test
  void namesOfOtherEquipmentAreNotCorrected() {
    String[][] cases = {{"23-KA-003", "23-KA-001", "23-KA-002"}, {"23-KA-003", "23-KA-001"},
        {"HP Sep", "LP Sep", "Cooler"}, {"HP compressor", "LP compressor", "MP compressor"}, {"K12", "K1", "K2"},
        {"Export cooler", "Export compressor", "Cooler"}, {"Compressor train B", "Compressor", "V1"},
        {"Compressor A", "Compressor B"}, {"K 11", "K1 1"}, {"train heater", "drain heater"}, {"", "Cooler"},
        {" ", "Cooler"}, {".", "Cooler"}};
    for (String[] names : cases) {
      List<String> valid = Arrays.asList(names).subList(1, names.length);
      assertNull(diagnostics.autoCorrectName(names[0], valid), names[0]);
      assertNull(diagnostics.findEquivalentName(names[0], valid), names[0]);
    }
    assertNull(diagnostics.autoCorrectName(null, Arrays.asList("Cooler")));
    assertNull(diagnostics.findEquivalentName("Cooler", null));
  }

  /** Two names that fit equally well give no correction, whatever their order. */
  @Test
  void ambiguousNamesAreNotCorrected() {
    assertNull(diagnostics.autoCorrectName("Coolar", Arrays.asList("Cooler", "Coolor")));
    assertNull(diagnostics.findEquivalentName("Hp Sep", Arrays.asList("HP Sep", "hp sep")));
    assertEquals("hp sep", diagnostics.findEquivalentName("hp sep", Arrays.asList("HP Sep", "hp sep")));
  }

  /** Case and spaces do not change which unit is meant. */
  @Test
  void caseAndSpacesAreEquivalent() {
    List<String> valid = Arrays.asList("LP Sep", "HP Sep", "Cooler 1");
    for (String name : new String[] {"hp sep", " HP  Sep ", "HPSep", "hpsep"}) {
      assertEquals("HP Sep", diagnostics.findEquivalentName(name, valid), name);
    }
    assertEquals("Cooler 1", diagnostics.findEquivalentName("cooler1", valid));
    assertNull(diagnostics.findEquivalentName("HP Separator", valid));
  }

  @Test
  void testAutoCorrectNoMatch() {
    List<String> valid = Arrays.asList("HP Sep", "LP Sep");
    String corrected = diagnostics.autoCorrectName("XYZ Widget", valid);
    assertNull(corrected);
  }

  @Test
  void testAutoCorrectLearnedCorrection() {
    List<String> valid = Arrays.asList("HP Sep", "LP Sep");
    // Simulate a previous failure + correction
    diagnostics.recordFailure("get", "hp separator", AutomationDiagnostics.ErrorCategory.UNIT_NOT_FOUND, "HP Sep");

    // Now looking up "hp separator" should return the learned correction
    String corrected = diagnostics.autoCorrectName("hp separator", valid);
    assertEquals("HP Sep", corrected);
  }

  @Test
  void testDiagnoseUnitNotFoundWithSuggestions() {
    List<String> valid = Arrays.asList("HP Sep", "LP Sep", "Compressor");
    AutomationDiagnostics.DiagnosticResult result = diagnostics.diagnoseUnitNotFound("HP Separator", valid);

    assertEquals(AutomationDiagnostics.ErrorCategory.UNIT_NOT_FOUND, result.getCategory());
    assertEquals("HP Separator", result.getOriginalInput());
    assertFalse(result.getSuggestions().isEmpty());
    assertNotNull(result.getRemediation());
    assertTrue(result.getRemediation().length() > 0);
  }

  @Test
  void testDiagnoseUnitNotFoundWithAutoCorrection() {
    List<String> valid = Arrays.asList("HP Sep", "LP Sep", "Compressor");
    AutomationDiagnostics.DiagnosticResult result = diagnostics.diagnoseUnitNotFound("hp sep", valid);

    assertTrue(result.hasAutoCorrection());
    assertEquals("HP Sep", result.getAutoCorrection());
    assertTrue(result.getRemediation().contains("Auto-corrected"));
  }

  @Test
  void testPhysicalBoundsTemperature() {
    // Reasonable temperature
    AutomationDiagnostics.DiagnosticResult result = diagnostics.validatePhysicalBounds("temperature", 25.0, "C");
    assertNull(result, "25 C should be in bounds");

    // Out of bounds temperature
    result = diagnostics.validatePhysicalBounds("temperature", -300.0, "C");
    assertNotNull(result, "-300 C is below absolute zero");
    assertEquals(AutomationDiagnostics.ErrorCategory.VALUE_OUT_OF_BOUNDS, result.getCategory());
  }

  @Test
  void testPhysicalBoundsPressure() {
    // Reasonable pressure
    AutomationDiagnostics.DiagnosticResult result = diagnostics.validatePhysicalBounds("pressure", 60.0, "bara");
    assertNull(result, "60 bara should be in bounds");

    // Negative pressure
    result = diagnostics.validatePhysicalBounds("outletPressure", -10.0, "bara");
    assertNotNull(result, "negative pressure should be out of bounds");
  }

  @Test
  void testPhysicalBoundsUnusualWarning() {
    // Unusual but not impossible temperature (soft bounds)
    AutomationDiagnostics.DiagnosticResult result = diagnostics.validatePhysicalBounds("temperature", 2000.0, "C");
    assertNotNull(result, "2000 C should trigger soft warning");
    assertTrue(result.getContext().containsKey("severity"));
    assertEquals("WARNING", result.getContext().get("severity"));
  }

  @Test
  void testOperationTracking() {
    assertEquals(0, diagnostics.getOperationCount());
    assertEquals(1.0, diagnostics.getSuccessRate(), 0.01);

    diagnostics.recordSuccess("get", "HP Sep.temperature");
    diagnostics.recordSuccess("get", "HP Sep.pressure");
    diagnostics.recordFailure("get", "HP separator.temp", AutomationDiagnostics.ErrorCategory.UNIT_NOT_FOUND,
        "HP Sep.temperature");

    assertEquals(3, diagnostics.getOperationCount());
    assertEquals(2.0 / 3.0, diagnostics.getSuccessRate(), 0.01);

    java.util.Map<String, Integer> errors = diagnostics.getErrorCategoryCounts();
    assertEquals(1, errors.get("UNIT_NOT_FOUND").intValue());
  }

  @Test
  void testLearnedCorrectionsAccumulate() {
    diagnostics.recordFailure("get", "hp sep", AutomationDiagnostics.ErrorCategory.UNIT_NOT_FOUND, "HP Sep");
    diagnostics.recordFailure("get", "compresser", AutomationDiagnostics.ErrorCategory.UNIT_NOT_FOUND, "Compressor");

    java.util.Map<String, String> learned = diagnostics.getLearnedCorrections();
    assertEquals(2, learned.size());
    assertEquals("HP Sep", learned.get("hp sep"));
    assertEquals("Compressor", learned.get("compresser"));
  }

  @Test
  void testLearningReport() {
    diagnostics.recordSuccess("get", "HP Sep.temperature");
    diagnostics.recordFailure("get", "hp separator.temp", AutomationDiagnostics.ErrorCategory.UNIT_NOT_FOUND,
        "HP Sep.temperature");

    String report = diagnostics.getLearningReport();
    assertNotNull(report);
    assertTrue(report.contains("totalOperations"));
    assertTrue(report.contains("successRate"));
    assertTrue(report.contains("learnedCorrections"));
  }

  @Test
  void testDiagnosticResultToJson() {
    AutomationDiagnostics.DiagnosticResult result = diagnostics.diagnoseUnitNotFound("HP Separator",
        Arrays.asList("HP Sep", "LP Sep"));

    String json = result.toJson();
    assertNotNull(json);
    assertTrue(json.contains("UNIT_NOT_FOUND"));
    assertTrue(json.contains("HP Separator"));
    assertTrue(json.contains("suggestions"));
  }

  @Test
  void testEditDistance() {
    assertEquals(0, AutomationDiagnostics.editDistance("abc", "abc"));
    assertEquals(1, AutomationDiagnostics.editDistance("abc", "ab"));
    assertEquals(1, AutomationDiagnostics.editDistance("abc", "abd"));
    assertEquals(3, AutomationDiagnostics.editDistance("abc", "xyz"));
  }

  @Test
  void testReset() {
    diagnostics.recordSuccess("get", "HP Sep.temp");
    diagnostics.recordFailure("get", "bad", AutomationDiagnostics.ErrorCategory.UNIT_NOT_FOUND, "good");
    assertEquals(2, diagnostics.getOperationCount());
    assertFalse(diagnostics.getLearnedCorrections().isEmpty());

    diagnostics.reset();
    assertEquals(0, diagnostics.getOperationCount());
    assertTrue(diagnostics.getLearnedCorrections().isEmpty());
  }

  @Test
  void testProcessAutomationSafeGetWithGoodAddress() {
    ProcessSystem process = buildTestProcess();
    process.run();
    ProcessAutomation auto = process.getAutomation();

    String result = auto.getVariableValueSafe("HP Sep.temperature", "C");
    assertNotNull(result);
    assertTrue(result.contains("success"));
    assertTrue(result.contains("value"));
  }

  @Test
  void testProcessAutomationSafeGetWithBadUnitName() {
    ProcessSystem process = buildTestProcess();
    process.run();
    ProcessAutomation auto = process.getAutomation();

    String result = auto.getVariableValueSafe("hp sep.temperature", "C");
    assertNotNull(result);
    // Should either auto-correct or return diagnostic
    assertTrue(result.contains("auto_corrected") || result.contains("UNIT_NOT_FOUND") || result.contains("success"));
  }

  /** A read may use a corrected name, but the reply has both names. */
  @Test
  void safeGetReportsACorrectedUnitName() {
    ProcessSystem process = buildTestProcess();
    process.run();
    ProcessAutomation auto = process.getAutomation();

    JsonObject reply = JsonParser.parseString(auto.getVariableValueSafe("hp separator.temperature", "C"))
        .getAsJsonObject();
    assertEquals("auto_corrected", reply.get("status").getAsString());
    assertEquals("hp separator.temperature", reply.get("originalAddress").getAsString());
    assertEquals("HP Sep.temperature", reply.get("correctedAddress").getAsString());
    assertEquals(auto.getVariableValue("HP Sep.temperature", "C"), reply.get("value").getAsDouble(), 1e-9);
  }

  /** An unknown name gives an error with suggestions in every accessor, and changes nothing. */
  @Test
  void otherEquipmentIsNeverReadOrSet() {
    ProcessSystem process = buildTestProcess();
    process.run();
    ProcessAutomation auto = process.getAutomation();
    double before = auto.getVariableValue("Compressor.outletPressure", "bara");

    for (String unit : new String[] {"LP Sep", "Compressor B", "Compresor"}) {
      IllegalArgumentException readError = assertThrows(IllegalArgumentException.class,
          () -> auto.getVariableValue(unit + ".pressure", "bara"), unit);
      assertTrue(readError.getMessage().contains("Did you mean"), readError.getMessage());
      assertThrows(IllegalArgumentException.class, () -> auto.setVariableValue(unit + ".outletPressure", 70.0, "bara"),
          unit);
      assertThrows(IllegalArgumentException.class, () -> auto.getVariableList(unit), unit);
      JsonObject reply = JsonParser.parseString(auto.setVariableValueSafe(unit + ".outletPressure", 70.0, "bara"))
          .getAsJsonObject();
      assertFalse(reply.has("status"), reply.toString());
      assertEquals("UNIT_NOT_FOUND", reply.get("category").getAsString());
      assertFalse(reply.has("autoCorrection"), reply.toString());
      assertTrue(reply.getAsJsonArray("suggestions").size() > 0);
    }
    JsonObject typo = JsonParser.parseString(auto.setVariableValueSafe("Compresor.outletPressure", 70.0, "bara"))
        .getAsJsonObject();
    assertEquals("Compressor.outletPressure", typo.getAsJsonArray("suggestions").get(0).getAsString());
    assertTrue(typo.get("remediation").getAsString().startsWith("Nothing was changed."));
    assertEquals(before, auto.getVariableValue("Compressor.outletPressure", "bara"), 0.0);
    assertFalse(auto.isDirty());
  }

  /** An optimizer trial with an unknown unit is not feasible and lists the refused setpoint. */
  @Test
  void trialWithUnknownUnitIsNotFeasible() {
    ProcessSystem process = buildTestProcess();
    process.run();
    ProcessAutomation auto = process.getAutomation();
    JsonObject trial = JsonParser
        .parseString(auto.evaluate(Collections.singletonMap("Compressor B.outletPressure", 70.0), "bara",
            Arrays.asList("Compressor B.power"), "kW", 5, 1e-3))
        .getAsJsonObject();
    assertFalse(trial.get("feasible").getAsBoolean(), trial.toString());
    assertTrue(trial.getAsJsonObject("setpointsRejected").has("Compressor B.outletPressure"));
    assertTrue(trial.getAsJsonObject("readbackErrors").has("Compressor B.power"));
    assertEquals(100.0, auto.getVariableValue("Compressor.outletPressure", "bara"), 1e-9);
  }

  /** Area names follow the same rules as unit names. */
  @Test
  void areaNamesAreNotSwapped() {
    ProcessModel plant = new ProcessModel();
    plant.add("Train A", buildTestProcess());
    plant.add("Inlet area", buildTestProcess());
    plant.run();
    ProcessAutomation auto = new ProcessAutomation(plant);
    assertEquals(100.0, auto.getVariableValue("train a::compressor.outletPressure", "bara"), 1e-9);
    assertThrows(IllegalArgumentException.class,
        () -> auto.setVariableValue("Train B::Compressor.outletPressure", 70.0, "bara"));
    JsonObject reply = JsonParser.parseString(auto.getVariableValueSafe("Inlet aria::Compresor.outletPressure", "bara"))
        .getAsJsonObject();
    assertEquals("Inlet area::Compressor.outletPressure", reply.get("correctedAddress").getAsString());
    assertFalse(auto.getVariableValueSafe("Train B::Compressor.outletPressure", "bara").contains("correctedAddress"));
    assertEquals("Inlet area::Compressor.power",
        auto.validateAddress("Inlet area::Compresor.power").getAutoCorrection());
  }

  @Test
  void testProcessAutomationFindUnitFuzzy() {
    ProcessSystem process = buildTestProcess();
    process.run();
    ProcessAutomation auto = process.getAutomation();

    // Exact name should work
    double temp = auto.getVariableValue("HP Sep.temperature", "C");
    assertTrue(!Double.isNaN(temp));

    // Differences in case are accepted
    double temp2 = auto.getVariableValue("hp sep.temperature", "C");
    assertEquals(temp, temp2, 0.01);
  }

  @Test
  void testProcessAutomationSafeSetWithBoundsWarning() {
    ProcessSystem process = buildTestProcess();
    process.run();
    ProcessAutomation auto = process.getAutomation();

    // Set a reasonable value
    String result = auto.setVariableValueSafe("Compressor.outletPressure", 100.0, "bara");
    assertNotNull(result);
    assertTrue(result.contains("success") || result.contains("auto_corrected"));
  }

  @Test
  void testDiagnosticsAccessibleFromAutomation() {
    ProcessSystem process = buildTestProcess();
    ProcessAutomation auto = process.getAutomation();
    assertNotNull(auto.getDiagnostics());
  }

  /**
   * Builds a simple test process with a feed, separator, and compressor.
   */
  private ProcessSystem buildTestProcess() {
    SystemSrkEos fluid = new SystemSrkEos(273.15 + 25.0, 50.0);
    fluid.addComponent("methane", 0.85);
    fluid.addComponent("ethane", 0.10);
    fluid.addComponent("propane", 0.05);
    fluid.setMixingRule("classic");

    Stream feed = new Stream("Feed Gas", fluid);
    feed.setFlowRate(100.0, "kg/hr");

    Separator sep = new Separator("HP Sep", feed);
    Compressor comp = new Compressor("Compressor", sep.getGasOutStream());
    comp.setOutletPressure(100.0, "bara");

    ProcessSystem process = new ProcessSystem();
    process.add(feed);
    process.add(sep);
    process.add(comp);
    return process;
  }
}
