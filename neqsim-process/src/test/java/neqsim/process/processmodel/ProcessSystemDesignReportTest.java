package neqsim.process.processmodel;

import static org.junit.jupiter.api.Assertions.assertDoesNotThrow;
import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertTrue;
import org.junit.jupiter.api.Test;
import com.google.gson.JsonArray;
import com.google.gson.JsonElement;
import com.google.gson.JsonObject;
import com.google.gson.JsonParser;
import neqsim.process.equipment.capacity.CapacityConstraint;
import neqsim.process.equipment.capacity.CapacityConstraint.ConstraintSource;
import neqsim.process.equipment.capacity.CapacityConstraint.ConstraintType;
import neqsim.process.equipment.compressor.Compressor;
import neqsim.process.equipment.heatexchanger.Cooler;
import neqsim.process.equipment.stream.Stream;
import neqsim.process.operations.OperationalEvidencePackage;
import neqsim.process.operations.envelope.OperationalMargin;
import neqsim.thermo.system.SystemSrkEos;

/** Tests robust process-level design reporting across equipment initialization states. */
class ProcessSystemDesignReportTest {

  /** Exercises every capacity report with the same unset, operating-only and minimum-only constraint. */
  @Test
  void reportsDistinguishUnsetDesignAndApplicableLimits() {
    SystemSrkEos fluid = new SystemSrkEos(298.15, 10.0);
    fluid.addComponent("methane", 1.0);
    Cooler cooler = new Cooler("cooler", new Stream("feed", fluid));
    CapacityConstraint limit = new CapacityConstraint("outlet limit", "C", ConstraintType.HARD).setCurrentValue(10.0);
    cooler.addCapacityConstraint(limit);
    ProcessSystem process = new ProcessSystem("cooling");
    process.add(cooler);

    assertUnsetDesignAndApplicableLimits(process, limit);

    limit.setOperatingLimit(30.0, ConstraintSource.USER_RULE, "operating procedure");
    JsonObject operating = findConstraint(snapshotConstraints(process), "outlet limit");
    assertFalse(operating.has("design"));
    assertEquals(30.0, operating.get("applicableLimit").getAsDouble(), 0.0);
    assertEquals("CONFIGURED_OPERATING", operating.get("applicableLimitRole").getAsString());
    limit.clearOperatingLimit();

    limit.setMinValue(5.0);
    JsonObject minimum = findConstraint(snapshotConstraints(process), "outlet limit");
    assertEquals(5.0, minimum.get("design").getAsDouble(), 0.0);
    assertEquals(5.0, minimum.get("applicableLimit").getAsDouble(), 0.0);
  }

  /**
   * Checks unavailable fields without discarding the constraint row.
   *
   * @param process cooling process with an unset constraint
   * @param limit constraint used by all reporting paths
   */
  private static void assertUnsetDesignAndApplicableLimits(ProcessSystem process, CapacityConstraint limit) {
    JsonObject snapshot = findConstraint(snapshotConstraints(process), limit.getName());
    assertFalse(snapshot.has("design"), snapshot::toString);
    assertFalse(snapshot.has("applicableLimit"), snapshot::toString);
    JsonObject designReport = JsonParser.parseString(process.getDesignReportJson()).getAsJsonObject();
    JsonObject designCapacity = designReport.getAsJsonArray("equipment").get(0).getAsJsonObject()
        .getAsJsonObject("capacityConstraints");
    JsonObject design = findConstraint(designCapacity.getAsJsonArray("constraints"), limit.getName());
    assertFalse(design.has("designValue"), design::toString);
    assertFalse(design.has("applicableLimit"), design::toString);
    JsonObject evidenceReport = OperationalEvidencePackage.buildCapacityReport(process);
    JsonObject evidence = findConstraint(
        evidenceReport.getAsJsonArray("equipmentConstraints").get(0).getAsJsonObject().getAsJsonArray("constraints"),
        limit.getName());
    assertFalse(evidence.has("designValue"), evidence::toString);
    assertFalse(evidence.has("applicableLimit"), evidence::toString);
    JsonObject margin = OperationalMargin.fromConstraint("cooler", limit).toJsonObject();
    assertFalse(margin.has("designValue"), margin::toString);
    assertFalse(margin.has("limitValue"), margin::toString);
  }

  /**
   * Returns the cooling equipment's snapshot rows.
   *
   * @param process cooling process
   * @return constraint rows
   */
  private static JsonArray snapshotConstraints(ProcessSystem process) {
    return JsonParser.parseString(process.getUtilizationSnapshotJson()).getAsJsonObject().getAsJsonArray("units").get(0)
        .getAsJsonObject().getAsJsonArray("constraints");
  }

  /**
   * Finds a row by name rather than relying on default constraint ordering.
   *
   * @param rows report constraint rows
   * @param name constraint name
   * @return matching row
   */
  private static JsonObject findConstraint(JsonArray rows, String name) {
    for (JsonElement row : rows) {
      JsonObject entry = row.getAsJsonObject();
      if (name.equals(entry.get("name").getAsString())) {
        return entry;
      }
    }
    throw new AssertionError("Constraint missing from report: " + name);
  }

  @Test
  void unrunAutoSizeableEquipmentDoesNotAbortCompleteDesignReport() {
    SystemSrkEos fluid = new SystemSrkEos(298.15, 10.0);
    fluid.addComponent("methane", 1.0);
    Stream feed = new Stream("feed", fluid);
    Compressor compressor = new Compressor("unrun compressor", feed);
    compressor.setOutletPressure(30.0, "bara");
    ProcessSystem process = new ProcessSystem("unrun process");
    process.add(feed);
    process.add(compressor);

    String report = assertDoesNotThrow(process::getDesignReportJson);

    assertTrue(report.contains("unrun compressor"));
    assertTrue(report.contains("\"sizingDataAvailable\": false"));
  }
}
