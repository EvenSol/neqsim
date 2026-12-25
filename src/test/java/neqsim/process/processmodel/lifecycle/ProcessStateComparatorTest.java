package neqsim.process.processmodel.lifecycle;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertTrue;
import java.util.Collections;
import org.junit.jupiter.api.Test;
import com.google.gson.JsonArray;
import com.google.gson.JsonObject;
import com.google.gson.JsonParser;
import neqsim.process.equipment.compressor.Compressor;
import neqsim.process.equipment.heatexchanger.Cooler;
import neqsim.process.equipment.stream.Stream;
import neqsim.process.processmodel.ProcessModel;
import neqsim.process.processmodel.ProcessSystem;
import neqsim.thermo.system.SystemInterface;
import neqsim.thermo.system.SystemSrkEos;

/**
 * Tests for the comparison of saved process and model states. The cases are invented.
 *
 * @author ESOL
 * @version 1.0
 */
class ProcessStateComparatorTest {

  /**
   * Builds and runs a feed and a compressor, with an optional cooler.
   *
   * @param outletPressure compressor outlet pressure in bara
   * @param withCooler true to add a cooler after the compressor
   * @return solved process
   */
  private static ProcessSystem compression(double outletPressure, boolean withCooler) {
    SystemInterface gas = new SystemSrkEos(300.0, 5.0);
    gas.addComponent("methane", 0.9);
    gas.addComponent("ethane", 0.1);
    gas.setMixingRule("classic");
    Stream feed = new Stream("feed", gas);
    feed.setFlowRate(1.0e5, "kg/hr");
    Compressor compressor = new Compressor("K1", feed);
    compressor.setOutletPressure(outletPressure);
    ProcessSystem process = new ProcessSystem();
    process.add(feed);
    process.add(compressor);
    if (withCooler) {
      Cooler cooler = new Cooler("E1", compressor.getOutletStream());
      cooler.setOutTemperature(300.0);
      process.add(cooler);
    }
    process.run();
    return process;
  }

  /**
   * Saves the state of the compression case as a JSON object that a test can edit.
   *
   * @return saved state
   */
  private static JsonObject savedState() {
    return JsonParser.parseString(ProcessSystemState.fromProcessSystem(compression(20.0, false)).toJson())
        .getAsJsonObject();
  }

  /**
   * Compares two states given as JSON.
   *
   * @param oldState baseline state
   * @param newState updated state
   * @return differences
   */
  private static ProcessModelState.ModelDiff compare(JsonObject oldState, JsonObject newState) {
    return ProcessSystemState.compare(ProcessSystemState.fromJson(oldState.toString()),
        ProcessSystemState.fromJson(newState.toString()));
  }

  /**
   * Gets one unit of a saved state.
   *
   * @param state saved state
   * @param index position of the unit
   * @return saved unit
   */
  private static JsonObject unit(JsonObject state, int index) {
    return state.getAsJsonArray("equipmentStates").get(index).getAsJsonObject();
  }

  /**
   * Gets the saved numbers of the compressor.
   *
   * @param state saved state
   * @return numeric properties
   */
  private static JsonObject compressorNumbers(JsonObject state) {
    return unit(state, 1).getAsJsonObject("numericProperties");
  }

  /**
   * Solving the same case twice must not look like a change.
   */
  @Test
  void twoRunsOfTheSameCaseGiveNoChange() {
    ProcessModelState.ModelDiff diff = ProcessSystemState.compare(
        ProcessSystemState.fromProcessSystem(compression(20.0, true)),
        ProcessSystemState.fromProcessSystem(compression(20.0, true)));
    assertFalse(diff.hasChanges(), diff.getModifiedParameters().toString());
  }

  /**
   * A new outlet pressure is reported for the compressor only, and only once.
   */
  @Test
  void changedPressureIsReportedOnceWithUnit() {
    ProcessModelState.ModelDiff diff = ProcessSystemState.compare(
        ProcessSystemState.fromProcessSystem(compression(20.0, false)),
        ProcessSystemState.fromProcessSystem(compression(25.0, false)));
    assertEquals("20.0 -> 25.0 bara", diff.getModifiedParameters().get("K1.outletPressure"));
    assertTrue(diff.getModifiedParameters().containsKey("K1.power"));
    assertEquals(diff.getChanges().size(), diff.getModifiedParameters().size());
    for (StateChange change : diff.getChanges()) {
      assertEquals("K1", change.getUnitName(), "the feed did not change: " + change);
    }
  }

  /**
   * A relative difference of 1e-8 is noise, and 1e-5 is a change.
   */
  @Test
  void toleranceSeparatesSolverNoiseFromChange() {
    JsonObject base = savedState();
    JsonObject noise = base.deepCopy();
    double power = compressorNumbers(base).get("power").getAsDouble();
    compressorNumbers(noise).addProperty("power", power * (1.0 + 1.0e-8));
    assertFalse(compare(base, noise).hasChanges());

    compressorNumbers(noise).addProperty("power", power * (1.0 + 1.0e-5));
    assertEquals(Collections.singleton("K1.power"), compare(base, noise).getModifiedParameters().keySet());
  }

  /**
   * A change in a trace component must not disappear in the absolute tolerance.
   */
  @Test
  void traceComponentChangeIsReported() {
    JsonObject base = savedState();
    unit(base, 0).getAsJsonObject("fluidState").getAsJsonObject("composition").addProperty("mercury", 1.0e-11);
    JsonObject changed = base.deepCopy();
    unit(changed, 0).getAsJsonObject("fluidState").getAsJsonObject("composition").addProperty("mercury", 5.0e-11);
    assertEquals(Collections.singleton("feed.composition.mercury"),
        compare(base, changed).getModifiedParameters().keySet());
  }

  /**
   * Values that are not finite must be reported, and two NaN are equal.
   */
  @Test
  void nanAndInfinityAreCompared() {
    JsonObject base = savedState();
    JsonObject broken = base.deepCopy();
    compressorNumbers(broken).addProperty("power", "NaN");
    assertFalse(compare(broken, broken).hasChanges());
    assertTrue(compare(base, broken).getModifiedParameters().get("K1.power").endsWith("-> NaN W"));
    compressorNumbers(broken).addProperty("power", "Infinity");
    assertTrue(compare(base, broken).hasChanges());
  }

  /**
   * A new equipment type and a value that is no longer saved are changes.
   */
  @Test
  void typeAndMissingValuesAreReported() {
    JsonObject base = savedState();
    JsonObject changed = base.deepCopy();
    unit(changed, 1).addProperty("type", "Expander");
    compressorNumbers(changed).remove("speed");
    ProcessModelState.ModelDiff diff = compare(base, changed);
    assertEquals("Compressor -> Expander", diff.getModifiedParameters().get("K1.type"));
    assertTrue(diff.getModifiedParameters().get("K1.speed").endsWith("-> (not saved) rpm"));
    assertEquals(2, diff.getChanges().size());
  }

  /**
   * Remaining errors of the recycle solver are not process values.
   */
  @Test
  void recycleResidualsAreNotReported() {
    JsonObject base = savedState();
    JsonObject changed = base.deepCopy();
    compressorNumbers(base).addProperty("errorFlow", 1.0e-4);
    compressorNumbers(changed).addProperty("errorFlow", 3.0e-4);
    assertFalse(compare(base, changed).hasChanges());
  }

  /**
   * Units that share a name must not hide each other.
   */
  @Test
  void unitsWithTheSameNameAreAllCompared() {
    JsonObject base = savedState();
    base.getAsJsonArray("equipmentStates").add(unit(base, 1).deepCopy());
    JsonObject changed = base.deepCopy();
    unit(changed, 2).getAsJsonObject("numericProperties").addProperty("outletPressure", 30.0);
    assertEquals("20.0 -> 30.0 bara", compare(base, changed).getModifiedParameters().get("K1#2.outletPressure"));
    assertEquals(Collections.singletonList("K1#2"), compare(base, savedState()).getRemovedEquipment());
  }

  /**
   * States with missing parts are compared without an exception.
   */
  @Test
  void incompleteStatesDoNotFail() {
    JsonObject base = savedState();
    JsonObject sparse = new JsonObject();
    sparse.add("equipmentStates", new JsonArray());
    ProcessModelState.ModelDiff diff = compare(sparse, base);
    assertEquals(2, diff.getAddedEquipment().size());

    JsonObject withoutDetails = JsonParser
        .parseString("{\"equipmentStates\":[null,{\"numericProperties\":null,\"stringProperties\":null}],"
            + "\"streamStates\":null}").getAsJsonObject();
    assertFalse(compare(withoutDetails, withoutDetails).hasChanges());
  }

  /**
   * A model reports changes inside each area, and whole areas that were added or removed.
   */
  @Test
  void modelReportsValuesUnitsAndAreas() {
    ProcessModel oldPlant = new ProcessModel();
    oldPlant.add("export", compression(20.0, false));
    oldPlant.add("injection", compression(20.0, false));
    ProcessModel newPlant = new ProcessModel();
    newPlant.add("export", compression(40.0, true));
    newPlant.add("injection", compression(20.0, false));
    newPlant.add("fuel", compression(20.0, false));

    ProcessModelState oldState = ProcessModelState.fromProcessModel(oldPlant);
    ProcessModelState newState = ProcessModelState.fromProcessModel(newPlant);
    ProcessModelState.ModelDiff diff = ProcessModelState.compare(oldState, newState);
    assertEquals("20.0 -> 40.0 bara", diff.getModifiedParameters().get("export::K1.outletPressure"));
    assertTrue(diff.getAddedEquipment().contains("export::E1"));
    assertTrue(diff.getAddedEquipment().contains("fuel"));
    assertEquals(2, diff.getAddedEquipment().size());
    for (StateChange change : diff.getChanges()) {
      assertEquals("export", change.getArea());
    }
    assertEquals(Collections.singletonList("fuel"), ProcessModelState.compare(newState, oldState).getRemovedEquipment()
        .stream().filter(name -> !name.contains("::")).toList());
    assertFalse(ProcessModelState.compare(oldState, ProcessModelState.fromJson(oldState.toJson())).hasChanges());
  }
}
