package neqsim.process.processmodel.lifecycle;

import java.io.Serializable;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;
import java.util.TreeSet;
import neqsim.process.processmodel.lifecycle.ProcessModelState.ModelDiff;
import neqsim.process.processmodel.lifecycle.ProcessSystemState.EquipmentState;
import neqsim.process.processmodel.lifecycle.ProcessSystemState.FluidState;
import neqsim.process.processmodel.lifecycle.ProcessSystemState.StreamState;

/**
 * Finds the differences between two saved states of the same process.
 *
 * <p>
 * Units are matched by name. A unit that is only in one state is added or removed; a renamed unit is therefore one
 * removed and one added. For a unit in both states, everything the state holds is first collected in one flat table
 * (property name to value), and the two tables are then compared row by row. The flat table also removes duplicates: a
 * stream is saved both as equipment and as a stream, but each of its values is reported once.
 * </p>
 *
 * <p>
 * Numbers are equal when they differ by less than a relative 1e-6 or a small absolute limit, so that the last digits of
 * an iterative solution are not reported as a design change.
 * </p>
 *
 * @author ESOL
 * @version 1.0
 */
final class ProcessStateComparator {
  /** Largest relative difference that counts as solver noise. */
  private static final double RELATIVE_TOLERANCE = 1.0e-6;

  /** Absolute limit for temperatures, pressures, flows, levels and other values of ordinary size. */
  private static final double ABSOLUTE_TOLERANCE = 1.0e-9;

  /**
   * Absolute limit for power and duty in watt. These are differences between large enthalpy flows, so a duty of zero is
   * seldom exactly zero.
   */
  private static final double ENERGY_TOLERANCE_WATT = 1.0e-3;

  /** Absolute limit for mole fractions, low enough to keep changes in trace components such as mercury. */
  private static final double MOLE_FRACTION_TOLERANCE = 1.0e-15;

  /** Prefix of the rows that hold mole fractions. */
  private static final String COMPOSITION_PREFIX = "composition.";

  /** Units of measurement of the saved numeric properties. Properties without an entry are reported without a unit. */
  private static final Map<String, String> MEASUREMENT_UNITS = createMeasurementUnits();

  /** Remaining errors of the recycle solver. They describe the last iteration, not the process. */
  private static final Set<String> SOLVER_RESIDUALS = Set.of("errorFlow", "errorTemperature", "errorPressure");

  /** Utility class, not instantiated. */
  private ProcessStateComparator() {
  }

  /**
   * Adds the differences between two states of one process to a diff.
   *
   * @param area area name used in the reported names, or null for a single process
   * @param oldState baseline state, or null when nothing was saved
   * @param newState updated state, or null when nothing was saved
   * @param diff diff that receives the differences
   */
  static void compare(String area, ProcessSystemState oldState, ProcessSystemState newState, ModelDiff diff) {
    Map<String, EquipmentState> oldUnits = unitsByName(oldState);
    Map<String, EquipmentState> newUnits = unitsByName(newState);
    Map<String, StreamState> oldStreams = streamsByName(oldState);
    Map<String, StreamState> newStreams = streamsByName(newState);

    // A stream that is not among the units is still an item of its own.
    Set<String> oldNames = namesInOrder(oldUnits, oldStreams);
    Set<String> newNames = namesInOrder(newUnits, newStreams);
    for (String name : oldNames) {
      if (!newNames.contains(name)) {
        diff.getRemovedEquipment().add(qualifiedName(area, name));
      }
    }
    for (String name : newNames) {
      if (!oldNames.contains(name)) {
        diff.getAddedEquipment().add(qualifiedName(area, name));
        continue;
      }
      compareTables(area, name, propertyTable(oldUnits.get(name), oldStreams.get(name)),
          propertyTable(newUnits.get(name), newStreams.get(name)), diff);
    }
  }

  /**
   * Joins an area and a unit name in the same way as the automation addresses.
   *
   * @param area area name, or null for a single process
   * @param name unit name
   * @return {@code area::name}, or only the name when there is no area
   */
  static String qualifiedName(String area, String name) {
    return area == null ? name : area + "::" + name;
  }

  /**
   * Compares the property tables of one unit and records each row that differs.
   *
   * @param area area name, or null for a single process
   * @param unitName name of the unit
   * @param oldTable properties in the old state
   * @param newTable properties in the new state
   * @param diff diff that receives the differences
   */
  private static void compareTables(String area, String unitName, Map<String, Serializable> oldTable,
      Map<String, Serializable> newTable, ModelDiff diff) {
    Set<String> properties = new TreeSet<>(oldTable.keySet());
    properties.addAll(newTable.keySet());
    for (String property : properties) {
      Serializable oldValue = oldTable.get(property);
      Serializable newValue = newTable.get(property);
      if (!sameValue(property, oldValue, newValue)) {
        String unit = MEASUREMENT_UNITS.getOrDefault(property, "");
        if (property.startsWith(COMPOSITION_PREFIX)) {
          unit = "mole fraction";
        }
        diff.addChange(new StateChange(area, unitName, property, oldValue, newValue, unit));
      }
    }
  }

  /**
   * Checks whether two saved values are the same within the tolerance.
   *
   * @param property property name, which decides the absolute tolerance
   * @param oldValue old value, or null when it was not saved
   * @param newValue new value, or null when it was not saved
   * @return true when there is no real difference
   */
  private static boolean sameValue(String property, Serializable oldValue, Serializable newValue) {
    if (!(oldValue instanceof Double) || !(newValue instanceof Double)) {
      return oldValue == null ? newValue == null : oldValue.equals(newValue);
    }
    double oldNumber = (Double) oldValue;
    double newNumber = (Double) newValue;
    if (Double.compare(oldNumber, newNumber) == 0) {
      return true; // also two NaN or two equal infinities, which the subtraction below cannot handle
    }
    if (!Double.isFinite(oldNumber) || !Double.isFinite(newNumber)) {
      return false;
    }
    double largest = Math.max(Math.abs(oldNumber), Math.abs(newNumber));
    return Math.abs(newNumber - oldNumber) <= Math.max(RELATIVE_TOLERANCE * largest, absoluteTolerance(property));
  }

  /**
   * Gets the absolute tolerance of a property.
   *
   * @param property property name
   * @return largest absolute difference that counts as solver noise
   */
  private static double absoluteTolerance(String property) {
    if (property.startsWith(COMPOSITION_PREFIX)) {
      return MOLE_FRACTION_TOLERANCE;
    }
    return "power".equals(property) || "duty".equals(property) ? ENERGY_TOLERANCE_WATT : ABSOLUTE_TOLERANCE;
  }

  /**
   * Collects everything that is saved for one unit in a flat table.
   *
   * <p>
   * The equipment properties go in first. Values from the fluid and the stream state only fill rows that are still
   * empty, because for a stream they repeat the same numbers.
   * </p>
   *
   * @param unit saved equipment state, or null
   * @param stream saved stream state with the same name, or null
   * @return property name to value
   */
  private static Map<String, Serializable> propertyTable(EquipmentState unit, StreamState stream) {
    Map<String, Serializable> table = new TreeMap<>();
    if (unit != null) {
      putIfSaved(table, "type", unit.getType());
      putAll(table, "", unit.getNumericProperties());
      putAll(table, "", unit.getStringProperties());
      table.keySet().removeAll(SOLVER_RESIDUALS);
      addFluid(table, unit.getFluidState());
    }
    if (stream != null) {
      table.putIfAbsent("temperature", stream.getTemperature());
      table.putIfAbsent("pressure", stream.getPressure());
      table.putIfAbsent("molarFlowRate", stream.getMolarFlowRate());
      putAll(table, COMPOSITION_PREFIX, stream.getComposition());
    }
    return table;
  }

  /**
   * Adds the fluid of a unit to its table.
   *
   * @param table table that receives the values
   * @param fluid saved fluid, or null when the unit has none
   */
  private static void addFluid(Map<String, Serializable> table, FluidState fluid) {
    if (fluid == null) {
      return;
    }
    table.putIfAbsent("temperature", fluid.getTemperature());
    table.putIfAbsent("pressure", fluid.getPressure());
    table.putIfAbsent("numberOfPhases", (double) fluid.getNumberOfPhases());
    putIfSaved(table, "thermoModel", fluid.getThermoModelClass());
    putAll(table, COMPOSITION_PREFIX, fluid.getComposition());
  }

  /**
   * Adds all saved values of a map that are not in the table yet.
   *
   * @param table table that receives the values
   * @param prefix text in front of each name
   * @param values saved values, or null
   */
  private static void putAll(Map<String, Serializable> table, String prefix,
      Map<String, ? extends Serializable> values) {
    if (values != null) {
      for (Map.Entry<String, ? extends Serializable> entry : values.entrySet()) {
        putIfSaved(table, prefix + entry.getKey(), entry.getValue());
      }
    }
  }

  /**
   * Adds one value unless it is missing or already in the table.
   *
   * @param table table that receives the value
   * @param property property name
   * @param value saved value, or null
   */
  private static void putIfSaved(Map<String, Serializable> table, String property, Serializable value) {
    if (value != null) {
      table.putIfAbsent(property, value);
    }
  }

  /**
   * Indexes the units of a state by name and keeps their order.
   *
   * <p>
   * Units that share a name get a running number, such as {@code cooler#2}, so that none of them is skipped.
   * </p>
   *
   * @param state saved state, or null
   * @return units by name
   */
  private static Map<String, EquipmentState> unitsByName(ProcessSystemState state) {
    List<EquipmentState> units = state == null ? null : state.getEquipmentStates();
    Map<String, EquipmentState> byName = new LinkedHashMap<>();
    if (units == null) {
      return byName;
    }
    for (EquipmentState unit : units) {
      if (unit == null) {
        continue;
      }
      String name = unit.getName() == null ? "(unnamed)" : unit.getName();
      String key = name;
      for (int number = 2; byName.containsKey(key); number++) {
        key = name + "#" + number;
      }
      byName.put(key, unit);
    }
    return byName;
  }

  /**
   * Gets the stream states of a process.
   *
   * @param state saved state, or null
   * @return stream states by name, empty when there are none
   */
  private static Map<String, StreamState> streamsByName(ProcessSystemState state) {
    Map<String, StreamState> streams = state == null ? null : state.getStreamStates();
    return streams == null ? Collections.<String, StreamState>emptyMap() : streams;
  }

  /**
   * Lists the names of units and streams, units first.
   *
   * @param units units by name
   * @param streams streams by name
   * @return names in the order of the process
   */
  private static Set<String> namesInOrder(Map<String, EquipmentState> units, Map<String, StreamState> streams) {
    Set<String> names = new LinkedHashSet<>(units.keySet());
    names.addAll(streams.keySet());
    return names;
  }

  /**
   * Creates the table with units of measurement, as given by {@link EquipmentState} when it saves the values.
   *
   * @return property name to unit
   */
  private static Map<String, String> createMeasurementUnits() {
    Map<String, String> units = new TreeMap<>();
    units.put("temperature", "K");
    units.put("outletTemperature", "K");
    units.put("hotOutTemperature", "K");
    units.put("coldOutTemperature", "K");
    units.put("pressure", "bara");
    units.put("outletPressure", "bara");
    units.put("flowRate", "kg/hr");
    units.put("minimumFlow", "kg/hr");
    units.put("molarFlowRate", "mole/sec");
    units.put("power", "W");
    units.put("duty", "W");
    units.put("uAvalue", "W/K");
    units.put("speed", "rpm");
    units.put("percentValveOpening", "%");
    units.put("waterLevel", "m");
    return units;
  }
}
