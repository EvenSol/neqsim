package neqsim.mcp.runners;

import java.util.Arrays;
import java.util.Locale;
import com.google.gson.JsonArray;
import com.google.gson.JsonObject;
import neqsim.process.equipment.ProcessEquipmentInterface;
import neqsim.process.equipment.stream.StreamInterface;
import neqsim.process.equipment.valve.ESDValve;
import neqsim.process.equipment.valve.BlowdownValve;
import neqsim.process.processmodel.JsonProcessExporter;
import neqsim.process.processmodel.ProcessSystem;

/**
 * Sampled feed boundary and latching high-pressure trip for a transient process run.
 *
 * @author Even Solbraa
 * @version 1.0
 */
final class DynamicBoundaryScenario {
  /** Flow in kg/hr that counts as no flow. */
  private static final double NO_FLOW_KG_H = 1.0e-9;
  /** Inlet pressure relative to outlet pressure above which an open valve must have flow. */
  private static final double DRIVING_PRESSURE_RATIO = 1.01;

  private StreamInterface feed;
  private double[] times;
  private double[] pressures;
  private double[] flows;
  private StreamInterface sensor;
  private ESDValve valve;
  private BlowdownValve blowdown;
  private final JsonArray blowdownOpening = new JsonArray();
  private final JsonArray blowdownFlow = new JsonArray();
  private double blowdownPeakFlow;
  private double blowdownMass;
  private double previousTime;
  private boolean blowdownOpened;
  private boolean blowdownCanEmptyVessel;
  private String blockedBlowdown;
  private double setpoint;
  private Double tripTime;
  private final JsonArray pressureSeries = new JsonArray();
  private final JsonArray openingSeries = new JsonArray();
  private final JsonArray feedPressures = new JsonArray();
  private final JsonArray feedFlows = new JsonArray();

  /**
   * Resolves scenario references before integrating the first step.
   *
   * @param input dynamic request
   * @param definition process definition containing optional trip configuration
   * @param process initialized flow sheet
   */
  DynamicBoundaryScenario(JsonObject input, JsonObject definition, ProcessSystem process) {
    if (input.has("boundarySchedule")) {
      JsonObject schedule = input.getAsJsonObject("boundarySchedule");
      ProcessEquipmentInterface unit = process.getUnit(schedule.get("stream").getAsString());
      if (!(unit instanceof StreamInterface) || !unit.getInletStreams().isEmpty()) {
        throw new IllegalArgumentException("boundarySchedule.stream must name an independent feed stream");
      }
      feed = (StreamInterface) unit;
      times = numbers(schedule, "time_seconds");
      if (times.length == 0 || times[0] != 0.0) {
        throw new IllegalArgumentException("boundarySchedule.time_seconds must start at zero");
      }
      for (int i = 1; i < times.length; i++) {
        if (times[i] <= times[i - 1]) {
          throw new IllegalArgumentException("boundarySchedule.time_seconds must be strictly increasing");
        }
      }
      pressures = scheduleValues(schedule, "pressure_bara", true);
      flows = scheduleValues(schedule, "massFlow_kg_h", false);
      if (pressures == null && flows == null) {
        throw new IllegalArgumentException("boundarySchedule requires pressure_bara or massFlow_kg_h");
      }
    }
    if (definition.has("highPressureTrip")) {
      JsonObject trip = definition.getAsJsonObject("highPressureTrip");
      sensor = JsonProcessExporter.indexStreams(process).get(trip.get("stream").getAsString());
      ProcessEquipmentInterface target = process.getUnit(trip.get("esdValve").getAsString());
      setpoint = trip.get("setpoint_bara").getAsDouble();
      if (sensor == null || !(target instanceof ESDValve) || !Double.isFinite(setpoint) || setpoint <= 0) {
        throw new IllegalArgumentException("highPressureTrip requires a stream, positive setpoint_bara and ESDValve");
      }
      valve = (ESDValve) target;
      if (trip.has("blowdownValve")) {
        ProcessEquipmentInterface bdv = process.getUnit(trip.get("blowdownValve").getAsString());
        if (!(bdv instanceof BlowdownValve)) {
          throw new IllegalArgumentException("highPressureTrip.blowdownValve must name a BlowdownValve");
        }
        blowdown = (BlowdownValve) bdv;
        blowdownCanEmptyVessel = hasDrivingPressure();
      }
    }
  }

  /**
   * Reads a finite numeric array.
   *
   * @param schedule feed schedule
   * @param key array field
   * @return validated values
   */
  private static double[] numbers(JsonObject schedule, String key) {
    JsonArray array = schedule.getAsJsonArray(key);
    double[] values = new double[array.size()];
    for (int i = 0; i < values.length; i++) {
      values[i] = array.get(i).getAsDouble();
      if (!Double.isFinite(values[i])) {
        throw new IllegalArgumentException("Non-finite boundarySchedule." + key);
      }
    }
    return values;
  }

  /**
   * Checks an optional value series against the schedule time grid.
   *
   * @param schedule schedule object
   * @param key array field
   * @param positive whether zero is excluded
   * @return validated values or null for an unspecified boundary
   */
  private double[] scheduleValues(JsonObject schedule, String key, boolean positive) {
    if (!schedule.has(key)) {
      return null;
    }
    double[] values = numbers(schedule, key);
    if (values.length != times.length) {
      throw new IllegalArgumentException("boundarySchedule." + key + " must match time_seconds");
    }
    for (double value : values) {
      if (value < 0 || (positive && value == 0)) {
        throw new IllegalArgumentException("Invalid boundarySchedule." + key);
      }
    }
    return values;
  }

  /**
   * Interpolates the boundary at a sample time and holds the final value.
   *
   * @param values time-aligned boundary values
   * @param time sample time in seconds
   * @return scheduled value
   */
  private double interpolate(double[] values, double time) {
    int index = Arrays.binarySearch(times, time);
    if (index >= 0) {
      return values[index];
    }
    int upper = -index - 1;
    if (upper == times.length) {
      return values[upper - 1];
    }
    double fraction = (time - times[upper - 1]) / (times[upper] - times[upper - 1]);
    return values[upper - 1] + fraction * (values[upper] - values[upper - 1]);
  }

  /**
   * Applies the next boundary and samples the trip after each accepted interval, including time zero.
   *
   * @param time sample time in seconds
   */
  void sample(double time) {
    if (feed != null) {
      if (pressures != null) {
        feed.setPressure(interpolate(pressures, time), "bara");
        feedPressures.add(feed.getPressure("bara"));
      }
      if (flows != null) {
        feed.setFlowRate(interpolate(flows, time), "kg/hr");
        feedFlows.add(feed.getFlowRate("kg/hr"));
      }
    }
    if (valve != null) {
      double pressure = sensor.getPressure("bara");
      if (!Double.isFinite(pressure)) {
        throw new IllegalStateException("Non-finite high-pressure trip measurement");
      }
      if (tripTime == null && pressure >= setpoint) {
        tripTime = time;
        valve.trip();
        if (blowdown != null) {
          blowdown.activate();
        }
      }
      if (blowdown != null) {
        recordBlowdown(time);
      }
      pressureSeries.add(pressure);
      openingSeries.add(valve.getPercentValveOpening());
    }
  }

  /**
   * Records opening and flow of the blowdown valve, and adds up the mass sent to the flare.
   *
   * <p>
   * The flow is the one calculated for the step that ends at the sample time, so flow times step length is the mass of
   * that step. The steady-state flow at time zero is recorded but not counted.
   * </p>
   *
   * @param time sample time in seconds
   */
  private void recordBlowdown(double time) {
    double opening = blowdown.getPercentValveOpening();
    double flow = blowdown.getOutletStream().getFlowRate("kg/hr");
    blowdownOpening.add(opening);
    blowdownFlow.add(flow);
    if (time > previousTime) {
      blowdownPeakFlow = Math.max(blowdownPeakFlow, flow);
      blowdownMass += flow * (time - previousTime) / 3600.0;
    }
    previousTime = time;
    if (opening <= 0.0) {
      return;
    }
    blowdownOpened = true;
    if (blockedBlowdown == null && flow <= NO_FLOW_KG_H && hasDrivingPressure()) {
      blockedBlowdown = String.format(Locale.ROOT,
          "open with no flow at %s s, with %.4g bara before and %.4g bara after the valve. "
              + "The vessel is not emptied through it. Check cv and the inlet connection",
          time, blowdown.getInletStream().getPressure("bara"), blowdown.getOutletStream().getPressure("bara"));
    }
  }

  /**
   * Checks whether the pressure before the blowdown valve is clearly above the pressure after it.
   *
   * @return true when an open valve must have flow
   */
  private boolean hasDrivingPressure() {
    return blowdown.getInletStream().getPressure("bara") > DRIVING_PRESSURE_RATIO
        * blowdown.getOutletStream().getPressure("bara");
  }

  /**
   * Reports a blowdown valve that opened without emptying anything, because valve travel alone does not prove flow.
   *
   * @param warnings review findings of the dynamic run
   */
  void addWarnings(JsonArray warnings) {
    if (blockedBlowdown != null) {
      warnings.add(blowdown.getName() + ": " + blockedBlowdown);
    } else if (blowdownOpened && !blowdownCanEmptyVessel) {
      warnings.add(blowdown.getName() + ": opened, but its outlet pressure was not below the vessel pressure at "
          + "the start, so it cannot empty the vessel. Set outletPressure and cv on the blowdown valve itself, "
          + "not on a valve after it");
    }
  }

  /**
   * Records the applied forcing and actual final-element travel alongside the simulation time grid.
   *
   * @param data dynamic result
   */
  void addResults(JsonObject data) {
    if (feed != null) {
      JsonObject boundary = new JsonObject();
      boundary.addProperty("stream", feed.getName());
      if (pressures != null) {
        boundary.add("pressure_bara", feedPressures);
      }
      if (flows != null) {
        boundary.add("massFlow_kg_h", feedFlows);
      }
      data.add("boundarySchedule", boundary);
    }
    if (valve != null) {
      JsonObject trip = new JsonObject();
      trip.addProperty("setpoint_bara", setpoint);
      trip.addProperty("esdValve", valve.getName());
      trip.addProperty("demanded", tripTime != null);
      trip.addProperty("tripTime_seconds", tripTime);
      trip.add("pressure_bara", pressureSeries);
      trip.add("opening_percent", openingSeries);
      if (blowdown != null) {
        trip.addProperty("blowdownValve", blowdown.getName());
        trip.add("blowdownOpening_percent", blowdownOpening);
        trip.add("blowdownFlow_kg_h", blowdownFlow);
        trip.addProperty("blowdownPeakFlow_kg_h", blowdownPeakFlow);
        trip.addProperty("blowdownMass_kg", blowdownMass);
      }
      data.add("highPressureTrip", trip);
    }
  }
}
