package neqsim.process.operations;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.Comparator;
import java.util.HashSet;
import java.util.List;
import java.util.Locale;
import java.util.Set;
import com.google.gson.JsonArray;
import com.google.gson.JsonElement;
import com.google.gson.JsonObject;

/**
 * Checked valve movements of a water-hammer study.
 *
 * <p>
 * Every event is a straight ramp between two valve openings. The JSON schedule is read once, before the transient
 * starts, so that a missing duration or a misspelled name is refused instead of being simulated as a sudden closure.
 * The events are kept in time order. At any time the event that started last decides the opening, and the valve keeps
 * the end opening of an event until the next one starts.
 * </p>
 *
 * @author Even Solbraa
 * @version 1.0
 */
final class WaterHammerValveEvents {
  /** Names that change the calculation, and descriptive names that do not need a warning. */
  private static final Set<String> KNOWN_NAMES = Collections.unmodifiableSet(new HashSet<String>(Arrays.asList("type",
      "startTime_s", "time_s", "duration_s", "startOpening", "startOpeningFraction", "endOpening", "endOpeningFraction",
      "name", "tag", "description", "comment", "source", "sourceReference")));
  /** Smallest difference in opening that is reported as a jump. */
  private static final double OPENING_TOLERANCE = 1.0e-6;

  private final double initialOpening;
  private final List<ValveEvent> events = new ArrayList<ValveEvent>();

  /**
   * Reads and checks a schedule.
   *
   * @param schedule JSON events; may be empty
   * @param initialOpening valve opening before the first event, 0 to 1
   * @param warnings list that receives a warning for unknown names and for sudden jumps in the opening
   * @throws IllegalArgumentException if an event is not usable
   */
  WaterHammerValveEvents(JsonArray schedule, double initialOpening, List<String> warnings) {
    this.initialOpening = initialOpening;
    List<ValveEvent> parsed = new ArrayList<ValveEvent>();
    for (int i = 0; i < schedule.size(); i++) {
      parsed.add(new ValveEvent(schedule.get(i), i + 1, warnings));
    }
    // The sort is stable: of two events with the same start time, the one listed last decides.
    parsed.sort(Comparator.comparingDouble(event -> event.startTime));
    for (ValveEvent event : parsed) {
      event.connectTo(getOpening(event.startTime), warnings);
      events.add(event);
    }
  }

  /**
   * Tells whether an event has started.
   *
   * @param time time in seconds
   * @return true if at least one event has started
   */
  boolean hasStarted(double time) {
    return !events.isEmpty() && time >= events.get(0).startTime;
  }

  /**
   * Gets the commanded valve opening.
   *
   * @param time time in seconds
   * @return opening, 0 to 1
   */
  double getOpening(double time) {
    double opening = initialOpening;
    for (ValveEvent event : events) {
      if (time < event.startTime) {
        break;
      }
      opening = event.getOpening(time);
    }
    return opening;
  }

  /**
   * Gets the time when the last movement is finished.
   *
   * @return time in seconds, zero for an empty schedule
   */
  double getEndTime() {
    double endTime = 0.0;
    for (ValveEvent event : events) {
      endTime = Math.max(endTime, event.startTime + event.duration);
    }
    return endTime;
  }

  /**
   * Gets the duration of the shortest closing movement. The shortest one decides if the closure is fast, because it
   * gives the largest surge.
   *
   * @return duration in seconds, or positive infinity when no event closes the valve
   */
  double getShortestClosureDuration() {
    double shortest = Double.POSITIVE_INFINITY;
    for (ValveEvent event : events) {
      if (event.endOpening < event.startOpening) {
        shortest = Math.min(shortest, event.duration);
      }
    }
    return shortest;
  }

  /**
   * One ramp between two openings.
   */
  private static final class ValveEvent {
    private final int number;
    private final double startTime;
    private final double duration;
    private final double endOpening;
    /** NaN until {@link #connectTo(double, List)} when the input does not give it. */
    private double startOpening;

    /**
     * Reads one event.
     *
     * @param element JSON event
     * @param number position in the input, counted from one, for messages
     * @param warnings list that receives a warning for unknown names
     * @throws IllegalArgumentException if a value is missing or not usable
     */
    ValveEvent(JsonElement element, int number, List<String> warnings) {
      if (!element.isJsonObject()) {
        throw new IllegalArgumentException("Valve event " + number + " must be a JSON object");
      }
      JsonObject event = element.getAsJsonObject();
      this.number = number;
      String type = event.has("type") ? event.get("type").getAsString().toUpperCase(Locale.ROOT) : "VALVE_CLOSURE";
      if (!type.contains("VALVE")) {
        throw new IllegalArgumentException("Unsupported acoustic event: " + type);
      }
      String unknownNames = findUnknownNames(event);
      startTime = readTime(event, 0.0, unknownNames, "startTime_s", "time_s");
      duration = readTime(event, Double.NaN, unknownNames, "duration_s");
      startOpening = readOpening(event, Double.NaN, "startOpening", "startOpeningFraction");
      endOpening = readOpening(event, type.contains("OPEN") ? 1.0 : 0.0, "endOpening", "endOpeningFraction");
      if (!unknownNames.isEmpty()) {
        warnings.add("Valve event " + number + " has names that are not used: " + unknownNames + ".");
      }
    }

    /**
     * Connects the event to the opening that the valve has when the event starts.
     *
     * @param openingBefore opening just before the event
     * @param warnings list that receives a warning when the given start opening makes the valve jump
     */
    void connectTo(double openingBefore, List<String> warnings) {
      if (Double.isNaN(startOpening)) {
        startOpening = openingBefore;
      } else if (Math.abs(startOpening - openingBefore) > OPENING_TOLERANCE) {
        warnings.add("Valve event " + number + " starts at opening " + startOpening + ", but the valve is at "
            + openingBefore + " at that time. The sudden jump is part of the calculated surge.");
      }
    }

    /**
     * Gets the opening during or after the event.
     *
     * @param time time in seconds, not before the start time
     * @return opening, 0 to 1
     */
    double getOpening(double time) {
      if (time >= startTime + duration) {
        return endOpening;
      }
      return startOpening + (time - startTime) / duration * (endOpening - startOpening);
    }

    /**
     * Lists the names in an event that are neither input nor description.
     *
     * @param event JSON event
     * @return comma-separated names, empty when all names are known
     */
    private static String findUnknownNames(JsonObject event) {
      List<String> unknown = new ArrayList<String>();
      for (String name : event.keySet()) {
        if (!KNOWN_NAMES.contains(name)) {
          unknown.add(name);
        }
      }
      return String.join(", ", unknown);
    }

    /**
     * Reads a time that must be finite and zero or more.
     *
     * @param event JSON event
     * @param defaultValue value when no name is present; NaN makes the value required
     * @param unknownNames unknown names in the event, for the message
     * @param names accepted names; the first one is used in messages
     * @return time in seconds
     * @throws IllegalArgumentException if the time is missing, negative or not finite
     */
    private double readTime(JsonObject event, double defaultValue, String unknownNames, String... names) {
      double value = readNumber(event, defaultValue, names);
      if (!Double.isFinite(value) || value < 0.0) {
        throw new IllegalArgumentException("Valve event " + number + " needs " + names[0]
            + " in seconds, zero or more. Use duration_s 0 for a sudden movement."
            + (unknownNames.isEmpty() ? "" : " Names that are not known: " + unknownNames + "."));
      }
      return value;
    }

    /**
     * Reads a valve opening.
     *
     * @param event JSON event
     * @param defaultValue value when no name is present
     * @param names accepted names; the first one is used in messages
     * @return opening from 0 to 1, or the default value
     * @throws IllegalArgumentException if a given opening is outside 0 to 1
     */
    private double readOpening(JsonObject event, double defaultValue, String... names) {
      double value = readNumber(event, defaultValue, names);
      boolean given = Double.compare(value, defaultValue) != 0;
      if (given && !(value >= 0.0 && value <= 1.0)) {
        throw new IllegalArgumentException(
            "Valve event " + number + " needs " + names[0] + " as a fraction from 0 to 1, not " + value);
      }
      return value;
    }

    /**
     * Reads the first name that is present.
     *
     * @param event JSON event
     * @param defaultValue value when no name is present
     * @param names accepted names
     * @return number or the default value
     */
    private static double readNumber(JsonObject event, double defaultValue, String... names) {
      for (String name : names) {
        if (event.has(name) && !event.get(name).isJsonNull()) {
          return event.get(name).getAsDouble();
        }
      }
      return defaultValue;
    }
  }
}
