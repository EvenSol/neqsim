package neqsim.process.operations;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertTrue;

import com.google.gson.JsonArray;
import com.google.gson.JsonObject;
import com.google.gson.JsonParser;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Paths;
import org.junit.jupiter.api.Test;

/**
 * Tests how {@link WaterHammerStudy} reads the valve schedule, sets the simulated time and warns about boiling.
 *
 * <p>
 * The oil line is an invented case with a wave round trip of 11.4 s and a design pressure of 50 bara.
 * </p>
 */
class WaterHammerStudyTest {

  /** Without a simulation time the study must run past a late closure and find the peak above design pressure. */
  @Test
  void lateClosureIsSimulatedWhenNoTimeIsGiven() {
    JsonObject result = runSuccessfully(oilLine(event(50.0, 1.0)));
    JsonObject key = result.getAsJsonObject("keyResults");
    JsonObject validation = result.getAsJsonObject("validation");
    assertEquals(51.0 + 3.0 * 2.0 * 6000.0 / 1050.0, number(key, "simulationTime_s"), 1.0e-9);
    assertEquals(51.0, number(key, "lastActionTime_s"), 1.0e-12);
    assertEquals(0.0, finalValveOpening(result), 0.0);
    assertEquals(53.3, number(key, "maxPressure_bara"), 1.0);
    assertTrue(validation.get("designPressureExceeded").getAsBoolean());
    assertTrue(validation.get("simulationCoversActions").getAsBoolean());
  }

  /** The start time of the short form counts too. */
  @Test
  void closureStartShortcutGivesTheSameResultAsTheEvent() {
    JsonObject shortcut = oilLine();
    shortcut.addProperty("closureStart_s", 50.0);
    shortcut.addProperty("closureTime_s", 1.0);
    double peak = maxPressure(runSuccessfully(shortcut));
    assertEquals(maxPressure(runSuccessfully(oilLine(event(50.0, 1.0)))), peak, 0.0);
    assertTrue(peak > 50.0);
  }

  /** A simulation that ends before the closure, or before the wave is back, must not look complete. */
  @Test
  void tooShortSimulationGivesWarning() {
    double lastEvent = 51.0;
    double roundTrip = 2.0 * 6000.0 / 1050.0;
    for (double time : new double[] {40.0, 55.0, lastEvent + 0.99 * roundTrip}) {
      JsonObject input = oilLine(event(50.0, 1.0));
      input.addProperty("simulationTime_s", time);
      JsonObject result = runSuccessfully(input);
      assertTrue(hasWarning(result, "The simulation stops at"), "time " + time);
      assertFalse(result.getAsJsonObject("validation").get("simulationCoversActions").getAsBoolean());
    }
    JsonObject input = oilLine(event(50.0, 1.0));
    input.addProperty("simulationTime_s", lastEvent + 1.01 * roundTrip);
    JsonObject result = runSuccessfully(input);
    assertFalse(hasWarning(result, "The simulation stops at"));
    assertEquals(maxPressure(runSuccessfully(oilLine(event(50.0, 1.0)))), maxPressure(result), 0.1);
  }

  /** The step limit can also cut off a late event. */
  @Test
  void stepLimitBeforeTheEventGivesWarning() {
    JsonObject input = oilLine(event(20000.0, 1.0));
    input.getAsJsonObject("pipe").addProperty("numberOfNodes", 21);
    input.addProperty("timeStep_s", 0.01);
    JsonObject result = runSuccessfully(input);
    assertTrue(hasWarning(result, "Simulation was capped"));
    assertTrue(hasWarning(result, "The simulation stops at"));
  }

  /** The same 60 s closure is slow for both ways of giving it. */
  @Test
  void closureRegimeFollowsTheEvents() {
    JsonObject shortcut = oilLine();
    shortcut.addProperty("closureTime_s", 60.0);
    assertEquals("slow_closure", closureRegime(shortcut));
    assertEquals("slow_closure", closureRegime(oilLine(event(0.0, 60.0))));
    assertEquals("fast_closure", closureRegime(oilLine(event(0.0, 1.0))));
    assertEquals("fast_closure", closureRegime(oilLine(event(0.0, 20.0, 1.0, 0.5), event(20.0, 2.0, 0.5, 0.0))));

    JsonObject opening = event(0.0, 1.0, 0.5, 1.0);
    opening.addProperty("type", "VALVE_OPENING");
    JsonObject openingStudy = oilLine(opening);
    openingStudy.addProperty("valveOpening", 0.5);
    assertEquals("no_closure", closureRegime(openingStudy));
    assertEquals("no_closure", closureRegime(oilLine()));
  }

  /**
   * A tabulated valve travel also sets the simulated time and the closure type.
   *
   * @throws IOException if the public example cannot be read
   */
  @Test
  void tabulatedTravelSetsTimeAndClosureType() throws IOException {
    JsonObject input = JsonParser.parseString(new String(
        Files.readAllBytes(Paths.get("src/test/resources/neqsim/process/pipeline/safety-shutdown-valve/input.json")),
        StandardCharsets.UTF_8)).getAsJsonObject();
    input.remove("simulationTime_s");
    JsonObject result = runSuccessfully(input);
    JsonObject key = result.getAsJsonObject("keyResults");
    assertTrue(number(key, "lastActionTime_s") > 0.0);
    assertEquals(number(key, "lastActionTime_s") + 3.0 * number(key, "waveRoundTripTime_s"),
        number(key, "simulationTime_s"), 1.0e-9);
    assertEquals(0.0, finalValveOpening(result), 0.0);
    assertEquals("fast_closure", key.get("closureRegime").getAsString());

    // The same travel in small steps over 100 s is slow, although each step is shorter than a round trip.
    JsonArray times = new JsonArray();
    JsonArray openings = new JsonArray();
    for (int i = 0; i <= 200; i++) {
      times.add(0.5 * i);
      openings.add(1.0 - i / 200.0);
    }
    input.getAsJsonObject("valveBoundary").add("travelTime_s", times);
    input.getAsJsonObject("valveBoundary").add("actualOpeningFraction", openings);
    assertEquals("slow_closure", closureRegime(input));
  }

  /** A missing or negative duration was simulated as a sudden closure. Zero is still allowed when it is given. */
  @Test
  void unusableEventsAreRefused() {
    JsonObject misspelled = event(0.0, 30.0);
    misspelled.remove("duration_s");
    misspelled.addProperty("closureTime_s", 30.0);
    assertRefused(oilLine(misspelled), "closureTime_s");
    assertRefused(oilLine(event(0.0, -5.0)), "duration_s");
    assertRefused(oilLine(event(-1.0, 5.0)), "startTime_s");
    assertRefused(oilLine(event(0.0, 5.0, 100.0, 0.0)), "startOpening");
    JsonObject notAnArray = oilLine();
    notAnArray.add("eventSchedule", event(0.0, 5.0));
    assertRefused(notAnArray, "eventSchedule");

    assertEquals("fast_closure", closureRegime(oilLine(event(0.0, 0.0))));
  }

  /** Names without effect are reported, and descriptions are accepted. */
  @Test
  void unknownNamesGiveWarning() {
    JsonObject event = event(0.0, 30.0);
    event.addProperty("description", "invented");
    assertFalse(hasWarning(runSuccessfully(oilLine(event)), "not used"));
    event.addProperty("endOpenning", 0.2);
    assertTrue(hasWarning(runSuccessfully(oilLine(event)), "endOpenning"));

    JsonObject both = oilLine(event(0.0, 30.0));
    both.addProperty("closureTime_s", 1.0);
    assertTrue(hasWarning(runSuccessfully(both), "closureTime_s"));
  }

  /** Without a start opening the ramp starts at the opening of the valve and stays a straight line. */
  @Test
  void missingStartOpeningGivesStraightRamp() {
    JsonObject event = event(0.0, 60.0);
    event.remove("startOpening");
    assertEquals(maxPressure(runSuccessfully(oilLine(event(0.0, 60.0)))), maxPressure(runSuccessfully(oilLine(event))),
        1.0e-9);
  }

  /** Events work in time order, whatever order they are listed in. */
  @Test
  void eventsAreSortedByTime() {
    JsonObject first = event(0.0, 30.0, 1.0, 0.5);
    JsonObject second = event(40.0, 1.0, 0.5, 0.0);
    JsonObject sorted = runSuccessfully(oilLine(first, second));
    JsonObject reversed = runSuccessfully(oilLine(second, first));
    assertEquals(0.0, finalValveOpening(reversed), 0.0);
    assertEquals(maxPressure(sorted), maxPressure(reversed), 0.0);
  }

  /** A start opening that does not match the valve makes the valve jump, which is reported. */
  @Test
  void jumpInOpeningGivesWarning() {
    assertTrue(hasWarning(runSuccessfully(oilLine(event(0.0, 30.0, 0.5, 0.0))), "sudden jump"));
    assertFalse(hasWarning(runSuccessfully(oilLine(event(0.0, 30.0))), "sudden jump"));
  }

  /** Propane at 20 °C boils at about 8.4 bara. */
  @Test
  void boilingIsReportedForOtherLiquidsThanWater() {
    JsonObject boiling = runSuccessfully(propaneLine(12.5));
    JsonObject validation = boiling.getAsJsonObject("validation");
    assertEquals("FAIL", validation.get("boilingCheck").getAsString());
    assertEquals(8.4, number(validation, "boilingPressure_bara"), 0.2);
    assertTrue(number(validation, "firstBoilingTime_s") > 1.0);
    assertEquals(2000.0, number(validation, "firstBoilingPosition_m"), 1.0e-6);
    assertTrue(hasWarning(boiling, "below the boiling pressure"));

    JsonObject liquid = runSuccessfully(propaneLine(20.0));
    assertEquals("PASS", liquid.getAsJsonObject("validation").get("boilingCheck").getAsString());
    assertEquals(0, liquid.getAsJsonArray("warnings").size());
  }

  /** Pure water is compared with its reference vapor pressure, 0.0234 bara at 20 °C. */
  @Test
  void waterUsesReferenceVaporPressure() {
    JsonObject input = propaneLine(30.0);
    JsonObject components = new JsonObject();
    components.addProperty("water", 1.0);
    input.add("components", components);
    JsonObject validation = runSuccessfully(input).getAsJsonObject("validation");
    assertEquals("PASS", validation.get("boilingCheck").getAsString());
    assertEquals(0.0234, number(validation, "boilingPressure_bara"), 2.0e-4);
  }

  /** A gas cannot boil, and the reply says that the check was not done. */
  @Test
  void gasInletIsNotReportedAsChecked() {
    JsonObject input = propaneLine(20.0);
    JsonObject components = new JsonObject();
    components.addProperty("methane", 1.0);
    input.add("components", components);
    input.getAsJsonObject("flowRate").addProperty("value", 20000.0);
    JsonObject result = runSuccessfully(input);
    assertEquals("NOT_EVALUATED", result.getAsJsonObject("validation").get("boilingCheck").getAsString());
    assertTrue(hasWarning(result, "boiling was not checked"));
  }

  /**
   * Creates the oil line.
   *
   * @param events valve events; without events the input has no schedule
   * @return study input
   */
  private static JsonObject oilLine(JsonObject... events) {
    JsonObject input = JsonParser.parseString("{'components':{'n-hexane':0.15,'n-heptane':0.25,'nC10':0.60},"
        + "'model':'SRK','temperature_C':30,'pressure_bara':30,'flowRate':{'value':600000,'unit':'kg/hr'},"
        + "'designPressure_bara':50,'pipe':{'length_m':6000,'diameter_m':0.3,'wallThickness_m':0.0127,"
        + "'roughness_m':4.5e-5,'elevation_m':0,'numberOfNodes':121,'waveSpeed_m_s':1050}}").getAsJsonObject();
    if (events.length > 0) {
      JsonArray schedule = new JsonArray();
      for (JsonObject event : events) {
        schedule.add(event);
      }
      input.add("eventSchedule", schedule);
    }
    return input;
  }

  /**
   * Creates a propane line at 20 °C with a closure in 1 s.
   *
   * @param pressure inlet pressure in bara
   * @return study input
   */
  private static JsonObject propaneLine(double pressure) {
    JsonObject input = JsonParser.parseString("{'components':{'propane':1.0},'temperature_C':20,"
        + "'flowRate':{'value':200000,'unit':'kg/hr'},'closureTime_s':1,'pipe':{'length_m':2000,'diameter_m':0.3,"
        + "'wallThickness_m':0.0127,'roughness_m':4.5e-5,'numberOfNodes':81,'waveSpeed_m_s':750}}").getAsJsonObject();
    input.addProperty("pressure_bara", pressure);
    return input;
  }

  /**
   * Creates a full closure.
   *
   * @param startTime start time in seconds
   * @param duration duration in seconds
   * @return valve event
   */
  private static JsonObject event(double startTime, double duration) {
    return event(startTime, duration, 1.0, 0.0);
  }

  /**
   * Creates a valve event.
   *
   * @param startTime start time in seconds
   * @param duration duration in seconds
   * @param startOpening opening at the start
   * @param endOpening opening at the end
   * @return valve event
   */
  private static JsonObject event(double startTime, double duration, double startOpening, double endOpening) {
    JsonObject event = new JsonObject();
    event.addProperty("type", "VALVE_CLOSURE");
    event.addProperty("startTime_s", startTime);
    event.addProperty("duration_s", duration);
    event.addProperty("startOpening", startOpening);
    event.addProperty("endOpening", endOpening);
    return event;
  }

  /**
   * Runs a study that must succeed.
   *
   * @param input study input
   * @return study reply
   */
  private static JsonObject runSuccessfully(JsonObject input) {
    JsonObject result = JsonParser.parseString(WaterHammerStudy.run(input.toString())).getAsJsonObject();
    assertEquals("success", result.get("status").getAsString(), result.toString());
    return result;
  }

  /**
   * Checks that a study is refused with a message that names the cause.
   *
   * @param input study input
   * @param cause text that the message must contain
   */
  private static void assertRefused(JsonObject input, String cause) {
    JsonObject result = JsonParser.parseString(WaterHammerStudy.run(input.toString())).getAsJsonObject();
    assertEquals("error", result.get("status").getAsString());
    assertTrue(result.get("message").getAsString().contains(cause), result.toString());
  }

  /**
   * Runs a study and gets the closure type.
   *
   * @param input study input
   * @return closure type
   */
  private static String closureRegime(JsonObject input) {
    if (!input.has("eventSchedule") && !input.has("closureTime_s") && !input.has("valveBoundary")) {
      input.add("eventSchedule", new JsonArray());
    }
    return runSuccessfully(input).getAsJsonObject("keyResults").get("closureRegime").getAsString();
  }

  /**
   * Gets the highest pressure.
   *
   * @param result study reply
   * @return pressure in bara
   */
  private static double maxPressure(JsonObject result) {
    return number(result.getAsJsonObject("keyResults"), "maxPressure_bara");
  }

  /**
   * Gets the valve opening at the end of the simulation.
   *
   * @param result study reply
   * @return opening, 0 to 1
   */
  private static double finalValveOpening(JsonObject result) {
    JsonArray openings = result.getAsJsonObject("timeSeries").getAsJsonArray("valveOpening");
    return openings.get(openings.size() - 1).getAsDouble();
  }

  /**
   * Gets a number.
   *
   * @param object JSON object
   * @param name name of the number
   * @return value
   */
  private static double number(JsonObject object, String name) {
    return object.get(name).getAsDouble();
  }

  /**
   * Looks for a warning.
   *
   * @param result study reply
   * @param text text to look for
   * @return true if a warning contains the text
   */
  private static boolean hasWarning(JsonObject result, String text) {
    return result.getAsJsonArray("warnings").toString().contains(text);
  }
}
