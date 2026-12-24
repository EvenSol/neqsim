package neqsim.mcp.runners;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertNotNull;
import static org.junit.jupiter.api.Assertions.assertTrue;
import org.junit.jupiter.api.Test;
import com.google.gson.JsonArray;
import com.google.gson.JsonObject;
import com.google.gson.JsonParser;

/**
 * Tests for {@link DynamicRunner}.
 *
 * <p>
 * Covers the runDynamic JSON \u2192 transient simulation path used by the MCP server, with focus on the
 * depressurization / blowdown scenario that previously NPE'd inside {@code Separator.runTransient} because
 * {@code gasOutStream} was null.
 * </p>
 *
 * @author Even Solbraa
 * @version 1.0
 */
class DynamicRunnerTest {

  /** Gas-only inventory must fill the vessel from the first sample. */
  @Test
  void drySeparatorMaintainsPressure() {
    String json = "{\"fluid\":{\"model\":\"SRK\",\"pressure\":30,\"temperature\":303.15,"
        + "\"components\":{\"methane\":0.95,\"ethane\":0.05}},\"process\":["
        + "{\"type\":\"Stream\",\"name\":\"feed\",\"properties\":{\"flowRate\":[100000,\"kg/hr\"]}},"
        + "{\"type\":\"Separator\",\"name\":\"KO\",\"inlet\":\"feed\","
        + "\"properties\":{\"internalDiameter\":2,\"separatorLength\":5}}]}";
    JsonObject input = new JsonObject();
    input.addProperty("processJson", json);
    input.addProperty("duration_seconds", 1);
    input.addProperty("timeStep_seconds", 0.5);
    JsonObject result = JsonParser.parseString(DynamicRunner.run(input.toString())).getAsJsonObject();
    assertEquals("success", result.get("status").getAsString(), result::toString);
    JsonObject data = result.getAsJsonObject("data");
    assertTrue(data.getAsJsonObject("dynamicCapabilities").has("KO"));
    JsonObject tags = data.getAsJsonObject("transmitters");
    assertEquals(0, tags.getAsJsonObject("LT-KO").getAsJsonArray("values").get(0).getAsDouble(), 1e-9);
    assertEquals(30, tags.getAsJsonObject("PT-KO").getAsJsonArray("values").get(1).getAsDouble(), 0.1);
    assertEquals("passed", result.getAsJsonObject("qualityGate").get("verdict").getAsString());
  }

  /** A sustained limit is distinct from touching the bound on half the steps. */
  @Test
  void checksDeclaredControllerBounds() {
    JsonObject data = JsonParser
        .parseString("{\"controlPhilosophy\":{\"loops\":["
            + "{\"tag\":\"LIC\",\"minOutput\":10,\"maxOutput\":80}]},\"controllerOutput\":{\"LIC\":[null,80,60]}}")
        .getAsJsonObject();
    JsonArray warnings = new JsonArray();
    DynamicRunner.checkControllerLimits(data, warnings);
    assertEquals(0, warnings.size());
    data.getAsJsonObject("controllerOutput").getAsJsonArray("LIC").add(80);
    DynamicRunner.checkControllerLimits(data, warnings);
    assertEquals(1, warnings.size());
  }

  /** Malformed JSON and a valid non-object document both retain the public parse-error code. */
  @Test
  void invalidRequestsReturnParseErrors() {
    for (String input : new String[] {"{", "[]", "null"}) {
      JsonObject result = JsonParser.parseString(DynamicRunner.run(input)).getAsJsonObject();
      assertEquals("error", result.get("status").getAsString());
      assertEquals("JSON_PARSE_ERROR",
          result.getAsJsonArray("errors").get(0).getAsJsonObject().get("code").getAsString());
    }
  }

  /**
   * Minimal methane / n-decane separator with continuous feed, dynamically time-stepped. This is the canonical happy
   * path \u2014 the MCP server's runDynamic tool must succeed end-to-end.
   */
  @Test
  void testRun_methaneDecaneSeparatorTransient() {
    String processJson = "{" + "\"fluid\": {\"model\": \"SRK\", \"temperature\": 298.15, \"pressure\": 50.0,"
        + "  \"mixingRule\": \"classic\"," + "  \"components\": {\"methane\": 0.9, \"nC10\": 0.1}}," + "\"process\": ["
        + "  {\"type\": \"Stream\", \"name\": \"feed\"," + "   \"properties\": {\"flowRate\": [1000.0, \"kg/hr\"]}},"
        + "  {\"type\": \"Separator\", \"name\": \"HP Sep\", \"inlet\": \"feed\"}" + "]}";

    JsonObject input = new JsonObject();
    input.addProperty("processJson", processJson);
    input.addProperty("duration_seconds", 5.0);
    input.addProperty("timeStep_seconds", 1.0);

    String result = DynamicRunner.run(input.toString());
    JsonObject root = JsonParser.parseString(result).getAsJsonObject();

    assertEquals("success", root.get("status").getAsString(),
        "runDynamic must succeed for a wired separator: " + result);
    assertTrue(root.has("apiVersion"));
    assertTrue(root.has("tool"));
    assertTrue(root.has("validation"));
    assertTrue(root.has("qualityGate"));
    assertTrue(root.has("warnings"));
    assertTrue(root.getAsJsonObject("provenance").has("benchmarkTrustLevel"));
    JsonObject data = root.getAsJsonObject("data");
    assertNotNull(data);
    assertTrue(data.has("transmitters"));
    JsonObject transmitters = data.getAsJsonObject("transmitters");
    assertTrue(transmitters.has("PT-HP Sep"),
        "Pressure transmitter must be auto-instrumented on the separator gas outlet");
  }

  /**
   * A registered process definition is reusable by the dynamic runner without resending the full JSON. This is the same
   * principal-scoped model handle accepted by {@code runProcess}.
   */
  @Test
  void testRun_registeredModelHandle() {
    ModelRegistry.resetForTests();
    try {
      String processJson = "{" + "\"fluid\": {\"model\": \"SRK\", \"temperature\": 298.15, \"pressure\": 50.0,"
          + "  \"mixingRule\": \"classic\"," + "  \"components\": {\"methane\": 0.9, \"nC10\": 0.1}},"
          + "\"process\": [" + "  {\"type\": \"Stream\", \"name\": \"feed\","
          + "   \"properties\": {\"flowRate\": [1000.0, \"kg/hr\"]}},"
          + "  {\"type\": \"Separator\", \"name\": \"HP Sep\", \"inlet\": \"feed\"}" + "]}";

      JsonObject registration = new JsonObject();
      registration.addProperty("action", "register");
      registration.add("processJson", JsonParser.parseString(processJson));
      JsonObject registered = JsonParser.parseString(ModelRegistry.run(registration.toString())).getAsJsonObject();
      assertEquals("success", registered.get("status").getAsString(), registered.toString());

      JsonObject input = new JsonObject();
      input.addProperty("processJson", registered.get("modelId").getAsString());
      input.addProperty("duration_seconds", 2.0);
      input.addProperty("timeStep_seconds", 1.0);

      JsonObject result = JsonParser.parseString(DynamicRunner.run(input.toString())).getAsJsonObject();
      assertEquals("success", result.get("status").getAsString(), result.toString());
      assertEquals(2, result.getAsJsonObject("data").get("totalSteps").getAsInt());
      assertTrue(result.getAsJsonObject("data").getAsJsonObject("transmitters").has("PT-HP Sep"));
    } finally {
      ModelRegistry.resetForTests();
    }
  }

  /**
   * Regression for the gasOutStream NPE: a separator without an inlet must not produce a raw NullPointerException. The
   * runner must surface a clear, actionable diagnostic instead.
   */
  @Test
  void testRun_orphanSeparatorGivesClearError() {
    // Separator declared with no 'inlet' \u2014 previously NPE'd at the first time step.
    String processJson = "{" + "\"fluid\": {\"model\": \"SRK\", \"temperature\": 298.15, \"pressure\": 50.0,"
        + "  \"mixingRule\": \"classic\"," + "  \"components\": {\"methane\": 0.9, \"nC10\": 0.1}}," + "\"process\": ["
        + "  {\"type\": \"Separator\", \"name\": \"OrphanSep\"}" + "]}";

    JsonObject input = new JsonObject();
    input.addProperty("processJson", processJson);
    input.addProperty("duration_seconds", 2.0);
    input.addProperty("timeStep_seconds", 1.0);

    String result = DynamicRunner.run(input.toString());
    JsonObject root = JsonParser.parseString(result).getAsJsonObject();

    // The build may already error out at steady state; either way the response must NOT be
    // a raw NPE \u2014 it must be a structured error JSON the MCP client can parse.
    assertEquals("error", root.get("status").getAsString(), result);
    assertTrue(root.has("apiVersion"));
    assertTrue(root.has("validation"));
    assertTrue(root.has("qualityGate"));
    String body = result.toLowerCase();
    assertTrue(!body.contains("nullpointerexception"), "Response must not leak a raw NullPointerException: " + result);
  }

  /**
   * Verifies that compact multi-area process JSON advances every native process-area clock transactionally.
   */
  @Test
  void testRun_multiAreaProcessModelTransient() {
    JsonObject input = new JsonObject();
    input.addProperty("processJson", multiAreaProcessJson());
    input.addProperty("duration_seconds", 2.0);
    input.addProperty("timeStep_seconds", 1.0);

    JsonObject result = JsonParser.parseString(DynamicRunner.run(input.toString())).getAsJsonObject();
    assertEquals("success", result.get("status").getAsString(), result.toString());
    JsonObject data = result.getAsJsonObject("data");
    assertTrue(data.get("multiArea").getAsBoolean());
    assertEquals(2, data.get("areaCount").getAsInt());
    assertEquals(2, data.get("totalSteps").getAsInt());
    assertEquals(3, data.getAsJsonObject("areaTime_seconds").getAsJsonArray("separation").size());
    assertEquals(2.0, data.getAsJsonObject("areaTime_seconds").getAsJsonArray("compression").get(2).getAsDouble(),
        1.0e-12);
    assertTrue(data.getAsJsonObject("dynamicCapabilities").getAsJsonObject("separation").has("Sep"));
  }

  /**
   * Verifies that a registered persistent model handle retains the same multi-area dynamic behavior as inline JSON.
   */
  @Test
  void testRun_registeredMultiAreaModelHandle() {
    ModelRegistry.resetForTests();
    try {
      JsonObject registration = new JsonObject();
      registration.addProperty("action", "register");
      registration.add("processJson", JsonParser.parseString(multiAreaProcessJson()));
      JsonObject registered = JsonParser.parseString(ModelRegistry.run(registration.toString())).getAsJsonObject();
      assertEquals("success", registered.get("status").getAsString(), registered.toString());

      JsonObject input = new JsonObject();
      input.addProperty("processJson", registered.get("modelId").getAsString());
      input.addProperty("duration_seconds", 1.0);
      input.addProperty("timeStep_seconds", 1.0);

      JsonObject result = JsonParser.parseString(DynamicRunner.run(input.toString())).getAsJsonObject();
      assertEquals("success", result.get("status").getAsString(), result.toString());
      assertTrue(result.getAsJsonObject("data").get("multiArea").getAsBoolean());
      assertEquals(2, result.getAsJsonObject("data").get("areaCount").getAsInt());
    } finally {
      ModelRegistry.resetForTests();
    }
  }

  /**
   * Verifies that options without area-qualified semantics fail closed instead of being silently ignored.
   */
  @Test
  void testRun_multiAreaRejectsUnsupportedToolOptions() {
    JsonObject input = new JsonObject();
    input.addProperty("processJson", multiAreaProcessJson());
    input.addProperty("duration_seconds", 1.0);
    input.addProperty("timeStep_seconds", 1.0);
    input.add("events", new JsonArray());

    JsonObject result = JsonParser.parseString(DynamicRunner.run(input.toString())).getAsJsonObject();
    assertEquals("error", result.get("status").getAsString(), result.toString());
    assertTrue(result.toString().contains("UNSUPPORTED_MULTI_AREA_DYNAMIC_OPTION"), result.toString());
  }

  /**
   * Builds a compact two-area definition with deliberately repeated equipment types and distinct names.
   *
   * @return multi-area process JSON
   */
  private static String multiAreaProcessJson() {
    String fluid = "\"fluid\":{\"model\":\"SRK\",\"temperature\":298.15,\"pressure\":50.0,"
        + "\"components\":{\"methane\":0.9,\"ethane\":0.1}}";
    String separation = "{" + fluid + ",\"process\":[" + "{\"type\":\"Stream\",\"name\":\"sepFeed\","
        + "\"properties\":{\"flowRate\":[10000.0,\"kg/hr\"]}},"
        + "{\"type\":\"Separator\",\"name\":\"Sep\",\"inlet\":\"sepFeed\"}]}";
    String compression = "{" + fluid + ",\"process\":[" + "{\"type\":\"Stream\",\"name\":\"compFeed\","
        + "\"properties\":{\"flowRate\":[8000.0,\"kg/hr\"]}},"
        + "{\"type\":\"Separator\",\"name\":\"KO Drum\",\"inlet\":\"compFeed\"}]}";
    return "{\"areas\":{\"separation\":" + separation + ",\"compression\":" + compression + "}}";
  }

  /**
   * Builds a request where a high feed pressure closes the inlet valve and opens a blowdown valve.
   *
   * @param processInlet stream to the process valve
   * @param blowdownInlet stream to the blowdown valve
   * @param blowdownSplit split factor to the blowdown branch at the start
   * @param blowdownProperties properties of the blowdown valve
   * @return the parsed reply
   */
  private static JsonObject runBlowdown(String processInlet, String blowdownInlet, double blowdownSplit,
      String blowdownProperties) {
    String json = "{'duration_seconds':300,'timeStep_seconds':1,'boundarySchedule':{'stream':'feed',"
        + "'time_seconds':[0,10,20,300],'pressure_bara':[60,60,66,66]},'processJson':{'fluid':{'model':'SRK',"
        + "'temperature':300,'pressure':60,'mixingRule':'classic','components':{'methane':1}},'process':["
        + "{'type':'Stream','name':'feed','properties':{'flowRate':[20000,'kg/hr']}},"
        + "{'type':'ESDValve','name':'XV','inlet':'feed','properties':{'strokeTime':5,'outletPressure':58}},"
        + "{'type':'Separator','name':'V','inlet':'XV.outlet','properties':{'internalDiameter':1.5,'separatorLength':5}},"
        + "{'type':'Splitter','name':'SP','inlet':'V.gasOut','properties':{'splitFactors':[" + (1.0 - blowdownSplit)
        + "," + blowdownSplit + "]}},{'type':'ThrottlingValve','name':'PV','inlet':'" + processInlet
        + "','properties':{'outletPressure':30}},{'type':'BlowdownValve','name':'BDV','inlet':'" + blowdownInlet
        + "','properties':{" + blowdownProperties + "}}],"
        + "'highPressureTrip':{'stream':'feed','setpoint_bara':63,'esdValve':'XV','blowdownValve':'BDV'},"
        + "'controlPhilosophy':{'recordEquipment':['V']}}}";
    return JsonParser.parseString(DynamicRunner.run(json.replace('\'', '"'))).getAsJsonObject();
  }

  /**
   * Reads the vessel pressure from the reply.
   *
   * @param result dynamic reply
   * @param second sample time in seconds
   * @return pressure in bara
   */
  private static double vesselPressure(JsonObject result, int second) {
    return result.getAsJsonObject("data").getAsJsonObject("transmitters").getAsJsonObject("PT-V")
        .getAsJsonArray("values").get(second).getAsDouble();
  }

  /** A blowdown valve that starts closed empties the vessel, and the reply has the flow to the flare. */
  @Test
  void blowdownFromClosedValveReportsFlow() {
    String properties = "'outletPressure':1.5,'cv':60,'openingTime':2";
    JsonObject closed = runBlowdown("SP.split0", "SP.split1", 0.0, properties);
    JsonObject seeded = runBlowdown("SP.split0", "SP.split1", 0.01, properties);
    assertEquals(vesselPressure(seeded, 60), vesselPressure(closed, 60), 0.02 * vesselPressure(seeded, 60));
    assertEquals(1.5, vesselPressure(closed, 300), 0.05);

    JsonObject trip = closed.getAsJsonObject("data").getAsJsonObject("highPressureTrip");
    JsonArray flows = trip.getAsJsonArray("blowdownFlow_kg_h");
    assertEquals(301, flows.size());
    assertEquals(0.0, flows.get(15).getAsDouble(), 0.0);
    double mass = 0.0;
    double peak = 0.0;
    for (int i = 1; i < flows.size(); i++) {
      mass += flows.get(i).getAsDouble() / 3600.0;
      peak = Math.max(peak, flows.get(i).getAsDouble());
    }
    assertEquals(peak, trip.get("blowdownPeakFlow_kg_h").getAsDouble(), 1e-6);
    assertEquals(mass, trip.get("blowdownMass_kg").getAsDouble(), 1e-6);
    assertTrue(peak > 50000.0 && mass > 250.0, trip::toString);
    assertTrue(!closed.get("warnings").toString().contains("BDV"), () -> closed.get("warnings").toString());
  }

  /** An open blowdown valve that cannot empty the vessel gives a warning and not a passed quality gate. */
  @Test
  void blowdownWithoutFlowIsReported() {
    JsonObject noCapacity = runBlowdown("SP.split0", "SP.split1", 0.0, "'outletPressure':1.5,'cv':0,'openingTime':2");
    assertTrue(noCapacity.get("warnings").toString().contains("BDV: open with no flow at 16.0 s"),
        noCapacity::toString);
    assertEquals("warning", noCapacity.getAsJsonObject("qualityGate").get("verdict").getAsString());

    JsonObject noBackPressure = runBlowdown("SP.split0", "SP.split1", 0.0, "'cv':60,'openingTime':2");
    assertTrue(noBackPressure.get("warnings").toString().contains("BDV: opened, but its outlet pressure"),
        noBackPressure::toString);
    assertEquals("warning", noBackPressure.getAsJsonObject("qualityGate").get("verdict").getAsString());
  }

  /** Two valves on one stream overwrite each other's flow, so the run must stop with advice. */
  @Test
  void valvesOnTheSameStreamAreRefused() {
    JsonObject result = runBlowdown("V.gasOut", "V.gasOut", 0.0, "'outletPressure':1.5,'cv':60");
    assertEquals("error", result.get("status").getAsString());
    JsonObject error = result.getAsJsonArray("errors").get(0).getAsJsonObject();
    assertEquals("SHARED_VALVE_INLET", error.get("code").getAsString());
    assertTrue(error.get("message").getAsString().contains("'PV' and 'BDV'"), error::toString);
    assertTrue(error.get("remediation").getAsString().contains("Splitter"), error::toString);
  }
}
