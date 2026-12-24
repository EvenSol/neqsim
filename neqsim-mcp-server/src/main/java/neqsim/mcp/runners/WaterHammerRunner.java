package neqsim.mcp.runners;

import com.google.gson.Gson;
import com.google.gson.GsonBuilder;
import com.google.gson.JsonObject;
import com.google.gson.JsonParser;
import neqsim.mcp.model.ApiEnvelope;
import neqsim.process.operations.WaterHammerStudy;

/**
 * MCP runner for water-hammer and liquid-hammer screening studies.
 *
 * <p>
 * The runner delegates to {@link WaterHammerStudy} so command-line, Java, notebook, and MCP clients use the same
 * route/tag/event normalization and transient calculation logic.
 * </p>
 *
 * @author Even Solbraa
 * @version 1.0
 */
public final class WaterHammerRunner {
  private static final Gson GSON = new GsonBuilder().setPrettyPrinting().serializeSpecialFloatingPointValues().create();

  /**
   * Private constructor for utility class.
   */
  private WaterHammerRunner() {
  }

  /**
   * Runs a water-hammer study from JSON. A completed study with warnings gets the quality gate {@code warning}, so that
   * a simulation that stops too early or a liquid that would boil is not reported as passed.
   *
   * @param waterHammerJson JSON input with fluid, pipe or STID route, tag data, and event schedule
   * @return JSON result with surge metrics, envelopes, validation, and warnings
   */
  public static String run(String waterHammerJson) {
    String studyResult = WaterHammerStudy.run(waterHammerJson);
    JsonObject result = JsonParser.parseString(studyResult).getAsJsonObject();
    boolean completed = "success".equals(result.get("status").getAsString());
    if (!completed || result.getAsJsonArray("warnings").isEmpty()) {
      return studyResult;
    }
    result.add("qualityGate",
        ApiEnvelope.qualityGate("warning", "Water-hammer study completed with warnings; read them first", true));
    return GSON.toJson(result);
  }
}
