package neqsim.mcp.runners;

import java.util.LinkedHashSet;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.function.Function;
import neqsim.process.equipment.ProcessEquipmentInterface;
import neqsim.process.equipment.stream.StreamInterface;
import neqsim.process.equipment.util.StreamTransition;
import neqsim.process.processmodel.ProcessModel;
import neqsim.process.processmodel.ProcessSystem;
import neqsim.thermo.mixingrule.MixingRuleTypeInterface;
import neqsim.thermo.system.SystemInterface;

/**
 * Names the equation of state and the mixing rule that a process was calculated with.
 *
 * <p>
 * The names are read from the fluids of the built process, not from the input JSON. The input does not always tell: an
 * E300 file brings its own equation of state, named fluids can use different models, and defaults are chosen while the
 * fluid is built.
 * </p>
 */
final class FluidModelSummary {
  /** Text for a process that could not be built, or that has no stream with a fluid. */
  static final String UNKNOWN = "unknown";

  /** Names used in the input JSON, by the model name of the fluid. Other models keep the name of the fluid. */
  private static final Map<String, String> INPUT_NAMES = Map.of("SRK-EOS", "SRK", "PR-EOS", "PR", "PR-LK-EoS", "PR_LK",
      "CPAs-SRK-EOS-statoil", "CPA", "GERG2008-EOS", "GERG2008", "PCSAFT-EOS", "PCSAFT", "UMR-PRU-MC-EoS", "UMRPRU");

  /** Utility class. */
  private FluidModelSummary() {
  }

  /**
   * Names the thermodynamic models of a process.
   *
   * @param process built process, or null
   * @return one name, or several separated by a comma
   */
  static String models(ProcessSystem process) {
    return join(collect(process, FluidModelSummary::modelOf));
  }

  /**
   * Names the thermodynamic models of all areas.
   *
   * @param plant built process model
   * @return one name, or several separated by a comma
   */
  static String models(ProcessModel plant) {
    return join(collect(plant, FluidModelSummary::modelOf));
  }

  /**
   * Names the mixing rules of a process.
   *
   * @param process built process, or null
   * @return one name, or several separated by a comma
   */
  static String mixingRules(ProcessSystem process) {
    return join(collect(process, FluidModelSummary::mixingRuleOf));
  }

  /**
   * Names the mixing rules of all areas.
   *
   * @param plant built process model
   * @return one name, or several separated by a comma
   */
  static String mixingRules(ProcessModel plant) {
    return join(collect(plant, FluidModelSummary::mixingRuleOf));
  }

  private static Set<String> collect(ProcessModel plant, Function<SystemInterface, String> property) {
    Set<String> names = new LinkedHashSet<>();
    for (String area : plant.getProcessSystemNames()) {
      names.addAll(collect(plant.get(area), property));
    }
    return names;
  }

  private static Set<String> collect(ProcessSystem process, Function<SystemInterface, String> property) {
    Set<String> names = new LinkedHashSet<>();
    if (process == null) {
      return names;
    }
    for (ProcessEquipmentInterface unit : process.getUnitOperations()) {
      StreamInterface stream = null;
      if (unit instanceof StreamInterface) {
        stream = (StreamInterface) unit;
      } else if (unit instanceof StreamTransition) {
        // The outlet of a transition is where a second model enters the process.
        stream = ((StreamTransition) unit).getOutletStream();
      }
      if (stream != null && stream.getFluid() != null) {
        names.add(property.apply(stream.getFluid()));
      }
    }
    return names;
  }

  private static String modelOf(SystemInterface fluid) {
    String name = fluid.getModelName();
    return INPUT_NAMES.getOrDefault(name, name);
  }

  private static String mixingRuleOf(SystemInterface fluid) {
    MixingRuleTypeInterface rule = fluid.getMixingRule();
    return rule == null ? UNKNOWN : rule.toString().toLowerCase(Locale.ROOT);
  }

  private static String join(Set<String> names) {
    return names.isEmpty() ? UNKNOWN : String.join(", ", names);
  }
}
