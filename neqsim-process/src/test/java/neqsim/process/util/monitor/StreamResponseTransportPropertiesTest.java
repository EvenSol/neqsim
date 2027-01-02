package neqsim.process.util.monitor;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.util.Map;
import org.junit.jupiter.api.AfterEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.EnumSource;
import neqsim.process.equipment.stream.Stream;
import neqsim.process.equipment.valve.ThrottlingValve;
import neqsim.thermo.phase.PhaseInterface;
import neqsim.thermo.system.SystemInterface;
import neqsim.thermo.system.SystemSrkEos;
import neqsim.thermo.util.readwrite.Value;
import neqsim.util.unit.Units;

/** Checks viscosity and thermal conductivity in the stream report. */
class StreamResponseTransportPropertiesTest {
  private enum UnitSystem {
    DEFAULT, METRIC, SI, FIELD
  }

  @AfterEach
  void restoreUnits() {
    Units.activateDefaultUnits();
  }

  @ParameterizedTest
  @EnumSource(UnitSystem.class)
  void eachPhaseHasTransportPropertiesInTheActiveUnits(UnitSystem system) {
    Stream stream = threePhaseStream();
    activate(system);

    StreamResponse response = new StreamResponse(stream);

    assertEquals(3, stream.getFluid().getNumberOfPhases());
    for (int i = 0; i < 3; i++) {
      PhaseInterface phase = stream.getFluid().getPhase(i);
      Map<String, Value> values = response.properties.get(phase.getPhaseTypeName());
      String viscosityUnit = Units.getSymbol("viscosity");
      String conductivityUnit = Units.getSymbol("thermal conductivity");
      assertValue(phase.getViscosity(viscosityUnit), viscosityUnit, values.get("viscosity"));
      assertValue(phase.getThermalConductivity(conductivityUnit), conductivityUnit, values.get("thermalConductivity"));
    }
  }

  @Test
  void outletOfAUnitHasTransportProperties() {
    ThrottlingValve valve = new ThrottlingValve("valve", threePhaseStream());
    valve.setOutletPressure(20.0);
    valve.run();

    StreamResponse response = new StreamResponse(valve.getOutletStream());

    for (String phase : new String[] {"gas", "oil", "aqueous"}) {
      assertTrue(response.properties.get(phase).containsKey("viscosity"), phase);
      assertTrue(response.properties.get(phase).containsKey("thermalConductivity"), phase);
    }
  }

  @Test
  void valueThatWasNotCalculatedIsNotReportedAsZero() {
    Stream stream = threePhaseStream();
    for (int i = 0; i < 3; i++) {
      stream.getFluid().getPhase(i).getPhysicalProperties().viscosity = 0.0;
      stream.getFluid().getPhase(i).getPhysicalProperties().conductivity = Double.NaN;
    }

    Map<String, Value> gas = new StreamResponse(stream).properties.get("gas");

    assertFalse(gas.containsKey("viscosity"));
    assertFalse(gas.containsKey("thermalConductivity"));
    assertTrue(gas.get("viscosity status").value.startsWith("not available"));
    assertTrue(gas.get("thermalConductivity status").value.startsWith("not available"));
  }

  private static void assertValue(double expected, String unit, Value actual) {
    assertTrue(expected > 0.0);
    assertEquals(unit, actual.unit);
    assertEquals(expected, Double.parseDouble(actual.value), 1.0e-12 * expected);
  }

  private static void activate(UnitSystem system) {
    switch (system) {
    case METRIC:
      Units.activateMetricUnits();
      break;
    case SI:
      Units.activateSIUnits();
      break;
    case FIELD:
      Units.activateFieldUnits();
      break;
    default:
      Units.activateDefaultUnits();
      break;
    }
  }

  private static Stream threePhaseStream() {
    SystemInterface fluid = new SystemSrkEos(303.15, 50.0);
    fluid.addComponent("methane", 0.6);
    fluid.addComponent("n-heptane", 0.2);
    fluid.addComponent("water", 0.2);
    fluid.setMixingRule(2);
    fluid.setMultiPhaseCheck(true);
    Stream stream = new Stream("feed", fluid);
    stream.setFlowRate(1000.0, "kg/hr");
    stream.run();
    return stream;
  }
}
