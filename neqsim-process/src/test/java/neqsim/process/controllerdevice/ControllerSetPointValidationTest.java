package neqsim.process.controllerdevice;

import static org.junit.jupiter.api.Assertions.assertDoesNotThrow;
import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.util.Locale;
import java.util.Map;
import java.util.UUID;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.junit.jupiter.params.provider.ValueSource;
import neqsim.process.controllerdevice.ControllerDeviceInterface.ControllerMode;
import neqsim.process.controllerdevice.structure.CascadeControllerStructure;
import neqsim.process.equipment.separator.Separator;
import neqsim.process.equipment.stream.Stream;
import neqsim.process.measurementdevice.LevelTransmitter;
import neqsim.process.measurementdevice.MeasurementDeviceBaseClass;
import neqsim.process.measurementdevice.PressureTransmitter;
import neqsim.thermo.system.SystemSrkEos;

/**
 * Tests that a controller refuses a set point that it can never reach, and keeps the earlier one.
 *
 * @author ESOL
 * @version 1.0
 */
class ControllerSetPointValidationTest {
  /** Largest difference accepted between two set points that must be identical. */
  private static final double EXACT = 0.0;

  /** Controller under test, with an ordinary set point that must survive each refused change. */
  private ControllerDeviceBaseClass controller;

  /**
   * Creates a controller with a valid set point.
   */
  @BeforeEach
  void createController() {
    controller = new ControllerDeviceBaseClass("PIC-101");
    controller.setControllerSetPoint(20.0, "bara");
  }

  /**
   * Creates a feed of methane at 50 bara for the transmitters.
   *
   * @return solved stream
   */
  private static Stream createFeed() {
    SystemSrkEos fluid = new SystemSrkEos(298.15, 50.0);
    fluid.addComponent("methane", 1.0);
    fluid.setMixingRule("classic");
    Stream feed = new Stream("feed", fluid);
    feed.setFlowRate(1000.0, "kg/hr");
    feed.run();
    return feed;
  }

  /**
   * Checks that the set point and the unit are still those from before the refused change.
   */
  private void assertEarlierSetPointIsKept() {
    assertEquals(20.0, controller.getControllerSetPoint(), EXACT);
    assertEquals("bara", controller.getUnit());
  }

  /**
   * A set point that is not a finite number is refused with and without a unit.
   *
   * @param setPoint refused value
   */
  @ParameterizedTest
  @ValueSource(doubles = {Double.NaN, Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY})
  void refusesNonFiniteSetPoint(double setPoint) {
    IllegalArgumentException error = assertThrows(IllegalArgumentException.class,
        () -> controller.setControllerSetPoint(setPoint));
    assertTrue(error.getMessage().contains("PIC-101"), error.getMessage());
    assertThrows(IllegalArgumentException.class, () -> controller.setControllerSetPoint(setPoint, "C"));
    assertEarlierSetPointIsKept();
  }

  /**
   * A value outside the range of its own unit is refused.
   *
   * @param setPoint refused value
   * @param unit unit given with the value
   */
  @ParameterizedTest
  @CsvSource({"50.0, fraction", "1.0001, fraction", "50.0, Fraction", "-0.1, fraction", "100.1, %", "-1.0, %",
      "101.0, percent", "-15.0, bara", "-0.1, psia"})
  void refusesValueOutsideRangeOfUnit(double setPoint, String unit) {
    IllegalArgumentException error = assertThrows(IllegalArgumentException.class,
        () -> controller.setControllerSetPoint(setPoint, unit));
    assertTrue(error.getMessage().contains(unit.toLowerCase(Locale.ROOT)), error.getMessage());
    assertEarlierSetPointIsKept();
  }

  /**
   * The ends of each range, units without a known range and missing units are accepted.
   *
   * @param setPoint accepted value
   * @param unit unit given with the value
   */
  @ParameterizedTest
  @CsvSource(value = {"0.0, fraction", "1.0, fraction", "0.0, %", "100.0, %", "0.5, %", "55.0, percent", "0.0, bara",
      "-0.5, barg", "-40.0, C", "-5.0, bar", "1.0e9, kg/hr", "-3.0, [?]", "-3.0, ''",
      "-3.0, NULL"}, nullValues = "NULL")
  void acceptsPossibleValue(double setPoint, String unit) {
    controller.setControllerSetPoint(setPoint, unit);
    assertEquals(setPoint, controller.getControllerSetPoint(), EXACT);
    assertEquals(unit, controller.getUnit());
  }

  /**
   * The message for a percentage given as a fraction says which value to use.
   */
  @Test
  void suggestsFractionForPercentage() {
    IllegalArgumentException error = assertThrows(IllegalArgumentException.class,
        () -> controller.setControllerSetPoint(50.0, "fraction"));
    assertTrue(error.getMessage().contains("use 0.5."), error.getMessage());
  }

  /**
   * A level transmitter gives a fraction, so 50 is refused also when its blank unit is passed on.
   */
  @Test
  void usesLevelTransmitterWhenUnitIsBlank() {
    LevelTransmitter transmitter = new LevelTransmitter("LT-101", new Separator("V-101", createFeed()));
    controller.setTransmitter(transmitter);
    assertThrows(IllegalArgumentException.class, () -> controller.setControllerSetPoint(50.0, transmitter.getUnit()));
    assertEarlierSetPointIsKept();
    controller.setControllerSetPoint(0.5, transmitter.getUnit());
    assertEquals(0.5, controller.getControllerSetPoint(), EXACT);
  }

  /**
   * The unit "bar" is a pressure difference for some instruments, but absolute for a pressure transmitter.
   */
  @Test
  void refusesNegativeBarForPressureTransmitter() {
    controller.setTransmitter(new PressureTransmitter("PT-101", createFeed()));
    assertThrows(IllegalArgumentException.class, () -> controller.setControllerSetPoint(-5.0, "bar"));
    assertEarlierSetPointIsKept();
    assertDoesNotThrow(() -> controller.setControllerSetPoint(-0.5, "barg"));
    assertThrows(IllegalArgumentException.class, () -> controller.setControllerSetPoint(-2.0, "barg"));
  }

  /**
   * A set point without a unit is checked at the first step, when the measured variable is known.
   *
   * @param mode controller mode at the first step
   */
  @ParameterizedTest
  @ValueSource(strings = {"AUTO", "MANUAL"})
  void firstStepRefusesImpossibleSetPointWithoutUnit(String mode) {
    ControllerDeviceBaseClass levelController = new ControllerDeviceBaseClass("LIC-101");
    levelController.setControllerSetPoint(50.0);
    levelController.setTransmitter(new LevelTransmitter("LT-101", new Separator("V-101", createFeed())));
    levelController.setMode(ControllerMode.valueOf(mode));
    double responseBefore = levelController.getResponse();

    IllegalArgumentException error = assertThrows(IllegalArgumentException.class,
        () -> levelController.runTransient(50.0, 1.0, UUID.randomUUID()));
    assertTrue(error.getMessage().contains("LIC-101"), error.getMessage());
    assertTrue(levelController.getEventLog().isEmpty());
    assertEquals(responseBefore, levelController.getResponse(), EXACT);

    levelController.setControllerSetPoint(0.5);
    levelController.runTransient(50.0, 1.0, UUID.randomUUID());
    assertTrue(Double.isFinite(levelController.getResponse()));
  }

  /**
   * An inactive controller does not use its set point, so a wrong one does not stop the run.
   */
  @Test
  void inactiveControllerIsNotChecked() {
    controller.setControllerSetPoint(-15.0);
    controller.setTransmitter(new PressureTransmitter("PT-101", createFeed()));
    controller.setActive(false);
    controller.runTransient(40.0, 1.0, UUID.randomUUID());
    assertEquals(40.0, controller.getResponse(), EXACT);
  }

  /**
   * A refused set point during a run leaves the controller as it was, and the next step is the usual one.
   */
  @Test
  void refusedChangeDuringRunKeepsControlling() {
    ControllerDeviceBaseClass undisturbed = new ControllerDeviceBaseClass("reference");
    PressureTransmitter transmitter = new PressureTransmitter("PT-101", createFeed());
    for (ControllerDeviceBaseClass each : new ControllerDeviceBaseClass[] {controller, undisturbed}) {
      each.setTransmitter(transmitter);
      each.setControllerSetPoint(45.0, "bara");
      each.runTransient(50.0, 1.0, UUID.randomUUID());
    }
    assertThrows(IllegalArgumentException.class, () -> controller.setControllerSetPoint(Double.NaN));

    controller.runTransient(controller.getResponse(), 1.0, UUID.randomUUID());
    undisturbed.runTransient(undisturbed.getResponse(), 1.0, UUID.randomUUID());
    assertEquals(undisturbed.getResponse(), controller.getResponse(), EXACT);
    assertTrue(Double.isFinite(controller.getResponse()));
  }

  /**
   * A stored configuration with an impossible set point changes nothing.
   */
  @Test
  void refusedConfigurationChangesNothing() {
    Map<String, Object> configuration = controller.getControlConfiguration();
    configuration.put("setpoint", -15.0);
    configuration.put("Kp", 7.0);
    assertThrows(IllegalArgumentException.class, () -> controller.applyControlConfiguration(configuration));
    assertEarlierSetPointIsKept();
    assertEquals(1.0, controller.getKp(), EXACT);
  }

  /**
   * In a cascade without a step identifier, a failed outer measurement stops the run instead of giving a NaN output.
   */
  @Test
  void cascadeStopsWhenOuterControllerGivesNaN() {
    MeasurementDeviceBaseClass failedInstrument = new MeasurementDeviceBaseClass("FT-101", "kg/hr") {
      private static final long serialVersionUID = 1L;

      @Override
      public double getMeasuredValue(String unit) {
        return Double.NaN;
      }
    };
    ControllerDeviceBaseClass outer = new ControllerDeviceBaseClass("FIC-101");
    outer.setTransmitter(failedInstrument);
    outer.setControllerSetPoint(100.0, "kg/hr");
    controller.setTransmitter(new PressureTransmitter("PT-101", createFeed()));
    CascadeControllerStructure cascade = new CascadeControllerStructure(outer, controller);
    assertThrows(IllegalArgumentException.class, () -> cascade.runTransient(1.0));
    assertEarlierSetPointIsKept();
  }

  /**
   * The predictive controller refuses a set point that is not finite and keeps its unit too.
   *
   * @param setPoint refused value
   */
  @ParameterizedTest
  @ValueSource(doubles = {Double.NaN, Double.POSITIVE_INFINITY})
  void predictiveControllerRefusesNonFiniteSetPoint(double setPoint) {
    ModelPredictiveController predictive = new ModelPredictiveController("MPC-101");
    predictive.setControllerSetPoint(60.0, "C");
    assertThrows(IllegalArgumentException.class, () -> predictive.setControllerSetPoint(setPoint, "K"));
    assertThrows(IllegalArgumentException.class, () -> predictive.setControllerSetPoint(setPoint));
    assertEquals(60.0, predictive.getControllerSetPoint(), EXACT);
    assertEquals("C", predictive.getUnit());
  }
}
