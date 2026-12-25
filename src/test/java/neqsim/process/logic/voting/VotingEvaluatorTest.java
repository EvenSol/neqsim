package neqsim.process.logic.voting;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

import neqsim.process.logic.hipps.HIPPSLogic;
import neqsim.process.logic.sis.Detector;
import neqsim.process.logic.sis.VotingLogic;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.junit.jupiter.params.provider.EnumSource;
import org.junit.jupiter.params.provider.ValueSource;

/**
 * Tests that faulty and unusable sensors are left out of the vote without stopping the good sensors from tripping.
 *
 * @author ESOL
 * @version 1.0
 */
class VotingEvaluatorTest {
  /** Trip limit of the HIPPSLogic reference in bara. */
  private static final double LIMIT_BARA = 90.0;

  /**
   * Builds a digital group from one letter per sensor.
   *
   * @param pattern voting pattern
   * @param sensors H for high, N for normal, F for faulty
   * @return voting group with the sensors added
   */
  private static VotingEvaluator<Boolean> digitalGroup(VotingPattern pattern, String sensors) {
    VotingEvaluator<Boolean> group = new VotingEvaluator<>(pattern);
    for (char sensor : sensors.toCharArray()) {
      group.addInput(sensor == 'H', sensor == 'F');
    }
    return group;
  }

  /**
   * Builds an analog 2oo3 group where no sensor is marked as faulty.
   *
   * @param readings sensor readings
   * @return voting group with the readings added
   */
  private static VotingEvaluator<Double> analogGroup(Double... readings) {
    VotingEvaluator<Double> group = new VotingEvaluator<>(VotingPattern.TWO_OUT_OF_THREE);
    for (Double reading : readings) {
      group.addInput(reading, false);
    }
    return group;
  }

  /**
   * Checks digital votes with and without a faulty sensor.
   *
   * @param pattern voting pattern
   * @param sensors one letter per sensor
   * @param trip expected vote
   * @param degraded expected degraded state
   */
  @ParameterizedTest
  @CsvSource({"ONE_OUT_OF_TWO, HF, true, true", "TWO_OUT_OF_THREE, HHF, true, true",
      "TWO_OUT_OF_THREE, HNF, false, true", "TWO_OUT_OF_FOUR, HHHF, true, true", "TWO_OUT_OF_FOUR, HHFF, true, true",
      "THREE_OUT_OF_FOUR, HHHF, true, true", "THREE_OUT_OF_FOUR, HHNF, false, true",
      "TWO_OUT_OF_THREE, HHN, true, false", "TWO_OUT_OF_THREE, HNN, false, false"})
  void faultySensorDoesNotStopTheGoodOnes(VotingPattern pattern, String sensors, boolean trip, boolean degraded) {
    VotingEvaluator<Boolean> group = digitalGroup(pattern, sensors);
    assertEquals(trip, group.evaluateDigital());
    assertEquals(degraded, group.isDegraded());
    assertFalse(group.isVotingCapacityLost());
  }

  /** With two of three sensors lost, the answer follows the chosen setting. */
  @Test
  void lostVotingCapacityFollowsTheChosenSetting() {
    VotingEvaluator<Boolean> group = digitalGroup(VotingPattern.TWO_OUT_OF_THREE, "HFF");
    assertTrue(group.isDegraded());
    assertTrue(group.isVotingCapacityLost());
    assertFalse(group.isTripOnLostVotingCapacity());
    assertFalse(group.evaluateDigital());
    group.setTripOnLostVotingCapacity(true);
    assertTrue(group.evaluateDigital());
  }

  /**
   * Compares every combination of high, normal and faulty sensors with HIPPSLogic.
   *
   * @param pattern voting pattern
   */
  @ParameterizedTest
  @EnumSource(VotingPattern.class)
  void agreesWithHippsLogicForAllCombinations(VotingPattern pattern) {
    int sensorCount = pattern.getTotalSensors();
    for (int combination = 0; combination < Math.pow(3, sensorCount); combination++) {
      StringBuilder sensors = new StringBuilder();
      for (int i = 0, rest = combination; i < sensorCount; i++, rest /= 3) {
        sensors.append("HNF".charAt(rest % 3));
      }
      for (boolean tripOnLoss : new boolean[] {false, true}) {
        VotingEvaluator<Boolean> group = digitalGroup(pattern, sensors.toString());
        group.setTripOnLostVotingCapacity(tripOnLoss);
        assertEquals(hippsLogicTrips(pattern, sensors.toString(), tripOnLoss), group.evaluateDigital(),
            pattern + " " + sensors + " tripOnLoss=" + tripOnLoss);
      }
    }
  }

  /**
   * Runs one scan of HIPPSLogic with the same sensors.
   *
   * @param pattern voting pattern
   * @param sensors one letter per sensor
   * @param tripOnLoss answer for lost voting capacity
   * @return true if HIPPSLogic trips
   */
  private static boolean hippsLogicTrips(VotingPattern pattern, String sensors, boolean tripOnLoss) {
    HIPPSLogic hipps = new HIPPSLogic("HIPPS", VotingLogic.valueOf(pattern.name()));
    hipps.setTripOnLostVotingCapacity(tripOnLoss);
    double[] pressures = new double[sensors.length()];
    for (int i = 0; i < pressures.length; i++) {
      Detector detector = new Detector("PT-" + i, Detector.DetectorType.PRESSURE, Detector.AlarmLevel.HIGH_HIGH,
          LIMIT_BARA, "bara");
      detector.setFaulty(sensors.charAt(i) == 'F');
      hipps.addPressureSensor(detector);
      pressures[i] = sensors.charAt(i) == 'H' ? LIMIT_BARA + 5.0 : LIMIT_BARA - 5.0;
    }
    hipps.update(pressures);
    return hipps.isTripped();
  }

  /**
   * A group with too few or too many inputs is a configuration error.
   *
   * @param sensors one letter per sensor
   */
  @ParameterizedTest
  @ValueSource(strings = {"HH", "HHHH"})
  void wrongNumberOfInputsIsRefused(String sensors) {
    VotingEvaluator<Boolean> group = digitalGroup(VotingPattern.TWO_OUT_OF_THREE, sensors);
    IllegalStateException error = assertThrows(IllegalStateException.class, group::evaluateDigital);
    assertTrue(error.getMessage().contains("2oo3 voting needs 3 inputs, but has " + sensors.length()));
  }

  /** A missing digital value is a faulty sensor, and a value of the wrong type is an error. */
  @Test
  void missingAndWrongDigitalValues() {
    VotingEvaluator<Boolean> group = digitalGroup(VotingPattern.TWO_OUT_OF_THREE, "HH");
    group.addInput(null, false);
    assertTrue(group.evaluateDigital());
    assertEquals(1, group.getFaultyInputCount());
    assertThrows(IllegalStateException.class, () -> analogGroup(1.0, 2.0, 3.0).evaluateDigital());
    assertThrows(IllegalStateException.class,
        () -> digitalGroup(VotingPattern.TWO_OUT_OF_THREE, "HHN").evaluateMedian());
  }

  /** NaN, infinite and missing readings are left out of the median, the average and the mid-value. */
  @Test
  void unusableReadingsAreLeftOutOfAnalogVotes() {
    for (Double unusable : new Double[] {Double.NaN, Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY, null}) {
      VotingEvaluator<Double> group = analogGroup(50.0, 51.0, unusable);
      assertEquals(50.5, group.evaluateMedian(), 1.0e-12);
      assertEquals(50.5, group.evaluateAverage(), 1.0e-12);
      assertThrows(IllegalStateException.class, group::evaluateMidValue);
      assertEquals(2, group.getValidInputCount());
      assertEquals(1, group.getFaultyInputCount());
      assertTrue(group.isDegraded());
    }
    VotingEvaluator<Double> allLost = analogGroup(Double.NaN, Double.NaN, Double.NaN);
    assertThrows(IllegalStateException.class, allLost::evaluateMedian);
    assertThrows(IllegalStateException.class, allLost::evaluateAverage);
  }

  /** Good readings give the same analog results as before. */
  @Test
  void goodReadingsKeepTheirAnalogResults() {
    VotingEvaluator<Double> group = analogGroup(52.0, 50.0, 60.0);
    assertEquals(52.0, group.evaluateMedian(), 1.0e-12);
    assertEquals(54.0, group.evaluateAverage(), 1.0e-12);
    assertEquals(52.0, group.evaluateMidValue(), 1.0e-12);
    assertFalse(group.isDegraded());
  }

  /** One group object can be reused for each time step. */
  @Test
  void groupRecoversWhenSensorsReturn() {
    VotingEvaluator<Boolean> group = digitalGroup(VotingPattern.TWO_OUT_OF_THREE, "HFF");
    assertFalse(group.evaluateDigital());
    group.clearInputs();
    for (int i = 0; i < 3; i++) {
      group.addInput(true, false);
    }
    assertTrue(group.evaluateDigital());
    assertFalse(group.isDegraded());
  }
}
