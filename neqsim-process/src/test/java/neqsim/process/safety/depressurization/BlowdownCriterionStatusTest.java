package neqsim.process.safety.depressurization;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertTrue;
import org.junit.jupiter.api.Test;
import neqsim.process.safety.depressurization.DepressurizationSimulator.CriterionStatus;
import neqsim.process.safety.depressurization.DepressurizationSimulator.DepressurizationResult;
import neqsim.thermo.system.SystemInterface;
import neqsim.thermo.system.SystemSrkEos;

/**
 * Tests that the API 521 criteria tell "not met" from "not evaluated". The vessel is invented: 30 m3 with gas at 100
 * bara and 25 °C.
 *
 * @author ESOL
 * @version 1.0
 */
class BlowdownCriterionStatusTest {
  /** Flare header pressure in Pa absolute. */
  private static final double BACK_PRESSURE_PA = 1.013e5;

  /**
   * Create a simulator for the invented vessel.
   *
   * @param orificeDiameterM orifice diameter in m
   * @param backPressurePa back pressure in Pa absolute
   * @return simulator with a fresh fluid
   */
  private static DepressurizationSimulator simulator(double orificeDiameterM, double backPressurePa) {
    SystemInterface gas = new SystemSrkEos(298.15, 100.0);
    gas.addComponent("methane", 0.88);
    gas.addComponent("ethane", 0.07);
    gas.addComponent("propane", 0.05);
    gas.setMixingRule("classic");
    return new DepressurizationSimulator(gas, 30.0, orificeDiameterM, 0.85, backPressurePa);
  }

  /**
   * Create an evaluated result from two pressure points, starting at 100 bara.
   *
   * @param endTimeS time of the last point in s
   * @param endPressureBara pressure of the last point in bara
   * @param failureReason why the run stopped, or null when it was completed
   * @return evaluated result
   */
  private static DepressurizationResult result(double endTimeS, double endPressureBara, String failureReason) {
    DepressurizationResult result = new DepressurizationResult();
    result.append(0.0, 100.0, 298.15, 1000.0, 298.15, 0.0);
    result.append(endTimeS, endPressureBara, 250.0, 500.0, 298.15, 1.0);
    result.failureReason = failureReason;
    result.evaluate(100.0e5);
    return result;
  }

  /**
   * Check both criteria, including that the boolean flags agree with the status.
   *
   * @param halfPressure expected status of the half-pressure criterion
   * @param sevenBarg expected status of the 7 barg criterion
   * @param result evaluated result
   */
  private static void assertStatus(CriterionStatus halfPressure, CriterionStatus sevenBarg,
      DepressurizationResult result) {
    assertEquals(halfPressure, result.getHalfPressureCriterionStatus(), result.summary());
    assertEquals(sevenBarg, result.getSevenBargCriterionStatus(), result.summary());
    assertEquals(halfPressure == CriterionStatus.MET, result.halfPressureCriterionMet);
    assertEquals(sevenBarg == CriterionStatus.MET, result.sevenBargCriterionMet);
  }

  /** The run fails near vacuum after 989 s, long after both targets were reached at 36 s and 175 s. */
  @Test
  void criteriaReachedBeforeAnAbnormalStopAreMet() {
    // The stop pressure and back pressure are in Pa, so these values let the run continue to a near vacuum.
    DepressurizationResult result = simulator(0.050, 1.013).setMaxTime(1800.0).setStopPressure(2.0).run();

    assertFalse(result.isCompleted());
    assertEquals(36.24, result.timeToHalfPressure, 0.5);
    assertEquals(174.9, result.timeTo7BargS, 2.0);
    assertStatus(CriterionStatus.MET, CriterionStatus.MET, result);
    assertTrue(result.summary().contains(result.failureReason), result.summary());
  }

  /** A small orifice is simulated for the full 15 minutes and is too slow. */
  @Test
  void slowBlowdownDoesNotMeetTheCriteria() {
    DepressurizationResult result = simulator(0.005, BACK_PRESSURE_PA).setTimeStep(5.0).run();

    assertTrue(result.isCompleted());
    assertStatus(CriterionStatus.NOT_MET, CriterionStatus.NOT_MET, result);
    assertFalse(result.summary().contains("not evaluated"), result.summary());
  }

  /** One minute of simulation can not show that 15 minutes are not enough. */
  @Test
  void runShorterThanTheLimitIsNotEvaluated() {
    DepressurizationResult result = simulator(0.020, BACK_PRESSURE_PA).setMaxTime(60.0).run();

    assertTrue(result.isCompleted());
    assertStatus(CriterionStatus.NOT_EVALUATED, CriterionStatus.NOT_EVALUATED, result);
    assertTrue(result.summary().contains("not evaluated"), result.summary());
  }

  /** A stop pressure between the two targets settles only the first one. */
  @Test
  void stopPressureAbove7BargLeavesThatCriterionOpen() {
    DepressurizationResult result = simulator(0.050, BACK_PRESSURE_PA).setStopPressure(20.0e5).run();

    assertStatus(CriterionStatus.MET, CriterionStatus.NOT_EVALUATED, result);
  }

  /** An abnormal stop never turns an unanswered criterion into an answer. */
  @Test
  void abnormalStopBeforeTheTargetIsNotEvaluated() {
    assertStatus(CriterionStatus.NOT_EVALUATED, CriterionStatus.NOT_EVALUATED, result(300.0, 60.0, "stopped"));
    assertStatus(CriterionStatus.MET, CriterionStatus.NOT_EVALUATED, result(300.0, 20.0, "stopped"));
  }

  /** When the solved points pass 15 minutes without the target, the answer is no, also after an abnormal stop. */
  @Test
  void abnormalStopAfterTheLimitIsNotMet() {
    assertStatus(CriterionStatus.NOT_MET, CriterionStatus.NOT_MET, result(950.0, 60.0, "stopped"));
  }

  /** The limit itself is accepted, a later crossing is not, whether or not the run was completed. */
  @Test
  void timeLimitIsInclusive() {
    assertStatus(CriterionStatus.MET, CriterionStatus.NOT_MET, result(900.0, 50.0, null));
    assertStatus(CriterionStatus.NOT_MET, CriterionStatus.NOT_MET, result(1000.0, 50.0, null));
    assertStatus(CriterionStatus.NOT_MET, CriterionStatus.NOT_MET, result(1000.0, 50.0, "stopped"));
  }
}
