package neqsim.process.processmodel;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertTrue;
import org.junit.jupiter.api.Test;
import neqsim.process.equipment.util.Recycle;

/**
 * Tests the warning for a closed solvent loop that loses its solvent and converges to zero flow.
 *
 * @author ESOL
 * @version 1.0
 */
class RecycleEmptiedLoopTest {
  /**
   * Builds and runs a solvent loop, where the gas carries solvent out and the separator liquid returns.
   *
   * @param feedDecane mole fraction of nC10 in the gas feed, which acts as makeup
   * @return result of the run
   */
  private static SimulationResult runSolventLoop(double feedDecane) {
    String json = ("{'fluid':{'model':'SRK','temperature':350.0,'pressure':10.0,'mixingRule':'classic',"
        + "'components':{'methane':1.0,'nC10':0.0}},'process':["
        + "{'type':'Stream','name':'gas','composition':{'methane':" + (1.0 - feedDecane) + ",'nC10':" + feedDecane
        + "},'properties':{'flowRate':[1000.0,'kg/hr'],'temperature':[77.0,'C'],'pressure':[10.0,'bara']}},"
        + "{'type':'Stream','name':'solvent','composition':{'methane':0.0,'nC10':1.0},"
        + "'properties':{'flowRate':[60.0,'kg/hr'],'temperature':[77.0,'C'],'pressure':[10.0,'bara']}},"
        + "{'type':'Mixer','name':'contactor','inlets':['gas','solvent']},"
        + "{'type':'Separator','name':'separator','inlet':'contactor'},"
        + "{'type':'Recycle','name':'solvent recycle','inlet':'separator.liquidOut','outlet':'solvent'}]}")
            .replace('\'', '"');
    return ProcessSystem.fromJsonAndRun(json);
  }

  /** The drained loop is a valid solution, so the run succeeds, and the warning names the recycle and its flow. */
  @Test
  void loopWithoutMakeupIsReportedAsEmptied() {
    SimulationResult result = runSolventLoop(0.0);

    assertTrue(result.isSuccess());
    Recycle recycle = (Recycle) result.getProcessSystem().getUnit("solvent recycle");
    assertTrue(recycle.solved());
    assertTrue(recycle.isEmptied());
    assertTrue(recycle.getLargestReturnFlow() > 1.0);
    assertEquals(1, result.getWarnings().stream()
        .filter(warning -> warning.startsWith("Recycle 'solvent recycle' is empty")).count());
  }

  /** A loop that keeps its liquid gives no warning. */
  @Test
  void loopWithMakeupIsNotReported() {
    SimulationResult result = runSolventLoop(0.05);

    Recycle recycle = (Recycle) result.getProcessSystem().getUnit("solvent recycle");
    assertFalse(recycle.isEmptied());
    assertTrue(result.getWarnings().stream().noneMatch(warning -> warning.contains("is empty")));
  }
}
