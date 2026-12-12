package neqsim.thermodynamicoperations.flashops;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;
import org.junit.jupiter.api.Test;
import neqsim.thermo.phase.PhaseInterface;
import neqsim.thermo.phase.PhaseType;
import neqsim.thermo.system.SystemInterface;
import neqsim.thermo.system.SystemSrkEos;
import neqsim.thermodynamicoperations.ThermodynamicOperations;

/**
 * Regression coverage for trace-component damping of bulk Newton steps in issue 5826.
 *
 * @author ESOL
 * @version 1.0
 */
class TPflashTraceComponentTest {
  private boolean accelerated;

  /**
   * Checks equilibrium and repeatability across trace amounts, including the original mercury case.
   */
  @Test
  void traceMercuryPreservesHydrocarbonSplit() {
    double reference = flashAndCheck(feed(0.0));
    assertEquals(0.9943695367815077, reference, 1e-8);
    for (double trace : new double[] {1e-8, 1e-10, 1e-12, 1e-14}) {
      SystemInterface fluid = feed(trace);
      double beta = flashAndCheck(fluid);
      assertEquals(reference, beta, 1e-9 + 5.0 * trace, "Mercury amount " + trace);
      assertEquals(beta, flashAndCheck(fluid), 1e-9);
    }
  }

  /**
   * Exercises the accepted acceleration on the original feed and measures the actual change.
   */
  @Test
  void acceleratedStepRefreshesDeviation() {
    TPflash flash = new TPflash(feed(1e-10)) {
      private static final long serialVersionUID = 1L;

      @Override
      public void accselerateSucsSubs() {
        double[] previous = system.getKvector().clone();
        super.accselerateSucsSubs();
        double change = 0.0;
        for (int index = 0; index < previous.length; index++) {
          change += Math.abs(Math.log(system.getPhase(0).getComponent(index).getK() / previous[index]));
        }
        assertEquals(change, deviation, 1e-12);
        accelerated = true;
      }
    };
    flash.run();
    assertTrue(accelerated);
  }

  /**
   * A tighter request must be met by the returned state, including the trace component.
   */
  @Test
  void checksTighterResidual() {
    SystemInterface fluid = feed(1e-10);
    new ThermodynamicOperations(fluid).TPflash(1e-12);
    checkSplit(fluid, 1e-12);
    SystemInterface pr = new neqsim.thermo.system.SystemPrEos(285.0, 65.0);
    addComponents(pr, 1e-10);
    new ThermodynamicOperations(pr).TPflash(1e-12);
    checkSplit(pr, 1e-12);
  }

  /**
   * An unattainable tolerance must fail explicitly and leave the ordinary solution available.
   */
  @Test
  void restoresOrdinarySplitWhenRefinementFails() {
    SystemInterface fluid = feed(1e-10);
    double expected = flashAndCheck(feed(1e-10));
    ThermodynamicOperations operations = new ThermodynamicOperations(fluid);
    assertThrows(IllegalStateException.class, () -> operations.TPflash(1e-30));
    assertEquals(expected, checkSplit(fluid, 1e-8), 1e-12);
  }

  /**
   * Rejects invalid requests before flashing and accepts a single-phase PR result.
   */
  @Test
  void validatesRequest() {
    SystemInterface fluid = new neqsim.thermo.system.SystemPrEos(320.0, 1.0);
    fluid.addComponent("methane", 1.0);
    fluid.setMixingRule("classic");
    ThermodynamicOperations operations = new ThermodynamicOperations(fluid);
    for (double invalid : new double[] {0.0, -1.0, Double.NaN, Double.POSITIVE_INFINITY}) {
      assertThrows(IllegalArgumentException.class, () -> operations.TPflash(invalid));
    }
    operations.TPflash(1e-10);
    assertEquals(1, fluid.getNumberOfPhases());
    operations.setRunAsThread(true);
    assertThrows(IllegalStateException.class, () -> operations.TPflash(1e-10));
  }

  /**
   * Creates the reported near-dew-point SRK mixture.
   *
   * @param trace mercury moles per mole of base mixture
   * @return unflashed feed
   */
  private SystemInterface feed(double trace) {
    SystemInterface fluid = new SystemSrkEos(323.15, 150.0);
    addComponents(fluid, trace);
    return fluid;
  }

  /**
   * Adds the base mixture and optional trace to a cubic system.
   *
   * @param fluid target system
   * @param trace mercury moles per mole of base mixture
   */
  private void addComponents(SystemInterface fluid, double trace) {
    fluid.addComponent("nitrogen", 0.005);
    fluid.addComponent("CO2", 0.02);
    fluid.addComponent("methane", 0.78);
    fluid.addComponent("ethane", 0.08);
    fluid.addComponent("propane", 0.04);
    fluid.addComponent("n-butane", 0.025);
    fluid.addComponent("n-hexane", 0.05);
    if (trace > 0.0) {
      fluid.addComponent("mercury", trace * fluid.getTotalNumberOfMoles());
    }
    fluid.setMixingRule("classic");
  }

  /**
   * Checks the returned phase compositions independently of the solver's step norm.
   *
   * @param fluid feed to flash
   * @return gas mole fraction
   */
  private double flashAndCheck(SystemInterface fluid) {
    new ThermodynamicOperations(fluid).TPflash();
    return checkSplit(fluid, 1e-8);
  }

  /**
   * Checks the phase split independently after refreshing the EOS properties.
   *
   * @param fluid flashed feed
   * @param tolerance requested residual bound
   * @return gas mole fraction
   */
  private double checkSplit(SystemInterface fluid, double tolerance) {
    fluid.init(1);
    assertEquals(2, fluid.getNumberOfPhases());
    PhaseInterface gas = fluid.getPhase(0);
    PhaseInterface oil = fluid.getPhase(1);
    assertEquals(PhaseType.GAS, gas.getType());
    double beta = fluid.getBeta(0);
    for (int i = 0; i < gas.getNumberOfComponents(); i++) {
      double y = gas.getComponent(i).getx();
      double x = oil.getComponent(i).getx();
      double z = gas.getComponent(i).getz();
      assertEquals(z, beta * y + (1.0 - beta) * x, 1e-9 * z);
      double gasFugacity = y * gas.getComponent(i).getFugacityCoefficient() * gas.getPressure();
      double oilFugacity = x * oil.getComponent(i).getFugacityCoefficient() * oil.getPressure();
      assertTrue(Math.abs(Math.log(gasFugacity / oilFugacity)) <= tolerance, gas.getComponent(i).getComponentName());
    }
    return beta;
  }
}
