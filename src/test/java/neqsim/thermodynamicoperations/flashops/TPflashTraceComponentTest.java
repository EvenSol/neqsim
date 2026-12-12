package neqsim.thermodynamicoperations.flashops;

import static org.junit.jupiter.api.Assertions.assertEquals;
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
   * Creates the reported near-dew-point SRK mixture.
   *
   * @param trace mercury moles per mole of base mixture
   * @return unflashed feed
   */
  private SystemInterface feed(double trace) {
    SystemInterface fluid = new SystemSrkEos(323.15, 150.0);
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
    return fluid;
  }

  /**
   * Checks the returned phase compositions independently of the solver's step norm.
   *
   * @param fluid feed to flash
   * @return gas mole fraction
   */
  private double flashAndCheck(SystemInterface fluid) {
    new ThermodynamicOperations(fluid).TPflash();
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
      assertTrue(Math.abs(Math.log(gasFugacity / oilFugacity)) <= 1e-8, gas.getComponent(i).getComponentName());
    }
    return beta;
  }
}
