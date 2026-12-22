package neqsim.process.processmodel;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import neqsim.process.equipment.compressor.Compressor;
import neqsim.process.equipment.heatexchanger.Cooler;
import neqsim.process.equipment.mixer.Mixer;
import neqsim.process.equipment.separator.Separator;
import neqsim.process.equipment.stream.Stream;
import neqsim.process.equipment.util.Recycle;
import neqsim.process.equipment.valve.ThrottlingValve;
import neqsim.thermo.system.SystemInterface;
import neqsim.thermo.system.SystemSrkEos;

/**
 * Tests recycle convergence when a mixer inside the loop is added before the valves that feed it.
 *
 * @author ESOL
 * @version 1.0
 */
class RecycleOutOfOrderUnitTest {
  private static final double FEED_KG_HR = 100000.0;

  /** Low-pressure separation with recompression, where the scrubber liquids return to the separator. */
  private static final class Flowsheet {
    private final ProcessSystem process = new ProcessSystem();
    private final Stream tear;
    private final Separator separator;
    private final Separator exportScrubber;
    private final Recycle recycle = new Recycle("condensate recycle");

    /**
     * Creates and solves the flowsheet.
     *
     * @param mixerFirst true to add the condensate mixer before its inlet valves
     */
    private Flowsheet(boolean mixerFirst) {
      SystemInterface fluid = new SystemSrkEos(273.15 + 70.0, 20.0);
      fluid.addComponent("methane", 0.30);
      fluid.addComponent("ethane", 0.08);
      fluid.addComponent("propane", 0.10);
      fluid.addComponent("n-butane", 0.10);
      fluid.addComponent("n-pentane", 0.10);
      fluid.addComponent("n-heptane", 0.17);
      fluid.addComponent("nC10", 0.15);
      fluid.setMixingRule("classic");
      Stream feed = new Stream("feed", fluid);
      feed.setFlowRate(FEED_KG_HR, "kg/hr");
      feed.run();
      tear = new Stream("returned condensate", fluid.clone());
      tear.setFlowRate(5000.0, "kg/hr");
      tear.setTemperature(30.0, "C");
      tear.setPressure(3.0, "bara");
      tear.run();

      ThrottlingValve inletValve = new ThrottlingValve("inlet valve", feed);
      inletValve.setOutletPressure(3.0);
      Mixer inletMixer = new Mixer("inlet mixer");
      inletMixer.addStream(inletValve.getOutletStream());
      inletMixer.addStream(tear);
      separator = new Separator("separator", inletMixer.getOutletStream());
      Cooler suctionCooler = new Cooler("suction cooler", separator.getGasOutStream());
      suctionCooler.setOutTemperature(303.15);
      Separator suctionScrubber = new Separator("suction scrubber", suctionCooler.getOutletStream());
      Compressor compressor = new Compressor("compressor", suctionScrubber.getGasOutStream());
      compressor.setOutletPressure(10.0);
      Cooler exportCooler = new Cooler("export cooler", compressor.getOutletStream());
      exportCooler.setOutTemperature(303.15);
      exportScrubber = new Separator("export scrubber", exportCooler.getOutletStream());
      ThrottlingValve suctionDrain = new ThrottlingValve("suction drain", suctionScrubber.getLiquidOutStream());
      suctionDrain.setOutletPressure(3.0);
      ThrottlingValve exportDrain = new ThrottlingValve("export drain", exportScrubber.getLiquidOutStream());
      exportDrain.setOutletPressure(3.0);
      Mixer condensateMixer = new Mixer("condensate mixer");
      condensateMixer.addStream(suctionDrain.getOutletStream());
      condensateMixer.addStream(exportDrain.getOutletStream());
      recycle.addStream(condensateMixer.getOutletStream());
      recycle.setOutletStream(tear);
      recycle.setTolerance(1.0e-5);

      process.add(feed);
      process.add(tear);
      process.add(inletValve);
      process.add(inletMixer);
      process.add(separator);
      process.add(suctionCooler);
      process.add(suctionScrubber);
      process.add(compressor);
      process.add(exportCooler);
      process.add(exportScrubber);
      if (mixerFirst) {
        process.add(condensateMixer);
      }
      process.add(suctionDrain);
      process.add(exportDrain);
      if (!mixerFirst) {
        process.add(condensateMixer);
      }
      process.add(recycle);
      for (int i = 0; i < 4; i++) {
        process.run();
      }
    }

    /**
     * Calculates the overall mass error.
     *
     * @return products minus feed, relative to the feed
     */
    private double massError() {
      double products = separator.getLiquidOutStream().getFlowRate("kg/hr")
          + exportScrubber.getGasOutStream().getFlowRate("kg/hr");
      return products / FEED_KG_HR - 1.0;
    }
  }

  /**
   * A disturbed return stream is brought back to the solution, also in the legacy sequential execution.
   *
   * @param optimized whether optimized execution is used
   */
  @ParameterizedTest
  @ValueSource(booleans = {true, false})
  void disturbedReturnConvergesWithMixerBeforeItsInlets(boolean optimized) {
    Flowsheet flowsheet = new Flowsheet(true);
    flowsheet.process.setUseOptimizedExecution(optimized);
    double gasFlow = flowsheet.separator.getGasOutStream().getFlowRate("kg/hr");

    for (double factor : new double[] {1.02, 0.9, 1.3}) {
      flowsheet.tear.setFlowRate(flowsheet.tear.getFlowRate("kg/hr") * factor, "kg/hr");
      flowsheet.process.run();

      assertTrue(flowsheet.process.solved());
      assertEquals(0.0, flowsheet.massError(), 1.0e-6, "mass error after factor " + factor);
      assertEquals(gasFlow, flowsheet.separator.getGasOutStream().getFlowRate("kg/hr"), 1.0e-5 * gasFlow);
      for (int i = 0; i < 3; i++) {
        flowsheet.process.run();
      }
    }
  }

  /** An unchanged process in calculation order still reuses its accepted state in one pass. */
  @Test
  void orderedFlowsheetNeedsNoExtraPass() {
    Flowsheet ordered = new Flowsheet(false);
    Flowsheet outOfOrder = new Flowsheet(true);

    ordered.process.run();
    outOfOrder.process.run();

    assertEquals(1, ordered.process.getLastRunDiagnostics().getPassCount());
    assertEquals(2, outOfOrder.process.getLastRunDiagnostics().getPassCount());
  }
}
