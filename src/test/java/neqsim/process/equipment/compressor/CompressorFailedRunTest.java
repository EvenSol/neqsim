package neqsim.process.equipment.compressor;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;
import java.util.function.Consumer;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import neqsim.process.equipment.stream.Stream;
import neqsim.process.processmodel.ProcessSystem;
import neqsim.thermo.system.SystemInterface;
import neqsim.thermo.system.SystemSrkEos;

/**
 * A refused compressor run must not change the result of the next run, nor mix old and new results
 * (EvenSol/NeqSim-Colab#715).
 *
 * @author Even Solbraa
 * @version 1.0
 */
class CompressorFailedRunTest {
  /** Accepted difference between two calculations of the same state, relative. */
  private static final double SAME = 1.0e-9;

  /** Creates 50 t/h of gas at 30 bara and 30 °C. */
  private static Stream feed() {
    SystemInterface gas = new SystemSrkEos(303.15, 30.0);
    gas.addComponent("methane", 0.90);
    gas.addComponent("ethane", 0.07);
    gas.addComponent("propane", 0.03);
    gas.setMixingRule("classic");
    Stream feed = new Stream("feed", gas);
    feed.setFlowRate(50000.0, "kg/hr");
    feed.run();
    return feed;
  }

  /** Creates a compressor with 75 % isentropic efficiency. */
  private static Compressor compressor() {
    Compressor compressor = new Compressor("K1", feed());
    compressor.setIsentropicEfficiency(0.75);
    return compressor;
  }

  /** Results that must describe one and the same state. */
  private static double[] results(Compressor compressor) {
    return new double[] {compressor.getPower("kW"), compressor.getPolytropicFluidHead(),
        compressor.getActualCompressionRatio(), compressor.getOutletStream().getTemperature("K"),
        compressor.getOutletStream().getPressure("bara"), compressor.getOutletStream().getThermoSystem().getEnthalpy(),
        compressor.getIsentropicEfficiency(), compressor.getSpeed()};
  }

  /** Runs good, refused and good again, and compares the results after each run with the first one. */
  private static void assertRecovers(Compressor compressor, Consumer<Compressor> good, Consumer<Compressor> bad) {
    good.accept(compressor);
    compressor.run();
    double[] expected = results(compressor);
    assertTrue(expected[0] > 0.0);

    bad.accept(compressor);
    assertThrows(RuntimeException.class, compressor::run);
    assertTrue(compressor.needRecalculation(), "a refused run is not an accepted result");

    good.accept(compressor);
    assertTrue(compressor.needRecalculation(), "the good value must be calculated again");
    // The refused run must not leave a mixture of old outlet and new compressor fluid.
    assertEquals(expected[0], compressor.getPower("kW"), Math.abs(expected[0]) * SAME);
    compressor.run();
    double[] actual = results(compressor);
    for (int i = 0; i < expected.length; i++) {
      assertEquals(expected[i], actual[i], Math.abs(expected[i]) * SAME, "result " + i);
    }
    assertFalse(compressor.needRecalculation(), "an accepted result is kept");
  }

  @ParameterizedTest
  @ValueSource(doubles = {-5.0, 0.0, Double.NaN, Double.POSITIVE_INFINITY})
  void sameResultAfterRefusedPressure(double refused) {
    assertRecovers(compressor(), k -> k.setOutletPressure(90.0, "bara"), k -> k.setOutletPressure(refused, "bara"));
  }

  @ParameterizedTest
  @ValueSource(strings = {"schultz", "detailed", "ideal_inlet_properties", "sandberg_colby", "default"})
  void sameResultForEachPolytropicMethod(String method) {
    Compressor compressor = compressor();
    compressor.setUsePolytropicCalc(true);
    compressor.setPolytropicEfficiency(0.78);
    compressor.setPolytropicMethod(method);
    assertRecovers(compressor, k -> k.setOutletPressure(90.0, "bara"), k -> k.setOutletPressure(-5.0, "bara"));
  }

  @Test
  void sameResultAfterRefusedRatioAndTemperature() {
    assertRecovers(compressor(), k -> k.setCompressionRatio(3.0), k -> k.setCompressionRatio(-3.0));
    Compressor measured = compressor();
    measured.setOutletPressure(90.0, "bara");
    assertRecovers(measured, k -> k.setOutTemperature(410.0), k -> k.setOutTemperature(-10.0));
  }

  @Test
  void sameResultWithPerformanceMap() {
    Compressor fixedSpeed = compressorWithMap();
    assertRecovers(fixedSpeed, k -> k.setSpeed(9000.0), k -> k.setSpeed(Double.NaN));

    Compressor solvedSpeed = compressorWithMap();
    solvedSpeed.setSpeed(9000.0);
    solvedSpeed.setSolveSpeed(true);
    solvedSpeed.setOutletPressure(65.0, "bara");
    solvedSpeed.run();
    double power = solvedSpeed.getPower("kW");
    solvedSpeed.setOutletPressure(-5.0, "bara");
    assertThrows(RuntimeException.class, solvedSpeed::run);
    assertFalse(solvedSpeed.isSpeedSolveConverged());
    solvedSpeed.setOutletPressure(65.0, "bara");
    solvedSpeed.run();
    assertTrue(solvedSpeed.isSpeedSolveConverged());
    // The speed search starts from the last speed, so only its tolerance of 0.001 bar is reproduced.
    assertEquals(power, solvedSpeed.getPower("kW"), power * 1.0e-4);
  }

  /** Creates a compressor with an invented map for three speeds. */
  private static Compressor compressorWithMap() {
    Compressor compressor = compressor();
    compressor.setUsePolytropicCalc(true);
    double[][] flow = {{2400, 2900, 3400, 3900}, {2700, 3262, 3825, 4387}, {3000, 3625, 4250, 4875}};
    double[][] head = {{96, 90, 80, 64}, {121.5, 113.9, 101.25, 81}, {150, 140.6, 125, 100}};
    double[][] efficiency = {{74, 78, 79, 73}, {74, 78, 79, 73}, {74, 78, 79, 73}};
    compressor.getCompressorChart().setCurves(new double[0], new double[] {8000, 9000, 10000}, flow, head, efficiency);
    compressor.getCompressorChart().setHeadUnit("kJ/kg");
    return compressor;
  }

  @Test
  void refusalNamesCompressorAndValue() {
    Compressor compressor = compressor();
    compressor.setOutletPressure(-5.0, "barg");
    IllegalArgumentException error = assertThrows(IllegalArgumentException.class, compressor::run);
    assertTrue(error.getMessage().contains("K1"), error.getMessage());
    assertTrue(error.getMessage().contains("-5.0 barg"), error.getMessage());

    // Below atmospheric pressure is a valid setpoint, also when the number is negative.
    compressor.getInletStream().setPressure(0.3, "bara");
    compressor.getInletStream().run();
    compressor.setOutletPressure(-0.5, "barg");
    compressor.run();
    assertTrue(compressor.getPower("kW") > 0.0);
  }

  @Test
  void firstRunThatIsRefusedGivesNoPower() {
    ProcessSystem process = new ProcessSystem();
    Compressor compressor = compressor();
    process.add(compressor.getInletStream());
    process.add(compressor);
    compressor.setOutletPressure(-5.0, "bara");
    assertThrows(RuntimeException.class, process::run);
    assertTrue(Double.isNaN(compressor.getPower("kW")));
    assertFalse(process.getReport_json().isEmpty(), "a report can still be written");

    compressor.setOutletPressure(90.0, "bara");
    process.run();
    assertTrue(compressor.getPower("kW") > 0.0);
  }

  @Test
  void pressureThatFollowsFromPowerNeedsNoSetpoint() {
    Compressor compressor = new Compressor("K1", feed());
    compressor.setUsePolytropicCalc(true);
    compressor.setPolytropicEfficiency(0.8);
    compressor.setCalcPressureOut(true);
    compressor.setPower(2.0e6);
    compressor.run();
    assertEquals(2000.0, compressor.getPower("kW"), 0.1);
    assertTrue(compressor.getOutletStream().getPressure("bara") > 30.0);
  }

  @Test
  void streamCalculatesAgainAfterRefusedTemperature() {
    ProcessSystem process = new ProcessSystem();
    Stream feed = feed();
    process.add(feed);
    process.run();
    double enthalpy = feed.getThermoSystem().getEnthalpy();
    feed.setTemperature(Double.NaN, "K");
    assertThrows(RuntimeException.class, process::run);
    feed.setTemperature(303.15, "K");
    process.run();
    assertEquals(enthalpy, feed.getThermoSystem().getEnthalpy(), Math.abs(enthalpy) * SAME);
  }
}
