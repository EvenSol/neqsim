package neqsim.process.equipment.valve;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;
import java.util.UUID;
import org.junit.jupiter.api.Test;
import neqsim.process.equipment.ProcessEquipmentInterface;
import neqsim.process.equipment.separator.Separator;
import neqsim.process.equipment.splitter.Splitter;
import neqsim.process.equipment.stream.Stream;
import neqsim.process.processmodel.ProcessSystem;
import neqsim.thermo.system.SystemInterface;
import neqsim.thermo.system.SystemSrkEos;

/**
 * Tests that a normally closed blowdown valve empties a vessel after it opens, also when its branch started without
 * flow.
 *
 * @author ESOL
 * @version 1.0
 */
class BlowdownValveTransientFlowTest {
  /** Flare header pressure in bara. */
  private static final double FLARE_PRESSURE = 1.5;
  /** Time step in seconds. */
  private static final double TIME_STEP = 0.5;

  /** Closing inlet valve. */
  private ThrottlingValve inletValve;
  /** Vessel to empty. */
  private Separator vessel;
  /** Valve to the process. */
  private ThrottlingValve processValve;
  /** Valve to the flare. */
  private ThrottlingValve flareValve;
  /** Complete flow sheet. */
  private ProcessSystem process;

  /**
   * Builds a gas vessel with one splitter branch to the process and one to the flare, and starts dynamic calculation.
   *
   * @param flareSplit steady-state split factor to the flare branch
   * @param normallyClosed true for a blowdown valve, false for an ordinary valve
   */
  private void start(double flareSplit, boolean normallyClosed) {
    SystemInterface gas = new SystemSrkEos(300.0, 60.0);
    gas.addComponent("methane", 1.0);
    gas.setMixingRule("classic");
    Stream feed = new Stream("feed", gas);
    feed.setFlowRate(20000.0, "kg/hr");
    inletValve = new ThrottlingValve("XV-101", feed);
    inletValve.setOutletPressure(58.0);
    vessel = new Separator("V-101", inletValve.getOutletStream());
    vessel.setInternalDiameter(1.5);
    vessel.setSeparatorLength(5.0);
    Splitter splitter = new Splitter("Gas Splitter", vessel.getGasOutStream(), 2);
    splitter.setSplitFactors(new double[] {1.0 - flareSplit, flareSplit});
    processValve = new ThrottlingValve("PV-101", splitter.getSplitStream(0));
    processValve.setOutletPressure(30.0);
    if (normallyClosed) {
      BlowdownValve blowdownValve = new BlowdownValve("BD-101", splitter.getSplitStream(1));
      blowdownValve.setOpeningTime(5.0);
      flareValve = blowdownValve;
    } else {
      flareValve = new ThrottlingValve("BD-101", splitter.getSplitStream(1));
    }
    flareValve.setCv(60.0);
    flareValve.setOutletPressure(FLARE_PRESSURE);

    process = new ProcessSystem();
    process.add(feed);
    process.add(inletValve);
    process.add(vessel);
    process.add(splitter);
    process.add(processValve);
    process.add(flareValve);
    process.run();
    vessel.prepareDryGasStartup();
    for (ProcessEquipmentInterface unit : process.getUnitOperations()) {
      unit.setCalculateSteadyState(false);
    }
  }

  /**
   * Advances the process and adds up the mass through one valve.
   *
   * @param seconds simulated time
   * @param valve valve to follow
   * @return mass through the valve in kg
   */
  private double advance(double seconds, ThrottlingValve valve) {
    double mass = 0.0;
    for (int step = 0; step < Math.round(seconds / TIME_STEP); step++) {
      process.runTransient(TIME_STEP, UUID.randomUUID());
      mass += valve.getOutletStream().getFlowRate("kg/hr") * TIME_STEP / 3600.0;
    }
    return mass;
  }

  /**
   * Trips the plant: closes inlet and process valve and activates the blowdown valve.
   */
  private void trip() {
    inletValve.setPercentValveOpening(0.0);
    processValve.setPercentValveOpening(0.0);
    ((BlowdownValve) flareValve).activate();
  }

  /**
   * Reads the vessel pressure.
   *
   * @return pressure in bara
   */
  private double vesselPressure() {
    return vessel.getGasOutStream().getPressure("bara");
  }

  /**
   * Calculates the gas mass from vessel volume and gas density.
   *
   * @return mass in kg
   */
  private double vesselMass() {
    SystemInterface gas = vessel.getGasOutStream().getFluid().clone();
    gas.setTotalNumberOfMoles(1.0);
    gas.initProperties();
    return Math.PI / 4.0 * 1.5 * 1.5 * 5.0 * gas.getDensity("kg/m3");
  }

  /** The vessel reaches the flare pressure from a closed valve, with the same result as with a small starting flow. */
  @Test
  void closedValveEmptiesVesselAfterActivation() {
    double[] pressures = new double[2];
    double[] splits = {0.0, 0.01};
    for (int i = 0; i < splits.length; i++) {
      start(splits[i], true);
      trip();
      advance(60.0, flareValve);
      pressures[i] = vesselPressure();
    }
    assertEquals(pressures[1], pressures[0], 0.02 * pressures[1]);

    advance(240.0, flareValve);
    assertEquals(FLARE_PRESSURE, vesselPressure(), 0.05);
  }

  /** The gas that leaves through the blowdown valve is the gas that the closed vessel loses. */
  @Test
  void blowdownMassEqualsLossOfInventory() {
    start(0.0, true);
    trip();
    // The first steps still carry the flows of the open inlet and process valves.
    advance(2.0, flareValve);
    double massBefore = vesselMass();
    double released = advance(300.0, flareValve);
    assertTrue(released > 250.0, "released " + released);
    assertEquals(massBefore - vesselMass(), released, 0.02 * massBefore);
  }

  /** Without a trip there is no flow, and closing the valve stops the flow again. */
  @Test
  void closedValveHasNoFlow() {
    start(0.0, true);
    assertEquals(0.0, advance(20.0, flareValve), 0.0);

    BlowdownValve blowdownValve = (BlowdownValve) flareValve;
    trip();
    assertTrue(advance(10.0, flareValve) > 0.0);
    blowdownValve.close();
    advance(TIME_STEP, flareValve);
    assertEquals(0.0, advance(10.0, flareValve), 0.0);
    assertTrue(vesselPressure() > 5.0, "vessel must keep its remaining gas");

    blowdownValve.reset();
    blowdownValve.activate();
    assertTrue(advance(10.0, flareValve) > 0.0, "the valve must work again after reset");
  }

  /** An opening that is set by hand gives flow in the same way as an activation. */
  @Test
  void manualOpeningGivesFlow() {
    start(0.0, true);
    flareValve.setPercentValveOpening(50.0);
    assertTrue(advance(5.0, flareValve) > 0.0);
  }

  /** An ordinary open valve on a dry branch stays dry, as before. */
  @Test
  void ordinaryDryValveStaysDry() {
    start(0.0, false);
    assertEquals(0.0, advance(20.0, flareValve), 0.0);
  }
}
