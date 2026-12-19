package neqsim.thermodynamicoperations.flashops;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;
import org.junit.jupiter.api.Test;
import neqsim.thermo.system.SystemInterface;
import neqsim.thermo.system.SystemSrkEos;
import neqsim.thermodynamicoperations.ThermodynamicOperations;

/**
 * Tests absolute and molar volume unit handling for TV and PV flashes.
 *
 * @author OpenAI
 * @version 1.0
 */
class TVPVFlashVolumeUnitsTest {
  private static final String[] VOLUME_UNITS = {"m3", "L", "cm3", "m3/mol"};
  private static final double TEMPERATURE_K = 288.15;

  /**
   * Checks that each volume unit produces the same TV result at different total mole amounts.
   */
  @Test
  void testTvFlashVolumeUnitsAtMultipleMoleAmounts() {
    double[] moleAmounts = {1.0, 3.5};
    for (double moles : moleAmounts) {
      SystemInterface reference = createGas(moles, TEMPERATURE_K, 70.0);
      double volumeM3 = reference.getVolume("m3");
      for (String unit : VOLUME_UNITS) {
        SystemInterface system = createGas(moles, TEMPERATURE_K, 30.0);
        new ThermodynamicOperations(system).TVflash(volumeInUnit(volumeM3, moles, unit), unit);
        assertEquals(70.0, system.getPressure("bara"), 0.05, unit + " at " + moles + " mol");
        assertEquals(volumeM3, system.getVolume("m3"), volumeM3 * 1.0e-8, unit + " at " + moles + " mol");
      }
    }
  }

  /**
   * Checks that each volume unit produces the same PV result at different total mole amounts.
   */
  @Test
  void testPvFlashVolumeUnitsAtMultipleMoleAmounts() {
    double[] moleAmounts = {1.0, 3.5};
    for (double moles : moleAmounts) {
      SystemInterface reference = createGas(moles, TEMPERATURE_K, 30.0);
      double volumeM3 = reference.getVolume("m3");
      for (String unit : VOLUME_UNITS) {
        SystemInterface system = createGas(moles, 320.0, 30.0);
        new ThermodynamicOperations(system).PVflash(volumeInUnit(volumeM3, moles, unit), unit);
        assertEquals(TEMPERATURE_K, system.getTemperature(), 0.05, unit + " at " + moles + " mol");
        assertEquals(volumeM3, system.getVolume("m3"), volumeM3 * 1.0e-8, unit + " at " + moles + " mol");
      }
    }
  }

  /**
   * Checks that unknown unit strings are rejected by both unit-bearing APIs.
   */
  @Test
  void testUnknownVolumeUnitsAreRejected() {
    SystemInterface system = createGas(1.0, TEMPERATURE_K, 30.0);
    ThermodynamicOperations operations = new ThermodynamicOperations(system);
    assertThrows(IllegalArgumentException.class, () -> operations.TVflash(1.0, "ft3"));
    assertThrows(IllegalArgumentException.class, () -> operations.PVflash(1.0, "ft3"));
    assertThrows(IllegalArgumentException.class, () -> operations.TVflash(1.0, null));
    assertThrows(IllegalArgumentException.class, () -> operations.PVflash(1.0, null));
  }

  /**
   * Checks that a TV flash stalled at its pressure limit does not report convergence.
   */
  @Test
  void testTvFlashPressureLimitResidualIsNotConverged() {
    SystemInterface system = createGas(1.0, TEMPERATURE_K, 30.0);
    ThermodynamicOperations operations = new ThermodynamicOperations(system);
    operations.TVflash(1.0e-7, "m3/mol");
    TVflash flash = (TVflash) operations.getOperation();

    assertFalse(flash.isConverged());
    assertEquals(1000.0, system.getPressure("bara"), 1.0e-8);
    assertTrue(Math.abs(flash.calcdQdV()) > 1.0e-9);
  }

  /**
   * Creates and flashes a methane system with a specified total amount.
   *
   * @param moles total methane amount in mol
   * @param temperature temperature in K
   * @param pressure pressure in bara
   * @return flashed methane system
   */
  private SystemInterface createGas(double moles, double temperature, double pressure) {
    SystemInterface system = new SystemSrkEos(temperature, pressure);
    system.addComponent("methane", moles);
    system.setMixingRule("classic");
    new ThermodynamicOperations(system).TPflash();
    return system;
  }

  /**
   * Converts the same total volume to a specified input unit.
   *
   * @param volumeM3 total volume in m3
   * @param moles total amount in mol
   * @param unit target volume unit
   * @return volume expressed in the requested unit
   */
  private double volumeInUnit(double volumeM3, double moles, String unit) {
    switch (unit) {
    case "m3":
      return volumeM3;
    case "L":
      return volumeM3 * 1000.0;
    case "cm3":
      return volumeM3 * 1.0e6;
    case "m3/mol":
      return volumeM3 / moles;
    default:
      throw new IllegalArgumentException("Unexpected test volume unit: " + unit);
    }
  }
}
