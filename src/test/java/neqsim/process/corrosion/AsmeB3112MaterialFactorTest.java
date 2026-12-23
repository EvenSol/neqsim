package neqsim.process.corrosion;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;
import org.junit.jupiter.api.Test;

/** Tests for {@link AsmeB3112MaterialFactor}. */
class AsmeB3112MaterialFactorTest {
  private static final double BAR_PER_PSI = 1.0 / 14.503774;

  @Test
  void factorMatchesTableForEveryRowAndColumn() {
    double[] pressuresPsig = {1000.0, 2000.0, 2200.0, 2400.0, 2600.0, 2800.0, 3000.0};
    // API 5L grades X52, X60, X70 and X80, with the rounded strengths that NeqSim uses
    double[] yieldStrengths = {358.0, 414.0, 483.0, 552.0};
    double[][] expected = {{1.000, 1.000, 0.954, 0.910, 0.880, 0.840, 0.780},
        {0.874, 0.874, 0.834, 0.796, 0.770, 0.734, 0.682}, {0.776, 0.776, 0.742, 0.706, 0.684, 0.652, 0.606},
        {0.694, 0.694, 0.662, 0.632, 0.610, 0.584, 0.542}};
    for (int row = 0; row < yieldStrengths.length; row++) {
      for (int column = 0; column < pressuresPsig.length; column++) {
        double pressure = Math.min(pressuresPsig[column] * BAR_PER_PSI, AsmeB3112MaterialFactor.MAXIMUM_PRESSURE_BAR);
        assertEquals(expected[row][column], AsmeB3112MaterialFactor.materialFactor(yieldStrengths[row], pressure),
            1.0e-6);
      }
    }
  }

  @Test
  void factorIsLinearBetweenPressures() {
    assertEquals(0.977, AsmeB3112MaterialFactor.materialFactor(358.0, 2100.0 * BAR_PER_PSI), 1.0e-6);
  }

  @Test
  void strengthInOrBetweenGradesUsesTheRowAbove() {
    assertEquals(1.0, AsmeB3112MaterialFactor.materialFactor(360.0, 100.0), 1.0e-12);
    assertEquals(0.874, AsmeB3112MaterialFactor.materialFactor(386.0, 100.0), 1.0e-12);
    assertEquals(0.776, AsmeB3112MaterialFactor.materialFactor(448.0, 100.0), 1.0e-12);
    assertEquals(0.694, AsmeB3112MaterialFactor.materialFactor(555.0, 100.0), 1.0e-12);
  }

  @Test
  void valuesOutsideTheTableAreRefused() {
    for (double strength : new double[] {0.0, -1.0, 556.0, Double.NaN}) {
      assertThrows(IllegalArgumentException.class, () -> AsmeB3112MaterialFactor.materialFactor(strength, 100.0));
    }
    for (double pressure : new double[] {0.0, -10.0, 207.0, Double.NaN}) {
      assertThrows(IllegalArgumentException.class, () -> AsmeB3112MaterialFactor.materialFactor(358.0, pressure));
    }
    assertThrows(IllegalArgumentException.class, () -> AsmeB3112MaterialFactor.temperatureFactor(233.0));
    assertThrows(IllegalArgumentException.class, () -> AsmeB3112MaterialFactor.temperatureFactor(Double.NaN));
  }

  @Test
  void temperatureFactorMatchesTable() {
    assertEquals(1.0, AsmeB3112MaterialFactor.temperatureFactor(-20.0), 1.0e-12);
    assertEquals(1.0, AsmeB3112MaterialFactor.temperatureFactor(121.0), 1.0e-12);
    assertEquals(0.950, AsmeB3112MaterialFactor.temperatureFactor(163.0), 1.0e-9);
    assertEquals(0.900, AsmeB3112MaterialFactor.temperatureFactor(204.0), 1.0e-12);
    assertEquals(0.867, AsmeB3112MaterialFactor.temperatureFactor(232.0), 1.0e-12);
  }
}
