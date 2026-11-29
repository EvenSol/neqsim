package neqsim.process.equipment.refrigeration;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertNotNull;
import static org.junit.jupiter.api.Assertions.assertTrue;
import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import neqsim.thermo.system.SystemInterface;
import neqsim.thermo.system.SystemSrkMathiasCopeman;

/**
 * Checks the refrigerant parameters in the component database against reference-equation values.
 *
 * <p>
 * The reference points in {@code refrigerant_reference_points.csv} are written by
 * {@code devtools/fit_refrigerant_parameters.py} from CoolProp 8.1.0 at 0.62, 0.75 and 0.88 of the critical
 * temperature. For the blends R410A, R404A and R507A the saturation pressure is the mean of bubble and dew pressure.
 * </p>
 */
class RefrigerantDatabaseTest {
  /**
   * Reads the reference points.
   *
   * @return rows of name, temperature in K, saturation pressure in bara, latent heat in kJ/kg, vapour density in kg/m3
   * and ideal-gas heat capacity at 300 K in J/(mol K)
   * @throws IOException if the resource cannot be read
   */
  private static List<String[]> referencePoints() throws IOException {
    InputStream stream = RefrigerantDatabaseTest.class
        .getResourceAsStream("/neqsim/process/equipment/refrigeration/refrigerant_reference_points.csv");
    assertNotNull(stream, "reference points resource");
    List<String[]> rows = new ArrayList<String[]>();
    BufferedReader reader = new BufferedReader(new InputStreamReader(stream, StandardCharsets.UTF_8));
    try {
      String line = reader.readLine();
      while ((line = reader.readLine()) != null) {
        if (!line.trim().isEmpty()) {
          rows.add(line.split(","));
        }
      }
    } finally {
      reader.close();
    }
    return rows;
  }

  @Test
  void selectedModelReproducesReferenceSaturationProperties() throws IOException {
    List<String[]> rows = referencePoints();
    assertEquals(17 * 3, rows.size());
    for (String[] row : rows) {
      String name = row[0];
      double temperature = Double.parseDouble(row[1]);
      double pressure = Double.parseDouble(row[2]);
      double latent = Double.parseDouble(row[3]);
      double vaporDensity = Double.parseDouble(row[4]);
      RefrigerantFluid fluid = RefrigerantFluid.of(name);
      double reduced = temperature / fluid.getCriticalTemperature();
      String label = name + " at " + temperature + " K";
      assertEquals(pressure, fluid.getSaturationPressure(temperature), 0.005 * pressure, label + " pressure");
      // A cubic equation carries its vapour-volume error into the latent heat; it grows towards the critical point
      // and is largest for the small polar molecules R32 and R410A.
      double latentTolerance = reduced < 0.8 ? 0.035 : 0.055;
      assertEquals(latent, fluid.getLatentHeat(temperature) / 1000.0, latentTolerance * latent, label + " latent heat");
      assertEquals(vaporDensity, fluid.saturatedVapor(temperature).getDensity(), 0.055 * vaporDensity,
          label + " vapour density");
    }
  }

  @Test
  void srkMathiasCopemanAndHeatCapacityFollowTheReference() throws IOException {
    for (String[] row : referencePoints()) {
      String name = row[0];
      double temperature = Double.parseDouble(row[1]);
      double pressure = Double.parseDouble(row[2]);
      SystemInterface srk = new SystemSrkMathiasCopeman(273.15, 1.0);
      srk.addComponent(name, 1.0);
      srk.createDatabase(true);
      srk.setMixingRule(2);
      assertEquals(pressure, RefrigerantFluid.of(name, srk).getSaturationPressure(temperature), 0.006 * pressure,
          name + " SRK Mathias-Copeman pressure at " + temperature + " K");
      double heatCapacity = Double.parseDouble(row[5]);
      assertEquals(heatCapacity, srk.getPhase(0).getComponent(0).getCp0(300.0), 0.005 * heatCapacity,
          name + " ideal-gas heat capacity");
    }
  }

  @Test
  void everyDatabaseRefrigerantRunsACycle() {
    String[] names = {"R22", "R32", "R125", "R143a", "R152a", "R1234yf", "R1234ze(E)", "R245fa", "R1233zd(E)", "R410A",
        "R404A", "R507A", "R134a", "R12", "propane", "propene", "ammonia"};
    for (String name : names) {
      RefrigerationSystem system = new RefrigerationSystem(name + " refrigeration");
      system.setRefrigerant(name);
      system.setCondensingTemperature(40.0, "C");
      system.addLevel("LP", -20.0, "C").addFixedDuty("load", 1000.0, "kW");
      system.addGeometricMeanEconomizer("economizer");
      system.run();
      assertTrue(system.getCOP() > 2.0 && system.getCOP() < 3.6, name + " COP " + system.getCOP());
      assertEquals(0.0, system.getEnergyBalanceResidual(), 1.0, name);
      assertTrue(system.getWarnings().isEmpty(), name + " " + system.getWarnings());
    }
    // R23 and ethylene are low-temperature refrigerants that condense against a warmer cascade stage.
    for (String name : new String[] {"R23", "ethylene"}) {
      RefrigerationSystem system = new RefrigerationSystem(name + " refrigeration");
      system.setRefrigerant(name);
      system.setCondensingTemperature(-25.0, "C");
      system.addLevel("LP", -80.0, "C").addFixedDuty("load", 1000.0, "kW");
      system.run();
      assertTrue(system.getCOP() > 1.5 && system.getCOP() < 3.5, name + " COP " + system.getCOP());
    }
  }

  @Test
  void designationsWithoutTheIsomerSuffixResolve() {
    assertEquals("R1234ze(E)", RefrigerantFluid.of("R1234ze").getComponentName());
    assertEquals("R1233zd(E)", RefrigerantFluid.of("r1233zd").getComponentName());
    assertEquals("R507A", RefrigerantFluid.of("R507").getComponentName());
    assertEquals("R410A", RefrigerantFluid.of("r410a").getComponentName());
  }
}
