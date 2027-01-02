package neqsim.thermo.util.readwrite;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertSame;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import neqsim.physicalproperties.methods.methodinterface.ViscosityInterface;
import neqsim.thermo.phase.PhaseType;
import neqsim.thermo.system.SystemInterface;
import neqsim.thermo.system.SystemPrEos;
import neqsim.thermodynamicoperations.ThermodynamicOperations;

/**
 * Checks model settings that an E300 file cannot hold directly: volume correction off, and viscosity models without an
 * E300 keyword. The fluid is invented.
 */
class EclipseFluidReadWriteModelSettingsTest {
  private static final double TEMPERATURE_K = 380.15;
  private static final String WARNING = "-- WARNING:";

  @TempDir
  Path folder;

  @ParameterizedTest
  @ValueSource(doubles = {400.0, 100.0})
  void fluidWithoutVolumeCorrectionKeepsItsDensities(double pressure) throws IOException {
    SystemInterface original = blackOil();
    original.useVolumeCorrection(false);

    String deck = EclipseFluidReadWrite.toE300String(original, 107.0);
    SystemInterface imported = read(deck);

    assertTrue(Arrays.stream(values(deck, "SSHIFT")).allMatch(shift -> shift == 0.0));
    assertTrue(Arrays.stream(values(deck, "SSHIFTS")).allMatch(shift -> shift == 0.0));
    assertTrue(deck.contains("volume correction is off"));
    assertSameDensities(original, imported, pressure);
  }

  @Test
  void waterWithoutVolumeCorrectionKeepsItsDensity() throws IOException {
    SystemInterface original = blackOil();
    original.addComponent("water", 0.5);
    original.setMixingRule(2);
    original.setMultiPhaseCheck(true);
    original.useVolumeCorrection(false);

    SystemInterface imported = read(EclipseFluidReadWrite.toE300String(original, 107.0));

    assertSameDensities(original, imported, 100.0);
    assertTrue(original.hasPhaseType(PhaseType.AQUEOUS));
  }

  @Test
  void fluidWithVolumeCorrectionStillExportsItsShifts() {
    String deck = EclipseFluidReadWrite.toE300String(blackOil(), 107.0);

    assertTrue(Arrays.stream(values(deck, "SSHIFT")).anyMatch(shift -> shift != 0.0));
    assertFalse(deck.contains("volume correction is off"));
  }

  @Test
  void frictionTheoryGivesWarningAndLeavesTheFluidUnchanged() throws IOException {
    SystemInterface original = blackOil();
    flash(original, 100.0);
    selectViscosityModel(original, "friction theory");
    PhaseType firstPhase = original.getPhase(0).getType();
    ViscosityInterface model = original.getPhase(0).getPhysicalProperties().getViscosityModel();

    Path file = folder.resolve("friction.e300");
    EclipseFluidReadWrite.write(original, file.toString(), 107.0);
    String deck = Files.readString(file, StandardCharsets.UTF_8);

    assertEquals(1, warnings(deck));
    assertTrue(deck.contains("FrictionTheoryViscosityMethod has no E300 keyword"));
    assertEquals(firstPhase, original.getPhase(0).getType());
    assertSame(model, original.getPhase(0).getPhysicalProperties().getViscosityModel());
    // The comment must not disturb a reader of the file.
    assertSameDensities(original, read(deck), 100.0);
  }

  @Test
  void frictionTheorySelectedForGasIsFoundAfterTheFluidBecameOil() {
    SystemInterface fluid = blackOil();
    for (int p = 0; p < fluid.getMaxNumberOfPhases(); p++) {
      fluid.getPhase(p).setType(PhaseType.GAS);
    }
    selectViscosityModel(fluid, "friction theory");
    for (int p = 0; p < fluid.getMaxNumberOfPhases(); p++) {
      fluid.getPhase(p).setType(PhaseType.OIL);
    }

    assertEquals(1, warnings(EclipseFluidReadWrite.toE300String(fluid, 107.0)));
  }

  @Test
  void tunedPedersenFactorsGiveWarning() {
    SystemInterface fluid = blackOil();
    selectViscosityModel(fluid, "PFCT");
    assertEquals(0, warnings(EclipseFluidReadWrite.toE300String(fluid, 107.0)));

    fluid.getPhase(0).getPhysicalProperties().setCspViscosityCorrectionFactor(0, 1.3);
    String deck = EclipseFluidReadWrite.toE300String(fluid, 107.0);

    assertEquals(1, warnings(deck));
    assertTrue(deck.contains("tuned correction factors"));
  }

  @ParameterizedTest
  @ValueSource(strings = {"LBC", "PFCT"})
  void exportedViscosityModelsGiveNoWarning(String model) {
    SystemInterface fluid = blackOil();
    flash(fluid, 100.0);
    for (int p = 0; p < fluid.getMaxNumberOfPhases(); p++) {
      for (PhaseType type : new PhaseType[] {PhaseType.GAS, PhaseType.OIL}) {
        fluid.getPhase(p).setType(type);
        fluid.getPhase(p).getPhysicalProperties().setViscosityModel(model);
      }
    }

    String deck = EclipseFluidReadWrite.toE300String(fluid, 107.0);

    assertEquals(0, warnings(deck));
    assertFalse(deck.contains("-- NOTE:"));
  }

  @Test
  void defaultModelsOfAWetFluidGiveANoteButNoWarning() {
    SystemInterface fluid = blackOil();
    fluid.addComponent("water", 0.5);
    fluid.setMixingRule(2);
    fluid.setMultiPhaseCheck(true);
    flash(fluid, 100.0);
    assertTrue(fluid.hasPhaseType(PhaseType.AQUEOUS));

    String deck = EclipseFluidReadWrite.toE300String(fluid, 107.0);

    assertEquals(0, warnings(deck));
    assertTrue(deck.contains("-- NOTE: NeqSim used PFCT-Heavy-Oil"));
  }

  private static SystemInterface blackOil() {
    SystemInterface fluid = new SystemPrEos(TEMPERATURE_K, 400.0);
    fluid.addComponent("nitrogen", 0.005);
    fluid.addComponent("CO2", 0.03);
    fluid.addComponent("methane", 0.4);
    fluid.addComponent("ethane", 0.06);
    fluid.addComponent("propane", 0.05);
    fluid.addComponent("n-butane", 0.04);
    fluid.addComponent("n-pentane", 0.025);
    fluid.addTBPfraction("C7", 0.08, 0.096, 0.74);
    fluid.addPlusFraction("C10", 0.26, 0.30, 0.90);
    fluid.getCharacterization().getLumpingModel().setNumberOfPseudoComponents(5);
    fluid.getCharacterization().characterisePlusFraction();
    fluid.setMixingRule(2);
    return fluid;
  }

  private static void selectViscosityModel(SystemInterface fluid, String model) {
    for (int p = 0; p < fluid.getMaxNumberOfPhases(); p++) {
      fluid.getPhase(p).getPhysicalProperties().setViscosityModel(model);
    }
  }

  private static void flash(SystemInterface fluid, double pressure) {
    fluid.setTemperature(TEMPERATURE_K);
    fluid.setPressure(pressure);
    new ThermodynamicOperations(fluid).TPflash();
    fluid.initProperties();
  }

  private SystemInterface read(String deck) throws IOException {
    Path file = folder.resolve("deck.e300");
    Files.writeString(file, deck, StandardCharsets.UTF_8);
    return EclipseFluidReadWrite.read(file.toString());
  }

  private static void assertSameDensities(SystemInterface expected, SystemInterface actual, double pressure) {
    flash(expected, pressure);
    flash(actual, pressure);
    assertEquals(expected.getNumberOfPhases(), actual.getNumberOfPhases());
    for (int p = 0; p < expected.getNumberOfPhases(); p++) {
      double density = expected.getPhase(p).getDensity("kg/m3");
      assertEquals(density, actual.getPhase(p).getDensity("kg/m3"), 1.0e-4 * density);
    }
  }

  private static long warnings(String deck) {
    return deck.lines().filter(line -> line.startsWith(WARNING)).count();
  }

  private static double[] values(String deck, String keyword) {
    return deck.lines().dropWhile(line -> !line.equals(keyword)).skip(1).takeWhile(line -> !line.startsWith("/"))
        .mapToDouble(Double::parseDouble).toArray();
  }
}
