package neqsim.process.mechanicaldesign.pipeline;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;
import java.util.Map;
import org.junit.jupiter.api.Test;

/**
 * Tests for HydrogenPipelineDesign class.
 */
public class HydrogenPipelineDesignTest extends neqsim.NeqSimTest {

  @Test
  public void testWallThicknessCalculation() {
    HydrogenPipelineDesign design = new HydrogenPipelineDesign(null);
    design.setOuterDiameter(0.508); // 20 inch
    design.setDesignPressure(100.0);
    design.setDesignTemperature(60.0);
    design.setMaterialGrade("X52");
    design.setHydrogenMoleFraction(1.0);
    design.setDesignFactor(0.50);
    design.setCorrosionAllowance(1.0);
    design.calcDesign();

    double wt = design.getRequiredWallThickness();
    assertTrue(wt > 5.0, "Wall thickness should be > 5 mm for pure H2 at 100 bar");
    assertTrue(wt < 50.0, "Wall thickness should be reasonable");
  }

  @Test
  public void testMaterialCompatibility() {
    // X52 should be compatible
    HydrogenPipelineDesign design = new HydrogenPipelineDesign(null);
    design.setMaterialGrade("X52");
    design.setHydrogenMoleFraction(1.0);
    design.setDesignPressure(100.0);
    design.calcDesign();
    assertTrue(design.isMaterialCompatible(), "X52 should be compatible with H2");

    // X70 should NOT be compatible
    HydrogenPipelineDesign designX70 = new HydrogenPipelineDesign(null);
    designX70.setMaterialGrade("X70");
    designX70.setHydrogenMoleFraction(1.0);
    designX70.setDesignPressure(100.0);
    designX70.calcDesign();
    assertFalse(designX70.isMaterialCompatible(), "X70 should NOT be compatible with H2");
  }

  @Test
  public void testHydrogenDeratingFactor() {
    HydrogenPipelineDesign design = new HydrogenPipelineDesign(null);
    design.setHydrogenMoleFraction(1.0);
    design.setMaterialGrade("X42");
    design.setDesignPressure(100.0);
    design.calcDesign();
    assertEquals(1.0, design.getHydrogenDeratingFactor(), 0.01);

    design.setMaterialGrade("X65");
    design.calcDesign();
    assertEquals(0.776, design.getHydrogenDeratingFactor(), 1.0e-9);
  }

  @Test
  public void testPartialHydrogenBlend() {
    // ASME B31.12 does not reduce the effect for blends
    HydrogenPipelineDesign design = new HydrogenPipelineDesign(null);
    design.setMaterialGrade("X65");
    design.setDesignPressure(100.0);
    design.setHydrogenMoleFraction(0.20);
    design.calcDesign();

    assertEquals(0.776, design.getHydrogenDeratingFactor(), 1.0e-9);

    design.setHydrogenMoleFraction(0.09);
    design.calcDesign();
    assertEquals(1.0, design.getHydrogenDeratingFactor(), 1.0e-12);
    assertTrue(design.getDesignResults().get("hydrogenDeratingFactorBasis").toString().startsWith("Not applied"));
  }

  @Test
  public void testPermeationRate() {
    HydrogenPipelineDesign design = new HydrogenPipelineDesign(null);
    design.setOuterDiameter(0.508);
    design.setMaterialGrade("X52");
    design.setDesignPressure(100.0);
    design.setHydrogenMoleFraction(1.0);
    design.calcDesign();

    double permeation = design.getPermeationRate();
    assertTrue(permeation > 0, "Permeation through steel should be > 0");
    assertTrue(permeation < 1e-5, "Permeation should be small");
  }

  @Test
  public void testDesignResults() {
    HydrogenPipelineDesign design = new HydrogenPipelineDesign(null);
    design.setOuterDiameter(0.508);
    design.setDesignPressure(100.0);
    design.setDesignTemperature(60.0);
    design.setMaterialGrade("X52");
    design.setHydrogenMoleFraction(1.0);
    design.calcDesign();

    Map<String, Object> results = design.getDesignResults();
    assertTrue(results.containsKey("requiredWallThickness_mm"));
    assertTrue(results.containsKey("designStandard"));
    assertEquals("ASME B31.12", results.get("designStandard"));
  }

  private static HydrogenPipelineDesign design(String grade, double hydrogenFraction, double pressureBara) {
    HydrogenPipelineDesign design = new HydrogenPipelineDesign(null);
    design.setOuterDiameter(0.508);
    design.setMaterialGrade(grade);
    design.setHydrogenMoleFraction(hydrogenFraction);
    design.setDesignPressure(pressureBara);
    return design;
  }

  @Test
  public void testWallThicknessWithPublishedFactors() {
    // Hand calculation: t = P D / (2 S F Hf) + 1 mm, with F = 0.5
    String[] grades = {"X65", "X65", "X52", "X60", "X52"};
    double[] fractions = {0.2, 1.0, 1.0, 1.0, 1.0};
    double[] pressures = {100.0, 100.0, 200.0, 100.0, 100.0};
    double[] expected = {15.6, 15.6, 35.9, 15.0, 15.2};
    for (int i = 0; i < grades.length; i++) {
      HydrogenPipelineDesign design = design(grades[i], fractions[i], pressures[i]);
      design.calcDesign();
      assertEquals(expected[i], design.getRequiredWallThickness(), 0.01 * expected[i]);
      assertEquals(design.getRequiredWallThickness() / 1000.0, design.getWallThickness(), 1.0e-12);
    }
  }

  @Test
  public void testGradeSpellings() {
    for (String text : new String[] {"X65", "x65", " API 5L X65 ", "API-5L-X65", "Grade X65", "L450", "X65 PSL2"}) {
      HydrogenPipelineDesign design = design(text, 1.0, 100.0);
      assertEquals("X65", design.getMaterialGrade());
      assertEquals(448.0, design.getSmys(), 1.0e-12);
    }
    assertEquals(241.0, design("API 5L Grade B", 1.0, 100.0).getSmys(), 1.0e-12);
  }

  @Test
  public void testX80HasItsOwnStrengthAndIsNotCompatible() {
    HydrogenPipelineDesign design = design("X80", 0.5, 100.0);
    design.calcDesign();
    assertEquals(552.0, design.getSmys(), 1.0e-12);
    assertFalse(design.isMaterialCompatible());
  }

  @Test
  public void testUnknownGradeIsRefusedAndKeepsTheOldOne() {
    HydrogenPipelineDesign design = design("X65", 1.0, 100.0);
    for (String text : new String[] {"X100", "316L", "", null}) {
      assertThrows(IllegalArgumentException.class, () -> design.setMaterialGrade(text));
    }
    assertEquals("X65", design.getMaterialGrade());
    assertEquals(448.0, design.getSmys(), 1.0e-12);
  }

  @Test
  public void testWrongInputIsRefusedAndClearsResults() {
    for (double fraction : new double[] {20.0, -0.1, Double.NaN}) {
      HydrogenPipelineDesign design = design("X52", 1.0, 100.0);
      design.calcDesign();
      design.setHydrogenMoleFraction(fraction);
      assertThrows(IllegalArgumentException.class, design::calcDesign);
      assertTrue(Double.isNaN(design.getRequiredWallThickness()));
      assertFalse(design.isMaterialCompatible());
    }
    for (double pressure : new double[] {-10.0, 0.0, 210.0, Double.NaN}) {
      assertThrows(IllegalArgumentException.class, () -> design("X52", 1.0, pressure).calcDesign());
    }
  }

  @Test
  public void testTemperatureFactorThickensWall() {
    HydrogenPipelineDesign cold = design("X52", 1.0, 100.0);
    cold.calcDesign();
    HydrogenPipelineDesign hot = design("X52", 1.0, 100.0);
    hot.setDesignTemperature(204.0);
    hot.calcDesign();
    assertEquals(0.90, hot.getTemperatureDeratingFactor(), 1.0e-12);
    assertEquals((cold.getRequiredWallThickness() - 1.0) / 0.90, hot.getRequiredWallThickness() - 1.0, 1.0e-9);

    hot.setDesignTemperature(250.0);
    assertThrows(IllegalArgumentException.class, hot::calcDesign);
  }

  @Test
  public void testPermeationFollowsSievertsLaw() {
    HydrogenPipelineDesign pure = design("X52", 1.0, 100.0);
    pure.calcDesign();
    // 1.5e-4 exp(-39300 / (8.314 * 333.15)) mol/(m s MPa^0.5) * sqrt(10 MPa) / wall
    double permeability = 1.5e-4 * Math.exp(-39300.0 / (8.314462618 * 333.15));
    double expected = permeability * Math.sqrt(10.0) / (pure.getRequiredWallThickness() / 1000.0);
    assertEquals(expected, pure.getPermeationRate(), 1.0e-9 * expected);

    HydrogenPipelineDesign blend = design("X52", 0.25, 100.0);
    blend.calcDesign();
    assertEquals(0.5 * pure.getPermeationRate(), blend.getPermeationRate(), 1.0e-12 * expected);

    HydrogenPipelineDesign none = design("X52", 0.0, 100.0);
    none.calcDesign();
    assertEquals(0.0, none.getPermeationRate(), 0.0);
  }
}
