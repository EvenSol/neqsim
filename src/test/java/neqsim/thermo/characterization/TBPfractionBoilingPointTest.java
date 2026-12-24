package neqsim.thermo.characterization;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.junit.jupiter.params.provider.ValueSource;
import neqsim.thermo.component.ComponentInterface;
import neqsim.thermo.system.SystemInterface;
import neqsim.thermo.system.SystemSrkEos;
import neqsim.thermodynamicoperations.ThermodynamicOperations;

/**
 * Checks the boiling points of the <code>RiaziDaubert</code> and <code>Cavett</code> TBP models against hydrocarbons
 * with a known normal boiling point, and the volatility that follows from them.
 */
class TBPfractionBoilingPointTest {
  /** Both models that share the light and heavy boiling point correlation. */
  private static final String[] MODELS = {"RiaziDaubert", "Cavett"};

  /**
   * Create an SRK fluid that uses the given TBP model.
   *
   * @param model TBP model name
   * @param temperature temperature in K
   * @return fluid without components
   */
  private static SystemInterface newFluid(String model, double temperature) {
    SystemInterface fluid = new SystemSrkEos(temperature, 1.0);
    fluid.getCharacterization().setTBPModel(model);
    return fluid;
  }

  /**
   * A cut with the molar mass and density of a pure hydrocarbon must behave like that hydrocarbon.
   *
   * @param name hydrocarbon name
   * @param molarMass molar mass in kg/mol
   * @param density specific gravity
   * @param boilingPoint measured normal boiling point in K
   * @param acentricFactor real acentric factor
   * @throws Exception if the bubble point calculation fails
   */
  @ParameterizedTest
  @CsvSource({"n-hexane, 0.08618, 0.664, 341.9, 0.30", "n-heptane, 0.1002, 0.688, 371.6, 0.35",
      "toluene, 0.09214, 0.871, 383.8, 0.26", "n-decane, 0.14228, 0.734, 447.3, 0.49",
      "n-hexadecane, 0.2264, 0.777, 560.0, 0.72"})
  void lightCutsHaveTheVolatilityOfTheRealHydrocarbon(String name, double molarMass, double density,
      double boilingPoint, double acentricFactor) throws Exception {
    for (String model : MODELS) {
      SystemInterface fluid = newFluid(model, boilingPoint);
      fluid.addTBPfraction("cut", 1.0, molarMass, density);
      fluid.setMixingRule("classic");
      ComponentInterface cut = fluid.getPhase(0).getComponent(0);
      assertEquals(boilingPoint, cut.getNormalBoilingPoint(), 10.0, model + " boiling point of " + name);
      assertEquals(acentricFactor, cut.getAcentricFactor(), 0.1, model + " acentric factor of " + name);

      new ThermodynamicOperations(fluid).bubblePointPressureFlash(false);
      assertEquals(1.05, fluid.getPressure(), 0.35, model + " vapour pressure at the real boiling point of " + name);
    }
  }

  /**
   * Cuts from 300 g/mol keep the earlier correlation, which is within 5 K for heavy n-alkanes.
   *
   * @param molarMass molar mass in g/mol
   * @param density specific gravity
   * @param boilingPoint normal boiling point of the n-alkane in K
   */
  @ParameterizedTest
  @CsvSource({"352.7, 0.805, 675.0", "422.8, 0.814, 722.8", "563.1, 0.8205, 795.0"})
  void heavyCutsAreUnchanged(double molarMass, double density, double boilingPoint) {
    double powerLaw = 97.58 * Math.pow(molarMass, 0.3323) * Math.pow(density, 0.04609);
    for (String modelName : MODELS) {
      double calculated = new TBPfractionModel().getModel(modelName).calcTB(molarMass, density);
      assertEquals(powerLaw, calculated, 1e-9);
      assertEquals(boilingPoint, calculated, 5.0);
    }
  }

  /**
   * The boiling point must rise with molar mass without a step. The molar mass is found from the boiling point by
   * bisection, which needs exactly one solution.
   *
   * @param density specific gravity
   */
  @ParameterizedTest
  @ValueSource(doubles = {0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 1.00, 1.05, 1.10})
  void boilingPointRisesWithoutStepsAndCanBeInverted(double density) {
    TBPModelInterface model = new TBPfractionModel().getModel("RiaziDaubert");
    double previous = model.calcTB(70.0, density);
    for (double molarMass = 70.5; molarMass <= 700.0; molarMass += 0.5) {
      double boilingPoint = model.calcTB(molarMass, density);
      double rise = boilingPoint - previous;
      assertTrue(rise > 0.0 && rise < 2.0, "Rise of " + rise + " K at " + molarMass + " g/mol");
      previous = boilingPoint;
    }

    SystemInterface fluid = newFluid("RiaziDaubert", 298.15);
    for (double molarMass : new double[] {90.0, 249.0, 251.0, 275.0, 299.0, 301.0, 450.0}) {
      double boilingPoint = model.calcTB(molarMass, density);
      assertEquals(molarMass / 1000.0, fluid.calculateMolarMassFromDensityAndBoilingPoint(density, boilingPoint), 1e-6);
    }
  }

  /** A measured boiling point is used unchanged, and does not stay in the model for the next cut. */
  @Test
  void suppliedBoilingPointIsUsedUnchanged() {
    for (String model : MODELS) {
      SystemInterface fluid = newFluid(model, 298.15);
      fluid.addTBPfraction4("measured", 1.0, 0.1002, 0.688, 371.6);
      fluid.addTBPfraction("estimated", 1.0, 0.14228, 0.734);
      assertEquals(371.6, fluid.getPhase(0).getComponent(0).getNormalBoilingPoint(), 1e-9);
      assertEquals(447.3, fluid.getPhase(0).getComponent(1).getNormalBoilingPoint(), 10.0);
    }
  }

  /**
   * The light-cut models must give a similar bubble point for the same oil.
   *
   * @throws Exception if the bubble point calculation fails
   */
  @Test
  void bubblePointOfOilAgreesWithTheOtherModels() throws Exception {
    double reference = oilBubblePoint("PedersenSRK");
    for (String model : new String[] {"RiaziDaubert", "Cavett", "Lee-Kesler", "Twu"}) {
      assertEquals(reference, oilBubblePoint(model), 0.2 * reference, model);
    }
  }

  /**
   * Bubble point pressure at 90 °C of an invented oil with cuts from C7 to C25.
   *
   * @param model TBP model name
   * @return bubble point pressure in bara
   * @throws Exception if the bubble point calculation fails
   */
  private static double oilBubblePoint(String model) throws Exception {
    SystemInterface fluid = newFluid(model, 363.15);
    fluid.setPressure(100.0);
    fluid.addComponent("methane", 0.32);
    fluid.addComponent("ethane", 0.06);
    fluid.addComponent("propane", 0.06);
    fluid.addTBPfraction("C7", 0.12, 0.096, 0.738);
    fluid.addTBPfraction("C10", 0.14, 0.134, 0.789);
    fluid.addTBPfraction("C15", 0.14, 0.206, 0.835);
    fluid.addTBPfraction("C25", 0.16, 0.345, 0.885);
    fluid.setMixingRule("classic");
    new ThermodynamicOperations(fluid).bubblePointPressureFlash(false);
    return fluid.getPressure();
  }
}
