package neqsim.process.fielddevelopment.evaluation;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;
import java.util.LinkedHashMap;
import java.util.Map;
import org.junit.jupiter.api.Test;
import neqsim.process.fielddevelopment.economics.CashFlowEngine;
import neqsim.process.fielddevelopment.economics.FiscalParameters;
import neqsim.process.fielddevelopment.economics.GenericTaxModel;
import neqsim.process.fielddevelopment.evaluation.MonteCarloRunner.DistributionType;
import neqsim.process.fielddevelopment.evaluation.MonteCarloRunner.IterationResult;

/**
 * Checks that {@link MonteCarloRunner} uses every uncertain input and leaves the project of the user alone.
 *
 * @author ESOL
 * @version 1.0
 */
class MonteCarloRunnerTest {
  private static final double DISCOUNT_RATE = 0.08;
  private static final double BASE_CAPEX_MUSD = 500.0;
  private static final long SEED = 42L;

  /**
   * Creates an invented project with UK tax, one investment in 2026 and falling oil production from 2027 to 2034.
   *
   * @param capexMusd investment in MUSD
   * @param productionFactor factor on the production of every year
   * @return project
   */
  private static CashFlowEngine project(double capexMusd, double productionFactor) {
    CashFlowEngine engine = new CashFlowEngine("UK");
    engine.setCapex(capexMusd, 2026);
    engine.setOpexPercentOfCapex(0.0);
    engine.setFixedOpexPerYear(20.0);
    engine.setOilPrice(75.0);
    Map<Integer, Double> oil = new LinkedHashMap<Integer, Double>();
    for (int i = 0; i < 8; i++) {
      oil.put(2027 + i, 3.0e6 * productionFactor * Math.pow(0.86, i));
    }
    engine.setProductionProfile(oil, null, null);
    return engine;
  }

  private static CashFlowEngine baseProject() {
    return project(BASE_CAPEX_MUSD, 1.0);
  }

  /**
   * Runs 1000 trials with one triangular input and checks the results that all inputs have in common.
   *
   * @param name variable name
   * @param low lowest value
   * @param mode most likely value
   * @param high highest value
   * @param npvAtLowest lowest possible NPV from an own calculation
   * @param npvAtHighest highest possible NPV from an own calculation
   * @return runner with results
   */
  private static MonteCarloRunner runAndCheck(String name, double low, double mode, double high, double npvAtLowest,
      double npvAtHighest) {
    CashFlowEngine engine = baseProject();
    double npvBefore = engine.calculateNPV(DISCOUNT_RATE);
    MonteCarloRunner runner = new MonteCarloRunner(engine, SEED);
    runner.addTriangular(name, low, mode, high);
    runner.setIterations(1000);

    assertTrue(runner.run());
    assertEquals(1000, runner.getConvergedCount());
    assertTrue(npvAtLowest < runner.getP10("npv"));
    assertTrue(runner.getP10("npv") < runner.getP50("npv") - 1.0);
    assertTrue(runner.getP50("npv") < runner.getP90("npv") - 1.0);
    assertTrue(runner.getP90("npv") < npvAtHighest);
    assertEquals(npvBefore, engine.calculateNPV(DISCOUNT_RATE), 1.0e-9, "the project of the user must not change");
    return runner;
  }

  @Test
  void oilPriceGivesTheSameSpreadAsBefore() {
    MonteCarloRunner runner = runAndCheck("oilPrice", 60.0, 75.0, 95.0, -19.4, 204.1);
    // Values from NeqSim 3.32.0, where the oil price already worked.
    assertEquals(34.9, runner.getP10("npv"), 0.05);
    assertEquals(89.4, runner.getP50("npv"), 0.05);
    assertEquals(149.1, runner.getP90("npv"), 0.05);
  }

  @Test
  void everyTrialAgreesWithAProjectMadeWithTheSampledInvestment() {
    double npvAtHighCost = project(650.0, 1.0).calculateNPV(DISCOUNT_RATE);
    double npvAtLowCost = project(400.0, 1.0).calculateNPV(DISCOUNT_RATE);
    assertEquals(-17.5, npvAtHighCost, 0.05);
    assertEquals(139.2, npvAtLowCost, 0.05);

    MonteCarloRunner runner = runAndCheck("capex", 400.0, 500.0, 650.0, npvAtHighCost, npvAtLowCost);
    for (IterationResult trial : runner.getResults().subList(0, 20)) {
      double expected = project(trial.getInputs().get("capex"), 1.0).calculateNPV(DISCOUNT_RATE);
      assertEquals(expected, trial.getNpv(), 1.0e-6);
    }
  }

  @Test
  void everyTrialAgreesWithAProjectMadeWithTheSampledProduction() {
    double npvAtLow = project(BASE_CAPEX_MUSD, 0.8).calculateNPV(DISCOUNT_RATE);
    double npvAtHigh = project(BASE_CAPEX_MUSD, 1.2).calculateNPV(DISCOUNT_RATE);

    MonteCarloRunner runner = runAndCheck("productionFactor", 0.8, 1.0, 1.2, npvAtLow, npvAtHigh);
    for (IterationResult trial : runner.getResults().subList(0, 20)) {
      double expected = project(BASE_CAPEX_MUSD, trial.getInputs().get("productionFactor")).calculateNPV(DISCOUNT_RATE);
      assertEquals(expected, trial.getNpv(), 1.0e-6);
    }
  }

  @Test
  void investmentKeepsItsYearsAndProductionFactorCoversGasAndNgl() {
    CashFlowEngine engine = new CashFlowEngine("NO");
    engine.addCapex(100.0, 2026);
    engine.addCapex(300.0, 2027);
    engine.addAnnualProduction(2028, 1.0e6, 4.0e8, 2.0e5);
    engine.addAnnualProduction(2029, 0.8e6, 3.0e8, 1.0e5);
    MonteCarloRunner runner = new MonteCarloRunner(engine, SEED);
    runner.addVariable("capex", DistributionType.FIXED, 800.0, 0.0, 0.0);
    runner.addVariable("productionFactor", DistributionType.FIXED, 1.5, 0.0, 0.0);
    runner.addVariable("gasPrice", DistributionType.FIXED, 0.4, 0.0, 0.0);
    runner.addVariable("opex", DistributionType.FIXED, 0.05, 0.0, 0.0);
    runner.addVariable("fixedOpexPerYear", DistributionType.FIXED, 7.0, 0.0, 0.0);
    runner.setIterations(3);
    assertTrue(runner.run());

    CashFlowEngine expected = new CashFlowEngine("NO");
    expected.addCapex(200.0, 2026);
    expected.addCapex(600.0, 2027);
    expected.addAnnualProduction(2028, 1.5e6, 6.0e8, 3.0e5);
    expected.addAnnualProduction(2029, 1.2e6, 4.5e8, 1.5e5);
    expected.setGasPrice(0.4);
    expected.setOpexPercentOfCapex(0.05);
    expected.setFixedOpexPerYear(7.0);
    // Three equal trials also show that the factors do not pile up from trial to trial.
    for (IterationResult trial : runner.getResults()) {
      assertEquals(expected.calculateNPV(DISCOUNT_RATE), trial.getNpv(), 1.0e-6);
    }
  }

  @Test
  void unknownNamesAreRefusedWithTheListOfAllowedNames() {
    MonteCarloRunner runner = new MonteCarloRunner(baseProject(), SEED);
    for (String name : new String[] {"recoveryFactor", "capexMultiplier", "productionRate", "", null}) {
      IllegalArgumentException error = assertThrows(IllegalArgumentException.class,
          () -> runner.addTriangular(name, 0.8, 1.0, 1.2));
      assertTrue(error.getMessage().contains("productionFactor"), error.getMessage());
    }
  }

  @Test
  void spacesUnderscoresAndCaseInNamesDoNotMatter() {
    double expected = runAndCheck("oilPrice", 60.0, 75.0, 95.0, -19.4, 204.1).getP50("npv");
    for (String name : new String[] {"oil price", "Oil_Price", "OIL-PRICE"}) {
      assertEquals(expected, runAndCheck(name, 60.0, 75.0, 95.0, -19.4, 204.1).getP50("npv"), 1.0e-9);
    }
  }

  @Test
  void theSameInputCanNotBeAddedTwice() {
    MonteCarloRunner runner = new MonteCarloRunner(baseProject(), SEED);
    runner.addUniform("oilPrice", 60.0, 90.0);
    assertThrows(IllegalArgumentException.class, () -> runner.addUniform("oil price", 50.0, 100.0));
  }

  @Test
  void parametersThatDoNotDefineADistributionAreRefused() {
    MonteCarloRunner runner = new MonteCarloRunner(baseProject(), SEED);
    assertThrows(IllegalArgumentException.class, () -> runner.addTriangular("oilPrice", 75.0, 60.0, 95.0));
    assertThrows(IllegalArgumentException.class, () -> runner.addTriangular("oilPrice", 60.0, Double.NaN, 95.0));
    assertThrows(IllegalArgumentException.class, () -> runner.addUniform("oilPrice", 90.0, 60.0));
    assertThrows(IllegalArgumentException.class, () -> runner.addNormal("oilPrice", 75.0, -5.0));
    assertThrows(IllegalArgumentException.class, () -> runner.addVariable("oilPrice", null, 75.0, 0.0, 0.0));
    assertThrows(IllegalArgumentException.class, () -> runner.setIterations(0));
    IllegalArgumentException error = assertThrows(IllegalArgumentException.class,
        () -> runner.addTriangular("opex", 15.0, 20.0, 30.0));
    assertTrue(error.getMessage().contains("fixedOpexPerYear"), error.getMessage());
  }

  @Test
  void triangleWithoutWidthGivesTheBaseCase() {
    MonteCarloRunner runner = new MonteCarloRunner(baseProject(), SEED);
    runner.addTriangular("oilPrice", 75.0, 75.0, 75.0);
    runner.setIterations(100);
    assertTrue(runner.run());
    assertEquals(baseProject().calculateNPV(DISCOUNT_RATE), runner.getP50("npv"), 1.0e-9);
  }

  @Test
  void trialsWithNegativeInvestmentHaveNoResultAndAreReported() {
    MonteCarloRunner runner = new MonteCarloRunner(baseProject(), SEED);
    runner.addNormal("capex", 500.0, 500.0);
    runner.setIterations(1000);

    // About 16 % of this distribution is below zero.
    assertFalse(runner.run());
    assertEquals(840, runner.getConvergedCount(), 40);
    assertTrue(Double.isFinite(runner.getMean("npv")));
    for (IterationResult trial : runner.getResults()) {
      assertEquals(trial.getInputs().get("capex") >= 0.0, trial.isConverged());
      assertEquals(trial.isConverged(), !Double.isNaN(trial.getNpv()));
    }
    assertTrue(runner.generateReport().contains("'capex' is negative"));
  }

  @Test
  void projectWithoutAnythingToScaleIsRefused() {
    CashFlowEngine noInvestment = new CashFlowEngine("UK");
    noInvestment.addAnnualProduction(2027, 1.0e6, 0.0, 0.0);
    MonteCarloRunner investment = new MonteCarloRunner(noInvestment, SEED);
    investment.addUniform("capex", 400.0, 600.0);
    assertThrows(IllegalStateException.class, investment::run);

    CashFlowEngine noProduction = new CashFlowEngine("UK");
    noProduction.setCapex(500.0, 2026);
    MonteCarloRunner production = new MonteCarloRunner(noProduction, SEED);
    production.addUniform("productionFactor", 0.8, 1.2);
    assertThrows(IllegalStateException.class, production::run);
  }

  @Test
  void taxTermsThatAreNotInTheRegistryAreKept() {
    CashFlowEngine engine = baseProject();
    engine.setTaxModel(new GenericTaxModel(FiscalParameters.builder("UK").corporateTaxRate(0.10).build()));
    double expected = engine.calculateNPV(DISCOUNT_RATE);
    assertEquals(expected, engine.copy().calculateNPV(DISCOUNT_RATE), 1.0e-9);

    engine.setTaxModel(new GenericTaxModel(FiscalParameters.builder("INVENTED").corporateTaxRate(0.10).build()));
    MonteCarloRunner runner = new MonteCarloRunner(engine, SEED);
    runner.addVariable("oilPrice", DistributionType.FIXED, 75.0, 0.0, 0.0);
    runner.setIterations(10);
    assertTrue(runner.run());
    assertEquals(engine.calculateNPV(DISCOUNT_RATE), runner.getP50("npv"), 1.0e-9);
  }

  @Test
  void reportSaysThatP10IsTheLowCase() {
    String report = runAndCheck("oilPrice", 60.0, 75.0, 95.0, -19.4, 204.1).generateReport();
    assertTrue(report.contains("low case"), report);
    assertFalse(report.contains("N/A"), report);
  }
}
