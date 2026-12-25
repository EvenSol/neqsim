package neqsim.process.fielddevelopment.economics;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.util.Arrays;
import neqsim.process.fielddevelopment.economics.CashFlowEngine.AnnualCashFlow;
import neqsim.process.fielddevelopment.economics.CashFlowEngine.CashFlowResult;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.junit.jupiter.params.provider.ValueSource;

/**
 * Tests that royalty and the state's share of profit oil are taken out of the project cash flow.
 *
 * @author ESOL
 * @version 1.0
 */
class CashFlowRoyaltyAndProductionSharingTest {
  private static final double DISCOUNT_RATE = 0.08;
  private static final double CAPEX_MUSD = 600.0;
  private static final double OPEX_MUSD = 40.0;
  private static final double OIL_MMBBL = 5.0;
  private static final double OIL_PRICE = 75.0;
  private static final int FIRST_YEAR = 2027;
  private static final int LAST_YEAR = 2035;

  /**
   * Adds the invented project to an engine: investment in the first year, then eight years of level production.
   *
   * @param engine engine with the tax model to test
   * @return the same engine
   */
  private static CashFlowEngine withProject(CashFlowEngine engine) {
    engine.setCapex(CAPEX_MUSD, FIRST_YEAR);
    engine.setOpexPercentOfCapex(0.0);
    engine.setFixedOpexPerYear(OPEX_MUSD);
    engine.setOilPrice(OIL_PRICE);
    engine.setOilTariff(0.0);
    for (int year = FIRST_YEAR + 1; year <= LAST_YEAR; year++) {
      engine.addAnnualProduction(year, OIL_MMBBL * 1.0e6, 0.0, 0.0);
    }
    return engine;
  }

  /**
   * Builds production sharing terms without tax, so that the split can be checked by hand.
   *
   * @param costRecoveryLimit cost recovery limit
   * @param stateShare the state's share of profit oil
   * @return tax model with the terms
   */
  private static TaxModel sharingTerms(double costRecoveryLimit, double stateShare) {
    return new GenericTaxModel(FiscalParameters.builder("TEST-PSC")
        .fiscalSystemType(FiscalParameters.FiscalSystemType.PSC).corporateTaxRate(0.0).royaltyRate(0.10)
        .costRecoveryLimit(costRecoveryLimit).profitSharing(stateShare, 1.0 - stateShare)
        .depreciation(FiscalParameters.DepreciationMethod.STRAIGHT_LINE, 5).build());
  }

  /**
   * Compares the NPV with yearly sums made outside NeqSim: the old cash flow minus royalty rate times revenue.
   *
   * @param country country code
   * @param npv expected NPV in MUSD
   * @param royalty expected total royalty in MUSD
   */
  @ParameterizedTest
  @CsvSource({"US-GOM, 620, 562.5", "CA-AB, 404, 750", "AE, 307, 600", "BR, 590, 300", "KZ, 196, 150"})
  void royaltyIsPaidFromTheCashFlow(String country, double npv, double royalty) {
    CashFlowResult result = withProject(new CashFlowEngine(country)).calculate(DISCOUNT_RATE);
    assertEquals(npv, result.getNpv(), 0.6);
    assertEquals(royalty, result.getTotalRoyalty(), 1.0e-9);
    assertEquals(0.0, result.getTotalStateProfitShare(), 0.0);
  }

  /** Follows one year of the Brazilian case by hand. */
  @Test
  void brazilianYearAgreesWithHandCalculation() {
    CashFlowResult result = withProject(new CashFlowEngine("BR")).calculate(DISCOUNT_RATE);
    AnnualCashFlow year2028 = result.getAnnualCashFlows().get(1);
    // Tax base: 375 revenue - 37.5 royalty - 40 opex - 60 depreciation - 100 loss from 2027
    assertEquals(37.5, year2028.getRoyalty(), 1.0e-9);
    assertEquals(0.34 * 137.5, year2028.getTotalTax(), 1.0e-9);
    assertEquals(250.75, year2028.getAfterTaxCashFlow(), 1.0e-9);
    assertEquals(1128.0, sumOfCashFlow(result), 1.0e-9);
  }

  /** Countries without royalty and production sharing keep their results. */
  @ParameterizedTest
  @CsvSource({"NO, 241.49", "UK, 672.81", "AU, 295.80"})
  void countriesWithoutRoyaltyAreUnchanged(String country, double npvBefore) {
    CashFlowResult result = withProject(new CashFlowEngine(country)).calculate(DISCOUNT_RATE);
    assertEquals(npvBefore, result.getNpv(), 0.005);
    assertEquals(0.0, result.getTotalRoyalty(), 0.0);
  }

  /** What the state and the contractor get must add up to the project value, for every country and year. */
  @Test
  void everyYearAddsUpForEveryCountry() {
    for (String country : TaxModelRegistry.getAvailableCountries()) {
      CashFlowResult result = withProject(new CashFlowEngine(country)).calculate(DISCOUNT_RATE);
      double npv = 0.0;
      for (AnnualCashFlow year : result.getAnnualCashFlows()) {
        double contractor = year.getNetRevenue() - year.getOpex() - year.getCapex() - year.getRoyalty()
            - year.getStateProfitShare() - year.getTotalTax();
        assertEquals(contractor, year.getAfterTaxCashFlow(), 1.0e-6, country + " " + year.getYear());
        assertTrue(year.getStateProfitShare() >= 0.0, country);
        npv += year.getDiscountedCashFlow();
      }
      assertEquals(npv, result.getNpv(), 1.0e-6, country);
      boolean sharing = TaxModelRegistry.getParameters(country).isPscSystem();
      assertEquals(sharing, result.getTotalStateProfitShare() > 0.0, country);
    }
  }

  /**
   * The bid model in the same package follows the same contract terms on its own. Loss carry-forward is without a
   * yearly cap in both.
   *
   * @param country country with a production sharing contract
   */
  @ParameterizedTest
  @ValueSource(strings = {"AO", "BR-PSA", "EG", "GY", "ID", "MY", "NG"})
  void productionSharingAgreesWithTheBidModel(String country) {
    FiscalParameters terms = TaxModelRegistry.getParameters(country);
    int years = LAST_YEAR - FIRST_YEAR + 1;
    double[] production = new double[years];
    double[] capex = new double[years];
    double[] opex = new double[years];
    Arrays.fill(production, 1, years, OIL_MMBBL);
    Arrays.fill(opex, OPEX_MUSD);
    capex[0] = CAPEX_MUSD;
    PscBidEconomics.Result bid = new PscBidEconomics().setOilPrice(OIL_PRICE).setRoyaltyRate(terms.getRoyaltyRate())
        .setCostOilCap(terms.getCostRecoveryLimit()).setProfitOilShareOffered(terms.getProfitShareGovernment())
        .setTax(terms.getCorporateTaxRate(), terms.getDepreciationYears(), 1.0)
        .setDevelopmentProfile(production, capex, opex).evaluate();

    CashFlowResult result = withProject(new CashFlowEngine(country)).calculate(DISCOUNT_RATE);
    assertEquals(bid.getContractorCashUndiscounted(), sumOfCashFlow(result), 1.0e-6);
  }

  /** Costs above the yearly limit are recovered later, and never more than once. */
  @Test
  void unrecoveredCostIsCarriedForward() {
    CashFlowResult result = withProject(new CashFlowEngine(sharingTerms(0.5, 0.6))).calculate(DISCOUNT_RATE);
    // Revenue after royalty is 337.5 each year, so at most 168.75 of the cost is recovered in a year.
    assertEquals(0.0, result.getAnnualCashFlows().get(0).getStateProfitShare(), 0.0);
    assertEquals(0.6 * 168.75, result.getAnnualCashFlows().get(1).getStateProfitShare(), 1.0e-9);
    // In the last years only the yearly operating cost is left to recover.
    assertEquals(0.6 * 297.5, result.getAnnualCashFlows().get(8).getStateProfitShare(), 1.0e-9);
    double totalCost = CAPEX_MUSD + 9 * OPEX_MUSD;
    assertEquals(0.6 * (8 * 337.5 - totalCost), result.getTotalStateProfitShare(), 1.0e-9);
  }

  /** The limits of the contract terms give the simple answers. */
  @Test
  void extremeContractTerms() {
    CashFlowResult noRecovery = withProject(new CashFlowEngine(sharingTerms(0.0, 0.5))).calculate(DISCOUNT_RATE);
    assertEquals(0.5 * 8 * 337.5, noRecovery.getTotalStateProfitShare(), 1.0e-9);
    CashFlowResult noStateShare = withProject(new CashFlowEngine(sharingTerms(0.5, 0.0))).calculate(DISCOUNT_RATE);
    assertEquals(0.0, noStateShare.getTotalStateProfitShare(), 0.0);
  }

  /** Terms that are not fractions are refused, for example 60 instead of 0.60. */
  @Test
  void contractTermsMustBeFractions() {
    for (double[] terms : new double[][] {{50.0, 0.6}, {-0.1, 0.6}, {0.5, 60.0}, {Double.NaN, 0.6}}) {
      CashFlowEngine engine = withProject(new CashFlowEngine(sharingTerms(terms[0], terms[1])));
      IllegalArgumentException error = assertThrows(IllegalArgumentException.class,
          () -> engine.calculate(DISCOUNT_RATE));
      assertTrue(error.getMessage().contains("between 0 and 1"), error.getMessage());
    }
  }

  /** Tariffs above the oil price give no royalty back and no negative profit oil. */
  @Test
  void negativeRevenueGivesNoMoneyFromTheState() {
    CashFlowEngine engine = withProject(new CashFlowEngine(sharingTerms(0.5, 0.6)));
    engine.setOilTariff(OIL_PRICE + 10.0);
    CashFlowResult result = engine.calculate(DISCOUNT_RATE);
    assertEquals(0.0, result.getTotalRoyalty(), 0.0);
    assertEquals(0.0, result.getTotalStateProfitShare(), 0.0);
    assertEquals(-50.0 - OPEX_MUSD, result.getAnnualCashFlows().get(1).getAfterTaxCashFlow(), 1.0e-9);
  }

  /** Each calculation starts with an empty cost account, and the breakeven price gives zero NPV. */
  @Test
  void repeatedCalculationAndBreakeven() {
    CashFlowEngine engine = withProject(new CashFlowEngine("AO"));
    double npv = engine.calculateNPV(DISCOUNT_RATE);
    double breakeven = engine.calculateBreakevenOilPrice(DISCOUNT_RATE);
    assertEquals(npv, engine.calculateNPV(DISCOUNT_RATE), 0.0);
    engine.setOilPrice(breakeven);
    assertEquals(0.0, engine.calculateNPV(DISCOUNT_RATE), 0.1);
  }

  /** Checks the numbers of the example in docs/process/economics/README.md. */
  @Test
  void documentedAngolaExample() {
    CashFlowResult result = withProject(new CashFlowEngine("AO")).calculate(DISCOUNT_RATE);
    assertEquals(263.0, result.getNpv(), 0.5);
    assertEquals(1224.0, result.getTotalStateProfitShare(), 1.0e-6);
    assertEquals(0.0, result.getTotalRoyalty(), 0.0);
  }

  /** The printed table has the columns needed to add up a row. */
  @Test
  void tableAndSummaryShowTheStatesPart() {
    CashFlowResult result = withProject(new CashFlowEngine("MY")).calculate(DISCOUNT_RATE);
    assertTrue(result.toMarkdownTable().contains("| Royalty | State Share | Tax |"));
    assertTrue(result.getSummary().contains("Total Royalty: 300"));
  }

  /**
   * Adds up the yearly cash flow without discounting.
   *
   * @param result cash flow result
   * @return sum in MUSD
   */
  private static double sumOfCashFlow(CashFlowResult result) {
    double sum = 0.0;
    for (AnnualCashFlow year : result.getAnnualCashFlows()) {
      sum += year.getAfterTaxCashFlow();
    }
    return sum;
  }
}
