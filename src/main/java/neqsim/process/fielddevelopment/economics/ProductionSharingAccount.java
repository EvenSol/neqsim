package neqsim.process.fielddevelopment.economics;

/**
 * Follows the cost recovery and the profit split of one production sharing contract from year to year.
 *
 * <p>
 * Each year goes through the same steps:
 * </p>
 * <ol>
 * <li>The investment and the operating cost of the year are added to the costs that are not yet recovered.</li>
 * <li>The contractor gets costs back, up to a fixed share of the revenue after royalty (the cost recovery limit). What
 * is left stays in the account for later years, without interest.</li>
 * <li>The rest of the revenue is profit oil. The state takes its share, and the contractor keeps the rest.</li>
 * </ol>
 *
 * <p>
 * The order is the same as in {@link PscBidEconomics}: royalty first, then cost recovery, then the profit split. All
 * costs of the project are in one account. Amounts can be in any currency unit, as long as all use the same.
 * </p>
 *
 * @author ESOL
 * @version 1.0
 * @see CashFlowEngine
 */
final class ProductionSharingAccount {
  private final double costRecoveryLimit;
  private final double stateProfitShare;
  private double unrecoveredCost;

  /**
   * Opens an empty account with the terms of the contract.
   *
   * @param terms fiscal parameters with the cost recovery limit and the state's share of profit oil
   * @throws IllegalArgumentException if the limit or the share is not between 0 and 1
   */
  ProductionSharingAccount(FiscalParameters terms) {
    this.costRecoveryLimit = requireFraction(terms.getCostRecoveryLimit(), "Cost recovery limit");
    this.stateProfitShare = requireFraction(terms.getProfitShareGovernment(), "State's share of profit oil");
  }

  /**
   * Checks a contract term.
   *
   * @param value contract term
   * @param name name for the error message
   * @return the same value
   * @throws IllegalArgumentException if the value is not between 0 and 1
   */
  private static double requireFraction(double value, String name) {
    if (!(value >= 0.0 && value <= 1.0)) {
      throw new IllegalArgumentException(name + " must be between 0 and 1, but is " + value);
    }
    return value;
  }

  /**
   * Shares the revenue of the next year.
   *
   * @param revenueAfterRoyalty revenue after royalty; a year with zero or negative revenue gives no recovery and no
   * profit oil
   * @param costOfYear investment and operating cost of the year
   * @return the state's share of the profit oil, in the same unit as the revenue
   */
  double shareYear(double revenueAfterRoyalty, double costOfYear) {
    unrecoveredCost += costOfYear;
    double revenueToShare = Math.max(0.0, revenueAfterRoyalty);
    double recoveredCost = Math.min(costRecoveryLimit * revenueToShare, unrecoveredCost);
    unrecoveredCost -= recoveredCost;
    return stateProfitShare * (revenueToShare - recoveredCost);
  }

  /**
   * Gets the costs that the contractor has not got back yet.
   *
   * @return unrecovered cost
   */
  double getUnrecoveredCost() {
    return unrecoveredCost;
  }
}
