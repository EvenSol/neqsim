package neqsim.process.fielddevelopment.evaluation;

import java.io.Serializable;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Random;
import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.Logger;
import neqsim.process.fielddevelopment.economics.CashFlowEngine;
import neqsim.process.fielddevelopment.economics.CashFlowEngine.CashFlowResult;

/**
 * Monte Carlo simulation runner for uncertainty quantification in field development.
 *
 * <p>
 * Supports various probability distributions (triangular, normal, lognormal, uniform) and integrates with
 * CashFlowEngine for economic uncertainty analysis. Typical use cases include:
 * <ul>
 * <li>CAPEX/OPEX uncertainty analysis</li>
 * <li>Oil price sensitivity</li>
 * <li>Production rate uncertainty</li>
 * <li>NPV risk assessment (P10, P50, P90)</li>
 * </ul>
 *
 * <p>
 * These inputs can be uncertain. Upper and lower case, spaces, {@code _} and {@code -} in a name do not matter, and any
 * other name is refused:
 * </p>
 * <ul>
 * <li>{@code oilPrice}: oil price in USD/bbl</li>
 * <li>{@code gasPrice}: gas price in USD/Sm3</li>
 * <li>{@code capex}: total investment in MUSD. The yearly schedule of the project is scaled to this total.</li>
 * <li>{@code opex}: yearly operating cost as a fraction of the investment, 0.04 for 4 %</li>
 * <li>{@code fixedOpexPerYear}: fixed operating cost in MUSD per year</li>
 * <li>{@code productionFactor}: factor on the oil, gas and NGL production of every year, 1.0 for the base case</li>
 * </ul>
 *
 * <p>
 * All trials run on a copy, so the engine given to the constructor keeps its values. Inputs are drawn independently of
 * each other.
 * </p>
 *
 * <p>
 * P10 is the low case here: 10 % of the trials are below it.
 * </p>
 *
 * <p>
 * Example usage:
 * </p>
 *
 * <pre>
 * {@code
 * MonteCarloRunner mc = new MonteCarloRunner(cashFlowEngine);
 * mc.addTriangular("oilPrice", 50.0, 70.0, 120.0);
 * mc.addNormal("capex", 500.0, 75.0);
 * mc.addUniform("productionFactor", 0.8, 1.2);
 * mc.setIterations(10000);
 * mc.run();
 *
 * double p10 = mc.getPercentile("npv", 10);
 * double p50 = mc.getPercentile("npv", 50);
 * double p90 = mc.getPercentile("npv", 90);
 * }
 * </pre>
 *
 * @author AGAS
 * @version 1.1
 */
public class MonteCarloRunner implements Serializable {

  /** Serial version UID. */
  private static final long serialVersionUID = 1000L;

  /** Logger instance. */
  private static final Logger logger = LogManager.getLogger(MonteCarloRunner.class);

  /**
   * Probability distribution types supported by the Monte Carlo runner.
   */
  public enum DistributionType {
    /** Triangular distribution with min, mode, max. */
    TRIANGULAR,
    /** Normal (Gaussian) distribution with mean, std dev. */
    NORMAL,
    /** Log-normal distribution with mean, std dev of underlying normal. */
    LOGNORMAL,
    /** Uniform distribution with min, max. */
    UNIFORM,
    /** Fixed value (no uncertainty). */
    FIXED
  }

  /**
   * Project inputs that can be uncertain.
   */
  private enum EconomicInput {
    /** Oil price in USD/bbl. */
    OIL_PRICE("oilPrice", "USD/bbl", "oilpriceusdperbbl"),
    /** Gas price in USD/Sm3. */
    GAS_PRICE("gasPrice", "USD/Sm3", "gaspriceusdpersm3"),
    /** Total investment in MUSD. */
    CAPEX("capex", "MUSD in total", "capexmusd", "totalcapex"),
    /** Yearly operating cost as a fraction of the investment. */
    OPEX("opex", "fraction of capex per year, 0.04 for 4 %", "opexpercentofcapex"),
    /** Fixed operating cost in MUSD per year. */
    FIXED_OPEX("fixedOpexPerYear", "MUSD per year"),
    /** Factor on the production of every year. */
    PRODUCTION_FACTOR("productionFactor", "factor on every year, 1.0 for the base case");

    private final String displayName;
    private final String unit;
    private final List<String> otherNames;

    /**
     * Creates an input.
     *
     * @param displayName name used in documentation and messages
     * @param unit unit used in messages
     * @param otherNames other accepted names, in the form that {@link #normalize(String)} gives
     */
    EconomicInput(String displayName, String unit, String... otherNames) {
      this.displayName = displayName;
      this.unit = unit;
      this.otherNames = Arrays.asList(otherNames);
    }

    /**
     * Finds the input with a given name.
     *
     * <p>
     * The whole name must match. A search for a part of the name would take "capexMultiplier" as an investment of about
     * 1 MUSD.
     * </p>
     *
     * @param name name given by the user
     * @return the input
     * @throws IllegalArgumentException if no input has this name. The message lists the allowed names.
     */
    static EconomicInput fromName(String name) {
      String wanted = normalize(name);
      StringBuilder allowed = new StringBuilder();
      for (EconomicInput input : values()) {
        if (wanted.equals(normalize(input.displayName)) || input.otherNames.contains(wanted)) {
          return input;
        }
        allowed.append(allowed.length() > 0 ? ", " : "").append(input.displayName).append(" (").append(input.unit)
            .append(")");
      }
      throw new IllegalArgumentException("Unknown uncertain variable '" + name + "'. Allowed names: " + allowed);
    }

    /**
     * Removes the differences in writing that do not matter.
     *
     * @param name name to normalize, may be null
     * @return name in lower case without spaces, underscores and hyphens
     */
    private static String normalize(String name) {
      return name == null ? "" : name.toLowerCase(Locale.ROOT).replaceAll("[\\s_-]", "");
    }
  }

  /**
   * Definition of an uncertain variable.
   */
  public static class UncertainVariable implements Serializable {
    private static final long serialVersionUID = 1001L;

    private String name;
    private DistributionType distribution;
    private double param1;
    private double param2;
    private double param3;

    /**
     * Creates a new uncertain variable.
     *
     * @param name variable name
     * @param distribution distribution type
     * @param param1 first parameter (interpretation depends on distribution)
     * @param param2 second parameter
     * @param param3 third parameter (only for triangular)
     */
    public UncertainVariable(String name, DistributionType distribution, double param1, double param2, double param3) {
      this.name = name;
      this.distribution = distribution;
      this.param1 = param1;
      this.param2 = param2;
      this.param3 = param3;
    }

    /**
     * Get the variable name.
     *
     * @return variable name
     */
    public String getName() {
      return name;
    }

    /**
     * Get the distribution type.
     *
     * @return distribution type
     */
    public DistributionType getDistribution() {
      return distribution;
    }

    /**
     * Get the first parameter.
     *
     * @return param1 value
     */
    public double getParam1() {
      return param1;
    }

    /**
     * Get the second parameter.
     *
     * @return param2 value
     */
    public double getParam2() {
      return param2;
    }

    /**
     * Get the third parameter.
     *
     * @return param3 value
     */
    public double getParam3() {
      return param3;
    }
  }

  /**
   * Results from a single Monte Carlo iteration.
   */
  public static class IterationResult implements Serializable {
    private static final long serialVersionUID = 1002L;

    private Map<String, Double> inputs;
    private double npv;
    private double irr;
    private double paybackYears;
    private double profitabilityIndex;
    private boolean converged;

    /**
     * Creates a new iteration result.
     */
    public IterationResult() {
      this.inputs = new HashMap<String, Double>();
      this.converged = true;
    }

    /**
     * Set an input value.
     *
     * @param name input variable name
     * @param value sampled value
     */
    public void setInput(String name, double value) {
      inputs.put(name, Double.valueOf(value));
    }

    /**
     * Get all input values.
     *
     * @return map of input names to values
     */
    public Map<String, Double> getInputs() {
      return inputs;
    }

    /**
     * Get NPV for this iteration.
     *
     * @return NPV in MUSD
     */
    public double getNpv() {
      return npv;
    }

    /**
     * Set NPV for this iteration.
     *
     * @param npv NPV in MUSD
     */
    public void setNpv(double npv) {
      this.npv = npv;
    }

    /**
     * Get IRR for this iteration.
     *
     * @return IRR as decimal
     */
    public double getIrr() {
      return irr;
    }

    /**
     * Set IRR for this iteration.
     *
     * @param irr IRR as decimal
     */
    public void setIrr(double irr) {
      this.irr = irr;
    }

    /**
     * Get payback period for this iteration.
     *
     * @return payback period in years
     */
    public double getPaybackYears() {
      return paybackYears;
    }

    /**
     * Set payback period for this iteration.
     *
     * @param paybackYears payback period in years
     */
    public void setPaybackYears(double paybackYears) {
      this.paybackYears = paybackYears;
    }

    /**
     * Get profitability index for this iteration.
     *
     * @return profitability index
     */
    public double getProfitabilityIndex() {
      return profitabilityIndex;
    }

    /**
     * Set profitability index for this iteration.
     *
     * @param profitabilityIndex profitability index
     */
    public void setProfitabilityIndex(double profitabilityIndex) {
      this.profitabilityIndex = profitabilityIndex;
    }

    /**
     * Check if iteration converged.
     *
     * @return true if converged
     */
    public boolean isConverged() {
      return converged;
    }

    /**
     * Set convergence status.
     *
     * @param converged convergence status
     */
    public void setConverged(boolean converged) {
      this.converged = converged;
    }
  }

  /** Cash flow engine for economic calculations. */
  private CashFlowEngine cashFlowEngine;

  /** List of uncertain variables. */
  private List<UncertainVariable> variables;

  /** Results from all iterations. */
  private List<IterationResult> results;

  /** Number of Monte Carlo iterations. */
  private int iterations;

  /** Random number generator. */
  private Random random;

  /** Discount rate for NPV calculation. */
  private double discountRate;

  /** Reason why the first failed trial of the last run had no result, or null when all trials were solved. */
  private String firstFailure;

  /**
   * Creates a new Monte Carlo runner.
   *
   * @param engine cash flow engine for economic calculations
   */
  public MonteCarloRunner(CashFlowEngine engine) {
    this.cashFlowEngine = engine;
    this.variables = new ArrayList<UncertainVariable>();
    this.results = new ArrayList<IterationResult>();
    this.iterations = 1000;
    this.random = new Random();
    this.discountRate = 0.08;
  }

  /**
   * Creates a new Monte Carlo runner with specified seed for reproducibility.
   *
   * @param engine cash flow engine
   * @param seed random seed
   */
  public MonteCarloRunner(CashFlowEngine engine, long seed) {
    this(engine);
    this.random = new Random(seed);
  }

  /**
   * Add an uncertain variable with triangular distribution.
   *
   * @param name variable name, see the list in the class description
   * @param min minimum value
   * @param mode most likely value
   * @param max maximum value
   * @throws IllegalArgumentException if the name is unknown or already used, or the values do not define a distribution
   */
  public void addTriangular(String name, double min, double mode, double max) {
    addVariable(name, DistributionType.TRIANGULAR, min, mode, max);
  }

  /**
   * Add an uncertain variable with normal distribution.
   *
   * @param name variable name
   * @param mean mean value
   * @param stdDev standard deviation
   * @throws IllegalArgumentException if the name is unknown or already used, or the values do not define a distribution
   */
  public void addNormal(String name, double mean, double stdDev) {
    addVariable(name, DistributionType.NORMAL, mean, stdDev, 0.0);
  }

  /**
   * Add an uncertain variable with lognormal distribution.
   *
   * @param name variable name
   * @param meanOfLog mean of underlying normal distribution
   * @param stdDevOfLog standard deviation of underlying normal
   * @throws IllegalArgumentException if the name is unknown or already used, or the values do not define a distribution
   */
  public void addLognormal(String name, double meanOfLog, double stdDevOfLog) {
    addVariable(name, DistributionType.LOGNORMAL, meanOfLog, stdDevOfLog, 0.0);
  }

  /**
   * Add an uncertain variable with uniform distribution.
   *
   * @param name variable name
   * @param min minimum value
   * @param max maximum value
   * @throws IllegalArgumentException if the name is unknown or already used, or the values do not define a distribution
   */
  public void addUniform(String name, double min, double max) {
    addVariable(name, DistributionType.UNIFORM, min, max, 0.0);
  }

  /**
   * Add an uncertain variable with specified distribution.
   *
   * @param name variable name, see the list in the class description
   * @param distribution distribution type
   * @param param1 first parameter (min for triangular/uniform, mean for normal/lognormal)
   * @param param2 second parameter (mode for triangular, max for uniform, stddev for normal)
   * @param param3 third parameter (max for triangular, unused for others)
   * @throws IllegalArgumentException if the name is unknown or already used, or the values do not define a distribution
   */
  public void addVariable(String name, DistributionType distribution, double param1, double param2, double param3) {
    EconomicInput input = EconomicInput.fromName(name);
    for (UncertainVariable existing : variables) {
      if (EconomicInput.fromName(existing.getName()) == input) {
        throw new IllegalArgumentException("Uncertain variable '" + input.displayName + "' is already added");
      }
    }
    UncertainVariable variable = new UncertainVariable(name, distribution, param1, param2, param3);
    checkDistribution(variable);
    if (input == EconomicInput.OPEX && typicalValue(variable) > 1.0) {
      throw new IllegalArgumentException("'" + name + "' is a fraction of capex per year, for example 0.04 for 4 %,"
          + " but " + typicalValue(variable) + " was given. Use 'fixedOpexPerYear' for a cost in MUSD per year");
    }
    variables.add(variable);
  }

  /**
   * Checks that the parameters define a distribution.
   *
   * <p>
   * Without this check a wrong order, such as a minimum above the maximum, gives NaN or values outside the range.
   * </p>
   *
   * @param variable variable to check
   * @throws IllegalArgumentException if the type is missing, a number is not finite, limits are in the wrong order or a
   * standard deviation is negative
   */
  private static void checkDistribution(UncertainVariable variable) {
    double p1 = variable.getParam1();
    double p2 = variable.getParam2();
    double p3 = variable.getParam3();
    if (variable.getDistribution() == null) {
      throw new IllegalArgumentException("No distribution type given for '" + variable.getName() + "'");
    }
    boolean valid;
    String rule;
    switch (variable.getDistribution()) {
    case TRIANGULAR:
      valid = p1 <= p2 && p2 <= p3 && Double.isFinite(p1) && Double.isFinite(p3);
      rule = "minimum <= most likely <= maximum";
      break;
    case UNIFORM:
      valid = p1 <= p2 && Double.isFinite(p1) && Double.isFinite(p2);
      rule = "minimum <= maximum";
      break;
    case NORMAL:
    case LOGNORMAL:
      valid = p2 >= 0.0 && Double.isFinite(p1) && Double.isFinite(p2);
      rule = "a mean and a standard deviation that is not negative";
      break;
    default:
      valid = Double.isFinite(p1);
      rule = "a number";
      break;
    }
    if (!valid) {
      throw new IllegalArgumentException(variable.getDistribution() + " distribution for '" + variable.getName()
          + "' needs " + rule + ", but got " + p1 + ", " + p2 + ", " + p3);
    }
  }

  /**
   * Finds a value in the middle of a distribution, used to see if the unit is right.
   *
   * @param variable variable with checked parameters
   * @return most likely value, mean or median, depending on the distribution
   */
  private static double typicalValue(UncertainVariable variable) {
    switch (variable.getDistribution()) {
    case TRIANGULAR:
      return variable.getParam2();
    case UNIFORM:
      return 0.5 * (variable.getParam1() + variable.getParam2());
    case LOGNORMAL:
      return Math.exp(variable.getParam1());
    default:
      return variable.getParam1();
    }
  }

  /**
   * Set number of Monte Carlo iterations.
   *
   * @param iterations number of iterations (typically 1000-10000)
   * @throws IllegalArgumentException if the number is less than one
   */
  public void setIterations(int iterations) {
    if (iterations < 1) {
      throw new IllegalArgumentException("At least one iteration is needed, but got " + iterations);
    }
    if (iterations < 100) {
      logger.warn("Low iteration count may produce unreliable statistics: {}", iterations);
    }
    this.iterations = iterations;
  }

  /**
   * Get number of iterations.
   *
   * @return number of iterations
   */
  public int getIterations() {
    return iterations;
  }

  /**
   * Set discount rate for NPV calculations.
   *
   * @param rate discount rate as decimal (e.g., 0.08 for 8%)
   */
  public void setDiscountRate(double rate) {
    this.discountRate = rate;
  }

  /**
   * Get discount rate.
   *
   * @return discount rate
   */
  public double getDiscountRate() {
    return discountRate;
  }

  /**
   * Set random seed for reproducibility.
   *
   * @param seed random seed
   */
  public void setSeed(long seed) {
    this.random = new Random(seed);
  }

  /**
   * Sample a value from the specified distribution.
   *
   * @param var uncertain variable definition
   * @return sampled value
   */
  private double sample(UncertainVariable var) {
    switch (var.getDistribution()) {
    case TRIANGULAR:
      return sampleTriangular(var.getParam1(), var.getParam2(), var.getParam3());
    case NORMAL:
      return sampleNormal(var.getParam1(), var.getParam2());
    case LOGNORMAL:
      return sampleLognormal(var.getParam1(), var.getParam2());
    case UNIFORM:
      return sampleUniform(var.getParam1(), var.getParam2());
    case FIXED:
      return var.getParam1();
    default:
      return var.getParam1();
    }
  }

  /**
   * Sample from triangular distribution.
   *
   * @param min minimum
   * @param mode most likely
   * @param max maximum
   * @return sampled value
   */
  private double sampleTriangular(double min, double mode, double max) {
    double u = random.nextDouble();
    if (max == min) {
      return min;
    }
    double fc = (mode - min) / (max - min);

    if (u < fc) {
      return min + Math.sqrt(u * (max - min) * (mode - min));
    } else {
      return max - Math.sqrt((1 - u) * (max - min) * (max - mode));
    }
  }

  /**
   * Sample from normal distribution.
   *
   * @param mean mean
   * @param stdDev standard deviation
   * @return sampled value
   */
  private double sampleNormal(double mean, double stdDev) {
    return mean + random.nextGaussian() * stdDev;
  }

  /**
   * Sample from lognormal distribution.
   *
   * @param meanOfLog mean of underlying normal
   * @param stdDevOfLog std dev of underlying normal
   * @return sampled value
   */
  private double sampleLognormal(double meanOfLog, double stdDevOfLog) {
    double normal = sampleNormal(meanOfLog, stdDevOfLog);
    return Math.exp(normal);
  }

  /**
   * Sample from uniform distribution.
   *
   * @param min minimum
   * @param max maximum
   * @return sampled value
   */
  private double sampleUniform(double min, double max) {
    return min + random.nextDouble() * (max - min);
  }

  /**
   * Run the Monte Carlo simulation.
   *
   * <p>
   * Each trial draws one value for each uncertain variable, puts the values into a copy of the project and calculates
   * the cash flow. The copy is made once and used for all trials. This is safe because every trial sets all uncertain
   * inputs from the original project, so nothing is left from the trial before.
   * </p>
   *
   * <p>
   * A trial without a possible project, such as a negative investment from the tail of a normal distribution, has no
   * result and is left out of the statistics. See {@link #getConvergedCount()} and {@link #generateReport()}.
   * </p>
   *
   * @return true if more than 90 % of the trials have a result
   * @throws IllegalStateException if investment or production is uncertain and the project has none to scale
   */
  public boolean run() {
    results.clear();
    firstFailure = null;
    checkProjectCanBeScaled();
    int convergedCount = 0;
    CashFlowEngine trialEngine = cashFlowEngine.copy();
    // Looked up once here, so that names are not compared again in every trial.
    EconomicInput[] inputs = new EconomicInput[variables.size()];
    for (int k = 0; k < inputs.length; k++) {
      inputs[k] = EconomicInput.fromName(variables.get(k).getName());
    }
    double[] values = new double[inputs.length];

    logger.info("Starting Monte Carlo simulation with {} iterations", iterations);

    for (int i = 0; i < iterations; i++) {
      IterationResult result = new IterationResult();
      // All values are drawn before any is used, so a failed trial does not change the random numbers of the next one.
      for (int k = 0; k < inputs.length; k++) {
        values[k] = sample(variables.get(k));
        result.setInput(variables.get(k).getName(), values[k]);
      }
      try {
        for (int k = 0; k < inputs.length; k++) {
          applyInput(trialEngine, inputs[k], values[k]);
        }
        storeEconomics(result, trialEngine.calculate(discountRate));
        convergedCount++;
      } catch (RuntimeException e) {
        logger.debug("Iteration {} failed: {}", i, e.getMessage());
        markFailed(result, e);
      }
      results.add(result);
    }

    if (convergedCount < iterations) {
      logger.warn("{} of {} Monte Carlo trials have no result. First reason: {}", iterations - convergedCount,
          iterations, firstFailure);
    }
    logger.info("Monte Carlo complete: {} of {} iterations converged", convergedCount, iterations);
    return convergedCount > iterations * 0.9;
  }

  /**
   * Checks that the project has the investment and production that the uncertain variables scale.
   *
   * @throws IllegalStateException if there is nothing to scale
   */
  private void checkProjectCanBeScaled() {
    for (UncertainVariable variable : variables) {
      EconomicInput input = EconomicInput.fromName(variable.getName());
      if (input == EconomicInput.CAPEX && !(cashFlowEngine.getTotalCapex() > 0.0)) {
        throw new IllegalStateException("'" + variable.getName()
            + "' is uncertain, but the project has no investment. Set it with setCapex or setCapexSchedule first");
      }
      if (input == EconomicInput.PRODUCTION_FACTOR && cashFlowEngine.getOilProductionProfile().isEmpty()
          && cashFlowEngine.getGasProductionProfile().isEmpty() && cashFlowEngine.getNglProductionProfile().isEmpty()) {
        throw new IllegalStateException(
            "'" + variable.getName() + "' is uncertain, but the project has no production profile");
      }
    }
  }

  /**
   * Stores the economic results of a solved trial.
   *
   * @param result trial to fill in
   * @param cashFlow cash flow of the trial
   */
  private static void storeEconomics(IterationResult result, CashFlowResult cashFlow) {
    result.setNpv(cashFlow.getNpv());
    result.setIrr(cashFlow.getIrr());
    result.setPaybackYears(cashFlow.getPaybackYears());
    // Profitability Index = NPV / CAPEX + 1
    double totalCapex = cashFlow.getTotalCapex();
    result.setProfitabilityIndex(totalCapex > 0 ? cashFlow.getNpv() / totalCapex + 1.0 : 0.0);
    result.setConverged(true);
  }

  /**
   * Marks a trial as failed and keeps the first reason for the report.
   *
   * @param result trial without a result
   * @param reason error from the trial
   */
  private void markFailed(IterationResult result, RuntimeException reason) {
    result.setConverged(false);
    result.setNpv(Double.NaN);
    result.setIrr(Double.NaN);
    result.setPaybackYears(Double.NaN);
    result.setProfitabilityIndex(Double.NaN);
    if (firstFailure == null) {
      firstFailure = reason.getMessage();
    }
  }

  /**
   * Puts a sampled value into the project copy of a trial.
   *
   * <p>
   * Investment and production are scaled from the original project and not from the copy. The factor of one trial is
   * therefore not multiplied with the factor of the next, and the years stay the same.
   * </p>
   *
   * @param trialEngine project copy to change
   * @param input input to change
   * @param value sampled value
   * @throws IllegalArgumentException if a cost or a production factor is negative
   */
  private void applyInput(CashFlowEngine trialEngine, EconomicInput input, double value) {
    boolean isPrice = input == EconomicInput.OIL_PRICE || input == EconomicInput.GAS_PRICE;
    if (value < 0.0 && !isPrice) {
      throw new IllegalArgumentException("Sampled value of '" + input.displayName + "' is negative: " + value);
    }
    switch (input) {
    case OIL_PRICE:
      trialEngine.setOilPrice(value);
      break;
    case GAS_PRICE:
      trialEngine.setGasPrice(value);
      break;
    case CAPEX:
      double capexFactor = value / cashFlowEngine.getTotalCapex();
      trialEngine.setCapexSchedule(scaleYears(cashFlowEngine.getCapexSchedule(), capexFactor));
      break;
    case OPEX:
      trialEngine.setOpexPercentOfCapex(value);
      break;
    case FIXED_OPEX:
      trialEngine.setFixedOpexPerYear(value);
      break;
    case PRODUCTION_FACTOR:
      trialEngine.setProductionProfile(scaleYears(cashFlowEngine.getOilProductionProfile(), value),
          scaleYears(cashFlowEngine.getGasProductionProfile(), value),
          scaleYears(cashFlowEngine.getNglProductionProfile(), value));
      break;
    default:
      throw new IllegalStateException("No rule for uncertain variable '" + input.displayName + "'");
    }
  }

  /**
   * Multiplies the value of each year by the same factor.
   *
   * @param valueByYear value by calendar year
   * @param factor factor for all years
   * @return new map with the same years
   */
  private static Map<Integer, Double> scaleYears(Map<Integer, Double> valueByYear, double factor) {
    Map<Integer, Double> scaled = new LinkedHashMap<Integer, Double>();
    for (Map.Entry<Integer, Double> year : valueByYear.entrySet()) {
      scaled.put(year.getKey(), year.getValue() * factor);
    }
    return scaled;
  }

  /**
   * Get the percentile value for a result metric.
   *
   * @param metric metric name ("npv", "irr", "payback")
   * @param percentile percentile (0-100)
   * @return percentile value
   */
  public double getPercentile(String metric, double percentile) {
    if (results.isEmpty()) {
      throw new IllegalStateException("No results available. Call run() first.");
    }

    List<Double> values = new ArrayList<Double>();
    for (IterationResult r : results) {
      if (r.isConverged()) {
        double value = getMetricValue(r, metric);
        if (!Double.isNaN(value)) {
          values.add(Double.valueOf(value));
        }
      }
    }

    if (values.isEmpty()) {
      return Double.NaN;
    }

    // Sort values
    Double[] sorted = values.toArray(new Double[0]);
    Arrays.sort(sorted);

    // Calculate percentile index
    double index = (percentile / 100.0) * (sorted.length - 1);
    int lower = (int) Math.floor(index);
    int upper = (int) Math.ceil(index);

    if (lower == upper) {
      return sorted[lower].doubleValue();
    }

    // Linear interpolation
    double fraction = index - lower;
    return sorted[lower].doubleValue() * (1 - fraction) + sorted[upper].doubleValue() * fraction;
  }

  /**
   * Get the P10 value (10th percentile - low case).
   *
   * @param metric metric name
   * @return P10 value
   */
  public double getP10(String metric) {
    return getPercentile(metric, 10);
  }

  /**
   * Get the P50 value (50th percentile - base case).
   *
   * @param metric metric name
   * @return P50 value
   */
  public double getP50(String metric) {
    return getPercentile(metric, 50);
  }

  /**
   * Get the P90 value (90th percentile - high case).
   *
   * @param metric metric name
   * @return P90 value
   */
  public double getP90(String metric) {
    return getPercentile(metric, 90);
  }

  /**
   * Get mean value for a metric.
   *
   * @param metric metric name
   * @return mean value
   */
  public double getMean(String metric) {
    if (results.isEmpty()) {
      return Double.NaN;
    }

    double sum = 0.0;
    int count = 0;

    for (IterationResult r : results) {
      if (r.isConverged()) {
        double value = getMetricValue(r, metric);
        if (!Double.isNaN(value)) {
          sum += value;
          count++;
        }
      }
    }

    return count > 0 ? sum / count : Double.NaN;
  }

  /**
   * Get standard deviation for a metric.
   *
   * @param metric metric name
   * @return standard deviation
   */
  public double getStdDev(String metric) {
    if (results.isEmpty()) {
      return Double.NaN;
    }

    double mean = getMean(metric);
    double sumSq = 0.0;
    int count = 0;

    for (IterationResult r : results) {
      if (r.isConverged()) {
        double value = getMetricValue(r, metric);
        if (!Double.isNaN(value)) {
          sumSq += Math.pow(value - mean, 2);
          count++;
        }
      }
    }

    return count > 1 ? Math.sqrt(sumSq / (count - 1)) : 0.0;
  }

  /**
   * Get the probability of positive NPV.
   *
   * @return probability (0-1)
   */
  public double getProbabilityPositiveNpv() {
    if (results.isEmpty()) {
      return Double.NaN;
    }

    int positive = 0;
    int total = 0;

    for (IterationResult r : results) {
      if (r.isConverged() && !Double.isNaN(r.getNpv())) {
        total++;
        if (r.getNpv() > 0) {
          positive++;
        }
      }
    }

    return total > 0 ? (double) positive / total : Double.NaN;
  }

  /**
   * Get the probability that NPV exceeds a threshold.
   *
   * @param threshold NPV threshold in MUSD
   * @return probability (0-1)
   */
  public double getProbabilityNpvExceeds(double threshold) {
    if (results.isEmpty()) {
      return Double.NaN;
    }

    int exceeds = 0;
    int total = 0;

    for (IterationResult r : results) {
      if (r.isConverged() && !Double.isNaN(r.getNpv())) {
        total++;
        if (r.getNpv() > threshold) {
          exceeds++;
        }
      }
    }

    return total > 0 ? (double) exceeds / total : Double.NaN;
  }

  /**
   * Get metric value from an iteration result.
   *
   * @param result iteration result
   * @param metric metric name
   * @return metric value
   */
  private double getMetricValue(IterationResult result, String metric) {
    String lower = metric.toLowerCase();

    if (lower.equals("npv")) {
      return result.getNpv();
    } else if (lower.equals("irr")) {
      return result.getIrr();
    } else if (lower.equals("payback") || lower.equals("paybackyears")) {
      return result.getPaybackYears();
    } else if (lower.equals("pi") || lower.equals("profitabilityindex")) {
      return result.getProfitabilityIndex();
    } else if (result.getInputs().containsKey(metric)) {
      return result.getInputs().get(metric).doubleValue();
    }

    return Double.NaN;
  }

  /**
   * Get all iteration results.
   *
   * @return list of iteration results
   */
  public List<IterationResult> getResults() {
    return results;
  }

  /**
   * Get number of converged iterations.
   *
   * @return converged count
   */
  public int getConvergedCount() {
    int count = 0;
    for (IterationResult r : results) {
      if (r.isConverged()) {
        count++;
      }
    }
    return count;
  }

  /**
   * Generate a summary report of the Monte Carlo results.
   *
   * @return formatted report string
   */
  public String generateReport() {
    StringBuilder sb = new StringBuilder();
    sb.append("=== MONTE CARLO SIMULATION RESULTS ===\n\n");

    sb.append("Configuration:\n");
    sb.append("  Iterations: ").append(iterations).append("\n");
    sb.append("  Converged:  ").append(getConvergedCount()).append("\n");
    if (firstFailure != null) {
      sb.append("  First reason for a trial without result: ").append(firstFailure).append("\n");
    }
    sb.append("  Discount:   ").append(discountRate * 100).append("%\n\n");

    sb.append("Variables:\n");
    for (UncertainVariable var : variables) {
      sb.append(String.format("  %s: %s (%.2f, %.2f, %.2f)%n", var.getName(), var.getDistribution(), var.getParam1(),
          var.getParam2(), var.getParam3()));
    }
    sb.append("\n");

    sb.append("NPV Results (MUSD):\n");
    sb.append(String.format("  P10:  %.1f (low case, 10 %% of trials below)%n", getP10("npv")));
    sb.append(String.format("  P50:  %.1f%n", getP50("npv")));
    sb.append(String.format("  P90:  %.1f (high case, 90 %% of trials below)%n", getP90("npv")));
    sb.append(String.format("  Mean: %.1f%n", getMean("npv")));
    sb.append(String.format("  StdDev: %.1f%n", getStdDev("npv")));
    sb.append("\n");

    sb.append("Risk Metrics:\n");
    sb.append(String.format("  P(NPV > 0): %.1f%%%n", getProbabilityPositiveNpv() * 100));
    sb.append("\n");

    return sb.toString();
  }
}
