package neqsim.process.util.reconciliation;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.List;
import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.Logger;
import org.ejml.simple.SimpleMatrix;

/**
 * Data reconciliation engine using weighted least squares (WLS) with linear constraints.
 *
 * <p>
 * Adjusts measured process variables so that mass (and optionally energy) balance constraints are exactly satisfied,
 * while minimizing the weighted sum of squared adjustments. The weights are inversely proportional to the measurement
 * variance (1/sigma^2).
 * </p>
 *
 * <p>
 * The engine uses the classic linear WLS data reconciliation formula:
 * </p>
 *
 * <p>
 * Given measurements y, covariance V = diag(sigma_i^2), and constraints A*x = 0:
 * </p>
 *
 * $$x_{adj} = y - V \cdot A^T \cdot (A \cdot V \cdot A^T)^{-1} \cdot A \cdot y$$
 *
 * <p>
 * After reconciliation, a global chi-square test and per-variable normalized residual test are applied to detect gross
 * measurement errors at a configurable confidence level.
 * </p>
 *
 * <p>
 * <b>Typical usage from Python (via jneqsim):</b>
 * </p>
 *
 * <pre>
 * engine = DataReconciliationEngine()
 *
 * # Add measured variables with name, measured value, uncertainty (sigma)
 * engine.addVariable(ReconciliationVariable("feed", 1000.0, 20.0))
 * engine.addVariable(ReconciliationVariable("product", 600.0, 15.0))
 * engine.addVariable(ReconciliationVariable("waste", 380.0, 10.0))
 *
 * # Add constraint: feed - product - waste = 0 (mass balance)
 * engine.addConstraint([1.0, -1.0, -1.0])
 *
 * # Reconcile and check results
 * result = engine.reconcile()
 * print(result.toReport())
 * </pre>
 *
 * @author Process Optimization Team
 * @version 1.0
 */
public class DataReconciliationEngine implements java.io.Serializable {

  private static final long serialVersionUID = 1L;

  /** Logger for this class. */
  private static final Logger logger = LogManager.getLogger(DataReconciliationEngine.class);

  /** Registered reconciliation variables. */
  private final List<ReconciliationVariable> variables;

  /** Constraint rows (each double[] has length = number of variables). */
  private final List<double[]> constraintRows;

  /** Optional constraint names for reporting. */
  private final List<String> constraintNames;

  /**
   * Gross error detection threshold (z-value). Default 1.96 for 95% confidence. Set to 2.576 for 99%.
   */
  private double grossErrorThreshold = 1.96;

  /** A constraint row with less than this fraction of its length left, after removing earlier rows, is dependent. */
  private static final double DEPENDENT_ROW_TOLERANCE = 1.0e-10;

  /** Relative difference between two normalized residuals that are counted as equal. */
  private static final double EQUAL_RESIDUAL_TOLERANCE = 1.0e-6;

  /**
   * Creates an empty data reconciliation engine.
   */
  public DataReconciliationEngine() {
    this.variables = new ArrayList<ReconciliationVariable>();
    this.constraintRows = new ArrayList<double[]>();
    this.constraintNames = new ArrayList<String>();
  }

  /**
   * Adds a variable to the reconciliation problem.
   *
   * @param variable the reconciliation variable with measured value and uncertainty
   * @return this engine for chaining
   */
  public DataReconciliationEngine addVariable(ReconciliationVariable variable) {
    variables.add(variable);
    return this;
  }

  /**
   * Adds a linear constraint row: sum(coefficients[i] * variable[i]) = 0.
   *
   * <p>
   * For a mass balance around a mixer with feed1, feed2 going in and product going out: {@code addConstraint(new
   * double[]{1.0, 1.0, -1.0})} means feed1 + feed2 - product = 0.
   * </p>
   *
   * @param coefficients array of coefficients, one per variable in order added. Use +1 for inlets, -1 for outlets.
   * @return this engine for chaining
   * @throws IllegalArgumentException if coefficients length does not match variable count
   */
  public DataReconciliationEngine addConstraint(double[] coefficients) {
    return addConstraint(coefficients, "Constraint_" + (constraintRows.size() + 1));
  }

  /**
   * Adds a named linear constraint row: sum(coefficients[i] * variable[i]) = 0.
   *
   * @param coefficients array of coefficients, one per variable
   * @param name descriptive name for this constraint (e.g., "Separator mass balance")
   * @return this engine for chaining
   * @throws IllegalArgumentException if coefficients length does not match variable count
   */
  public DataReconciliationEngine addConstraint(double[] coefficients, String name) {
    if (coefficients.length != variables.size()) {
      throw new IllegalArgumentException(
          "Constraint length " + coefficients.length + " does not match variable count " + variables.size());
    }
    constraintRows.add(coefficients.clone());
    constraintNames.add(name);
    return this;
  }

  /**
   * Returns the current list of variables.
   *
   * @return unmodifiable list of registered variables
   */
  public List<ReconciliationVariable> getVariables() {
    return Collections.unmodifiableList(variables);
  }

  /**
   * Returns the number of variables.
   *
   * @return variable count
   */
  public int getVariableCount() {
    return variables.size();
  }

  /**
   * Returns the number of constraints.
   *
   * @return constraint count
   */
  public int getConstraintCount() {
    return constraintRows.size();
  }

  /**
   * Returns the gross error detection threshold (z-value).
   *
   * @return threshold value (default 1.96 for 95% confidence)
   */
  public double getGrossErrorThreshold() {
    return grossErrorThreshold;
  }

  /**
   * Sets the gross error detection threshold (z-value).
   *
   * @param threshold z-value, e.g., 1.96 (95%), 2.576 (99%), 3.291 (99.9%)
   * @return this engine for chaining
   */
  public DataReconciliationEngine setGrossErrorThreshold(double threshold) {
    this.grossErrorThreshold = threshold;
    return this;
  }

  /**
   * Clears all variables and constraints.
   */
  public void clear() {
    variables.clear();
    constraintRows.clear();
    constraintNames.clear();
  }

  /**
   * Clears only the constraints, keeping variables.
   */
  public void clearConstraints() {
    constraintRows.clear();
    constraintNames.clear();
  }

  /**
   * Performs the data reconciliation using weighted least squares with linear constraints.
   *
   * <p>
   * The closed-form solution is:
   * </p>
   *
   * <pre>
   * x_adj = y - V * A ^ T * (A * V * A ^ T) ^ (-1) * A * y
   * </pre>
   *
   * <p>
   * where y = measurement vector, V = diag(sigma^2), A = constraint matrix.
   * </p>
   *
   * <p>
   * After solving, computes normalized residuals and flags gross errors.
   * </p>
   *
   * @return reconciliation result with adjusted values and statistical tests
   */
  public ReconciliationResult reconcile() {
    return reconcileWithout(Collections.<ReconciliationVariable>emptyList());
  }

  /**
   * Performs the data reconciliation while the measured values of some variables are left out.
   *
   * @param eliminated the variables whose measured values are left out; they are calculated from the constraints
   * @return reconciliation result with adjusted values and statistical tests
   */
  private ReconciliationResult reconcileWithout(List<ReconciliationVariable> eliminated) {
    long startTime = System.currentTimeMillis();
    int n = variables.size();
    int m = constraintRows.size();

    // Validation
    if (n == 0) {
      ReconciliationResult result = new ReconciliationResult(variables);
      result.setConverged(false);
      result.setErrorMessage("No variables added");
      return result;
    }
    if (m == 0) {
      ReconciliationResult result = new ReconciliationResult(variables);
      result.setConverged(false);
      result.setErrorMessage("No constraints added");
      return result;
    }
    if (m >= n) {
      ReconciliationResult result = new ReconciliationResult(variables);
      result.setConverged(false);
      result.setErrorMessage("Need more variables (" + n + ") than constraints (" + m + ") for reconciliation");
      return result;
    }

    String inputError = findInputError();
    if (inputError != null) {
      ReconciliationResult result = new ReconciliationResult(variables);
      result.setConverged(false);
      result.setErrorMessage(inputError);
      return result;
    }

    try {
      return solveWLS(n, eliminated, startTime);
    } catch (Exception ex) {
      logger.error("Data reconciliation failed", ex);
      ReconciliationResult result = new ReconciliationResult(variables);
      result.setConverged(false);
      result.setErrorMessage("Solver exception: " + ex.getMessage());
      result.setComputeTimeMs(System.currentTimeMillis() - startTime);
      return result;
    }
  }

  /**
   * Checks the measured values and the constraints before the calculation.
   *
   * <p>
   * The constraints are checked one by one with the modified Gram-Schmidt method: the parts of a row that point in the
   * direction of earlier rows are subtracted. If nothing is left, the row follows from the earlier ones. Such a row
   * adds no information and makes the equations singular.
   * </p>
   *
   * @return a message for the user, or null if the input can be used
   */
  private String findInputError() {
    for (ReconciliationVariable variable : variables) {
      if (!Double.isFinite(variable.getMeasuredValue())) {
        return "The measured value of '" + variable.getName() + "' is not a finite number";
      }
    }
    List<double[]> directions = new ArrayList<double[]>();
    for (int i = 0; i < constraintRows.size(); i++) {
      double[] remainder = constraintRows.get(i).clone();
      double originalLength = length(remainder);
      if (!Double.isFinite(originalLength) || originalLength == 0.0) {
        return "Constraint '" + constraintNames.get(i) + "' must have finite coefficients that are not all zero";
      }
      for (double[] direction : directions) {
        double projection = 0.0;
        for (int j = 0; j < remainder.length; j++) {
          projection += direction[j] * remainder[j];
        }
        subtractScaled(remainder, direction, projection);
      }
      double remainingLength = length(remainder);
      if (remainingLength <= DEPENDENT_ROW_TOLERANCE * originalLength) {
        return "The constraints are linearly dependent: '" + constraintNames.get(i)
            + "' follows from the constraints before it. Remove it";
      }
      for (int j = 0; j < remainder.length; j++) {
        remainder[j] /= remainingLength;
      }
      directions.add(remainder);
    }
    return null;
  }

  /**
   * Calculates the Euclidean length of a row.
   *
   * @param row the row
   * @return the length
   */
  private static double length(double[] row) {
    double sum = 0.0;
    for (double value : row) {
      sum += value * value;
    }
    return Math.sqrt(sum);
  }

  /**
   * Subtracts a multiple of one row from another.
   *
   * @param target the row to change
   * @param row the row to subtract
   * @param factor the multiple
   */
  private static void subtractScaled(double[] target, double[] row, double factor) {
    for (int j = 0; j < target.length; j++) {
      target[j] -= factor * row[j];
    }
  }

  /**
   * Solves the weighted least squares reconciliation problem.
   *
   * <p>
   * Eliminated variables are first removed from the constraints, see {@link ReducedConstraints}. The closed-form WLS
   * formula then gives the other variables, and the constraints give the eliminated ones. The result has constraint
   * residuals before and after reconciliation, objective value, global chi-square test, and per-variable gross error
   * detection.
   * </p>
   *
   * @param n number of variables
   * @param eliminated the variables whose measured values are left out
   * @param startTime system time when reconciliation started, for timing measurement
   * @return the reconciliation result
   */
  private ReconciliationResult solveWLS(int n, List<ReconciliationVariable> eliminated, long startTime) {
    ReducedConstraints reduced = new ReducedConstraints(constraintRows);
    for (ReconciliationVariable variable : eliminated) {
      reduced.eliminate(variables.indexOf(variable));
    }
    int m = reduced.rows.size();

    double[] measured = new double[n];
    double[] variances = new double[n];
    for (int j = 0; j < n; j++) {
      measured[j] = variables.get(j).getMeasuredValue();
      double sigma = variables.get(j).getUncertainty();
      variances[j] = sigma * sigma;
    }

    // V is diagonal. Scale the columns of A directly to form A*V.
    SimpleMatrix bigA = new SimpleMatrix(m, n);
    SimpleMatrix aTimesV = new SimpleMatrix(m, n);
    for (int i = 0; i < m; i++) {
      double[] row = reduced.rows.get(i);
      for (int j = 0; j < n; j++) {
        bigA.set(i, j, row[j]);
        aTimesV.set(i, j, row[j] * variances[j]);
      }
    }

    // Solve: x_adj = y - V * A^T * solve(A * V * A^T, A * y)
    // Step 1: A * V * A^T (m x m)
    SimpleMatrix avat = aTimesV.mult(bigA.transpose());

    // Step 2: solve(AVAT, A*y) without forming AVAT^-1
    SimpleMatrix imbalance = new SimpleMatrix(m, 1, true, constraintResiduals(reduced.rows, measured));
    SimpleMatrix lagrangeMultipliers = avat.solve(imbalance);

    // Step 3: correction = V * A^T * solve(AVAT, A*y), and reconciled = y - correction
    SimpleMatrix correction = aTimesV.transpose().mult(lagrangeMultipliers);
    double[] reconciled = new double[n];
    for (int j = 0; j < n; j++) {
      reconciled[j] = measured[j] - correction.get(j, 0);
    }
    reduced.calculateEliminated(reconciled);

    // Objective value: sum((x_adj - y)^2 / sigma^2) over the variables that take part with their measured value
    double objectiveValue = 0.0;
    for (int j = 0; j < n; j++) {
      ReconciliationVariable variable = variables.get(j);
      variable.setReconciledValue(reconciled[j]);
      if (!eliminated.contains(variable)) {
        double adjustment = reconciled[j] - measured[j];
        objectiveValue += adjustment * adjustment / variances[j];
      }
    }

    // Gross error detection via normalized residuals
    // Covariance of adjustments: V_adj = V - V * A^T * solve(AVAT, A * V)
    SimpleMatrix solvedAv = avat.solve(aTimesV);
    detectGrossErrors(n, m, aTimesV, solvedAv, eliminated);

    // Build result. Each eliminated variable uses one constraint, so it takes away one degree of freedom.
    ReconciliationResult result = new ReconciliationResult(variables);
    result.setObjectiveValue(objectiveValue);
    result.setChiSquareStatistic(objectiveValue);
    result.setDegreesOfFreedom(m);
    result.setConstraintResidualsBefore(constraintResiduals(constraintRows, measured));
    result.setConstraintResidualsAfter(constraintResiduals(constraintRows, reconciled));

    // Global test: chi-square at given confidence level
    // Use approximate critical values (chi-square table)
    double chiCritical = getChiSquareCritical(m);
    result.setGlobalTestPassed(objectiveValue <= chiCritical);

    // Collect gross errors: the eliminated variables in the order they were found, then those the last test flags
    for (ReconciliationVariable v : eliminated) {
      result.addEliminatedVariable(v);
      result.addGrossError(v);
    }
    for (ReconciliationVariable v : variables) {
      if (v.isGrossError() && !eliminated.contains(v)) {
        result.addGrossError(v);
      }
    }

    result.setComputeTimeMs(System.currentTimeMillis() - startTime);
    logger.info("Data reconciliation completed in {} ms. Objective: {}, Gross errors: {}", result.getComputeTimeMs(),
        objectiveValue, result.getGrossErrors().size());

    return result;
  }

  /**
   * Calculates the imbalance of each constraint.
   *
   * @param rows the constraint rows
   * @param values one value per variable
   * @return the sum of coefficient times value for each row
   */
  private static double[] constraintResiduals(List<double[]> rows, double[] values) {
    double[] residuals = new double[rows.size()];
    for (int i = 0; i < residuals.length; i++) {
      double[] row = rows.get(i);
      for (int j = 0; j < values.length; j++) {
        residuals[i] += row[j] * values[j];
      }
    }
    return residuals;
  }

  /**
   * Detects gross errors using normalized residual tests.
   *
   * <p>
   * For each variable i, the normalized residual is:
   * </p>
   *
   * <pre>
   * r_i = (x_adj_i - y_i) / sqrt(V_ii - V_adj_ii)
   * </pre>
   *
   * <p>
   * If |r_i| exceeds the gross error threshold (z-value), the variable is flagged. An eliminated variable has no test.
   * It keeps its flag and the normalized residual that it was eliminated for.
   * </p>
   *
   * @param n number of variables
   * @param constraintCount number of rows in the constraint matrix
   * @param aTimesV covariance-weighted constraint matrix
   * @param solvedAv solution of (A*V*A^T)*X = A*V
   * @param eliminated the variables whose measured values are left out
   */
  private void detectGrossErrors(int n, int constraintCount, SimpleMatrix aTimesV, SimpleMatrix solvedAv,
      List<ReconciliationVariable> eliminated) {
    for (int i = 0; i < n; i++) {
      ReconciliationVariable v = variables.get(i);
      if (eliminated.contains(v)) {
        continue;
      }
      double sigma = v.getUncertainty();
      double vii = sigma * sigma;
      // Only diagonal elements of the projected covariance enter the normalized residual.
      double projection = 0.0;
      for (int k = 0; k < constraintCount; k++) {
        projection += aTimesV.get(k, i) * solvedAv.get(k, i);
      }
      double vadjii = vii - projection;
      double denominator = vii - vadjii;

      double normalizedResidual = 0.0;
      if (denominator > 1e-20) {
        normalizedResidual = (v.getReconciledValue() - v.getMeasuredValue()) / Math.sqrt(denominator);
      }
      v.setNormalizedResidual(normalizedResidual);
      v.setGrossError(Math.abs(normalizedResidual) > grossErrorThreshold);

      if (v.isGrossError()) {
        logger.warn("Gross error detected: {} (|r|={} > {})", v.getName(), Math.abs(normalizedResidual),
            grossErrorThreshold);
      }
    }
  }

  /**
   * Returns an approximate chi-square critical value at 95% confidence.
   *
   * <p>
   * Uses the Wilson-Hilferty approximation for the chi-square distribution inverse CDF at the 95th percentile.
   * </p>
   *
   * @param dof degrees of freedom (must be positive)
   * @return approximate chi-square critical value at 95% confidence
   */
  private double getChiSquareCritical(int dof) {
    if (dof <= 0) {
      return 0.0;
    }
    // Wilson-Hilferty approximation for chi-square inverse CDF at 95% (z = 1.645)
    double z = 1.645;
    double term = 1.0 - 2.0 / (9.0 * dof) + z * Math.sqrt(2.0 / (9.0 * dof));
    return dof * term * term * term;
  }

  /**
   * Performs reconciliation with iterative gross error elimination.
   *
   * <p>
   * After each reconciliation, the variable with the largest normalized residual above the threshold is left out, and
   * the reconciliation is repeated without its measured value. This continues until no gross errors remain or the
   * maximum elimination count is reached. The returned result is always the reconciliation without the eliminated
   * variables: their reconciled values are calculated from the constraints, and the uncertainties are not changed.
   * </p>
   *
   * <p>
   * The gross errors of the result are the eliminated variables, in the order they were found, followed by variables
   * that still fail the last test. When several variables share the largest residual, the balances cannot tell which
   * one is faulty. Nothing more is then eliminated, and {@link ReconciliationResult#getWarningMessage()} names them.
   * With a single constraint this is always the case.
   * </p>
   *
   * @param maxEliminations maximum number of variables to eliminate, zero or more
   * @return reconciliation result with the final set of gross errors identified
   * @throws IllegalArgumentException if maxEliminations is negative
   */
  public ReconciliationResult reconcileWithGrossErrorElimination(int maxEliminations) {
    if (maxEliminations < 0) {
      throw new IllegalArgumentException("maxEliminations must be zero or more, got: " + maxEliminations);
    }
    List<ReconciliationVariable> eliminated = new ArrayList<ReconciliationVariable>();
    ReconciliationResult result = reconcile();
    while (result.isConverged() && eliminated.size() < maxEliminations) {
      List<ReconciliationVariable> suspects = findLargestGrossErrors(eliminated);
      if (suspects.isEmpty()) {
        break;
      }
      // With one constraint left there is nothing to check a calculated variable against.
      if (suspects.size() > 1 || result.getDegreesOfFreedom() < 2) {
        result.setWarningMessage(describeUnidentifiedGrossError(suspects));
        logger.warn(result.getWarningMessage());
        break;
      }
      ReconciliationVariable worst = suspects.get(0);
      logger.info("Eliminating gross error: {} (|r|={})", worst.getName(), Math.abs(worst.getNormalizedResidual()));
      eliminated.add(worst);
      result = reconcileWithout(eliminated);
    }
    return result;
  }

  /**
   * Finds the variables with the largest normalized residual among those flagged in the last reconciliation.
   *
   * @param eliminated variables that are already left out
   * @return no variable if none is flagged, one if the largest residual is unique, and several if they are equal
   */
  private List<ReconciliationVariable> findLargestGrossErrors(List<ReconciliationVariable> eliminated) {
    double largest = 0.0;
    for (ReconciliationVariable v : variables) {
      if (v.isGrossError() && !eliminated.contains(v)) {
        largest = Math.max(largest, Math.abs(v.getNormalizedResidual()));
      }
    }
    List<ReconciliationVariable> suspects = new ArrayList<ReconciliationVariable>();
    for (ReconciliationVariable v : variables) {
      if (v.isGrossError() && !eliminated.contains(v)
          && Math.abs(v.getNormalizedResidual()) >= largest * (1.0 - EQUAL_RESIDUAL_TOLERANCE)) {
        suspects.add(v);
      }
    }
    return suspects;
  }

  /**
   * Writes the message for a gross error that cannot be tied to one variable.
   *
   * @param suspects the variables with the same largest normalized residual
   * @return the message
   */
  private static String describeUnidentifiedGrossError(List<ReconciliationVariable> suspects) {
    StringBuilder names = new StringBuilder();
    for (ReconciliationVariable suspect : suspects) {
      names.append(names.length() == 0 ? "" : ", ").append(suspect.getName());
    }
    return "A gross error was found, but the faulty variable cannot be identified: " + names
        + ". The balances cannot tell these apart. More balances or measurements are needed";
  }

  /**
   * Convenience method to add a mass balance constraint around a node.
   *
   * <p>
   * Specifies which variables are inlets (+1) and which are outlets (-1) by their names. All other variables get
   * coefficient 0.
   * </p>
   *
   * @param name constraint name (e.g., "Separator mass balance")
   * @param inletNames names of inlet variables
   * @param outletNames names of outlet variables
   * @return this engine for chaining
   * @throws IllegalArgumentException if a variable name is not found
   */
  public DataReconciliationEngine addMassBalanceConstraint(String name, List<String> inletNames,
      List<String> outletNames) {
    double[] coefficients = new double[variables.size()];
    Arrays.fill(coefficients, 0.0);

    for (String inlet : inletNames) {
      int idx = findVariableIndex(inlet);
      if (idx < 0) {
        throw new IllegalArgumentException("Variable not found: " + inlet);
      }
      coefficients[idx] = 1.0;
    }

    for (String outlet : outletNames) {
      int idx = findVariableIndex(outlet);
      if (idx < 0) {
        throw new IllegalArgumentException("Variable not found: " + outlet);
      }
      coefficients[idx] = -1.0;
    }

    return addConstraint(coefficients, name);
  }

  /**
   * Convenience method to add a mass balance constraint using arrays of names.
   *
   * @param name constraint name
   * @param inletNames inlet variable names
   * @param outletNames outlet variable names
   * @return this engine for chaining
   * @throws IllegalArgumentException if a variable name is not found
   */
  public DataReconciliationEngine addMassBalanceConstraint(String name, String[] inletNames, String[] outletNames) {
    return addMassBalanceConstraint(name, Arrays.asList(inletNames), Arrays.asList(outletNames));
  }

  /**
   * Finds the index of a variable by name.
   *
   * @param name variable name to search for
   * @return index in the variables list, or -1 if not found
   */
  private int findVariableIndex(String name) {
    for (int i = 0; i < variables.size(); i++) {
      if (variables.get(i).getName().equals(name)) {
        return i;
      }
    }
    return -1;
  }

  /**
   * Returns a variable by name.
   *
   * @param name the variable name
   * @return the variable, or null if not found
   */
  public ReconciliationVariable getVariable(String name) {
    int idx = findVariableIndex(name);
    return idx >= 0 ? variables.get(idx) : null;
  }

  /**
   * Constraints from which some variables have been removed.
   *
   * <p>
   * An eliminated variable is an unknown. One constraint is used to express it by the other variables, and that
   * expression replaces it in the remaining constraints (Gaussian elimination). What is left are the constraints that
   * still test the other measurements. This is exact. Giving the variable a very large uncertainty in place of this
   * loses all digits when the variable is part of two or more constraints.
   * </p>
   */
  private static final class ReducedConstraints {
    /** Constraint rows without the eliminated variables. */
    private final List<double[]> rows = new ArrayList<double[]>();
    /** The constraint used for each eliminated variable, in the order of elimination. */
    private final List<double[]> definingRows = new ArrayList<double[]>();
    /** Index of each eliminated variable, in the order of elimination. */
    private final List<Integer> eliminatedColumns = new ArrayList<Integer>();

    /**
     * Copies the constraint rows.
     *
     * @param constraintRows the full constraint rows
     */
    private ReducedConstraints(List<double[]> constraintRows) {
      for (double[] row : constraintRows) {
        rows.add(row.clone());
      }
    }

    /**
     * Removes one variable. The constraint with the largest coefficient is used, to keep rounding errors small.
     *
     * @param column index of the variable
     * @throws IllegalStateException if no remaining constraint contains the variable
     */
    private void eliminate(int column) {
      double[] defining = null;
      for (double[] row : rows) {
        if (defining == null || Math.abs(row[column]) > Math.abs(defining[column])) {
          defining = row;
        }
      }
      if (defining == null || defining[column] == 0.0) {
        throw new IllegalStateException("No constraint is left to calculate an eliminated variable");
      }
      rows.remove(defining);
      for (double[] row : rows) {
        subtractScaled(row, defining, row[column] / defining[column]);
        row[column] = 0.0;
      }
      definingRows.add(defining);
      eliminatedColumns.add(column);
    }

    /**
     * Calculates the eliminated variables from the others, the last eliminated one first. A constraint used for one
     * variable can contain those that were eliminated after it, but not those eliminated before it.
     *
     * @param values one value per variable; the values of the eliminated variables are replaced
     */
    private void calculateEliminated(double[] values) {
      for (int k = definingRows.size() - 1; k >= 0; k--) {
        double[] row = definingRows.get(k);
        int column = eliminatedColumns.get(k);
        double sum = 0.0;
        for (int j = 0; j < values.length; j++) {
          sum += j == column ? 0.0 : row[j] * values[j];
        }
        values[column] = -sum / row[column];
      }
    }
  }
}
