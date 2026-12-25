package neqsim.process.logic.voting;

import java.util.ArrayList;
import java.util.List;
import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.Logger;

/**
 * Generic voting logic evaluator for redundant sensors or conditions.
 *
 * <p>
 * Voting logic is used throughout process control and safety systems to increase reliability by requiring multiple
 * independent signals to agree before taking action. This generic implementation supports:
 * <ul>
 * <li>Digital voting (boolean conditions: 1oo2, 2oo3, etc.)</li>
 * <li>Analog voting (continuous values: average, median, mid-value select)</li>
 * <li>Configurable voting patterns</li>
 * <li>Exclusion of faulty sensors and of readings that are missing, NaN or infinite</li>
 * </ul>
 *
 * <p>
 * An excluded sensor gives no vote, and the number of votes needed stays the same. A 2oo3 group with one faulty sensor
 * therefore works as 2oo2 on the two good ones. When fewer good sensors are left than the votes needed, the group can
 * never trip on its readings; {@link #setTripOnLostVotingCapacity(boolean)} chooses the answer for that case.
 *
 * <p>
 * Common applications:
 * <ul>
 * <li>Safety systems (HIPPS, Fire &amp; Gas, ESD)</li>
 * <li>Critical process measurements (pressure, temperature, level)</li>
 * <li>Redundant control loops</li>
 * <li>Quality measurements</li>
 * </ul>
 *
 * <p>
 * Example usage:
 *
 * <pre>
 * // Digital voting: 2 out of 3 pressure switches must be high
 * VotingEvaluator&lt;Boolean&gt; pressureVoting = new VotingEvaluator&lt;&gt;(VotingPattern.TWO_OUT_OF_THREE);
 * pressureVoting.addInput(pt1.isHigh(), pt1.isFaulty());
 * pressureVoting.addInput(pt2.isHigh(), pt2.isFaulty());
 * pressureVoting.addInput(pt3.isHigh(), pt3.isFaulty());
 * pressureVoting.setTripOnLostVotingCapacity(true); // trip when two or more sensors are lost
 * boolean pressureHigh = pressureVoting.evaluateDigital();
 *
 * // Analog voting: median of 3 temperature sensors
 * VotingEvaluator&lt;Double&gt; tempVoting = new VotingEvaluator&lt;&gt;(VotingPattern.TWO_OUT_OF_THREE);
 * tempVoting.addInput(tt1.getValue(), tt1.isFaulty());
 * tempVoting.addInput(tt2.getValue(), tt2.isFaulty());
 * tempVoting.addInput(tt3.getValue(), tt3.isFaulty());
 * double temperature = tempVoting.evaluateMedian();
 * </pre>
 *
 * @param <T> type of input values (Boolean for digital, Double for analog)
 * @author ESOL
 * @version 1.0
 */
public class VotingEvaluator<T> {
  /** Logger for lost voting capacity. */
  private static final Logger logger = LogManager.getLogger(VotingEvaluator.class);

  private final VotingPattern pattern;
  private final List<VotingInput<T>> inputs = new ArrayList<>();
  /** Answer of the digital vote when too few good sensors are left to reach the votes needed. */
  private boolean tripOnLostVotingCapacity;
  /** Prevents the same warning at every time step while the capacity stays lost. */
  private boolean lostCapacityReported;

  /**
   * Creates a voting evaluator with specified pattern.
   *
   * @param pattern voting pattern (1oo1, 1oo2, 2oo2, 2oo3, etc.)
   */
  public VotingEvaluator(VotingPattern pattern) {
    this.pattern = pattern;
  }

  /**
   * Adds an input to the voting group.
   *
   * <p>
   * A value that is null, NaN or infinite is treated as a faulty input, whatever the flag says.
   * </p>
   *
   * @param value current value (Boolean or Double)
   * @param faulty true if this input is faulty
   */
  public void addInput(T value, boolean faulty) {
    inputs.add(new VotingInput<>(value, faulty));
  }

  /**
   * Clears all inputs.
   */
  public void clearInputs() {
    inputs.clear();
  }

  /**
   * Chooses the answer when too few good sensors are left to reach the votes needed.
   *
   * @param enabled true to trip on lost voting capacity, false (default) to give no trip and log a warning
   */
  public void setTripOnLostVotingCapacity(boolean enabled) {
    tripOnLostVotingCapacity = enabled;
  }

  /**
   * Checks the answer chosen for lost voting capacity.
   *
   * @return true if the group trips when the votes needed can no longer be reached
   */
  public boolean isTripOnLostVotingCapacity() {
    return tripOnLostVotingCapacity;
  }

  /**
   * Checks if the group has fewer good sensors than the pattern asks for.
   *
   * @return true if any sensor is faulty, has no usable value or is missing
   */
  public boolean isDegraded() {
    return getValidInputCount() < pattern.getTotalSensors();
  }

  /**
   * Checks if too few good sensors are left to ever reach the votes needed.
   *
   * @return true if the group can not trip on its readings
   */
  public boolean isVotingCapacityLost() {
    return getValidInputCount() < pattern.getRequiredTrue();
  }

  /**
   * Evaluates digital (boolean) voting.
   *
   * <p>
   * Counts how many good inputs are TRUE and compares with the votes needed, for example two for 2oo3. A faulty input
   * gives no vote, but does not stop the good ones from tripping. When the good inputs are fewer than the votes needed,
   * the answer is the one chosen with {@link #setTripOnLostVotingCapacity(boolean)}.
   * </p>
   *
   * @return true if voting condition is met
   * @throws IllegalStateException if the number of inputs differs from the pattern, or an input is not Boolean
   */
  public boolean evaluateDigital() {
    if (inputs.size() != pattern.getTotalSensors()) {
      throw new IllegalStateException(pattern.getNotation() + " voting needs " + pattern.getTotalSensors()
          + " inputs, but has " + inputs.size() + ". Add a broken sensor as a faulty input instead of leaving it out.");
    }

    int trueCount = 0;
    for (VotingInput<T> input : inputs) {
      if (input.isUsable()) {
        if (!(input.value instanceof Boolean)) {
          throw new IllegalStateException("Digital voting needs Boolean inputs, but got " + input.value);
        }
        if ((Boolean) input.value) {
          trueCount++;
        }
      }
    }

    if (isVotingCapacityLost()) {
      reportLostCapacity();
      return tripOnLostVotingCapacity;
    }
    lostCapacityReported = false;
    return pattern.evaluate(trueCount);
  }

  /**
   * Logs once that the group can no longer trip on its readings.
   */
  private void reportLostCapacity() {
    if (!lostCapacityReported) {
      lostCapacityReported = true;
      logger.warn("{} voting has only {} good sensors and can not reach its votes; the answer is set to {}",
          pattern.getNotation(), getValidInputCount(), tripOnLostVotingCapacity ? "trip" : "no trip");
    }
  }

  /**
   * Evaluates analog voting using median selection.
   *
   * <p>
   * Returns the median value of the good inputs. Median is preferred over average for safety systems as it's less
   * sensitive to outliers.
   * </p>
   *
   * @return median value
   * @throws IllegalStateException if inputs are not numeric or no good inputs are left
   */
  public double evaluateMedian() {
    List<Double> validValues = getSortedValidValues();
    if (validValues.isEmpty()) {
      throw new IllegalStateException("No valid inputs for median calculation");
    }

    int size = validValues.size();
    if (size % 2 == 0) {
      return (validValues.get(size / 2 - 1) + validValues.get(size / 2)) / 2.0;
    } else {
      return validValues.get(size / 2);
    }
  }

  /**
   * Evaluates analog voting using average.
   *
   * @return average of the good inputs
   * @throws IllegalStateException if inputs are not numeric or no good inputs are left
   */
  public double evaluateAverage() {
    List<Double> validValues = getSortedValidValues();
    if (validValues.isEmpty()) {
      throw new IllegalStateException("No valid inputs for average calculation");
    }

    double sum = 0.0;
    for (double value : validValues) {
      sum += value;
    }
    return sum / validValues.size();
  }

  /**
   * Evaluates analog voting using mid-value select.
   *
   * <p>
   * For 3 inputs, returns the middle value (not highest, not lowest). This provides some outlier rejection like median
   * but is more intuitive for 3-input systems.
   * </p>
   *
   * @return mid-value
   * @throws IllegalStateException if inputs are not numeric or fewer than three good inputs are left
   */
  public double evaluateMidValue() {
    List<Double> validValues = getSortedValidValues();
    if (validValues.size() < 3) {
      throw new IllegalStateException("Mid-value select requires at least 3 valid inputs");
    }
    return validValues.get(validValues.size() / 2);
  }

  /**
   * Collects the readings of the good sensors for the analog methods.
   *
   * @return good readings in rising order
   * @throws IllegalStateException if a good input is not a number
   */
  private List<Double> getSortedValidValues() {
    List<Double> validValues = new ArrayList<>();
    for (VotingInput<T> input : inputs) {
      if (input.isUsable()) {
        if (!(input.value instanceof Number)) {
          throw new IllegalStateException("Analog voting needs numeric inputs, but got " + input.value);
        }
        validValues.add(((Number) input.value).doubleValue());
      }
    }
    validValues.sort(Double::compareTo);
    return validValues;
  }

  /**
   * Gets the voting pattern.
   *
   * @return voting pattern
   */
  public VotingPattern getPattern() {
    return pattern;
  }

  /**
   * Gets the number of valid inputs: not faulty, and with a value that is not null, NaN or infinite.
   *
   * @return valid input count
   */
  public int getValidInputCount() {
    int count = 0;
    for (VotingInput<T> input : inputs) {
      if (input.isUsable()) {
        count++;
      }
    }
    return count;
  }

  /**
   * Gets the number of faulty inputs, including those without a usable value.
   *
   * @return faulty input count
   */
  public int getFaultyInputCount() {
    return inputs.size() - getValidInputCount();
  }

  /**
   * Gets the total number of inputs.
   *
   * @return total input count
   */
  public int getTotalInputCount() {
    return inputs.size();
  }

  /**
   * Internal class to store voting input with fault status.
   *
   * @param <T> the type of value stored in this voting input
   */
  private static class VotingInput<T> {
    final T value;
    final boolean faulty;

    /**
     * Creates a voting input.
     *
     * @param value sensor reading
     * @param faulty true if the sensor is marked as faulty
     */
    VotingInput(T value, boolean faulty) {
      this.value = value;
      this.faulty = faulty;
    }

    /**
     * Checks if the sensor may vote. NaN must be left out here: it would make an average NaN, and it sorts as the
     * highest value in a median, so a comparison with a limit would go wrong without any message.
     *
     * @return true if the sensor is not faulty and its value is not null, NaN or infinite
     */
    boolean isUsable() {
      if (faulty || value == null) {
        return false;
      }
      return !(value instanceof Number) || Double.isFinite(((Number) value).doubleValue());
    }
  }
}
