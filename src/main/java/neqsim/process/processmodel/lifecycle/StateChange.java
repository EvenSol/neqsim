package neqsim.process.processmodel.lifecycle;

import java.io.Serializable;

/**
 * One value that differs between two saved simulation states.
 *
 * <p>
 * Values are kept as {@link Double} or {@link String}, exactly as they were saved. A {@code null} value means that the
 * state on that side does not hold the property.
 * </p>
 *
 * @author ESOL
 * @version 1.0
 */
public final class StateChange implements Serializable {
  private static final long serialVersionUID = 1000L;

  /** Process area of a multi-area model, or null for a single process. */
  private final String area;

  /** Name of the unit operation or stream that changed. */
  private final String unitName;

  /** Name of the property that changed. */
  private final String property;

  /** Value in the old state, or null when it is not there. */
  private final Serializable oldValue;

  /** Value in the new state, or null when it is not there. */
  private final Serializable newValue;

  /** Unit of measurement, or an empty text when the property has none or it is not known. */
  private final String measurementUnit;

  /**
   * Creates a change record.
   *
   * @param area process area, or null for a single process
   * @param unitName name of the unit operation or stream
   * @param property name of the property
   * @param oldValue value in the old state, or null when it is not there
   * @param newValue value in the new state, or null when it is not there
   * @param measurementUnit unit of measurement, or an empty text
   */
  StateChange(String area, String unitName, String property, Serializable oldValue, Serializable newValue,
      String measurementUnit) {
    this.area = area;
    this.unitName = unitName;
    this.property = property;
    this.oldValue = oldValue;
    this.newValue = newValue;
    this.measurementUnit = measurementUnit;
  }

  /**
   * Gets the process area.
   *
   * @return area name, or null for a single process
   */
  public String getArea() {
    return area;
  }

  /**
   * Gets the name of the unit operation or stream.
   *
   * @return unit name
   */
  public String getUnitName() {
    return unitName;
  }

  /**
   * Gets the name of the property that changed.
   *
   * @return property name
   */
  public String getProperty() {
    return property;
  }

  /**
   * Gets the value in the old state.
   *
   * @return a Double or String, or null when the old state does not hold the property
   */
  public Serializable getOldValue() {
    return oldValue;
  }

  /**
   * Gets the value in the new state.
   *
   * @return a Double or String, or null when the new state does not hold the property
   */
  public Serializable getNewValue() {
    return newValue;
  }

  /**
   * Gets the unit of measurement of both values.
   *
   * @return unit such as "bara" or "K", or an empty text when there is none or it is not known
   */
  public String getMeasurementUnit() {
    return measurementUnit;
  }

  /**
   * Gets the address of the changed value, for example {@code K1.outletPressure} or {@code export::K1.outletPressure}.
   *
   * @return address with area, unit name and property
   */
  public String getAddress() {
    return ProcessStateComparator.qualifiedName(area, unitName) + "." + property;
  }

  /**
   * Describes the change in one line, for example {@code 20.0 -> 25.0 bara}.
   *
   * @return old value, new value and unit of measurement
   */
  public String getDescription() {
    String description = describe(oldValue) + " -> " + describe(newValue);
    return measurementUnit.isEmpty() ? description : description + " " + measurementUnit;
  }

  /**
   * Formats one side of the change.
   *
   * @param value saved value, or null
   * @return the value as text, or "(not saved)" when it is missing
   */
  private static String describe(Serializable value) {
    return value == null ? "(not saved)" : value.toString();
  }

  /** {@inheritDoc} */
  @Override
  public String toString() {
    return getAddress() + ": " + getDescription();
  }
}
