package neqsim.process.controllerdevice;

import java.util.Locale;
import neqsim.process.measurementdevice.LevelTransmitter;
import neqsim.process.measurementdevice.MeasurementDeviceInterface;
import neqsim.process.measurementdevice.PressureTransmitter;
import neqsim.util.unit.PressureUnit;

/**
 * Finds controller set points that the measured variable can never reach.
 *
 * <p>
 * A controller works on the difference between the measurement and the set point. A set point that is not a number
 * makes every later output not a number, and an impossible one drives the output to its limit. Neither gives an error
 * by itself, so the value is checked before the controller uses it.
 * </p>
 *
 * <p>
 * Only limits that follow from the meaning of the unit are used: a fraction is 0 to 1, a percentage is 0 to 100, and an
 * absolute pressure is not negative. All other units accept every finite value. The range of the transmitter is not
 * used, because it scales the error and often keeps its default of 0 to 1.
 * </p>
 *
 * @author ESOL
 * @version 1.0
 */
final class ControllerSetPointValidator {
  /** Unit text of a controller or an instrument that has not been given a unit. */
  private static final String UNKNOWN_UNIT = "[?]";

  /**
   * Not for use, because all methods are static.
   */
  private ControllerSetPointValidator() {
  }

  /**
   * Refuses a set point that is not a finite number.
   *
   * @param controllerName name of the controller for the message
   * @param setPoint new set point
   * @throws IllegalArgumentException if the set point is NaN or infinite
   */
  static void requireFinite(String controllerName, double setPoint) {
    if (!Double.isFinite(setPoint)) {
      throw new IllegalArgumentException(
          "Set point of controller '" + controllerName + "' must be a finite number, but was " + setPoint + ".");
    }
  }

  /**
   * Refuses a set point that is outside the range of its unit.
   *
   * @param controllerName name of the controller for the message
   * @param setPoint finite set point
   * @param unit unit of the set point; when it is blank, the set point is in the unit of the transmitter
   * @param transmitter instrument that measures the controlled variable, or {@code null} when it is not known yet
   * @throws IllegalArgumentException if the measured variable can never have this value
   */
  static void requirePossible(String controllerName, double setPoint, String unit,
      MeasurementDeviceInterface transmitter) {
    String effectiveUnit = findEffectiveUnit(unit, transmitter);
    switch (effectiveUnit.toLowerCase(Locale.ROOT)) {
    case "fraction":
      requireFraction(controllerName, setPoint);
      break;
    case "%":
    case "percent":
      if (setPoint < 0.0 || setPoint > 100.0) {
        throw new IllegalArgumentException("Set point of controller '" + controllerName + "' in " + effectiveUnit
            + " must be from 0 to 100, but was " + setPoint + ".");
      }
      break;
    default:
      requirePossiblePressure(controllerName, setPoint, effectiveUnit, transmitter);
      break;
    }
  }

  /**
   * Finds the unit that the set point is compared in.
   *
   * @param unit unit of the controller, may be blank
   * @param transmitter instrument that measures the controlled variable, or {@code null}
   * @return unit of the controller, else that of the transmitter, else an empty text
   */
  private static String findEffectiveUnit(String unit, MeasurementDeviceInterface transmitter) {
    if (!isBlank(unit)) {
      return unit;
    }
    if (transmitter == null) {
      return "";
    }
    if (!isBlank(transmitter.getUnit())) {
      return transmitter.getUnit();
    }
    // A level transmitter has an empty unit, but always gives the level as a fraction of the vessel.
    return transmitter instanceof LevelTransmitter ? "fraction" : "";
  }

  /**
   * Tells whether a unit says nothing about the value.
   *
   * @param unit unit text, may be {@code null}
   * @return true when no unit has been given
   */
  private static boolean isBlank(String unit) {
    return unit == null || unit.trim().isEmpty() || UNKNOWN_UNIT.equals(unit);
  }

  /**
   * Refuses a fraction outside 0 to 1, and gives the value to use if a percentage was meant.
   *
   * @param controllerName name of the controller for the message
   * @param setPoint finite set point
   * @throws IllegalArgumentException if the set point is not from 0 to 1
   */
  private static void requireFraction(String controllerName, double setPoint) {
    if (setPoint >= 0.0 && setPoint <= 1.0) {
      return;
    }
    String message = "Set point of controller '" + controllerName + "' must be a fraction from 0 to 1, but was "
        + setPoint + ".";
    if (setPoint > 1.0 && setPoint <= 100.0) {
      message += " If this is a percentage, use " + setPoint / 100.0 + ".";
    }
    throw new IllegalArgumentException(message);
  }

  /**
   * Refuses a negative absolute pressure.
   *
   * <p>
   * The units bara and psia are always absolute. A unit such as bar can also be a pressure difference, which may be
   * negative, so the other pressure units are checked only when a pressure transmitter shows that the controlled
   * variable is the pressure itself. A gauge pressure is converted, so a small negative value is accepted.
   * </p>
   *
   * @param controllerName name of the controller for the message
   * @param setPoint finite set point
   * @param unit unit of the set point
   * @param transmitter instrument that measures the controlled variable, or {@code null}
   * @throws IllegalArgumentException if the absolute pressure is below zero
   */
  private static void requirePossiblePressure(String controllerName, double setPoint, String unit,
      MeasurementDeviceInterface transmitter) {
    if (setPoint >= 0.0) {
      return;
    }
    boolean alwaysAbsolute = "bara".equalsIgnoreCase(unit) || "psia".equalsIgnoreCase(unit);
    if (!alwaysAbsolute && !(transmitter instanceof PressureTransmitter)) {
      return;
    }
    if (new PressureUnit(setPoint, unit).getValue("bara") < 0.0) {
      throw new IllegalArgumentException("Set point of controller '" + controllerName
          + "' must not be below zero absolute pressure, but was " + setPoint + " " + unit + ".");
    }
  }
}
