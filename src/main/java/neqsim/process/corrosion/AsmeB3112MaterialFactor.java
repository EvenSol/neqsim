package neqsim.process.corrosion;

/**
 * Material performance factor and temperature factor for steel hydrogen pipelines per ASME B31.12.
 *
 * <p>
 * The material performance factor Hf (Table IX-5A, used with the prescriptive design method, Option A) lowers the
 * allowable stress because hydrogen reduces the ductility and fracture toughness of steel. It falls with the strength
 * of the steel and with the design pressure. Only this class stores the numbers, so that the wall thickness calculation
 * and the materials screening cannot differ.
 * </p>
 *
 * <p>
 * The numbers were taken from two public reproductions of the table that agree in every cell: the IECM technical
 * documentation "Hydrogen Gas Pipeline" (Table 2-4) and the Pipe Eng hydrogen pipe calculator. Neither states the
 * edition of the standard. Check them against the edition that applies to the project before final design.
 * </p>
 *
 * <p>
 * The table has no dependence on the hydrogen fraction. A blend therefore gets the same factor as pure hydrogen, down
 * to {@link #MINIMUM_HYDROGEN_FRACTION}, below which ASME B31.12 does not apply.
 * </p>
 *
 * @author ESOL
 * @version 1.0
 */
public final class AsmeB3112MaterialFactor {

  /** Description of the source of the factors, for use in results. */
  public static final String BASIS = "ASME B31.12 Table IX-5A (Option A), values from public reproductions";

  /** Hydrogen mole fraction below which ASME B31.12 does not apply to a pipeline. */
  public static final double MINIMUM_HYDROGEN_FRACTION = 0.10;

  /** Conversion from bar to psi. */
  private static final double PSI_PER_BAR = 14.503774;

  /**
   * Upper yield strength of each row [MPa]. The table has 52, 60, 70 and 80 ksi. The limits here are the metric grades
   * L360, L415, L485 and L555, so that rounded strengths such as 414 MPa for X60 stay in the row of their grade.
   */
  private static final double[] ROW_YIELD_STRENGTH_MPA = {360.0, 415.0, 485.0, 555.0};

  /** Design pressures of the columns [psig]. Below the first pressure the factor is constant. */
  private static final double[] COLUMN_PRESSURE_PSIG = {2000.0, 2200.0, 2400.0, 2600.0, 2800.0, 3000.0};

  /** Factors, one row for each strength range and one column for each pressure. */
  private static final double[][] FACTORS = {{1.000, 0.954, 0.910, 0.880, 0.840, 0.780},
      {0.874, 0.834, 0.796, 0.770, 0.734, 0.682}, {0.776, 0.742, 0.706, 0.684, 0.652, 0.606},
      {0.694, 0.662, 0.632, 0.610, 0.584, 0.542}};

  /** Highest yield strength in the table [MPa]. */
  public static final double MAXIMUM_YIELD_STRENGTH_MPA = 555.0;

  /** Highest design pressure in the table [bar], equal to 3000 psig. */
  public static final double MAXIMUM_PRESSURE_BAR = 3000.0 / PSI_PER_BAR;

  /** Temperatures of the temperature factor table [C], equal to 250, 300, 350, 400 and 450 F. */
  private static final double[] TEMPERATURE_C = {121.0, 149.0, 177.0, 204.0, 232.0};

  /** Temperature factors for steel pipe. */
  private static final double[] TEMPERATURE_FACTORS = {1.000, 0.967, 0.933, 0.900, 0.867};

  /** Prevent construction of this utility class. */
  private AsmeB3112MaterialFactor() {
  }

  /**
   * Returns the material performance factor.
   *
   * <p>
   * The row is the first one with a strength limit at or above the yield strength. Between the pressures of the table
   * the factor is linear, as the notes of the table allow.
   * </p>
   *
   * @param yieldStrengthMPa specified minimum yield strength [MPa]
   * @param designPressureBar design pressure [bar]
   * @return material performance factor, between 0 and 1
   * @throws IllegalArgumentException if a value is not positive or is outside the table
   */
  public static double materialFactor(double yieldStrengthMPa, double designPressureBar) {
    if (!(yieldStrengthMPa > 0.0) || yieldStrengthMPa > MAXIMUM_YIELD_STRENGTH_MPA) {
      throw new IllegalArgumentException("ASME B31.12 has no hydrogen material factor for a yield strength of "
          + yieldStrengthMPa + " MPa. The table covers strengths above 0 and up to " + MAXIMUM_YIELD_STRENGTH_MPA
          + " MPa (X80).");
    }
    if (!(designPressureBar > 0.0) || designPressureBar > MAXIMUM_PRESSURE_BAR) {
      throw new IllegalArgumentException("ASME B31.12 has no hydrogen material factor for a design pressure of "
          + designPressureBar + " bar. The table covers pressures above 0 and up to 206.8 bar (3000 psig).");
    }
    int row = 0;
    while (yieldStrengthMPa > ROW_YIELD_STRENGTH_MPA[row]) {
      row++;
    }
    return interpolate(COLUMN_PRESSURE_PSIG, FACTORS[row], designPressureBar * PSI_PER_BAR);
  }

  /**
   * Returns the temperature factor for steel pipe, 1.0 up to 121 C and linear between the tabulated temperatures.
   *
   * @param designTemperatureC design temperature [C]
   * @return temperature factor, between 0 and 1
   * @throws IllegalArgumentException if the temperature is not a number or is above 232 C, where the table ends
   */
  public static double temperatureFactor(double designTemperatureC) {
    double highest = TEMPERATURE_C[TEMPERATURE_C.length - 1];
    if (Double.isNaN(designTemperatureC) || designTemperatureC > highest) {
      throw new IllegalArgumentException("ASME B31.12 has no temperature factor for a design temperature of "
          + designTemperatureC + " C. The table ends at " + highest + " C (450 F).");
    }
    return interpolate(TEMPERATURE_C, TEMPERATURE_FACTORS, designTemperatureC);
  }

  /**
   * Interpolates linearly in a table, with a constant value below its first point.
   *
   * @param points increasing points of the table
   * @param values value at each point
   * @param point point to find the value for
   * @return interpolated value, or the last value at and above the last point
   */
  private static double interpolate(double[] points, double[] values, double point) {
    if (point <= points[0]) {
      return values[0];
    }
    for (int i = 1; i < points.length; i++) {
      if (point <= points[i]) {
        double share = (point - points[i - 1]) / (points[i] - points[i - 1]);
        return values[i - 1] + share * (values[i] - values[i - 1]);
      }
    }
    return values[values.length - 1];
  }
}
