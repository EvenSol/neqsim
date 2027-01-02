package neqsim.pvtsimulation.regression;

/**
 * PVT experiment identifiers, including reserved protocols without regression implementations. Evaluator and
 * data-ingestion support cover CCE, CVD, DLE, separator, viscosity, saturation pressure and separator trains.
 *
 * @author ESOL
 * @version 1.0
 */
public enum ExperimentType {
  /**
   * Constant Composition Expansion.
   */
  CCE,

  /**
   * Constant Volume Depletion.
   */
  CVD,

  /**
   * Differential Liberation Expansion.
   */
  DLE,

  /**
   * Separator Test.
   */
  SEPARATOR,

  /**
   * Viscosity measurements.
   */
  VISCOSITY,

  /**
   * Bubble- or dew-point saturation pressure.
   */
  SATURATION_PRESSURE,

  /**
   * Reserved swelling target; regression data ingestion and evaluation are not implemented.
   */
  SWELLING,

  /** Connected separator train with one stock-tank basis. Appended to preserve existing ordinals. */
  SEPARATOR_TRAIN
}
