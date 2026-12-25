package neqsim.process.equipment.pipeline;

import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.Logger;
import neqsim.thermo.phase.PhaseInterface;
import neqsim.thermo.phase.PhaseType;
import neqsim.thermo.system.SystemInterface;

/**
 * Gas and combined liquid properties of a flashed fluid, as needed by two-phase pressure drop correlations.
 *
 * <p>
 * The correlations know one gas and one liquid, while a well can carry gas, oil and water. All phases that are not gas
 * are therefore combined to one liquid: the volume flows are added, and density and viscosity are weighted by volume
 * flow. Density weighted this way keeps the mass flow, so no phase can disappear from the weight of the column.
 * Emulsion viscosity and slip between oil and water are not included.
 * </p>
 *
 * <p>
 * Phases are found by type and not by number, because the number of a phase depends on which other phases are present.
 * </p>
 *
 * @author NeqSim development team
 * @version 1.0
 */
final class GasLiquidState {
  /** Logger object for class. */
  private static final Logger logger = LogManager.getLogger(GasLiquidState.class);

  /** Gas-water interfacial tension used by the pipe correlations, N/m. */
  private static final double WATER_SURFACE_TENSION = 0.072;
  /** Gas-oil interfacial tension used when the property model gives no usable value, N/m. */
  private static final double DEFAULT_OIL_SURFACE_TENSION = 0.02;
  /** Lowest gas-oil interfacial tension accepted from the property model, N/m. */
  private static final double MINIMUM_OIL_SURFACE_TENSION = 1.0e-6;
  /** Largest accepted relative difference between the phase flows and the total mass flow. */
  private static final double MASS_BALANCE_TOLERANCE = 0.01;

  /** Sum of the phases on the gas side. */
  private final PhaseSum gas = new PhaseSum();
  /** Sum of the phases on the liquid side. */
  private final PhaseSum liquid = new PhaseSum();

  /** Volume flow of several phases with their volume-weighted properties. */
  private static final class PhaseSum {
    /** Volume flow in m3/s. */
    private double volumeFlow = 0.0;
    /** Sum of density times volume flow, which is the mass flow in kg/s. */
    private double massFlow = 0.0;
    /** Sum of viscosity times volume flow. */
    private double viscosityFlow = 0.0;

    /**
     * Adds one phase.
     *
     * @param phase phase with initialised physical properties
     */
    private void add(PhaseInterface phase) {
      double flow = phase.getFlowRate("m3/sec");
      volumeFlow += flow;
      massFlow += flow * phase.getDensity("kg/m3");
      viscosityFlow += flow * phase.getViscosity("kg/msec");
    }
  }

  /** Use {@link #read(SystemInterface)} to create an instance. */
  private GasLiquidState() {
  }

  /**
   * Reads the phases of a fluid. A warning is logged when the phase flows do not add up to the total mass flow.
   *
   * @param fluid fluid after a flash and {@code initProperties()}
   * @return gas and combined liquid properties
   */
  static GasLiquidState read(SystemInterface fluid) {
    GasLiquidState state = new GasLiquidState();
    for (int i = 0; i < fluid.getNumberOfPhases(); i++) {
      PhaseInterface phase = fluid.getPhase(i);
      if (phase.getType() == PhaseType.GAS) {
        state.gas.add(phase);
      } else {
        state.liquid.add(phase);
      }
    }
    double totalMassFlow = fluid.getFlowRate("kg/sec");
    double phaseMassFlow = state.gas.massFlow + state.liquid.massFlow;
    if (!(Math.abs(phaseMassFlow - totalMassFlow) <= MASS_BALANCE_TOLERANCE * totalMassFlow)) {
      logger.warn("The phase flows add up to {} kg/s, but the total flow is {} kg/s; the pressure drop is uncertain",
          phaseMassFlow, totalMassFlow);
    }
    return state;
  }

  /**
   * Calculates the interfacial tension between the gas and the combined liquid for the pipe correlations.
   *
   * <p>
   * The gas-oil value comes from the property model and the gas-water value is a constant. With both liquids present
   * the two are weighted by volume flow, so the result goes smoothly to the value of either liquid alone.
   * </p>
   *
   * @param fluid fluid after a flash and {@code initProperties()}, with a gas and at least one liquid phase
   * @return interfacial tension in N/m
   */
  static double gasLiquidSurfaceTension(SystemInterface fluid) {
    int gasIndex = fluid.getPhaseNumberOfPhase("gas");
    double volumeFlow = 0.0;
    double weightedTension = 0.0;
    double lastTension = DEFAULT_OIL_SURFACE_TENSION;
    int liquids = 0;
    for (int i = 0; i < fluid.getNumberOfPhases(); i++) {
      PhaseType type = fluid.getPhase(i).getType();
      if (type == PhaseType.GAS) {
        continue;
      }
      lastTension = type == PhaseType.AQUEOUS ? WATER_SURFACE_TENSION : gasOilSurfaceTension(fluid, i, gasIndex);
      double flow = fluid.getPhase(i).getFlowRate("m3/sec");
      volumeFlow += flow;
      weightedTension += flow * lastTension;
      liquids++;
    }
    return liquids > 1 && volumeFlow > 0.0 ? weightedTension / volumeFlow : lastTension;
  }

  /**
   * Reads the gas-oil interfacial tension, with a typical value where the model gives none.
   *
   * @param fluid fluid after a flash and {@code initProperties()}
   * @param oilIndex phase number of the oil
   * @param gasIndex phase number of the gas
   * @return interfacial tension in N/m
   */
  private static double gasOilSurfaceTension(SystemInterface fluid, int oilIndex, int gasIndex) {
    double tension = fluid.getInterphaseProperties().getSurfaceTension(oilIndex, gasIndex);
    return tension >= MINIMUM_OIL_SURFACE_TENSION ? tension : DEFAULT_OIL_SURFACE_TENSION;
  }

  /**
   * Checks whether gas and liquid flow together, so that slip has to be considered.
   *
   * @return true if both the gas and the liquid flow are above zero
   */
  boolean hasGasAndLiquid() {
    return gas.volumeFlow > 0.0 && liquid.volumeFlow > 0.0;
  }

  /**
   * Gets the gas volume flow.
   *
   * @return volume flow in m3/s
   */
  double getGasVolumeFlow() {
    return gas.volumeFlow;
  }

  /**
   * Gets the volume flow of all liquids.
   *
   * @return volume flow in m3/s
   */
  double getLiquidVolumeFlow() {
    return liquid.volumeFlow;
  }

  /**
   * Gets the gas density.
   *
   * @return density in kg/m3, NaN without gas
   */
  double getGasDensity() {
    return gas.massFlow / gas.volumeFlow;
  }

  /**
   * Gets the density of the combined liquid.
   *
   * @return density in kg/m3, NaN without liquid
   */
  double getLiquidDensity() {
    return liquid.massFlow / liquid.volumeFlow;
  }

  /**
   * Gets the gas viscosity.
   *
   * @return dynamic viscosity in Pa s, NaN without gas
   */
  double getGasViscosity() {
    return gas.viscosityFlow / gas.volumeFlow;
  }

  /**
   * Gets the viscosity of the combined liquid.
   *
   * @return dynamic viscosity in Pa s, NaN without liquid
   */
  double getLiquidViscosity() {
    return liquid.viscosityFlow / liquid.volumeFlow;
  }

  /**
   * Gets the density of all phases moving at the same velocity. Slip and friction can only add to the weight of this
   * column in upward flow, so it is the lowest possible one.
   *
   * @return density in kg/m3
   */
  double getNoSlipDensity() {
    return (gas.massFlow + liquid.massFlow) / (gas.volumeFlow + liquid.volumeFlow);
  }

  /**
   * Gets the volume-weighted viscosity of all phases.
   *
   * @return dynamic viscosity in Pa s
   */
  double getNoSlipViscosity() {
    return (gas.viscosityFlow + liquid.viscosityFlow) / (gas.volumeFlow + liquid.volumeFlow);
  }
}
