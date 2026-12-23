package neqsim.process.mechanicaldesign.pipeline;

import java.util.LinkedHashMap;
import java.util.Map;
import java.util.regex.Pattern;
import neqsim.process.corrosion.AsmeB3112MaterialFactor;
import neqsim.process.equipment.ProcessEquipmentInterface;
import neqsim.process.mechanicaldesign.MechanicalDesign;

/**
 * Hydrogen pipeline mechanical design per ASME B31.12 and DNV-ST-F101.
 *
 * <p>
 * Extends the standard pipeline mechanical design with hydrogen-specific considerations:
 * </p>
 * <ul>
 * <li>Hydrogen embrittlement derating factors per ASME B31.12</li>
 * <li>Material compatibility assessment for hydrogen service</li>
 * <li>Design factor reduction for hydrogen pipelines</li>
 * <li>Fatigue considerations for cyclic hydrogen loading</li>
 * <li>Permeation rate estimation</li>
 * </ul>
 *
 * <h2>Design Standards</h2>
 * <ul>
 * <li>ASME B31.12 — Hydrogen Piping and Pipelines (primary)</li>
 * <li>DNV-ST-F101 — Submarine Pipeline Systems</li>
 * <li>EIGA 121/14 — Hydrogen Pipeline Systems</li>
 * <li>CGA G-5.6 — Hydrogen Pipeline Systems</li>
 * </ul>
 *
 * <h2>Wall thickness</h2>
 *
 * <p>
 * The wall follows from t = P D / (2 S F E T Hf) plus the corrosion allowance. The material performance factor Hf comes
 * from {@link AsmeB3112MaterialFactor} and depends on the strength of the steel and the design pressure. It applies in
 * full from 10 % hydrogen, because the standard does not reduce it for blends. Hf belongs to the prescriptive design
 * method (Option A), where the highest design factor F is 0.50.
 * </p>
 *
 * <table>
 * <caption>Material performance factor Hf</caption>
 * <tr>
 * <th>Material Grade</th>
 * <th>Up to 138 bar</th>
 * <th>152 bar</th>
 * <th>207 bar</th>
 * </tr>
 * <tr>
 * <td>API 5L B, X42, X46, X52</td>
 * <td>1.0</td>
 * <td>0.954</td>
 * <td>0.780</td>
 * </tr>
 * <tr>
 * <td>API 5L X56, X60</td>
 * <td>0.874</td>
 * <td>0.834</td>
 * <td>0.682</td>
 * </tr>
 * <tr>
 * <td>API 5L X65, X70</td>
 * <td>0.776</td>
 * <td>0.742</td>
 * <td>0.606</td>
 * </tr>
 * <tr>
 * <td>API 5L X80</td>
 * <td>0.694</td>
 * <td>0.662</td>
 * <td>0.542</td>
 * </tr>
 * </table>
 *
 * <h2>Usage Example</h2>
 *
 * <pre>{@code
 * AdiabaticPipe pipe = new AdiabaticPipe("H2 Pipeline", stream);
 * pipe.setDiameter(0.508);
 * pipe.setLength(150000.0);
 *
 * HydrogenPipelineDesign design = new HydrogenPipelineDesign(pipe);
 * design.setMaxOperationPressure(100.0);
 * design.setDesignPressure(110.0);
 * design.setDesignTemperature(60.0);
 * design.setMaterialGrade("X52");
 * design.setHydrogenMoleFraction(1.0);
 * design.calcDesign();
 *
 * double wallThickness = design.getRequiredWallThickness();
 * boolean compatible = design.isMaterialCompatible();
 * }</pre>
 *
 * @author esol
 * @version 1.0
 */
public class HydrogenPipelineDesign extends MechanicalDesign {
  /** Serialization version UID. */
  private static final long serialVersionUID = 1000L;

  /** Outer diameter [m]. */
  private double outerDiameter = 0.508;

  /** Design pressure [bara]. */
  private double designPressure = 100.0;

  /** Design temperature [C]. */
  private double designTemperature = 60.0;

  /** Material grade per API 5L. */
  private String materialGrade = "X52";

  /** SMYS of selected material [MPa]. */
  private double smys = 358.0;

  /** SMTS of selected material [MPa]. */
  private double smts = 455.0;

  /** Hydrogen mole fraction in transported gas [0-1]. */
  private double hydrogenMoleFraction = 1.0;

  /** Design factor per ASME B31.12 (lower than natural gas). */
  private double designFactor = 0.50;

  /** Joint factor (1.0 for seamless or SAW). */
  private double jointFactor = 1.0;

  /** Temperature derating factor. */
  private double temperatureDeratingFactor = 1.0;

  /** Hydrogen derating factor based on material grade. */
  private double hydrogenDeratingFactor = 1.0;

  /** Corrosion allowance [mm]. */
  private double corrosionAllowance = 1.0;

  /** Required wall thickness [mm]. */
  private double requiredWallThickness = 0.0;

  /** Pipeline length [m]. */
  private double pipelineLength = 50000.0;

  /** Water depth for subsea pipelines [m], 0 for onshore. */
  private double waterDepth = 0.0;

  /** Calculated hydrogen permeation rate [mol/(m2 s)]. */
  private double permeationRate = 0.0;

  /** Whether the material is compatible with hydrogen. */
  private boolean materialCompatible = true;

  /** Text before and after the grade name, such as "API 5L" and "PSL2". */
  private static final Pattern GRADE_DECORATION =
      Pattern.compile("^(API[\\s-]*)?(5L[\\s-]*)?(GRADE\\s+|GR\\.?\\s+)?|[\\s-]*PSL[\\s-]*[12]$");

  /** Permeability prefactor of ferritic steel A517 F [mol/(m s MPa^0.5)], Louthan et al. (1976), 260 to 700 K. */
  private static final double PERMEABILITY_PREFACTOR = 1.5e-4;

  /** Activation energy of the permeability [J/mol], from the same source. */
  private static final double PERMEABILITY_ACTIVATION_ENERGY = 39300.0;

  /** Gas constant [J/(mol K)]. */
  private static final double GAS_CONSTANT = 8.314462618;

  /** Highest SMYS that this screening recommends for hydrogen service [MPa]. */
  private static final double MAX_SMYS_H2_MPA = 480.0;

  /**
   * Constructor for HydrogenPipelineDesign.
   *
   * @param equipment the pipeline equipment
   */
  public HydrogenPipelineDesign(ProcessEquipmentInterface equipment) {
    super(equipment);
  }

  /**
   * {@inheritDoc}
   *
   * @throws IllegalArgumentException if an input is not physical, or if the pressure, temperature or strength is
   *         outside the tables of ASME B31.12. The calculated results are then NaN and not those of an earlier
   *         calculation.
   */
  @Override
  public void calcDesign() {
    clearResults();
    validateInput();

    temperatureDeratingFactor = AsmeB3112MaterialFactor.temperatureFactor(designTemperature);
    hydrogenDeratingFactor = calculateHydrogenDeratingFactor();
    materialCompatible = smys <= MAX_SMYS_H2_MPA;

    // Barlow's formula with the factors of ASME B31.12: t = P * D / (2 * S * F * E * T * Hf)
    double allowableStressMPa = smys * designFactor * jointFactor * temperatureDeratingFactor * hydrogenDeratingFactor;
    double designPressureMPa = designPressure * 0.1;
    double outerDiameterMm = outerDiameter * 1000.0;
    requiredWallThickness = designPressureMPa * outerDiameterMm / (2.0 * allowableStressMPa) + corrosionAllowance;
    setWallThickness(requiredWallThickness / 1000.0);

    permeationRate = calculatePermeationRate();
  }

  /** Clears the calculated values, so that a failed calculation cannot leave the values of an earlier one. */
  private void clearResults() {
    temperatureDeratingFactor = Double.NaN;
    hydrogenDeratingFactor = Double.NaN;
    requiredWallThickness = Double.NaN;
    permeationRate = Double.NaN;
    materialCompatible = false;
    setWallThickness(Double.NaN);
  }

  /** Checks the inputs that have no table of their own. The negated comparisons also refuse NaN. */
  private void validateInput() {
    if (!(hydrogenMoleFraction >= 0.0 && hydrogenMoleFraction <= 1.0)) {
      throw new IllegalArgumentException(
          "Hydrogen mole fraction must be between 0 and 1, but is " + hydrogenMoleFraction);
    }
    if (!(designPressure > 0.0) || Double.isInfinite(designPressure)) {
      throw new IllegalArgumentException("Design pressure must be positive, but is " + designPressure + " bara");
    }
    if (!(outerDiameter > 0.0) || Double.isInfinite(outerDiameter)) {
      throw new IllegalArgumentException("Outer diameter must be positive, but is " + outerDiameter + " m");
    }
    if (!(designFactor > 0.0 && designFactor <= 1.0)) {
      throw new IllegalArgumentException("Design factor must be above 0 and up to 1, but is " + designFactor);
    }
    if (!(corrosionAllowance >= 0.0) || Double.isInfinite(corrosionAllowance)) {
      throw new IllegalArgumentException("Corrosion allowance must not be negative, but is " + corrosionAllowance);
    }
  }

  /**
   * Finds the name of an API 5L grade in the text given by the user.
   *
   * @param text grade, such as "X65", "x65", "API 5L X65", "L450" or "X65 PSL2"
   * @return grade name in the form "X65"
   */
  private static String canonicalGrade(String text) {
    String grade = Api5LGrade.normalize(text);
    return Api5LGrade.normalize(GRADE_DECORATION.matcher(grade).replaceAll(""));
  }

  /**
   * Returns the specified minimum yield and tensile strength of an API 5L grade.
   *
   * @param grade grade name in the form "X65"
   * @return yield strength and tensile strength [MPa]
   * @throws IllegalArgumentException if the grade has no strength here
   */
  private static double[] strengthsOfGrade(String grade) {
    switch (grade) {
      case "B":
        return new double[] {241.0, 414.0};
      case "X42":
        return new double[] {290.0, 414.0};
      case "X46":
        return new double[] {317.0, 434.0};
      case "X52":
        return new double[] {358.0, 455.0};
      case "X56":
        return new double[] {386.0, 490.0};
      case "X60":
        return new double[] {414.0, 517.0};
      case "X65":
        return new double[] {448.0, 531.0};
      case "X70":
        return new double[] {483.0, 565.0};
      case "X80":
        return new double[] {552.0, 621.0};
      default:
        throw new IllegalArgumentException("Pipe grade '" + grade
            + "' is not known for hydrogen service. Use API 5L B, X42, X46, X52, X56, X60, X65, X70 or X80.");
    }
  }

  /**
   * Finds the material performance factor.
   *
   * <p>
   * The pressure is the one used in the wall thickness formula. Reading an absolute pressure as gauge gives a slightly
   * lower factor, which is on the safe side.
   * </p>
   *
   * @return factor of ASME B31.12, or 1.0 below the hydrogen content where the standard starts to apply
   */
  private double calculateHydrogenDeratingFactor() {
    if (!isHydrogenFactorApplied()) {
      return 1.0;
    }
    return AsmeB3112MaterialFactor.materialFactor(smys, designPressure);
  }

  /**
   * Tells whether the gas has enough hydrogen for ASME B31.12 to apply.
   *
   * @return true from 10 % hydrogen
   */
  private boolean isHydrogenFactorApplied() {
    return hydrogenMoleFraction >= AsmeB3112MaterialFactor.MINIMUM_HYDROGEN_FRACTION;
  }

  /**
   * Calculate hydrogen permeation rate through the pipe wall.
   *
   * <p>
   * Hydrogen molecules split into atoms on the steel surface, so the flux follows the square root of the hydrogen
   * partial pressure (Sieverts' law): J = phi * sqrt(pH2) / t. The permeability phi = phi0 * exp(-E / (R T)) is the
   * equation for annealed A517 F steel by Louthan et al. (1976), as given in the Sandia Technical Reference for
   * Hydrogen Compatibility of Materials, code 1212. The wall is at the design temperature, and there is no hydrogen
   * outside the pipe and no coating.
   * </p>
   *
   * @return permeation rate [mol/(m2 s)]
   */
  private double calculatePermeationRate() {
    double temperatureK = designTemperature + 273.15;
    double permeability =
        PERMEABILITY_PREFACTOR * Math.exp(-PERMEABILITY_ACTIVATION_ENERGY / (GAS_CONSTANT * temperatureK));
    double hydrogenPartialPressureMPa = hydrogenMoleFraction * designPressure * 0.1;
    double thicknessM = requiredWallThickness / 1000.0;
    return permeability * Math.sqrt(hydrogenPartialPressureMPa) / thicknessM;
  }

  /**
   * Get required wall thickness [mm].
   *
   * @return required wall thickness including corrosion allowance [mm]
   */
  public double getRequiredWallThickness() {
    return requiredWallThickness;
  }

  /**
   * Get hydrogen derating factor.
   *
   * @return derating factor [0-1]
   */
  public double getHydrogenDeratingFactor() {
    return hydrogenDeratingFactor;
  }

  /**
   * Get the temperature derating factor, which is 1.0 up to 121 C.
   *
   * @return temperature derating factor [0-1]
   */
  public double getTemperatureDeratingFactor() {
    return temperatureDeratingFactor;
  }

  /**
   * Check if the strength of the material is within the limit of 480 MPa that this screening uses for hydrogen service.
   *
   * <p>
   * The material performance factor is not part of this check, because the wall thickness already includes it.
   * </p>
   *
   * @return true if compatible
   */
  public boolean isMaterialCompatible() {
    return materialCompatible;
  }

  /**
   * Get hydrogen permeation rate.
   *
   * @return permeation rate [mol/(m2 s)]
   */
  public double getPermeationRate() {
    return permeationRate;
  }

  /**
   * Set outer diameter [m].
   *
   * @param od outer diameter [m]
   */
  @Override
  public void setOuterDiameter(double od) {
    this.outerDiameter = od;
  }

  /**
   * Get outer diameter [m].
   *
   * @return outer diameter [m]
   */
  @Override
  public double getOuterDiameter() {
    return outerDiameter;
  }

  /**
   * Set design pressure [bara]. From 10 % hydrogen it can be up to 206.8 bar (3000 psig), where the factors end.
   *
   * @param pressure design pressure [bara]
   */
  public void setDesignPressure(double pressure) {
    this.designPressure = pressure;
  }

  /**
   * Set design temperature [C]. It lowers the allowable stress above 121 C, and can be up to 232 C.
   *
   * @param temperature design temperature [C]
   */
  public void setDesignTemperature(double temperature) {
    this.designTemperature = temperature;
  }

  /**
   * Set material grade per API 5L, and with it the yield and tensile strength.
   *
   * @param grade material grade B or X42 to X80, for example "X52", "x65", "API 5L X65" or "L450"
   * @throws IllegalArgumentException if the grade is not known
   */
  public void setMaterialGrade(String grade) {
    String canonical = canonicalGrade(grade);
    double[] strengths = strengthsOfGrade(canonical);
    materialGrade = canonical;
    smys = strengths[0];
    smts = strengths[1];
  }

  /**
   * Get material grade.
   *
   * @return material grade in the form "X65"
   */
  public String getMaterialGrade() {
    return materialGrade;
  }

  /**
   * Set hydrogen mole fraction [0-1].
   *
   * @param fraction hydrogen mole fraction
   */
  public void setHydrogenMoleFraction(double fraction) {
    this.hydrogenMoleFraction = fraction;
  }

  /**
   * Set design factor per ASME B31.12 (default 0.50, the highest for the prescriptive method with factor Hf).
   *
   * @param factor design factor
   */
  public void setDesignFactor(double factor) {
    this.designFactor = factor;
  }

  /**
   * Set corrosion allowance [mm].
   *
   * @param ca corrosion allowance [mm]
   */
  @Override
  public void setCorrosionAllowance(double ca) {
    this.corrosionAllowance = ca;
  }

  /**
   * Set pipeline length [m].
   *
   * @param length pipeline length [m]
   */
  public void setPipelineLength(double length) {
    this.pipelineLength = length;
  }

  /**
   * Get pipeline length [m].
   *
   * @return pipeline length [m]
   */
  public double getPipelineLength() {
    return pipelineLength;
  }

  /**
   * Set water depth for subsea pipelines [m].
   *
   * @param depth water depth [m], 0 for onshore
   */
  public void setWaterDepth(double depth) {
    this.waterDepth = depth;
  }

  /**
   * Get SMYS [MPa].
   *
   * @return specified minimum yield strength [MPa]
   */
  public double getSmys() {
    return smys;
  }

  /**
   * Get design factor.
   *
   * @return design factor
   */
  public double getDesignFactor() {
    return designFactor;
  }

  /**
   * Get design results as a map.
   *
   * @return design results
   */
  public Map<String, Object> getDesignResults() {
    Map<String, Object> results = new LinkedHashMap<String, Object>();
    results.put("materialGrade", materialGrade);
    results.put("outerDiameter_m", outerDiameter);
    results.put("outerDiameter_inch", outerDiameter / 0.0254);
    results.put("requiredWallThickness_mm", requiredWallThickness);
    results.put("designPressure_bara", designPressure);
    results.put("designTemperature_C", designTemperature);
    results.put("SMYS_MPa", smys);
    results.put("SMTS_MPa", smts);
    results.put("designFactor", designFactor);
    results.put("temperatureDeratingFactor", temperatureDeratingFactor);
    results.put("hydrogenDeratingFactor", hydrogenDeratingFactor);
    results.put("hydrogenDeratingFactorBasis", isHydrogenFactorApplied() ? AsmeB3112MaterialFactor.BASIS
        : "Not applied: ASME B31.12 does not cover gas with less than 10 % hydrogen");
    results.put("materialCompatible", materialCompatible);
    results.put("corrosionAllowance_mm", corrosionAllowance);
    results.put("pipelineLength_m", pipelineLength);
    results.put("hydrogenMoleFraction", hydrogenMoleFraction);
    results.put("permeationRate_mol_per_m2s", permeationRate);
    results.put("designStandard", "ASME B31.12");
    return results;
  }
}
