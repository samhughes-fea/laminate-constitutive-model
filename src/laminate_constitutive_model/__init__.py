"""laminate_constitutive_model - ply and laminate constitutive behaviour of composites.

Public API overview
-------------------
Materials       ElasticProperties3D, AnisotropicProperties3D (both ElasticMaterial3D),
                StrengthProperties3D, MaterialCard, MaterialLibrary,
                create_default_library, TemperatureDependentMaterial,
                DampingProperties (loss factors and the loss stiffness)
Laminates       Ply, Laminate; ply stiffness transformations and invariants
Environment     HygrothermalProperties, HygrothermalState, HygrothermalEngine,
                ThroughThicknessProfile, PlyProfile, ThroughThicknessState
Kinematics      section stiffness of the through-thickness theories: integrate_abd (ABD),
                ply_stress_strain (ply stress and strain from mid-plane strain and curvature),
                CLPTModel, FSDTModel, RefinedZigZagModel, LayerwiseModel, in one
                hierarchy (TheoryKinematics); create_section_model,
                available_section_models, register_section_model
Failure         MaximumStressCriterion, MaximumStrainCriterion, TsaiHillCriterion,
                TsaiWuCriterion, HashinCriterion, PuckCriterion,
                DelaminationOnsetCriterion; register_criterion, create_criterion;
                array exposures (ply_exposures) and their stress gradients
                (ply_exposure_gradients)
Free edges      FreeEdge (stresses next to a straight free edge, averaged over a distance,
                and delamination onset at every interface); DelaminatedEdge (energy release
                rate of an edge delamination and its modes); coupled_delamination_onset
                (onset by strength and energy together); CircularHole (stresses
                round a circular hole, and onset there); PlyDrop (stresses on both sides of a
                square ply drop, and the energy of a delamination from it); InterlaminarToughness and
                benzeggagh_kenane (toughness under mixed modes)
Cohesive law    CohesiveLaw (traction, damage and tangent of a ply interface as it opens and
                slides, up to separation); the caller stores the damage
Derivatives     layup sensitivities per degree of ply angle and per metre of ply
                thickness: rotate_stiffness_3d_derivative,
                transform_reduced_stiffness_derivative, rotate_strain_3d_derivative,
                abd_derivatives, free_resultant_derivatives, transverse_shear_derivatives
Analysis        laminate_compliance (abd = ABD^-1), membrane_constants and bending_constants
                (EngineeringConstants), solve_strains (resultants to strain and curvature),
                first_ply_failure (FirstPlyFailure: load factor, critical ply and margin)
Interlaminar    interlaminar_stress, interlaminar_stress_from_resultants (InterlaminarStress):
                transverse shear and sigma_z from 3D equilibrium, for any laminate and load
Verification    PaganoPlate (exact 3D elasticity of a simply supported cross-ply plate),
                NavierPlate (the same plate under any kinematic theory)

This package depends on numpy alone. Finite elements, solvers, meshing and blade
models are in ``shell_fem``; beam-section theory is in ``anisotropic_section_model``.
Both depend on this package; it imports neither.
"""

from .laminate_analysis import (
    EngineeringConstants,
    FirstPlyFailure,
    bending_constants,
    first_ply_failure,
    laminate_compliance,
    membrane_constants,
    solve_strains,
)
from .laminate_failure_criteria import (
    FailureCriterion,
    FailureMode,
    FailureResult,
    DelaminationOnsetCriterion,
    HashinCriterion,
    MaximumStrainCriterion,
    MaximumStressCriterion,
    PuckCriterion,
    TsaiHillCriterion,
    TsaiWuCriterion,
    available_criteria,
    create_criterion,
    register_criterion,
)
from .laminate_ply_drop import PlyDrop, PlyDropField
from .laminate_ply_exposure import (
    EXPOSURE_CRITERIA,
    GRADIENT_CRITERIA,
    MaterialStrength,
    PuckParameters,
    hashin_exposure,
    hashin_exposure_gradient,
    hashin_mode_exposures,
    max_strain_exposure,
    max_strain_exposure_gradient,
    max_stress_exposure,
    max_stress_exposure_gradient,
    max_stress_mode_exposures,
    ply_exposure_gradients,
    ply_exposures,
    puck_exposure,
    puck_exposure_gradient,
    tsai_hill_exposure,
    tsai_wu_exposure,
    tsai_wu_exposure_gradient,
)
from .laminate_cohesive import CohesiveLaw, CohesiveResponse
from .laminate_damping import DampingProperties
from .laminate_derivatives import (
    FIXED_SURFACES,
    abd_derivatives,
    free_resultant_derivatives,
    interface_derivatives,
    rotate_stiffness_3d_derivative,
    rotate_strain_3d_derivative,
    strain_rotation_3d_derivative,
    stress_rotation_3d_derivative,
    transform_reduced_stiffness_derivative,
    transform_shear_stiffness_derivative,
    transverse_shear_derivatives,
)
from .laminate_edge_delamination import DelaminatedEdge, DelaminatedEdgeField, EnergyReleaseRate
from .laminate_edge_onset import CoupledOnset, coupled_delamination_onset
from .laminate_elasticity_3d import PaganoPlate, PaganoProfile
from .laminate_fracture import InterlaminarToughness, benzeggagh_kenane
from .laminate_free_edge import EdgeDelamination, FreeEdge, FreeEdgeField, InterfaceStress
from .laminate_interlaminar import InterlaminarStress, interlaminar_stress, interlaminar_stress_from_resultants
from .laminate_navier import NavierPlate
from .laminate_temperature import TemperatureDependentMaterial, apply_operating_temperature, laminate_at_temperature
from .laminate_kinematics import (
    CLPTModel,
    FSDTModel,
    GeneralizedSection,
    KinematicModel,
    LayerwiseModel,
    LayerwiseThicknessMatrices,
    PlyStressStrain,
    RefinedZigZagModel,
    SectionModel,
    SectionStiffness,
    TheoryKinematics,
    ThroughThicknessBasis,
    ThroughThicknessRecovery,
    equilibrium_shear_correction,
    generalized_hygrothermal,
    integrate_abd,
    ply_stress_strain,
    strain_operators_at,
)
from .laminate_theories import available_section_models, create_section_model, register_section_model
from .laminate_hole import CircularHole, HoleDelamination
from .laminate_hygrothermal import (
    NULL_STATE,
    HygrothermalEngine,
    HygrothermalProperties,
    HygrothermalState,
    ThroughThicknessState,
)
from .laminate_hygrothermal_profile import PlyProfile, ThroughThicknessProfile
from .laminate_materials import (
    DuplicateMaterialError,
    MaterialCard,
    MaterialLibrary,
    MaterialNotFoundError,
    MaterialRepository,
    create_default_library,
)
from .laminate_materials_3d import (
    AnisotropicProperties3D,
    ElasticMaterial3D,
    ElasticProperties3D,
    StrengthProperties3D,
    bond_matrix_3d,
    is_monoclinic_z,
    is_orthotropic,
    ply_axes_3d,
    rotate_stiffness_3d,
    rotate_stiffness_to_axes,
    strain_rotation_3d,
    stress_rotation_3d,
)
from .laminate_mechanics import (
    Laminate,
    Ply,
    q_bar_from_invariants,
    reuter_matrix,
    shear_transformation,
    stiffness_invariants,
    strain_transformation,
    stress_transformation,
    transform_reduced_stiffness,
)

__version__ = "0.13.0"

__all__ = [
    "AnisotropicProperties3D", "CLPTModel", "CircularHole", "CohesiveLaw", "CohesiveResponse",
    "CoupledOnset", "DampingProperties", "DelaminatedEdge", "DelaminatedEdgeField",
    "DelaminationOnsetCriterion", "DuplicateMaterialError", "EXPOSURE_CRITERIA", "EdgeDelamination",
    "ElasticMaterial3D", "ElasticProperties3D", "EnergyReleaseRate", "EngineeringConstants",
    "FIXED_SURFACES", "FSDTModel", "FailureCriterion", "FailureMode", "FailureResult", "FirstPlyFailure",
    "FreeEdge", "FreeEdgeField", "GRADIENT_CRITERIA", "GeneralizedSection", "HashinCriterion",
    "HoleDelamination", "HygrothermalEngine", "HygrothermalProperties", "HygrothermalState",
    "InterfaceStress", "InterlaminarStress", "InterlaminarToughness", "KinematicModel", "Laminate",
    "LayerwiseModel", "LayerwiseThicknessMatrices", "MaterialCard", "MaterialLibrary",
    "MaterialNotFoundError", "MaterialRepository", "MaterialStrength", "MaximumStrainCriterion",
    "MaximumStressCriterion", "NULL_STATE", "NavierPlate", "PaganoPlate", "PaganoProfile", "Ply", "PlyDrop",
    "PlyDropField", "PlyProfile", "PlyStressStrain", "PuckCriterion", "PuckParameters",
    "RefinedZigZagModel", "SectionModel", "SectionStiffness", "StrengthProperties3D",
    "TemperatureDependentMaterial", "TheoryKinematics", "ThroughThicknessBasis", "ThroughThicknessProfile",
    "ThroughThicknessRecovery", "ThroughThicknessState", "TsaiHillCriterion", "TsaiWuCriterion",
    "abd_derivatives", "apply_operating_temperature", "available_criteria", "available_section_models",
    "bending_constants", "benzeggagh_kenane", "bond_matrix_3d", "coupled_delamination_onset",
    "create_criterion", "create_default_library", "create_section_model", "equilibrium_shear_correction",
    "first_ply_failure", "free_resultant_derivatives", "generalized_hygrothermal", "hashin_exposure",
    "hashin_exposure_gradient", "hashin_mode_exposures", "integrate_abd", "interface_derivatives",
    "interlaminar_stress", "interlaminar_stress_from_resultants", "is_monoclinic_z", "is_orthotropic",
    "laminate_at_temperature", "laminate_compliance", "max_strain_exposure", "max_strain_exposure_gradient",
    "max_stress_exposure", "max_stress_exposure_gradient", "max_stress_mode_exposures",
    "membrane_constants", "ply_axes_3d", "ply_exposure_gradients", "ply_exposures", "ply_stress_strain",
    "puck_exposure", "puck_exposure_gradient", "q_bar_from_invariants", "register_criterion",
    "register_section_model", "reuter_matrix", "rotate_stiffness_3d", "rotate_stiffness_3d_derivative",
    "rotate_stiffness_to_axes", "rotate_strain_3d_derivative", "shear_transformation", "solve_strains",
    "stiffness_invariants", "strain_operators_at", "strain_rotation_3d", "strain_rotation_3d_derivative",
    "strain_transformation", "stress_rotation_3d", "stress_rotation_3d_derivative", "stress_transformation",
    "transform_reduced_stiffness", "transform_reduced_stiffness_derivative",
    "transform_shear_stiffness_derivative", "transverse_shear_derivatives", "tsai_hill_exposure",
    "tsai_wu_exposure", "tsai_wu_exposure_gradient",
]
