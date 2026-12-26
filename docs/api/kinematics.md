# Section stiffness and ply recovery

The ABD matrix, the through-thickness theories, ply stress and strain recovery and interlaminar stress [R3 to R6, R8], and the theory hierarchy and registry [R11].

```{eval-rst}
.. currentmodule:: laminate_constitutive_model

.. autoclass:: SectionStiffness
   :members:

.. autoclass:: ThroughThicknessBasis
   :members:

.. autoclass:: GeneralizedSection
   :members:

.. autofunction:: strain_operators_at

.. autofunction:: integrate_abd

.. autofunction:: equilibrium_shear_correction

.. autoclass:: PlyStressStrain
   :members:

.. autofunction:: ply_stress_strain

.. autoclass:: InterlaminarStress
   :members:

.. autofunction:: interlaminar_stress

.. autofunction:: interlaminar_stress_from_resultants

.. autoclass:: SectionModel
   :members:

.. autoclass:: TheoryKinematics
   :members:

.. autofunction:: available_section_models

.. autofunction:: create_section_model

.. autofunction:: register_section_model

.. autoclass:: ThroughThicknessRecovery
   :members:

.. autoclass:: KinematicModel
   :members:

.. autoclass:: CLPTModel
   :members:

.. autoclass:: FSDTModel
   :members:

.. autoclass:: RefinedZigZagModel
   :members:

.. autoclass:: LayerwiseThicknessMatrices
   :members:

.. autoclass:: LayerwiseModel
   :members:
```
