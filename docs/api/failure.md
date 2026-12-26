# Failure criteria and exposures

The criteria, their registry and the array exposures [R9].

```{eval-rst}
.. currentmodule:: laminate_constitutive_model

.. autoclass:: FailureMode
   :members:

.. autoclass:: FailureResult
   :members:

.. autoclass:: FailureCriterion
   :members:

.. autoclass:: MaximumStressCriterion
   :members:

.. autoclass:: MaximumStrainCriterion
   :members:

.. autoclass:: TsaiHillCriterion
   :members:

.. autoclass:: TsaiWuCriterion
   :members:

.. autoclass:: HashinCriterion
   :members:

.. autoclass:: DelaminationOnsetCriterion
   :members:

.. autoclass:: PuckCriterion
   :members:

.. autofunction:: register_criterion

.. autofunction:: available_criteria

.. autofunction:: create_criterion

.. autoclass:: PuckParameters
   :members:

.. autoclass:: MaterialStrength
   :members:

.. autofunction:: max_stress_exposure

.. autofunction:: max_stress_mode_exposures

.. autofunction:: max_strain_exposure

.. autofunction:: tsai_hill_exposure

.. autofunction:: tsai_wu_exposure

.. autofunction:: hashin_exposure

.. autofunction:: hashin_mode_exposures

.. autofunction:: puck_exposure

.. autofunction:: ply_exposures

.. autodata:: EXPOSURE_CRITERIA

.. autodata:: GRADIENT_CRITERIA

.. autofunction:: max_stress_exposure_gradient

.. autofunction:: max_strain_exposure_gradient

.. autofunction:: tsai_wu_exposure_gradient

.. autofunction:: hashin_exposure_gradient

.. autofunction:: puck_exposure_gradient

.. autofunction:: ply_exposure_gradients
```
