# Hygrothermal loads

Expansion coefficients, environmental states (linear, or per-ply polynomials with an eigenstrain) and resultants [R7].

```{eval-rst}
.. currentmodule:: laminate_constitutive_model

.. autoclass:: HygrothermalProperties
   :members:

.. autoclass:: HygrothermalState
   :members:

.. data:: NULL_STATE
   :type: HygrothermalState

   The state with no change of temperature or moisture, so no free strain: the default
   where a function takes a hygrothermal state and the caller has none.

.. autoclass:: HygrothermalEngine
   :members:

.. autofunction:: generalized_hygrothermal

.. autoclass:: ThroughThicknessState
   :members:

.. autoclass:: ThroughThicknessProfile
   :members:

.. autoclass:: PlyProfile
   :members:
```
