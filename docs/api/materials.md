# Materials

Orthotropic elastic constants, strengths, material cards, the material library and temperature-dependent materials [R1, R7].

```{eval-rst}
.. currentmodule:: laminate_constitutive_model

.. autoclass:: ElasticProperties3D
   :members:

.. autoclass:: StrengthProperties3D
   :members:

.. autofunction:: stress_rotation_3d

.. autofunction:: strain_rotation_3d

.. autofunction:: rotate_stiffness_3d

.. autofunction:: ply_axes_3d

.. autofunction:: bond_matrix_3d

.. autofunction:: rotate_stiffness_to_axes

.. autoclass:: MaterialCard
   :members:

.. autoclass:: MaterialNotFoundError
   :members:

.. autoclass:: DuplicateMaterialError
   :members:

.. autoclass:: MaterialRepository
   :members:

.. autoclass:: MaterialLibrary
   :members:

.. autofunction:: create_default_library

.. autoclass:: TemperatureDependentMaterial
   :members:

.. autofunction:: laminate_at_temperature

.. autofunction:: apply_operating_temperature
```
