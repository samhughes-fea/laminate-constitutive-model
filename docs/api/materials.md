# Materials

Elastic laws (orthotropic constants or a general anisotropic stiffness, both satisfying `ElasticMaterial3D`), strengths, loss factors, material cards, the material library and temperature-dependent materials [R1, R7].

```{eval-rst}
.. currentmodule:: laminate_constitutive_model

.. autoclass:: ElasticMaterial3D
   :members:

.. autoclass:: ElasticProperties3D
   :members:

.. autoclass:: AnisotropicProperties3D
   :members:

.. autofunction:: is_monoclinic_z

.. autofunction:: is_orthotropic

.. autoclass:: StrengthProperties3D
   :members:

.. autoclass:: DampingProperties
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
