# Layup derivatives

Derivatives of the rotated ply stiffness, the rotated free strain, the ABD matrix and
the free resultants and the transverse shear stiffness with respect to ply angle (per degree) and ply thickness [R12].

```{eval-rst}
.. currentmodule:: laminate_constitutive_model

.. data:: FIXED_SURFACES

   The surfaces a thickness derivative can hold fixed, ``"mid-plane"`` (the
   default, ``Laminate.offset`` kept), ``"bottom"`` and ``"top"``, each mapped to
   the rate at which the bottom face moves per unit change of any ply's thickness
   (R12.9).

.. autofunction:: stress_rotation_3d_derivative

.. autofunction:: strain_rotation_3d_derivative

.. autofunction:: rotate_stiffness_3d_derivative

.. autofunction:: rotate_strain_3d_derivative

.. autofunction:: transform_reduced_stiffness_derivative

.. autofunction:: transform_shear_stiffness_derivative

.. autofunction:: interface_derivatives

.. autofunction:: abd_derivatives

.. autofunction:: free_resultant_derivatives

.. autofunction:: transverse_shear_derivatives
```
