# U7 · Known limitations and performance

## Limitations

- **Linear elastic plies.** Every ply is linear elastic: orthotropic, or a general
  anisotropic stiffness that a `Ply` accepts only when it is monoclinic about the
  laminate normal (R1 Section 3.9); its strengths are read in the axes of that
  stiffness. There is no plasticity, no viscoelasticity and no progressive damage or stiffness
  degradation.
- **Failure is evaluated, not followed.** The criteria report an index, a strength
  ratio and a mode at one stress state; what happens after first-ply failure is the
  caller's choice.
- **Delamination is static.** The cohesive law follows one point of an interface as it
  separates; elements and growth through a structure belong in a finite-element code, and
  fatigue onset and crack growth rate in a separate repository
  ([0006](../decisions/0006-cohesive-law.md)). The law has no friction and no fibre bridging, and
  its energy is exact only while the mode ratio stays fixed [R18].
- **Zig-zag and layerwise ply stresses** need the section and the gradients of its
  extra fields; from ε⁰ and κ alone `ply_stress_strain` gives ε⁰ + zκ, which is wrong
  for those theories [R8].
- **Maximum strain checks the in-plane and shear strains only,** unless
  `through_thickness=True`, and its allowables are strength / modulus (R9 Section 6).
- **Plane stress in ply recovery.** `ply_stress_strain` returns the in-plane
  stress. Transverse shear stress through the thickness comes from each theory's
  recovery (`transverse_shear_stress`) [R4 to R6]. For interlaminar shear and
  through-thickness normal stress σz use `interlaminar_stress`.
- **Interlaminar stress** needs the in-plane gradients of the strains or resultants, and
  second gradients for σz. It does not hold within about one thickness of a free edge,
  hole or ply drop (use `FreeEdge`, `CircularHole` or `PlyDrop` there), and leaves out the σz caused by the curvature of a curved laminate
  [R8].
- **Free edges** are straight, or curved with a radius much larger than the laminate
  thickness, and further than the boundary layer from anything else. The onset check needs
  an averaging distance fitted to test data for the material. [R13].
- **Edge delaminations** have a straight front parallel to the edge and one length. The
  split into modes depends on the closure length between unlike plies. Contact of the
  faces, friction and fibre bridging are not modelled; nothing follows the growth [R14].
- **Holes** are circular, in a symmetric laminate much wider than the hole, under in-plane load, and
  their radius must be many laminate thicknesses. Bearing load from a bolt is not covered [R16].
- **Ply drops** are square, straight, and further apart than their boundary layers. The transverse shear force at the
  drop is left out. The energy release rate is that of a long delamination, without a filler [R17].
- **The coupled onset criterion** has not been compared with measured onset loads here. It takes one
  interface, or one group that delaminates together, per call, and some seconds for 10 plies or more [R15].
  For a group of unlike interfaces its load can be too high by some 10 % ([LM-006](../d/D6_bug_log.md#lm-006), open);
  the mirror-image pair of a symmetric laminate is not affected.
- **Pagano's solution** covers simply supported cross-ply plates (plies at 0° and
  90°) under a sinusoidal load.
- **Temperature dependence** is linear interpolation between tabulated cards, with
  no extrapolation by default.
- **Material library.** The default cards are typical published values for examples and
  verification, not design allowables, and some of their constants have no known source
  ([U4](U4_conventions.md)).
- **`apply_operating_temperature`** is deprecated: it expects shell-fem's mesh and
  load case, and shell-fem now has its own. Use `laminate_at_temperature` here.

## Performance

Laminate quantities are small dense matrices. For an eight-ply laminate on one core,
`integrate_abd` takes about 0.05 ms, a CLPT or RZT section stiffness about 0.1 ms and
a layerwise one about 0.7 ms. For many stress states use the array exposures (`ply_exposures` and
the per-criterion functions), which are vectorised over any leading shape, rather
than a Python loop over `FailureCriterion.evaluate`.

`FreeEdge` is the exception: it takes about 0.1 s for 8 plies, 0.5 s for 16 and 5 s for 50,
once for each laminate and edge direction. `DelaminatedEdge` takes about 1.5 times as long.
