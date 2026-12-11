<?xml version="1.0"?>
<case codename="Elasticity_dg" xml:lang="en" codeversion="1.0">
  <arcane>
    <title>Elasticity DG on the 2D animals mesh</title>
    <timeloop>Elasticity_dgLoop</timeloop>
  </arcane>

  <arcane-post-processing>
    <output-period>1</output-period>
    <format name="VtkHdfV2PostProcessor" />
    <output>
      <variable>U</variable>
    </output>
  </arcane-post-processing>

  <meshes>
    <mesh>
      <filename>meshes/animals_2D.med</filename>
    </mesh>
  </meshes>

  <fem>
    <E>1000.0</E>
    <nu>0.25</nu>
    <f>0.0 -0.01</f>
    <penalty>100.0</penalty>
    <matrix-format>CSR</matrix-format>
    <petsc-flags>-ksp_converged_reason</petsc-flags>
    <linear-system name="PetscLinearSystem">
      <rtol>1.0e-10</rtol>
      <max-iter>5000</max-iter>
    </linear-system>
    <boundary-conditions>
      <dirichlet>
        <surface>LEFT</surface>
        <value>0.0 0.0</value>
      </dirichlet>
      <traction>
        <surface>RIGHT</surface>
        <value>0.2 -0.1</value>
      </traction>
    </boundary-conditions>
  </fem>
</case>
