<?xml version="1.0"?>
<case codename="Poisson_dg" xml:lang="en" codeversion="1.0">
  <arcane>
    <title>Poisson DG on the 2D animals mesh</title>
    <timeloop>PoissonLoop</timeloop>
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
    <f>0.1</f>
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
        <value>1.0</value>
      </dirichlet>
      <neumann>
        <surface>RIGHT</surface>
        <value>0.2</value>
      </neumann>
    </boundary-conditions>
  </fem>
</case>
