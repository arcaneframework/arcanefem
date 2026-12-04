<?xml version="1.0"?>
<case codename="Elasticity_dg" xml:lang="en" codeversion="1.0">
  <arcane>
    <title>Plane-strain rigid translation patch</title>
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
      <filename>meshes/square_tria.med</filename>
    </mesh>
  </meshes>

  <fem>
    <E>10.0</E>
    <nu>0.25</nu>
    <boundary-conditions>
      <dirichlet>
        <surface>boundary</surface>
        <value>0.2 -0.3</value>
      </dirichlet>
    </boundary-conditions>
  </fem>
</case>
