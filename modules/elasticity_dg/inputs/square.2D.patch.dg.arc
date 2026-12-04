<?xml version="1.0"?>
<case codename="Elasticity_dg" xml:lang="en" codeversion="1.0">
  <arcane>
    <title>Plane-strain extension and shear patch</title>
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
      <filename>meshes/unit_square.coarse.msh</filename>
    </mesh>
  </meshes>

  <fem>
    <E>10.0</E>
    <nu>0.25</nu>
    <boundary-conditions>
      <dirichlet>
        <surface>left</surface>
        <value>0.2 -0.3</value>
      </dirichlet>
      <traction>
        <surface>right</surface>
        <value>4.8 0.6</value>
      </traction>
      <traction>
        <surface>top</surface>
        <value>0.6 1.6</value>
      </traction>
      <traction>
        <surface>bottom</surface>
        <value>-0.6 -1.6</value>
      </traction>
    </boundary-conditions>
  </fem>
</case>
