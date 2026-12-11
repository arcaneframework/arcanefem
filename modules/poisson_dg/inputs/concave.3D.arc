<?xml version="1.0"?>
<case codename="Poisson_dg" xml:lang="en" codeversion="1.0">
  <arcane>
    <title>Poisson test on two concave hexahedra</title>
    <timeloop>PoissonLoop</timeloop>
  </arcane>

  <meshes>
    <mesh>
      <filename>meshes/concave_hexa_pair.msh</filename>
    </mesh>
  </meshes>

  <fem>
    <f>0.0</f>
    <penalty>12.0</penalty>
    <boundary-conditions>
      <dirichlet>
        <surface>bottom</surface>
        <value>1.0</value>
      </dirichlet>
      <dirichlet>
        <surface>top</surface>
        <value>2.0</value>
      </dirichlet>
    </boundary-conditions>
  </fem>
</case>
