<?xml version="1.0"?>
<case codename="Elasticity" xml:lang="en" codeversion="1.0">
  <arcane>
    <title>Quadratic displacement under body force and traction</title>
    <timeloop>ElasticityLoop</timeloop>
  </arcane>
  <meshes>
    <mesh>
      <filename>meshes/3x3x3_cube_hexa20.msh</filename>
    </mesh>
  </meshes>
  <fem>
    <!-- With λ = 0, the exact displacement on the unit cube is U = (x - x²/4, x/5, -x/4). -->
    <E>4.0</E>
    <nu>0.0</nu>
    <f>2.0 0.0 0.0</f>
    <result-epsilon>1.0e-7</result-epsilon>
    <boundary-conditions>
      <dirichlet>
        <surface>left</surface>
        <value>0.0 0.0 0.0</value>
      </dirichlet>
      <traction>
        <surface>right</surface>
        <value>2.0 0.4 -0.5</value>
      </traction>
      <traction>
        <surface>top</surface>
        <value>-0.5 0.0 0.0</value>
      </traction>
      <traction>
        <surface>bottom</surface>
        <value>0.5 0.0 0.0</value>
      </traction>
      <traction>
        <surface>front</surface>
        <value>-0.4 0.0 0.0</value>
      </traction>
      <traction>
        <surface>back</surface>
        <value>0.4 0.0 0.0</value>
      </traction>
    </boundary-conditions>
  </fem>
</case>
