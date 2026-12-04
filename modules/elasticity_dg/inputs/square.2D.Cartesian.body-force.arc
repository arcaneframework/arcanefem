<?xml version="1.0"?>
<case codename="Elasticity_dg" xml:lang="en" codeversion="1.0">
  <arcane>
    <title>Plane-strain body force with mixed component constraints</title>
    <timeloop>Elasticity_dgLoop</timeloop>
  </arcane>

  <meshes>
    <mesh>
      <generator name="Cartesian2D" >
        <nb-part-x>1</nb-part-x> 
        <nb-part-y>1</nb-part-y>
        <origin>0.0 0.0</origin>
        <generate-sod-groups>true</generate-sod-groups>
        <x><n>10</n><length>1.0</length></x>
        <y><n>10</n><length>1.0</length></y>
      </generator>
    </mesh>
  </meshes>

  <fem>
    <E>10.0</E>
    <nu>0.0</nu>
    <f>0.0 -1.0</f>
    <boundary-conditions>
      <dirichlet>
        <surface>XMIN</surface>
        <value>0.0 0.0</value>
      </dirichlet>
      <neumann>
        <surface>XMAX</surface>
        <value>NULL -0.3</value>
      </neumann>
    </boundary-conditions>
  </fem>
</case>
