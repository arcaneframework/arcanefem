<?xml version="1.0"?>
<case codename="Elasticity_dg" xml:lang="en" codeversion="1.0">
  <arcane>
    <title>Plane-strain cantilever with body force and end traction</title>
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
      <generator name="Cartesian2D" >
        <nb-part-x>1</nb-part-x> 
        <nb-part-y>1</nb-part-y>
        <origin>0.0 0.0</origin>
        <generate-sod-groups>true</generate-sod-groups>
        <x><n>10</n><length>1.0</length></x>
        <y><n>4</n><length>0.2</length></y>
      </generator>
    </mesh>
  </meshes>

  <fem>
    <E>10.0</E>
    <nu>0.2</nu>
    <f>0.0 -1.0</f>
    <boundary-conditions>
      <dirichlet>
        <surface>XMIN</surface>
        <value>0.0 0.0</value>
      </dirichlet>
      <traction>
        <surface>XMAX</surface>
        <value>NULL -0.3</value>
      </traction>
    </boundary-conditions>
  </fem>
</case>
