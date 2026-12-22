<?xml version="1.0"?>
<case codename="Poisson" xml:lang="en" codeversion="1.0">
  <arcane>
    <title>Cut sphere 3D with an externally partitioned mesh</title>
    <timeloop>PoissonLoop</timeloop>
  </arcane>

  <meshes>
    <mesh>
      <!-- Generated with arcane_partition_mesh -n 2 -p 2 -w MshMeshWriter meshes/msh/sphere_cut.msh -->
      <filename>sphere_cut.msh</filename>
      <partitioner>External</partitioner>
    </mesh>
  </meshes>

  <fem>
    <f>5.5</f>
    <boundary-conditions>
      <dirichlet>
        <surface>horizontal</surface>
        <value>0.5</value>
      </dirichlet>
    </boundary-conditions>
  </fem>
</case>
