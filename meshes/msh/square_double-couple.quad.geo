// NOTE: Use the -format msh41 format to genrate the mesh

//-----------------------------------------------------------------------------
//
// Name       : square_double-couple.quad.geo
// Author     : Mohd Afeef BADRI
// Date       : 25 / oct / 2025
//
// ----------------------------------------------------------------------------
// Comment    : simple plate problem mesh for double couple
//
// Parameters : length  - this is the length of the plate
//              width   - this is the width of the plate
//
// Usage      : gmsh -2 -format msh41 -bin square_double-couple.quad.geo
//
//
//-----------------------------------------------------------------------------

//==============================================================================
// ---- mesh size factor ----
//==============================================================================

factor = 0.1;
h = 10*factor;

//==============================================================================
// ---- define parameters for commandline ----
//==============================================================================

DefineConstant[ length = {50.0*factor, Min .0001, Max 1000, Step 1,
                         Name "Parameters/length length"} ];

DefineConstant[ width  = {50.0*factor, Min 10, Max 10000000, Step 1,
                         Name "Parameters/width width"} ];

//length=30.0;
//width=5.0;

Point(1) = {0.0    , 0.0   , 0.0 , 1.5};
Point(2) = {length , 0.0   , 0.0 , 1.5};
Point(3) = {length , width , 0.0 , 1.5};
Point(4) = {0.0    , width , 0.0 , 1.5};
Point(5) = {length/2., width/2. - h, 0, 4.5};
Point(6) = {length/2., width/2. + h, 0, 4.5};
Point(7) = {length/2. + h, width/2., 0, 4.5};
Point(8) = {length/2. - h, width/2., 0, 4.5};
Point(9) = {length/2., width/2., 0, 4.5};

Line(1) = {1 , 2};
Line(2) = {2 , 3};
Line(3) = {3 , 4};
Line(4) = {4 , 1};

Curve Loop(1) = {4, 1, 2, 3};
// Four transfinite quads preserve the center-to-source edges during recombination.
sourceX = length/2.;
sourceY = width/2.;
sourceArm = h;
Point(10) = {sourceX + sourceArm, sourceY + sourceArm, 0, sourceArm};
Point(11) = {sourceX - sourceArm, sourceY + sourceArm, 0, sourceArm};
Point(12) = {sourceX - sourceArm, sourceY - sourceArm, 0, sourceArm};
Point(13) = {sourceX + sourceArm, sourceY - sourceArm, 0, sourceArm};
Line(5) = {9, 7};
Line(6) = {9, 6};
Line(7) = {9, 8};
Line(8) = {9, 5};
Line(9) = {7, 10};
Line(10) = {10, 6};
Line(11) = {6, 11};
Line(12) = {11, 8};
Line(13) = {8, 12};
Line(14) = {12, 5};
Line(15) = {5, 13};
Line(16) = {13, 7};
Curve Loop(2) = {9:16};
Plane Surface(1) = {1, 2};
Curve Loop(3) = {5, 9, 10, -6};
Plane Surface(2) = {3};
Curve Loop(4) = {6, 11, 12, -7};
Plane Surface(3) = {4};
Curve Loop(5) = {7, 13, 14, -8};
Plane Surface(4) = {5};
Curve Loop(6) = {8, 15, 16, -5};
Plane Surface(5) = {6};
Transfinite Curve {5:16} = 2;
Transfinite Surface {2:5};
Recombine Surface {1:5};

Physical Surface("volume") = {1:5};

Physical Curve("left") = {4};
Physical Curve("top") = {3};
Physical Curve("right") = {2};
Physical Curve("bottom") = {1};

Physical Point("botLeft", 106) = {1};
Physical Point("topLeft", 107) = {4};
Physical Point("topRight", 108) = {3};
Physical Point("botRight", 109) = {2};

Physical Point("sourceB", 110) = {5};
Physical Point("sourceT", 111) = {6};
Physical Point("sourceR", 112) = {7};
Physical Point("sourceL", 113) = {8};

//==============================================================================
// ---- msh version imposed ----
//==============================================================================

Mesh.MshFileVersion = 4.1;
Mesh.Algorithm = 6;
Mesh.RecombinationAlgorithm = 1;
