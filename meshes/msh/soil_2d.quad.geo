/*****************************************************************************

         This file is a part of PSD (Parallel Structural Dynamics)
         and ArcaneFEM (finite element tool in Arcane)

     -------------------------------------------------------------------

     Author(s): Mohd Afeef Badri
     Email    : mohd-afeef.badri@cea.fr
     Date     : 27-Oct-2025

     -------------------------------------------------------------------

     This file is distributed  in  the hope that it will be useful,
     but WITHOUT ANY WARRANTY; or without even the implied warranty
     of  FITNESS  FOR  A  PARTICULAR  PURPOSE.

     --------------------------------------------------------------------

     This is a Gmsh .geo file which produces a 2D soildynamics mesh which
     includes four points for applying the point source.

     compile-run: gmsh -2 -format msh41 -bin soil_2d.quad.geo

*******************************************************************************/

//==============================================================================
// ---- Geometry scaling factor ----
//==============================================================================

s  = 300.;       // scaling

//==============================================================================
// ---- mesh size parameters ( denoted by h )----
//==============================================================================

h_top = 0.8*10;         // top surface
h_bot = 4*h_top;     // bottom surface
h_dc  = h_top;       // for the double-couple


//==============================================================================
// ---- Double couple parameters ----
//==============================================================================

lcDC         =  h_dc  ;    // Force arm length for double couple
DCSouthXCord =  0.09  ;    // South coordinate X
DCSouthYCord = -0.29  ;    // South coordinate Y


//==============================================================================
// ---- Build top points for the external borders----
//==============================================================================

// --- points for Spline ---//
Point(1) = {0*s   ,  0*s   , 0*s, h_top};
Point(2) = {1*s   , -0*s   , 0*s, h_top};
Point(3) = {0.1*s , -0*s   , 0*s, h_top};
Point(4) = {0.2*s ,  0.1*s , 0*s, h_top};
Point(5) = {0.4*s ,  0*s   , 0*s, h_top};
Point(6) = {0.5*s ,  0*s   , 0*s, h_top};
Point(7) = {0.6*s , -0.1*s , 0*s, h_top};
Point(8) = {0.8*s , -0*s   , 0*s, h_top};

// --- points for bottom border ---//
Point(9)  = {-0*s , -0.4*s, -0*s, h_bot};
Point(10) = {1*s  , -0.4*s,  0*s, h_bot};

// --- points for Double-couple ---//

Point(11) = {DCSouthXCord *s            , DCSouthYCord *s           , 0.0 , lcDC}; // South
Point(12) = {DCSouthXCord *s            , (DCSouthYCord)*s + lcDC   , 0.0 , lcDC}; // North
Point(13) = {(DCSouthXCord) *s  - lcDC/2, (DCSouthYCord) *s + lcDC/2, 0.0 , lcDC}; // West
Point(14) = {(DCSouthXCord) *s  + lcDC/2, (DCSouthYCord) *s + lcDC/2, 0.0 , lcDC}; // East

//==============================================================================
// ---- Build the external borders----
//==============================================================================

Spline(1) = {1, 3, 4, 5, 6, 7, 8, 2}; // top

Line(2) = {9, 10};    // bottom
Line(3) = {10, 2};    // left
Line(4) = {1, 9};     // right


//==============================================================================
// ---- Build the surface----
//==============================================================================

Curve Loop(1) = {4, 2, 3, -1};
// Four transfinite quads preserve the center-to-source edges during recombination.
sourceX = DCSouthXCord*s;
sourceY = DCSouthYCord*s + lcDC/2;
sourceArm = lcDC/2;
Point(15) = {sourceX, sourceY, 0, sourceArm};
Point(16) = {sourceX + sourceArm, sourceY + sourceArm, 0, sourceArm};
Point(17) = {sourceX - sourceArm, sourceY + sourceArm, 0, sourceArm};
Point(18) = {sourceX - sourceArm, sourceY - sourceArm, 0, sourceArm};
Point(19) = {sourceX + sourceArm, sourceY - sourceArm, 0, sourceArm};
Line(5) = {15, 14};
Line(6) = {15, 12};
Line(7) = {15, 13};
Line(8) = {15, 11};
Line(9) = {14, 16};
Line(10) = {16, 12};
Line(11) = {12, 17};
Line(12) = {17, 13};
Line(13) = {13, 18};
Line(14) = {18, 11};
Line(15) = {11, 19};
Line(16) = {19, 14};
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

//==============================================================================
// ---- mesh physical groups ----
//==============================================================================

Physical Curve("surfaceLeft", 7) = {4};
Physical Curve("surfaceTop", 8) = {1};
Physical Curve("surfaceRight", 9) = {3};
Physical Curve("surfaceBottom", 10) = {2};
Physical Surface("volume", 13) = {1:5};
Physical Point("DcNorthPointCord", 114) = {12};
Physical Point("DcSouthPointCord", 115) = {11};
Physical Point("DcEastPointCord", 116) = {14};
Physical Point("DcWestPointCord", 117) = {13};

//==============================================================================
// ---- msh version imposed ----
//==============================================================================

Mesh.MshFileVersion = 4.1;
Mesh.Algorithm = 6;
Mesh.RecombinationAlgorithm = 1;
