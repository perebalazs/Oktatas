//+ LowLevelFEM
//+
SetFactory("OpenCASCADE");
//+
Point(1) = {0, 0, 0, 1.0};
//+
Point(2) = {100, 0, 0, 1.0};
//+
Point(3) = {100, 20, 0, 1.0};
//+
Point(4) = {0, 20, 0, 1.0};
//+
Line(1) = {1, 2};
//+
Line(2) = {2, 3};
//+
Line(3) = {3, 4};
//+
Line(4) = {4, 1};
//+
Circle(5) = {90, 10, 0, 5, 0, 2*Pi};
//+
Curve Loop(1) = {4, 1, 2, 3};
//+
Curve Loop(2) = {5};
//+
Plane Surface(1) = {1, 2};
//+
Point(6) = {90, 10, 0, 1.0};
//+
MeshSize {1, 4} = 5;
//+
MeshSize {3, 2} = 3;
//+
MeshSize {5} = 1;
//+
Mesh 2;
//+
Physical Surface("surf", 6) = {1};
//+
Physical Curve("supp", 7) = {4};
//+
Physical Curve("load", 8) = {5};
//+
Physical Point("remote", 9) = {6};
