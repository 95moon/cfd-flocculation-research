// V3 target: approximately 0.3 million tetrahedral cells.
// Geometry in metres. Independent from the V2 baseline.
SetFactory("OpenCASCADE");
Mesh.MshFileVersion = 2.2;
Mesh.Algorithm3D = 1;
Mesh.Smoothing = 5;

tank = newv;
Box(tank) = {-0.15, -0.15, 0.0, 0.30, 0.30, 0.35};
shaft = newv;
Cylinder(shaft) = {0, 0, 0.10, 0, 0, 0.25, 0.005};
b1 = newv; Box(b1) = { 0.010, -0.002, 0.135, 0.065, 0.004, 0.080};
b2 = newv; Box(b2) = {-0.075, -0.002, 0.135, 0.065, 0.004, 0.080};
b3 = newv; Box(b3) = {-0.002,  0.010, 0.135, 0.004, 0.065, 0.080};
b4 = newv; Box(b4) = {-0.002, -0.075, 0.135, 0.004, 0.065, 0.080};

fluid[] = BooleanDifference{ Volume{tank}; Delete; }{ Volume{shaft,b1,b2,b3,b4}; Delete; };
fluidCopy[] = Duplicata{ Volume{fluid[]}; };
rotorCylinder = newv;
Cylinder(rotorCylinder) = {0, 0, 0.10, 0, 0, 0.15, 0.085};
rotorCylinderCopy[] = Duplicata{ Volume{rotorCylinder}; };
rotatingRaw[] = BooleanIntersection{ Volume{fluid[]}; Delete; }{ Volume{rotorCylinder}; Delete; };
stationaryRaw[] = BooleanDifference{ Volume{fluidCopy[]}; Delete; }{ Volume{rotorCylinderCopy[]}; Delete; };
fragments[] = BooleanFragments{ Volume{rotatingRaw[]}; Delete; }{ Volume{stationaryRaw[]}; Delete; };

rotatingVolumes[] = {};
stationaryVolumes[] = {};
For i In {0:#fragments[]-1}
  c[] = CenterOfMass Volume{fragments[i]};
  If (c[0]*c[0] + c[1]*c[1] < 0.085*0.085 && c[2] > 0.10 && c[2] < 0.25)
    rotatingVolumes[] += {fragments[i]};
  Else
    stationaryVolumes[] += {fragments[i]};
  EndIf
EndFor
Physical Volume("rotor") = {rotatingVolumes[]};
Physical Volume("fluid") = {stationaryVolumes[]};

allWalls[] = Boundary{ Volume{fragments[]}; };
allWallsPositive[] = {};
For i In {0:#allWalls[]-1}
  wallTag = allWalls[i];
  If (wallTag < 0)
    wallTag = -wallTag;
  EndIf
  allWallsPositive[] += {wallTag};
EndFor

tankWalls[] = Surface In BoundingBox{-0.150001,-0.150001,-0.000001,-0.149999,0.150001,0.350001};
tankWalls[] += Surface In BoundingBox{0.149999,-0.150001,-0.000001,0.150001,0.150001,0.350001};
tankWalls[] += Surface In BoundingBox{-0.150001,-0.150001,-0.000001,0.150001,-0.149999,0.350001};
tankWalls[] += Surface In BoundingBox{-0.150001,0.149999,-0.000001,0.150001,0.150001,0.350001};
tankWalls[] += Surface In BoundingBox{-0.150001,-0.150001,-0.000001,0.150001,0.150001,0.000001};
tankWalls[] += Surface In BoundingBox{-0.150001,-0.150001,0.349999,0.150001,0.150001,0.350001};

rotorWalls[] = allWallsPositive[];
rotorWalls[] -= tankWalls[];
Physical Surface("tankWalls") = {tankWalls[]};
Physical Surface("rotorWalls") = {rotorWalls[]};

// Local refinement around impeller and shaft, coarser bulk region.
Field[1] = Distance;
Field[1].FacesList = {rotorWalls[]};
Field[1].Sampling = 100;
Field[2] = Threshold;
Field[2].InField = 1;
Field[2].SizeMin = 0.0040;
Field[2].SizeMax = 0.055;
Field[2].DistMin = 0.007;
Field[2].DistMax = 0.060;
Background Field = 2;

Mesh.CharacteristicLengthMin = 0.0040;
Mesh.CharacteristicLengthMax = 0.068;
Mesh.CharacteristicLengthFromCurvature = 8;
Mesh 3;
