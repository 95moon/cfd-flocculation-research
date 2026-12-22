// Simplified rectangular mixing tank with separated stationary/rotating walls
// Units: m. OpenCASCADE kernel.
SetFactory("OpenCASCADE");
Mesh.MshFileVersion = 2.2;
Mesh.Algorithm3D = 1;

tank = newv;
Box(tank) = {-0.15, -0.15, 0.0, 0.30, 0.30, 0.35};

shaft = newv;
Cylinder(shaft) = {0, 0, 0.10, 0, 0, 0.25, 0.005};

b1 = newv; Box(b1) = { 0.010, -0.002, 0.135, 0.065, 0.004, 0.080};
b2 = newv; Box(b2) = {-0.075, -0.002, 0.135, 0.065, 0.004, 0.080};
b3 = newv; Box(b3) = {-0.002,  0.010, 0.135, 0.004, 0.065, 0.080};
b4 = newv; Box(b4) = {-0.002, -0.075, 0.135, 0.004, 0.065, 0.080};

fluid[] = BooleanDifference{ Volume{tank}; Delete; }{ Volume{shaft,b1,b2,b3,b4}; Delete; };

// Build the rotating and stationary fluid sub-volumes from duplicated fluid geometry.
// This avoids accidentally meshing the solid impeller volume as fluid.
fluidCopy[] = Duplicata{ Volume{fluid[]}; };
rotorCylinder = newv;
Cylinder(rotorCylinder) = {0, 0, 0.10, 0, 0, 0.15, 0.085};
rotorCylinderCopy[] = Duplicata{ Volume{rotorCylinder}; };

rotatingRaw[] = BooleanIntersection{ Volume{fluid[]}; Delete; }{ Volume{rotorCylinder}; Delete; };
stationaryRaw[] = BooleanDifference{ Volume{fluidCopy[]}; Delete; }{ Volume{rotorCylinderCopy[]}; Delete; };

// Make the rotating/stationary interface conformal.
fragments[] = BooleanFragments{ Volume{rotatingRaw[]}; Delete; }{ Volume{stationaryRaw[]}; Delete; };

Mesh.CharacteristicLengthMin = 0.008;
Mesh.CharacteristicLengthMax = 0.025;
Mesh.CharacteristicLengthFromCurvature = 8;
Mesh.Optimize = 1;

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
tankWalls[] = Surface In BoundingBox{-0.150001,-0.150001,-0.000001,-0.149999,0.150001,0.350001};
tankWalls[] += Surface In BoundingBox{0.149999,-0.150001,-0.000001,0.150001,0.150001,0.350001};
tankWalls[] += Surface In BoundingBox{-0.150001,-0.150001,-0.000001,0.150001,-0.149999,0.350001};
tankWalls[] += Surface In BoundingBox{-0.150001,0.149999,-0.000001,0.150001,0.150001,0.350001};
tankWalls[] += Surface In BoundingBox{-0.150001,-0.150001,-0.000001,0.150001,0.150001,0.000001};
tankWalls[] += Surface In BoundingBox{-0.150001,-0.150001,0.349999,0.150001,0.150001,0.350001};

rotorWalls[] = allWalls[];
rotorWalls[] -= tankWalls[];

Physical Surface("tankWalls") = {tankWalls[]};
Physical Surface("rotorWalls") = {rotorWalls[]};

Mesh 3;
