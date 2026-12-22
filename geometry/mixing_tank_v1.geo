// Simplified rectangular mixing tank — V1 geometry
// Units: m. OpenCASCADE kernel. Closed, single-phase liquid domain.
// Impeller is represented as immersed solid geometry for initial mesh validation.
// Rotating MRF cellZone is a subsequent step; this mesh alone is not a rotating-flow solution.

SetFactory("OpenCASCADE");
Mesh.MshFileVersion = 2.2;
Mesh.Algorithm3D = 1;

// Tank: 0.30 x 0.30 x 0.35 m
tank = newv;
Box(tank) = {-0.15, -0.15, 0.0, 0.30, 0.30, 0.35};

// Shaft: diameter 0.010 m, from z=0.10 to liquid surface
shaft = newv;
Cylinder(shaft) = {0, 0, 0.10, 0, 0, 0.25, 0.005};

// Four flat blades, 0.004 m thick, 0.080 m high.
// Impeller diameter 0.150 m; radial extent 0.010 to 0.075 m.
// Blade elevation z=0.135 to 0.215 m.
b1 = newv; Box(b1) = { 0.010, -0.002, 0.135, 0.065, 0.004, 0.080};
b2 = newv; Box(b2) = {-0.075, -0.002, 0.135, 0.065, 0.004, 0.080};
b3 = newv; Box(b3) = {-0.002,  0.010, 0.135, 0.004, 0.065, 0.080};
b4 = newv; Box(b4) = {-0.002, -0.075, 0.135, 0.004, 0.065, 0.080};

// Subtract the shaft and blades from the liquid volume.
fluid[] = BooleanDifference{ Volume{tank}; Delete; }{ Volume{shaft,b1,b2,b3,b4}; Delete; };

// Mesh sizing: moderate initial target for a 16 GB machine.
Mesh.CharacteristicLengthMin = 0.008;
Mesh.CharacteristicLengthMax = 0.025;
Mesh.CharacteristicLengthFromCurvature = 8;
Mesh.Optimize = 1;

Physical Volume("fluid") = {fluid[]};
wallSurfaces[] = Boundary{ Volume{fluid[]}; };
Physical Surface("walls") = {wallSurfaces[]};

Mesh 3;
