SetFactory("OpenCASCADE");
// Shared x-y partition; lengths in metres. Extrusion performed by build_full_hybrid.py.
Rectangle(1)={-0.15,-0.15,0,0.03,0.03};
Rectangle(2)={-0.15,-0.12,0,0.03,0.24};
Rectangle(3)={-0.15,0.12,0,0.03,0.03};
Rectangle(4)={-0.12,-0.15,0,0.24,0.03};
Rectangle(5)={-0.12,-0.12,0,0.24,0.24};
Rectangle(6)={-0.12,0.12,0,0.24,0.03};
Rectangle(7)={0.12,-0.15,0,0.03,0.03};
Rectangle(8)={0.12,-0.12,0,0.03,0.24};
Rectangle(9)={0.12,0.12,0,0.03,0.03};
Disk(10)={0,0,0,0.085,0.085};
Disk(11)={0,0,0,0.005,0.005};
Rectangle(12)={0.01,-0.002,0,0.065,0.004};
Rectangle(13)={-0.075,-0.002,0,0.065,0.004};
Rectangle(14)={-0.002,0.01,0,0.004,0.065};
Rectangle(15)={-0.002,-0.075,0,0.004,0.065};
parts[]=BooleanFragments{Surface{1:9};Delete;}{Surface{10:15};Delete;};
