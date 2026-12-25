- **Half the memory for a large assembly** (MD-06): `kofl mesh` holds
  4.1 GB at the peak for the heat exchanger of the fixtures at default
  sizes (730,000 cells) where it held 9.5 GB, and 5.5 GB in place of
  11.4 GB with swept tube walls; the meshes are the same files. A cell
  keeps its faces in one block of memory, the pieces of the dual and
  the face table of the cell check use 32 bit numbers, the hash maps of
  the check fit the faces, and build tables go when they were last
  read ([note](research/mesher-memory.md)).
- A mesh can have 4,294,967,295 points at most; `kofl mesh` refuses
  more.
