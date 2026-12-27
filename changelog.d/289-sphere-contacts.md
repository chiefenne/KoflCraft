- **Bodies that touch on a sphere join.** A ball in its socket, a pin
  with a round end in a round hole and the ball of a ball valve in its
  seat share their part of the sphere in `domain.bodies`, in the flow
  space of an assembly and in the mesh of `kofl mesh`, also where the
  faces of the two bodies cover the sphere all round. Before, such an
  assembly was refused. A ball valve is meshed open (body, ball, water)
  and shut (the water in two zones that end at the ball, the shut bore of
  the ball a closed zone of its own).
- **The inside test of a sphere face with its poles inside.** A sphere
  face whose seam ends at a pole inside the face (a ball with a bore
  through its seam, as a CAD kernel writes it) was read as lying outside
  its own loop; a point of its upper half was "6 mm from the face". It
  is read right now.
- Four more small STEP assemblies in `test-fixtures/step-assemblies` (a
  ball between two sockets, a round pin in a round hole, a ball valve
  open and shut), with tests.
