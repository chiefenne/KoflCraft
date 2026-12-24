- Fixed: a STEP file with one solid and caps (a pipe with a surface body
  over each end) is meshed as the solid and its fluid (MD-06). Before, a
  file was an assembly only from two solids on, and such a file was
  refused with "the start mesh of the faces is open".
- Changed: a flow space file with a solid that is meshed counts as an
  assembly when the settings are read.
