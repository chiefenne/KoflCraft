- **Two more edge laws for block topologies** (BS-06): `growth` gives each
  end its own first cell and growth ratio, with an optional largest cell
  and even cells between; where these cannot fill the edge, the ratios are
  lowered (or raised, and the largest cell exceeded) and the block report
  names it in the edge's new `note`. `tabulated` takes the node positions
  as fractions 0 to 1 of the edge length, for grids taken over from other
  meshers (an ICEM CFD blocking, for example). Editing a block grid keeps a
  tabulated edge's nodes exactly. Existing laws and grids are unchanged.
