# Recorded chats

The journals of the chats on [docs/chats.md](../../docs/chats.md), as
`kofl mcp --journal` wrote them (one line per tool call, `via: mcp`), with
the cloud folder of the recording replaced by the folder of this
directory. Next to them are the files the engineer or the assistant wrote
outside the tools:

| Folder | Chat | Also here |
|---|---|---|
| `pipe-baffle/` | [1. A pipe with a baffle](../../docs/chats.md#pipe-baffle) | `case.toml`: the FoehnCraft skeleton from `bc.skeleton`, with the two baffle patches the assistant added |
| `naca-cgrid/` | [2. A NACA 2412 C-grid for y+ about 1](../../docs/chats.md#naca-yplus) | |
| `manifold-sweep/` | [3. The Manifold with hexahedra in the pipes](../../docs/chats.md#manifold-sweep) | |
| `furnace-7/` | [4. The seven-tube furnace](../../docs/chats.md#furnace-7) | `kofl-mcp.toml`: the policy that raises the read limit; `settings.json`: the layers the assistant wrote |
| `quickstart/` | [The T-junction of the quick start](../../docs/quickstart.md#part-b-with-an-ai-assistant) | the inputs are in FoehnCraft's [examples/quickstart](https://github.com/chiefenne/Foehncraft/tree/main/examples/quickstart) |
| `heat-exchanger-shell/` | [5. The heat exchanger's shell side](../../docs/chats.md#heat-exchanger) | `kofl-mcp.toml`: the policy that raises the read and patch-facet limits; `settings.json`: the layers and sizes the assistant wrote; the STL is [test-fixtures/heat-exchanger/shell_side.stl](../../test-fixtures/heat-exchanger/shell_side.stl) |

To replay a journal, put its inputs into an empty folder (the pipe STL
from [make_pipe.py](../gallery/polyhedral/pipe-shells/make_pipe.py), the
Manifold from [test-fixtures/manifold](../../test-fixtures/manifold/), the
furnace from the fixture's Gmsh script as in
[application A2](../../docs/applications.md#furnace-7)), copy the journal
there and run, from that folder:

```
echo '{"script": "journal.jsonl", "keep_going": true}' > replay.json
kofl call journal.replay --input replay.json
```

The replay runs every call again and reports each one whose status, exit
code or result digest differs from its record; the build timings
(`…_seconds`) are left out of the digest. Checked for `pipe-baffle/` on
2026-11-30: 9 of 9 calls the same. The chats' file edits (the
`settings.json` of the furnace, the baffle lines of `case.toml`) are not
tool calls: make them by hand before the call that reads them. The
furnace's journal holds two calls the MCP limits refused (`TOOL008`);
`kofl call` has no such limits, so its replay differs from there on.
