"""Run the gallery entries of the 2D, proposed-block, by-hand, assembly and porous pages.

    python3 tools/gallery/feature_gallery.py <kofl binary> <work dir> [entry ...]

The same machinery as poly_gallery.py: each entry is the command block
printed on its page, run by bash in <work dir> with `kofl` on the PATH, and
its figure is made by MurmelCraft's headless export.image (MURMEL) and
Pillow. Pictures that `kofl` draws itself (mesh.svg, blocks.svg) are turned
into pixels by Chromium (CHROME, default `chromium`). RENDER_ONLY=1 renders
from the outputs of an earlier run, RUN_ONLY=1 makes the meshes alone.
The pictures of the Blocking editor come from a checkout of MurmelCraft
(MURMELCRAFT, default beside this one).
"""

import os
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import block_gallery as bg  # noqa: E402
import poly_gallery as pg  # noqa: E402

ROOT, FIGURES = bg.ROOT, bg.FIGURES
CHROME = os.environ.get("CHROME", "chromium")
std, FIT, zoom, clip, NO_LEGEND = pg.std, pg.FIT, pg.zoom, pg.clip, pg.NO_LEGEND
PATCH, TYPE, BLOCKS = pg.PATCH, pg.TYPE, bg.BLOCKS
ZONE = pg.color("zone")
INPUTS = "examples/gallery"


def part(name, roles, settings=""):
    """The commands of a proposed-block entry on a part of the test kit."""
    lines = [f"mkdir -p out/{name} && cp out/parts/{name}.stl out/{name}/part.stl && cd out/{name}",
             """echo '{"surface": "part.stl", "output": "p0.json"}' > propose.json""",
             "kofl call patch.propose --input propose.json"]
    for k, (patch, role) in enumerate(roles):
        out = "part.patches.json" if k == len(roles) - 1 else f"p{k + 1}.json"
        lines += [f"""echo '{{"surface": "part.stl", "patches": "p{k}.json", "name": "{patch}", "role": "{role}", "output": "{out}"}}' > role-{k}.json""",
                  f"kofl call patch.set_role --input role-{k}.json"]
    lines += ["kofl mesh part.stl plan --mesher block --plan",
              "kofl mesh plan/blocks.json mesh --confirm --paraview"]
    return "\n" + "\n".join(lines) + "\n" + settings


WHEEL = """echo '{"output": {"full_part": true}}' > wheel.json
kofl mesh plan/blocks.json wheel --confirm --settings wheel.json --paraview
"""
IO = [("opening_1", "inlet"), ("opening_2", "outlet")]
CHANNEL = "test-fixtures/flue-gas-channel/Flue_Gas_Channel.step"

SCRIPTS = {
    "channel-2d": f"""
kofl mesh {CHANNEL} out/channel --level medium
""",
    "channel-yplus": f"""
kofl mesh {CHANNEL} out/channel-yplus --settings {INPUTS}/2d/yplus.json
""",
    "channel-layouts": f"""
kofl mesh {CHANNEL} out/channel-plan --cells quads --plan
kofl mesh {CHANNEL} out/channel-quads --settings out/channel-plan/settings.json
kofl mesh {CHANNEL} out/channel-field --settings {INPUTS}/2d/cross-field.json
""",
    "slots": f"""
kofl mesh test-fixtures/slot-rounded-end/slot.stl out/slot --cells quads
kofl mesh test-fixtures/slot-two-rounded-ends/slot.stl out/slot-round --settings {INPUTS}/2d/cross-field.json
""",
    "blocks-by-command": f"""
kofl mesh {CHANNEL} out/edit-1 --cells quads --plan
kofl section set-blocks out/edit-1/blocks.json out/edit-2 --move 28=-0.01,0.005
kofl section set-blocks out/edit-2/blocks.json out/edit-3 --split-row 4=across
kofl section set-blocks out/edit-3/blocks.json out/edit-4 --delete 14
kofl mesh out/edit-4/blocks.json out/edit-mesh
""",
    "tee-by-hand": f"""
kofl mesh {INPUTS}/by-hand/tee/topo.json out/tee-by-hand --paraview
""",
    "bent-pipe": part("bent-pipe", IO),
    "stepped-chamber": part("stepped-chamber", IO),
    "vaned-passage": part("vaned-passage", [("zmin", "inlet"), ("zmax", "outlet")], WHEEL),
    "swept-vane-passage": part("swept-vane-passage", [("zmin", "inlet"), ("opening_1", "outlet")], WHEEL),
    "finned-tube": """
kofl mesh test-fixtures/step-assemblies/finned_tube.step out/finned-tube --handoff vtu
""",
    "ball-valve": """
kofl mesh test-fixtures/step-assemblies/ball_valve.step out/ball-valve --handoff vtu
""",
    "flow-space": """
mkdir -p out/flow-space && cp test-fixtures/flow-parts/valve_body.step out/flow-space/ && cd out/flow-space
kofl flow propose valve_body.step valve_body.flow.toml     # finds the three openings
kofl flow check valve_body.flow.toml
kofl mesh valve_body.flow.toml mesh --handoff vtu
""",
    "heat-exchanger-regions": f"""
kofl mesh test-fixtures/heat-exchanger/SHELL_TUBE_HX_closed_fluid_domains.step out/hx \\
  --settings {INPUTS}/assemblies/heat-exchanger.json --handoff vtu
""",
    "porous-cells": """
mkdir -p out/porous-cells && cd out/porous-cells
kofl porous new tpms gyroid.toml
kofl porous cell gyroid.toml gyroid.stl --cells 2 --report gyroid-report.toml
kofl porous new honeycomb substrate.toml
kofl porous cell substrate.toml substrate.stl --cells 4,4,1 --length 5 --report substrate-report.toml
""",
    "porous-graded": """
mkdir -p out/porous-graded && cd out/porous-graded
kofl porous new tpms core.toml
kofl porous grade core.toml graded.toml --wall x=0..30:2..0.7
kofl porous cell graded.toml graded.stl --cells 6,2,2
""",
    "opening-layers": f"""
J=test-fixtures/quickstart-junction
kofl mesh $J/t_junction.stl out/opening-layers --patches $J/patches_ready.json \\
  --settings {INPUTS}/polyhedral/opening-layers/settings.json --handoff vtu
""",
    "hex-cut": f"""
F=test-fixtures/furnace
kofl mesh $F/furnace.stl out/hex-cut --patches $F/furnace.patches.json \\
  --settings {INPUTS}/polyhedral/hex-cut/settings.json --handoff vtu
""",
    "step-elbow": f"""
mkdir -p out/step-elbow && cp test-fixtures/block-bench/elbow.step {INPUTS}/polyhedral/step-elbow/*.json out/step-elbow/
cd out/step-elbow
kofl call patch.propose --input propose.json     # opening_1, opening_2, walls
kofl call patch.set_role --input inlet.json
kofl call patch.set_role --input outlet.json     # -> elbow.patches.json
kofl mesh elbow.step mesh --handoff vtu
""",
    "heal": f"""
mkdir -p out/heal && cd out/heal
python3 ../../{INPUTS}/polyhedral/heal/break_stl.py ../../test-fixtures/manifold/manifold.stl broken.stl
kofl heal broken.stl                              # what is wrong, and where
kofl heal broken.stl healed.vtkhdf --all          # repaired into a new file
""",
}
# the test parts of the proposed blocks, written once by the test kit's example
PARTS = """
cargo run --release --locked -p mesh-engine --example rough_blocking_parts -- {work}/out/parts
"""

# the cards of the overview on docs/gallery.md: card -> (figure, left, top,
# width, height), a part of a figure made by this or another gallery script
CARDS = {
    "layers": ("poly_furnace.jpg", 800, 0, 800, 500),
    "sizes": ("poly_box_sizes.jpg", 0, 0, 800, 500),
    "heal": ("poly_heal.jpg", 0, 0, 800, 500),
    "assembly": ("assembly_heat_exchanger.jpg", 800, 0, 800, 500),
    "flow-space": ("assembly_flow_space.jpg", 800, 0, 800, 500),
    "hex-cut": ("poly_hex_cut.jpg", 800, 0, 800, 500),
    "2d": ("2d_yplus.jpg", 800, 0, 800, 500),
    "2d-quads": ("2d_layouts.jpg", 0, 0, 800, 500),
    "by-hand": ("hand_tee_editor.jpg", 1067, 0, 533, 333),
    "template": ("block_naca_cgrid.jpg", 800, 0, 800, 500),
    "proposed": ("proposed_swept_vane_passage.jpg", 740, 30, 860, 500),
    "heat": ("block_finned_pipe_temperature.jpg", 0, 0, 720, 448),
    "moving": ("motion-valve-in-pipe.png", 40, 110, 680, 425),
    "porous": ("porous_cells.jpg", 0, 0, 800, 500),
    "shells": ("poly_pipe_shells.jpg", 0, 0, 800, 500),
}
# squares for the picture table of the README: picture -> (figure, left, top,
# side), a part of a figure above, or of its larger shot in <work>/shots
HEROES = {
    "2d_vanes": ("2d_yplus-1", 40, 0, 800),
    "swept_wheel": ("proposed_swept_vane_passage-1", 410, 30, 850),
    "finned_tube": ("assembly_finned_tube-1", 310, 0, 1000),
    "valve_body": ("assembly_flow_space-1", 420, 100, 760),
    "gyroid": ("porous_cells-0", 420, 100, 800),
}
ROUGH = ("bent-pipe", "stepped-chamber", "vaned-passage", "swept-vane-passage")
# a checkout of MurmelCraft, for the pictures of its Blocking editor's guide
MURMELCRAFT = Path(os.environ.get("MURMELCRAFT", ROOT.parent / "MurmelCraft"))
EDITOR = str(MURMELCRAFT / "docs/images/blocking-tutorial")
WIDE, VANES = (0, 0, 1600, 1000), (840, 240, 640, 400)
ISO, TOP, FRONT = std("front_right_top"), std("top"), std("front")


def explode(factor):
    return {"tool": "display.explode", "input": {"by_zone": True, "factor": factor}}


SHADED = {"tool": "display.render_mode", "input": {"mode": "shaded"}}


def proposed(name, mesh, *steps, by=BLOCKS):
    return {f"proposed_{name.replace('-', '_')}": [
        (f"{name}/plan/blocks.svg", (0, 0, 880, 690)),
        (f"{name}/{mesh}/volume.vtu", [by, *steps, FIT], NO_LEGEND),
    ]}


# entry -> {figure: [(file in out/, steps or the part of an .svg[, options])]}
SHOTS = {
    "channel-2d": {"2d_channel": [
        ("channel/mesh.svg", WIDE), ("channel/mesh.svg", VANES)]},
    "channel-yplus": {"2d_yplus": [
        ("channel-yplus/mesh.svg", WIDE), ("channel-yplus/mesh.svg", VANES)]},
    "channel-layouts": {"2d_layouts": [
        ("channel-quads/blocks.svg", WIDE), ("channel-field/blocks.svg", WIDE)]},
    "slots": {"2d_slots": [
        ("slot/blocks.svg", (0, 0, 1600, 460)), ("slot-round/blocks.svg", (0, 0, 1600, 640))]},
    "blocks-by-command": {"hand_blocks_2d": [
        ("edit-1/blocks.svg", (840, 270, 640, 400)), ("edit-4/blocks.svg", VANES)]},
    "tee-by-hand": {
        "hand_tee_editor": [
            (f"{EDITOR}/{name}.png", None) for name in
            ("05-the-section-under-the-pointer", "08-the-branch-extruded", "10-the-tee-built-by-hand")],
        "hand_tee_mesh": [
            ("tee-by-hand/volume.vtu", [BLOCKS, ISO, FIT], NO_LEGEND),
            ("tee-by-hand/volume.vtu", [BLOCKS, bg.explode(0.35), ISO, FIT], NO_LEGEND)]},
    "bent-pipe": proposed("bent-pipe", "mesh", bg.explode(0.25), ISO),
    "stepped-chamber": proposed("stepped-chamber", "mesh", ISO),
    "vaned-passage": proposed("vaned-passage", "wheel", ISO, clip("z", mode="flat"), by=PATCH),
    "swept-vane-passage": proposed("swept-vane-passage", "wheel", ISO, by=PATCH),
    "finned-tube": {"assembly_finned_tube": [
        ("finned-tube/foehncraft.vtu", [ZONE, ISO, clip("y"), FIT]),
        ("finned-tube/foehncraft.vtu", [ZONE, FRONT, clip("y", 0.0, "flat"), FIT])]},
    "ball-valve": {"assembly_ball_valve": [
        ("ball-valve/foehncraft.vtu", [ZONE, ISO, clip("y"), FIT]),
        ("ball-valve/foehncraft.vtu", [ZONE, FRONT, clip("y", 0.0, "flat"), FIT])]},
    "heat-exchanger-regions": {"assembly_heat_exchanger": [
        ("hx/foehncraft.vtu", [ZONE, ISO, clip("x"), FIT]),
        ("hx/foehncraft.vtu", [ZONE, std("right"), clip("x", 0.0, "flat"), FIT, zoom(0.95)], NO_LEGEND)]},
    "flow-space": {"assembly_flow_space": [
        ("flow-space/mesh/foehncraft.vtu", [PATCH, ISO, FIT]),
        ("flow-space/mesh/foehncraft.vtu", [TYPE, FRONT, clip("y", mode="flat"), FIT, zoom(0.85)])]},
    "porous-cells": {"porous_cells": [
        ("porous-cells/gyroid.stl", [SHADED, ISO, FIT], NO_LEGEND), ("porous-cells/substrate.stl", [SHADED, ISO, FIT], NO_LEGEND)]},
    "porous-graded": {"porous_graded": [
        ("porous-graded/graded.stl", [SHADED, ISO, FIT], NO_LEGEND), ("porous-graded/graded.stl", [SHADED, FRONT, FIT, zoom(0.8)], NO_LEGEND)]},
    "opening-layers": {"poly_opening_layers": [
        ("opening-layers/foehncraft.vtu", [PATCH, std("right"), FIT]),
        ("opening-layers/foehncraft.vtu", [TYPE, std("right"), FIT, zoom(5.0, (1.0, -0.28))], NO_LEGEND)]},
    "hex-cut": {"poly_hex_cut": [
        ("hex-cut/foehncraft.vtu", [TYPE, ISO, clip("y"), FIT]),
        ("hex-cut/foehncraft.vtu", [TYPE, FRONT, clip("y"), FIT, zoom(6.0, (-0.5, 0.62))], NO_LEGEND)]},
    "step-elbow": {"poly_step_elbow": [
        ("step-elbow/mesh/foehncraft.vtu", [PATCH, std("back_left_top"), FIT]),
        ("step-elbow/mesh/foehncraft.vtu", [TYPE, TOP, clip("z", mode="flat"), FIT])]},
    "heal": {"poly_heal": [
        ("heal/broken.stl", [SHADED, std("bottom"), FIT, zoom(5.0, (-0.27, -0.26))], NO_LEGEND),
        ("heal/healed.vtkhdf", [SHADED, std("bottom"), FIT, zoom(5.0, (-0.27, -0.26))], NO_LEGEND)]},
}



def draw(svg, box, png):
    """The part (x, y, width, height) of a picture drawn by kofl, as pixels."""
    x, y, w, h = box
    zoom = 1600 / w
    page = (f'<body style="margin:0;overflow:hidden;background:#fff"><img src="file://{svg}" '
            f'style="position:absolute;transform-origin:0 0;transform:scale({zoom}) translate({-x}px,{-y}px)"></body>')
    with tempfile.TemporaryDirectory() as tmp:
        html = Path(tmp) / "page.html"
        html.write_text(page)
        subprocess.run([CHROME, "--headless", "--no-sandbox", "--hide-scrollbars", f"--window-size=1600,{round(h * zoom)}", f"--screenshot={png}", f"file://{html}"],
                       check=True, capture_output=True)


def render(entry, work):
    """One row of pictures, each scaled to the same height, at most 1,600 pixels wide."""
    from PIL import Image

    for figure, shots in SHOTS[entry].items():
        pngs = []
        for k, (source, how, *extra) in enumerate(shots):
            png = work / "shots" / f"{figure}-{k}.png"
            png.parent.mkdir(exist_ok=True)
            path = work / "out" / source if not str(source).startswith("/") else Path(source)
            if path.suffix == ".svg":
                draw(path, how, png)
            elif path.suffix == ".png":
                png = path
            else:
                bg.shoot_file(path, how, png, extra[0] if extra else None)
            pngs.append(Image.open(png).convert("RGB"))
        ratio = sum(im.width / im.height for im in pngs)
        height = min(round(1600 / ratio), 1000)
        row = [im.resize((round(im.width * height / im.height), height), Image.LANCZOS) for im in pngs]
        sheet = Image.new("RGB", (sum(im.width for im in row), height), "white")
        x = 0
        for im in row:
            sheet.paste(im, (x, 0))
            x += im.width
        sheet.save(FIGURES / f"{figure}.jpg", quality=88)


def cards(work):
    """The cards of the gallery's overview and the squares of the README."""
    from PIL import Image

    for name, (shot, x, y, side) in HEROES.items():
        path = work / "shots" / f"{shot}.png"
        if path.exists():
            im = Image.open(path).convert("RGB")
            k = im.width / 1600
            part = im.crop((round(x * k), round(y * k), round((x + side) * k), round((y + side) * k)))
            part.resize((600, 600), Image.LANCZOS).save(ROOT / "assets/readme" / f"hero_{name}.jpg", quality=88)
    editor = Path(EDITOR) / "10-the-tee-built-by-hand.png"
    if editor.exists():
        part = Image.open(editor).convert("RGB").crop((270, 90, 1110, 930))
        part.resize((600, 600), Image.LANCZOS).save(ROOT / "assets/readme/hero_by_hand.jpg", quality=88)

    (FIGURES / "overview").mkdir(exist_ok=True)
    for name, (figure, x, y, w, h) in CARDS.items():
        part = Image.open(FIGURES / figure).convert("RGB").crop((x, y, x + w, y + h))
        part.resize((560, 350), Image.LANCZOS).save(FIGURES / "overview" / f"{name}.jpg", quality=86)


def main():
    """Run the entries named (default: all), then render those with a figure."""
    kofl, work = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve()
    work.mkdir(parents=True, exist_ok=True)
    pg.SCRIPTS, pg.OUTPUTS = SCRIPTS, {name: [] for name in SCRIPTS}
    for entry in sys.argv[3:] or list(SCRIPTS):
        if os.environ.get("RENDER_ONLY") != "1":
            if entry in ROUGH and not (work / "out" / "parts" / f"{entry}.stl").exists():
                (work / "out").mkdir(exist_ok=True)
                subprocess.run(["bash", "-e", "-c", PARTS.format(work=work)], cwd=ROOT, check=True)
            pg.run(kofl, work, entry)
        if entry in SHOTS and os.environ.get("RUN_ONLY") != "1":
            render(entry, work)
        print(entry, "done", flush=True)
    if os.environ.get("RUN_ONLY") != "1":
        cards(work)


if __name__ == "__main__":
    main()
