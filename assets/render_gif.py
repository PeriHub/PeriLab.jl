# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause
"""Render a PeriLab Exodus result as a small looping GIF (README / docs showcase).

Points are drawn as spheres, colored by one point variable; the camera orbits
slowly around the model. Nodes not yet active (e.g. unprinted additive nodes)
are hidden with --threshold.

The GIFs are not committed (gitignored), so they stay out of the package download and the
history: drag a GIF into a GitHub issue or PR comment and use the github.com/user-attachments/...
URL it gets in the README (a new render gets a new URL).

Run with ParaView's pvbatch (xvfb-run if there is no display). The README tiles:

  R="env PYTHONPATH=/usr/lib/python3/dist-packages xvfb-run -a pvbatch assets/render_gif.py"

  # crack branching (examples/Crack_branching), 2D top view, crack opening x20
  $R examples/Crack_branching/crack_branching.e assets/PeriLab_crack_branching.gif \
      --var Damage --range 0 0.5 --label Damage --warp 20 --view 0 0 1 --view-up 0 1 0 \
      --orbit 0 --zoom 1.15 --size 800 400 --hold 20 --width 640

  # additive manufacturing (examples/dev/Benchy), unprinted nodes have T = 0
  $R examples/dev/Benchy/Benchy.e assets/PeriLab_benchy.gif \
      --var Temperature --offset -273.15 --range 20 200 --label "T [°C]" \
      --threshold 1 --frames 3 80 --view 40 120 60 --orbit 90 --hold 25 --zoom 1.15

  # edge-on impact (examples/Impact_branching)
  $R examples/Impact_branching/impact_branching.e assets/PeriLab_impact.gif \
      --var Damage --range 0 0.5 --label Damage --warp 1 --view 0 0 1 --view-up 0 1 0 \
      --orbit 0 --zoom 1.25 --size 720 480 --point-size 4 --hold 15 --width 520

  # FEM/PD coupling (examples/Crack_branching_coupled), FEM nodes in gray
  $R examples/Crack_branching_coupled/crack_branching_coupled.e assets/PeriLab_coupling.gif \
      --var Damage --range 0 0.5 --label Damage --warp 20 --view 0 0 1 --view-up 0 1 0 \
      --orbit 0 --zoom 1.15 --size 800 400 --highlight FEM --hold 20 --width 640

  # thermal shock (examples/Thermal_shock), temperature with cracks as gaps
  $R examples/Thermal_shock/thermal_shock.e assets/PeriLab_thermal_shock.gif \
      --var Temperature --offset -273.15 --range 27 327 --label "T [°C]" --mask Damage 0.35 \
      --warp 5 --view 0 0 1 --view-up 0 1 0 --orbit 0 --zoom 2.2 --size 1000 300 \
      --frames 1 100 --hold 20 --width 640

Use --test to write three still frames (start/middle/end) as <out>_test.png.
Keep each GIF below ~3 MB: lower --width, --fps, --orbit or raise --stride.
"""
import argparse
import os
import shutil
import subprocess
import tempfile

from paraview.simple import *  # noqa: F401,F403

p = argparse.ArgumentParser()
p.add_argument("exodus")
p.add_argument("out", help="output .gif")
p.add_argument("--var", required=True, help="point variable to color by")
p.add_argument("--component", default=None, help="vector component: X, Y, Z or Magnitude")
p.add_argument("--offset", type=float, default=0.0, help="added to --var (e.g. -273.15 for K -> °C)")
p.add_argument("--range", type=float, nargs=2, default=None, help="color range (after offset)")
p.add_argument("--label", default=None, help="color bar title")
p.add_argument("--threshold", type=float, default=None, help="hide nodes with --var below this (raw value)")
p.add_argument("--mask", nargs=2, default=None, metavar=("VAR", "MAX"), help="hide nodes with VAR above MAX, e.g. Damage 0.4 shows cracks as gaps")
p.add_argument("--frames", type=int, nargs=2, default=None, help="first and last time step index")
p.add_argument("--stride", type=int, default=1, help="use every N-th time step")
p.add_argument("--view", type=float, nargs=3, default=[1, -1, 0.6], help="camera direction from the model center")
p.add_argument("--view-up", type=float, nargs=3, default=[0, 0, 1])
p.add_argument("--orbit", type=float, default=60.0, help="total camera rotation in degrees")
p.add_argument("--hold", type=int, default=15, help="extra frames at the last time (keeps orbiting)")
p.add_argument("--zoom", type=float, default=1.1)
p.add_argument("--warp", type=float, default=0.0, help="scale displacements (0 = undeformed)")
p.add_argument("--colormap", default="Rainbow Uniform")
p.add_argument("--background", default="#1e1e24")
p.add_argument("--size", type=int, nargs=2, default=[640, 480])
p.add_argument("--point-size", type=float, default=2.0)
p.add_argument("--supersample", type=int, default=3, help="render at N x size, then downscale (anti-flicker)")
p.add_argument("--fps", type=int, default=15)
p.add_argument("--width", type=int, default=520, help="GIF width in px")
p.add_argument("--highlight", default=None, help="element block (Exodus block name) drawn in one color, e.g. FEM")
p.add_argument("--highlight-color", default="#c8c8c8")
p.add_argument("--test", action="store_true")
a = p.parse_args()

def open_result(blocks=None):
    reader = ExodusIIReader(FileName=a.exodus)
    reader.PointVariables = reader.PointVariables.Available
    reader.ApplyDisplacements = 0  # only --warp deforms
    if blocks is not None:
        reader.ElementBlocks = blocks
    out = reader
    if a.warp:
        out = WarpByVector(Input=out, Vectors=["POINTS", "Displacements"], ScaleFactor=a.warp)
    return reader, out


r, src = open_result()
if a.highlight:
    r.ElementBlocks = [b for b in r.ElementBlocks.Available if b != a.highlight]
ts = r.TimestepValues
first, last = a.frames if a.frames else (0, len(ts) - 1)
last = min(last, len(ts) - 1)
if a.threshold is not None:
    src = Threshold(Input=src, Scalars=["POINTS", a.var], LowerThreshold=a.threshold, UpperThreshold=1e30)
if a.mask:
    src = Threshold(Input=src, Scalars=["POINTS", a.mask[0]], LowerThreshold=-1e30, UpperThreshold=float(a.mask[1]))
color_var = a.var
if a.offset:
    color_var = a.var + "_shown"
    src = Calculator(Input=src, ResultArrayName=color_var, Function=f"{a.var}+({a.offset})")

v = CreateRenderView()
ss = a.supersample
res = [a.size[0] * ss, a.size[1] * ss]
v.ViewSize = res
v.OrientationAxesVisibility = 0
v.UseColorPaletteForBackground = 0
bg = [int(a.background.lstrip("#")[i : i + 2], 16) / 255 for i in (0, 2, 4)]
v.Background = bg
fg = [0.9] * 3 if sum(bg) < 1.5 else [0.15] * 3

# set up on the last frame: a possibly empty first frame (threshold) loses the coloring
v.ViewTime = ts[last]
d = Show(src, v)
d.SetRepresentationType("Points")
d.PointSize = a.point_size * ss
d.RenderPointsAsSpheres = 1
ColorBy(d, ("POINTS", color_var, a.component) if a.component else ("POINTS", color_var))
lut = GetColorTransferFunction(color_var)
lut.ApplyPreset(a.colormap, True)
if a.range:
    lut.RescaleTransferFunction(*a.range)
else:
    d.RescaleTransferFunctionToDataRange(False, True)
bar = GetScalarBar(lut, v)
bar.Title = a.label or a.var
bar.ComponentTitle = ""
bar.TitleColor = bar.LabelColor = fg
bar.RangeLabelFormat = bar.LabelFormat = "%g"
bar.WindowLocation = "Any Location"
bar.Position = [0.88, 0.1]
bar.ScalarBarLength = 0.5
bar.TitleFontSize, bar.LabelFontSize = 16 * ss, 14 * ss
bar.ScalarBarThickness = 16 * ss
if a.range:
    bar.UseCustomLabels = 1
    bar.CustomLabels = [a.range[0] + (a.range[1] - a.range[0]) * k / 4 for k in range(1, 4)]
d.SetScalarBarVisibility(v, True)
if a.highlight:
    hl = Show(open_result([a.highlight])[1], v)
    hl.SetRepresentationType("Points")
    hl.PointSize = a.point_size * ss * 1.5
    hl.RenderPointsAsSpheres = 1
    hl.ColorArrayName = ["POINTS", ""]
    hl.AmbientColor = hl.DiffuseColor = [int(a.highlight_color.lstrip("#")[i : i + 2], 16) / 255 for i in (0, 2, 4)]

# fit the camera to the final state, looking along --view
Render(v)
cam = GetActiveCamera()
src.UpdatePipeline(ts[last])
b = src.GetDataInformation().GetBounds()
center = [(b[0] + b[1]) / 2, (b[2] + b[3]) / 2, (b[4] + b[5]) / 2]
cam.SetFocalPoint(center)
cam.SetPosition([c + 100 * w for c, w in zip(center, a.view)])
cam.SetViewUp(*a.view_up)
v.ResetCamera(False)
cam.Dolly(a.zoom)

times = list(range(first, last + 1, a.stride)) + [last] * a.hold
# orbit from -orbit/2 to +orbit/2 around --view
angles = [a.orbit * (k / max(len(times) - 1, 1) - 0.5) for k in range(len(times))]
frames = list(zip(times, angles))
if a.test:
    frames = [frames[0], frames[len(frames) // 2], frames[-1]]
tmp = tempfile.mkdtemp()
current = 0.0
for k, (i, angle) in enumerate(frames):
    cam.Azimuth(angle - current)
    current = angle
    v.ViewTime = ts[i]
    Render(v)
    SaveScreenshot(os.path.join(tmp, f"f{k:04d}.png"), v, ImageResolution=res)

if a.test:
    files = [os.path.join(tmp, f"f{k:04d}.png") for k in range(3)]
    subprocess.run(["convert", *files, "+append", os.path.splitext(a.out)[0] + "_test.png"], check=True)
else:
    pal = "split[a][b];[a]palettegen=max_colors=192:stats_mode=full[p];[b][p]paletteuse=dither=none"
    subprocess.run(
        ["ffmpeg", "-y", "-loglevel", "error", "-framerate", str(a.fps), "-i", os.path.join(tmp, "f%04d.png"),
         "-vf", f"scale={a.width}:-1:flags=lanczos,{pal}", "-loop", "0", a.out],
        check=True,
    )
shutil.rmtree(tmp)
print("wrote", a.out)
