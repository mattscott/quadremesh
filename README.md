# Quadremesh

[![ci](https://github.com/mattscott/quadremesh/actions/workflows/ci.yml/badge.svg)](https://github.com/mattscott/quadremesh/actions/workflows/ci.yml) [![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Automatic quad retopology for .NET.** Quadremesh turns dense triangle meshes (scans, sculpts, generative-3D
output) into clean quad meshes that are ready to animate, UV-unwrap and edit. It is a managed C# library and
command-line tool: MIT-licensed, with no native dependencies.

![The Ranger retopologized by Quadremesh, front and back](docs/images/ranger_hero.png)
<sub>The Ranger (© Little Orbit): a 3.29-million-triangle generated test mesh, retopologized to 18,404 quads with
`--preset character`. The cape, back flap and skirt panels are thinner than a quad and come through intact.
[Case study below](#case-study-the-ranger).</sub>

## 1. What is this?

Quadremesh is a field-aligned quad remesher in the family of [Instant Meshes][im] and [QuadriFlow][qf]. It
computes an orientation field and a position field over the surface, solves an integer layout, and extracts a
mesh whose edges follow the shape. The core is a clean-room, stage-by-stage reimplementation of QuadriFlow,
validated against a reference build of it: the orientation field, position field and integer flow reproduce it
bit-for-bit. On top of that it adds what production meshes need:

- **Watertight output.** Holes and broken edges left by extraction are detected and repaired; the Ranger below
  comes out with none.
- **Thin cloth kept** (`--preset character`). Capes, flaps and skirt panels thinner than a quad are cut open,
  remeshed front and back as separate surfaces, and zipped back together, instead of being torn or dropped.
- **Hard edges on quad edges.** Creases above 60 degrees become quad seams; short crease chains (scan noise)
  are ignored.
- **Detail-driven sizing.** Smaller quads where the surface is detailed, larger ones where it is flat.
- **Curvature-following loops** (`--preset character`) around eyes, limbs and folds.
- **Open boundaries kept.** Real openings stay open instead of being sealed.
- **OBJ and binary FBX** in and out. Pure managed code: nothing native to build or ship.

> **Status: working pipeline, under active development.** See [`docs/plans`](docs/plans) for the roadmap and
> [`docs/design`](docs/design) for the research it is based on.

## 2. How do I use it?

Requires the [.NET SDK](https://dotnet.microsoft.com/download) 8 or newer.

```sh
git clone https://github.com/mattscott/quadremesh.git
cd quadremesh
dotnet build -c Release
```

**Command line:**

```sh
# general meshes: about 5,000 quads with the default settings
dotnet run --project src/Quadremesh.Cli -c Release -f net8.0 -- input.obj output.obj --target 5000

# characters with cloth (capes, flaps, skirts)
dotnet run --project src/Quadremesh.Cli -c Release -f net8.0 -- hero.fbx hero_quads.fbx --target 18000 --preset character
```

| Use | Settings | Notes |
|---|---|---|
| Scans, CAD parts, general models | default | Creases kept, open boundaries kept, detail-driven sizing. |
| Characters with cloth | `--preset character` | Adds thin-sheet handling, curvature alignment and a faster integer solve. More irregular vertices on general meshes, so it is opt-in. |

Size the result with `--target <quads>` or `--edge <length>`. Options given after `--preset` override it; run the
tool without arguments to list them all.

**Library** (reference `src/Quadremesh.Core` and `src/Quadremesh.IO` from your project):

```csharp
using Quadremesh.Core;
using Quadremesh.Core.Mesh;
using Quadremesh.IO;

TriangleMesh mesh = ObjReader.ReadTriangles("input.obj");
QuadMesh quads = QuadRemesher.Remesh(mesh, QuadRemesherOptions.Recommended(targetQuadCount: 5000));
QuadMesh character = QuadRemesher.Remesh(mesh, QuadRemesherOptions.Character(targetQuadCount: 18000));
```

See the [wiki](https://github.com/mattscott/quadremesh/wiki/Library-API) for the full API.

## 3. Why use it over the alternatives?

The short version: Quadremesh keeps thin geometry and closes its output where the other open-source remeshers
tear or leave holes. They are faster; speed is our work in progress.

### Case study: the Ranger

The Ranger is a production character asset owned by **Little Orbit** (© Little Orbit, used with permission). To
test retopology on the kind of mesh generative 3D produces, we rebuilt a high-res test version of her from
images instead of using the original sculpt:

![From the Little Orbit sculpt to generated test mesh to quads](docs/images/ranger_pipeline.png)

1. Six orthographic clay renders of the Little Orbit sculpt (front, back, sides, top, bottom).
2. Multi-view image-to-3D with [UniForge3D][uf], which fuses the views into one surface.
3. Surface detail from multi-view [Direct3D-V3][d3d] at 1024 resolution, then sealed, with a light voxel pass
   to close the generator's small tunnels: **3.29 million triangles**, one surface, with cloth thinner than a quad.
4. Retopology to about the budget of the hand-made game model (17,688 faces).

**Same input, three open-source remeshers.** Each runs at its default settings, with face counts matched to
within about 6%:

![The Ranger remeshed by Quadremesh, QuadriFlow and Instant Meshes](docs/images/ranger_compare.png)

| | Quadremesh `--preset character` | QuadriFlow | Instant Meshes |
|---|---|---|---|
| Faces | 18,404 | 17,447 | 19,491 |
| Open edges (holes) | **0** | 36 | 1,304 |
| Non-manifold edges | **0** | 0 | 7 |
| Shape error, 95th percentile | **0.24%** | 1.70% | 0.41% |
| Normal deviation | **11.1°** | 16.5° | 13.7° |
| Quad corner-angle error | 14.1° | 16.4° | **8.7°** |
| Irregular vertices | 9.2% | **5.7%** | 6.6% |
| Time | 239 s | 97 s | **20 s** |

QuadriFlow tears the cape and flaps into strips, which is why its shape error is seven times higher. Instant
Meshes keeps more of the surface but leaves the thin parts full of holes. Quadremesh keeps every panel
watertight. Instant Meshes lays out more regular quads and is about 12 times faster.

![Cape and skirt up close in all three](docs/images/ranger_closeup.png)

### Benchmark meshes

Five standard meshes at 5,000 quads with default settings (input above, Quadremesh below):

![Benchmark meshes: input triangles above, Quadremesh quads below](docs/images/corpus.png)

Quality, averaged over the five meshes:

| | Quadremesh | QuadriFlow | Instant Meshes |
|---|---|---|---|
| Quad corner-angle error | 10.3° | 10.6° | **8.6°** |
| Irregular vertices | **4.2%** | 4.7% | 7.6% |
| Open edges (holes) per mesh | **1.2** | 5.6 | 26.0 |
| Surface left uncovered | 0.86% | 2.60% | **0.40%** |
| Maximum error | 2.74% | 4.41% | **1.89%** |

Time, one run at a time:

| Mesh | Triangles | Quadremesh | Quadremesh `--preset character` | QuadriFlow | Instant Meshes |
|---|---|---|---|---|---|
| Fandisk | 12,946 | 68.7 s | 9.8 s | 2.4 s | 0.3 s |
| Rocker Arm | 20,088 | 34.7 s | 10.0 s | 3.0 s | 0.4 s |
| Armadillo | 99,976 | 41.4 s | 12.7 s | 3.5 s | 0.8 s |
| Happy Buddha | 98,601 | 44.0 s | 12.8 s | 3.8 s | 0.8 s |
| XYZ RGB Dragon | 249,882 | 73.8 s | 17.9 s | 5.7 s | 1.5 s |

**Speed is a work in progress.** The pipeline is still essentially single-threaded, and the default integer
solve (min-cost flow) is the slow part; the character preset, which uses a max-flow solve, runs three to seven
times faster.
Parallelizing the heavy stages is next on the roadmap.

### In short

- **Choose Quadremesh** when the result must be watertight and keep thin geometry (characters, cloth, generated
  meshes), or when you want quad remeshing inside a .NET application with nothing native to ship.
- **Choose Instant Meshes** when speed matters most and small holes are acceptable.
- **Choose QuadriFlow** when speed matters and the mesh has no thin parts.

<sub>Measured on an Intel Core i7-8700K (6 cores, 2017) with .NET 9, Release build. QuadriFlow 810b7a0 built
from source; Instant Meshes through [PyNanoInstantMeshes][pnim] 0.0.3. Shape error is the distance from the input
surface to the output as a percentage of model height; the corner-angle error is the mean deviation of quad
corners from 90 degrees; irregular vertices are those not shared by exactly four quads. Times include reading and
writing files.</sub>

## Project

```
src/
  Quadremesh.Core/   the library (field solvers, hierarchy, integer solve, extraction); no third-party deps
  Quadremesh.IO/     mesh readers/writers (OBJ, binary FBX)
  Quadremesh.Cli/    the quadremesh command-line tool
tests/
  Quadremesh.Tests/  unit and golden-file tests (`dotnet test`)
  corpus/            shared input meshes; external/ documents the downloaded benchmark set
tools/
  reference-oracle/  offline harness that builds Instant Meshes/QuadriFlow to generate golden outputs
```

See [CONTRIBUTING.md](CONTRIBUTING.md). Please report security issues privately ([SECURITY.md](SECURITY.md)).

## License and credits

MIT; see [LICENSE](LICENSE). Algorithmic attributions are in [NOTICE](NOTICE).

- **The Ranger** character is © Little Orbit and is shown with permission. The character, the source sculpt and
  the images of her in this repository are not covered by the MIT license.
- **Benchmark meshes:** Fandisk (H. Hoppe), Rocker Arm (AIM@SHAPE), Armadillo, Happy Buddha and XYZ RGB Dragon
  (Stanford 3D Scanning Repository); see [`tests/corpus/external/PROVENANCE.md`](tests/corpus/external/PROVENANCE.md).
- **Compared tools:** [QuadriFlow][qf] (MIT) and [Instant Meshes][im] (BSD-3).
- **Test-mesh generation:** [UniForge3D][uf] and [Direct3D-V3][d3d] (MIT code; their model weights carry their
  own licenses).

[im]: https://github.com/wjakob/instant-meshes
[qf]: https://github.com/hjwdzh/QuadriFlow
[uf]: https://github.com/xibushu/UniForge3D
[d3d]: https://github.com/DreamTechAI/Direct3D-V3
[pnim]: https://pypi.org/project/pynanoinstantmeshes/
