# From Makie.jl/docs/makedocs.jl
using Pkg

cd(@__DIR__)
Pkg.activate(".")
Pkg.develop(path="../..")

using MMJFem
using MMJMesh
using MMJMesh.Plots
using MMJMesh.Meshes

using Format

import WGLMakie
import Bonito
using WGLMakie: set_theme!, update_theme!, Figure, Axis, Axis3, scale!, scatter!, DataAspect

# Inline JS/data into the rendered HTML instead of referencing the local
# Bonito asset server, which is gone by the time the static page is viewed.
Bonito.Page(exportable=true, offline=true)

set_theme!(colormap=:acton)