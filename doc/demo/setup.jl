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
using WGLMakie: set_theme!, update_theme!, Figure, Axis, Axis3, scale!, scatter!, DataAspect

set_theme!(colormap=:acton)