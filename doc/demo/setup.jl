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

import GLMakie
using GLMakie: update_theme!, Figure, Axis3, scale!

update_theme!(colormap=:acton)