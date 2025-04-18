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
using CairoMakie: update_theme!

update_theme!(colormap=:acton)