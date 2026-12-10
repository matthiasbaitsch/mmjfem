# As setup.jl, but with MMJFem from src-2
using Pkg

cd(@__DIR__)
Pkg.activate(".")

# Dependencies of src-2 (e.g. FastGaussQuadrature) from the package environment
push!(LOAD_PATH, abspath("../.."))

include("../../src-2/MMJFem.jl")
using .MMJFem
using MMJMesh
using MMJMesh.Plots
using MMJMesh.Meshes

using Format

import GLMakie
using GLMakie: set_theme!, update_theme!, Figure, Axis, Axis3, Colorbar, hidedecorations!, scale!, scatter!, DataAspect
GLMakie.activate!()

set_theme!(colormap=:acton)
