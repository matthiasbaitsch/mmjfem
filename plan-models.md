# Plan: Models instead of closures

## Motivation

Element contributions are attached as closures: `setdata!(m, :ke, heat.ke(λ))`, where `heat.ke(λ)` returns a function of the element. A function returning a function is hard to grasp for students, and the stored data shows nothing when printed. The package also mixes three styles: closures (heat, DKQ), functions of the entity with parameters as data (`truss.ke` reads `:section`) and a callable struct (`Force`). The same holds for postprocessing: `truss.post(e, name)` versus the closure `plate.dkq.post(h, E, ν, wHat)`.

## Idea

A model describes what happens in a certain situation at a certain place of the mesh: heat conduction in a domain, heat transfer at a boundary, a force at a node. It is a struct holding the parameters, and `ke`, `re`, `me` and `post` are methods for it. A model defines only the methods that make sense for it; the others fall back to zero. Entities without a model get `nothing` from `data(e, :model)` and fall back as well, so assembly needs no `if`.

```julia
abstract type Model end

ke(e, ::Union{Model,Nothing}) = 0
re(e, ::Union{Model,Nothing}) = 0
me(e, ::Union{Model,Nothing}) = 0
post(e, ::Model, name::Symbol) = error("Unknown result $name")
```

Usage:

```julia
setdata!(group(m, :elements), :model, HeatConduction(λ, w))
setdata!(group(m, :bR), :model, HeatTransfer(h, θs))
setdata!(node(m, 5), :model, Force(0, -10))
```

Assembly:

```julia
for e = entities(m)
    p = data(e, :model)
    I = dofindices(nodeindices(e), nfields)
    K[I, I] .+= ke(e, p)
    r[I] .+= re(e, p)
end
```

The scalar `0` as fallback works for any `nfields` thanks to `.+=`.

## Models

| Model | Entities | Methods | Replaces |
|---|---|---|---|
| `HeatConduction(λ, w)` | PlaneTriangle, PlaneQuadrangle | `ke`, `re`, `post` (`:q`) | `heat.ke(λ)`, `heat.re(w)` |
| `HeatTransfer(h, θs)` | Edge | `ke`, `re` | new (Robin boundary) |
| `Bar(section)` | Edge | `ke`, `post` (`:N`) | `truss.ke`, `truss.post` |
| `KirchhoffPlate(h, E, ν, p, cw)` (DKQ) | PlaneQuadrangle | `ke`, `re`, `post` (`:w`, `:βx`, `:βy`, `:Mx`, `:My`, `:Mxy`) | `plate.dkq.ke`, `re`, `post` |
| `Force(components...)` | Node | `re` | callable `Force` |

The second-order truss (`ke2 = ke + ks`) becomes its own model or a flag in `Bar`.

## Postprocessing

`post(e, model, name)` replaces `data(e, :post)(e, name)`. The result quantity is the factor multiplying the test function in the weak form (heat flux `q`, normal force `N`, moments). The solution comes from `data(e, :u)`, as in the truss, instead of being captured like `wHat` in the plate closure. `mplot` in MMJMesh calls `data(e, :post)(e, name)` and does not know `post` or `Model` from MMJFem.

## Steps

1. Add `Model`, the fallbacks and the `:model` path in `assemble_kr`/`assemble_kmr`, next to the old `:ke`/`:re`/`:me_func` path; existing tests unchanged.
2. Heat: `HeatConduction`, `HeatTransfer`; port `test/heattests.jl` and `doc/demo/heat/heat-circular-plate.qmd`.
3. Truss: `Bar`, `Force <: Model`; port `doc/demo/truss/truss.qmd`.
4. Plate: `KirchhoffPlate`; port `test/dkqtests.jl`, `doc/demo/plate/plate-dkq-circular*.qmd`, `doc/demo/plate/duester-broeker-rank-plate.qmd` and `doc/experiments/performance.jl`, comparing timings with the closure version.
5. Postprocessing with `post(e, model, name)`, connected to `mplot`.
6. Remove the old path (`:ke`, `:re`, `:me_func`, `:post`, closures).
7. Adopt in numPDE (Wärmeleitung 04–08, see `todo.md` there).

## Open questions

- Where `post` lives: as a generic function in MMJMesh, so that `mplot` can call `post(e, data(e, :model), name)`, or MMJFem keeps setting `:post`.
- Several models at one entity, e.g. a separate `HeatSource(w)` or a load besides the plate stiffness: a vector of models with summed contributions, or the load stays inside the model.
- Dirichlet constraints (`:constraint`): part of the model, or kept separate.
- State-dependent models (second-order truss needs `N` from `data(e, :u)`): read from data, or pass `ue` explicitly.
- Performance: `data(e, :model)` is type-unstable, so every element dispatches dynamically; check with `performance.jl` and use a function barrier if needed.
