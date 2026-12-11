# TODO

- `apply_dirichlet_bcs!` takes the number of fields from `length(fixed)`: `:fixed` set to `true` in a problem with two or more fields silently fixes the wrong dof. Check `length(fixed) == size(K, 1) ÷ nnodes(m)`.
- MMJMesh: `setdata!(m, :u, u)` compares the length with `nelements(m)` before multiples of `nnodes(m)`. If `nfields * nnodes(m) == nelements(m)`, `u` is silently read as element values. Use `Dataset(0, u, nfields)` or change the order in MMJMesh.
- `normalforce` returns 0 if `:u` is not set, so `post(e, :N)` before solving silently gives 0.
- One entry per slot: an edge with `HeatTransfer` cannot get an additional `HeatFlux` on `:rhs`.
- `plan-models.md` is outdated (`:model`, `abstract type Model`, fallbacks returning 0).
- `Project.toml` and `doc/demo/Project.toml` point to the local MMJMesh path, switch back to the GitHub URL before pushing.
