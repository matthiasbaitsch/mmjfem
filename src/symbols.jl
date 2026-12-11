# -------------------------------------------------------------------------------------------------
# Plot symbols for constraints (u, v, φ) of plane structures
# -------------------------------------------------------------------------------------------------

const constraintsymbolstyle = Dict{Symbol,Any}(
    :strokewidth => 1,
    :markersize => 15,
    :color => :transparent,
    :strokecolor => :black
)

function _makeconstraintsymbols()
    a = 1.0
    h1 = a * sqrt(3) / 2
    dd = 0.2 * h1
    h2 = h1 + dd

    fc(x) = x |> Iterators.flatten |> collect

    hline(h, a=a) = [MoveTo(Point2f([-a / 2, h])), LineTo(Point2f([a / 2, h]))]

    triangle() = [
        MoveTo(Point2f(0, 0)),
        LineTo(Point2f(-a / 2, -h1)),
        LineTo(Point2f(a / 2, -h1)),
        ClosePath()
    ]

    function hatch(h)
        n = 8
        d = a / n
        p = [-a / 2, h]
        p1(i) = Point2f(p + i * [d, 0])
        p2(i) = Point2f(p + i * [d, 0] + [d, dd])
        # Top to bottom, Makie's bounding box of a BezierPath ignores MoveTo points
        return [[MoveTo(p2(i)), LineTo(p1(i))] for i = 0:n-1] |> fc
    end

    s010 = BezierPath([triangle(), hline(-h2)] |> fc)
    s110 = BezierPath([triangle(), hatch(-h2)] |> fc)
    s111 = BezierPath([hline(0), hatch(-dd)] |> fc)
    s011 = BezierPath([hline(0), hline(-dd), hatch(-2dd)] |> fc)

    symbols = Dict{NTuple{3,Bool},PSymbol}()
    e1 = [1, 0]
    e2 = [0, 1]

    s = constraintsymbolstyle
    symbols[(true, false, false)] = PSymbol(s010, [-e1, e1], [π / 2, 3π / 2], s)
    symbols[(false, true, false)] = PSymbol(s010, [e2, -e2], [0, π], s)
    symbols[(true, true, false)] = PSymbol(s110, [e2, -e1, -e2, e1], [0, π / 2, π, 3π / 2], s)
    symbols[(true, false, true)] = PSymbol(s011, [-e1, e1], [π / 2, 3π / 2], s)
    symbols[(false, true, true)] = PSymbol(s011, [e2, -e2], [0, π], s)
    symbols[(true, true, true)] = PSymbol(s111, [e1, e2, -e1, -e2], [3π / 2, 0, π / 2, π], s)

    return symbols
end

const constraintsymbols = _makeconstraintsymbols()

# Fixed dofs of a node, one entry per dof, e.g. (true, false)
const BoolTuple = Tuple{Vararg{Bool}}

# Constraints of trusses (u, v) are drawn like hinged nodes of frames
_uvφ(c::NTuple{2,Bool}) = (c..., false)
_uvφ(c::BoolTuple) = c

"""
    constraintsymbol(n)

Node symbol provider for `mplot`, the symbol of the fixed dofs `data(n, :fixed)`
or `nothing`. Register with `setdata!(m, :nodesymbol, constraintsymbol)`.
"""
function constraintsymbol(n)
    c = data(n, :fixed)
    c isa BoolTuple || return nothing
    return get(constraintsymbols, _uvφ(c), nothing)
end
