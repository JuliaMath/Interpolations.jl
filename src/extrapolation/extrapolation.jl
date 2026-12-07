struct Extrapolation{T,N,ITPT,IT,ET} <: AbstractExtrapolation{T,N,ITPT,IT}
    itp::ITPT
    et::ET
end

function Base.:(==)(o1::Extrapolation, o2::Extrapolation)
    o1.et == o2.et &&
    o1.itp == o2.itp
end

Base.parent(A::Extrapolation) = A.itp
itpflag(etp::Extrapolation) = itpflag(etp.itp)

# DimSpec{Flag} is not enough for extrapolation dispatch, since we allow nested tuples
# However, no tuples should be nested deeper than this; the first level is for different
# schemes in different dimensions, and the second level is for different schemes in
# different directions.
const ExtrapDimSpec = Union{BoundaryCondition,Tuple{Vararg{Union{BoundaryCondition,NTuple{2,BoundaryCondition}}}}}

etptype(::Extrapolation{T,N,ITPT,IT,ET}) where {T,N,ITPT,IT,ET} = ET
etpflag(etp::Extrapolation{T,N,ITPT,IT,ET}) where {T,N,ITPT,IT,ET} = etp.et

BoundsCheckStyle(etp::AbstractExtrapolation) = CheckWillPass()

lbounds(etp::AbstractExtrapolation) = lbounds(parent(etp))
ubounds(etp::AbstractExtrapolation) = ubounds(parent(etp))

"""
`extrapolate(itp, scheme)` adds extrapolation behavior to an interpolation
object, according to the provided scheme.

The scheme can take any of these values:

* `Throw` - throws a BoundsError for out-of-bounds indices
* `Flat` - for constant extrapolation, taking the closest in-bounds value
* `Line` - linear extrapolation (requires the wrapped interpolation's gradient;
  evaluating gradients along an extrapolated edge can also require its Hessian)
* `Reflect` - reflecting extrapolation (indices must support `mod`)
* `Periodic` - periodic extrapolation (indices must support `mod`)

You can also combine schemes in tuples. For example, the scheme `(Line(), Flat())`
will use linear extrapolation in the first dimension, and constant in the second.

Finally, you can specify different extrapolation behavior in different direction.
`((Line(),Flat()), Flat())` will extrapolate linearly in the first dimension if
the index is too small, but use constant etrapolation if it is too large, and
always use constant extrapolation in the second dimension.
"""
extrapolate(itp::AbstractInterpolation{T,N,IT}, et::ET) where {T,N,IT,ET<:ExtrapDimSpec} =
    Extrapolation{T,N,typeof(itp),IT,ET}(itp, et)

count_interp_dims(::Type{<:Extrapolation{T,N,ITPT}}, n) where {T,N,ITPT} = count_interp_dims(ITPT, n)

@propagate_inbounds function (etp::Extrapolation{T,N})(x::Vararg{Number,N}) where {T,N}
    itp = parent(etp)
    eflag = etpflag(etp)
    xs = inbounds_position(eflag, bounds(itp), x, etp, x)
    itpval = @inbounds(itp(xs...))
    ((xs == x) & allisreal(x)) && return itpval
    g = @inbounds gradient(itp, xs...)
    skipni = Base.Fix1(skip_flagged_nointerp, itp)
    extrapolate_value(skipni(tcollect(etpflag, etp)), skipni(x), skipni(xs), Tuple(g), itpval)
end
@inline function (etp::Extrapolation{T,N})(x::Vararg{Union{Number,AbstractVector},N}) where {T,N}
    # The eltype of the args may change the return type
    Tret = promote_type(T, eltype.(x)...)
    # Only allow concrete return types
    Tret = isconcretetype(Tret) ? Tret : T
    ret = zeros(Tret, shape(x...))
    for (i, y) in zip(eachindex(ret), Iterators.product(x...))
        ret[i] = etp(y...)
    end
    return ret
end

@inline function gradient(etp::AbstractExtrapolation{T,N}, x::Vararg{Number,N}) where {T,N}
    itp = parent(etp)
    if checkbounds(Bool, itp, x...)
        gradient(itp, x...)
    else
        eflag = tcollect(etpflag, etp)
        xs = inbounds_position(eflag, bounds(itp), x, etp, x)
        g = @inbounds gradient(itp, xs...)
        skipni = Base.Fix1(skip_flagged_nointerp, itp)
        flags, coords, mapped = skipni(eflag), skipni(x), skipni(xs)
        slopes = SVector(map(mapped_slope, flags, skipni(bounds(itp)), coords))
        offsets = SVector(map(line_offset, flags, coords, mapped))
        # The extrapolated value is f(xs) + sum(offsets .* gradient(f, xs)).
        # A linear extension also changes the gradient along the boundary.
        direct = ifelse.(iszero.(offsets), slopes, 1) .* g
        if any(!iszero, offsets) && any(!iszero, slopes)
            h = @inbounds hessian(itp, xs...)
            return direct + slopes .* (h * offsets)
        end
        return direct
    end
end

@inline function hessian(etp::AbstractExtrapolation{T,N}, x::Vararg{Number,N}) where {T,N}
    itp = parent(etp)
    if checkbounds(Bool, itp, x...)
        hessian(itp, x...)
    else
        error("extrapolation of hessian not yet implemented")
        # # copied from gradient above, with obvious modifications
        # # but final part is missing
        # eflag = tcollect(etpflag, etp)
        # xs = inbounds_position(eflag, bounds(itp), x, etp, x)
        # h = @inbounds hessian(itp, xs...)
        # skipni = t->skip_flagged_nointerp(itp, t)
        # # not sure if it should be just h here instead of Tuple(h)
        # # extrapolate_hessian needs to be written
        # # SVector is likely also wrong here
        # SVector(extrapolate_hessian.(skipni(eflag), skipni(x), skipni(xs), Tuple(h)))
    end
end

checkbounds(::Bool, ::AbstractExtrapolation, I...) = true

# The last two arguments are just for error-reporting
function inbounds_position(eflag, bounds, x, etp, xN)
    item = inbounds_index(getfirst(eflag), bounds[1], x[1], etp, xN)
    (item, inbounds_position(getrest(eflag), Base.tail(bounds), Base.tail(x), etp, xN)...)
end
inbounds_position(::Any, ::Tuple{}, ::Tuple{}, etp, xN) = ()

# By default, convert all calls to 2-sided calls
inbounds_index(flag::Flag, bounds, x, etp, xN) = inbounds_index((flag, flag), bounds, x, etp, xN)
# But some one-sided calls can be handled more efficiently that way
function inbounds_index(::Throw, (l,u), x, etp, xN)
    @boundscheck(l <= x <= u || Base.throw_boundserror(etp, xN))
    x
end
inbounds_index(::Periodic, (l,u), x, etp, xN) = periodic(x, l, u)
inbounds_index(::Reflect, (l,u), x, etp, xN) = reflect(x, l, u)

# Left-then-right implementations
function inbounds_index((flagl,flagu)::Tuple{Throw,Flag}, (l,u), x, etp, xN)
    @boundscheck(l <= x || Base.throw_boundserror(etp, xN))
    inbounds_index((nothing,flagu), (l,u), x, etp, xN)
end
function inbounds_index((flagl,flagu)::Tuple{Nothing,Throw}, (l,u), x, etp, xN)
    @boundscheck(x <= u || Base.throw_boundserror(etp, xN))
    x
end

function inbounds_index((flagl,flagu)::Tuple{Union{Flat,Line},Flag}, (l,u), x, etp, xN)
    inbounds_index((nothing,flagu), (l,u), maxp(l,x), etp, xN)
end
function inbounds_index((flagl,flagu)::Tuple{Nothing,Union{Flat,Line}}, (l,u), x, etp, xN)
    minp(x,u)
end

function inbounds_index((flagl,flagu)::Tuple{Periodic,Flag}, (l,u), x, etp, xN)
    inbounds_index((nothing,flagu), (l,u), periodic(x, l, u), etp, xN)
end
function inbounds_index((flagl,flagu)::Tuple{Nothing,Periodic}, (l,u), x, etp, xN)
    periodic(x, l, u)
end

function inbounds_index((flagl,flagu)::Tuple{Reflect,Flag}, (l,u), x, etp, xN)
    inbounds_index((nothing,flagu), (l,u), reflect(x, l, u), etp, xN)
end
function inbounds_index((flagl,flagu)::Tuple{Nothing,Reflect}, (l,u), x, etp, xN)
    reflect(x, l, u)
end

minp(a::T, b::T) where T = min(a, b)
minp(a, b) = min(promote(a, b)...)
maxp(a::T, b::T) where T = max(a, b)
maxp(a, b) = max(promote(a, b)...)

function reflect(y, l, u)
    yr = mod(y - l, 2(u-l)) + l
    return ifelse(yr > u, 2u-yr, yr)
end

periodic(y, l, u) = mod(y-l, u-l) + l


@inline function extrapolate_value(eflag, x, xs, g, val)
    val = extrapolate_axis(getfirst(eflag), x[1], xs[1], g[1], val)
    extrapolate_value(getrest(eflag), Base.tail(x), Base.tail(xs), Base.tail(g), val)
end
extrapolate_value(::Any, ::Tuple{}, ::Tuple{}, ::Tuple{}, val) = val

extrapolate_axis(::Flag, x, xs, g, val) = val
extrapolate_axis(::Line, x, xs, g, val) = val + (x-xs)*g

extrapolate_axis((flagl,flagu)::Tuple{Flag,Flag}, x, xs, g, val) =
    extrapolate_axis((nothing,flagu), x, xs, g, val)
extrapolate_axis((flagl,flagu)::Tuple{Nothing,Flag}, x, xs, g, val) = val

extrapolate_axis((flagl,flagu)::Tuple{Line, Flag}, x, xs, g, val) =
    extrapolate_axis((nothing,flagu), x, xs, g, ifelse(x < xs, val + (x-xs)*g, val))
extrapolate_axis((flagl,flagu)::Tuple{Nothing, Line}, x, xs, g, val) =
    ifelse(x > xs, val + (x-xs)*g, val)

line_offset(flag, x, xs) = extrapolate_axis(flag, x, xs, true, zero(x - xs))

mapped_slope(::Flag, bounds, x) = 1
mapped_slope(::Union{Flat,Line}, (l, u), x) = Int(l <= x <= u)
mapped_slope(::Reflect, (l, u), x) = ifelse(mod(x-l, 2(u-l)) > u-l, -1, 1)
function mapped_slope((lower, upper)::Tuple{Flag,Flag}, bounds, x)
    # inbounds_index applies the lower rule first. A periodic or reflected
    # lower rule already maps either side of the interval back into bounds.
    flag = lower isa Union{Reflect,Periodic} || x < first(bounds) ? lower : upper
    mapped_slope(flag, bounds, x)
end

include("filled.jl")
