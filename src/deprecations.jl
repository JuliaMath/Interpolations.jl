# Removed with 0.16, indexing via non-integers
# Only real-valued coordinates are errors. Every other index (integers, integer
# vectors, `CartesianIndex` and vectors of them, logical masks, ...) is passed on to
# the `AbstractArray` method, which accepts or rejects it as it always has.
# The error replaces a `StackOverflowError` (#630), which was caused by
# `Base.to_index(::AbstractInterpolation, ::Number) = x`.
_check_integer_index(::Any) = nothing
_check_integer_index(::Integer) = nothing
_check_integer_index(::Number) = _noninteger_index_error()
_check_integer_index(::AbstractVector{<:Integer}) = nothing
_check_integer_index(::AbstractVector{<:Number}) = _noninteger_index_error()

_noninteger_index_error() =
    error("Indexing an AbstractInterpolation by non-integers is no longer supported in Interpolations.jl since v0.16. Use the function calling interface instead: `itp(i...)`.")

# Any number of indices, not only N: Base's fallback for trailing indices (e.g.
# `itp[2.5, 1]` on a 1-D interpolation) calls back into getindex with the same
# arity, so restricting to N indices left that case recursing (#630).
function getindex(itp::AbstractInterpolation{T,N}, i::Vararg{ExpandedIndexTypes}) where {T,N}
    foreach(_check_integer_index, i)
    return invoke(getindex, Tuple{AbstractArray{T,N}, Vararg{Any}}, itp, i...)
end

for T in (:Throw, :Flat, :Line, :Free, :Periodic, :Reflect, :InPlace, :InPlaceQ)
    @eval begin
        # Support changing the gridtype for an instance
        (::$T)(gt::GridType) = $T(gt)
        $T{GT}() where GT<:GridType = $T(GT())
    end
end

@deprecate interpolate(A::AbstractArray, ::NoInterp, ::GridType) interpolate(A, NoInterp())
function interpolate(::Type{TWeights}, ::Type{TC}, A, it::IT, gt::GT) where {TWeights,TC,IT<:DimSpec{BSpline},GT<:DimSpec{GridType}}
    bcs = create_bcs(it, gt)
    Base.depwarn("interpolate($TWeights, $TC, A, $it, $gt) is deprecated, use interpolate($TWeights, $TC, A, $bcs)", :interpolate)
    interpolate(TWeights, TC, A, bcs)
end
function interpolate(A::AbstractArray, it::IT, gt::GT) where {IT<:DimSpec{BSpline},GT<:DimSpec{GridType}}
    bcs = create_bcs(it, gt)
    Base.depwarn("interpolate(A, $it, $gt) is deprecated, use interpolate(A, $bcs)", :interpolate)
    interpolate(A, bcs)
end

function interpolate!(::Type{TWeights}, A, it::IT, gt::GT) where {TWeights,IT<:DimSpec{BSpline},GT<:DimSpec{GridType}}
    bcs = create_bcs(it, gt)
    Base.depwarn("interpolate!($TWeights, A, $it, $gt) is deprecated, use interpolate!($TWeights, A, $bcs)", :interpolate)
    interpolate!(TWeights, A, bcs)
end
function interpolate!(A, it::IT, gt::GT) where {IT<:DimSpec{BSpline},GT<:DimSpec{GridType}}
    bcs = create_bcs(it, gt)
    Base.depwarn("interpolate!(A, $it, $gt) is deprecated, use interpolate!(A, $bcs)", :interpolate)
    interpolate!(A, bcs)
end

# extrapolate(A, Linear()) should probably have been extrapolate(A, Line())
# (Line<:BoundaryCondition but Linear<:Degree)
# @deprecate extrapolate(itp::AbstractInterpolation{T,N,IT}, ::Linear) where {T,N,IT} extrapolate(itp, Line())

const OldExtrapDimSpec = Union{Flag,Tuple{Vararg{Union{Flag,NTuple{2,Flag}}}}}
function extrapolate(itp::AbstractInterpolation{T,N,IT}, etpflag::OldExtrapDimSpec) where {T,N,IT}
    replacement = replace_linear_line(etpflag)
    io = IOBuffer()
    show(io, etpflag)
    etpstring = String(take!(io))
    show(io, replacement)
    repstring = String(take!(io))
    Base.depwarn("extrapolate(itp, $etpstring) is deprecated, use extrapolate(itp, $repstring) instead", :extrapolate)
    extrapolate(itp, replacement)
end

create_bcs(it::BSpline, gt::GridType) = BSpline(create_bcs(degree(it), gt))
create_bcs(it::NoInterp, gt::GridType) = it
create_bcs(it::Constant, gt::GridType) = it
create_bcs(it::Linear, gt::GridType) = it
create_bcs(it::Quadratic, gt::GridType) = it(gt)
create_bcs(it::Cubic, gt::GridType) = it(gt)
create_bcs(it::Tuple, gt::Tuple) = map((i,g)->i(g), it, gt)
create_bcs(it::Tuple, gt::GridType) = map(t->create_bcs(t, gt), it)
create_bcs(it::Flag, gt::Tuple) = map(t->it(t), gt)

replace_linear_line(::Linear) = Line()
replace_linear_line(bc::BoundaryCondition) = bc
replace_linear_line(etpflag::Tuple) = replace_linear_line.(etpflag)

# Old convenience constructors
@deprecate LinearInterpolation(args...; kwargs...) linear_interpolation(args...; kwargs...)
@deprecate ConstantInterpolation(args...; kwargs...) constant_interpolation(args...; kwargs...)
@deprecate CubicSplineInterpolation(args...; kwargs...) cubic_spline_interpolation(args...; kwargs...)
