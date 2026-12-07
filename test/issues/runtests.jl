using Interpolations, Test, ForwardDiff

@testset "Issues" begin
    @testset "issue 34" begin
        A = rand(1:20, 100, 100)

        # In #34, this incantation throws
        itp = interpolate(A, BSpline(Quadratic(Flat(OnCell()))))
        # Sanity check that not only don't throw, but actually interpolate
        for i in 1:size(A,1), j in 1:size(A,2)
            @test itp[i,j] ≈ A[i,j]
        end
    end

    @testset "issue 129" begin
        xy = [3z+2y for z in range(0.0,stop=1,length=10),y in 0:0.2:1]
        itp = interpolate((1:10,1:6),xy,(Gridded(Linear()),NoInterp()))
        @test itp(3.3,1:6) == [itp(3.3,i) for i = 1:6]
        sitp = scale(itp ,range(0.0,stop=1.0,length=10),1:6)
        @test sitp(0.8,1:6) == [sitp(0.8,i) for i = 1:6]
    end

    @testset "issue 151" begin
        V = zeros(10,10,10,10)
        interpV = interpolate(V, BSpline(Cubic(Line(OnGrid()))))
        @test ndims(interpV) == 4
    end

    @testset "issue 158" begin
        A_x = 1.:2.:40.
        A = [log(x) for x in A_x]
        itp = interpolate(A, BSpline(Cubic(Line(OnGrid()))))
        sitp = scale(itp, A_x)
        @test_throws BoundsError sitp(42.0)
        @test_throws BoundsError sitp([3.0,42.0])
    end

    @testset "issue 165" begin
        V0 = Array{Float64, 2}(undef, 5, 6)
        yGrid = range(-1.0,stop= 1.0,length= 5)
        bGrid = range(2.0, stop=3.0, length=6)
        iV = scale(interpolate(V0, BSpline(Cubic(Line(OnCell())))), yGrid, bGrid)
        @test iV isa Interpolations.AbstractInterpolation
    end

    @testset "issue 191" begin
        function eff(p, thing)
            out = p[1] *  p[2]
            return out
        end
        function GradientWrapper(func, p, thing)
            f(x) = func(x, thing)
            return ForwardDiff.gradient(f,p)
        end
        io = IOBuffer()
        println(io, "Start.")
        n = 40
        z = [i * j for i in 1:n, j in 1:n]
        itp = interpolate(z, BSpline(Cubic(Natural(OnGrid()))))
        p = [5.0, 6.0]
        test = [itp, itp]
        println(io, "Using type $(typeof(test))")
        println(io, "Calling the derivative directly:")
        f(x) = eff(x,test)
        println(io, ForwardDiff.gradient(f, p))
        println(io, "Calling the wrapper:")
        println(io, GradientWrapper(eff, p, test))
        test = Array{Any}(undef, 2)
        test[1] = itp
        test[2] = itp
        println(io, "Using type $(typeof(test))")
        println(io, "Calling the derivative directly:")
        g(x) = eff(x, test)
        println(io, ForwardDiff.gradient(g, p))
        println(io, "Calling the wrapper:")
        println(io, GradientWrapper(eff, p, test))
        test = Array{AbstractInterpolation}(undef, 2)
        test[1] = itp
        test[2] = itp
        println(io, "Using type $(typeof(test))")
        println(io, "Calling the derivative directly:")
        h(x) = eff(x, test)
        println(io, ForwardDiff.gradient(h, p))
        println(io, "Calling the wrapper -- this fails:")
        println(io, GradientWrapper(eff, p, test))
        println(io, "Done.")
        str = String(take!(io))
        @test endswith(str, "Done.\n")
    end

    @testset "issue 200" begin
        grid = range(0, stop=2.0, length=10)
        vals = [-exp(-x) for x in grid]
        itp = interpolate(vals, BSpline(Cubic(Line(OnGrid()))))
        sitp = scale(itp, grid)
        s = sitp(0.0)
        @test sitp([0.0, 0.0]) == [s, s]
    end

    @testset "issue 202" begin
        xs = 1:10
        itp = scale(interpolate(zeros(10), BSpline(Cubic(Periodic(OnGrid())))), xs)
        extp = extrapolate(itp, Periodic())
        @test Interpolations.gradient(extp, 2.) == [0.0]
        @test_throws ErrorException Interpolations.gradient(extp, 2.0, 2.0)

        # The issue title says 3d, so let's try a 3d case
        A = (0.2.*(1:3)) .* (0.3.*(1:3))' .* reshape(0.4.*(1:3), 1, 1, 3)
        itp = interpolate(A, BSpline(Linear()))
        etp = extrapolate(itp, Line())
        @test Interpolations.gradient(etp, 2, 2, 2) ≈ [0.2*0.6*0.8, 0.4*0.3*0.8, 0.4*0.6*0.4]
        @test Interpolations.gradient(etp, 10, 2, 2) ≈ [0.2*0.6*0.8, 2.0*0.3*0.8, 2.0*0.6*0.4]
        @test Interpolations.gradient(etp, 2, 10, 2) ≈ [0.2*3.0*0.8, 0.4*0.3*0.8, 0.4*3.0*0.4]
        @test Interpolations.gradient(etp, 2, 2, 10) ≈ [0.2*0.6*4.0, 0.4*0.3*4.0, 0.4*0.6*0.4]
    end

    @testset "issue 213" begin
        function build_itp()
            A_x = 1.0:2.0:40.0
            A = A_x.^2
            knots = (A_x,)
            interpolate(knots, A, Gridded(Linear()))
        end
        function itp_test(x::AbstractVector)
            itp = build_itp()
            return itp(x...)
        end

        j = ForwardDiff.gradient(itp_test, [2.0])
        @test j ≈ Interpolations.gradient(build_itp(), 2.0)
    end

    @testset "issue 335" begin
        function build_itp()
            A_x = 1:5
            A = A_x
            knots = (A_x,)
            linear_interpolation(knots, A, extrapolation_bc=Line())
        end
        function itp_test(x::AbstractVector)
            itp = build_itp()
            return itp(x...)
        end

        @test ForwardDiff.gradient(itp_test, [1.0]) ≈ Interpolations.gradient(build_itp(), 1.0)
        @test ForwardDiff.gradient(itp_test, [5.0]) ≈ Interpolations.gradient(build_itp(), 5.0)
    end
    @testset "issue 430" begin
        mat1 = rand(Float64, 64, 64)
        itp = linear_interpolation((1:64, 1:64,), mat1)
        function itp_test(x::AbstractVector)
            return itp(x...)
        end
        @test ForwardDiff.gradient(itp_test, [1.0, 1.0]) ≈ Interpolations.gradient(itp, 1.0, 1.0)
        @test ForwardDiff.gradient(itp_test, [3.0, 2.0]) ≈ Interpolations.gradient(itp, 3.0, 2.0)
    end
    @testset "issue 469" begin
        # We have different inference result on different version.
        max_dim = isdefined(Base, :Any32) ? 7 : 5
        for dims in 3:max_dim
            A = zeros(Float64, ntuple(_ -> 5, dims))
            itp = interpolate(A, BSpline(Quadratic(Reflect(OnCell()))))
            @test (@inferred Interpolations.hessian(itp, ntuple(_ -> 1.0, dims)...)) == zeros(dims,dims)
        end
        @test Interpolations.symsize(Val(36)) == 8
        @test Interpolations.symsize(Val(45)) == 9
        @test_throws ErrorException Interpolations.symsize(Val(2))
        @test_throws ErrorException Interpolations.symsize(Val(33))
    end
    @testset "issue 675: primal bounds for gridded gradient and hessian" begin
        xs, ys = [1.0, 2.0, 4.0], [1.0, 3.0, 4.0]
        A = [1.0 2.0 3.0; 4.0 5.0 6.0; 7.0 8.0 10.0]
        itp = interpolate((xs, ys), A, Gridded(Linear()))
        g(v) = sum(Interpolations.gradient(itp, v...))
        h(v) = sum(Interpolations.hessian(itp, v...))
        # Corners and edges, including the upper knots that used to throw.
        for p in ([4.0, 2.0], [1.0, 4.0], [4.0, 4.0], [1.0, 1.0], [2.5, 2.0])
            @test ForwardDiff.gradient(v -> itp(v...), p) ≈ Interpolations.gradient(itp, p...)
            @test ForwardDiff.gradient(g, p) isa Vector{Float64}
            @test ForwardDiff.gradient(h, p) isa Vector{Float64}
            @test ForwardDiff.hessian(v -> itp(v...), p) ≈ Interpolations.hessian(itp, p...)
        end
        # 1-D: the derivative of the gradient at the last knot.
        itp1 = interpolate(([-3.0, -1.0, 0.0],), [1.0, 4.0, 2.0], Gridded(Linear()))
        @test ForwardDiff.derivative(x -> Interpolations.gradient(itp1, x)[1], 0.0) == 0
        @test ForwardDiff.derivative(x -> Interpolations.hessian(itp1, x)[1], 0.0) == 0
        # Coordinates just outside the knots must still throw.
        for p in ((nextfloat(4.0), 2.0), (2.0, prevfloat(1.0)))
            duals = ForwardDiff.Dual.(p, 1.0)
            @test_throws BoundsError Interpolations.gradient(itp, duals...)
            @test_throws BoundsError Interpolations.hessian(itp, duals...)
        end
    end
    @testset "issue 645: primal gridded bounds" begin
        knots = [-3.0, -1.0, 0.0]
        values = 3 .* knots .+ 7
        itp = interpolate((knots,), values, Gridded(Linear()))
        for x in (first(knots), -2.0, last(knots))
            @test itp(x) ≈ 3x + 7
            @test ForwardDiff.derivative(itp, x) ≈ 3
            @test ForwardDiff.derivative(y -> ForwardDiff.derivative(itp, y), x) ≈ 0
            for partial in (-1.0, 1.0)
                dual = ForwardDiff.Dual(x, partial)
                result = itp(dual)
                @test ForwardDiff.value(result) ≈ 3x + 7
                @test ForwardDiff.partials(result)[1] ≈ 3partial
            end
        end

        # Recursive stripping is needed when the coordinate is a nested Dual.
        for x in (first(knots), last(knots))
            nested = ForwardDiff.Dual(ForwardDiff.Dual(x, 1.0), ForwardDiff.Dual(1.0, 0.0))
            result = itp(nested)
            @test ForwardDiff.value(ForwardDiff.value(result)) ≈ 3x + 7
            @test ForwardDiff.value(ForwardDiff.partials(result)[1]) ≈ 3
            @test ForwardDiff.partials(ForwardDiff.value(result))[1] ≈ 3
        end

        for x in (prevfloat(first(knots)), nextfloat(last(knots)))
            for partial in (-1.0, 0.0, 1.0)
                dual = ForwardDiff.Dual(x, partial)
                failure = try
                    itp(dual)
                    nothing
                catch exception
                    exception
                end
                @test failure isa BoundsError
                @test failure.a === itp
                @test failure.i === (dual,)
            end
        end

        # The reported Flat wrapper must not fail with forced bounds checking.
        # Its endpoint derivative convention is left to the existing wrapper.
        flat = linear_interpolation(knots, values; extrapolation_bc=Flat())
        for x in (first(knots), last(knots))
            @test flat(x) ≈ 3x + 7
            @test isfinite(ForwardDiff.derivative(flat, x))
        end
        @test ForwardDiff.derivative(flat, -2.0) ≈ 3
        @test ForwardDiff.derivative(flat, -4.0) ≈ 0
        @test ForwardDiff.derivative(flat, 1.0) ≈ 0

        second = [2.0, 5.0, 10.0]
        table = [3x - 2y + 7 for x in knots, y in second]
        surface = interpolate((knots, second), table, Gridded(Linear()))
        for point in ([-3.0, 2.0], [0.0, 10.0], [-2.0, 4.0])
            @test ForwardDiff.gradient(x -> surface(x...), point) ≈ [3.0, -2.0]
            @test ForwardDiff.hessian(x -> surface(x...), point) ≈ zeros(2, 2)
        end
    end
    @testset "issue 509" begin
        @eval struct CPUITP{T,N} <: AbstractInterpolation{T,N,NTuple{N,NoInterp}} end
        @test Broadcast.BroadcastStyle(CPUITP{Int,2}) == Broadcast.BroadcastStyle(Matrix{Int})
        # example in #509
        percentile_values = [0.0, 0.01, 0.1, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 20.0, 30.0, 40.0, 50.0, 60.0, 70.0, 80.0, 90.0, 91.0, 92.0, 93.0, 94.0, 95.0, 96.0, 97.0, 98.0, 99.0, 99.9, 99.99, 100.0]
        y = sort(randn(length(percentile_values)))
        itp_cdf = extrapolate(interpolate(y, percentile_values, SteffenMonotonicInterpolation()), Flat())
        t = -3.0:0.01:3.0
        @test itp_cdf.(t) isa Vector{Float64}
    end
    @testset "issue 630" begin
        itp = interpolate(ones(100,100), BSpline(Linear()));
        # Indexing by non-integers should not result in a StackOverflow due to `Base.to_index(::AbstractInterpolation, x::Number) = x`
        @test_throws "Indexing an AbstractInterpolation by non-integers is no longer supported" itp[2.2, 33.3]
        @test_throws "Indexing an AbstractInterpolation by non-integers is no longer supported" itp[2.2, 2.0:5.0]
        @test_throws "Indexing an AbstractInterpolation by non-integers is no longer supported" itp[2.2, 2:5]
        @test_throws "Indexing an AbstractInterpolation by non-integers is no longer supported" itp[2, 2.0:5.0]
        @test_throws "Indexing an AbstractInterpolation by non-integers is no longer supported" itp[2, 3.5]
        # Integer, integer-range, and integer-vector indexing is unaffected
        A = reshape(1.0:42.0, 6, 7)
        itp = interpolate(A, BSpline(Linear()))
        @test itp[2, 3] == A[2, 3]
        @test itp[1:2, 2:3] == A[1:2, 2:3]
        @test itp[2, [1, 3]] == A[2, [1, 3]]
        @test itp[:, 2] == A[:, 2]
        itp1 = interpolate(collect(1.0:8.0), BSpline(Linear()))
        @test itp1[2:4] == 2.0:4.0
        @test_throws "Indexing an AbstractInterpolation by non-integers is no longer supported" itp1[2.5]
        # Arrays of CartesianIndex remain valid selectors and must reach the AbstractArray fallback
        etp = extrapolate(itp1, Flat())
        @test etp[[CartesianIndex(2), CartesianIndex(3)]] == [2.0, 3.0]
        @test etp[CartesianIndex(2)] == 2.0
        @test etp[[true, false, true, false, true, false, true, false]] == [1.0, 3.0, 5.0, 7.0]
        @test itp[CartesianIndex(2, 3)] == A[2, 3]
        @test_throws "Indexing an AbstractInterpolation by non-integers is no longer supported" etp[[1.5, 2.5]]
        # Trailing indices: a number of indices different from the dimensionality
        msg = "Indexing an AbstractInterpolation by non-integers is no longer supported"
        @test_throws msg itp1[2.5, 1]
        @test_throws msg itp1[2, 1.5]
        @test_throws msg itp1[2.5, 1, 1]
        @test_throws msg etp[2.5, 1]
        @test_throws msg itp[2.5, 3.5, 1]
        @test_throws msg itp[CartesianIndex(2), 1.5]
        @test itp1[2, 1] == 2.0
        @test itp1[2, 1, 1] == 2.0
        @test itp[2, 3, 1] == A[2, 3]
        @test itp[2:3, 3, 1] == A[2:3, 3]
        @test etp[2, 1] == 2.0
    end
end
