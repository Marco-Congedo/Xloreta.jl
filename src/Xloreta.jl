# Model Driven and Data Driven weighted minimum norm, sLORETA and eLORETA
# vector type inverse solutions for EEG
# Feb 2026 (First version Nov 2019)
# Copyright Marco Congedo, CNRS, University Grenoble Alpes.

module Xloreta

using LinearAlgebra, Statistics

const HermitianVector = Vector{Hermitian} # declared here for not using PosDefManifold.jl

export
    centeringMatrix, ℌ,
    cd2sm,
    cov2voxcov,
    cov2cd,
    psfLocError,
    psfErrors,
    minNorm,
    sLORETA,
    eLORETA


# centering matrix (H) of dimension Ne x Ne (common average reference operator).
# given a vector of data x or a leadfield k, H*x and H*k are centered.
# The result can also be found as [i==j ? 1.0-(1/Ne) : -1/Ne for i = 1:Ne, j = 1:Ne]
centeringMatrix(Ne::Int) = I-1/Ne*(ones(Ne)*ones(Ne)')
ℌ=centeringMatrix # alias for function centeringMatrix


# 'current density to squared magnitude'
# return the current density squared magnitude vector (x²+y²+z²) given a current vector
# holding a number of elements multiple of 3, the successive triplets x,y,z, one for each voxel.
function cd2sm(c::AbstractVector{R}) where {R<:Real}
    n = length(c)
    n % 3 != 0 && throw(ArgumentError("Xloreta.jl, function `cd2sm`: the length of the input vector is not a multiple of 3."))

    m = reshape(c, 3, :)
    return vec(sum(abs2, m; dims=1))
end

# As above, but given an input matrix with 3*voxels rows and an arbitrary number of columns (e.g., time samples).
# The same operation is repeated for all columns of the input matrix.
# Return a matrix of dimension voxels x #columns
function cd2sm(V::AbstractMatrix{R}) where {R<:Real}
    n, ncols = size(V)
    n % 3 != 0 && throw(ArgumentError("Xloreta.jl, function `cd2sm`: the number of rows of the input matrix is not a multiple of 3."))

    voxels = n ÷ 3
    M = reshape(V, 3, voxels, ncols)                 # zero-copy 3-D view
    return dropdims(sum(abs2, M; dims = 1); dims = 1) # 1×nvox×ncols → nvox×ncols, no copy
end


# Given the (nvoxels*3 x n) transfer matrix T and a nxn covariance matrix or cospectral matrix (real),
# return the nvoxels-vector holding the 3x3 covariance matrices in the source space.
function cov2voxcov(T::AbstractMatrix{R}, C::Union{Symmetric{R}, Hermitian{R}}) where {R<:Real}

    n = size(T, 2)
    m = size(T, 1)

    m % 3 == 0 || throw(ArgumentError("Xloreta.jl, cov2voxcov function: The number of rows of T must be a multiple of 3."))

    size(C) == (n, n) || throw(DimensionMismatch("Xloreta.jl, cov2voxcov function: Incompatible dimensions of T and C."))

    vox = m ÷ 3
    TC = T * C                              # one big GEMM: rows 3i-2:3i of TC are Ti*C

    result = HermitianVector(undef, vox)    # Vector{Hermitian}

    @inbounds for i in 1:vox
        r   = 3i-2:3i
        TiC = @view TC[r, :]
        Ti  = @view T[r, :]
        Si  = Matrix{R}(undef, 3, 3)
        mul!(Si, TiC, Ti')                  # Si = Ti*C*Ti', no 3×n temporary
        result[i] = Hermitian(Si, :U)       # wraps Si without copying
    end

    return result
end

# given a 3*voxels x n transfer matrix T and a covariance or co-spectral matrix (real),
# compute the vector in the diagonal of T * C* T'.
# This is the current density vector given a covariance or co-spectral matrix.
function cov2cd(T::AbstractMatrix{R}, C::Union{Hermitian{R}, Symmetric{R}}) where {R<:Real}

    m, n = size(T)
    size(C) == (n, n) || throw(DimensionMismatch("Xloreta.jl, function cov2cd: incompatible dimensions of T and C."))

    TC = T * C
    result = zeros(R, m)

    @inbounds for j in 1:n
        @simd for i in 1:m
            result[i] += TC[i, j] * T[i, j]
        end
    end

    return result
end

#J = hcat(( tr.(sourceCovs(T, real(𝐂.y[f]))) for f = 1:f2b(40, sr, sr))...)


# 'point spread function Localization Error'
# return the number of localization errors obtained by point spread functions
# given a leadfield matrix `K` and a corresponding transformation matrix `T`.
# For each column of the leadfield
psfLocError(K::AbstractMatrix{R}, T::AbstractMatrix{R}) where R<:Real =
    sum(findmax(cd2sm(T*K[:, i]))[2]≠(i-1)÷3+1 for i = 1:size(K, 2))

# 'point spread function Errors'
# return the 3-tuple of vectors holding errors obtained at each voxel and
# each component (x, y, z)
# 1) Localization errors (bool)
#           true if the maximum cd is not located in the test location.
# 2) Spread errors (Float)
#           log(sum of cd everywhere/cd in the test location)
# 3) Equalization errors (Float)
#           uncorrected variance of the cd across all locations
function psfErrors(K::AbstractMatrix{R}, T::AbstractMatrix{R}) where R<:Real
    Nv✖3 = size(K, 2)
    loc=Vector{Bool}(undef, Nv✖3)
    spr=Vector{Float64}(undef, Nv✖3)
    equ=Vector{Float64}(undef, Nv✖3)

    for i=1:Nv✖3
        c=cd2sm(T*K[:, i])
        loc[i]=findmax(c)[2]≠(i-1)÷3+1
        spr[i]=log(sum(c)/c[(i-1)÷3+1])
        equ[i]=var(c, corrected=false)
    end

    return loc, spr, equ
end

# Given a Ne x Nv✖3 leadfield matrix, where Ne is the number of electrodes
# and Nv✖3 the number of voxels times 3 (the x, y, z source components)
# return the minimum norm regularized transfer matrix with regularization `α`.
# if `C` is `:modelDriven` (default), compute the model driven solution,
# otherwise `C` must be the data covariance matrix and in this case compute the
# data-driven solution.
# if optional keyword argument `W` is a vector of Nv✖3 non-negative weights
# compute the weighted min norm regularized solution. In this case `C` must be
# equal to `:modelDriven` (default), as a weighted data-driven solution is not
# defined.
# NB if passed as a matrix, `C` must be non-singular. No check is performed.
# NB the columns of the leadfield matrix must be centered (common average ref.)
function minNorm(K::AbstractMatrix{R},
                 α::Real=0.,
                 C::Union{Symbol, Symmetric{R}, Hermitian{R}}=:modelDriven;
                 W::Union{AbstractVector{R}, Nothing}=nothing) where R<:Real

    Ne, Nv✖3 = size(K)
    if W isa Vector{R}
        if length(W)≠Nv✖3
        @warn "function Loreta.minimunNorm: the length of weight vector `W` is different from the number of columns of leadfield matrix k" length(W) size(K, 2)
        return
        end

        if α<=0.
        @warn "function Loreta.minimunNorm: a weighted minimum norm solution can be obtained only for `α` positive" α
        return
        end

        if !(C isa Symbol)
        @warn "function Loreta.minimunNorm: cannot apply weight to a data-driven solution. Weights will be ignored"
        W=nothing
        end
    end

    if W isa Vector{R}
        w=inv.(W)
        return α<=0. ? (w.*K') / Symmetric(K*(w.*K')) : (w.*K') / Symmetric(K*(w.*K')+α*ℌ(Ne))
    else
        return α<=0. ? (C==:modelDriven ? pinv(K) : K' / C) : # K'*inv(C) = K' / C
                    (C==:modelDriven ? K' / (K*K'+α*ℌ(Ne)) : K' / (C+α*ℌ(Ne)))
    end
end



# Given a Ne x Nv✖3 leadfield matrix, where Ne is the number of electrodes
# and Nv✖3 the number of voxels times 3 (the x, y, z source components)
# return the sLORETA regularized transfer matrix with regularization `α`.
# if `C` is `:modelDriven` (default), compute the model driven solution,
# otherwise `C` must be the data covariance matrix and in this case compute the
# data-driven solution (similar to the linearly constrained min var beamformer).
# NB if passed as a matrix, `C` must be non-singular. No check is performed.
# NB the columns of the leadfield matrix must be centered (common average ref.)
function sLORETA(K::AbstractMatrix{R},
                 α::Real=0.,
                 C::Union{Symbol, Symmetric{R}, Hermitian{R}}=:modelDriven) where R<:Real
    (Ne, Nv✖3), Nv = size(K), size(K, 2)÷3
    T = Matrix{eltype(K)}(undef, Nv✖3, Ne) # allocate memory for the output

    α<=0. ? (C==:modelDriven ? Z = pinv(Symmetric(K*K')) : Z = pinv(C)) :
            (C==:modelDriven ? Z = pinv(Symmetric(K*K'+α*ℌ(Ne))) : Z = pinv(Symmetric(C+α*ℌ(Ne))))
    @inbounds for v = 1:Nv
        L = K[:, (v-1)*3+1:v*3]
        T[(v-1)*3+1:v*3, :] = (√pinv(L'*Z*L)) * (L'*Z)
    end

    return T
end


# Given a Ne x Nv✖3 leadfield matrix, where Ne is the number of electrodes
# and Nv✖3 the number of voxels times 3 (the x, y, z source components)
# return the eLORETA regularized transfer matrix with regularization `α`.
# if `C` is `:modelDriven` (default), compute the model driven solution,
# otherwise `C` must be the data covariance matrix and in this case compute the
# data-driven solution..
# The model-driven solution is iterative; the convergence at each iteration
# is printed unless optional keyword argument `verbose` is set to false.
# `tol` is the tolerance for establishing convergence; it defaults to
# the square root of `Base.eps` of the nearest type of the elements of `K`.
# This corresponds to requiring the average norm of the difference between
# the 3x3 diagonal blocks of the weight matrix in two successive iterations
# to vanish for about half the significant digits.
# NB if passed as a matrix, `C` must be non-singular. No check is performed.
# NB the columns of the leadfield matrix must be centered (common average ref.)
function eLORETA(K::AbstractMatrix{R},
                 α::Real=0.,
                 C::Union{Symbol, Symmetric{R}, Hermitian{R}}=:modelDriven,
                 tol::Real=0.;
                 verbose=true) where R<:Real

    KWKt(Nv::Int, 𝗞::Vector{Matrix}, 𝗪::Vector{Matrix}) =
        sum(𝗞[v]*𝗪[v]*𝗞[v]' for v=1:Nv)

    # get variables, memory and split leadfield in the leadfield for each voxel
    (Ne, Nv✖3), Nv = size(K), size(K, 2)÷3
    𝗪 = Vector{Matrix}(undef, Nv);
    💡, 𝗞 = similar(𝗪), similar(𝗪)
    for v=1:Nv 
        @inbounds 𝗞[v]=K[:, (v-1)*3+1:v*3] 
    end
    T = Matrix{R}(undef, Nv✖3, Ne) # allocate memory for the output

    if C==:modelDriven
        # initialization for iterations
        for v = 1:Nv 
            @inbounds 𝗪[v] = Matrix{R}(I, 3, 3) 
        end
        iter=1
        maxiter=300
        tol==0 ? tolerance = √eps(real(R)) : tolerance = tol

        # iterations
        while true
        Y=(α<=0. ? pinv(Symmetric(KWKt(Nv, 𝗞, 𝗪))) : pinv(Symmetric(KWKt(Nv, 𝗞, 𝗪)+α*ℌ(Ne))))
        for v = 1:Nv 
            @inbounds 💡[v] = (√pinv(Symmetric(𝗞[v]'*Y*𝗞[v])))
        end
        conv=sum(norm(𝗪[v]-💡[v])/Nv for v=1:Nv)
        verbose && println("iteration: ", iter, "; convergence: ", conv)
            (overRun = iter == maxiter) && @warn "function LORETA.eLORETA reached the max number of iterations before convergence:", iter
            (converged = conv <= tolerance) || overRun==true ? break :
            for v = 1:Nv 
                @inbounds 𝗪[v]=💡[v] 
            end
            iter += 1
        end # while

    else
        # compute the 3x3 blocks of the weight matrix
        α<=0. ? Z=pinv(C) : Z = pinv(Symmetric(C+α*ℌ(Ne)))
        for v = 1:Nv 
            @inbounds 𝗪[v] = (√pinv(Symmetric(𝗞[v]'*Z*𝗞[v]))) 
        end
    end

    # compute weighted min norm solution with 3x3 block of of the weight matrix
    Y=(α<=0. ? pinv(Symmetric(KWKt(Nv, 𝗞, 𝗪))) : pinv(Symmetric(KWKt(Nv, 𝗞, 𝗪)+α*ℌ(Ne))))
    for v = 1:Nv 
        @inbounds T[(v-1)*3+1:v*3, :] = (𝗪[v]*𝗞[v]')*Y 
    end
    return T
end

end # module