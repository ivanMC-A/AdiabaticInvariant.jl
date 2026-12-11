module AdiabaticInvariant
export JInvariant, slabJ, evaluate, full_J, get_eval_points, deval, numN, numNt, denomD,get_FFO, J_Dinamics, get_FGC
export getJ
export legendre_coeffs,legeBase,legendreA, gInv, deriv_legendre_pol
export gTrans, gInv
using OMEinsum
using LinearAlgebra
using DifferentialEquations
using ForwardDiff
using StaticArrays
using FastGaussQuadrature

# -----------------------------------------------
# Definitions
# -----------------------------------------------

"""
    abstract type JInvariant end

        Parent type for all adiabatic invariant representations.

"""

abstract type JInvariant end

"""

    struct SlabJ <: JInvariant

        Spectral representations (coefficients) of an adiabatic invariant.
        a: Array containing Spectral coefficients.

"""

struct SlabJ <: JInvariant

    N::AbstractArray
    bd::Tuple
    ϵ::Float64
    B::Function
    coeff::AbstractArray

end

# -----------------------------------------------
# Methods
# -----------------------------------------------

function slabJ(N1::Int64,N2::Int64,N3::Int64,x1min::Float64,x1max::Float64,x2min::Float64,x2max::Float64,x3min::Float64,x3max::Float64,ϵ::Float64,B::Function)
    N = [N1, N2, N3]
    bd = tuple(x1min,x1max,x2min,x2max,x3min,x3max)
    coeff = coef_J(N,bd,ϵ,B)
    return SlabJ(N,bd,ϵ,B,coeff)
end

function slabJ(N1::Int64,N2::Int64,N3::Int64,x1min::Float64,x1max::Float64,x2min::Float64,x2max::Float64,x3min::Float64,x3max::Float64,F)
    N = [N1, N2, N3]
    bd = tuple(x1min,x1max,x2min,x2max,x3min,x3max)
    coeff = coef_J(N,bd,F)
    return SlabJ(N,bd, 0.1, F, coeff)
end

"""
# Function call

'evaluate(J::SlabJ,x::Vecotr)'

# Description

Evaluate adiabatic invariant 'J' at a point 'x'.

"""

function evaluate(J::SlabJ,x)
    G1,G2,G3 = get_inv_trans(J.bd)
    vx = fourBase(J.N[1], G1(x[1]))
    vy = conj(fourBase(J.N[2], G2(x[2])))
    vz = chebBase(J.N[3], G3(x[3]))
    return real(ein"i,ijk,j,k->"(vx,J.coeff,vy,vz)[])
end

"""
    function deval(J::SlabJ, x)

Evaluate adiavatic invariant 'J' derivatives at a point 'x'.

"""

function deval(J::SlabJ,x)
    G1,G2,G3 = get_inv_trans(J.bd)
    vx = fourBase(J.N[1], G1(x[1]))
    dvx = devFourBase(J.N[1], G1(x[1]), J.bd[1], J.bd[2])
    vy = conj(fourBase(J.N[2], G2(x[2])))
    dvy = conj(devFourBase(J.N[2], G2(x[2]), J.bd[3], J.bd[4]))
    vr = chebBase(J.N[3], G3(x[3]))
    dvr = DevChebBase(J.N[3], G3(x[3]), J.bd[5], J.bd[6])

    Jx = real(ein"ijk,i,j,k->"(J.coeff,dvx,vy,vr)[])
    Jy = real(ein"ijk,i,j,k->"(J.coeff,vx,dvy,vr)[])
    Jr = real(ein"ijk,i,j,k->"(J.coeff,vx,vy,dvr)[])
    return SVector(Jx,Jy,Jr)
end

function numNt(J::SlabJ,x)
    G1,G2,G3 = get_inv_trans(J.bd)
    vx = fourBase(J.N[1], G1(x[1]))
    dvx = devFourBase(J.N[1], G1(x[1]), J.bd[1], J.bd[2])
    vy = conj(fourBase(J.N[2], G2(x[2])))
    dvy = conj(devFourBase(J.N[2], G2(x[2]), J.bd[3], J.bd[4]))
    vr = chebBase(J.N[3], G3(x[3]))
    dvr = DevChebBase(J.N[3], G3(x[3]), J.bd[5], J.bd[6])

    Jx = real(ein"ijk,i,j,k->"(J.coeff,dvx,vy,vr)[])
    Jy = real(ein"ijk,i,j,k->"(J.coeff,vx,dvy,vr)[])
    Jr = real(ein"ijk,i,j,k->"(J.coeff,vx,vy,dvr)[])

    U = J.ϵ^2*Jy
    V = -J.ϵ^2*Jx
    return [U,V]
end

function numN(J::SlabJ,x)
    G1,G2,G3 = get_inv_trans(J.bd)
    vx = fourBase(J.N[1], G1(x[1]))
    dvx = devFourBase(J.N[1], G1(x[1]), J.bd[1], J.bd[2])
    vy = conj(fourBase(J.N[2], G2(x[2])))
    dvy = conj(devFourBase(J.N[2], G2(x[2]), J.bd[3], J.bd[4]))
    vr = chebBase(J.N[3], G3(x[3]))
    dvr = DevChebBase(J.N[3], G3(x[3]), J.bd[5], J.bd[6])

    

    jx = ein"i,j,k->ijk"(dvx,vy,vr)
    jy = ein"i,j,k->ijk"(vx,dvy,vr)
    U = J.ϵ^2*jy
    V = -J.ϵ^2*jx
    return cat(reshape(U, 1, size(U)...), reshape(V, 1, size(V)...); dims=1)
end

function denomD(J::SlabJ,x)
    G1,G2,G3 = get_inv_trans(J.bd)
    vx = fourBase(J.N[1], G1(x[1]))
    vy = conj(fourBase(J.N[2], G2(x[2])))
    dvy = conj(devFourBase(J.N[2], G2(x[2]), J.bd[3], J.bd[4]))
    vr = chebBase(J.N[3], G3(x[3]))
    dvr = DevChebBase(J.N[3], G3(x[3]), J.bd[5], J.bd[6])

    jy = ein"i,j,k->ijk"(vx,dvy,vr)
    jr = ein"i,j,k->ijk"(vx,vy,dvr)
    return J.B(x)/x[3] * (jr + J.ϵ*J.B(x)^(-1)*jy)
end

function J_Dinamics(J::SlabJ)
    N = x-> numN(J,x)
    D = x -> denomD(J,x)
    return N,D
end

function deriv_B(B)
    ∇B  = x -> ForwardDiff.gradient(B,x)
    HB = x -> ForwardDiff.hessian(B,x)
    return ∇B, HB
end

# J for B = B(x,y)e_z

# 0th order J

function perturvedJ(B,x::AbstractVector; perp = true)
    if perp
        vₚ = x[3]
    else
        vₚ = sqrt(x[3]^2 + x[4]^2)
    end
    return vₚ^2/(2*B(x))
end

# 1st order J

function perturvedJ(ϵ::Float64,B,∇B,x::AbstractVector; perp = true)
    if perp
        vₚ = x[3]
    else
        vₚ = sqrt(x[3]^2 + x[4]^2)
    end
    return vₚ^2/(2*B(x)) + ϵ * vₚ^3 * ∇B(x)[2]/(2*B(x)^3)
end

# 2nd order J

function perturvedJ(ϵ::Float64,B,∇B,HB,x::AbstractVector; perp = true)
    if perp
        vₚ = x[3]
    else
        vₚ = sqrt(x[3]^2 + x[4]^2)
    end
    return vₚ^2/(2*B(x)) + ϵ * vₚ^3 * ∇B(x)[2]/(2*B(x)^3) + ϵ^2 * vₚ^4 / (16 * B(x)^5) * (3 * (∇B(x)[1]^2 + 5 * ∇B(x)[2]^2) - B(x) * (HB(x)[1,1] + 5 * HB(x)[2,2]))
end

function full_J(ϵ,B)
    ∇B, HB = deriv_B(B)
    return x -> perturvedJ(ϵ,B,∇B,HB,x)
end

function get_Jn(x::AbstractVector,y::AbstractVector,r::AbstractVector,J)
    Jn = [J(SVector(X,Y,R)) for X in x, Y in y, R in r]
    return Jn
end

""" gram_matrices(N::AbstractArray)

This is a function that recieves an array N where N holds the number of modes and plynomial
degree of the desired Fourier by Fourier by Chebyshev basis. This function computes the
gram matrices of each basis and returns their corresponing adjoint matrices along with their
additional matrices. In this case, additional matrices implies their weight matrix.
"""

function gram_matrices(N::AbstractArray)
    Φ, ΦT, WΦ= fourMatrices(N[1])
    Θ, ΘT, WΘ = fourMatrices(N[2])
    Ψ, ΨT, WΨ = chebMatrices(N[3])
    return ΦT, WΦ, Θ, WΘ, Ψ, WΨ
end

""" gram_matrices(N::AbstractArray,bd::Tuple)

This is a function that recieves an array N where N holds the number of modes and plynomial
degree of the desired Fourier by Fourier by Legendre basis, and G which is the function that
transforms gauss legendre quatradure points into points in the corresponing domain of interest
for Legendre polynomials. This function computes the gram matrices of each basis and returns
their corresponing adjoint matrices along with their additional matrices. In this case, additional
matrices implies their weight matrix.
"""
function gram_matrices(N::AbstractArray, bd::Tuple)
    AF1, AF1T, DF1= fourMatrices(N[1])
    AF2, AF2T, DF2 = fourMatrices(N[2])
    AL, WL, DL = legeMatrices(N[3],bd)
    return AF1T, DF1, AF2T, DF2, AL, DL
end



function coef_3d(Fijk,A1T,WA1,A2,WA2,A3,WA3)
    a = ein"ij,jk,kmn->imn"(inv(WA1),A1T,Fijk)
    b = ein"ijk,kl,lm->ijm"(a,A3,inv(WA3))
    c = ein"ijk,jl,lm->imk"(b, A2,inv(WA2))
    return c
end

function coef_J(N::AbstractArray,bd::Tuple,F;Lx = 2*π,Ly = 2*π)
    # Get points and transformations functions
    x, xt, y, yt, r, rt = get_eval_points(N,bd;Lx = Lx, Ly = Ly)
    # Get Gram Matrices for Fourier and Chebyshev
    ΦT, WΦ, Θ, WΘ, Ψ, WΨ = gram_matrices(N)
    # Get J values at transformed points
    Jijk = get_Jn(xt,yt,rt,F)
    Cmnl = coef_3d(Jijk,ΦT,WΦ,Θ,WΘ,Ψ,WΨ)
    return Cmnl
end

function coef_J(N::AbstractArray,bd::Tuple,ϵ::Float64,B::Function;Lx = 2*π,Ly = 2*π)
    # Get points and transformations functions
    x, xt, y, yt, r, rt = get_eval_points(N,bd;Lx = Lx, Ly = Ly)
    # Get Gram Matrices for Fourier and Chebyshev
    ΦT, WΦ, Θ, WΘ, Ψ, WΨ = gram_matrices(N)
    # Get J values at transformed points
    Jijk = get_Jn(xt,yt,rt,full_J(ϵ,B))
    Cmnl = coef_3d(Jijk,ΦT,WΦ,Θ,WΘ,Ψ,WΨ)
    return Cmnl
end
### Transformation functions

"""
    function gTrans(x::Number, a::Number, b::Number; F = true, L = 2*π)
If F = true, this function transforms a point x ∈ [0, L] to a point y ∈ [a, b], else
transforms a point x ∈ [-1, 1] to a point y ∈ [a, b].

"""

function gTrans(x::Number, a::Number, b::Number; F = true, L = 2*π)
    if F
        return (b-a)/L * x + a
    else
        return (b-a)*(x+1)/2 + a
    end
end

"""
    function gInv(x::Number, a::Number, b::Number; F = true, L = 2*π)
If F = true, this function transforms a point y ∈ [a, b] to a point x ∈ [0, L], else
transforms a point y ∈ [a, b] to a point x ∈ [-1, 1].

"""

function gInv(y::Number, a::Number, b::Number; F = true, L = 2*π)
    if F
        return L*(y-a)/(b-a)
    else
        return 2*(y-a)/(b-a) - 1
    end
end

"""
    function get_for_trans(bd::Tuple)
Given a bounday tuple "bd", this function generates transformation functions for x, y and r
in the domains [0,Lₓ], [0,L_y], and [-1,1] to codomains [a,b]ₓ,[a,b]_y, and [a,b]ᵣ
"""

function get_for_trans(bd::Tuple)
    F1 = x -> AdiabaticInvariant.gTrans.(x, bd[1], bd[2]) # Get transformation function from fourier points to domain
    F2 = y -> AdiabaticInvariant.gTrans.(y, bd[3], bd[4]) # Get transformation function from fourier points to domain
    F3 = r -> AdiabaticInvariant.gTrans.(r, bd[5], bd[6]; F = false) # Get transformation function from chebyshev points to domain
    return F1, F2, F3
end

"""
    function get_inv_trans(bd::Tuple)
Given a bounday tuple "bd", this function generates inverse transformation functions for x, y and r
in the domains [a,b]ₓ,[a,b]_y, and [a,b]ᵣ to codomains [0,Lₓ], [0,L_y], and [-1,1]
"""

function get_inv_trans(bd::Tuple)
    InvF1 = x -> AdiabaticInvariant.gInv.(x, bd[1], bd[2]) # Get inverse transformation function from domain to fourier points
    InvF2 = y -> AdiabaticInvariant.gInv.(y, bd[3], bd[4]) # Get inverse transformation function from domain to fourier points
    InvF3 = r -> AdiabaticInvariant.gInv.(r, bd[5], bd[6]; F = false) # Get inverse transformation function from domain to chebyshev points
    return InvF1, InvF2, InvF3
end

"""
    function get_trans_func(bd::Tuple)
Given a bounday tuple "bd", this function generates forward and inverse transformations
"""

function get_trans_func(bd::Tuple)
    F1, F2, F3 = get_for_trans(bd)
    InvF1, InvF2, InvF3 = get_inv_trans(bd)
    return F1, InvF1, F2, InvF2, F3, InvF3
end

"""
    function get_col_points(N::AbstractArray;Lx = 2*π,Ly = 2*π)
    
This function gets collocation points for FourierXFourierXChebyshev points to obtain
coefficients of interpolating polynomial.
"""

function get_col_points(N::AbstractArray;Lx = 2*π,Ly = 2*π, chev = true)
    x = evenpts(N[1];L = Lx)
    y = evenpts(N[2];L = Ly)
    if chev
        r = chept1st(N[3])
        return x,y,r
    else
        r,w = gausslegendre(N[3])
        return x,y,r
    end
end

"""
    get_dcol_points(x::AbstractArray,y::AbstractArray,r::AbstractArray, bd::Tuple)
    
Given x, y, and r arrays, this function gets transformed collocation points for 
FourierXFourierXChebyshev points to obtain coefficients of interpolating polynomial.
"""

function get_dcol_points(x::AbstractArray,y::AbstractArray,r::AbstractArray, bd::Tuple)
    F1, F2, F3 = get_for_trans(bd)
    xt = F1(x)
    yt = F2(y)
    rt = F3(r)
    return xt, yt, rt
end

"""
    get_eval_points(N::AbstractArray,bd::Tuple;Lx = 2*π,Ly = 2*π)
    
Inputs:
    - N::AbstracArray: Contains number of collocation points in the x, y, and r domains
    - bd::Tuple: Contains boundaries for the x, y, and r domains
This function gets the collocation and transformed collocation points for the interpolation
polynomial.
"""

function get_eval_points(N::AbstractArray,bd::Tuple;Lx = 2*π,Ly = 2*π)
    x, y, r = get_col_points(N;Lx = Lx, Ly = Ly)
    xt, yt, rt = get_dcol_points(x,y,r,bd)
    return x, xt, y, yt, r, rt
end

###### Fourier Stuff

"""
    fourBase(N::Number, x::Number)

    This function evaluates the Fourier basis of order N at a point x.
        It returns a vector of length N where the i-th entry corresponds to exp(i*x).

"""

function fourBase(N::Number, x::T) where {T <: Number}
    v = zeros(Complex{T}, N)
    M = Int((N-1)/2)
    for i in -M:M
        v[i + M + 1] = exp(im*(i)*x)
    end
    return v
end

"""
    devFourBase(N::Number, x::Number)

    This function evaluates the derivative of a Fourier basis of order N at a point x.
        It returns a vector of length N where the i-th entry corresponds to im*i*exp(i*x).

"""

function devFourBase(N::Number, x::T,a,b;L = 2π) where {T <: Number}
    v = zeros(Complex{T}, N)
    df =  L/(b - a)
    M = Int((N-1)/2)
    for n in -M:M
        v[n + M + 1] = df*n*exp(im*n*x + im*π/2)
    end
    return v
end


function evenpts(N::Int;L = 2π)
    x = zeros(N)
    for i in 1:N
        x[i] = (i-1)*L/N
    end
    return x
end

"""
    evalFS(coef::AbstractVector)

Reconstructs, in a domain L, and evaluates, at a point x ∈ L, a function f based on its fourier coefficients (coef). The coef
The first coefficients correspond to a_n and the last coefficients correspond to b_n
"""

function evalFS(coef::AbstractVector, x::Number, D::Tuple; Real = true)
    θ = gInv(x, D[1], D[2])
    f = 0
    M = length(coef)
    if Real
        
        for i in 0:Int(M/2 - 1/2)
            if i == 0
                f += coef[i + 1]
            else
                f += coef[i + 1]*cos(i*θ) + coef[i + Int(M/2 + 1/2)]*sin(i*θ)
            end
        end
        return f
    else
        N = Int((M-1)/2)
        for i in -N:N
            f += coef[i + N + 1]*exp(im*i*θ)
        end
        return f
    end
end

"""
    evalDFS(coef::AbstractVector)

Reconstructs (in a domain L) and evaluates (at a point x ∈ L) the derivative of a function f based on its fourier coefficients (coef). The coef
should be of length N*2 and coef[N + 1] = 0 which corresponds to b0 = 0.
"""

function evalDFS(coef::AbstractVector, x::Float64, L::Float64)
    θ = 2*π*x/L
    N = length(coef)
    f = 0
    for i in 0:Int(N/2 - 1/2)
        if i == 0
            f += 0
        end
        f += -2*π *i/L*coef[i + 1]*sin(i*θ) + 2*π*i/L*coef[i + Int(N/2 + 1/2)]*cos(i*θ)
    end
    return f
end

"""
    function fourA(N::Integer)

Construct the Fourier matrix evaluated at equidistant points.

"""

function fourA(M::Integer)
    N = (M-1)/2
    return [exp(im*(2*π*m*n)/(M)) for n in 0:M-1, m in -N:N]
end

function fourMatrices(N::Integer)
    A = fourA(N)
    W = getW(A)
    return A, A', W
end


###### Chebyshev stuff

"""
    evalChev(coef::AbstractVector, x::Number)
This function evaluates Chebyshev coefficients at a point x∈[-1,1]
"""

function evalChev(coef::AbstractVector, x::Number)
    N = length(coef)
    cs = 0
    θ = acos(x)
    for i in 0:N-1
        cs += coef[i + 1]*cos(i*θ)
    end
    return cs
end

function evalChev(N::Number, x::Number)
    vec = zeros(N)
    θ = acos(x)
    for i in 0:N-1
        vec[i + 1] = cos(i*θ)
    end
    return vec
end

"""
    evalChev(coef::AbstractVector, x::Number, D::Tuple)

Evaluate the Chebyshev series described by `coef` at the physical grid point `x` that lies
in the domain `D`. The point is affinely mapped into [-1, 1] before evaluation. `coef` must
be a 1D array ordered as T0, T1, …, T_{N-1}; returns the scalar value of the series at `x`.
"""
function evalChev(coef::AbstractVector, x::Number, D::Tuple)
    N = length(coef)
    cs = 0
    xx = grid2chev(D,x)
    θ = acos(xx)
    for i in 0:N-1
        cs += coef[i + 1]*cos(i*θ)
    end
    return cs

end

"""
    chp1st(N:Number)
This function generates N Chebyshev points of the first kind
"""

function chept1st(N::Number)
    x = zeros(N)
    
    for k in 0:N-1
        x[k+1] = -cos((k + 0.5)*π/N)
    end
    return x
end

"""
    chp2nd(N:Number)
This function generates N+1 Chebyshev points of the second kind
"""

function chept2nd(N::Number)
    x = zeros(N+1)

    for i in 0:N
        x[i + 1] = cos(i*π/N)
    end
    return x
end

"""
    function chebpt(N::Number, k::String)

Given a number 'N' and a kind 'k', this function calculates the N or N+1 Chebyshev points 
of the first kind k = 'F' or second kind k = 'S'. 
"""

function chept(N::Number; lobatto::Bool = true)

    if lobatto
        return chept2nd(N)
    end

    return chept1st(N)
end

"""
    function chebA(N::Number)

Construct the Chebyshev matrix of the first kind evaluated at Chebyshev points.

"""

function chebA(N::Number)
    [cos(j * θn) for θn in acos.(chept1st(N)), j in 0:N-1]
end

function chebMatrices(N::Number)
    A = chebA(N)
    W = getW(A)
    return A, A', W
end

"""
    function chev2grid(D::Tuple,y::Number)
Given a chebyshev point y and a domain D, this function maps the point y back to a number x ∈ D
"""
function chev2grid(D::Tuple,y::Number)
    a = D[1]
    b = D[end]
    x = 0.5*((a-b)*y + (a+b))
    return x
end

"""
    function grid2chev(D::Tuple,y::Number)
Given a point x ∈ D and a Chebyshev domain [-1,1], this function maps the point x back to a y x ∈ [-1,1]
"""
function grid2chev(D::Tuple,x::Number)
    a = D[1]
    b = D[end]
    y = 2/(b-a)*(x-a) - 1
    return y
end

"""
    chebBase(N::Number, x::Number)

    This function evaluates the Chebyshev basis of the first kind of order N at a point x.
        It returns a vector of length N where the i-th entry corresponds to T_{i-1}(x).

"""

function chebBase(N::Number, x::Number)
    θ = acos(x)
    v = zeros(N)
    for i in 0:N-1
        v[i + 1] = cos(i*θ)
    end
    return v
end

function DevChebBase(N::Integer, x::Number, a,b)
    θ = acos(x)
    v = zeros(N)
    if x == 1
        for i in 0:(N-1)
            v[i + 1] = 2/(b - a)*i^2
        end
        return v
    elseif x == -1
        for i in 0:(N-1)
            v[i + 1] = 2/(b - a)*(-1)^(i+1)*i^2
        end
        return v
    else
        for i in 0:(N-1)
            v[i + 1] = 2/(b - a)*i * sin(i*θ) / sin(θ)
        end
        return v
    end
end    

###### coefficients stuff

function getW(A::AbstractMatrix)
    W = real(Diagonal(ein"ik,kj->ij"(A', A)))
    return W
end

function getCoef(A::AbstractMatrix,W::AbstractMatrix,FN::AbstractArray)
    W\(A'*FN)
end

###### Trajectories stuff

"""

    get_FFO(ϵ::Float64,B::Function; tmax = 1e3,  solver=Tsit5(), psec = true)

    Gives back the Full Orbit evolution map until first point of intersection with Poincaree surface
    for some initial conditions x0
"""
function get_FFO(ϵ::Float64,B::Function; tmax = 1e3,  solver=Vern9(), psec = true)

    # Creating differential equation to solve
    function f!(du,u,p,t)
        # u₁ = x, u₂ = y, # u₃ = z
        # u₄ = vₓ, u₅ = v\_y, u₆ = v\_z
        b = B(u)
        du[1] = ϵ * u[4]
        du[2] = ϵ * u[5]
        du[3] = ϵ * u[6]
        du[4] = u[5]*b[3] - u[6]*b[2]
        du[5] = -(u[4]*b[3] - u[6]*b[1])
        du[6] = u[4]*b[2] - u[5]*b[1]
    end

    function affect!(integrator)
        if integrator.t > 0 && integrator.u[4] > 0
            terminate!(integrator)
        end
    end


    if psec
            condition(u, t, integrator) = u[5]   # vy = 0

            cb = ContinuousCallback(condition,affect!)
    end


    function FFO(u0::AbstractArray; p = nothing, abstol=1e-15, reltol=1e-15)
        prob = ODEProblem(f!,u0, (0.0, tmax), p)
        if psec
            sol = solve(prob, solver; callback = cb, abstol = abstol, reltol = reltol)
        else
            sol = solve(prob, solver; abstol = abstol, reltol = reltol)
        end

        return sol, sol.t[end], sol.t[1:end-1]

    end

    return FFO
end

"""

    get_FFO(ϵ::Float64,B::Function, A::Function; tmax = 1e3,  solver=Tsit5(), psec = true)

    Gives back the Full Orbit evolution map until first point of intersection with Poincaree surface
    for some initial conditions x0
"""
function get_FFO(ϵ::Float64,B::Function, A::Function; tmax = 1e3,  solver=Vern9(), psec = true)

    # Creating differential equation to solve
    function f!(du,u,p,t)
        # u₁ = x, u₂ = y, # u₃ = z
        # u₄ = vₓ, u₅ = v\_y, u₆ = v\_z
        # u₇ = I₁
        b = B(u)
        a = A(u)
        du[1] = ϵ * u[4]
        du[2] = ϵ * u[5]
        du[3] = ϵ * u[6]
        du[4] = u[5]*b[3] - u[6]*b[2]
        du[5] = -(u[4]*b[3] - u[6]*b[1])
        du[6] = u[4]*b[2] - u[5]*b[1]
        du[7] = ϵ^2 *(u[4]^2 + u[5]^2 + u[6]^2) + ϵ*(u[4]*a[1] + u[5]*a[2] + u[6]*a[3])
    end

    function affect!(integrator)
        if integrator.t > 0 && integrator.u[4] > 0
            terminate!(integrator)
        end
    end


    if psec
            condition(u, t, integrator) = u[5]   # vy = 0

            cb = ContinuousCallback(condition,affect!)
    end


    function FFO(u0::AbstractArray; p = nothing, abstol=1e-15, reltol=1e-15)
        prob = ODEProblem(f!,u0, (0.0, tmax), p)
        if psec
            sol = solve(prob, solver; callback = cb, abstol = abstol, reltol = reltol)
        else
            sol = solve(prob, solver; abstol = abstol, reltol = reltol)
        end

        return sol, sol.t[end], sol.t[1:end-1]

    end

    return FFO
end

"""

    get_FFO(ϵ::Float64,B::Function,N0::Int; tmax = 1e3,  solver=Tsit5(), psec = true)
    Gives back the evolution map until N0 point of intersection with Poincaree surface
    for some initial conditions x0
"""

function get_FFO(ϵ::Float64, B::Function, N0::Int; tmax=1e3, solver=Vern9(), psec=true)

    # ODE system
    function f!(du, u, p, t)
        # u₁ = x, u₂ = y, u₃ = z
        # u₄ = vₓ, u₅ = v_y, u₆ = v_z
        b = B(u)
        du[1] = ϵ * u[4]
        du[2] = ϵ * u[5]
        du[3] = ϵ * u[6]
        du[4] =  u[5]*b[3] - u[6]*b[2]
        du[5] = -(u[4]*b[3] - u[6]*b[1])
        du[6] =  u[4]*b[2] - u[5]*b[1]
    end

    function FFO(u0::AbstractArray; N=N0, p=nothing, abstol=1e-15, reltol=1e-15)

        prob = ODEProblem(f!, u0, (0.0, tmax), p)

        if psec
            # storage for Poincaré points and times
            psec_points = Vector{typeof(copy(u0))}()
            psec_times  = Float64[]

            # section: v_y = 0
            condition(u, t, integrator) = u[5]

            function affect!(integrator)
                # keep only crossings with v_x > 0, and ignore t=0
                if integrator.t > 0 && integrator.u[4] > 0
                    push!(psec_points, copy(integrator.u))
                    push!(psec_times, integrator.t)

                    # stop once we have N section points
                    if length(psec_points) >= N
                        terminate!(integrator)
                    end
                end
            end

            cb = ContinuousCallback(condition, affect!; save_positions=(true, true))

            sol = solve(prob, solver; callback=cb, abstol=abstol, reltol=reltol)

            return sol, psec_points, psec_times
        else
            sol = solve(prob, solver; abstol=abstol, reltol=reltol)
            return sol
        end
    end

    return FFO
end

function get_FGC(J::SlabJ; solver=Vern9())
    N,D = J_Dinamics(J)
    function contract(A,B)
        return real(ein"ijk,ijk->"(A, B))[]
    end
    # ODE system
    function f!(du, u, p, t)
        # u₁ = x, u₂ = y, u₃ = z
        # u₄ = vₓ, u₅ = v_y, u₆ = v_z
        L = N(u)
        Ux, Vx= L[1,:,:,:], L[2,:,:,:]
        UJ = contract(J.coeff, Ux)
        VJ = contract(J.coeff, Vx)
        DJ = contract(J.coeff, D(u))
        du[1] = UJ/DJ
        du[2] = VJ/DJ
        du[3] = 0
    end

    function FGC(u0::AbstractArray;tmax=1e3, p=nothing, abstol=1e-15, reltol=1e-15)

        prob = ODEProblem(f!, u0, (0.0, tmax), p)
        sol = solve(prob, solver; abstol=abstol, reltol=reltol)
        return sol

    return FGC
    end
end

function get_FGC(J,B; solver=Vern9())
    # ODE system
    function f!(du, u, p, t)
        # u₁ = x, u₂ = y, u₃ = r
        # u₄ = vₓ, u₅ = v_y, u₆ = v_r
        ∇J =   ForwardDiff.gradient(J,u[1:3])
        BB = B(u)
        UJ = p[1]^2*∇J[2]
        VJ = -p[1]^2*∇J[1]
        DJ = BB/u[3]*(∇J[3] + p[1]*BB^(-1)*∇J[2])
        du[1] = UJ/DJ
        du[2] = VJ/DJ
        du[3] = 0
    end

    function FGC(u0::AbstractArray,p;tmax=1e3, abstol=1e-15, reltol=1e-15)

        prob = ODEProblem(f!, u0, (0.0, tmax), p)
        sol = solve(prob, solver; abstol=abstol, reltol=reltol)
        return sol

    return FGC
    end
end

## J
## funcitons

"""
    get_J(dxdt, B, ϵ, N)
    Construct the adiabatic invariant for the system of interest. 
"""

function get_J(dxdt, B, ϵ, N::Tuple; x1i = 0.0, x1f = 2π, x2i = 0.0, x2f = 2π, dr = 5)

    ### Setting domain parameters
    x3i, x3f = -dr + dxdt, dr + dxdt

    ### Setting polynomial parameters
    Nx, Ny, Nr = N[1], N[2], N[3]

    J = slabJ(Nx, Ny, Nr, x1i, x1f, x2i, x2f, x3i, x3f, ϵ, B)
    return J
end

## Legendre Polynomials

"""
    legeBase(N::Number, x::T) where {T <: Number}

    Creates a vector of length N+1 where for the l component of the vector we find the P_l-1 
    legendre polynomial.
"""

function legeBase(N::Number, x::T) where {T <: Number}
    p = zeros(N + 1)
    for i in 0:N
        if i > 1
           p[i+1] = ((2*(i-1) + 1)*x* p[i] - (i-1) * p[i-1])/((i-1)+1)
        elseif i == 1
            p[i+1] = x
        else
            p[i+1] = 1
        end
    end
    return p
end

"""
    legendre_coeffs(f::Function, N::Number,Nr::Number, pol::Function)

    Given a function for interpolartion f; degree of polynomial N; number of gausslegendre 
    quadrature points Nr; and a precomputed legendre polynomial of degree N, pol; this function
    obtains the coefficients of interpolation a_l.
"""

function legendre_coeffs(f::Function, N::Number, pol::Function)
    Nr = N+1
    x, w = gausslegendre(Nr)

    a = zeros(N+1)

    for l in 0:N
        integral = sum(w[i]* f(x[i]) * pol(x[i])[l+1] for i in 1:Nr)
        a[l + 1] = (2*l+1)/ 2 * integral
    end
    return a
end

"""
    legendre_coeffs(f::Function, N::Number,Nr::Number, pol::Function,b::Number,c::Number)

    Given a function for interpolartion f; degree of polynomial N; number of gausslegendre 
    quadrature points Nr; a precomputed legendre polynomial of degree N; and a boundary bd; this function
    obtains the coefficients of interpolation a_l on a domain [a,b].
"""

function legendre_coeffs(f::Function, N::Number, pol::Function,b::Number,c::Number)
    Nr =  N+1
    x, w = gausslegendre(Nr)

    a = zeros(N+1)

    for l in 0:N
        integral = sum(w[i]* f(gTrans(x[i],b,c; F=false)) * pol(x[i])[l+1] for i in 1:Nr)
        a[l + 1] = (2*l+1)/ 2 * integral
    end
    return a
end

"""
    legendreA(N::Number,x::AbstractVector)

    Given a number N which represents the degree of the polynomial, and a set of points x ⊂ [-1,1] of length M,
    this function generates a matrix A ∈ R^(MxN)
    
"""

function legendreA(N::Number, x::AbstractVector)
    pol = y -> legeBase(N,y)
    n = length(pol(x[1]))
    return [pol(xi)[l] for xi in x, l in 1:n]
end

"""
    legendreA(N::Number,x::AbstractVector, G:Function)

    Given a number N which represents the degree of the polynomial, a set of points x ⊂ [-1,1] of
    length M, and a function G: [a,b] -> [-1,1], this function generates a matrix A ∈ R^(MxN)
    
"""

function legendreA(N::Number, x::AbstractVector, G::Function)
    pol = y -> legeBase(N,y)
    n = length(pol(x[1]))
    return [pol(G(xi))[l] for xi in x, l in 1:n]
end

"""
    nLegDeriv(n::Int,x::Number,pol::Function)

    Given the number of legendre polynomial, n; the evaluation point, x; and the vector of
    legendre polynomials, pol; this function computes the derivative of the n Legendre polynomial
"""

function nLegDeriv(n::Int,x::Number,pol::Function)
    N = length(pol(first(x)))
    if x == 1
        return n*(n+1)/2
    elseif x == -1
        return (-1)^(n+1)*n*(n+1)/2
    else
        # Since the arrays of polynomials starts with index i = 1 and the number of
        # polynomials starts at n = 0, we define i = n + 1
        i = n+1
        if i==N
            return (-n*x*pol(x)[i] + n *pol(x)[i-1])/(1-x^2)
        else
            return ((n+1)*x*pol(x)[i]-(n+1)*pol(x)[i+1])/(1-x^2)
        end
    end
end

"""
    function deriv_legendre_pol(x::Number,pol::Function,a::Number,b::Number)

    Given the evaluation point, x; a array with N Legendre polynomials, pol; and the
    boundaries of a domain, [a,b]; this function computes the array of derivatives of the
    Legendre polynomials in pol.
"""

function deriv_legendre_pol(x::Number,pol::Function,a::Number,b::Number)
    # length of polynomial array
    N = length(pol(x))
    df = 2/(b-a)
    p = zeros(N)
    for n in 0:N-1
        p[n+1] =df*nLegDeriv(n,x,pol)
    end
    return p
end

function legeMatrices(N::Number,bd::Tuple)
    x,w = gausslegendre(N+1)
    A = legendreA(N,x)
    W = (bd[6]-bd[5])/2 .*Diagonal(w)
    D = Diagonal(ein"ji,jk,kl->il"(A,W,A))
    return A,W,D
end

end # module