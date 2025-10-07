abstract type AbstractQuadrature end

struct QuadratureRule{P,N} <: AbstractQuadrature
    x::MVector{N,Float64}
    w_rg::MVector{N,Float64}
    w_sg::MVector{P,MVector{N,Float64}}
end

function quadrature_rule(element_type::BezierElem)
    N = element_type.number_of_integration_points
    P = element_type.total_nodes + 2

    # regular
    x, w_rg = legendre_quad(N)

    # singular
    w_sg = queen_quad(element_type)

    return QuadratureRule{P,N}(x, w_rg, w_sg)
end

function legendre_quad(N::Int)

    x_, w_ = legendre(N)
    x = SVector{N}(natural_to_univariate.(x_))
    w = SVector{N}(w_ .* 0.5)
   
    return x, w
end

function queen_quad(element_type::BezierElem)
    N = element_type.number_of_integration_points
    P = element_type.order

    nodes = element_type.nodes
    total_nodes = element_type.total_nodes

    # Gauss-Legendre quadrature    
    x, _ = legendre(N)
    T = natural_to_univariate.(x)

    # weights
    weights = zeros(MVector{total_nodes + 2,MVector{N,Float64}})
    temp_ = Vector{Float64}(undef, N)

    # Psi function
    P1 = Matrix{Float64}(undef, total_nodes, N)
    P2 = similar(P1)
    P3 = similar(P1)
    P4 = similar(P1)

    # moments
    Int1 = Vector{Float64}(undef, total_nodes)
    Int2 = similar(Int1)
    Int3 = similar(Int1)
    Int4 = similar(Int1)

    for inode = 1:total_nodes+2 # two neirbourgh nodes
        tp = inode <= total_nodes ? nodes[inode] : (inode == total_nodes + 1 ? nodes[inode-1] - 1.0 : nodes[1] + 1.0)
        xip = 2.0 * tp - 1.0

        # singular integrals
        f1 = x -> log(abs(xip - (2.0 * x - 1.0)))
        f2 = x -> 1.0 / (xip - (2.0 * x - 1.0))
        f3 = x -> 1.0 / (xip - (2.0 * x - 1.0))^2.0

        for k = 0:P

            @. P1[k+1, :] = bernstein_basis(P, k, T) * 2.0
            @. P2[k+1, :] = P1[k+1, :] * f1(T)
            @. P3[k+1, :] = P1[k+1, :] * f2(T)
            @. P4[k+1, :] = P1[k+1, :] * f3(T)

            Int1[k+1] = bernstein_integral(P)
            Int2[k+1] = bern_log_integral(P, k, xip)

            g2 = t -> (bernstein_basis(P, k, t) - bernstein_basis(P, k, tp[1])) * f2(t) * 2.0
            Intg2, _ = quadgk(g2, 0.0, tp, 1.0)
            Int3[k+1] = bernstein_basis(P, k, tp[1]) * finite_part_r1(xip) + Intg2

            g3 = t -> (bernstein_basis(P, k, t) - bernstein_basis.(P, k, tp[1]) + 0.5 * bernstein_derivate(P, k, tp[1]) * (xip - (2.0 * t - 1.0))) .* f3(t) * 2.0
            Intg3, _ = quadgk(g3, 0.0, tp, 1.0)
            Int4[k+1] = finite_part_r2(xip) * bernstein_basis(P, k, tp[1]) - 0.5 * bernstein_derivate(P, k, tp[1]) * finite_part_r1(xip) + Intg3
        end

        Psi = vcat(P1, P2, P3, P4)
        IntegrationMoments = vcat(Int1, Int2, Int3, Int4)

        # solution
        mul!(temp_, pinv(Psi), IntegrationMoments, 1.0, 0.0)
        # push!(weights, temp_weight)
        weights[inode] .= temp_
    end

    return weights
end

function finite_part_r1(x::Float64)
    # finite part of integral 1/(x-t)
    if abs(x) == 1.0
        Int = x * log(2.0)
    else
        Int = log(abs((x + 1.0) / (1.0 - x)))
    end
    return Int
end

function finite_part_r2(x::Float64)
    # finite part of integral 1/(x-t)^2
    if abs(x) == 1.0
        Int = -0.5
    else
        Int = 2.0 / (x^2.0 - 1.0)
    end
    return Int
end
