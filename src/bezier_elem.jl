abstract type AbstractElementType end

struct BezierElem{P} <: AbstractElementType
    order::Int
    total_nodes::Int
    nodes::MVector{P,Float64}
    control_points::MMatrix{P,P,Float64}
    number_of_integration_points::Int
end

function bezier_elem(p::Int)
    order = p
    total_nodes = p + 1
    nodes = element_nodes(p)
    control_points = lagrange_bern_poly(p, nodes)
    number_of_integration_points= 4 * (order + 1)
    
    return BezierElem{total_nodes}(order, total_nodes, nodes, control_points, number_of_integration_points)
end

function element_nodes(p::Int)

    j = SVector{p + 1}(p:-1:0)
    x = SVector{p + 1}(cos.((2.0 * j .+ 1.0) * π / (2.0 * p + 2.0)))
    x = SVector{p + 1}(natural_to_univariate.(x))

    return x
end

function newton_div_diff!(F, n, x, y)
    F[:, 1] .= y

    for k = 1:n
        for j = k:n
            F[j+1, k+1] = (F[j+1, k] - F[j, k]) / (x[j+1] - x[j+1-k])
        end
    end

    nothing
end

function newton_form!(w, n, x)
    w[1, 1] += 1.0

    for k = 1:n
        for j = 0:k
            if j == 0
                w[k+1, j+1] += -(1.0 - j / k) * w[k, j+1] * x[k]
            else
                w[k+1, j+1] += j / k * w[k, j] * (1.0 - x[k]) - (1.0 - j / k) * w[k, j+1] * x[k]
            end
        end
    end

    nothing
end

function control_points!(c, n, y, F, w)
    c[1, 1] = y[1]

    for k = 1:n
        for j = 0:k
            if j == 0
                c[k+1, j+1] = (1.0 - j / k) * c[k, j+1] + w[k+1, j+1] * F[k+1, k+1]
            else
                c[k+1, j+1] = j / k * c[k, j] + (1.0 - j / k) * c[k, j+1] + w[k+1, j+1] * F[k+1, k+1]
            end
        end
    end

    return @view c[end, :]
end

function lagrange_bern_poly(n::Int, x::SVector{N,T}) where {N,T}

    w = zeros(MMatrix{n + 1,n + 1,Float64})
    newton_form!(w, n, x)

    C = zeros(MMatrix{n + 1,n + 1,Float64})
    F = zeros(MMatrix{n + 1,n + 1,Float64})
    c = zeros(MMatrix{n + 1,n + 1,Float64})
    y = zeros(MVector{n + 1,Float64})

    for l = 1:n+1
        y .= 0.0
        y[l] = 1.0

        newton_div_diff!(F, n, x, y)
        C[l, :] .= control_points!(c, n, y, F, w)
    end

    return C
end


function shape_function(order::Int64, control_points::MMatrix{M, M, Float64}, t::MVector{N, Float64}) where {M,N}

    B = MMatrix{M, N, Float64}(undef)    
    k = SVector{M}(0:order)

    for i in 1:N
        B[:, i] .= bernstein_basis.(order, k, t[i])
    end

    return control_points * B
end

# Plot element shape functions
function plot_shape_func(element_type::BezierElem, N=100)
    t = collect(range(0.0, stop=1.0, length=N))
    t = SVector{N}(t)

    N = shape_function(element_type.order, element_type.control_points, t)
    plt = plot(t, N', label="")
    return plt
end