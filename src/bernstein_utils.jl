# Bernstein polynomial
function bernstein_basis(n::Int64, k::Int64, t::Float64)
    B = binomial(n, k) * (1.0 - t)^(n - k) * t^k
    return B
end

# First derivative of the Bernstein polynomial
function bernstein_derivate(n::Int64, k::Int64, t::Float64)
    # This function computes the Bernstein polynomial derivative of order n
    if n == 0
        D = 0.0
    else
        if k == 0
            D = n * (-bernstein_basis(n - 1, k, t))
        elseif n == k
            D = n * (bernstein_basis(n - 1, k - 1, t))
        else
            D = n * (bernstein_basis(n - 1, k - 1, t) - bernstein_basis(n - 1, k, t))
        end
    end
    return D
end

function bernstein_integral(n::Int64)
    # This function computes the Bernstein polynomial integral of
    # order n from -1 to +1
    Int = 1 / (n + 1) * 2.0
    return Int
end

function bern_log_fun(t, n, k, x, g₀)
    g₀int = 0.0
    if abs(x) == 1.0
        g₀int = g₀ * (-2.0 + log(4.0))
    elseif abs(x) < 1.0
        g₀int = g₀ * (-2.0 - (-1.0 + x) * log(1.0 - x) + (1.0 + x) * log(1.0 + x))
    else
        g₀int = 0.0
    end

    return (bernstein_basis(n, k, t) - g₀) * log(abs(x - (2.0 * t - 1.0))) * 2.0 + g₀int
end

function bern_log_integral(n::Int64, k::Int64, x::Float64)
    # waypoints
    tp = natural_to_univariate(x)

    g₀ = bernstein_basis(n, k, tp)
   
    # integral
    Int, _ = quadgk(t -> bern_log_fun(t, n, k, x, g₀), 0.0, tp, 1.0)

    return Int
end

# Natural to univariate basis
function natural_to_univariate(x::Float64)
    return 0.5 * (x + 1.0)
end