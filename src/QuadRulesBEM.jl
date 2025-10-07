module QuadRulesBEM

using LinearAlgebra
using GaussQuadrature
using QuadGK
using StaticArrays

include("bernstein_utils.jl")

include("bezier_elem.jl")
export bezier_elem

include("quadrature.jl")
export quadrature_rule

end
