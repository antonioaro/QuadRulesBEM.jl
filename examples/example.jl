using QuadRulesBEM

# Bezier element of order p with Chebyshev nodes of the first kind
p = 6
element_type = bezier_elem(p)

# Quadrature rule for singular integrals in element of order p
quad = quadrature_rule(element_type)

# Display results
println("Bezier Element of order $p:")
println("  Nodes: ", element_type.nodes)
println("  Control Points:\n", element_type.control_points)
println("  Number of Integration Points: ", element_type.number_of_integration_points)
println("\nQuadrature Rule:")
println("  Integration Points: ", quad.x)
println("  Regular Weights: ", quad.w_rg)
println("  Singular Weights: ", quad.w_sg)