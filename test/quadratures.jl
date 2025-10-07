"""
Verification test with tolerance to=1e-5: 
    - Int1: integral 1.0 in (-1,+1)
    - Int2: integral log(1/r) in (-1,+1)
    - Int3: integral 1/r in (-1,+1)
    - Int4: integral 1/r^2 in (-1,+1)
"""

function test_queen(element_type::BezierElem, quad::QuadratureRule)
    t = quad.x
    tol = 1e-5

    for i in eachindex(element_type.nodes)
        tp = element_type.nodes[i]
        xip = 2.0 * tp - 1.0

        f1 = x -> log(abs(xip - (2.0 * x - 1.0)))
        f2 = x -> 1.0 / (xip - (2.0 * x - 1.0))
        f3 = x -> 1.0 / (xip - (2.0 * x - 1.0))^2.0

        Int1 = @test sum(1.0 .* quad.w_sg[i]) * 2.0 ≈ 2.0 atol=tol   
        Int2 = @test sum(f1.(t) .* quad.w_sg[i]) * 2.0 ≈ bern_log_integral(0, 0, xip) atol=tol   
        Int3 = @test sum(f2.(t) .* quad.w_sg[i]) * 2.0 ≈ finite_part_r1(xip) atol=tol   
        Int4 = @test sum(f3.(t) .* quad.w_sg[i]) * 2.0 ≈ finite_part_r2(xip) atol=tol  

        println(Int1, " *** ", Int2, " *** ", Int3, " *** ", Int4)
    end
    nothing
end