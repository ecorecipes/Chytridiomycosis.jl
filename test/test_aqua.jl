using Aqua
using Chytridiomycosis
using Test

@testset "Aqua.jl" begin
    Aqua.test_all(Chytridiomycosis)
end
