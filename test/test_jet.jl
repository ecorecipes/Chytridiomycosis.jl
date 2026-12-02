using JET
using Chytridiomycosis
using Test

@testset "JET static analysis" begin
    JET.test_package(Chytridiomycosis; target_modules = (Chytridiomycosis,), toplevel_logger = nothing)
end
