using GadgetReader
using Test
using Aqua
using ExplicitImports
using JET

@testset "GadgetReader.jl" begin
    @testset "Code quality" begin
        Aqua.test_all(GadgetReader)
        @test check_no_stale_explicit_imports(GadgetReader) === nothing
        @test check_no_self_qualified_accesses(GadgetReader) === nothing
        if JET.JET_AVAILABLE
            JET.test_package(GadgetReader; target_modules=(GadgetReader,))
        end
    end
end
