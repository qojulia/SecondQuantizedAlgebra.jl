using ExactScalars: ExactScalars
using ExplicitImports: check_all_explicit_imports_via_owners,
    check_all_qualified_accesses_via_owners, check_no_implicit_imports,
    check_no_self_qualified_accesses, check_no_stale_explicit_imports
# Load weakdeps so all extensions are checked as well.
import LaTeXStrings
import Latexify
import MutableArithmetics
using Test

@testset "ExplicitImports" begin
    @test check_no_implicit_imports(ExactScalars) === nothing
    @test check_all_explicit_imports_via_owners(ExactScalars) === nothing
    @test check_no_stale_explicit_imports(ExactScalars) === nothing
    @test check_all_qualified_accesses_via_owners(ExactScalars; skip = (Base => Core,)) === nothing
    @test check_no_self_qualified_accesses(ExactScalars) === nothing
end
