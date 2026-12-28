CI = get(ENV, "CI", "") == "true"
# DOCS_DRAFT=true skips the Literate examples and code execution for fast local previews.
DRAFT = get(ENV, "DOCS_DRAFT", "") == "true"

if CI
    ENV["JULIA_DEBUG"] = "Documenter,Literate"
end

# Plots/GR must use its headless workstation before Literate launches workers.
get!(ENV, "GKSwstype", "100")

# Generate and execute the Literate pages before loading the packages used by the
# rest of the documentation. Each generated example runs in its own Julia process.
DRAFT || include("make_md_examples.jl")

using ExactCoefficients
using Documenter
using DocumenterCodeBlocks
using DocumenterInterLinks
using DocumenterLandingPage
using LinearAlgebra: LinearAlgebra
using SymbolicUtils: SymbolicUtils
using Symbolics: @variables

DocMeta.setdocmeta!(
    ExactCoefficients,
    :DocTestSetup,
    :(using ExactCoefficients; using Symbolics: @variables);
    recursive = true,
)

include("pages.jl")

existing_pages(page::Pair) = page.second isa AbstractVector ?
    page.first => filter(!isnothing, map(existing_pages, page.second)) :
    (isfile(joinpath(@__DIR__, "src", page.second)) ? page : nothing)
DRAFT && (pages = filter(!isnothing, map(existing_pages, pages)))

links = InterLinks(
    "Julia" => "https://docs.julialang.org/en/v1/",
    "SecondQuantizedAlgebra" => "https://qojulia.github.io/SecondQuantizedAlgebra.jl/stable/",
)

makedocs(;
    sitename = "ExactCoefficients.jl",
    modules = [ExactCoefficients],
    format = Documenter.HTML(;
        canonical = "https://qojulia.github.io/SecondQuantizedAlgebra.jl/ExactCoefficients",
    ),
    pages = pages,
    plugins = [CodeBlocks(), LandingPage(), links],
    clean = true,
    linkcheck = !DRAFT,
    linkcheck_timeout = 30,
    warnonly = [:linkcheck],
    draft = DRAFT,
    doctest = true,
    checkdocs = :public,
)

if CI
    deploydocs(;
        repo = "github.com/qojulia/SecondQuantizedAlgebra.jl",
        dirname = "ExactCoefficients",
        devbranch = "main",
        target = "build",
        branch = "gh-pages",
        push_preview = true,
    )
end
