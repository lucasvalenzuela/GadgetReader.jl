using GadgetReader
using Documenter
using DocumenterInterLinks

include("doctestsetup.jl")

links = InterLinks(
    "Julia" => "https://docs.julialang.org/en/v1/",
    "CosmoReaderBase" => "https://lucasvalenzuela.github.io/CosmoReaderBase.jl/stable/",
    "CosmoParticles" => "https://lucasvalenzuela.github.io/CosmoParticles.jl/stable/",
    "NamedRowArrays" => "https://lucasvalenzuela.github.io/NamedRowArrays.jl/stable/",
)

makedocs(;
    plugins=[links],
    modules=[GadgetReader],
    authors="Lucas Valenzuela",
    sitename="GadgetReader.jl",
    format=Documenter.HTML(;
        prettyurls=get(ENV, "CI", "false") == "true",
        canonical="https://lucasvalenzuela.github.io/GadgetReader.jl",
        assets=String[],
    ),
    pages=["Home" => "index.md", "Guide" => "guide.md", "Reference" => "reference.md"],
)

deploydocs(; repo="github.com/lucasvalenzuela/GadgetReader.jl", devbranch="main")
