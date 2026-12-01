using GadgetReader
using Documenter

include("doctestsetup.jl")

makedocs(;
    modules=[GadgetReader],
    authors="Lucas Valenzuela",
    sitename="GadgetReader.jl",
    format=Documenter.HTML(;
        prettyurls=get(ENV, "CI", "false") == "true",
        canonical="https://lucasvalenzuela.github.io/GadgetReader.jl",
        assets=String[],
    ),
    pages=[
        "Home" => "index.md",
        "Gadget Reader" => "gadgetreader.md",
    ],
)

deploydocs(; repo="github.com/lucasvalenzuela/GadgetReader.jl", devbranch="main")
