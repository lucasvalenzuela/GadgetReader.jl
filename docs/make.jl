using GadgetReader
using Documenter

DocMeta.setdocmeta!(GadgetReader, :DocTestSetup, :(using GadgetReader); recursive=true)

makedocs(;
    modules=[GadgetReader],
    authors="Lucas Valenzuela",
    repo="https://gitlab.lrz.de/juliacosmosims/GadgetReader.jl/blob/{commit}{path}#{line}",
    sitename="GadgetReader.jl",
    format=Documenter.HTML(;
        prettyurls=get(ENV, "CI", "false") == "true",
        canonical="https://juliacosmosims.gitlab.io/GadgetReader.jl",
        assets=String[],
    ),
    pages=[
        "Home" => "index.md",
        "Gadget Reader" => "gadgetreader.md",
    ],
)
