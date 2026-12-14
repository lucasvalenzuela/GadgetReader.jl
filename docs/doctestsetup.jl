# Setup of the doctests, included by docs/make.jl and by the doctests in CI, so that both run with the same setup.
using Documenter: DocMeta
using GadgetReader

# The mock output of a Gadget simulation of the tests, written once for all doctests.
module GadgetReaderDocs
using GadgetReader
include(joinpath(@__DIR__, "..", "test", "mockdata.jl"))
const MOCK = write_mockdata(mktempdir())

# The simulation `sim` of the doctests on the docs pages.
docs_simulation() = GadgetSimulation(MOCK.dir; name="Box")
end

DocMeta.setdocmeta!(
    GadgetReader,
    :DocTestSetup,
    quote
        using GadgetReader
        sim = Main.GadgetReaderDocs.mock_simulation(Main.GadgetReaderDocs.MOCK.dir)
    end;
    recursive=true,
)
